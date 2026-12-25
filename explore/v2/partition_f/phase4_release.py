"""Assemble one Phase 4 V2 release root. Offline, count-free and without any private key.

No command here opens a source catalog, a count file or a bucket. Nothing here grants permission: drafts
stay unsigned, and the coordinator signs the exact bytes that "message" writes.

Coordinator, while everything is sealed (Milestone 1):
    milestone1 --output DIR                      write the statement and the unsigned amendment draft
    message --input X.json --output X.msg        write the exact bytes to sign with Ed25519
    attach --input X.json --signature X.sig --public-key KEY.pem --output SIGNED.json
    check --amendment A.json --statement S.json --public-key KEY.pem
After the custodian ran phase4_catalogs.py read, and after the image extraction:
    vocabularies --release R --public-key KEY.pem --molf M.yaml --stpath S.json --output V.json
    bundle --folder DIR --requirements requirements.lock --output DIR2
    predict-auth --release R --public-key KEY.pem --bundle-sha256 SHA --output predict_auth.json
On the prediction VM, in this order:
    stage, external, evidence, assemble

"assemble" writes image_inputs.json, environment.lock, code_inventory.json, preflight.json and
execution.json in the form that phase4_eval.py section 7 verifies. It then requires
verify_production_release(root, key, signed=False, version=2) to pass.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import importlib.metadata
import json
import os
import platform
import re
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

import launch_phase4_predict_vm as launch
import phase4_catalogs as catalogs
import phase4_eval as ev
import phase4_extract_images as images
import phase4_predict as p4

HERE = Path(__file__).resolve().parent
LISTS = ev._freeze_lists(2)
WRITTEN = ("image_inputs.json", "environment.lock", "code_inventory.json", "preflight.json", "execution.json")
REQUIREMENTS = "requirements.lock"
TREES = ("code", "source", "release", "models")
# One saved pytest log per check. Whole files or node IDs only: -k would report deselected tests.
_PREDICT, _EXTRACT = "test_phase4_predict.py::", "test_phase4_extract_images.py::"
EVIDENCE_TESTS = dict(
    offline_tests=("test_phase4_protocol.py", "test_phase4_protocol_v2.py", "test_phase4_catalogs.py",
                   "test_phase4_eval.py", "test_launch_phase4_predict_vm.py"),
    synthetic_tests=("test_phase4_extract_images.py", "test_phase4_external_models.py",
                     "test_phase4_v2_integration.py"),
    hest_replay_tests=("test_phase4_predict.py", "test_phase4_protocol_v2.py::test_source_correction"),
    restart_checks=("test_pack_hest_bank.py", _PREDICT + "test_restart", _PREDICT + "test_roots_frozen_cli",
                    *(_EXTRACT + name for name in (
                        "test_restart_reuses_finished_grids_and_repairs_partial_ones",
                        "test_restart_needs_exactly_two_valid_output_digests",
                        "test_restart_refuses_changed_missing_or_linked_outputs",
                        "test_restart_refuses_other_model_weights"))))
BYTES = "# code bytes: "


class ReleaseError(ev.FreezeError):
    """The release evidence is incomplete, inconsistent or not from these bytes."""


def _require(ok, message):
    if not ok:
        raise ReleaseError(message)


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _new(path, raw):
    """Write one new file outside a release. Never replaces a file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "xb") as f:
        f.write(raw)
    return hashlib.sha256(raw).hexdigest()


def _text(obj):
    return (json.dumps(obj, indent=2, allow_nan=False) + "\n").encode()


# ---------------------------------------------------------------- 1. static files


def static_files():
    """{release path: local file} for every file that no run writes."""
    out = {}
    for name, path in launch.bundle_code().items():
        folder, _, rest = name.partition("/")
        if folder == "partition_f":
            out[rest] = path
        elif folder == "phase3_shootout":
            out[name] = path
    written = {"selection.json", "inputs.json", "MANIFEST_V2.json", "inputs_v2.json", "source_correction.json", *WRITTEN}
    missing = (set(LISTS["fixed"]) | set(ev.CODE)) - written - set(out)
    _require(not missing, f"The launcher code list lacks {sorted(missing)}")
    if (HERE.parent / REQUIREMENTS).is_file():
        out[REQUIREMENTS] = HERE.parent / REQUIREMENTS
    return out


def stage(root):
    """Copy the static files into the release. An existing file must already hold the same bytes."""
    p4.writable(root)
    for name, source in static_files().items():
        target = p4.path(root, name)
        if not target.exists():
            raw = source.read_bytes()
            images._write_atomic(target, lambda f: f.write(raw))
    return check_static(root)


def check_static(root):
    """Require that the release holds the executing bytes. Returns {release path: digest}."""
    out = {}
    for name, source in static_files().items():
        raw, out[name] = images.read_bytes(p4.path(root, name)), images.sha256(p4.path(root, name))
        if name == "phase4_protocol.json":  # The replay binds the two winner IDs in the release copy only.
            ev._check_design(ev._object(raw, name))
        else:
            _require(raw == source.read_bytes(), f"{name} differs from the executing code")
    return out


# ---------------------------------------------------------------- 2. external models


def write_external(root, source, cache):
    """Verify both external models on this device and write external_specs/ and external_models.json.

    phase4_predict.py needs this inventory before it refits, and recomputes the same record there.
    """
    import phase4_external_models as external
    active = external._get_adapters(roots=(root, source, cache))
    config = external._CONFIG
    _require(isinstance(config, dict), "Need the verified external model configuration")
    weights = [p4.read(root, f"units_{c}.json")["encoder_weights_sha256"] for c in ev.PROTOCOL["cohort_order"]]
    _require(weights[0] == weights[1], "F1 and F2 used different encoder weights")
    files = external._artifacts(config)
    return external.write_external_inventory(
        root, checkpoint_paths={k: files[k] for k in external.ALL_CHECKPOINT_KEYS},
        vocab_paths={k: files[k] for k in external.VOCAB_KEYS}, encoder_weights=weights[0],
        expected_sha256=config["expected_sha256"], adapters=active, source=source, cache=cache)


def vocabularies(root, trusted_public_key_pem, molf_file, stpath_file):
    """The --vocabularies record of phase4_catalogs.py panel, from the two exact vocabulary files."""
    import phase4_external_models as external
    union, ensembl = catalogs.panel_union(root, trusted_public_key_pem), catalogs.load_phase3_manifest()["ensembl"]
    molf = external.load_molf_vocabulary(molf_file)
    _require(len(molf) == external.MOLF_EXPECTED_GENE_DIM, "MoLF vocabulary width")
    mapping = ev._object(images.read_bytes(Path(stpath_file)), "STPath vocabulary")
    ids = {g: i + 2 for i, g in enumerate(sorted(set(mapping.values())))}
    names, _, _ = external.build_stpath_vocab_index(mapping, ids, union)
    _require(names == union and all(
        mapping[external.normalize_gene_symbol_for_stpath(g, mapping)] == ensembl[g] for g in union),
        "STPath does not cover the panel union")
    out = dict(molf=dict(vocabulary=molf, vocabulary_file_sha256=images.sha256(Path(molf_file))),
               stpath=dict(vocabulary=union, vocabulary_file_sha256=images.sha256(Path(stpath_file))))
    ev.check_model_coverage(union, out)
    return out


# ---------------------------------------------------------------- 3. test evidence


def _code_bytes(folder):
    """One digest over every code file beside the tests, so a log names the bytes that it tested."""
    names = sorted(n for n in static_files() if n != "phase4_protocol.json")
    return ev._digest({n: _sha(_beside(folder, n)) for n in names})


def _beside(folder, name):
    path = Path(folder) / name
    return path if path.is_file() or not name.startswith(("phase3_shootout/", REQUIREMENTS)) else Path(folder).parent / name


def parse_report(raw, name):
    """Return (passed, code bytes) of one saved log. Any failure, skip or deselection is refused."""
    lines = raw.decode("utf-8").strip().splitlines()
    match = ev.PASSED.fullmatch(lines[-1].strip()) if lines else None
    _require(match and int(match[1]) > 0, f"{name}: the log does not end with passing tests only")
    marks = [x[len(BYTES):].strip() for x in lines if x.startswith(BYTES)]
    _require(len(marks) == 1 and ev._is_digest(marks[0]), f"{name}: the log names no tested code")
    return int(match[1]), marks[0]


def run_evidence(folder, output, tests=None):
    """Run the four checks beside each other from folder and save one log each.

    folder is code/partition_f before any GPU work, and the release root afterwards. There the tests
    read the bound protocol and selection.json, as PHASE4_PROTOCOL.md section 5 requires.
    """
    folder, output, tests = Path(folder).absolute(), Path(output).absolute(), tests or EVIDENCE_TESTS
    _require(set(tests) == set(ev.EVIDENCE), "Need exactly the four checks")
    mark, before = _code_bytes(folder), {p for p in folder.rglob("*") if output not in p.parents and p != output}
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "PHASE4_EXTERNAL_CONFIG")}
    env.update(PYTHONDONTWRITEBYTECODE="1", PYTEST_DISABLE_PLUGIN_AUTOLOAD="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    done = {}
    with tempfile.TemporaryDirectory(prefix="phase4_") as tmp:
        jobs = {}
        for name in ev.EVIDENCE:
            args = ["-B", "-m", "pytest", "-p", "no:cacheprovider", "-q", *tests[name]]
            log = open(Path(tmp) / f"{name}.log", "w+b")
            head = f"$ python {' '.join(args)}\n{BYTES}{mark}\n"
            jobs[name] = head, log, subprocess.Popen(
                [sys.executable, *args, f"--basetemp={Path(tmp) / name}"], cwd=folder, env=env,
                stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT)
        for name, (head, log, job) in jobs.items():
            code = job.wait()
            log.seek(0)
            done[name] = code, (head + log.read().decode("utf-8", "replace")).replace("\r\n", "\n").encode()
            log.close()
    out = {}
    for name, (code, raw) in done.items():
        images._write_atomic(output / f"{name}.txt", lambda f: f.write(raw))
    for name, (code, raw) in done.items():
        _require(code == 0, f"{name} failed with exit code {code}:\n{raw.decode()[-3000:]}")
        out[name] = parse_report(raw, name)[0]
    after = {p for p in folder.rglob("*") if output not in p.parents and p != output}
    _require(after == before and _code_bytes(folder) == mark, "The tests changed the folder they ran in")
    return out


# ---------------------------------------------------------------- 4. the five run-time files


def environment_lock(freeze, installed=None):
    """Turn pip freeze output into sorted, exact name==version lines.

    An image can report "name @ file://..." or an editable install. Its installed version replaces
    the location. A line without a resolvable version is refused, and so is a stale freeze.
    """
    def key(name):
        return re.sub(r"[-_.]+", "-", name).lower()

    if installed is None:
        installed = {d.metadata["Name"]: d.version for d in importlib.metadata.distributions() if d.metadata["Name"]}
    installed, pins, comment = {key(k): v for k, v in installed.items()}, {}, None
    for line in map(str.strip, freeze.splitlines()):
        if not line or line.startswith("#"):
            comment = re.match(r"# Editable .*\(([A-Za-z0-9._-]+)(==.*)?\)$", line)
            continue
        match = re.fullmatch(r"([A-Za-z0-9._-]+)(?:==(\S+)| @ \S.*)", line)
        if line.startswith("-e "):
            match = re.search(r"[#&]egg=([A-Za-z0-9._-]+)()", line) or comment
        _require(match, f"pip freeze has an unpinned line: {line!r}")
        name = key(match[1])
        version = installed.get(name)
        _require(version is not None, f"{match[1]} is not installed")
        _require(line.startswith("-e ") or match[2] in (None, version), f"{match[1]} changed after pip freeze")
        _require(re.fullmatch(r"[A-Za-z0-9.+!_-]+", version), f"{match[1]} has no exact version")
        _require(name not in pins, f"pip freeze repeats {match[1]}")
        pins[name], comment = version, None
    _require({"numpy", "torch"} <= set(pins), "The environment must pin numpy and torch")
    return "".join(["# pip freeze as exact versions\n", *(f"{k}=={pins[k]}\n" for k in sorted(pins))])


def write_image_inputs(root):
    """Record the staged image and positions files behind every grid. Opens metadata only."""
    register = images.load_register(root)  # Checks each metadata file against its protocol pin.
    listed = {}
    for cohort in register:
        listed.update(p4.safe_members(p4.read(root, f"units_{cohort}.json"), f"units_{cohort}.json"))

    def read(name):
        if name.endswith("/meta.json"):
            _require(name in listed and images.sha256(p4.path(root, name)) == listed[name][0], f"{name} changed")
        return p4.read(root, name)

    sections, opaque = ev.image_input_sections(read), p4.opaque_digests()
    for cohort, specs in register.items():
        for gsm, spec in specs.items():
            files = {role: {k: f[k] for k in ("filename", "size_bytes", "sha256")} for role, f in spec["inputs"].items()}
            _require(sections[gsm]["inputs"] == files and not opaque & {f["sha256"] for f in files.values()},
                     f"{gsm} used other image inputs than its register entry")
    members = {name: images.sha256(p4.path(root, name)) for name in ev.IMAGE_SOURCES}
    return p4.inventory(root, "image_inputs.json", members, sections=sections, synthetic=False)


def write_environment(root, freeze, installed=None):
    text = environment_lock(freeze, installed)
    images._write_atomic(p4.path(root, "environment.lock"), lambda f: f.write(text.encode()))
    return dict(line.split("==") for line in text.splitlines()[1:])


def write_code_inventory(root):
    """List every executed file, the Milestone 1 statement and the four logs. Returns the inventory."""
    # image_inputs.json already claims the image sources, and one file needs one owner.
    members = {k: v for k, v in check_static(root).items() if k not in ev.IMAGE_SOURCES}
    raw = images.read_bytes(p4.path(root, launch.STATEMENT))
    amendment = p4.read(root, ev.AMENDMENT_V2)
    _require(hashlib.sha256(raw).hexdigest() == amendment["text_sha256"], "Milestone 1 did not sign this statement")
    members[launch.STATEMENT] = hashlib.sha256(raw).hexdigest()
    members.update({f"evidence/{n}.txt": images.sha256(p4.path(root, f"evidence/{n}.txt")) for n in ev.EVIDENCE})
    return p4.inventory(root, "code_inventory.json", members)


def write_preflight(root):
    """Count the tests from the frozen logs. The logs must have tested the frozen code."""
    mark, checks = _code_bytes(root), {}
    for name in ev.EVIDENCE:
        report = f"evidence/{name}.txt"
        passed, tested = parse_report(images.read_bytes(p4.path(root, report)), name)
        _require(tested == mark, f"{report} tested other code")
        checks[name] = dict(passed=passed, failed=0, skipped=0, report=report)
    obj = dict(checks, code_sha256=p4.LOCK["code_sha256"], manifest_sha256=p4.LOCK["manifest_sha256"],
               code_inventory_sha256=images.sha256(p4.path(root, "code_inventory.json")), **images.seal_record())
    images.write_json(p4.path(root, "preflight.json"), obj)
    return obj


def runtime_record():
    """The interpreter, CUDA and GPU of this machine. Prediction and assembly run on the same VM."""
    import torch
    _require(torch.cuda.is_available(), "Need the prediction GPU")
    return dict(python=platform.python_version(), torch=str(torch.__version__), cuda=str(torch.version.cuda),
                gpu=torch.cuda.get_device_name(0))


def write_execution(root, versions, runtime, image, commands):
    """image is the full resource name of the immutable boot image. A VM has no container digest.

    image_digest is therefore the SHA-256 of that name, not of the disk. The record says so.
    """
    _require(re.fullmatch(r"projects/[a-z0-9:.-]+/global/images/[a-z0-9-]+", image or ""), "Need one exact boot image")
    commands = [c.strip() for c in commands if c.strip()]
    _require(commands, "Need the exact commands")
    # torch.__version__ can carry a build tag that the package metadata lacks.
    _require(runtime["torch"].split("+")[0] == versions["torch"].split("+")[0], "torch differs from environment.lock")
    obj = dict(runtime, torch=versions["torch"], torch_build=runtime["torch"], seeds=p4.SEEDS, commands=commands,
               image_digest="sha256:" + hashlib.sha256(image.encode()).hexdigest(), image=image,
               image_digest_of="boot image resource name",
               environment_lock_sha256=images.sha256(p4.path(root, "environment.lock")),
               external_sha256=p4.read(root, "external_models.json")["revisions"], **images.seal_record())
    images.write_json(p4.path(root, "execution.json"), obj)
    return obj


def assemble(root, trusted_public_key_pem, *, freeze, commands, image, runtime=None, installed=None):
    """Write the five files in dependency order and verify the whole unsigned release."""
    p4.writable(root)
    write_image_inputs(root)
    versions = write_environment(root, freeze, installed)
    write_code_inventory(root)
    write_preflight(root)
    write_execution(root, versions, runtime or runtime_record(), image, commands)
    return ev.verify_production_release(root, trusted_public_key_pem, signed=False, version=2)


# ---------------------------------------------------------------- 5. drafts, signatures and the bundle


def draft_milestone1(folder):
    """Write the statement and the unsigned amendment. Every approval field stays empty or false."""
    raw = _text(launch.statement())
    sha = _new(Path(folder) / launch.STATEMENT, raw)
    _new(Path(folder) / "amendment_v2_draft.json", _text(dict(catalogs.draft_amendment_v2(), text_sha256=sha)))
    return sha


def attach(obj, signature, trusted_public_key_pem):
    """Add one detached Ed25519 signature after verifying it."""
    out = dict(obj, signature=base64.b64encode(signature).decode())
    ev._verify_signature(ev._public_key(trusted_public_key_pem), ev.authorization_message(out),
                         out["signature"], "the signed file")
    return out


def draft_prediction_auth(release, trusted_public_key, bundle_sha256):
    """Every locked field of predict_auth.json, from verified release bytes. The rest stays empty."""
    release = Path(release)
    _require(ev._is_digest(bundle_sha256), "Need the bundle digest")
    _, pem, sha, changed = launch.verify_milestone1(
        release / launch.MILESTONE1, trusted_public_key, release / launch.STATEMENT)
    pins, _ = launch.release_pins(release, pem)
    return dict(launch.authorization(sha, pins, bundle_sha256, changed), signer=None, utc_ts=None)


def bundle(folder, output, requirements=None):
    """Copy the code into folder/code, then pack code, source, release and models. Returns (digest, file)."""
    folder, output = images.check_plain(folder, directory=True), Path(output).absolute()
    _require(folder != output and folder not in output.parents, "Write the bundle outside its folder")
    copies = {f"code/{name}": path for name, path in launch.bundle_code().items()}
    if requirements is not None:
        copies["code/" + REQUIREMENTS] = Path(requirements)
    for name, source in copies.items():
        target, raw = folder / name, source.read_bytes()
        if not target.exists():
            _new(target, raw)
        _require(target.read_bytes() == raw, f"{name} differs from the executing code")
    _require((folder / "code" / REQUIREMENTS).is_file(), "Need the hashed requirements.lock")
    _require({p.name for p in folder.iterdir()} == set(TREES), f"The folder must hold exactly {TREES}")
    files = sorted(p.relative_to(folder).as_posix() for p in folder.rglob("*") if not p.is_dir())
    extra = {n for n in files if n.startswith("code/")} - set(copies) - {"code/" + REQUIREMENTS}
    _require(not extra, f"Unexpected code files: {sorted(extra)}")
    for name in ("release/" + launch.MILESTONE1, "release/" + launch.STATEMENT, "models/config.json",
                 "source/MANIFEST_V1.json", "source/inputs.json", "source/selection.json",
                 *("release/" + n for n in launch.PINS)):
        _require(name in files, f"The bundle lacks {name}")
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=output, suffix=".tmp", delete=False) as f:
        with tarfile.open(fileobj=f, mode="w", format=tarfile.PAX_FORMAT) as archive:
            for name in files:
                if name.startswith("release/"):
                    ev._check_path(name[len("release/"):])
                entry = tarfile.TarInfo(name)
                with images.open_checked(folder / name) as stream:
                    entry.size = os.fstat(stream.fileno()).st_size
                    archive.addfile(entry, stream)
    sha = hashlib.sha256()
    with open(f.name, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 22), b""):
            sha.update(block)
    target = output / (sha.hexdigest() + ".tar")
    os.replace(f.name, target)
    return sha.hexdigest(), target


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)

    def add(name, *required, optional=()):
        p = commands.add_parser(name)
        for option in (*required, *optional):
            p.add_argument("--" + option, required=option in required, type=str if option.endswith(("sha256", "image")) else Path)

    add("milestone1", "output")
    add("message", "input", "output")
    add("attach", "input", "signature", "public-key", "output")
    add("check", "amendment", "statement", "public-key")
    add("vocabularies", "release", "public-key", "molf", "stpath", "output")
    add("bundle", "folder", "output", optional=("requirements",))
    add("predict-auth", "release", "public-key", "bundle-sha256", "output")
    add("stage", "release")
    add("external", "release", "source", "cache")
    add("evidence", "folder", "output")
    add("assemble", "release", "public-key", "freeze", "commands", "image")
    a = parser.parse_args(argv)
    key = a.public_key.read_bytes() if getattr(a, "public_key", None) else None
    if a.command == "milestone1":
        out = dict(statement_sha256=draft_milestone1(a.output))
    elif a.command == "message":
        out = dict(message_sha256=_new(a.output, ev.authorization_message(ev._object(a.input.read_bytes(), str(a.input)))))
    elif a.command == "attach":
        signed = attach(ev._object(a.input.read_bytes(), str(a.input)), a.signature.read_bytes(), key)
        out = dict(file_sha256=_new(a.output, _text(signed)))
    elif a.command == "check":
        obj, _, sha, changed = launch.verify_milestone1(a.amendment, a.public_key, a.statement)
        out = dict(milestone1_amendment_sha256=sha, signer=obj["signer"], utc_ts=obj["utc_ts"],
                   catalog_access_authorized=True, count_release_authorized=False, code_changed_since_milestone1=changed)
    elif a.command == "vocabularies":
        out = dict(file_sha256=_new(a.output, _text(vocabularies(a.release, key, a.molf, a.stpath))))
    elif a.command == "bundle":
        sha, file = bundle(a.folder, a.output, a.requirements)
        out = dict(bundle_sha256=sha, file=str(file))
    elif a.command == "predict-auth":
        out = dict(file_sha256=_new(a.output, _text(draft_prediction_auth(a.release, a.public_key, a.bundle_sha256))))
    elif a.command == "stage":
        out = dict(static_files=len(stage(a.release)))
    elif a.command == "external":
        out = dict(revisions=write_external(a.release, a.source, a.cache)["revisions"])
    elif a.command == "evidence":
        out = run_evidence(a.folder, a.output)
    else:
        out = assemble(a.release, key, freeze=a.freeze.read_text("utf-8"), image=a.image,
                       commands=a.commands.read_text("utf-8").splitlines())
    print(json.dumps(out, indent=2))
    return out


if __name__ == "__main__":
    main()
