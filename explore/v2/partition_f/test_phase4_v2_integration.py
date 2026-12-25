"""The whole V2 release path with the real modules, offline, from Milestone 1 to the signed release.

Real: every Phase 4 module and command line, both protocols, the archived Phase 3 records, selection and
input inventory, the extraction, fitting, prediction, assembly and verification code, and Ed25519.
Synthetic: the catalogs, slide images, encoders, HEST bank and external networks, and all keys.
Replaced: the HEST download, the external runtime check, the GPU record, and 2,000 training steps by 2.
"""
import builtins
import copy
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tarfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pytest
import torch

import launch_phase4_predict_vm as launch
import phase4_catalogs as catalogs
import phase4_eval as ev
import phase4_external_models as external
import phase4_extract_images as images
import phase4_predict as p4
import phase4_release as release
import test_phase4_catalogs as catalog_tests
import test_phase4_eval as signing
import test_phase4_external_models as external_tests

PIN = "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd"
# A release holds the archived selection but not the candidate records. On the VM they stay in source/.
RUN = next(f for f in (signing.RUN, ev.HERE.parent / "source") if (f / "done").is_dir())
A, C = p4.V2_A, p4.V2_C
IMAGE = "projects/deeplearning-platform-release/global/images/pytorch-2-9-cu129-v20261201"
WEIGHTS = {n: {"weights/" + n: hashlib.sha256(n.encode()).hexdigest()} for n in images.ENCODERS}
# Real pytest runs from the release root. The full groups run on the VM and would contain this file.
SMALL = dict(offline_tests=("test_phase4_protocol.py", "test_phase4_protocol_v2.py"),
             synthetic_tests=("test_phase4_predict.py::test_external",),
             hest_replay_tests=("test_phase4_protocol_v2.py::test_source_correction",),
             restart_checks=("test_pack_hest_bank.py", "test_phase4_predict.py::test_restart"))


def now():
    return datetime.now(timezone.utc).isoformat()


def load(path):
    return json.loads(Path(path).read_bytes())


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sign_file(folder, name, private, key, **fields):
    """The documented signing steps: fill in the draft, write the message, sign it, attach it."""
    ready, message, raw, signed = (folder / f"{name}{s}" for s in (".ready.json", ".msg", ".sig", ".json"))
    signing.dump(ready, dict(load(folder / f"{name}_draft.json"), **fields))
    release.main(["message", "--input", str(ready), "--output", str(message)])
    signing.openssl("pkeyutl", "-sign", "-inkey", private, "-rawin", "-in", message, "-out", raw)
    release.main(["attach", "--input", str(ready), "--signature", str(raw), "--public-key", str(key),
                  "--output", str(signed)])
    return signed


def custodian_folder(folder):
    """39 synthetic source catalogs with viral and shared rows, and the allowlist that names them."""
    folder.mkdir()
    allowed, data = copy.deepcopy(ev.catalog_allowlist()), catalog_tests.v2_catalogs()
    for cohort, sections in allowed.items():
        for gsm, entry in sections.items():
            raw = catalog_tests.pack(catalog_tests.tsv(catalog_tests.catalog_rows(*data[cohort][gsm])))
            (folder / entry["filename"]).write_bytes(raw)
            entry.update(size_bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())
    return allowed


def extract(root, base, patch):
    """Run the real extraction. Small synthetic pixels arrive under the real staging identities."""
    register = images.load_register()
    fake, fetch = images.synthetic_staging(register, base / "staging"), images.fetch_input
    patch.setattr(images, "fetch_input", lambda spec, role, folder, staging=None: fetch(
        fake[spec["cohort"]][spec["gsm"]], role, folder, base / "staging"))
    small = {c: {g: dict(s, raw_image_hw=fake[c][g]["raw_image_hw"]) for g, s in v.items()} for c, v in register.items()}
    images.run(small, ("F1", "F2"), root, base / "work", lambda: WEIGHTS, lambda weights: images.mock_encoders(),
               expected={}, reference=images.f2_reference(register))
    shutil.rmtree(base / "staging")


def archived_source(folder, bank):
    """The archived run. Only the outer A and C audits change, because they hash predictions of the bank."""
    shutil.copytree(RUN / "done", folder / "done")
    for name, source in (("MANIFEST_V1.json", p4.P3), ("inputs.json", RUN), ("selection.json", RUN)):
        shutil.copyfile(source / name, folder / name)
    cfg = p4.run.lock.load()
    for fold, train, val, _ in p4.run.splits(cfg):
        view = p4.run.FoldTensors(bank, train, val, "cpu").view(cfg, train, val)
        for arm in (A, C):
            file = folder / "done" / f"{fold}_{arm}.json"
            body = load(file)
            body.pop("checksum")
            audits = {a["seed"]: a for a in body["audit"][-3:]}
            for seeds in p4._seeds(cfg, arm):
                (_, rates, penalty, inner), = p4.run.predict(cfg, view, [arm], seeds[0])
                for seed in seeds:
                    audits[seed].update(p_ref=view.p_ref, penalty=penalty, inner=inner,
                                        prediction_sha256=p4.run.prediction_hash(rates.numpy(), arm))
            signing.dump(file, dict(body, checksum=p4.digest(body)))


def external_models(folder, patch):
    """Seven small local files, the real adapter classes around stub networks, and their configuration."""
    manifest = catalogs.load_phase3_manifest()
    folder.mkdir(parents=True)
    files = {k: folder / f"{k}.pt" for k in external.ALL_CHECKPOINT_KEYS}
    for key, file in files.items():
        file.write_bytes(key.encode())
    genes = manifest["panel"] + [f"EXTRA{i}" for i in range(external.MOLF_EXPECTED_GENE_DIM - len(manifest["panel"]))]
    files.update(molf_vocab=folder / "molf_genes.yaml", stpath_vocab=folder / "symbol2ensembl.json")
    files["molf_vocab"].write_text("genes:\n" + "".join(f"- '{g}'\n" for g in genes))
    signing.dump(files["stpath_vocab"], manifest["ensembl"])
    pins = {k: sha(f) for k, f in files.items()}
    config = dict(
        molf=dict({k.removeprefix("molf_"): str(files[k]) for k in external.MOLF_CHECKPOINT_KEYS},
                  vocab_path=str(files["molf_vocab"])),
        stpath=dict(ckpt_path=str(files["stpath"]), vocab_path=str(files["stpath_vocab"])), expected_sha256=pins)
    signing.dump(folder / "config.json", config)
    evidence = dict(source="offline check")

    def runtime(molf, stpath, weights, roots, symbols, device):
        assert stpath.vocabulary == list(symbols) and weights == WEIGHTS and all(map(Path.is_dir, map(Path, roots[:2])))
        return dict(
            revisions=pins, repositories=dict(molf="1" * 40, stpath="2" * 40), device=str(device),
            settings=ev.PROTOCOL["prediction"], encoder_weights_sha256=weights,
            checks=dict.fromkeys(external.REQUIRED_CHECK_KEYS, True), attention_errors={"64": 0.0},
            adapter_sha256=sha(external.__file__), predictor_sha256=sha(p4.__file__), unit_evidence=evidence,
            unit_evidence_sha256=p4.digest(evidence), tokens=dict(molf=molf.vocabulary, stpath=stpath.vocabulary),
            chunk_policy=dict(full_grid=True, capacities={"0": 21000, "1": 21000}, molf_limit=21000,
                              stpath_limit=None, queries=[[None, 64]]))

    patch.setattr(external, "verified_runtime", runtime)
    patch.setattr(external, "_CONFIG", config)
    return files, genes


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    """Every command of the runbook once, in order. Later tests read its result."""
    base = tmp_path_factory.mktemp("v2")
    m1, folder, vm = base / "milestone1", base / "bundle", base / "vm"
    root, threads = folder / "release", torch.get_num_threads()
    with pytest.MonkeyPatch.context() as patch:
        if os.name == "nt" and not shutil.which("openssl"):
            patch.setenv("PATH", r"C:\Program Files\Git\usr\bin" + os.pathsep + os.environ["PATH"])
        patch.setattr(images, "TOUCHED", [])
        torch.set_num_threads(min(4, os.cpu_count() or 1))
        private, pem = signing.key_pair(base)
        key = base / "coordinator.pem"
        key.write_bytes(pem)

        # Milestone 1. Only the synthetic allowlist exists: no catalog, panel, grid or bundle.
        allowed = custodian_folder(base / "custodian")
        patch.setattr(ev, "catalog_allowlist", lambda: allowed)
        release.main(["milestone1", "--output", str(m1)])
        draft = load(m1 / "amendment_v2_draft.json")
        assert draft["signed"] is draft["catalog_access_authorized"] is draft["count_release_authorized"] is False
        geo = ev.PROTOCOL_V2["catalog_amendment"]["geo_provenance"]
        amendment = sign_file(
            m1, "amendment_v2", private, key, status="SIGNED", signed=True, authorized=True,
            catalog_access_authorized=True, custodian="custodian", signer="coordinator", utc_ts=now(),
            provenance_evidence={c: dict(expression_selected=False, reference=g["accession"], sha256=g["sha256"])
                                 for c, g in geo.items()},
            prior_access_record=dict(zero_catalog_access=True, zero_count_access=True, reference="test", sha256="c" * 64))
        checked = release.main(["check", "--amendment", str(amendment), "--statement", str(m1 / launch.STATEMENT),
                                "--public-key", str(key)])
        assert checked["code_changed_since_milestone1"] == [] and checked["count_release_authorized"] is False

        # The custodian reads the catalogs. The extraction and the panels follow.
        root.mkdir(parents=True)
        catalogs.main(["read", "--source", str(base / "custodian"), "--release", str(root), "--amendment",
                       str(amendment), "--public-key", str(key), "--log", str(base / "access.jsonl")])
        shutil.copyfile(m1 / launch.STATEMENT, root / launch.STATEMENT)
        files, genes = external_models(folder / "models", patch)
        release.main(["vocabularies", "--release", str(root), "--public-key", str(key), "--molf",
                      str(files["molf_vocab"]), "--stpath", str(files["stpath_vocab"]), "--output", str(base / "V.json")])
        catalogs.main(["panel", "--release", str(root), "--public-key", str(key), "--vocabularies", str(base / "V.json")])
        extract(root, base, patch)

        # The prediction bundle and its own signature.
        rng, steps = np.random.default_rng(2026), p4.run.lock.load()["steps"]
        patch.setattr(p4.net, "range", lambda *a: builtins.range(*((2,) if a == (steps,) else a)), raising=False)
        bank = [(rng.normal(size=(2, 1536)).astype("f2"), rng.poisson(2, (2, 1321)).astype("f"),
                 rng.random((2, 3)).astype("f")) for _ in range(389)]
        (folder / "source").mkdir()
        archived_source(folder / "source", bank)
        (base / "requirements.lock").write_text("numpy==1.0 --hash=sha256:" + "0" * 64 + "\n")
        packed = release.main(["bundle", "--folder", str(folder), "--requirements", str(base / "requirements.lock"),
                               "--output", str(base / "out")])
        release.main(["predict-auth", "--release", str(root), "--public-key", str(key), "--bundle-sha256",
                      packed["bundle_sha256"], "--output", str(base / "predict_auth_draft.json")])
        auth = sign_file(base, "predict_auth", private, key, signer="coordinator", utc_ts=now())
        launch.startup(launch.verify_prediction_auth(auth, key, root))

        # The VM, from the bundle bytes alone.
        assert sha(packed["file"]) == packed["bundle_sha256"] == load(auth)["bundle_sha256"]
        with tarfile.open(packed["file"]) as archive:
            assert all(m.isfile() and m.name.split("/")[0] in release.TREES for m in archive)
            archive.extractall(vm, **(dict(filter="data") if hasattr(tarfile, "data_filter") else {}))
        shutil.rmtree(folder / "source")
        Path(packed["file"]).unlink()
        for line in launch.code_checks().splitlines():
            assert sha(vm / line[66:]) == line[:64]
        root, source, cache = vm / "release", vm / "source", vm / "hest_bank"
        launch.verify_prediction_auth(auth, key, root)
        assert not {"preflight.json", "phase4_eval.py", "external_models.json"} & {p.name for p in root.iterdir()}
        release.main(["stage", "--release", str(root)])
        molf, stpath = external_tests._make_pair(genes)[0], external_tests._make_pair(load(base / "V.json")["stpath"]["vocabulary"])[2]
        external.configure_adapters(molf, stpath)
        cache.mkdir()
        release.main(["external", "--release", str(root), "--source", str(source), "--cache", str(cache)])

        def load_hest(replay, folder):
            assert replay.cfg["inputs"] == p4.PILOT_INPUTS and replay.synthetic is False
            replay.cache, replay.bank_sha256 = Path(folder).absolute(), p4._bank_hash(bank)
            return bank

        patch.setattr(p4, "load_hest", load_hest)
        p4.main(["--v2", "--v2-protocol", str(root / "phase4_protocol_v2.json"), "--source", str(source), "--cache",
                 str(cache), "--release", str(root), "--trusted-public-key", str(key), "--adapters",
                 "phase4_external_models", "--device", "cpu"])
        external.reset_configuration()
        shutil.rmtree(source)

        # Evidence and assembly.
        with patch.context() as small:
            small.setattr(release, "EVIDENCE_TESTS", SMALL)
            passed = release.main(["evidence", "--folder", str(root), "--output", str(root / "evidence")])
        assert not set(release.WRITTEN) & {p.name for p in root.iterdir()}
        freeze = subprocess.run([sys.executable, "-m", "pip", "freeze"], capture_output=True, check=True, text=True).stdout
        (vm / "environment.txt").write_text(freeze, encoding="utf-8")
        (vm / "commands.log").write_text("python3 -B -u code/partition_f/phase4_release.py stage --release release\n")
        patch.setattr(release, "runtime_record", lambda: dict(
            python="3.11.9", torch=str(torch.__version__), cuda="12.9", gpu="NVIDIA A100-SXM4-80GB"))
        command = ["assemble", "--release", str(root), "--public-key", str(key), "--freeze", str(vm / "environment.txt"),
                   "--commands", str(vm / "commands.log"), "--image", IMAGE]
        yield dict(root=root, private=private, pem=pem, passed=passed, command=command, summary=release.main(command))
        torch.set_num_threads(threads)
    shutil.rmtree(base, ignore_errors=True)  # Hundreds of megabytes. pytest would keep three copies.


def test_unsigned_release_is_complete(world):
    root, summary = world["root"], world["summary"]
    assert summary["authorized_release"] is False
    found = summary["production"]
    assert found["prediction_keys"] == 1176 and found["prediction_files"] == 490 and found["grids"] == 49
    assert found["source_sections"] == 381 and found["protocol_version"] == 2
    assert found["recipes"] == dict(rule_A_winner=A, rule_B_winner=A, composition_comparator=C)
    assert found["panel_genes"] == dict(F1=signing.GENES, F2=signing.GENES)
    assert p4.run.code_hash() == PIN
    # The archived selection and the source correction are the real ones.
    assert load(root / "selection.json") == load(RUN / "selection.json")
    plan = ev.PROTOCOL_V2["source_correction"]
    assert load(root / "MANIFEST_V2.json")["sha256"] == plan["MANIFEST_V2_sha256"]


def test_five_files_have_the_verified_form(world):
    root = world["root"]
    flight, code, run = (load(root / n) for n in ("preflight.json", "code_inventory.json", "execution.json"))
    members = {m["path"]: m["sha256"] for m in code["members"]}
    assert set(ev.CODE) < set(members) and set(release.static_files()) - set(ev.IMAGE_SOURCES) < set(members)
    assert {f"evidence/{n}.txt" for n in ev.EVIDENCE} | {launch.STATEMENT} < set(members)
    for name in ev.EVIDENCE:
        assert flight[name] == dict(passed=world["passed"][name], failed=0, skipped=0, report=f"evidence/{name}.txt")
    assert flight["zero_rna_count_access"] is True and flight["code_inventory_sha256"] == sha(root / "code_inventory.json")
    lock = (root / "environment.lock").read_bytes()
    pins = dict(x.split("==") for x in lock.decode().splitlines()[1:])
    assert b"\r" not in lock and pins["numpy"] == np.__version__ and " @ " not in lock.decode()
    assert run["torch"] == pins["torch"] and run["seeds"] == [0, 1, 2] and run["image"] == IMAGE
    assert run["image_digest"] == "sha256:" + hashlib.sha256(IMAGE.encode()).hexdigest()
    assert run["external_sha256"] == load(root / "external_models.json")["revisions"]
    inputs = load(root / "image_inputs.json")
    assert {m["path"] for m in inputs["members"]} == set(ev.IMAGE_SOURCES) and len(inputs["sections"]) == 39
    text = (root / "image_inputs.json").read_text()
    assert not any(word in text for word in ("staging_f", "gs://", "matrix", "barcodes", "features"))
    before = {n: (root / n).read_bytes() for n in release.WRITTEN}
    release.main(world["command"])
    assert before == {n: (root / n).read_bytes() for n in release.WRITTEN}


def test_signed_release_verifies(world):
    root, pem = world["root"], world["pem"]
    try:
        ev.build_freeze_manifest(root, pem)
        with pytest.raises(ev.FreezeError, match="unsigned"):
            ev.verify_production_release(root, pem, version=2)
        signing.sign(root, world["private"], sig=dict(utc_ts=now()), auth=dict(utc_ts=now()))
        out = ev.verify_production_release(root, pem, signed=True, version=2,
                                           external_pins=load(root / "external_models.json")["revisions"])
        assert out["authorized_release"] is True
        assert dict(out["production"], external_pins_checked=False) == world["summary"]["production"]
        with pytest.raises(ValueError, match="Frozen"):
            release.main(world["command"])
    finally:
        for name in ev.CONTROL:
            (root / name).unlink(missing_ok=True)


def test_missing_or_changed_evidence_fails(world):
    root, pem = world["root"], world["pem"]
    for name in (*release.WRITTEN, "external_models.json", launch.STATEMENT, "evidence/restart_checks.txt"):
        raw = (root / name).read_bytes()
        try:
            (root / name).unlink()
            with pytest.raises(ev.FreezeError, match="Missing files"):
                ev.verify_production_release(root, pem, signed=False, version=2)
        finally:
            (root / name).write_bytes(raw)
    for name in ("phase4_predict.py", launch.STATEMENT, "F1/GSM9824666_k6/meta.json", "evidence/offline_tests.txt"):
        raw = (root / name).read_bytes()
        try:
            (root / name).write_bytes(raw + b"\n")
            with pytest.raises(ValueError, match="executing code|did not sign|changed|passing tests|Digest mismatch"):
                if name.startswith("evidence"):
                    ev.verify_production_release(root, pem, signed=False, version=2)
                release.main(world["command"])
        finally:
            (root / name).write_bytes(raw)
    assert release.main(world["command"])["production"] == world["summary"]["production"]


# ---------------------------------------------------------------- assembler units


MARK = f"$ python -m pytest\n{release.BYTES}{'1' * 64}\n"


@pytest.mark.parametrize("last", [
    "9 passed, 1 skipped in 2.00s", "8 passed, 1 failed in 2.00s", "9 passed, 2 deselected in 1.00s", "0 passed in 1.00s",
    "no tests ran in 0.01s", "9 passed, 1 xfailed in 1.00s", "9 passed in 1.00s\nerror", ""])
def test_report_refuses_anything_but_passes(last):
    with pytest.raises(release.ReleaseError, match="passing tests only"):
        release.parse_report((MARK + last).encode(), "offline_tests")


def test_report_counts_and_code():
    assert release.parse_report((MARK + "...\n9 passed, 1 warning in 61.00s (0:01:01)\n").encode(), "x") == (9, "1" * 64)
    for text in ("9 passed in 1.00s\n", MARK + MARK + "9 passed in 1.00s\n"):
        with pytest.raises(release.ReleaseError, match="names no tested code"):
            release.parse_report(text.encode(), "x")


def test_evidence_refuses_a_failed_or_skipped_group(tmp_path, monkeypatch):
    monkeypatch.setattr(release, "_code_bytes", lambda folder: "1" * 64)
    (tmp_path / "t").mkdir()
    (tmp_path / "t/test_ok.py").write_text("def test_a(): pass\n")
    (tmp_path / "t/test_skip.py").write_text("import pytest\ndef test_a(): pass\ndef test_b(): pytest.skip('x')\n")
    (tmp_path / "t/test_bad.py").write_text("def test_a(): assert 0\n")
    (tmp_path / "t/test_write.py").write_text("def test_a(): open('left.txt', 'w').close()\n")
    tests = dict.fromkeys(ev.EVIDENCE, ("test_ok.py",))
    assert release.run_evidence(tmp_path / "t", tmp_path / "ok", tests) == dict.fromkeys(ev.EVIDENCE, 1)
    for file, message in (("test_skip.py", "passing tests only"), ("test_bad.py", "failed with exit code 1"),
                          ("test_write.py", "changed the folder")):
        with pytest.raises(release.ReleaseError, match=message):
            release.run_evidence(tmp_path / "t", tmp_path / file, dict(tests, restart_checks=(file,)))


def test_environment_lock():
    installed = {"numpy": "1.26.4", "torch": "2.9.1+cu129", "Py_Yaml": "6.0", "local.pkg": "0.1", "tool": "3.0"}
    freeze = ("# comment\nnumpy==1.26.4\ntorch @ file:///opt/wheels/torch.whl\npy-yaml==6.0\n"
              "# Editable install with no version control (local-pkg==0.1)\n-e /opt/local\n"
              "-e git+https://example.invalid/tool.git@abc#egg=tool\n")
    text = release.environment_lock(freeze, installed)
    assert text.splitlines()[1:] == ["local-pkg==0.1", "numpy==1.26.4", "py-yaml==6.0", "tool==3.0", "torch==2.9.1+cu129"]
    for bad, message in [("numpy==1.26.4\n", "pin numpy and torch"), (freeze + "numpy==1.26.4\n", "repeats"),
                         (freeze.replace("1.26.4", "1.0"), "changed after"), (freeze + "other==1.0\n", "not installed"),
                         (freeze + "numpy>=1\n", "unpinned"), ("-e /opt/local\n" + freeze, "unpinned")]:
        with pytest.raises(release.ReleaseError, match=message):
            release.environment_lock(bad, installed)


def test_execution_needs_an_exact_image_and_matching_torch(tmp_path):
    runtime = dict(python="3.11", torch="2.9.1+cu129", cuda="12.9", gpu="A100")
    images.write_json(tmp_path / "external_models.json", dict(revisions={"stpath": "1" * 64}))
    images.write_json(tmp_path / "environment.lock.json", {})
    (tmp_path / "environment.lock").write_bytes(b"torch==2.9.1\n")
    obj = release.write_execution(tmp_path, {"torch": "2.9.1"}, runtime, IMAGE, [" a ", ""])
    assert obj["torch"] == "2.9.1" and obj["torch_build"] == "2.9.1+cu129" and obj["commands"] == ["a"]
    for versions, image, commands, message in [
        ({"torch": "2.8.0"}, IMAGE, ["a"], "torch differs"), ({"torch": "2.9.1"}, IMAGE, [" "], "exact commands"),
        ({"torch": "2.9.1"}, "family/pytorch-2-9", ["a"], "boot image"), ({"torch": "2.9.1"}, None, ["a"], "boot image")]:
        with pytest.raises(release.ReleaseError, match=message):
            release.write_execution(tmp_path, versions, runtime, image, commands)
