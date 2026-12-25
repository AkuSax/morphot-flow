"""Offline tests of the Phase 3B launcher. Google Cloud, systemd and shutdown are faked."""

import base64
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path
from unittest.mock import Mock

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import launch_phase3b_vm as launcher
import manifest as lock
import phase3b_curves as curves
import phase3b_pseudobulk as bulk
import run

CODE = "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd"
JOBS = HERE.parents[3] / "tools" / "ops_dashboard" / "jobs.json"
SCRIPT = HERE / "vm_phase3b_startup.sh"
REQUIRED = {
    "run.py", "models.py", "metrics.py", "learning_curves.py", "manifest.py",
    "MANIFEST_V1.json", "phase3b_curves.py", "phase3b_pseudobulk.py",
    "build_pseudobulk_splits.py", "pseudobulk_splits.json", "vm_heartbeat.sh",
    "vm_phase3b_startup.sh",
}  # fmt: skip


def find_bash():
    git = shutil.which("git")  # On Windows, plain bash can be WSL.
    if os.name == "nt" and git:
        for parent in Path(git).parents:
            if (parent / "bin/bash.exe").exists():
                return str(parent / "bin/bash.exe")
    return shutil.which("bash")


def unpack(script):
    blob = script.split("<<'PAYLOAD' | tar xz\n")[1].split("\nPAYLOAD\n")[0]
    return tarfile.open(fileobj=io.BytesIO(base64.b64decode(blob)), mode="r:gz")


# Bundle


def test_phase3_code_is_unchanged():
    assert run.code_hash() == CODE == curves.PHASE3_CODE


def test_bundle_is_complete_small_and_lf():
    script = launcher.startup()
    print(f"startup script: {len(script)} bytes")
    assert len(script.encode()) < 256 * 1024
    assert "\r" not in script
    with unpack(script) as archive:
        assert set(archive.getnames()) == REQUIRED and len(archive.getnames()) == len(REQUIRED)
        for name in REQUIRED:
            payload = archive.extractfile(name).read()
            assert b"\r\n" not in payload
            assert payload == (HERE / name).read_bytes().replace(b"\r\n", b"\n")
    assert b"\r" not in SCRIPT.read_bytes()


def test_size_limit_is_enforced(monkeypatch):
    monkeypatch.setattr(launcher.base64, "b64encode", lambda b: b"x" * 256 * 1024)
    with pytest.raises(ValueError, match="too large"):
        launcher.startup()


def test_bundle_runs_on_its_own(tmp_path):
    """The VM has only these files. Imports, locks and versions must work there."""
    with unpack(launcher.startup()) as archive:
        archive.extractall(tmp_path)
    code = (
        "import phase3b_curves as c, phase3b_pseudobulk as b\n"
        "cfg, protocol = b.load_locked()\n"
        "print(b.phase3.code_hash(), c.version(), b.version(protocol))"
    )
    r = subprocess.run(
        [sys.executable, "-B", "-c", code], cwd=tmp_path, capture_output=True, text=True, timeout=300
    )
    assert r.returncode == 0, r.stderr
    _, protocol = bulk.load_locked()
    assert r.stdout.split() == [CODE, curves.version(), bulk.version(protocol)]


@pytest.mark.parametrize("stage", launcher.STAGES)
def test_stage_reaches_the_vm(stage):
    script = launcher.startup(stage)
    assert f"--setenv=PHASE3B_STAGE={stage} bash vm_phase3b_startup.sh" in script
    assert "systemd-run --unit=phase3b --working-directory=/opt/phase3b" in script


# CLI


def cli(monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", ["x", "--zone", "z", *args])
    return launcher.main()


@pytest.fixture
def cloud(monkeypatch):
    """Scripted gcloud replies (code, stdout, stderr). The last describe reply repeats."""
    monkeypatch.setattr(launcher.time, "sleep", lambda s: None)

    def install(describe=((1, "", "was not found"),), **replies):
        calls, describe = [], list(describe)
        replies = dict(dict(create=(0, "123\n", ""), delete=(0, "", ""), cat=(0, "", "")), **replies)

        def fake(cmd, **_):
            calls.append(cmd)
            assert len(calls) < 60, "looping"
            verb = next(v for v in ("describe", "delete", "cat", "create") if v in cmd)
            reply = replies.get(verb) or (describe.pop(0) if len(describe) > 1 else describe[0])
            return Mock(returncode=reply[0], stdout=reply[1], stderr=reply[2])

        monkeypatch.setattr(launcher.subprocess, "run", fake)
        return calls

    return install


RUNNING, STOPPED = (0, "123 RUNNING\n", ""), (0, "123 TERMINATED\n", "")
EXPIRED = (1, "", "Reauthentication failed. cannot prompt during non-interactive execution.")


def result(rc, vm="123"):
    return 0, json.dumps(dict(rc=rc, vm_id=vm)), ""


def verbs(calls):
    return [next(v for v in ("describe", "delete", "cat", "create") if v in c) for c in calls]


@pytest.mark.parametrize("stage", launcher.STAGES)
def test_dry_run_calls_nothing(monkeypatch, cloud, capsys, stage):
    calls = cloud()
    assert cli(monkeypatch, "--stage", stage) == 0
    assert calls == []
    out = capsys.readouterr().out
    assert out.startswith("Dry run")
    for flag in (
        "morphot-p3b-gpu", "--machine-type=a2-highgpu-1g", "--provisioning-model=STANDARD",
        "--max-run-duration=6h", "--instance-termination-action=DELETE",
        "--boot-disk-auto-delete", "--boot-disk-size=150GB", "--no-restart-on-failure",
    ):  # fmt: skip
        assert f"'{flag}'" in out


def test_cli_choices(monkeypatch, cloud, capsys):
    cloud()
    assert cli(monkeypatch, "--machine", "a2-ultragpu-1g") == 0
    assert "--machine-type=a2-ultragpu-1g" in capsys.readouterr().out
    for bad in (["--stage", "x"], ["--machine", "n1-standard-1"]):
        with pytest.raises(SystemExit):
            cli(monkeypatch, *bad)
    with pytest.raises(ValueError):
        launcher.startup("x")


# Supervision


@pytest.mark.parametrize(
    "cat,expected",
    [
        (result(0), 0), (result(1), 1), (result(143), 143), (result(0, vm="999"), 70),
        ((1, "", "404"), 70), ((0, "junk", ""), 70), (EXPIRED, 77),
    ],
)  # fmt: skip
def test_launch_returns_the_result_of_its_own_vm(monkeypatch, cloud, cat, expected):
    calls = cloud([RUNNING, STOPPED], cat=cat)
    assert cli(monkeypatch, "--launch", "--stage", "curves") == expected
    assert verbs(calls)[:4] == ["create", "describe", "describe", "delete"]
    assert all("morphot-p3b-gpu" in c for c in calls[:4])
    assert "--delete-disks=all" in calls[3]
    assert launcher.ROOT + "/exit_status.json" in calls[4]


def test_expired_login_prints_how_to_resume(monkeypatch, cloud, capsys):
    cloud([RUNNING, EXPIRED])
    assert cli(monkeypatch, "--launch") == 77
    err = capsys.readouterr().err
    assert "gcloud auth login" in err
    assert "launch_phase3b_vm.py --zone z --supervise 123" in err
    calls = cloud([STOPPED], cat=result(0))
    assert cli(monkeypatch, "--supervise", "123") == 0
    assert verbs(calls) == ["describe", "delete", "cat"]


def test_outages_failed_create_and_foreign_vm(monkeypatch, cloud):
    blip = (1, "", "connection reset")
    cloud([blip] * 9 + [RUNNING] + [blip] * 9 + [STOPPED], cat=result(0))
    assert cli(monkeypatch, "--supervise", "123") == 0
    assert len(cloud([blip])) == 0 and cli(monkeypatch, "--supervise", "123") == 75
    calls = cloud(create=(1, "", "ZONE_RESOURCE_POOL_EXHAUSTED"))
    assert cli(monkeypatch, "--launch") == 1 and verbs(calls) == ["create"]
    cloud(create=EXPIRED)
    assert cli(monkeypatch, "--launch") == 77
    calls = cloud([STOPPED])
    with pytest.raises(RuntimeError, match="ownership"):
        cli(monkeypatch, "--supervise", "456")
    assert verbs(calls) == ["describe"]


# Startup script, run for real with fake commands

FAKES = {
    "gcloud": """echo "$*" >>"$FAKE/calls"
case "$*" in *"rsync"*"--exclude"*) [ -z "${SYNC_FAILS:-}" ] || exit 1 ;; esac
local_path() { case "$1" in gs://*) echo "$FAKE/gcs/${1#gs://}" ;; *) echo "$1" ;; esac; }
from=$(local_path "${@: -2:1}"); to=$(local_path "${!#}")
case "$2" in
cp) mkdir -p "$(dirname "$to")"; cp "$from" "$to" ;;
rsync) [ -d "$from" ] || exit 1; mkdir -p "$to"; cp -r "$from/." "$to/" ;;
esac""",
    # Like the real one: starts the command detached and returns.
    "systemd-run": """echo "$*" >>"$FAKE/systemd"
while [[ "$1" == --* ]]; do shift; done
( "$@" >/dev/null 2>&1 & echo $! >"$FAKE/unit_pid" )""",
    "systemctl": '[ -f "$FAKE/unit_pid" ] && kill "$(cat "$FAKE/unit_pid")" 2>/dev/null; rm -f "$FAKE/unit_pid"',
    "nvidia-smi": "echo 50",
    "curl": "echo 12345",
    "shutdown": 'echo "$*" >"$FAKE/shutdown"',
    "setsid": 'exec "$@"',
    "nohup": 'exec "$@"',
    "sleep": '[ "$1" = 30 ] && exec /usr/bin/sleep 5; exec /usr/bin/sleep 0.1',
    # A worker records its arguments, settings, restored files and stage, then ends.
    "python3": """case "$*" in
*torch.cuda*) exit "${CUDA_RC:-0}" ;;
"- "*phase3_inputs.json*) cat >/dev/null; echo pinned >>"$FAKE/pinned"; exit "${PIN_RC:-0}" ;;
"- "*) exec "$REAL_PYTHON" "$@" ;;
*phase3b_*) ;;
*) exit 0 ;;
esac
/usr/bin/sleep 0.3
echo "$*" >>"$FAKE/workers"
cat "$HB_DIR/stage" >>"$FAKE/stages"
echo "$PYTORCH_ALLOC_CONF $OPENBLAS_NUM_THREADS $MKL_NUM_THREADS" >"$FAKE/settings"
find out -type f | sort >"$FAKE/restored"
while [ $# -gt 0 ]; do [ "$1" = --out ] && out=$2; shift; done
mkdir -p "$out"; echo '{}' >"$out/new.json"
case "$out" in *curves_bench) echo '{"parity_max": '"${PARITY:-3e-15}"'}' >"$out/phase3b_benchmark.json" ;; esac
[ -z "${HANG:-}" ] || { touch "$FAKE/hanging"; exec /usr/bin/sleep 20; }
[ "$(basename "$out")" != "${FAIL_STAGE:-}" ] || exit 3""",
}
ORDER = ["pseudobulk", "curves_bench", "curves"]


@pytest.fixture
def box(tmp_path):
    work = tmp_path / "phase3b"
    work.mkdir()
    for name in ("vm_phase3b_startup.sh", "vm_heartbeat.sh"):
        shutil.copy(HERE / name, work)
    (tmp_path / "bin").mkdir()
    for name, body in FAKES.items():
        path = tmp_path / "bin" / name
        path.write_text("#!/bin/bash\n" + body + "\n", newline="\n")
        path.chmod(0o755)
    gcs = tmp_path / "gcs/agrosbio-morphot-data/experiments"
    (gcs / "phase3_pilot").mkdir(parents=True)
    (gcs / "phase3_pilot/inputs.json").write_text("{}")
    env = dict(
        os.environ, FAKE=tmp_path.as_posix(), HB_DIR=(tmp_path / "hb").as_posix(),
        PHASE3B_DIR=work.as_posix(), REAL_PYTHON=Path(sys.executable).as_posix(),
    )  # fmt: skip

    def execute(body="bash phase3b/vm_phase3b_startup.sh", **extra):
        head = (
            'cd "$FAKE"; [ -x /usr/bin/cygpath ] && FAKE=$(cygpath -u "$FAKE")\n'
            'export PATH="$FAKE/bin:$PATH"\n'
        )
        (tmp_path / "t.sh").write_text(head + body, newline="\n")
        return subprocess.run(
            [find_bash(), str(tmp_path / "t.sh")], env=dict(env, **extra),
            capture_output=True, text=True, timeout=110,
        )  # fmt: skip

    execute.root, execute.work, execute.tmp = gcs / "phase3b", work, tmp_path
    yield execute
    execute("systemctl stop x")


def ended(box, r, rc):
    """The checks that hold for every end of the script."""
    log = (box.work / "logs/startup.log").read_text()
    assert r.returncode == rc, log + r.stderr
    status = json.loads((box.root / "exit_status.json").read_text())
    assert (status["rc"], status["vm_id"]) == (rc, "12345")
    assert re.fullmatch(r"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ", status["utc_ts"])
    assert (box.root / "PHASE3B_FAILED").exists() == (rc != 0)
    assert (box.tmp / "shutdown").read_text().strip() == "-h now"
    beat = json.loads((box.root / "heartbeat.json").read_text())
    assert beat["stage"] == ("failed" if rc else "finished")
    assert "Heartbeat" not in log


def lines(box, name):
    path = box.tmp / name
    return path.read_text().splitlines() if path.exists() else []


@pytest.mark.parametrize("stage", launcher.STAGES)
def test_startup_runs_the_requested_stages(box, stage):
    ended(box, box(PHASE3B_STAGE=stage), 0)
    want = ORDER if stage == "all" else [stage]
    assert lines(box, "stages") == want
    workers = [w.split() for w in lines(box, "workers")]
    assert [w[w.index("--out") + 1] for w in workers] == ["out/" + s for s in want]
    assert all(w[0] == "-u" and w[-2:] == ["--device", "cuda"] for w in workers)
    assert all((box.root / s / "new.json").exists() for s in want)
    assert lines(box, "settings") == ["expandable_segments:True 1 1"]
    assert "Restart=always" in (box.tmp / "systemd").read_text()


def test_worker_commands_parse(box, monkeypatch):
    """The real command lines must pass the real parsers."""
    assert box().returncode == 0
    assert "--fold 1 --repeats 1" in lines(box, "workers")[1]
    seen = []
    monkeypatch.setattr(bulk, "run_locked", lambda out, device: seen.append((str(out), device)) or {})
    monkeypatch.setattr(bulk, "render", lambda report: "")
    monkeypatch.setattr(curves, "load_development", lambda cfg, inputs, sha: (inputs.name, sha))
    monkeypatch.setattr(
        curves, "run_all_curves",
        lambda cfg, data, out, device, folds: seen.append((cfg, data, device, folds)) or dict(total={}),
    )  # fmt: skip
    monkeypatch.setattr(
        curves, "benchmark_one",
        lambda cfg, data, device, fold, repeats: seen.append((cfg, data, device, fold, repeats)) or dict(parity_ok=True),
    )  # fmt: skip
    monkeypatch.setattr(curves.phase3, "atomic", lambda path, obj: None)
    for command in lines(box, "workers"):
        _, name, *args = command.split(" ")
        {"phase3b_pseudobulk.py": bulk, "phase3b_curves.py": curves}[name].main(args)
    inputs = "phase3_inputs.json", curves.PHASE3_INPUTS
    assert seen == [
        (str(Path("out/pseudobulk")), "cuda"), (*inputs, "cuda", 1, 1), (*inputs, "cuda", None),
    ]  # fmt: skip


@pytest.mark.parametrize("k", range(3))
def test_failed_stage_stops_the_run(box, k):
    ended(box, box(FAIL_STAGE=ORDER[k]), 3)
    assert lines(box, "stages") == ORDER[: k + 1]
    assert (box.root / ORDER[k] / "new.json").exists()


@pytest.mark.parametrize("fault", ["CUDA_RC", "PIN_RC"])
def test_setup_failures_are_reported(box, fault):
    ended(box, box(**{fault: "1"}), 1)
    assert lines(box, "workers") == []


@pytest.mark.parametrize("parity,rc", [("1e-12", 0), ("1.1e-12", 1), ("NaN", 1)])
def test_curves_need_benchmark_parity(box, parity, rc):
    ended(box, box(PARITY=parity), rc)
    assert lines(box, "stages") == (ORDER[:2] if rc else ORDER)


def pin_inputs(monkeypatch, source, target, trust=True):
    """Run the embedded script. The true inputs.json is not stored locally."""
    code = SCRIPT.read_text().split("<<'PIN_INPUTS'\n")[1].split("\nPIN_INPUTS\n")[0]
    assert f'EXPECTED = "{curves.PHASE3_INPUTS}"' in code
    if trust:
        code = code.replace(curves.PHASE3_INPUTS, lock.digest(lock.read(source)))
    monkeypatch.setattr(sys, "argv", ["-", str(source), str(target)])
    exec(compile(code, "pin_inputs", "exec"), {})


def test_pseudobulk_inputs_are_pinned(tmp_path, monkeypatch):
    cfg, protocol = bulk.load_locked()
    # The key format of run.download, for all 389 sections.
    known = {
        f"{cfg['cache']}sections/{r['id']}/{name}": f"{r['id']} {name}"
        for r in cfg["rows"]
        for name in ("meta.json", "features.npz", "units.npz", r["id"] + ".h5ad")
    }
    source, target = tmp_path / "phase3_inputs.json", tmp_path / "pseudobulk/inputs.json"
    source.write_text(json.dumps(known))
    with pytest.raises(SystemExit, match="hash mismatch"):
        pin_inputs(monkeypatch, source, target, trust=False)
    assert not target.exists()

    pin_inputs(monkeypatch, source, target)
    ids = {r["id"] for s in protocol["splits"].values() for role in bulk.pb.ROLES for r in s[role]}
    found = lock.read(target)
    assert len(ids) == 66 and len(found) == 264
    assert found == {k: v for k, v in known.items() if k.split("/")[-2] in ids}
    pin_inputs(monkeypatch, source, target)  # An equal restored file is kept.
    assert lock.read(target) == found

    # The runner refuses a changed download before it trains.
    changed = dict(found, **{next(iter(found)): "changed"})
    monkeypatch.setattr(bulk, "download", lambda *a: ({}, changed))
    monkeypatch.setattr(bulk, "execute", lambda *a: pytest.fail("trained"))
    with pytest.raises(ValueError, match="Cache changed"):
        bulk.run_locked(target.parent, "cpu")

    target.write_text(json.dumps(changed))
    with pytest.raises(SystemExit, match="differs from the pinned"):
        pin_inputs(monkeypatch, source, target)
    del known[next(iter(found))]
    source.write_text(json.dumps(known))
    with pytest.raises(SystemExit, match="264 files"):
        pin_inputs(monkeypatch, source, target)


def test_unknown_stage(box):
    r = box(PHASE3B_STAGE="x")
    assert r.returncode == 64
    assert json.loads((box.root / "exit_status.json").read_text())["rc"] == 64


def test_unsaved_results_are_a_failure(box):
    ended(box, box(SYNC_FAILS="1"), 74)


def test_stopped_unit_is_not_a_success(box):
    """The lifetime limit stops the unit with SIGTERM. That must not read as exit code 0."""
    body = """bash phase3b/vm_phase3b_startup.sh & job=$!
for _ in $(seq 1 300); do [ -f hanging ] && break; /usr/bin/sleep 0.1; done
/usr/bin/sleep 0.5; kill -TERM $job; wait $job"""
    ended(box, box(body, HANG="1"), 143)


def test_resume_restores_real_checkpoint_paths(box):
    old = ["pseudobulk/done/Bowel_0_base.json", "pseudobulk/inputs.json", "curves/curves3b/0_donors.json"]
    for name in old:
        (box.root / name).parent.mkdir(parents=True, exist_ok=True)
        (box.root / name).write_text("{}")
    ended(box, box(PHASE3B_STAGE="pseudobulk"), 0)
    assert lines(box, "pinned") == ["pinned"]
    assert set(lines(box, "restored")) == {"out/" + name for name in old}


def test_no_bare_wait_and_matching_names():
    text = SCRIPT.read_text()
    assert not re.search(r"^\s*wait\s*(#.*)?$", text, re.M)
    assert re.search(r"^root=(\S+)$", text, re.M)[1] == launcher.ROOT


# Dashboard entry


def test_job_counts_exactly_the_checkpoints(tmp_path, monkeypatch):
    job = next(j for j in json.loads(JOBS.read_text())["jobs"] if j["id"] == "phase3b_run")
    assert job["vm"] == launcher.VM_NAME
    watch = job["watch"]
    assert watch["heartbeat_uri"] == launcher.ROOT + "/heartbeat.json"
    assert watch["exit_status_uri"] == launcher.ROOT + "/exit_status.json"
    assert watch["failed_uri"] == launcher.ROOT + "/PHASE3B_FAILED"

    cfg, protocol = bulk.load_locked()
    out = Path("pseudobulk")
    names = {bulk.cell_path(out, "done", c, ".json").as_posix() for c in bulk.cells(protocol)}
    # Let the real runner choose its curve paths.
    written = []
    monkeypatch.setattr(curves, "Fold", lambda *a: None)
    monkeypatch.setattr(
        curves, "run_design",
        lambda fold, design: dict(fits=[], fallback_sections=[], timing=dict(fit_sec=0, n_fits_executed=0)),
    )  # fmt: skip
    monkeypatch.setattr(curves, "check_complete", lambda *a: None)
    monkeypatch.setattr(
        curves.phase3, "write_checkpoint",
        lambda path, obj, *a: written.append(path) or lock.HERE and path.parent.mkdir(parents=True, exist_ok=True)
        or path.write_text(json.dumps(obj)),
    )  # fmt: skip
    monkeypatch.setattr(curves.phase3, "read_checkpoint", lambda path, *a: lock.read(path))
    curves.run_all_curves(cfg, [], tmp_path / "curves")
    names |= {p.relative_to(tmp_path).as_posix() for p in written}
    assert len(names) == job["total"] == 39

    sys.path.insert(0, str(JOBS.parent))
    import collectors

    rx = collectors.glob_rx(job["uri"])
    others = [
        "heartbeat.json", "exit_status.json", "PHASE3B_FAILED", "logs/startup.log",
        "pseudobulk/inputs.json", "pseudobulk/pseudobulk_report.json",
        "pseudobulk/predictions/Bowel_0_base.npz", "curves/curves3b_summary.json",
        "curves_bench/phase3b_benchmark.json",
    ]  # fmt: skip
    assert all(rx.match(f"{launcher.ROOT}/{n}") for n in names)
    assert not any(rx.match(f"{launcher.ROOT}/{n}") for n in others)
