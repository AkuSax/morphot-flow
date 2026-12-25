"""Tests for the Phase 3B sensitivity curves and their launcher. CPU only, no network."""

import json
import re
import shutil
import subprocess
import sys

import numpy as np
import pytest
import torch

import launch_phase3b_sens_vm as launcher
import learning_curves as lc
import manifest as lock
import metrics as m
import phase3b_curves as b
import phase3b_curves_sensitivity as s
import run as phase3
import test_launch_phase3b_vm as fakes

CODE = "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd"
FROZEN = {
    name: (lock.HERE / name).read_bytes()
    for name in (
        "manifest.py", "run.py", "metrics.py", "learning_curves.py", "models.py",
        "MANIFEST_V1.json", "phase3b_curves.py", "phase3b_pseudobulk.py",
        "launch_phase3_vm.py", "launch_phase3b_vm.py",
    )
}  # fmt: skip
SCRIPT = lock.HERE / "vm_phase3b_sens_startup.sh"
PAIRS = [(k, rep) for k in s.DEV_FOLDS for rep in range(s.REPEATS)]


@pytest.fixture(scope="module")
def world():
    return b.synthetic(spots=130)


@pytest.fixture(scope="module")
def folds(world):
    cfg, data = world
    return [b.Fold(cfg, data, split, "cpu") for split in s.dev_splits(cfg)]


@pytest.fixture(scope="module")
def finished(world, tmp_path_factory):
    out = tmp_path_factory.mktemp("finished")
    return out, s.run_all(*world, out)


@pytest.fixture(scope="module")
def locked():
    """Every draw of the locked manifest, from metadata only."""
    cfg = lock.load()
    rows, n = cfg["rows"], [r["n"] for r in cfg["rows"]]
    out = {}
    for fold, train, val, _ in s.dev_splits(cfg):
        idx = np.repeat(train, [n[i] for i in train])
        pool = b.Pool(None, None, *b.labels(rows, idx), None)
        draws = {
            d: {(rep, size): (ix, mask) for rep, size, ix, mask in s.source_draws(pool, len(cfg["panel"]), d)}
            for d in s.SIZES
        }
        out[fold] = pool, [rows[i] for i in val], draws
    return cfg, out


# Locked manifest


def test_code_is_pinned():
    assert phase3.code_hash() == CODE == b.PHASE3_CODE
    assert b.version() == s.PHASE3B_CODE
    s.version()


def test_locked_scope(locked):
    cfg, out = locked
    assert tuple(out) == s.DEV_FOLDS == (0, 1, 2)
    assert (cfg["steps"], s.REPEATS) == (2000, 10)
    for pool, val, draws in out.values():
        assert all(len(d) == 20 for d in draws.values())
        used = {r["fold"] for r in cfg["rows"] if r["component_id"] in set(pool.ids)}
        assert not used & set(cfg["holdout"])
    labelled = {}
    for r in cfg["rows"]:
        if r["donor"] and r["fold"] in s.DEV_FOLDS:
            labelled[r["donor"]] = labelled.get(r["donor"], 0) + r["n"]
    assert min(labelled.values()) >= 303


@pytest.mark.parametrize("fold,rep", PAIRS)
def test_locked_matched_draws(locked, fold, rep):
    pool, val, draws = locked[1][fold]
    low, high = [draws["donors_matched"][rep, n][0] for n in (4, 8)]
    for idx, spots in ((low, 128), (high, 64)):
        assert len(idx) == len(set(idx.tolist())) == 512
        donors, counts = np.unique(pool.donors[idx].astype(str), return_counts=True)
        assert len(donors) == 512 // spots and set(counts) == {spots}
        assert not set(pool.components[idx]) & {r["component_id"] for r in val}
        assert not set(donors) & {r["donor"] for r in val if r["donor"]}
    components = [set(pool.components[idx]) for idx in (low, high)]
    assert components[0] == components[1] and len(components[0]) == (3, 4, 4)[fold]
    assert set(pool.donors[low]) < set(pool.donors[high])
    # The four shared donors contribute half of their 128 spots to the larger arm.
    assert len(set(low) & set(high)) == 4 * 64


@pytest.mark.parametrize("fold,rep", PAIRS)
def test_locked_coverage_masks(locked, fold, rep):
    pool, _, draws = locked[1][fold]
    masks = {n: draws["coverage_connected"][rep, n][1] for n in (2, 4)}
    assert (masks[2] <= masks[4]).all() and (masks[2] < masks[4]).any()
    for n, mask in masks.items():
        rng = np.random.default_rng(rep)
        k, g = mask.shape
        want = (rng.permutation(k)[:, None] - rng.permutation(g)) % k < n
        assert np.array_equal(mask, want) and set(mask.sum(0)) == {n}
        graph = b.connectivity(mask)[0]
        assert graph["connected"] is True and graph["n_components"] == 1


def test_locked_component_shares(locked):
    """The component sets match, but a component with one donor gives half as many spots."""
    for fold, (pool, _, draws) in locked[1].items():
        shift = [
            s.composition_shift(*(s.allocation(pool, draws["donors_matched"][rep, n][0]) for n in (4, 8)))
            for rep in range(s.REPEATS)
        ]
        print(fold, shift)
        assert set(shift) <= {0.125, 0.25}


# Engine on synthetic data


def test_draws_are_reproducible_and_differ(folds):
    a, c = [[i for *_, i in s.matched_draws(folds[0].pool)] for _ in range(2)]
    assert all(np.array_equal(u, v) for u, v in zip(a, c))
    assert len({tuple(sorted(i)) for i in a}) == len(a)


def test_small_donors_are_not_eligible(folds):
    pool = folds[0].pool
    victim = next(d for d in pool.donors if d)
    drop = np.flatnonzero(pool.donors == victim)[127:]
    keep = np.setdiff1d(np.arange(len(pool.donors)), drop)
    cut = b.Pool(None, None, pool.components[keep], pool.donors[keep], None)
    assert all(victim not in set(cut.donors[i]) for *_, i in s.matched_draws(cut))
    few = np.isin(pool.components, pool.ids[:2])
    with pytest.raises(ValueError, match="Too few"):
        list(s.matched_draws(b.Pool(None, None, pool.components[few], pool.donors[few], None)))


def reference(fold, i, design, repeats):
    """Unshared models.fit and NumPy scoring of one section."""
    pool, cfg = fold.pool, fold.cfg
    for rep, size, idx, mask in s.source_draws(pool, len(cfg["panel"]), design, repeats):
        ix = np.arange(len(pool.c)) if idx is None else idx
        visible = torch.as_tensor(mask[pool.code[ix]])
        c = pool.c[ix]
        query = torch.as_tensor(fold.data[i][0], dtype=torch.float32)
        pred = b.net.fit(pool.x[ix], c, query, "mult", cfg["steps"], rep, visible=visible).numpy()
        truth = fold.data[i][1]
        q = m.fractions(pred[truth.sum(1) > 0])
        out = b.score_numpy(truth, pred, pool.ref)
        out.update(mean_max_q=q.max(1).mean(), mean_entropy=-(q * np.log(q)).sum(1).mean())
        yield out


@pytest.mark.parametrize("design", s.SIZES)
@pytest.mark.parametrize("torch_scoring", [False, True])
def test_end_to_end_parity(folds, design, torch_scoring, monkeypatch):
    # True selects the CUDA scoring path, here on CPU tensors.
    monkeypatch.setattr(phase3, "use_torch_scoring", lambda device: torch_scoring)
    for fold in folds:
        obj = s.run_design(fold, design, 2)
        assert obj["timing"]["n_fits_executed"] == 4
        assert not any(f["numpy_fallbacks"] for f in obj["fits"])
        for low, high in s.arms(obj):
            s.check_pair(design, low, high)
        for j, i in enumerate(fold.val):
            for f, want in zip(obj["fits"], reference(fold, i, design, 2), strict=True):
                got = f["scores"][j]
                assert got["section"] == fold.cfg["rows"][i]["id"]
                assert max(abs(got[k] - want[k]) for k in s.FIELDS) <= b.TOLERANCE


@pytest.mark.skipif(not torch.cuda.is_available(), reason="needs CUDA")
def test_cuda_parity(world):
    assert s.benchmark_one(*world, "cuda")["parity_ok"]


def test_overlap_stops_the_run(world):
    cfg, data = world
    fold, train, val, _ = s.dev_splits(cfg)[0]
    rows = [dict(r) for r in cfg["rows"]]
    rows[val[0]]["donor"] = next(rows[i]["donor"] for i in train if rows[i]["donor"])
    leaky = b.Fold(dict(cfg, rows=rows), data, (fold, train, val), "cpu")
    with pytest.raises(ValueError, match="overlaps"):
        s.run_design(leaky, "donors_matched", 1)


def test_holdout_is_never_read(world, tmp_path):
    cfg, data = world
    data = [None if r["fold"] in cfg["holdout"] else d for r, d in zip(cfg["rows"], data)]
    assert None in [d if d is None else 0 for d in data]
    s.run_all(cfg, data, tmp_path)
    for k in cfg["holdout"]:
        with pytest.raises(ValueError, match="Development folds"):
            s.dev_splits(cfg, [k])
    with pytest.raises(ValueError, match="Holdout"):
        s.dev_splits(dict(cfg, holdout=[2, 3]))


# Checkpoints and summary


def test_atomic_resume(world, finished, tmp_path, monkeypatch):
    cfg, data = world
    out = tmp_path / "out"
    shutil.copytree(finished[0], out)
    paths = sorted((out / "sens3b").iterdir())
    assert [p.name for p in paths] == sorted(f"{k}_{d}.json" for k in range(3) for d in s.SIZES)
    before = {p: p.read_bytes() for p in paths}
    again = s.run_all(cfg, None, out)
    assert all(c["resumed"] for c in again["checkpoints"])
    assert again["designs"] == finished[1]["designs"]
    assert sum(c["n_fits_executed"] for c in again["checkpoints"]) == 120

    # An interrupted write leaves only a temporary file. Just that checkpoint is redone.
    lost = out / "sens3b/1_donors_matched.json"
    lost.unlink()
    lost.with_suffix(".tmp").write_text("{")
    with pytest.raises(ValueError, match="Missing"):
        s.run_all(cfg, None, out)
    calls, real = [], s.run_design
    monkeypatch.setattr(s, "run_design", lambda f, d: calls.append((f.fold, d)) or real(f, d))
    report = s.run_all(cfg, data, out)
    assert calls == [(1, "donors_matched")]
    assert report["designs"] == finished[1]["designs"]
    assert all(p.read_bytes() == before[p] for p in paths if p != lost)


def test_bad_checkpoints_stop_the_run(world, finished, tmp_path):
    cfg, _ = world
    shutil.copytree(finished[0], tmp_path / "out")
    path = tmp_path / "out/sens3b/0_donors_matched.json"
    good = path.read_text()

    def attempt(change, match, sign=True):
        obj = json.loads(good)
        change(obj)
        if sign:
            obj.pop("checksum")
            phase3.write_checkpoint(path, obj, cfg, s.version())
        else:
            path.write_text(json.dumps(obj))
        with pytest.raises(ValueError, match=match):
            s.run_all(cfg, None, tmp_path / "out")

    def rename(obj):
        spots = obj["fits"][0]["spots_per_component"]
        spots["other"] = spots.pop(next(iter(spots)))

    def leak(obj):
        component = obj["fits"][0]["scores"][0]["component_id"]
        for f in obj["fits"][:2]:
            f["spots_per_component"][component] = 1

    attempt(lambda o: o["fits"][0]["scores"][0].update(G=9.0), "Invalid checkpoint", sign=False)
    attempt(lambda o: o["fits"].pop(), "Incomplete")
    attempt(rename, "components differ")
    attempt(leak, "overlaps")
    attempt(lambda o: o["fits"][1].update(n_train_rows=511), "not matched")
    attempt(lambda o: o["fits"][1]["graph"].update(connected=False), "Disconnected")


def test_summary_matches_a_direct_calculation(world, finished):
    out, report = finished
    assert lock.read(out / "sens3b_summary.json") == json.loads(json.dumps(report))
    sections = sum(len(split[2]) for split in s.dev_splits(world[0]))
    for design, found in report["designs"].items():
        tree = {}
        for k in s.DEV_FOLDS:
            for f in lock.read(out / f"sens3b/{k}_{design}.json")["fits"]:
                arm = s.SIZES[design].index(f["size"])
                for r in f["scores"]:
                    node = tree.setdefault(r["component_id"], {}).setdefault(r["donor"], {})
                    node.setdefault(r["section"], ([], []))[arm].append(r["G"])
        deltas = [
            np.mean([np.mean([np.mean(h) - np.mean(w) for w, h in d.values()]) for d in c.values()])
            for _, c in sorted(tree.items())
        ]
        got = found["endpoints"]["G"]
        assert found["n_components"] == len(deltas) == 6 and found["n_sections"] == sections
        assert got["delta"] == pytest.approx(np.mean(deltas), abs=1e-12)
        assert got["high"] - got["low"] == pytest.approx(got["delta"], abs=1e-12)
        # Exact two-sided sign flips, enumerated.
        signs = np.array(np.meshgrid(*[[-1, 1]] * 6)).reshape(6, -1)
        sums = abs(np.array(deltas) @ signs)
        assert got["p_sign_flip"] == np.mean(sums >= abs(sum(deltas)) - 1e-12)
        assert got["ci95"][0] <= got["delta"] <= got["ci95"][1]
        assert set(found["endpoints"]) == set(s.FIELDS)


def test_checkpoint_records_the_allocation(finished):
    obj = lock.read(finished[0] / "sens3b/0_donors_matched.json")
    for f in obj["fits"]:
        assert sum(f["spots_per_component"].values()) == 512
        assert set(f["spots_per_donor"].values()) == {s.MATCHED[f["size"]]}
        assert all(0 < r["mean_max_q"] < 1 and r["mean_entropy"] > 0 for r in f["scores"])


def test_code_drift_stops_the_run(world, tmp_path, monkeypatch):
    monkeypatch.setattr(b, "version", lambda: "0" * 64)
    with pytest.raises(ValueError, match="changed"):
        s.run_all(*world, tmp_path)


def test_benchmark_cli(tmp_path, capsys, monkeypatch):
    args = ["--mode", "benchmark_one", "--data", "synthetic", "--device", "cpu", "--out", str(tmp_path)]
    s.main(args)
    report = json.loads(capsys.readouterr().out)
    assert report == lock.read(tmp_path / "sens3b_benchmark.json")
    assert report["parity_ok"] and report["parity_max"] <= 1e-12
    assert report["torch_scored_cases"] == len(report["parity_by_case"]) == 4
    # A scoring error, or a check that never used the torch scorer, fails the run.
    real = b.CurveScorer.score
    monkeypatch.setattr(b.CurveScorer, "score", lambda *a: dict(real(*a), G=real(*a)["G"] + 1e-9))
    with pytest.raises(SystemExit, match="Parity"):
        s.main(args)
    monkeypatch.setattr(b.CurveScorer, "score", real)
    monkeypatch.setattr(b.CurveScorer, "_safe", lambda *a: False)
    with pytest.raises(SystemExit, match="torch cases 0"):
        s.main(args)


@pytest.mark.parametrize("args", ["--mode run --inputs x", "--mode run --out x", "--mode run --out x --data synthetic"])
def test_cli_requires_paths(args):
    with pytest.raises(SystemExit):
        s.main(args.split())


# Launcher


def test_bundle_is_small_and_runs_on_its_own(tmp_path):
    script = launcher.startup()
    print(f"startup script: {len(script)} bytes")
    assert len(script.encode()) < 256 * 1024 and "\r" not in script
    assert b"\r" not in SCRIPT.read_bytes()
    assert "systemd-run --unit=phase3b-sens" in script
    with fakes.unpack(script) as archive:
        assert sorted(archive.getnames()) == sorted(launcher.FILES)
        archive.extractall(tmp_path)
    code = "import phase3b_curves_sensitivity as s; s.lock.load(); print(s.phase3.code_hash(), s.version())"
    r = subprocess.run(
        [sys.executable, "-B", "-c", code], cwd=tmp_path, capture_output=True, text=True, timeout=300
    )
    assert r.returncode == 0, r.stderr
    assert r.stdout.split() == [CODE, s.version()]


def fake_cloud(monkeypatch, *replies):
    calls, replies = [], list(replies)

    def run(cmd, **_):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, *replies.pop(0))

    monkeypatch.setattr(launcher.time, "sleep", lambda sec: None)
    monkeypatch.setattr(launcher.subprocess, "run", run)
    return calls


def cli(monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", ["x", "--zone", "z", *args])
    return launcher.main()


def test_dry_run_calls_nothing(monkeypatch, capsys):
    calls = fake_cloud(monkeypatch)
    assert cli(monkeypatch) == 0 and calls == []
    out = capsys.readouterr().out
    for flag in (
        "morphot-p3b-sens-gpu", "--machine-type=a2-highgpu-1g", "--max-run-duration=3h",
        "--instance-termination-action=DELETE", "--boot-disk-auto-delete", "--no-restart-on-failure",
    ):  # fmt: skip
        assert f"'{flag}'" in out


@pytest.mark.parametrize("rc,vm,expected", [(0, "123", 0), (143, "123", 143), (0, "999", 70)])
def test_launch_deletes_its_vm_and_returns_the_result(monkeypatch, rc, vm, expected):
    status = (0, json.dumps(dict(rc=rc, vm_id=vm)), "")
    calls = fake_cloud(
        monkeypatch, (0, "123\n", ""), (0, "123 RUNNING\n", ""), (0, "123 TERMINATED\n", ""),
        (0, "", ""), status, status, status,
    )  # fmt: skip
    assert cli(monkeypatch, "--launch") == expected
    assert "create" in calls[0] and "delete" in calls[3] and "--delete-disks=all" in calls[3]
    assert all("morphot-p3b-sens-gpu" in c for c in calls[:4])
    assert launcher.ROOT + "/exit_status.json" in calls[4]


# Startup script, run for real with fake commands

FAKES = dict(
    fakes.FAKES,
    gcloud='if [ "$2" = rm ]; then f="${!#}"; rm "$FAKE/gcs/${f#gs://}"; exit; fi\n' + fakes.FAKES["gcloud"],
    python3="""case "$*" in
*torch.cuda*) exit "${CUDA_RC:-0}" ;;
"- "*) exec "$REAL_PYTHON" -B "$@" ;;
*phase3b_curves_sensitivity.py*) ;;
*) exit 0 ;;
esac
/usr/bin/sleep 0.3
echo "$*" >>"$FAKE/workers"
find out -type f | sort >"$FAKE/restored"
mode=$4
echo '{}' >"out/$mode.json"
[ -z "${HANG:-}" ] || { touch "$FAKE/hanging"; exec /usr/bin/sleep 20; }
[ "$mode" != "${FAIL_MODE:-}" ] || exit 3""",
)


@pytest.fixture
def box(tmp_path):
    work = tmp_path / "sens"
    work.mkdir()
    for name in (SCRIPT.name, "vm_heartbeat.sh"):
        shutil.copy(lock.HERE / name, work)
    # The true inputs.json is not stored locally. The hash check itself runs for real.
    (work / "manifest.py").write_text(
        "import json\nread = lambda p: json.loads(p.read_text())\ndigest = lambda x: x['digest']\n"
    )
    (tmp_path / "bin").mkdir()
    for name, body in FAKES.items():
        path = tmp_path / "bin" / name
        path.write_text("#!/bin/bash\n" + body + "\n", newline="\n")
        path.chmod(0o755)
    gcs = tmp_path / "gcs/agrosbio-morphot-data/experiments"
    (gcs / "phase3_pilot").mkdir(parents=True)
    inputs = gcs / "phase3_pilot/inputs.json"
    inputs.write_text(json.dumps(dict(digest=b.PHASE3_INPUTS)))
    env = dict(
        fakes.os.environ, FAKE=tmp_path.as_posix(), HB_DIR=(tmp_path / "hb").as_posix(),
        PHASE3B_SENS_DIR=work.as_posix(), REAL_PYTHON=fakes.Path(sys.executable).as_posix(),
    )  # fmt: skip

    def execute(body=f"bash sens/{SCRIPT.name}", **extra):
        head = (
            'cd "$FAKE"; [ -x /usr/bin/cygpath ] && FAKE=$(cygpath -u "$FAKE")\n'
            'export PATH="$FAKE/bin:$PATH"\n'
        )
        (tmp_path / "t.sh").write_text(head + body, newline="\n")
        return subprocess.run(
            [fakes.find_bash(), str(tmp_path / "t.sh")], env=dict(env, **extra),
            capture_output=True, text=True, timeout=110,
        )  # fmt: skip

    execute.root, execute.work, execute.tmp, execute.inputs = gcs / "phase3b_sens", work, tmp_path, inputs
    yield execute
    execute("systemctl stop x")


def ended(box, r, rc):
    log = (box.work / "logs/startup.log").read_text()
    assert r.returncode == rc, log + r.stderr
    status = json.loads((box.root / "exit_status.json").read_text())
    assert (status["rc"], status["vm_id"]) == (rc, "12345")
    assert (box.root / "SENS_FAILED").exists() == (rc != 0)
    assert (box.tmp / "shutdown").read_text().strip() == "-h now"
    beat = json.loads((box.root / "heartbeat.json").read_text())
    assert beat["stage"] == ("failed" if rc else "finished")


def modes(box):
    return [w.split()[3] for w in fakes.lines(box, "workers")]


def test_startup_success_and_resume(box, monkeypatch):
    old = box.root / "sens3b/0_donors_matched.json"
    old.parent.mkdir(parents=True)
    old.write_text("{}")
    (box.root / "SENS_FAILED").write_text("an earlier VM")
    ended(box, box(), 0)
    assert modes(box) == ["benchmark_one", "run"]
    assert "out/sens3b/0_donors_matched.json" in fakes.lines(box, "restored")
    assert (box.root / "run.json").exists()
    assert "Restart=always" in (box.tmp / "systemd").read_text()
    # The real command lines must pass the real parser.
    seen = []
    monkeypatch.setattr(b, "load_development", lambda cfg, inputs: (inputs.name, "data"))
    monkeypatch.setattr(s, "run_all", lambda *a: seen.append(a) or dict(checkpoints=[]))
    monkeypatch.setattr(s, "benchmark_one", lambda *a: seen.append(a) or dict(parity_ok=True))
    monkeypatch.setattr(phase3, "atomic", lambda path, obj: None)
    for command in fakes.lines(box, "workers"):
        s.main(command.split()[2:])
    loaded = "phase3_inputs.json", "data"
    assert seen == [(*loaded, "cuda", 1), (*loaded, fakes.Path("out"), "cuda")]


@pytest.mark.parametrize("mode,ran", [("benchmark_one", 1), ("run", 2)])
def test_failed_worker_stops_the_run(box, mode, ran):
    ended(box, box(FAIL_MODE=mode), 3)
    assert len(modes(box)) == ran


def test_wrong_inputs_or_no_gpu(box):
    box.inputs.write_text('{"digest": "changed"}')
    ended(box, box(), 1)
    assert "hash mismatch" in (box.work / "logs/startup.log").read_text()
    ended(box, box(CUDA_RC="1"), 1)
    assert modes(box) == []


def test_unsaved_results_are_a_failure(box):
    ended(box, box(SYNC_FAILS="1"), 74)


def test_stopped_unit_exits_143(box):
    body = f"""bash sens/{SCRIPT.name} & job=$!
for _ in $(seq 1 300); do [ -f hanging ] && break; /usr/bin/sleep 0.1; done
/usr/bin/sleep 0.5; kill -TERM $job; wait $job"""
    ended(box, box(body, HANG="1"), 143)


def test_startup_names_match():
    text = SCRIPT.read_text()
    assert not re.search(r"^\s*wait\s*(#.*)?$", text, re.M)
    assert re.search(r"^root=(\S+)$", text, re.M)[1] == launcher.ROOT
    assert launcher.ROOT == "gs://agrosbio-morphot-data/experiments/phase3b_sens"
    assert f'EXPECTED = "{b.PHASE3_INPUTS}"' in text


def test_existing_files_unchanged_after_all_tests():
    for name, content in FROZEN.items():
        assert (lock.HERE / name).read_bytes() == content, name
    assert phase3.code_hash() == CODE
