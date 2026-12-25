"""Tests for the shared-fit learning curves. CPU only, no network."""

import json

import numpy as np
import pytest
import torch

import learning_curves as lc
import manifest as lock
import metrics as m
import models as net
import phase3b_curves as b
import run as phase3

FROZEN = {
    name: (lock.HERE / name).read_bytes()
    for name in (
        "MANIFEST_V1.json",
        "manifest.py",
        "run.py",
        "metrics.py",
        "learning_curves.py",
        "models.py",
        "launch_phase3_vm.py",
        "vm_phase3_startup.sh",
    )
}


@pytest.fixture(scope="module")
def world():
    return b.synthetic()


@pytest.fixture(scope="module")
def folds(world):
    cfg, data = world
    return [b.Fold(cfg, data, s, "cpu") for s in b.dev_splits(cfg)]


@pytest.fixture(scope="module")
def locked():
    """Source pools and queries of the locked manifest, from metadata only."""
    cfg = lock.load()
    n = [r["n"] for r in cfg["rows"]]
    out = []
    for _, train, val, _ in b.dev_splits(cfg):
        idx = np.repeat(train, [n[i] for i in train])
        out.append((b.Pool(None, None, *b.labels(cfg["rows"], idx), None), val))
    return cfg, out


def test_phase3_code_is_untouched():
    assert phase3.code_hash() == b.PHASE3_CODE
    assert b.PHASE3_CODE == (
        "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd"
    )
    b.version()


@pytest.mark.parametrize("design", b.DESIGNS)
def test_parity_with_experiment(folds, design):
    worst, compared = 0.0, 0
    for fold in folds:
        obj = b.run_design(fold, design)
        assert not fold.overlap and len(fold.shared) == len(fold.val) > 1
        assert obj["timing"]["n_fits_executed"] == 6
        assert obj["timing"]["n_fits_saved"] == 6 * (len(fold.val) - 1)
        for i in fold.val:
            naive = b.naive_rows(fold, i, design)
            assert len(naive) == 6
            shared = b.experiment_rows(obj, fold.cfg["rows"][i]["id"])
            worst = max(worst, b.parity(shared, naive))
            compared += len(naive)
    print(f"{design}: {compared} rows, max difference {worst}")
    assert worst <= b.TOLERANCE


def test_parity_check_detects_differences(folds):
    fold = folds[0]
    a = b.naive_rows(fold, fold.val[0], "donors", 1)
    moved = [dict(r, G=r["G"] + 1e-9) for r in a]
    assert b.parity(a, moved) > b.TOLERANCE
    assert b.parity(a, [dict(r, G=np.nan) for r in a]) == np.inf
    with pytest.raises(ValueError):
        b.parity(a, [dict(r, size=99) for r in a])


def test_fit_head_is_bitwise_models_fit(folds):
    pool = folds[0].pool
    visible = torch.rand(pool.c.shape, generator=torch.Generator().manual_seed(1)) < 0.7
    query = folds[0].query(folds[0].val[0])[0]
    want = net.fit(pool.x, pool.c, query, "mult", 25, 3, visible=visible)
    got = b.predict(*b.fit_head(pool.x, pool.c, 25, 3, visible), query)
    assert torch.equal(got, want)
    assert np.array_equal(pool.ref, m.reference(pool.c.numpy()))


def test_torch_scorer_matches_numpy(folds):
    # The CUDA scoring path, run on CPU tensors.
    fold = folds[0]
    scorer = b.CurveScorer(fold.pool.ref, fold.cfg, "cpu")
    rng = torch.Generator().manual_seed(0)
    before = m.Scorer.fallbacks
    for i in fold.val:
        c = fold.query(i)[1]
        for low in (0.0, 0.5):
            r = torch.rand(c.shape, generator=rng) * 4 + low
            want = b.score_numpy(c.numpy(), r.numpy(), fold.pool.ref)
            got = scorer.score(c, r)
            assert max(abs(got[k] - want[k]) for k in b.SCORES) <= b.TOLERANCE
    assert m.Scorer.fallbacks == before
    # Nearly constant genes go back to NumPy and give its exact result.
    r = 1 + 1e-6 * torch.rand(c.shape, generator=rng)
    assert scorer.score(c, r) == b.score_numpy(c.numpy(), r.numpy(), fold.pool.ref)
    assert m.Scorer.fallbacks == before + 1
    with pytest.raises(ValueError, match="Nonfinite"):
        scorer.score(c, torch.full_like(r, torch.nan))


def test_torch_scoring_path_end_to_end(folds, monkeypatch):
    want = b.run_design(folds[1], "coverage", 1)
    monkeypatch.setattr(phase3, "use_torch_scoring", lambda device: True)
    got = b.run_design(folds[1], "coverage", 1)
    for i in folds[1].val:
        name = folds[1].cfg["rows"][i]["id"]
        rows = [b.experiment_rows(o, name) for o in (got, want)]
        assert b.parity(*rows) <= b.TOLERANCE


def test_connectivity_flags():
    def flags(mask):
        return b.connectivity(np.array(mask, bool))[0]

    assert flags([[1, 1, 1, 1]]) == dict(
        connected=True,
        n_components=1,
        largest_component_fraction=1.0,
        relative_scale_identified=True,
    )
    split = flags([[1, 1, 1, 0, 0], [0, 0, 0, 1, 1]])
    assert not split["connected"] and not split["relative_scale_identified"]
    assert split["n_components"] == 2 and split["largest_component_fraction"] == 0.6
    # One row that shows a gene of each group joins them.
    assert flags([[1, 1, 1, 0, 0], [0, 0, 0, 1, 1], [0, 0, 1, 1, 0]])["connected"]
    # A gene that no row shows is its own component.
    assert flags([[1, 1, 0]])["n_components"] == 2


def test_design_diagnostics(folds):
    fold = folds[0]
    pool = fold.pool
    for design in b.DESIGNS:
        for f in b.run_design(fold, design)["fits"]:
            graph = f["graph"]
            if design == "coverage" and f["size"] == 1:
                assert not graph["connected"]
                assert graph["n_components"] == len(pool.ids) == f["n_train_components"]
                assert graph["largest_component_fraction"] < 1
            else:
                assert graph["connected"] and graph["n_components"] == 1
            if design == "coverage":
                assert f["n_train_rows"] == len(pool.x)
                assert set(f["studies"]) == {f["size"]}
                assert f["n_train_donors"] == len(pool.known)
            elif design == "studies":
                assert f["n_train_donors"] == 3
                assert f["n_train_components"] == f["size"]
                assert f["n_train_rows"] == 3 * 16
            else:
                assert f["n_train_donors"] == f["size"]
                assert f["n_train_rows"] == f["size"] * 16


def test_nonzero_exposure_counts_visible_cells(folds):
    pool, genes = folds[0].pool, len(folds[0].cfg["panel"])
    spec = folds[0].cfg["curves"]
    for design in b.DESIGNS:
        for _, _, idx, mask in b.source_draws(pool, genes, design, spec, 1):
            rows = np.arange(len(pool.c)) if idx is None else idx
            seen = ((pool.c.numpy()[rows] > 0) & mask[pool.code[rows]]).sum(0)
            found = b.diagnostics(pool, idx, mask)
            assert found["nonzero_rows_per_gene"] == b.summary(seen)
            assert found["n_genes_never_detected"] == (seen == 0).sum()


def overlap_fold(world, kind):
    cfg, data = world
    fold, train, val, _ = b.dev_splits(cfg)[0]
    leaked, rows = val[0], [dict(r) for r in cfg["rows"]]
    if kind == "component":
        # The query's sibling sections sit in the source pool.
        siblings = [
            i
            for i in val[1:]
            if rows[i]["component_id"] == rows[leaked]["component_id"]
        ]
        assert siblings
        train = [*train, *siblings]
        val = [i for i in val if i not in siblings]
    else:
        rows[leaked]["donor"] = next(rows[i]["donor"] for i in train if rows[i]["donor"])
    return b.Fold(dict(cfg, rows=rows), data, (fold, train, val), "cpu"), leaked


@pytest.mark.parametrize("kind", ["component", "donor"])
@pytest.mark.parametrize("design", b.DESIGNS)
def test_overlap_never_uses_the_shared_fit(world, kind, design):
    fold, leaked = overlap_fold(world, kind)
    rows, pool = fold.cfg["rows"], fold.pool
    row = rows[leaked]
    assert fold.overlap == [leaked] and leaked not in fold.shared and fold.shared
    # The unshared reference refuses this pool.
    with pytest.raises(ValueError, match="Overlapping"):
        b.naive_rows(fold, leaked, design, 1)

    obj = b.run_design(fold, design, 2)
    assert obj["fallback_sections"] == [row["id"]]
    assert obj["timing"]["n_fits_executed"] == 8
    for f in obj["fits"]:
        assert f["shared"] == (row["id"] not in {s["section"] for s in f["scores"]})

    keep = np.array(
        [
            k != row["component_id"] and (not row["donor"] or d != row["donor"])
            for k, d in zip(pool.components, pool.donors)
        ]
    )
    assert 0 < keep.sum() < len(keep)
    clean = b.Pool(
        pool.x[keep],
        pool.c[keep],
        pool.components[keep],
        pool.donors[keep],
        m.reference(pool.c[keep].numpy()),
    )
    want = b.naive_rows(fold, leaked, design, 2, clean)
    assert b.parity(b.experiment_rows(obj, row["id"]), want) <= b.TOLERANCE
    other = fold.shared[0]
    want = b.naive_rows(fold, other, design, 2)
    assert b.parity(b.experiment_rows(obj, rows[other]["id"]), want) <= b.TOLERANCE


def test_unknown_donors_do_not_count_as_overlap(folds):
    pool = folds[0].pool
    assert any(not d for d in pool.donors)
    rows = [dict(component_id="elsewhere", donor=d) for d in (None, "")]
    assert b.plan_queries(pool, rows, [0, 1]) == ([0, 1], [])
    with pytest.raises(ValueError):
        b.plan_queries(pool, [dict(component_id=None, donor=None)], [0])


def test_atomic_resume(world, tmp_path, monkeypatch):
    cfg, data = world
    report = b.run_all_curves(cfg, data, tmp_path)
    paths = sorted((tmp_path / "curves3b").iterdir())
    assert [p.name for p in paths] == sorted(
        f"{k}_{d}.json" for k in range(3) for d in b.DESIGNS
    )
    assert report["total"]["n_fits_executed"] == 3 * 3 * 6
    sections = sum(len(s[2]) for s in b.dev_splits(cfg))
    assert report["total"]["n_fits_saved"] == 18 * sections - 54
    before = {p: p.read_bytes() for p in paths}

    # A full resume computes nothing and needs no data.
    again = b.run_all_curves(cfg, None, tmp_path)
    assert all(c["resumed"] for c in again["checkpoints"])
    # An interrupted write leaves only a temporary file. Just that design is redone.
    paths[4].unlink()
    paths[4].with_suffix(".tmp").write_text("{")
    with pytest.raises(ValueError, match="Missing"):
        b.run_all_curves(cfg, None, tmp_path)
    calls, real = [], b.run_design
    monkeypatch.setattr(
        b, "run_design", lambda f, d: calls.append((f.fold, d)) or real(f, d)
    )
    b.run_all_curves(cfg, data, tmp_path)
    assert calls == [(1, "donors")]
    assert {p: p.read_bytes() for p in paths if p != paths[4]} == {
        p: v for p, v in before.items() if p != paths[4]
    }
    old, new = json.loads(before[paths[4]]), lock.read(paths[4])
    for f, g in zip(old["fits"], new["fits"], strict=True):
        for s, t in zip(f["scores"], g["scores"], strict=True):
            assert [s[k] for k in b.SCORES] == [t[k] for k in b.SCORES]


def test_bad_checkpoints_stop_the_run(world, tmp_path):
    cfg, data = world
    b.run_all_curves(cfg, data, tmp_path, folds=[0])
    path = tmp_path / "curves3b" / "0_donors.json"
    good = lock.read(path)
    bad = json.loads(json.dumps(good))
    bad["fits"][0]["scores"][0]["G"] += 1
    path.write_text(json.dumps(bad))
    with pytest.raises(ValueError, match="Invalid checkpoint"):
        b.run_all_curves(cfg, data, tmp_path, folds=[0])
    good.pop("checksum")
    good["fits"].pop()
    phase3.write_checkpoint(path, good, cfg, b.version())
    with pytest.raises(ValueError, match="Incomplete"):
        b.run_all_curves(cfg, data, tmp_path, folds=[0])


def test_holdout_is_never_read(world, tmp_path):
    cfg, data = world
    held = [i for i, r in enumerate(cfg["rows"]) if r["fold"] in cfg["holdout"]]
    assert held
    data = [None if i in held else d for i, d in enumerate(data)]
    b.run_all_curves(cfg, data, tmp_path)
    for k in cfg["holdout"]:
        with pytest.raises(ValueError, match="Development folds"):
            b.run_all_curves(cfg, data, tmp_path, folds=[k])
        split = next(s for s in phase3.splits(cfg) if s[0] == k)
        with pytest.raises(ValueError, match="Holdout"):
            b.Fold(cfg, data, split, "cpu")


def test_inputs_are_checked(world, tmp_path, monkeypatch):
    cfg, data = world
    root = "gs://bucket/sections/"
    hashes = {f"{root}{r['id']}/{f}": r["id"] + f for r in cfg["rows"] for f in "ab"}
    path = tmp_path / "inputs.json"
    path.write_text(json.dumps(hashes))
    asked, wrong = [], {}

    def download(sub):
        ids = [r["id"] for r in sub["rows"]]
        asked.extend(ids)
        lookup = {r["id"]: d for r, d in zip(cfg["rows"], data)}
        found = {k: v for k, v in hashes.items() if k.split("/")[-2] in ids}
        return [lookup[i] for i in ids], {**found, **wrong}

    monkeypatch.setattr(phase3, "download", download)
    with pytest.raises(ValueError, match="inputs.json hash"):
        b.load_development(cfg, path)
    assert not asked
    got, loaded = b.load_development(cfg, path, lock.digest(hashes))
    assert got["inputs"] == lock.digest(hashes)
    for r, d, want in zip(cfg["rows"], loaded, data, strict=True):
        dev = r["fold"] not in cfg["holdout"]
        assert (r["id"] in asked) == dev and d is (want if dev else None)
    wrong[next(iter(k for k in hashes if k.split("/")[-2] in asked))] = "changed"
    with pytest.raises(ValueError, match="Development inputs"):
        b.load_development(cfg, path, lock.digest(hashes))


def test_code_drift_stops_the_run(world, tmp_path, monkeypatch):
    monkeypatch.setattr(phase3, "code_hash", lambda: "0" * 64)
    with pytest.raises(ValueError, match="Phase 3 code changed"):
        b.run_all_curves(*world, tmp_path)


def test_memory_plan(world, monkeypatch):
    # Largest development fold shapes, decimal GB.
    shape = 415327, 219879, 4992, 1536, 1321
    assert b.memory_plan(*shape, 40e9)["resident_queries"]
    assert b.memory_plan(*shape, 40e9)["required_gb"] < 20
    assert not b.memory_plan(*shape, 12e9)["resident_queries"]
    assert not b.memory_plan(*shape, None)["resident_queries"]
    with pytest.raises(MemoryError):
        b.memory_plan(*shape, 5e9)
    # Streaming and resident queries give the same scores.
    cfg, data = world
    split = b.dev_splits(cfg)[0]
    out = []
    for free in (None, 1e12):
        monkeypatch.setattr(b, "free_bytes", lambda device: free)
        fold = b.Fold(cfg, data, split, "cpu")
        obj = b.run_design(fold, "studies", 1)
        assert bool(fold.cache) == (free is not None)
        out.append([[s[k] for k in b.SCORES] for f in obj["fits"] for s in f["scores"]])
    assert out[0] == out[1]


def test_locked_manifest_shares_every_fit(locked):
    cfg, pools = locked
    shared = 0
    for pool, val in pools:
        ok, overlap = b.plan_queries(pool, cfg["rows"], val)
        assert not overlap
        shared += len(ok)
    assert shared == 302
    work = b.locked_workload()
    assert (work["naive_fits"], work["shared_fits"]) == (18120, 180)


def test_locked_manifest_draws_and_connectivity(locked):
    cfg, pools = locked
    spec, genes = cfg["curves"], len(cfg["panel"])
    for k, (pool, _) in enumerate(pools):
        seen = {}
        for design in b.DESIGNS:
            fits = 0
            for _, size, idx, mask in b.source_draws(
                pool, genes, design, spec, spec["repeats"]
            ):
                info = b.diagnostics(pool, idx, mask)
                graph = info["graph"]
                disconnected = design == "coverage" and size == 1
                assert graph["connected"] != disconnected
                assert graph["n_components"] == (len(pool.ids) if disconnected else 1)
                seen.setdefault((design, size), []).append(info)
                fits += 1
            assert fits == 20
        for (design, size), infos in seen.items():
            keys = "n_train_rows", "n_train_components", "n_train_donors"
            spans = {q: (min(i[q] for i in infos), max(i[q] for i in infos)) for q in keys}
            low = min(i["visible_rows_per_gene"]["min"] for i in infos)
            mid = np.median([i["visible_rows_per_gene"]["median"] for i in infos])
            high = max(i["visible_rows_per_gene"]["max"] for i in infos)
            top = max(i["graph"]["largest_component_fraction"] for i in infos)
            print(k, design, size, spans, "visible", low, mid, high,
                  "groups", infos[0]["graph"]["n_components"], "largest", round(top, 3))


def test_benchmark_cli(tmp_path, capsys):
    b.main(
        "--mode benchmark_one --device cpu --genes 40 --dim 16 --spots 90 --steps 4 --out".split()
        + [str(tmp_path)]
    )
    report = json.loads(capsys.readouterr().out)
    assert report == lock.read(tmp_path / "phase3b_benchmark.json")
    assert report["parity_ok"] and report["parity_max"] <= b.TOLERANCE
    assert report["locked_workload"]["shared_fits"] == 180
    assert not report["connectivity"]["coverage=1"]["connected"]
    assert report["connectivity"]["coverage=2"]["connected"]
    assert report["projected_hours_this_device"] > 0


@pytest.mark.parametrize(
    "args",
    [
        "--mode run --inputs x",
        "--mode run --out x",
        "--mode benchmark_one --data cached",
    ],
)
def test_cli_requires_paths(args):
    with pytest.raises(SystemExit):
        b.main(args.split())


def test_existing_files_unchanged_after_all_tests():
    for name, content in FROZEN.items():
        assert (lock.HERE / name).read_bytes() == content, name
    assert phase3.code_hash() == b.PHASE3_CODE
