"""Offline checks of the Phase 3B gate runner. Use synthetic arrays and local metadata only."""

import hashlib
import io
import itertools
import json
import subprocess
import sys
import types
from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
import torch

import build_pseudobulk_splits as pb
import learning_curves as lc
import manifest
import metrics
import phase3b_pseudobulk as gate
import run

CODE_HASH = "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd"


@pytest.fixture(scope="module", autouse=True)
def one_thread():
    n = torch.get_num_threads()
    torch.set_num_threads(1)
    yield
    torch.set_num_threads(n)


@pytest.fixture(scope="module")
def locked():
    return gate.load_locked()


@pytest.fixture(scope="module")
def finished(tmp_path_factory):
    out = tmp_path_factory.mktemp("gate")
    cfg, protocol, data = gate.synthetic()
    return out, cfg, protocol, data, gate.execute(cfg, protocol, out, data)


def forbid(*_, **__):
    raise AssertionError("Unexpected call")


# Lock


def test_live_code_hash_and_split_lock():
    assert run.code_hash() == pb.CODE_HASH == CODE_HASH
    done = subprocess.run(
        [sys.executable, "-B", str(gate.pb.__file__), "--check"],
        capture_output=True, text=True,
    )  # fmt: skip
    assert done.returncode == 0, done.stderr
    assert done.stdout.startswith("Verified")


def test_required_sections_only(locked):
    cfg, protocol = locked
    rows = gate.required_rows(cfg, protocol)
    assert len(rows) == 66 and {r["fold"] for r in rows} <= {0, 1, 2}
    unused = {i for s in protocol["splits"].values() for i in s["unused_bag_siblings"]}
    assert unused and not unused & {r["id"] for r in rows}
    assert len(list(gate.cells(protocol))) == 30 and protocol["steps"] == 2000


@pytest.mark.parametrize("key", ["manifest_sha256", "code_hash", "panel_sha256", "steps"])
def test_verify_rejects_changed_lock(locked, key):
    cfg, protocol = locked
    with pytest.raises(ValueError):
        gate.verify(cfg, dict(protocol, **{key: "x"}))


def test_verify_rejects_bad_roles_and_changed_file(locked, tmp_path, monkeypatch):
    cfg, protocol = locked
    bad = deepcopy(protocol)
    bad["splits"]["Bowel"]["query_eval"][0]["fold"] = 3
    with pytest.raises(ValueError, match="protected fold"):
        gate.verify(cfg, bad)
    path = tmp_path / "splits.json"
    path.write_text(json.dumps(dict(protocol, version=2)))
    monkeypatch.setattr(pb, "OUTPUT", path)
    with pytest.raises(ValueError, match="lock changed"):
        gate.load_locked()


def test_shuffles_are_derangements(locked):
    _, protocol = locked
    split = protocol["splits"]["Bowel"]
    good = split["shuffles"]["0"]["within_tissue"]
    gate.check_shuffle(good, split["pseudobulk_bags"])
    a, b = list(good)[:2]
    for bad in (dict(good, **{a: a}), dict(good, **{a: good[b]}), {a: b, b: a}):
        with pytest.raises(ValueError):
            gate.check_shuffle(bad, split["pseudobulk_bags"])


# End to end


def test_pilot_cli(tmp_path, capsys):
    gate.main(["--mode", "pilot", "--out", str(tmp_path)])
    text = capsys.readouterr().out
    assert "within_site" in text and "Gate" in text
    report = manifest.read(tmp_path / "pseudobulk_report.json")
    assert report["n_records"] == 2 * 3 * 5 * 3
    assert len(report["summary"]) == 30 and len(report["checks"]) == 6
    assert len(list((tmp_path / "done").glob("*.json"))) == 30
    assert not list(tmp_path.rglob("*.tmp"))


def test_resume_recomputes_nothing(finished, monkeypatch):
    out, cfg, protocol, data, report = finished
    before = {p: p.stat().st_mtime_ns for p in (out / "done").iterdir()}
    for name in ("Group", "train", "predict", "score_section"):
        monkeypatch.setattr(gate, name, forbid)
    assert gate.execute(cfg, protocol, out, data) == report
    assert gate.execute(cfg, protocol, out, None) == report
    assert before == {p: p.stat().st_mtime_ns for p in (out / "done").iterdir()}


def test_partial_resume_and_corruption(finished, tmp_path, monkeypatch):
    _, cfg, protocol, data, report = finished
    gate.execute(cfg, protocol, tmp_path, data)
    path = tmp_path / "done" / "Kidney_1_true.json"
    original = path.read_bytes()
    path.unlink()
    with pytest.raises(ValueError, match="Missing 1"):
        gate.execute(cfg, protocol, tmp_path)
    calls, train = [], gate.train
    monkeypatch.setattr(gate, "train", lambda *a: calls.append(a[4:]) or train(*a))
    assert gate.execute(cfg, protocol, tmp_path, data) == report
    assert calls == [("true", protocol["steps"], 1)]
    path.write_bytes(original.replace(b'"seed": 1', b'"seed": 2'))
    with pytest.raises(ValueError, match="Invalid checkpoint"):
        gate.execute(cfg, protocol, tmp_path)


def test_arms_with_different_batches_are_rejected(finished, tmp_path, monkeypatch):
    _, cfg, protocol, data, _ = finished
    draw, count = gate.draw_batches, itertools.count()
    monkeypatch.setattr(gate, "draw_batches", lambda n, k, s, d: draw(n, k, s + next(count), d))
    with pytest.raises(ValueError, match="Arms differ"):
        gate.execute(cfg, protocol, tmp_path, data)


def test_predictions_stored_before_scoring(finished, tmp_path, monkeypatch):
    _, cfg, protocol, data, _ = finished

    def stop(*_):
        assert (tmp_path / "predictions" / "Bowel_0_base.npz").exists()
        raise RuntimeError("scoring")

    monkeypatch.setattr(gate, "score_section", stop)
    with pytest.raises(RuntimeError, match="scoring"):
        gate.execute(cfg, protocol, tmp_path, data)
    assert not (tmp_path / "done").exists()


def test_query_counts_do_not_affect_predictions(finished, tmp_path):
    out, cfg, protocol, data, _ = finished
    query = {r["id"] for s in protocol["splits"].values() for r in s["query_eval"]}
    changed = {i: (x, c[:, ::-1].copy() if i in query else c) for i, (x, c) in data.items()}
    gate.execute(cfg, protocol, tmp_path, changed)
    for cell in gate.cells(protocol):
        a, b = [
            gate.read_cell(d, cfg, protocol, gate.version(protocol), cell)
            for d in (out, tmp_path)
        ]
        assert a["prediction_sha256"] == b["prediction_sha256"]
        assert a["scores"] != b["scores"]


# Training


def test_cross_arm_rng_parity(finished, monkeypatch):
    out, cfg, protocol, data, _ = finished
    split = protocol["splits"]["Bowel"]
    group = gate.Group(split, data, "cpu")
    weights, batches = [], []
    init, draw = gate.initialize, gate.draw_batches

    def spy_init(*a):
        model = init(*a)
        weights.append([p.detach().clone() for p in model.parameters()])
        return model

    def spy_draw(*a):
        batches.append(draw(*a))
        return batches[-1]

    monkeypatch.setattr(gate, "initialize", spy_init)
    monkeypatch.setattr(gate, "draw_batches", spy_draw)
    for arm in pb.ARMS:
        torch.rand(17)  # Global state must not matter.
        extra = group.supervision(arm, split["shuffles"]["1"])
        gate.train(group.x, group.c, group.bags, extra, arm, 9, 1)
    assert len(weights) == len(batches) == 5 and batches[0].shape == (9, 256)
    for w, b in zip(weights[1:], batches[1:]):
        assert all(torch.equal(u, v) for u, v in zip(weights[0], w, strict=True))
        assert torch.equal(batches[0], b)
    gen = torch.Generator().manual_seed(1)
    for row in batches[0]:
        assert torch.equal(row, torch.randint(len(group.x), (256,), generator=gen))
    for group_id, seed in itertools.product(protocol["splits"], protocol["seeds"]):
        saved = [
            gate.read_cell(out, cfg, protocol, gate.version(protocol), (group_id, seed, a))
            for a in pb.ARMS
        ]
        assert len({(o["init_sha256"], o["batches_sha256"]) for o in saved}) == 1
        assert len({json.dumps(o["prediction_sha256"]) for o in saved}) == 5


def test_training_matches_learning_curves_gate(finished, monkeypatch):
    """lc.gate is the reference. Give it the runner's generator and the frozen map."""
    _, _, protocol, data, _ = finished
    split, seed = protocol["splits"]["Kidney"], 2
    group = gate.Group(split, data, "cpu")
    query = torch.cat(list(group.query.values()))
    rows = {k: [r for r in split[role]] for k, role in zip("abq", pb.ROLES)}
    names = {k: ([r["study"] for r in v], [r["donor"] for r in v]) for k, v in rows.items()}
    base = [r for r in rows["a"] for _ in range(r["n"])]
    state = {}
    seeded, randint = torch.manual_seed, torch.randint

    def manual_seed(s):
        state["gen"] = torch.Generator().manual_seed(s)
        return seeded(s)

    monkeypatch.setattr(torch, "manual_seed", manual_seed)
    monkeypatch.setattr(
        torch, "randint", lambda n, size, device: randint(n, size, generator=state["gen"])
    )
    audit = {}
    expected = lc.gate(
        group.x, group.c, list(zip(group.bags, group.bag_counts)), ["s"] * len(group.bags),
        query, 11, seed, base_group=([r["study"] for r in base], [r["donor"] for r in base]),
        bag_group=names["b"], query_group=names["q"], audit=audit,
    )  # fmt: skip
    monkeypatch.undo()
    ids = {r["donor"]: r["id"] for r in rows["b"]}
    maps = {"within_tissue": {ids[i]: ids[j] for i, j in audit.items()}}
    for arm, name in zip(("base", "true", "within_tissue", "spatial"), expected):
        extra = group.supervision(arm, maps)
        body, spatial, _ = gate.train(group.x, group.c, group.bags, extra, arm, 11, seed)
        found = np.concatenate(list(gate.predict(body, spatial, group.query).values()))
        np.testing.assert_allclose(found, expected[name].numpy(), rtol=1e-4, err_msg=arm)
    gaps = [abs(expected["base"] - expected[k]).max() for k in ("true", "shuffled", "spatial")]
    assert min(gaps) > 1e-4


def test_supervision_and_targets(finished):
    _, _, protocol, data, _ = finished
    split = protocol["splits"]["Bowel"]
    group = gate.Group(split, data, "cpu")
    assert group.ids == sorted(r["id"] for r in split["pseudobulk_bags"])
    maps = split["shuffles"]["0"]
    assert group.supervision("base", maps) is None
    for arm in ("true", *gate.SHUFFLES):
        for i, target in zip(group.ids, group.supervision(arm, maps), strict=True):
            c = data[maps[arm][i] if arm in maps else i][1].astype(float)
            np.testing.assert_array_equal(target, (c.sum(0) / c.sum()).astype("f"))
    base = np.concatenate([data[r["id"]][1] for r in split["base_spatial_train"]])
    np.testing.assert_array_equal(group.p, metrics.reference(base, 0.5))
    assert (base.sum(1) == 0).any() and len(group.x) == len(base)


def test_invalid_bags_abort(finished):
    _, _, protocol, data, _ = finished
    split = protocol["splits"]["Bowel"]
    with pytest.raises(ValueError, match="Empty bag"):
        gate.bag_target(np.zeros((3, 4)))
    x, c = data["Bowel_BAG0"]
    with pytest.raises(ValueError, match="Empty bag"):
        gate.Group(split, dict(data, Bowel_BAG0=(x, c * 0)), "cpu")
    with pytest.raises(ValueError, match="integer counts"):
        gate.Group(split, dict(data, Bowel_BAG0=(x, c + 0.5)), "cpu")
    group = gate.Group(split, data, "cpu")
    with pytest.raises(ValueError, match="Too few steps"):
        gate.train(group.x, group.c, group.bags, None, "base", 3, 0)


# Scoring


def test_exact_score_formula():
    rng = np.random.default_rng(3)
    c = rng.poisson(3, (9, 6)).astype(float)
    c[4] = 0
    raw = rng.dirichlet(np.ones(6), 9)
    raw[0, 0], raw[1, 1] = 0, 1e-7  # Floor the first entry only.
    p = metrics.reference(rng.poisson(5, (20, 6)))
    cfg = dict(programs={"A": [0, 1, 2]}, pairs=[[3, 4]])
    s = gate.score_section(c, raw, p, cfg, 2)
    keep = np.r_[0:4, 5:9]
    y, q = c[keep], raw[keep].copy()
    q[0, 0] = 1e-3
    q /= q.sum(1, keepdims=True)
    assert q[1, 1] < 1.1e-7

    def G(q):
        return (y * np.log(q / p)).sum() / y.sum()

    X, Y = np.log1p(1e4 * q), np.log1p(1e4 * y / y.sum(1, keepdims=True))
    order = np.random.default_rng(2).permutation(8)
    assert s["G"] == pytest.approx(G(q), abs=1e-13)
    assert s["delta_G_spatial"] == pytest.approx(G(q) - G(q[order]), abs=1e-13)
    r = [np.corrcoef(X[:, g], Y[:, g])[0, 1] for g in range(6)]
    assert s["panel"] == pytest.approx(np.mean(r), abs=1e-12)
    for side, a in (("pred", X), ("obs", Y)):
        z = a - a.mean(0)
        got = s["programs"]
        cov = np.mean([(z[:, i] * z[:, j]).mean() for i, j in ((0, 1), (0, 2), (1, 2))])
        assert got["A"][side]["cov"] == pytest.approx(cov)
        contrast = ((z[:, 3] - z[:, 4]) ** 2).mean()
        assert got["near_identical"][side]["contrast"] == pytest.approx(contrast)


def test_permutation_is_shared_across_arms(monkeypatch):
    rng = np.random.default_rng(0)
    c = rng.poisson(4, (10, 5)) + 1
    p, cfg = metrics.reference(c), dict(programs={"A": [0, 1]}, pairs=[[2, 3]])
    seen, gain = [], metrics.gain
    monkeypatch.setattr(gate.m, "gain", lambda c, q, p: seen.append(q) or gain(c, q, p))
    for _ in pb.ARMS:
        gate.score_section(c, rng.dirichlet(np.ones(5), 10), p, cfg, 1)
    orders = {
        tuple(int(np.flatnonzero((q == row).all(1))[0]) for row in shuffled)
        for q, shuffled in zip(seen[::2], seen[1::2], strict=True)
    }
    assert orders == {tuple(np.random.default_rng(1).permutation(10).tolist())}


def test_invalid_scoring_inputs():
    cfg = dict(programs={"A": [0, 1]}, pairs=[[1, 2]])
    c, q, p = np.zeros((4, 3)), np.full((4, 3), 1 / 3), np.full(3, 1 / 3)
    c[0] = 2
    with pytest.raises(ValueError, match="two query rows"):
        gate.score_section(c, q, p, cfg, 0)
    c[1] = 1, 2, 3
    gate.score_section(c, q, p, cfg, 0)
    q[3, 0] = np.nan
    with pytest.raises(ValueError, match="Invalid prediction"):
        gate.score_section(c, q, p, cfg, 0)


# Decision, on the real 405-record layout


def records(protocol):
    zero = dict(cov=0.0, contrast=0.0)
    for organ, split in protocol["splits"].items():
        for seed, arm, row in itertools.product(range(3), pb.ARMS, split["query_eval"]):
            v = {"base": 0.0, "true": 1.0, "spatial": 2.0}.get(arm, 0.5)
            names = [*protocol["programs"], "near_identical"]
            programs = {k: dict(pred=dict(zero), obs=dict(zero)) for k in names}
            yield organ, seed, arm, row["id"], dict(
                G=0.002 * v, panel=0.01 * v, delta_G_spatial=0.01, programs=programs
            )


def test_gate_passes(locked):
    rows = list(records(locked[1]))
    assert len(rows) == 405 and pb.passes_gate(rows, locked[1])
    report = gate.decide(rows, locked[1])
    assert report["passed"] and not report["failed"] and report["n_records"] == 405
    assert report["spatial_control_sensitive"]
    json.dumps(report, allow_nan=False)


@pytest.mark.parametrize("arm,key,value,failed", [
    ("true", "G", 0.00099, {1}), ("true", "panel", 0.00499, {1, 2}),
    ("within_tissue", "G", 0.002, {2}), ("within_site", "panel", 0.01, {2}),
    ("spatial", "G", 0.0, {3}), ("spatial", "panel", 0.0, {3}),
    ("spatial", "delta_G_spatial", 0.0, {4}), ("true", "delta_G_spatial", 0.0, {4}),
    ("true", "near_identical", 1e-8, {5}), ("true", "collagen", 1e-8, {5}),
])  # fmt: skip
def test_gate_failures_are_named(locked, arm, key, value, failed):
    rows = list(records(locked[1]))
    for o, s, a, _, r in rows:
        if (o, s, a) == ("Kidney", 2, arm):
            if key in r["programs"]:
                r["programs"][key]["pred"]["contrast"] = value
            else:
                r[key] = value
    report = gate.decide(rows, locked[1])
    assert report["passed"] is pb.passes_gate(rows, locked[1]) is False
    if (arm, key) == ("true", "G"):
        failed = failed | {2}  # 0.00099 is also below the shuffles at 0.001.
    assert {(f["group"], f["seed"]) for f in report["failed"]} == {("Kidney", 2)}
    assert {int(f["criterion"][0]) for f in report["failed"]} == failed
    assert report["spatial_control_sensitive"] is (
        3 not in failed and (arm, key) != ("spatial", "delta_G_spatial")
    )


def test_incomplete_records_abort(locked):
    rows = list(records(locked[1]))
    for bad in (rows[:-1], rows + rows[:1]):
        with pytest.raises(ValueError):
            gate.decide(bad, locked[1])


def test_summary_weights_donors_equally(finished):
    out, cfg, protocol, _, report = finished
    cell = "Bowel", 0, "true"
    s = gate.read_cell(out, cfg, protocol, gate.version(protocol), cell)["scores"]
    # The first donor has sections Q0 and Q1.
    expected = ((s["Bowel_Q0"]["G"] + s["Bowel_Q1"]["G"]) / 2 + s["Bowel_Q2"]["G"]) / 2
    row = next(r for r in report["summary"] if (r["group"], r["seed"], r["arm"]) == cell)
    assert row["G"] == pytest.approx(expected, abs=1e-15)


# Cache


def test_download_reads_required_sections_only(tmp_path, monkeypatch):
    anndata = pytest.importorskip("anndata")
    cfg, protocol, data = gate.synthetic()
    cfg["cache"], cfg["sections"] = "bucket/", [r["id"] for r in cfg["rows"]] + ["HELD"]
    order = hashlib.sha256("\n".join(cfg["panel"][::-1]).encode()).hexdigest()
    blobs, reads = {}, []

    def packed(**arrays):
        f = io.BytesIO()
        np.savez(f, **arrays)
        return f.getvalue()

    def h5ad(c, names, path):
        obs, var = pd.DataFrame(index=names), pd.DataFrame(index=cfg["panel"][::-1])
        anndata.AnnData(c[:, ::-1].copy(), obs=obs, var=var).write_h5ad(path)
        return path.read_bytes()

    for row in cfg["rows"]:
        sid = row["id"]
        x, c = data[sid]
        n = len(x)
        x = np.pad(x, ((0, 0), (0, 1536 - x.shape[1])))
        data[sid] = x, c
        meta = dict(id=sid, is_integer_counts=True, n_patches_raw=n, n_aligned=n)
        row.update(gene_order=order, metadata_sha256=manifest.digest(meta))
        names = np.array([f"b{i}" for i in range(n)])
        root = f"bucket/sections/{sid}/"
        blobs[f"bucket/done/{sid}.json"] = json.dumps(meta).encode()
        blobs[root + "meta.json"] = json.dumps(meta).encode()
        blobs[root + "features.npz"] = packed(uni2h=x)
        blobs[root + "units.npz"] = packed(
            st_row_idx=np.arange(n), patch_row_idx=np.arange(n), barcodes=names,
            T_b=c.sum(1), tissue_fraction=np.ones(n), macenko_h_od=np.ones(n),
        )  # fmt: skip
        blobs[root + sid + ".h5ad"] = h5ad(c, names, tmp_path / f"{sid}.h5ad")
    # A development section outside the protocol and a holdout section.
    cfg["rows"] += [dict(cfg["rows"][0], id="OTHER"), dict(cfg["rows"][0], id="HELD", fold=3)]

    class FS:
        def cat_file(self, path):
            reads.append(path)
            return blobs[path]

    monkeypatch.setitem(sys.modules, "gcsfs", types.SimpleNamespace(GCSFileSystem=FS))
    found, hashes = gate.download(cfg, protocol)
    assert set(found) == set(data) and sorted(reads) == sorted(blobs)
    for i, (x, c) in found.items():
        np.testing.assert_array_equal(x, data[i][0])
        np.testing.assert_array_equal(c, data[i][1])  # Back in panel order.
    assert len(hashes) == 4 * len(data)
    path = next(iter(hashes))
    assert hashes[path] == hashlib.sha256(blobs[path]).hexdigest()
    blobs["bucket/done/BASE0.json"] = b"{}"
    with pytest.raises(ValueError, match="Completion marker"):
        gate.download(cfg, protocol)


def test_run_mode_resumes_without_download(tmp_path, monkeypatch):
    cfg, protocol, data = gate.synthetic()
    del cfg["inputs"]
    hashes, calls = {"bucket/sections/x/a": "0"}, []

    def download(*_):
        calls.append(1)
        return data, dict(hashes)

    monkeypatch.setattr(gate, "load_locked", lambda: (dict(cfg), protocol))
    monkeypatch.setattr(gate, "download", download)
    report = gate.run_locked(tmp_path, "cpu")
    assert manifest.read(tmp_path / "inputs.json") == hashes
    assert gate.run_locked(tmp_path, "cpu") == report and len(calls) == 1
    (tmp_path / "done" / "Bowel_0_base.json").unlink()
    hashes["bucket/sections/x/a"] = "1"
    with pytest.raises(ValueError, match="Cache changed"):
        gate.run_locked(tmp_path, "cpu")
