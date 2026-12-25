"""Offline tests. Only synthetic arrays enter the fit and prediction paths."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import zipfile

import numpy as np
import pytest
import torch

import phase4_predict as p
import test_phase4_eval as signing

run, ev, images = p.run, p.ev, p.images
PIN = "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd"


@pytest.fixture(scope="module", autouse=True)
def one_thread():
    previous = torch.get_num_threads()
    torch.set_num_threads(1)
    yield
    torch.set_num_threads(previous)
    assert run.code_hash() == PIN


def test_live_hash():
    assert run.code_hash() == PIN
    assert run.lock.load()["sha256"] == p.LOCK["manifest_sha256"]


@pytest.mark.parametrize("arm", sorted(a for a, role in run.lock.ROLES.items() if role == "candidate"))
def test_serialized_parity(arm, tmp_path):
    cfg, data = run.synthetic()
    _, train, val, _ = next(run.splits(cfg))
    view = run.FoldTensors(data, train, val, "cpu").view(cfg, train, val)
    state = p.capture_fit(cfg, view, arm, 1)
    file = tmp_path / "weights.pt"
    torch.save(state, file)
    state = torch.load(file, weights_only=True)
    view.q = torch.cat([view.q, view.x[:5]])
    (_, expected, alpha, inner), = run.predict(cfg, view, [arm], 1)
    assert state.get("alpha") == alpha and state.get("inner", []) == inner
    torch.testing.assert_close(p.predict_fit(state, view.q), expected, atol=0, rtol=0)


@pytest.mark.parametrize("name", ["counts/x.npz", "X/BarCodes.tsv.gz", "matrix.json", "a.h5ad",
                                  "GSE250346/x.json", "features.pt", "../x.json", "expression.json",
                                  "rates.npy", "data.mtx.gz"])
def test_block_before_open(tmp_path, name, monkeypatch):
    monkeypatch.setattr(images, "read_bytes", lambda *_: pytest.fail("opened"))
    with pytest.raises((ValueError, RuntimeError)):
        p.read(tmp_path, name)


def test_external():
    z = np.array([[1, -10, 60], [0, 2, 50]], np.float32)
    r, info = p.convert_external_log1p(z, list("CAB"), list("ABC"))
    assert r.dtype == np.float64 and info["imputed_genes"] == 0
    np.testing.assert_array_equal(r, np.maximum(np.expm1(np.minimum(z[:, [1, 2, 0]].astype(float), 50)), .001))
    assert info["floor_fraction"] == 2 / 6 and info["upper_clip_fraction"] == 1 / 6
    for vocab in ("ABA", "BCD"):
        with pytest.raises(ValueError):
            p.convert_external_log1p(z, list(vocab), list("ABC"))
    for value in (np.inf, np.nan, -np.inf):
        z[0, 0] = value
        with pytest.raises(ValueError):
            p.convert_external_log1p(z, list("ABC"), list("AB"))


def test_hash_formats():
    r = np.random.default_rng(10).random((8200, 3), dtype=np.float32)
    raw = np.maximum(r.astype("<f8"), .001).tobytes()
    assert run.prediction_hash(r, "raw") == hashlib.sha256(raw).hexdigest()
    assert ev._array_hash(np.maximum(r.astype(float), .001)) == hashlib.sha256(
        repr(r.shape).encode() + raw).hexdigest()


def test_separable_floors_total_only():
    state = dict(arm="separable", xm=torch.zeros(2), ym=torch.tensor([-1.]),
                 weight=torch.zeros(2, 1), p_ref=torch.tensor([.01, .99], dtype=torch.float64))
    r = p.predict_fit(state, torch.zeros(3, 2))
    assert r.dtype == torch.float64 and (r < .001).all()
    torch.testing.assert_close(r.sum(1), torch.full((3,), .001).double(), atol=0, rtol=0)


def test_hest_blob_validation(tmp_path, monkeypatch):
    cfg = dict(cache="hest/", rows=[dict(id="test")])
    keys = p._input_keys(cfg, cfg["rows"][0])
    inputs = {v: hashlib.sha256(k.encode()).hexdigest() for k, v in keys.items()}
    cfg["inputs"] = p.digest(inputs)
    replay = p.Replay(tmp_path / "release", cfg, inputs, {}, {}, synthetic=True)
    arrays = {inputs[v]: np.frombuffer(k.encode(), np.uint8) for k, v in keys.items()}
    monkeypatch.setattr(run, "read_section", lambda fetch, *_: tuple(
        np.frombuffer(fetch(k), np.uint8) for k in keys))
    cache = tmp_path / "cache"
    file = cache / "test.npz"
    images.write_npz(file, arrays)
    bank = p.load_hest(replay, cache)
    assert p._bank_hash(bank) == replay.bank_sha256
    with zipfile.ZipFile(file, "a") as z, pytest.warns(UserWarning):
        z.writestr(z.namelist()[0], b"duplicate")
    with pytest.raises(ValueError, match="archive members"):
        p.load_hest(replay, cache)
    images.write_npz(file, dict(arrays, extra=np.array([1])))
    with pytest.raises(ValueError, match="archive members"):
        p.load_hest(replay, cache)
    arrays[next(iter(arrays))] = np.zeros(5, dtype=np.uint8)
    images.write_npz(file, arrays)
    with pytest.raises(ValueError, match="blob mismatch"):
        p.load_hest(replay, cache)


def test_external_draws_and_order():
    keys = np.array(["a", "b"])
    calls = []

    def adapter(**kw):
        assert (kw["steps"], kw["solver"], kw["guidance"], kw["oncotree"]) == (2, "Euler", 2., "Unknown")
        calls.append((kw["split"], kw["seed"]))
        z = kw["split"] + (kw["seed"] - 2025) / 8
        return dict(unit_keys=keys, vocabulary=["A", "B"], log1p=np.full((2, 2), z))

    r, _ = p.predict_molf(adapter, "F1", keys, None, ["A", "B"])
    assert calls == [(i, s) for i in range(2) for s in range(2025, 2033)]
    np.testing.assert_array_equal(r, np.full((2, 2), np.expm1(.5 + 3.5 / 8)))
    with pytest.raises(ValueError, match="order"):
        p.predict_molf(lambda **kw: dict(unit_keys=keys[::-1]), "F1", keys, None, ["A", "B"])
    with pytest.raises(ValueError, match="span"):
        p.scale_centers([[2, 9], [4, 9], [3, 9]])


def test_component_weight_and_temperature_tie():
    curve = [1 - 5e-13, 1., 0., 0., 0., 0., 0., 0., 0.]
    t, actual = run.m.select_temperature(
        [("a", curve)] * 9 + [("b", np.zeros(9)), ("c", np.zeros(9))], p.LOCK["grid"])
    np.testing.assert_allclose(actual, np.array(curve) / 3)
    assert t == 0.
    with pytest.raises(ValueError):
        run.m.pick_temperature([np.nan] * 9, p.LOCK["grid"])


def test_unordered_units(tmp_path):
    for keys in (["b", "a"], ["a", "a"]):
        images.write_npz(tmp_path / "grid/units.npz", dict(unit_keys=keys, centers_px=np.ones((2, 2)),
                          tissue_fraction=[1, 1], macenko_h_od=[1, 1]))
        with pytest.raises(ValueError, match="Ascending"):
            p._grid(tmp_path, "grid", 8)


def test_coverage():
    rows = [dict(grid="g", arm=a, seeds=[0, 1, 2]) for a in p.DESIGN["comparators"]]
    p._check_coverage(["g"], rows)
    for bad in (rows[:-1], rows + rows[:1], rows[:-1] + [dict(rows[-1], seeds=[0, 1])]):
        with pytest.raises(ValueError):
            p._check_coverage(["g"], bad)


def make_checkpoints(source, cfg, data):
    shutil.copyfile(p.P3 / "MANIFEST_V1.json", source / "MANIFEST_V1.json")
    inputs = {k: p.digest(k) for row in cfg["rows"] for k in p._input_keys(cfg, row).values()}
    run.atomic(source / "inputs.json", inputs)
    cfg["inputs"] = p.digest(inputs)
    zeros = dict(cov=0, contrast=0)
    programs = {k: dict(pred=zeros, obs=zeros) for k in [*cfg["programs"], "near_identical"]}
    all_records = []
    for fold, train, val, inner in run.splits(cfg):
        tensors = run.FoldTensors(data, train, val, "cpu")
        audits = []
        for tr, held in [*inner, (train, val)]:
            view = tensors.view(cfg, tr, held)
            (_, r, _, _), = run.predict(cfg, view, ["cosine"], 0)
            a = dict(train=view.labels, held=view.held_labels, p_ref=view.p_ref,
                     prediction_sha256=run.prediction_hash(r.numpy(), "cosine"))
            if held == val:
                a["share_penalty"] = 100
            audits.append(a)
        for arm in cfg["arms"]:
            records = []
            for seed in cfg["seeds"]:
                for i in val:
                    row = cfg["rows"][i]
                    score = dict(raw_r=int(arm == "cosine"), G=0, panel=0, programs=programs)
                    records.append(dict(section=row["id"], donor=row["donor"] or "unknown:" + row["study"],
                                        component_id=row["component_id"], seed=seed, arm=arm, fold=fold,
                                        T=0., scores=score))
            all_records.extend(records)
            audit = []
            for a in audits:
                groups = []
                penalty = 100 if arm in ("total", "separable") else None
                if arm.startswith("ridge_"):
                    groups = [g.tolist() for g in np.array_split(np.arange(len(a["train"])), 3)]
                    penalty = 1
                audit.extend(dict(a, seed=s, penalty=penalty, inner=groups) for s in cfg["seeds"])
            obj = dict(records=records, audit=audit, curve=[0.] * 9)
            run.write_checkpoint(source / "done" / f"{fold}_{arm}.json", obj, cfg, PIN)
    run.atomic(source / "selection.json", run.select_winners(cfg, all_records))


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    base = tmp_path_factory.mktemp("blinded")
    source, root = base / "source", base / "release"
    source.mkdir()
    cfg = run.lock.load()
    rng = np.random.default_rng(707)
    data = [(rng.normal(size=(2, 1536)).astype("f2"), rng.poisson(2, (2, 1321)).astype("f"),
             rng.random((2, 3)).astype("f")) for _ in cfg["rows"]]
    make_checkpoints(source, cfg, data)
    replay = p.replay_phase3_and_bind(source, root, synthetic=True)
    assert set(replay.winners.values()) == {"cosine"}
    assert p.read(root, "phase4_protocol.json") == dict(ev.PROTOCOL, winners=replay.winners)
    assert p.read(root, "phase3_checkpoints.json")["n_paired_records"] == 39678
    return replay, data, source


def test_bad_checkpoint(world, tmp_path):
    _, _, source = world
    first = source / "done" / f"0_{next(iter(run.lock.load()['arms']))}.json"
    original = first.read_bytes()
    try:
        run.atomic(first, dict(json.loads(original), inputs="0" * 64))
        with pytest.raises(ValueError, match="Invalid checkpoint"):
            p.replay_phase3_and_bind(source, tmp_path / "bad", synthetic=True)
    finally:
        first.write_bytes(original)


def test_bad_audit(world):
    replay, data, _ = world
    entry = replay.outer[0, "cosine"][2]
    original = entry["prediction_sha256"]
    try:
        entry["prediction_sha256"] = "0" * 64
        with pytest.raises(ValueError, match="OOF audit mismatch"):
            p.calibrate_winners_oof(replay, data, "cpu", synthetic=True)
    finally:
        entry["prediction_sha256"] = original


def prepare_release(root, cfg):
    for name in ev.FREEZE["fixed"]:
        if (root / name).exists():
            continue
        src = p.P3 / name.split("/")[1] if name.startswith("phase3_shootout/") else p.HERE / name
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        if src.is_file():
            shutil.copyfile(src, root / name)
        else:
            (root / name).write_bytes(b"synthetic")
    checks = {k: dict(passed=1, failed=0, skipped=0) for k in ev.EVIDENCE}
    images.write_json(root / "preflight.json", dict(**checks, **images.seal_record(),
                      code_sha256=PIN, manifest_sha256=cfg["sha256"]))
    for name in ("image_inputs", "assay_F1", "assay_F2", "code_inventory", "panel_F1", "panel_F2"):
        file = f"data/{name}.json"
        sha = images.write_json(root / file, dict(synthetic=True))
        extra = {}
        cohort = name[-2:]
        if name.startswith("assay"):
            extra = dict(synthetic=True, cohort=cohort, sections=sorted(images.load_register()[cohort]),
                         symbols=[cfg["panel"][i] for i in signing.KEPT])
        if name.startswith("panel"):
            extra = dict(symbols=[cfg["panel"][i] for i in signing.KEPT], programs=signing.PROGRAMS,
                         assay_sha256=p.digest(p.read(root, f"assay_{cohort}.json")))
        p.inventory(root, name + ".json", {file: sha}, **extra)
    weights = images.mock_weights()
    names = ("molf_flow_0", "molf_flow_1", "molf_vae_0", "molf_vae_1", "stpath", "molf_vocab", "stpath_vocab")
    files = {f"external/{n}.json": images.write_json(root / f"external/{n}.json", dict(synthetic=n))
             for n in names}
    p.write_external_models(root, files, weights, dict.fromkeys(names, "synthetic"),
                            dict(token_roundtrip=True, coordinates=True, preprocessing=True,
                                 log1p=True, zero_rna_context=True), synthetic=True)
    register = images.load_register()
    rng = np.random.default_rng(75)
    for cohort, specs in register.items():
        for spec in specs.values():
            for k in images.grids(spec):
                folder = root / images.grid_path(spec, k)
                units = dict(unit_keys=[f"k{i:02d}" for i in range(12)], centers_px=rng.random((12, 2)),
                             tissue_fraction=rng.uniform(.5, 1, 12), macenko_h_od=np.arange(12) - 1.)
                enc = {key: rng.normal(size=(12, 1536)).astype("f2") for key in images.ENCODERS}
                hashes = {file: images.write_npz(folder / file, arrays) for file, arrays in
                          (("units.npz", units), ("embeddings.npz", enc))}
                images.write_json(folder / "meta.json", dict(images._identity(spec, k, True),
                                  encoder_weights_sha256=weights, output_sha256=hashes,
                                  n_units_eligible=12, **images.seal_record()))
        images.build_inventory(root, cohort, register, weights, synthetic=True)


def test_end_to_end_signed_freeze(world, monkeypatch):
    replay, data, _ = world
    root = replay.root
    result = p.calibrate_winners_oof(replay, data, "cpu", synthetic=True)
    with pytest.raises(ValueError, match="Changed HEST bank"):
        p.refit_hest_and_predict(replay, data[::-1], None, None, "cpu", synthetic=True)
    with monkeypatch.context() as patch:
        patch.setitem(replay.cfg, "steps", 1)
        with pytest.raises(ValueError, match="configuration"):
            p.refit_hest_and_predict(replay, data, None, None, "cpu", synthetic=True)
    fit = result["winners"]["cosine"]
    assert fit["prediction_sha256_verified"] and len(fit["curve"]) == 9
    assert fit["T"] == run.m.pick_temperature(fit["curve"], p.LOCK["grid"])
    prepare_release(root, replay.cfg)
    symbols = p.read(root, "panel_F1.json")["symbols"]
    assay = p.read(root, "assay_F1.json")
    images.write_json(root / "assay_F1.json", dict(assay, symbols=symbols[::-1]))
    with pytest.raises(ValueError, match="assay mismatch"):
        p._cohort(root, "F1", replay.cfg, images.load_register()["F1"], True)
    images.write_json(root / "assay_F1.json", assay)

    def adapter(unit_keys, **kw):
        if "gigapath" in kw:
            assert kw["rna_context"] is None and kw["centers_px"].min() == 0
            assert kw["centers_px"].max() == 100
            assert (kw["tissue"], kw["assay"]) in (("Brain", "Visium HD"), ("Others", "Visium"))
        else:
            assert kw["oncotree"] in ("Unknown", "Cancer_Unspecified")
        return dict(unit_keys=unit_keys, vocabulary=symbols, log1p=np.ones((len(unit_keys), len(symbols))))

    outputs = p.refit_hest_and_predict(replay, data, adapter, adapter, device="cpu", synthetic=True)
    refs = p.read(root, "hest_fits.json")["references"]
    for cohort, n in (("F1", 26), ("F2", 23)):
        rows = outputs[cohort]["records"]
        assert len(rows) == 7 * n
        table = {(r["grid"], r["arm"]): r for r in rows}
        for grid in {r["grid"] for r in rows}:
            a, b = (table[grid, slot] for slot in p.RULES)
            assert a["prediction_sha256"] == b["prediction_sha256"] and a["T"] == b["T"] == fit["T"]
        ref = np.array(refs[cohort]["p_ref"])
        pooled = sum(c.sum(0, dtype=float) for _, c, _ in data)[signing.KEPT] + .5
        np.testing.assert_array_equal(ref, pooled / pooled.sum())
        with np.load(root / table[grid, "separable"]["path"]) as f:
            r = f["rates"]
            assert r.dtype == np.float64 and f["prediction_sha256"] == ev._array_hash(r)
            truth = np.random.default_rng(34).poisson(3, r.shape)
            scores = ev.score_section(truth, r, ref, 1., signing.PROGRAMS,
                                      panel_indices=signing.KEPT, separable=True)
            assert abs(scores["G_s"]) <= 1e-12
    for name in ev.FREEZE["inventories"]:
        obj = p.read(root, name)
        assert obj["zero_rna_count_access"] is True and obj["rna_files_touched"] == []
    if os.name == "nt" and not shutil.which("openssl"):
        monkeypatch.setenv("PATH", r"C:\Program Files\Git\usr\bin" + os.pathsep + os.environ["PATH"])
    private, public = signing.key_pair(root.parent)
    ev.build_freeze_manifest(root)
    signing.sign(root, private)
    assert ev.verify_freeze_manifest(root, public)["authorized_release"]
    assert run.code_hash() == PIN


def test_pilot(world, tmp_path):
    _, _, source = world
    with pytest.raises(ValueError, match="pilot"):
        p.replay_phase3_and_bind(source, tmp_path / "bad")
    assert p.PILOT_INPUTS == "29dc5efd1e47f7a89e761120cb66e9080916870d6b1d0a2a5709044f2df6ded2"


def test_parity_cpu():
    cfg, _ = run.synthetic()
    report = p.verify_gpu_parity(dict(run.lock.load(), steps=2, seeds=cfg["seeds"]), "cpu")
    assert report["queries"] > max(256, p.net.CHUNK)
    assert len(report["predictions"]) == 27
    assert all(len(h) == len(cfg["seeds"]) for h in report["predictions"].values())
    assert {"cuda", "gpu", "torch", "precision", "deterministic"} <= report.keys()


def test_opaque_before_any_member(tmp_path, monkeypatch):
    p.inventory(tmp_path, "sample.json", {"a.json": "0" * 64, "z.json": next(iter(p.opaque_digests()))})
    monkeypatch.setattr(images, "sha256", lambda *_: pytest.fail("hashed member"))
    with pytest.raises(ValueError, match="Opaque"):
        p.checked_inventory(tmp_path, "sample.json")


def test_restart(tmp_path):
    sha = images.write_json(tmp_path / "input.json", {"a": 1})
    inputs = {"input.json": sha}
    with pytest.raises(ValueError, match="restart file"):
        p.verify_restart(tmp_path, inputs, {"hest_fits.json": "0" * 64})
    out = tmp_path / "output.json"
    member = images.write_json(out, {"b": 2})
    p.inventory(tmp_path, "hest_fits.json", {"output.json": member})
    completed = {"hest_fits.json": images.sha256(tmp_path / "hest_fits.json")}
    assert p.verify_restart(tmp_path, inputs, completed)
    images.write_json(out, {"b": 3})
    with pytest.raises(ValueError, match="Digest mismatch"):
        p.verify_restart(tmp_path, inputs, completed)
    out.unlink()
    with pytest.raises((FileNotFoundError, ValueError)):
        p.verify_restart(tmp_path, inputs, completed)
    images.write_json(tmp_path / "input.json", {"a": 2})
    with pytest.raises(ValueError, match="input.json"):
        p.verify_restart(tmp_path, inputs, completed)


def test_roots_frozen_cli(tmp_path):
    with pytest.raises(ValueError, match="overlapping"):
        p.separate_roots(tmp_path, tmp_path / "cache")
    file = tmp_path / "x.json"
    file.write_bytes(b"{}")
    os.link(file, tmp_path / "y.json")
    with pytest.raises(RuntimeError, match="hard link"):
        p.read(tmp_path, "x.json")
    (tmp_path / ev.CONTROL[0]).touch()
    with pytest.raises(ValueError, match="Frozen"):
        p.write_external_models(tmp_path, {}, {}, {}, {})
    with pytest.raises(SystemExit):
        p.main(["--source", "s", "--release", "r", "--cache", "c", "--adapters", "other"])


@pytest.mark.parametrize("cohort", ["F1", "F2"])
def test_authenticated_panel_reconstruction(tmp_path, monkeypatch, cohort):
    if os.name == "nt" and not shutil.which("openssl"):
        monkeypatch.setenv("PATH", r"C:\Program Files\Git\usr\bin" + os.pathsep + os.environ["PATH"])
    private, public = signing.key_pair(tmp_path)
    cfg = run.lock.load()
    symbols = [cfg["panel"][i] for i in signing.KEPT]
    root = tmp_path / "release"
    root.mkdir()
    shutil.copyfile(p.HERE / "phase4_catalogs.py", root / "phase4_catalogs.py")
    reader = images.sha256(root / "phase4_catalogs.py")
    # Sign a test-only design with fictitious sources. No real catalog access is authorized.
    monkeypatch.setattr(ev, "catalog_amendment_design", lambda: {"test_only": True})
    allowed = {gsm: dict(accession=p.DESIGN["cohorts"][cohort]["accession"], gsm=gsm,
                         source_url="https://example.invalid", filename="test", size_bytes=3,
                         sha256="1" * 64) for gsm in ev.catalog_rosters()[cohort]}
    monkeypatch.setattr(ev, "catalog_allowlist", lambda: {cohort: allowed})
    timestamp = "2025-01-01T00:00:00Z"
    amendment = dict(test_only=True, status="SIGNED", signed=True, authorized=True,
                     catalog_access_authorized=True, custodian="test", signer="test", utc_ts=timestamp,
                     text_sha256="3"*64, provenance_evidence={c: dict(
                         expression_selected=False, reference="test", sha256="4"*64) for c in ("F1", "F2")})
    amendment["signature"] = signing.signature(private, ev.authorization_message(amendment), tmp_path)
    sha = ev._digest(amendment)
    members = {ev.AMENDMENT: images.write_json(root / ev.AMENDMENT, amendment)}
    catalogs, log = {}, []
    for gsm, source in sorted(allowed.items()):
        item = dict(cohort=cohort, source=source, feature_type=ev.FEATURE_TYPE, n_rows=len(symbols),
                    symbols=symbols, gene_ids=[cfg["ensembl"][g] for g in symbols])
        item["rows_sha256"] = ev.catalog_rows_digest(item)
        catalogs[gsm] = item
        name = ev.catalog_path(cohort, gsm)
        members[name] = images.write_json(root / name, item)
        log.extend(dict(source, utc_ts=timestamp, operator="test", code_sha256=reader,
                        amendment_sha256=sha, outcome=o) for o in ("ATTEMPT", "ACCEPTED"))
    assay = dict(cohort=cohort, accession=source["accession"], sections=sorted(allowed),
                 amendment_sha256=sha, catalog_access_log=log, catalog_objects_opened=len(allowed),
                 count_matrices_opened=[], barcodes_opened=[], zero_rna_count_access=True,
                 reader_sha256=reader, members=[dict(path=n, sha256=h) for n, h in members.items()])
    images.write_json(root / f"assay_{cohort}.json", assay)
    panel, columns = ev.reconstruct_cohort_panel(cohort, catalogs, cfg)
    coverage = {k: dict(vocabulary=symbols, vocabulary_file_sha256="2"*64) for k in ev.EXTERNAL}
    panel["members"] = [dict(path=n, sha256=images.write_json(root / n, obj))
                        for n, obj in zip(ev.panel_paths(cohort), (columns, coverage))]
    panel_path = root / f"panel_{cohort}.json"
    images.write_json(panel_path, panel)
    assert p._authenticated_panel(root, cohort, cfg, public) == (panel, coverage)
    images.write_json(panel_path, dict(panel, symbols=symbols[::-1]))
    with pytest.raises(ev.FreezeError, match="reconstructed"):
        p._authenticated_panel(root, cohort, cfg, public)



def v2_fixture():
    cfg = run.lock.load()
    inputs = {k: p.digest(k) for row in cfg["rows"] for k in p._input_keys(cfg, row).values()}
    def key(sid):
        return cfg["cache"] + f"sections/{sid}/{sid}.h5ad"
    for drop, keep in p.V2_PAIRS.items():
        inputs[key(drop)] = inputs[key(keep)]
    selected = dict(rule_A=p.V2_A, rule_B=p.V2_A, selection_only={
        p.V2_A: [1, 0, 0], p.V2_C: [0, .001, .005], "other": [0, .2, .004]})
    return cfg, inputs, selected


def test_v2_choice(tmp_path):
    _, _, selection = v2_fixture()
    assert p.resolve_v2_comparator(selection) == "challenge_False_positive"
    selection["selection_only"]["aaa"] = [0, .001, .005]
    assert p.resolve_v2_comparator(selection) == "aaa"
    with pytest.raises(ValueError, match="selection"):
        p._v2_selection(selection)
    selection["selection_only"] = {p.V2_A: [1, 0, 0]}
    with pytest.raises(ValueError, match="eligible"):
        p.resolve_v2_comparator(selection)
    protocol = p.load_v2_protocol()
    file = tmp_path / "v2.json"
    images.write_json(file, protocol)
    assert p.load_v2_protocol(file) == protocol
    protocol["winners"]["composition_comparator"] = p.V2_A
    with pytest.raises(ValueError, match="winner"):
        p.load_v2_protocol(protocol)


def test_v2_source_and_folds(tmp_path):
    cfg, inputs, _ = v2_fixture()
    corrected, subset, correction = p.build_v2_source_manifest(cfg, inputs, tmp_path)
    assert len(subset) == 1524 and len(correction["pairs"]) == 8
    assert len({h for k, h in subset.items() if k.endswith(".h5ad")}) == 381
    assert corrected["rows"] == [r for r in cfg["rows"] if r["id"] not in p.V2_PAIRS]
    assert correction["retained_ids"] == [r["id"] for r in corrected["rows"]]
    assert len(cfg["rows"]) == 389 and len(inputs) == 1556
    held = []
    for fold, train, val, _ in p.v2_splits(corrected):
        assert all(corrected["rows"][i]["fold"] not in (fold, 3, 4) for i in train)
        assert all(corrected["rows"][i]["fold"] == fold for i in val)
        held.extend(val)
    assert sorted(held) == list(range(381))
    keys = [k for k in subset if k.endswith(".h5ad")]
    for key in [keys[0], next(k for k in inputs if k.endswith("/NCBI599.h5ad"))]:
        with pytest.raises(ValueError):
            p.build_v2_source_manifest(cfg, {**inputs, key: inputs[keys[1]]})


def test_v2_blinded_prediction(tmp_path, monkeypatch):
    cfg, inputs, selected = v2_fixture()
    cfg["steps"] = 2
    monkeypatch.setattr(run.lock, "load", lambda: cfg)
    rng = np.random.default_rng(401)
    data = [(rng.normal(size=(1, 1536)).astype("f2"), rng.poisson(2, (1, 1321)).astype("f"),
             rng.random((1, 3)).astype("f")) for _ in cfg["rows"]]
    root = tmp_path / "release"
    images.write_json(root / "inputs.json", inputs)
    images.write_json(root / "selection.json", selected)
    winners = dict.fromkeys(p.RULES, p.V2_A)
    images.write_json(root / "phase4_protocol.json", dict(p.DESIGN, winners=winners))
    original = p.Replay(root, dict(cfg, inputs=p.digest(inputs)), inputs, winners, {},
                        synthetic=True, bank_sha256=p._bank_hash(data))
    replay, bank = p.prepare_v2(original, data)
    with monkeypatch.context() as m:
        m.setitem(replay.winners, "composition_comparator", p.V2_A)
        with pytest.raises(ValueError, match="binding"):
            p.calibrate_winners_oof(replay, bank, "cpu", synthetic=True)
    oof = p.calibrate_winners_oof(replay, bank, "cpu", synthetic=True)
    assert len(oof["members"]) == 10 and set(oof["winners"]) == {p.V2_A, p.V2_C}
    prepare_release(root, cfg)
    symbols = p.read(root, "panel_F1.json")["symbols"]

    def adapter(unit_keys, **kw):
        return dict(unit_keys=unit_keys, vocabulary=symbols, log1p=np.ones((len(unit_keys), len(symbols))))

    outputs = p.refit_hest_and_predict(replay, bank, adapter, adapter, "cpu", synthetic=True)
    rows = [r for obj in outputs.values() for r in obj["records"]]
    table = {(r["grid"], r["arm"], s): r for r in rows for s in r["seeds"]}
    assert len(table) == 1176
    folders = {r["grid"] for r in rows}
    assert len(folders) == 49
    with pytest.raises(ValueError):
        p._check_coverage(folders, rows[:-1], p.V2_SLOTS)
    for grid in folders:
        for seed in p.SEEDS:
            a, b = [table[grid, slot, seed] for slot in p.RULES]
            assert a["T"] == b["T"] and a["prediction_sha256"] == b["prediction_sha256"]
    assert p.read(root, "hest_fits_v2.json")["n_sections"] == 381
    x, c, _, _ = run.join(bank, range(381), "cpu", True)
    grid = sorted(folders)[0]
    q = torch.tensor(p._grid(root, grid, 1536)[3]["uni2h"]).float()
    view = p.SimpleNamespace(x=x, c=c, q=q, device=x.device)
    for seed in p.SEEDS:
        (_, rates, _, _), = run.predict(replay.cfg, view, [p.V2_C], seed)
        row = table[grid, "composition_comparator", seed]
        with np.load(root / row["path"]) as z:
            np.testing.assert_array_equal(z["rates"], run.rates64(rates[:, signing.KEPT].numpy(), p.V2_C))
            assert z["T"] == oof["winners"][p.V2_C]["T"]
