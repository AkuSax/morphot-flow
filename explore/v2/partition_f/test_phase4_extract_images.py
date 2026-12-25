"""Offline tests of phase4_extract_images.py on synthetic images and coordinate tables."""
import ast
import base64
import hashlib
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

import cv2
import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import phase4_eval as ev  # noqa: E402
import phase4_extract_images as ex  # noqa: E402
import stage_and_gate_f as gate  # noqa: E402

PHASE3_CODE = "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd"
MPP = 0.38
UNIT_FIELDS = {
    "unit_keys", "unit_barcodes_flat", "unit_barcode_offsets", "centers_px", "array_rc",
    "in_tissue_count", "ctr_err_px", "inside_frac", "box_inside_frac", "tissue_fraction",
    "tf_ge_095", "fixed_tissue_fraction_diag",
    "macenko_h_od", "rgb_mean", "laplacian_var", "bright_bg_frac", "mpp_pitch"}


def local_only(f):
    """Leave a test out on the extraction VM, whose bundle holds no launcher or Phase 3 runner."""
    return None if "PHASE4_ON_VM" in os.environ else f


@pytest.fixture(autouse=True)
def fresh_logs(monkeypatch):
    monkeypatch.setattr(ex, "TOUCHED", [])
    monkeypatch.setattr(gate, "AUDIT_LOG", {k: [] for k in gate.AUDIT_LOG})


@pytest.fixture(scope="module")
def register():
    return ex.load_register()


def lattice(rows=12, cols=12, shuffle=True):
    r, c = (v.ravel() for v in np.mgrid[:rows, :cols])
    if shuffle:
        order = np.random.default_rng(3).permutation(len(r))
        r, c = r[order], c[order]
    return dict(barcode=np.array([f"b{a:03d}_{b:03d}" for a, b in zip(r, c)]),
                in_tissue=np.ones(len(r), int), arow=r.astype(float), acol=c.astype(float),
                px=c * 16 / MPP + 200, py=r * 16 / MPP + 200)


def at(pos, r, c):
    return np.flatnonzero((pos["arow"] == r) & (pos["acol"] == c))[0]


def drop(pos, i):
    return {k: np.delete(v, i) for k, v in pos.items()}


# ---------------------------------------------------------------- seal

SEALED = ["x.h5", "X.H5", "x.h5.gz", "x.h5ad", "x.hdf5", "x.mtx", "x.mtx.gz", "x.mtx.bz2",
          "GSM1_barcodes.tsv", "GSM1_barcodes.tsv.gz", "a_features.tsv", "a_features.tsv.gz",
          "filtered_feature_bc_matrix/tissue_positions.csv.gz", "GSE250346_tissue_positions.csv"]


@pytest.mark.parametrize("staged", [True, False], ids=["staged", "other"])
@pytest.mark.parametrize("name", SEALED, ids=range(len(SEALED)))
def test_sealed_files_never_open_or_download(name, staged, tmp_path, monkeypatch):
    def forbidden(*a, **k):
        raise AssertionError("reached the file or the network")

    path = tmp_path / name
    path.parent.mkdir(exist_ok=True)
    path.write_bytes(b"decoy")
    ok = tmp_path / "tissue_positions.csv.gz"
    for owner, attr in ((subprocess, "run"), (os, "open"), (os, "lstat"), (gate, "gcs_download")):
        monkeypatch.setattr(owner, attr, forbidden)
    for call in (lambda: ex.guard(path, staged), lambda: ex.read_bytes(path, staged),
                 lambda: ex.sha256(path), lambda: ex.fetch(f"gs://b/{name}", ok, staged),
                 lambda: ex.fetch(path, ok, staged), lambda: ex.guard(ok.parent / name, staged)):
        with pytest.raises(RuntimeError, match="HARD SEAL"):
            call()
    monkeypatch.undo()
    with pytest.raises(RuntimeError, match="HARD SEAL"):
        ex.fetch("gs://b/ok.tif", path, staged)
    assert not any(ex.SEALED_EXTRA.search(p) for p in ex.TOUCHED) and not ok.exists()
    assert ex.seal_record() == {"zero_rna_count_access": True, "rna_files_touched": []}


def test_staged_inputs_need_the_allow_list():
    with pytest.raises(RuntimeError, match="allow-list"):
        ex.guard("gs://b/GSM1_web_summary.html")


def test_hard_links_are_refused_before_opening(tmp_path, monkeypatch):
    sealed, tif = tmp_path / "m.h5", tmp_path / "GSM1_he.tif"
    sealed.write_bytes(b"decoy")
    os.link(sealed, tif)
    (tmp_path / "ok").mkdir()
    monkeypatch.setattr(os, "open", lambda *a, **k: pytest.fail("opened"))
    for call in (lambda: ex.guard(tif), lambda: ex.read_bytes(tif, staged=True),
                 lambda: ex.sha256(tif), lambda: ex.fetch(tif, tmp_path / "ok/GSM1_he.tif")):
        with pytest.raises(RuntimeError, match="hard link"):
            call()


def link_folder(link, target):
    """A real directory link: a junction on Windows, which needs no privilege, else a symlink."""
    if os.name == "nt":
        import _winapi
        _winapi.CreateJunction(str(target), str(link))
    else:
        link.symlink_to(target, target_is_directory=True)


def test_linked_folders_and_traversal_are_refused(tmp_path, register):
    real, link = tmp_path / "real", tmp_path / "link"
    (real / "sub").mkdir(parents=True)
    (real / "sub/tissue_positions.csv").write_text("x")
    link_folder(link, real)
    inner = link / "sub/tissue_positions.csv"
    assert inner.read_text() == "x"
    never = lambda *a: pytest.fail("work started")  # noqa: E731
    for call in (lambda: ex.read_bytes(inner, True), lambda: ex.private_dir(link / "work"),
                 lambda: ex.write_json(link / "a.json", {}),
                 lambda: ex.run(register, ("F1",), link / "out", tmp_path / "w", never, never),
                 lambda: ex.run(register, ("F1",), tmp_path / "o", link, never, never)):
        with pytest.raises(RuntimeError, match="link in path"):
            call()
    assert sorted(p.name for p in real.iterdir()) == ["sub"]
    for path in (real / "../real/sub/tissue_positions.csv", "gs://b/x/../tissue_positions.csv"):
        with pytest.raises(RuntimeError, match="traversal"):
            ex.guard(path)


def test_a_file_swapped_during_the_check_is_refused(tmp_path, monkeypatch):
    a, b = tmp_path / "tissue_positions.csv", tmp_path / "tissue_positions_b.csv"
    a.write_text("a"), b.write_text("b")
    real = os.open
    monkeypatch.setattr(os, "open", lambda path, *k: real(b, *k))
    with pytest.raises(RuntimeError, match="replaced"):
        ex.read_bytes(a, staged=True)


def test_temporary_files_are_exclusive(tmp_path):
    out = tmp_path / "a.json"
    (tmp_path / ".a.json.old.tmp").write_text("left by a killed run")
    with pytest.raises(ZeroDivisionError):
        ex._write_atomic(out, lambda f: 1 / 0)
    assert not list(tmp_path.iterdir())
    names = []
    for _ in range(2):
        ex._write_atomic(out, lambda f: names.append(f.name) or f.write(b"x"))
    assert names[0] != names[1] and [p.name for p in tmp_path.iterdir()] == ["a.json"]
    with pytest.raises(RuntimeError, match="overwrite"):
        ex.fetch(out, out, staged=False)
    if os.name != "nt":
        open_dir = tmp_path / "open"
        open_dir.mkdir()
        open_dir.chmod(0o755)
        with pytest.raises(RuntimeError, match="0700"):
            ex.private_dir(open_dir)


def symlink(link, target, folder=False):
    """Real symlinks. Only Windows may lack the privilege. On Linux a failure is an error."""
    try:
        os.symlink(target, link, target_is_directory=folder)
    except OSError:
        if os.name == "nt":
            pytest.skip("Windows account without the symlink privilege")
        raise


def test_real_symlink_inputs_and_folders_are_refused(tmp_path):
    (tmp_path / "real").mkdir()
    plain, sealed = tmp_path / "real/tissue_positions.csv", tmp_path / "m.h5"
    plain.write_text("x"), sealed.write_bytes(b"decoy")
    links = [tmp_path / "a_tissue_positions.csv", tmp_path / "b_tissue_positions.csv",
             tmp_path / "c_tissue_positions.csv"]
    for link, target in zip(links, (plain, sealed, tmp_path / "missing")):
        symlink(link, target)
        for call in (lambda: ex.read_bytes(link, True), lambda: ex.sha256(link),
                     lambda: ex.fetch(plain, link), lambda: ex.write_json(link, {})):
            with pytest.raises(RuntimeError, match="link in path"):
                call()
    symlink(tmp_path / "folder", tmp_path / "real", folder=True)
    with pytest.raises(RuntimeError, match="link in path"):
        ex.read_bytes(tmp_path / "folder/tissue_positions.csv", True)
    assert plain.read_text() == "x" and not (tmp_path / "missing").exists()


def test_seal_record_fails_if_a_count_file_was_logged():
    ex.TOUCHED.append("a/matrix.mtx.gz")
    with pytest.raises(RuntimeError, match="matrix.mtx.gz"):
        ex.seal_record()


def test_every_staged_count_file_is_blocked():
    for name in ex.MANIFESTS.values():
        opaque = [f["filename"] for f in ex.read_json(HERE / name)["files"] if f["opaque_rna_file"]]
        assert len(opaque) in (48, 75)
        for f in opaque:
            with pytest.raises(RuntimeError, match="HARD SEAL"):
                ex.guard(f)


def test_module_has_no_count_reader():
    tree = ast.parse((HERE / "phase4_extract_images.py").read_text(encoding="utf8"))
    imports = {a.name.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
    assert imports.isdisjoint({"h5py", "anndata", "scanpy", "scipy", "tables"})


# ---------------------------------------------------------------- register


def test_register_matches_the_locked_support(register):
    f1, f2 = register["F1"], register["F2"]
    assert set(f1) == set(ev.cohort_support("F1", "all_16"))
    assert {s for s, v in f1.items() if v["primary"]} == set(ev.cohort_support("F1"))
    assert set(f2) == set(ev.cohort_support("F2"))
    assert not set(ex.EXCLUDED) & set(f2)
    assert {s for s, v in f2.items() if v["transform"] == "transpose_once"} == set(ex.TRANSPOSE)
    assert all(v["transform"] == "identity" for v in f1.values())
    assert all(0.4263 <= round(v["mpp_pitch"], 4) <= 0.4274 for v in f2.values())
    # V2 keeps identity for these two, although their earlier G3 record used another transform.
    g3 = ex.read_json(HERE / "gates_f_results.json")["cohorts"]["F1"]["sections"]
    rgb = np.random.default_rng(0).integers(0, 255, (5, 7, 3), np.uint8)
    for gsm in ("GSM9824673", "GSM9824678"):
        assert g3[gsm]["image_gates"]["variants"]["min"]["G3_transform_applied"] != "identity"
        assert f1[gsm]["transform"] == "identity" and ex.apply_transform(rgb, gsm) is rgb
    assert sum(len(ex.grids(v)) for v in f1.values()) == 26
    for spec in (*f1.values(), *f2.values()):
        assert spec["inputs"]["positions"]["filename"].startswith(spec["gsm"])
        assert "cytassist" not in spec["inputs"]["image"]["filename"].lower()


@pytest.mark.parametrize("gsm", ex.EXCLUDED)
def test_excluded_sections_are_rejected(gsm, register, tmp_path):
    spec = dict(register["F2"]["GSM8283897"], gsm=gsm)
    for call in (ex.check_spec, lambda s: ex.load_positions(s, tmp_path),
                 lambda s: ex.load_image(s, tmp_path),
                 lambda s: ex.process_section(s, tmp_path, tmp_path, {}, {})):
        with pytest.raises(ValueError, match="excluded"):
            call(spec)


@pytest.mark.parametrize("mpp,ok", [
    (0.4262, 0), (0.42624, 0), (0.42626, 1), (0.4263, 1), (0.4274, 1), (0.42744, 1), (0.42746, 0),
    (0.4275, 0), (np.nan, 0)])
def test_f2_scale_range(mpp, ok, register):
    spec = dict(register["F2"]["GSM8283897"], mpp_pitch=mpp)
    if ok:
        ex.check_spec(spec)
    else:
        with pytest.raises(ValueError, match="outside"):
            ex.check_spec(spec)


def test_transpose_only_for_the_two_approved_sections(register):
    rgb = np.random.default_rng(0).integers(0, 255, (5, 7, 3), np.uint8)
    for gsm in (*register["F1"], *register["F2"]):
        want = np.transpose(rgb, (1, 0, 2)) if gsm in ("GSM8283917", "GSM8283919") else rgb
        assert np.array_equal(ex.apply_transform(rgb, gsm), want)
    for gsm, other in (("GSM8283917", "identity"), ("GSM8283897", "transpose_once")):
        with pytest.raises(ValueError, match="transform must be"):
            ex.check_spec(dict(register["F2"][gsm], transform=other))


# ---------------------------------------------------------------- unit grids


@pytest.mark.parametrize("K,need", [(6, 27), (3, 7)])
def test_f1_blocks(K, need):
    pos = lattice()
    first = np.flatnonzero((pos["arow"] < K) & (pos["acol"] < K))
    u = ex.build_f1_units(pos, K)
    n = (12 // K) ** 2
    assert len(u["unit_keys"]) == n and u["unit_keys"][1] == "r00000_c00001"
    assert list(u["unit_keys"]) == sorted(u["unit_keys"])
    assert (u["in_tissue_count"] == K * K).all() and u["ctr_err_px"].max() < 1e-6
    mid = (K - 1) / 2 * 16 / MPP + 200
    assert np.allclose(u["centers_px"][0], [mid, mid])
    # Exactly the threshold passes, one bin fewer fails.
    pos["in_tissue"][first[: K * K - need]] = 0
    assert ex.build_f1_units(pos, K)["in_tissue_count"][0] == need
    pos["in_tissue"][first[K * K - need]] = 0
    assert "r00000_c00000" not in ex.build_f1_units(pos, K)["unit_keys"]
    # A missing bin rejects its block even when the rest is in tissue.
    short = ex.build_f1_units(drop(lattice(), at(lattice(), K, 0)), K)
    assert len(short["unit_keys"]) == n - 1 and "r00001_c00000" not in short["unit_keys"]


def test_f1_barcodes_round_trip_in_lattice_order():
    u = ex.build_f1_units(lattice(), 3)
    for kept in (u, ex.select_units(u, np.array([1, 4, 15]))):
        assert kept["unit_barcode_offsets"][-1] == len(kept["unit_barcodes_flat"])
        for i, (br, bc) in enumerate(kept["array_rc"]):
            assert kept["unit_keys"][i] == f"r{br:05d}_c{bc:05d}"
            want = [f"b{r:03d}_{c:03d}" for r in range(3 * br, 3 * br + 3)
                    for c in range(3 * bc, 3 * bc + 3)]
            assert list(ex.unit_barcodes(kept, i)) == want


@pytest.mark.parametrize("shift,kept", [(1.5, True), (3.0, False)])
def test_f1_center_error(shift, kept):
    pos = lattice(60, 60)
    block = (pos["arow"] < 6) & (pos["acol"] < 6)
    pos["px"][block] += shift
    u = ex.build_f1_units(pos, 6)
    assert ("r00000_c00000" in u["unit_keys"]) is kept
    assert u["counts"]["rejected_center"] == (not kept) and (u["ctr_err_px"] <= 2).all()


def test_f1_grid_agrees_with_the_staging_gate():
    pos = drop(lattice(30, 30), [5, 77])
    pos["in_tissue"][np.random.default_rng(1).random(len(pos["px"])) < 0.2] = 0
    for K in (6, 3):
        ref = gate.hd_tiles_agg(pos, np.ones((400, 400), bool), MPP, K)
        counts = ex.build_f1_units(pos, K)["counts"]
        assert counts["complete"] == ref["tiles_complete"]
        assert counts["units"] == ref["tiles_ge75pct_in_tissue"]


def test_bad_position_tables_fail():
    pos = lattice()
    twice = {k: np.r_[v, v[:1]] for k, v in pos.items()}
    with pytest.raises(ValueError, match="Duplicate array"):
        ex.build_f1_units(twice, 6)
    twice["arow"][-1] = 50
    with pytest.raises(ValueError, match="Duplicate barcode"):
        ex.build_f1_units(twice, 6)
    with pytest.raises(ValueError, match="integers"):
        ex.build_f1_units(dict(pos, arow=pos["arow"] + 0.5), 6)


def test_f2_units():
    pos = lattice(4, 4)
    pos["in_tissue"][at(pos, 0, 1)] = 0
    u = ex.build_f2_units(pos)
    assert len(u["unit_keys"]) == 15 and "b000_001" not in u["unit_keys"]
    assert list(u["unit_keys"]) == sorted(u["unit_keys"]) == list(u["unit_barcodes_flat"])
    assert [ex.unit_barcodes(u, i)[0] for i in range(15)] == list(u["unit_keys"])
    assert (u["in_tissue_count"] == 1).all()
    i = at(pos, *u["array_rc"][3])
    assert pos["barcode"][i] == u["unit_keys"][3]
    assert np.allclose(u["centers_px"][3], [pos["px"][i], pos["py"][i]])


# ---------------------------------------------------------------- patches


def fake_units(centers):
    n = len(centers)
    return dict(unit_keys=np.array([f"u{i}" for i in range(n)]), centers_px=np.array(centers, float),
                unit_barcodes_flat=np.array([f"u{i}" for i in range(n)]),
                unit_barcode_offsets=np.arange(n + 1))


def test_inside_fraction():
    # 1.12 um/px: 100 px patches. Both checks agree on these units.
    centers = [[50, 50], [40, 50], [150, 150], [160, 150], [-200, 50]]
    x0, y0, frac = ex.patch_boxes(centers, 100, (200, 200))
    assert frac.tolist() == [1, 0.9, 1, 0.9, 0] and x0[:2].tolist() == [0, -10]
    rgb = np.full((200, 200, 3), 100, np.uint8)
    u, patches, counts = ex.extract_unit_patches(rgb, fake_units(centers), 1.12, np.ones(5))
    assert list(u["unit_keys"]) == ["u0", "u2"] and counts["inside_image"] == 2
    assert u["inside_frac"].tolist() == u["box_inside_frac"].tolist() == [1, 1]
    assert patches.shape == (2, 224, 224, 3) and (patches == 100).all()


def test_crops_never_leave_the_image():
    rgb = np.random.default_rng(0).integers(0, 255, (300, 400, 3), np.uint8)
    for x0, y0 in ((0, 0), (300, 200)):  # exact edges
        want = cv2.resize(rgb[y0:y0 + 100, x0:x0 + 100], (224, 224), interpolation=cv2.INTER_LINEAR)
        assert np.array_equal(ex.crop_resize(rgb, x0, y0, 100), want)
    for x0, y0 in ((-1, 0), (0, -1), (301, 0), (0, 201)):
        with pytest.raises(ex.BoundaryError, match="leaves the 400 x 300 image"):
            ex.crop_resize(rgb, x0, y0, 100)
    # At 99.9% of a 1000 px box, one row is outside: the run stops instead of padding it.
    big = np.full((2000, 2000, 3), 90, np.uint8)
    assert ex.patch_boxes([[499, 500]], 1000, big.shape[:2])[2][0] == 0.999
    with pytest.raises(ex.BoundaryError, match="leaves"):
        ex.extract_unit_patches(big, fake_units([[499, 500]]), 0.112, np.ones(1))


def disagreeing_units():
    """1.115 um/px, 224 px image, so a 100 px crop and a 28 px box on a 62 x 62 px mask.

    u0 passes both checks and u3 fails both. u1 is one pixel out at the left, which the box rounds
    away. u2 ends exactly at the right edge, where the box rounds up past the mask.
    """
    return fake_units([[100, 100], [49, 100], [174, 100], [20, 100], [100, 101]])


def test_boundary_needs_both_checks_in_either_direction():
    units, hw = disagreeing_units(), (224, 224)
    crop, box = ex.inside_fractions(units, 1.115, hw)
    passed = list(zip(crop >= 0.999, box >= 0.999))
    assert passed == [(True, True), (False, True), (True, False), (False, False), (True, True)]
    rgb = np.random.default_rng(0).integers(0, 200, (*hw, 3), np.uint8)
    u, patches, counts = ex.extract_unit_patches(rgb, units, 1.115, np.ones(5))
    assert list(u["unit_keys"]) == ["u0", "u4"] and counts["inside_image"] == 2
    assert [list(ex.unit_barcodes(u, i)) for i in range(2)] == [["u0"], ["u4"]]
    assert u["unit_barcode_offsets"].tolist() == [0, 1, 2]
    assert u["inside_frac"].tolist() == u["box_inside_frac"].tolist() == [1, 1]
    assert np.array_equal(patches[1], ex.crop_resize(rgb, 50, 51, 100))

    # Both are recorded, and only the exact expected set is accepted.
    found = ex.boundary_summary("g", units, 1.115, hw, {"g": ("u2", "u1")})
    assert found == dict(candidates=5, inside_both=2, disagreements=[
        dict(unit_key="u1", crop_inside=crop[1], box_inside=1.0),
        dict(unit_key="u2", crop_inside=1.0, box_inside=box[2])])
    for expected in ({}, {"g": ("u1",)}, {"g": ("u1", "u2", "u4")}, {"other": ("u1", "u2")}):
        with pytest.raises(ex.BoundaryError, match="disagree on"):
            ex.boundary_summary("g", units, 1.115, hw, expected)


def test_multi_bin_units_keep_order_and_barcodes_after_a_boundary_rejection():
    units = ex.build_f1_units(lattice(18, 18), 6)
    units.pop("counts")
    x = units["centers_px"][:, 0] - units["centers_px"][:, 0].min()
    side = round(112 / MPP)
    units["centers_px"][:, 0] = x + side / 2 - 1  # the first block column is one pixel out
    crop, box = ex.inside_fractions(units, MPP, (1200, 1200))
    assert ((crop < 0.999) == (units["array_rc"][:, 1] == 0)).all() and (box >= 0.999).all()
    u, _, _ = ex.extract_unit_patches(np.full((1200, 1200, 3), 99, np.uint8), units, MPP, np.ones(9))
    assert list(u["unit_keys"]) == [f"r{r:05d}_c{c:05d}" for r in range(3) for c in (1, 2)]
    assert u["unit_barcode_offsets"].tolist() == list(range(0, 6 * 36 + 1, 36))
    for i, (br, bc) in enumerate(u["array_rc"]):
        assert ex.unit_barcodes(u, i)[0] == f"b{6 * br:03d}_{6 * bc:03d}"
        assert ex.unit_barcodes(u, i)[-1] == f"b{6 * br + 5:03d}_{6 * bc + 5:03d}"


def test_locked_disagreements():
    assert ex.LOCKED_DISAGREEMENTS == {
        "F1/GSM9824673_k6": ("r00068_c00044",),
        "F1/GSM9824673_k3": tuple(f"r00136_c000{c}" for c in (54, 55, 56))
        + tuple(f"r00137_c00{c}" for c in (121, 122, 123))}


def test_box_fraction_is_the_one_of_the_staging_gate():
    rng = np.random.default_rng(0)
    units = fake_units(rng.uniform(100, 1600, (50, 2)))
    mask = gate.tissue_mask_and_gray(rng.integers(0, 255, (1500, 1700, 3), np.uint8), MPP)[0]["min"]
    _, box = ex.inside_fractions(units, MPP, (1500, 1700))
    x, y = (units["centers_px"] * MPP / 4).T
    assert 0 < (box < 0.999).sum() < 50
    assert np.array_equal(box, gate.box_mean(gate.integral(mask), y, x, 14, *mask.shape)[1])


def test_crop_is_centered_on_xy():
    rgb = np.random.default_rng(0).integers(0, 255, (400, 500, 3), np.uint8)
    x0, y0, _ = ex.patch_boxes([[300, 150]], 224, rgb.shape[:2])
    assert np.array_equal(ex.crop_resize(rgb, x0[0], y0[0], 224), rgb[38:262, 188:412])
    down = ex.crop_resize(rgb, 10, 20, 294)
    assert np.array_equal(down, cv2.resize(rgb[20:314, 10:304], (224, 224), interpolation=cv2.INTER_AREA))


def test_tissue_filter_uses_only_the_protocol_mask():
    # The fixed-threshold fractions are 1, 1, 0.5 and 0. Only the gate fractions may decide.
    rgb = np.full((224, 224 * 4, 3), 250, np.uint8)
    for i, rows in enumerate((224, 224, 112, 0)):
        rgb[:rows, 224 * i:224 * (i + 1)] = 100
    units = fake_units([[112 + 224 * i, 112] for i in range(4)])
    u, patches, counts = ex.extract_unit_patches(rgb, units, 0.5, np.array([0.96, 0.40, 0.60, 0.50]))
    assert list(u["unit_keys"]) == ["u0", "u2", "u3"] == list(u["unit_barcodes_flat"])
    assert np.allclose(u["tissue_fraction"], [0.96, 0.60, 0.50])
    assert u["fixed_tissue_fraction_diag"].tolist() == [1, 0.5, 0]
    assert u["tf_ge_095"].tolist() == [True, False, False]
    assert counts == dict(candidates=4, inside_image=4, kept=3)
    assert np.array_equal(patches[2], rgb[:, 672:])
    with pytest.raises(ValueError, match="ascending"):
        ex.extract_unit_patches(rgb, dict(units, unit_keys=units["unit_keys"][::-1]), 0.5, np.ones(4))


def reference_function(path, name, scope):
    """Compile one function of a VM script without importing the script."""
    tree = ast.parse(path.read_text(encoding="utf8"))
    node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name)
    exec(compile(ast.Module([node], []), str(path), "exec"), scope)
    return scope[name]


def test_covariates_equal_the_hest_cache():
    ref = reference_function(HERE.parent / "hest_cache/build_hest389_vm.py", "compute_patch_covariates",
                             dict(np=np, cv2=cv2, MACENKO_INV=ex.MACENKO_INV))
    imgs = np.random.default_rng(0).integers(0, 256, (4, 224, 224, 3), np.uint8)
    imgs[1] = 240
    names = ("fixed_tissue_fraction_diag", "macenko_h_od", "rgb_mean", "laplacian_var", "bright_bg_frac")
    for i, im in enumerate(imgs):
        mine = ex.compute_patch_covariates(im)
        for name, values in zip(names, ref(imgs)):
            assert np.array_equal(np.float32(mine[name]), values[i]), name


def test_grey_glass_is_dropped():
    """Most Partition F scans have glass darker than 224, which the fixed threshold calls tissue."""
    rng = np.random.default_rng(0)
    rgb = np.full((1200, 2400, 3), 180, np.uint8)
    rgb[:, :1200] = (150, 60, 120) + rng.integers(-10, 11, (1200, 1200, 3))
    u, _, _ = ex.extract_unit_patches(rgb, fake_units([[600, 600], [1800, 600]]), 0.4)
    assert list(u["unit_keys"]) == ["u0"] and u["tissue_fraction"][0] > 0.95
    assert ex.compute_patch_covariates(rgb[500:724, 1700:1924])["fixed_tissue_fraction_diag"] == 1


def test_gate_fraction_equals_the_staging_gate():
    rng = np.random.default_rng(0)
    rgb = np.full((1500, 1500, 3), 235, np.uint8)
    rgb[200:1100, 300:1000] = (150, 60, 120) + rng.integers(-10, 11, (900, 700, 3))
    pos = lattice(20, 20)
    masks, _, _ = gate.tissue_mask_and_gray(rgb, MPP)
    ref = gate.g3_coverage(masks["min"], pos, MPP, True)
    frac, _ = ex.gate_tissue_fraction(rgb, np.stack([pos["px"], pos["py"]], 1), MPP)
    assert ref["patch_inside_image"] == 400 and 0 < (frac >= 0.5).sum() < 400
    assert (frac >= 0.5).sum() == ref["tissue_fraction_ge_0.50"]
    assert (frac >= 0.95).sum() == ref["tissue_fraction_ge_0.95"]


# ---------------------------------------------------------------- encoders


def test_features_are_fp16_in_order_and_batch_invariant():
    patches = np.random.default_rng(0).integers(0, 256, (7, 224, 224, 3), np.uint8)
    a = ex.extract_features(patches, ex.mock_encoders(), batch=3)
    b = ex.extract_features(patches[::-1], ex.mock_encoders())
    for name in ("uni2h", "gigapath"):
        assert a[name].shape == (7, 1536) and a[name].dtype == np.float16
        assert np.allclose(a[name], b[name][::-1], atol=0.05)


@pytest.mark.parametrize("bad,match", [
    (lambda x: np.zeros((len(x), 1536)), "collapsed"),
    (lambda x: np.tile(np.arange(1536.0), (len(x), 1)), "collapsed"),
    (lambda x: np.full((len(x), 1536), np.nan), "nonfinite"),
    (lambda x: np.full((len(x), 1536), 1e6), "nonfinite"),
    (lambda x: np.zeros((len(x), 768)), "shape")])
def test_bad_features_fail(bad, match):
    patches = np.random.default_rng(0).integers(0, 256, (3, 224, 224, 3), np.uint8)
    with pytest.raises(ValueError, match=match):
        ex.extract_features(patches, dict(ex.mock_encoders(), gigapath=bad))
    with pytest.raises(ValueError, match="exactly the encoders"):
        ex.extract_features(patches, {"uni2h": bad})


FAKE_TIMM = '''
import json, os, types, torch
assert os.environ["HF_HUB_OFFLINE"] == "1" and os.environ["HF_HOME"].endswith("hf")
assert "HF_TOKEN" not in os.environ
layers = types.SimpleNamespace(SwiGLUPacked="SwiGLUPacked")
calls = []
class Net(torch.nn.Module):
    def forward(self, x):
        assert x.shape[1:] == (3, 224, 224) and x.dtype == torch.float32
        return x.reshape(len(x), -1)[:, :1536]
def create_model(name, **kw):
    calls.append((name, kw))
    return Net()
'''

CHILD = '''
import os, sys
import numpy as np
os.environ["HF_TOKEN"] = "must be dropped"
import phase4_extract_images as ex
assert "timm" not in sys.modules
os.environ["HF_HUB_CACHE"] = "elsewhere"
weights = ex.verify_weights(sys.argv[1])
real, order = ex.verify_weights, []
def verify(work):
    assert "timm" not in sys.modules
    order.append("verified")
    return real(work)
ex.verify_weights = verify
if sys.argv[2:] == ["changed"]:
    weights["uni2h"] = weights["gigapath"]
    try:
        ex.load_encoders(sys.argv[1], weights, device="cpu")
    except ValueError as e:
        assert "changed after" in str(e) and "timm" not in sys.modules
        sys.exit(0)
    raise AssertionError("changed weights were loaded")
enc = ex.load_encoders(sys.argv[1], weights, device="cpu")
assert order == ["verified"] and "HF_HUB_CACHE" not in os.environ
import timm, torch
(uni, kw), (giga, kw2) = timm.calls
assert uni == "hf-hub:MahmoodLab/UNI2-h" and giga.startswith("local-dir:") and kw2 == {"pretrained": True}
assert giga.replace(os.sep, "/").endswith("model_cache/prov_gigapath")
assert kw.pop("mlp_layer") == "SwiGLUPacked" and kw.pop("act_layer") is torch.nn.SiLU
print(sorted((k, repr(v)) for k, v in kw.items()))
z = enc["uni2h"](np.full((2, 224, 224, 3), 255, np.uint8))
assert z.dtype == np.float32 and np.allclose(z, (1 - 0.485) / 0.229)
try:
    ex.configure_offline(sys.argv[1])
except RuntimeError as e:
    assert "imported before" in str(e)
else:
    raise AssertionError("late configuration was accepted")
'''


REVISION = "a" * 40


def write_models(work, uni=b"uni", giga=b"giga", recorded=None):
    """A model cache as prepare_model_cache leaves it, with plain files in place of blob links."""
    repo = work / "hf/hub" / ex.UNI_REPO
    snapshot, folder = repo / "snapshots" / REVISION, work / "model_cache/prov_gigapath"
    for d in (snapshot, folder, repo / "refs", repo / "blobs"):
        d.mkdir(parents=True)
    (repo / "refs/main").write_text(REVISION)
    for d, raw in ((snapshot, uni), (folder, giga)):
        (d / "config.json").write_bytes(b"{}")
        (d / ex.WEIGHTS).write_bytes(raw)
    files = {"config.json": b"{}", ex.WEIGHTS: recorded or giga}
    (work / "model_cache/manifest.json").write_text(json.dumps({"models": {"prov_gigapath": {
        "files": {k: {"sha256": hashlib.sha256(v).hexdigest()} for k, v in files.items()}}}}))
    return snapshot, folder


def test_weights_are_pinned_by_path_and_digest(tmp_path, monkeypatch):
    snapshot, folder = write_models(tmp_path)
    weights = ex.verify_weights(tmp_path)
    key = f"hf/hub/{ex.UNI_REPO}/snapshots/{REVISION}/pytorch_model.bin"
    assert weights["uni2h"][key] == hashlib.sha256(b"uni").hexdigest()
    assert weights["gigapath"]["model_cache/prov_gigapath/pytorch_model.bin"] == hashlib.sha256(b"giga").hexdigest()
    # The cache links a snapshot file to a blob named by its SHA-256.
    blobs, good = snapshot.parents[1] / "blobs", hashlib.sha256(b"uni").hexdigest()
    (blobs / good).write_bytes(b"uni")
    target = {snapshot / ex.WEIGHTS: f"../../blobs/{good}"}
    monkeypatch.setattr(ex, "_link_target", lambda p: target.get(p))
    assert ex.verify_weights(tmp_path) == weights
    (blobs / good).write_bytes(b"tampered")
    with pytest.raises(ValueError, match="expected " + good):
        ex.verify_weights(tmp_path)
    target[snapshot / ex.WEIGHTS] = "../../../elsewhere/" + good
    with pytest.raises(RuntimeError, match="unexpected weight link"):
        ex.verify_weights(tmp_path)
    target.clear()
    (folder / "model.safetensors").write_bytes(b"x")
    with pytest.raises(ValueError, match="expected only"):
        ex.verify_weights(tmp_path)
    (folder / "model.safetensors").unlink()
    (folder / ex.WEIGHTS).write_bytes(b"changed")
    with pytest.raises(ValueError, match="gigapath: pytorch_model.bin has SHA-256"):
        ex.verify_weights(tmp_path)


def test_real_symlink_weight_blobs(tmp_path):
    """The layout of a real Hugging Face cache: the snapshot file is a link to its blob."""
    snapshot, _ = write_models(tmp_path)
    plain, path = ex.verify_weights(tmp_path), snapshot / ex.WEIGHTS
    blob = snapshot.parents[1] / "blobs" / hashlib.sha256(b"uni").hexdigest()
    path.rename(blob)
    symlink(path, f"../../blobs/{blob.name}")
    assert path.is_symlink() and ex.verify_weights(tmp_path) == plain
    blob.write_bytes(b"tampered")
    with pytest.raises(ValueError, match="expected " + blob.name):
        ex.verify_weights(tmp_path)
    path.unlink()
    (tmp_path / "elsewhere").write_bytes(b"uni")
    symlink(path, tmp_path / "elsewhere")
    with pytest.raises(RuntimeError, match="unexpected weight link"):
        ex.verify_weights(tmp_path)


def test_real_symlink_survives_the_model_tars(tmp_path):
    symlink(tmp_path / "probe", "x")
    uni, good = f"hf/hub/{ex.UNI_REPO}", hashlib.sha256(b"uni").hexdigest()
    digests = {n: {"sha256": hashlib.sha256(b"giga").hexdigest()} for n in ("config.json", ex.WEIGHTS)}
    a = make_tar(tmp_path / "phase2_models.tar", [
        ("model_cache/manifest.json", json.dumps({"models": {"prov_gigapath": {"files": digests}}}).encode()),
        *((f"model_cache/prov_gigapath/{n}", b"giga") for n in digests)])
    b = make_tar(tmp_path / "hf.tar", [
        (f"{uni}/refs/main", REVISION.encode()), (f"{uni}/blobs/{good}", b"uni"), (f"{uni}/blobs/{'b' * 40}", b"{}"),
        (f"{uni}/snapshots/{REVISION}/{ex.WEIGHTS}", tarfile.SYMTYPE, f"../../blobs/{good}"),
        (f"{uni}/snapshots/{REVISION}/config.json", tarfile.SYMTYPE, f"../../blobs/{'b' * 40}")])
    ex.prepare_model_cache(tmp_path / "work", ((a, *ex.MODEL_TARS[0][1:]), (b, *ex.MODEL_TARS[1][1:])))
    path = f"{uni}/snapshots/{REVISION}/{ex.WEIGHTS}"
    assert (tmp_path / "work" / path).is_symlink()
    assert ex.verify_weights(tmp_path / "work")["uni2h"][path] == good


def child(tmp_path, *args):
    (tmp_path / "lib").mkdir()
    (tmp_path / "lib/timm.py").write_text(FAKE_TIMM)
    write_models(tmp_path / "work")
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1",
               PYTHONPATH=os.pathsep.join([str(tmp_path / "lib"), str(HERE)]))
    r = subprocess.run([sys.executable, "-c", CHILD, str(tmp_path / "work"), *args], env=env,
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


def test_changed_weights_stop_before_timm_is_imported(tmp_path):
    child(tmp_path, "changed")


def test_encoder_loader_is_offline_and_uses_the_exact_architecture(tmp_path):
    found = child(tmp_path)
    tree = ast.parse((HERE.parent / "molf_audit/vm_extract_uni2h.py").read_text(encoding="utf8"))
    load = next(n for n in tree.body if getattr(n, "name", "") == "load_uni2h_exact")
    d = next(n for n in ast.walk(load) if isinstance(n, ast.Dict))
    want = {k.value: eval(compile(ast.Expression(v), "", "eval")) for k, v in zip(d.keys, d.values)
            if k.value not in ("mlp_layer", "act_layer")}
    assert ast.literal_eval(found.strip()) == sorted((k, repr(v)) for k, v in {**want, "pretrained": True}.items())


def make_tar(path, members):
    """members: (name, bytes) for a file, or (name, tar type, link target)."""
    with tarfile.open(path, "w") as tf:
        for name, value, *target in members:
            info = tarfile.TarInfo(name)
            if target:
                info.type, info.linkname = value, target[0]
                tf.addfile(info)
            else:
                info.size = len(value)
                tf.addfile(info, io.BytesIO(value))
    return path


@pytest.mark.parametrize("prefix", ["hf/", "./hf/", ""])
def test_model_tars_unpack_only_the_two_encoders(prefix, tmp_path):
    uni = f"{prefix}hub/{ex.UNI_REPO}"
    a = make_tar(tmp_path / "phase2_models.tar", [
        ("model_cache/prov_gigapath/pytorch_model.bin", b"w"), ("model_cache/manifest.json", b"{}"),
        ("model_cache/stpath/stfm.pth", b"w")])
    b = make_tar(tmp_path / "hf.tar", [
        (f"{uni}/blobs/abc", b"w"), (f"{uni}/snapshots/a/pytorch_model.bin", tarfile.SYMTYPE, "../../blobs/abc"),
        (f"{prefix}hub/models--other/tf_model.h5", b"never unpacked")])
    work, sources = tmp_path / "work", ((a, *ex.MODEL_TARS[0][1:]), (b, *ex.MODEL_TARS[1][1:]))
    for _ in range(2):  # the second call reuses the finished trees
        ex.prepare_model_cache(work, sources)
    files = {p.relative_to(work).as_posix() for p in work.rglob("*") if p.is_file()}
    assert files == {
        "model_cache/prov_gigapath/pytorch_model.bin", "model_cache/manifest.json",
        f"hf/hub/{ex.UNI_REPO}/blobs/abc", f"hf/hub/{ex.UNI_REPO}/snapshots/a/pytorch_model.bin"}
    assert a.exists() and b.exists()


SYM, HARD = tarfile.SYMTYPE, tarfile.LNKTYPE


@pytest.mark.parametrize("bad,match", [
    (("../evil", b"x"), "unsafe"), (("keep/../../evil", b"x"), "unsafe"), (("/etc/evil", b"x"), "unsafe"),
    (("C:/evil", b"x"), "unsafe"), (("keep\\..\\evil", b"x"), "unsafe"),
    (("other/l", SYM, "../../evil"), "leaves"), (("keep/l", SYM, "/etc/passwd"), "leaves"),
    (("other/l", HARD, "../evil"), "leaves"), (("keep/l", HARD, "keep/a"), "hard link"),
    (("keep/l", SYM, "matrix.mtx.gz"), "sealed"), (("keep/x.h5", b"x"), "sealed"),
    (("keep/fifo", tarfile.FIFOTYPE, ""), "special"), (("./keep/a", b"x"), "duplicate"),
], ids=range(13))
def test_unsafe_tars_are_rejected_before_extraction(bad, match, tmp_path, monkeypatch):
    path = make_tar(tmp_path / "m.tar", [("keep/a", b"x"), bad])
    monkeypatch.setattr(tarfile.TarFile, "extractall", lambda *a, **k: pytest.fail("extracted"))
    with pytest.raises(RuntimeError, match=match):
        ex.prepare_model_cache(tmp_path / "work", ((path, "keep", {"keep"}),))
    assert not any((tmp_path / "work").iterdir())


def test_tar_member_below_a_link_is_rejected(tmp_path):
    path = make_tar(tmp_path / "m.tar", [("keep/d", SYM, "."), ("keep/d/l", b"x")])
    with tarfile.open(path) as tf, pytest.raises(RuntimeError, match="below a link"):
        ex.safe_members(tf, {"keep"})


# ---------------------------------------------------------------- end to end


@pytest.fixture(scope="module")
def synthetic(tmp_path_factory, register):
    """A complete synthetic run, with decoy count files beside every staged input."""
    root = tmp_path_factory.mktemp("e2e")
    reg = ex.synthetic_staging(register, root / "staging")
    for folder in {p.parent for p in (root / "staging").rglob("*") if p.is_file()}:
        for name in ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz"):
            (folder / f"{folder.name}_{name}").write_bytes(b"decoy")
    fetched = []
    with pytest.MonkeyPatch.context() as m:
        real = ex.fetch
        m.setattr(ex, "fetch", lambda uri, dst, staged=True: fetched.append(str(uri)) or real(uri, dst, staged))
        m.setattr(subprocess, "run", lambda *a, **k: pytest.fail("subprocess in an offline run"))
        inv = ex.run(reg, ("F1", "F2"), root / "out", root / "work", ex.mock_weights, load, root / "staging", True, {})
    return dict(root=root, out=root / "out", reg=reg, inv=inv, fetched=fetched)


def load(weights):
    return ex.mock_encoders()


def process(synthetic, spec, out, work, weights=None, is_synthetic=True):
    return ex.process_section(spec, out, work, ex.mock_encoders(), weights or ex.mock_weights(),
                              synthetic["root"] / "staging", is_synthetic, {})


def test_run_fetches_only_images_and_positions(synthetic):
    assert len(synthetic["fetched"]) == 3 * 39  # the preflight reads the positions once more
    assert not any(gate.is_opaque_matrix_file(f) for f in synthetic["fetched"])
    assert not any((synthetic["root"] / "work").iterdir())


@pytest.mark.parametrize("cohort,n_grids", [("F1", 26), ("F2", 23)])
def test_inventory_matches_phase4_eval(cohort, n_grids, synthetic):
    out = synthetic["out"]
    raw = (out / f"units_{cohort}.json").read_bytes()
    obj = json.loads(raw)
    assert set(obj) == {"members", "encoder_weights_sha256", "zero_rna_count_access", "rna_files_touched"}
    assert obj["encoder_weights_sha256"] == ex.mock_weights()
    assert obj["zero_rna_count_access"] is True and obj["rna_files_touched"] == []
    assert all(set(m) == {"path", "sha256"} for m in obj["members"])
    members = ev._members(obj, f"units_{cohort}.json")
    assert len(members) == 3 * n_grids and list(members) == sorted(members)
    assert all(ev._file_hash(out, p) == sha for p, (sha, shared) in members.items())
    # The output tree holds no stray file and no path that the freeze would reject.
    assert {p for p in ev._scan(out) if p.startswith(f"{cohort}/")} == set(members)


def test_grid_artifacts(synthetic):
    for cohort, sections in synthetic["reg"].items():
        for gsm, spec in sections.items():
            for K in ex.grids(spec):
                folder = synthetic["out"] / ex.grid_path(spec, K)
                meta = json.loads((folder / "meta.json").read_text())
                u, f = np.load(folder / "units.npz"), np.load(folder / "embeddings.npz")
                n = len(u["unit_keys"])
                assert set(u.files) == UNIT_FIELDS
                assert set(f.files) == {"uni2h", "gigapath"} and n >= 2
                assert all(f[k].shape == (n, 1536) and f[k].dtype == np.float16 for k in f.files)
                assert all(len(u[k]) == n for k in u.files if k not in (
                    "unit_barcodes_flat", "unit_barcode_offsets", "mpp_pitch"))
                assert list(u["unit_keys"]) == sorted(set(u["unit_keys"]))
                assert (np.diff(u["unit_barcode_offsets"]) == K * K).all()
                assert u["mpp_pitch"] == spec["mpp_pitch"] == meta["mpp_pitch"]
                assert (u["tissue_fraction"] >= 0.5).all() and (u["inside_frac"] >= 0.999).all()
                assert np.array_equal(u["tf_ge_095"], u["tissue_fraction"] >= 0.95)
                want = dict(section=gsm, cohort=cohort, K=K, transform=spec["transform"], synthetic=True,
                            n_units_eligible=n, n_units_dense=int(u["tf_ge_095"].sum()),
                            zero_rna_count_access=True, rna_files_touched=[],
                            encoder_weights_sha256=ex.mock_weights(),
                            input_sha256={r: v["sha256"] for r, v in spec["inputs"].items()})
                assert {k: meta[k] for k in want} == want
                assert (u["box_inside_frac"] >= 0.999).all()
                assert meta["boundary"]["disagreements"] == [] and meta["boundary"]["inside_both"] >= n


def test_transposed_section_reads_the_upright_tissue(synthetic):
    """Undoing the staged transpose must recover the image that the coordinates describe."""
    spec = synthetic["reg"]["F2"]["GSM8283917"]
    again = synthetic["root"] / "again"
    again.mkdir()
    pos, rgb = (f(spec, again, synthetic["root"] / "staging") for f in (ex.load_positions, ex.load_image))
    raw, frame = ex.synthetic_section(spec, seed=sorted(synthetic["reg"]["F2"]).index("GSM8283917"))
    assert np.array_equal(rgb, raw.transpose(1, 0, 2)) and raw.shape != rgb.shape
    assert np.allclose(pos["px"], frame["pxl_col_in_fullres"])
    x, y = np.load(synthetic["out"] / "F2/GSM8283917/units.npz")["centers_px"].max(0)
    assert x < rgb.shape[1] and y < rgb.shape[0]


def one_section(synthetic, tmp_path, cohort="F1"):
    return next(s for s in synthetic["reg"][cohort].values() if s["primary"]), tmp_path / "out"


def test_restart_reuses_finished_grids_and_repairs_partial_ones(synthetic, tmp_path):
    spec, out = one_section(synthetic, tmp_path)
    work = tmp_path / "work"
    both = process(synthetic, spec, out, work)
    assert both == [f"F1/{spec['gsm']}_k6", f"F1/{spec['gsm']}_k3"]
    done = (out / both[0] / "meta.json").stat().st_mtime_ns
    (out / both[1] / "meta.json").unlink()  # a stop before the final write
    (out / both[1] / "embeddings.npz").write_bytes(b"partial")
    assert process(synthetic, spec, out, work) == both[1:] and process(synthetic, spec, out, work) == []
    assert (out / both[0] / "meta.json").stat().st_mtime_ns == done
    old = synthetic["out"] / both[1] / "embeddings.npz"
    assert (out / both[1] / "embeddings.npz").read_bytes() == old.read_bytes()
    with pytest.raises(ValueError, match="fresh --out"):
        process(synthetic, spec, out, work, is_synthetic=False)


@pytest.fixture(scope="module")
def finished(synthetic, tmp_path_factory):
    tmp = tmp_path_factory.mktemp("restart")
    spec, out = one_section(synthetic, tmp, "F2")
    process(synthetic, spec, out, tmp / "work")
    return spec, out, out / ex.grid_path(spec, 1)


ZERO = "0" * 64


@pytest.mark.parametrize("change", [
    lambda d: d.clear(), lambda d: d.pop("units.npz"), lambda d: d.pop("embeddings.npz"),
    lambda d: d.update(extra=ZERO), lambda d: d.update({"units.npz": ""}),
    lambda d: d.update({"units.npz": None}), lambda d: d.update({"units.npz": ZERO}),
    None], ids=["empty", "no-units", "no-embeddings", "extra", "blank", "null", "wrong", "absent"])
def test_restart_needs_exactly_two_valid_output_digests(change, finished):
    spec, out, folder = finished
    raw = (folder / "meta.json").read_bytes()
    meta = json.loads(raw)
    assert ex.verified_meta(out, spec, 1, ex.mock_weights(), True) == meta
    if change:
        change(meta["output_sha256"])
    else:
        del meta["output_sha256"]
    (folder / "meta.json").write_text(json.dumps(meta))
    try:
        with pytest.raises(ValueError, match="output_sha256|units.npz"):
            ex.verified_meta(out, spec, 1, ex.mock_weights(), True)
    finally:
        (folder / "meta.json").write_bytes(raw)


@pytest.mark.parametrize("name", ["units.npz", "embeddings.npz"])
def test_restart_refuses_changed_missing_or_linked_outputs(name, finished, tmp_path):
    spec, out, folder = finished
    path, raw = folder / name, (folder / name).read_bytes()
    try:
        path.write_bytes(b"changed")
        with pytest.raises(ValueError, match="fresh --out"):
            ex.verified_meta(out, spec, 1, ex.mock_weights(), True)
        path.unlink()
        with pytest.raises(ValueError, match="fresh --out"):
            ex.verified_meta(out, spec, 1, ex.mock_weights(), True)
        (tmp_path / "copy").write_bytes(raw)
        os.link(tmp_path / "copy", path)
        with pytest.raises(RuntimeError, match="hard link"):
            ex.verified_meta(out, spec, 1, ex.mock_weights(), True)
    finally:
        path.unlink(missing_ok=True)
        path.write_bytes(raw)


@pytest.mark.parametrize("encoder", ["uni2h", "gigapath"])
def test_restart_refuses_other_model_weights(encoder, finished, synthetic, tmp_path):
    spec, out, _ = finished
    other = dict(ex.mock_weights(), **{encoder: {"mock": ZERO}})
    with pytest.raises(ValueError, match="encoder_weights_sha256"):
        process(synthetic, spec, out, tmp_path / "work", other)
    for bad in ({}, {encoder: {"mock": ZERO}}, dict(other, **{encoder: {}}), dict(other, **{encoder: {"w": "x"}})):
        with pytest.raises(ValueError, match="weight digests"):
            ex.verified_meta(out, spec, 1, bad, True)
    # An F1 inventory pins the weights of a later F2 run, before anything is encoded.
    late = tmp_path / "late"
    late.mkdir()
    (late / "units_F1.json").write_bytes((synthetic["out"] / "units_F1.json").read_bytes())
    never = lambda w: pytest.fail("encoders loaded")  # noqa: E731
    with pytest.raises(ValueError, match="units_F1.json used different"):
        ex.run(synthetic["reg"], ("F2",), late, tmp_path / "w", lambda: other, never,
               synthetic["root"] / "staging", True)


def test_expected_disagreement_is_recorded_and_others_stop_the_run(synthetic, tmp_path):
    staging, work = synthetic["root"] / "staging", tmp_path / "w"
    gsm = next(iter(synthetic["reg"]["F2"]))
    spec = synthetic["reg"]["F2"][gsm]
    pos = ex.load_positions(spec, tmp_path, staging)
    units = ex.build_f2_units(pos)
    # Narrow the image until a unit at its right edge passes one check only.
    side = round(112 / spec["mpp_pitch"])
    x = units["centers_px"][:, 0].max()
    for cut in range(1, 9):
        hw = [spec["raw_image_hw"][0], int(np.floor(x - side / 2 + 0.5)) + side - cut]
        crop, box = ex.inside_fractions(units, spec["mpp_pitch"], hw)
        keys = tuple(units["unit_keys"][(crop >= 0.999) != (box >= 0.999)])
        if keys:
            break
    assert keys
    rgb, _ = ex.synthetic_section(spec)
    rgb[-120:] = 245  # the cut removes the glass at the right, which the white balance needs
    image, item = io.BytesIO(), spec["inputs"]["image"]
    import tifffile
    tifffile.imwrite(image, rgb[:, :hw[1]], photometric="rgb")
    data = ex.gzip.compress(image.getvalue(), 1)
    root = tmp_path / "staging"
    for role in ("image", "positions"):
        name = spec["inputs"][role]["gcs_uri"][len(gate.BUCKET_ROOT) + 1:]
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        (root / name).write_bytes(data if role == "image" else (staging / name).read_bytes())
    item = dict(item, size_bytes=len(data), sha256=hashlib.sha256(data).hexdigest())
    cut_spec = dict(spec, raw_image_hw=hw, inputs=dict(spec["inputs"], image=item))
    path, args = f"F2/{gsm}", (cut_spec, tmp_path / "o", work, ex.mock_encoders(), ex.mock_weights(), root, True)

    for expected in ({}, {path: keys[1:]}, {path: (*keys, "zzz")}):
        with pytest.raises(ex.BoundaryError, match=path):
            ex.process_section(*args, expected)
        with pytest.raises(ex.BoundaryError, match=path):
            ex.preflight({"F2": {gsm: cut_spec}}, ("F2",), work, root, expected)
    assert not (tmp_path / "o").exists()
    summary = ex.preflight({"F2": {gsm: cut_spec}}, ("F2",), work, root, {path: keys})
    assert ex.process_section(*args, {path: keys}) == [path]
    meta = json.loads((tmp_path / "o" / path / "meta.json").read_text())
    assert meta["boundary"] == summary[path]
    assert tuple(d["unit_key"] for d in meta["boundary"]["disagreements"]) == keys
    assert not set(keys) & set(np.load(tmp_path / "o" / path / "units.npz")["unit_keys"])

    # In a full run the same surprise stops everything before any model is touched.
    reg = dict(synthetic["reg"], F2=dict(synthetic["reg"]["F2"], **{gsm: dict(spec, raw_image_hw=hw)}))
    never = lambda *a: pytest.fail("models touched")  # noqa: E731
    with pytest.raises(ex.BoundaryError, match=path):
        ex.run(reg, ("F2",), tmp_path / "out", work, never, never, staging, True, {})
    assert not (tmp_path / "out").exists()


def test_f2_reference_is_the_staging_gate(register):
    ref = ex.f2_reference(register)
    assert len(ref) == 23 and tuple(map(sum, zip(*ref.values()))) == (74044, 49934)
    assert ref["GSM8283912"] == (2064, 71)
    assert (ref["GSM8283917"], ref["GSM8283919"]) == ((2975, 2352), (3036, 1709))
    with pytest.raises(ValueError, match="add up"):
        ex.f2_reference({"F2": list(ref)[1:]})


def test_f2_reconciliation(synthetic, tmp_path, capsys):
    reg, out = {"F1": synthetic["reg"]["F1"], "F2": synthetic["reg"]["F2"]}, tmp_path / "out"
    (out / "F2").parent.mkdir()
    shutil.copytree(synthetic["out"] / "F2", out / "F2")
    metas = {g: json.loads((out / "F2" / g / "meta.json").read_text()) for g in reg["F2"]}
    ref = {g: (m["n_units_eligible"], m["n_units_dense"]) for g, m in metas.items()}

    def go(reference):
        return ex.run(reg, ("F2",), out, tmp_path / "w", ex.mock_weights, load,
                      synthetic["root"] / "staging", True, {}, reference)["F2"]

    inventory = go(ref)
    report = json.loads((out / "f2_reconciliation.json").read_text())
    assert report["match"] and report["total"]["eligible"] == sum(a for a, _ in ref.values())
    assert set(report["transposed_sections"]) == set(ex.TRANSPOSE) and len(report["sections"]) == 23
    assert "WARNING" not in capsys.readouterr().out
    # It is a member of the inventory, so the freeze finds no unlisted file.
    members = ev._members(inventory, "units_F2.json")
    assert len(members) == 70 and ev._file_hash(out, "f2_reconciliation.json") == members["f2_reconciliation.json"][0]
    assert ev._scan(out) - set(members) == {"units_F2.json"}

    go(dict(ref, GSM8283917=(ref["GSM8283917"][0] + 2, ref["GSM8283917"][1] - 1)))
    report = json.loads((out / "f2_reconciliation.json").read_text())
    assert not report["match"] and report["sections_that_differ"] == ["GSM8283917"]
    row = report["transposed_sections"]["GSM8283917"]
    assert (row["eligible_diff"], row["dense_diff"], row["transform"]) == (-2, 1, "transpose_once")
    assert "WARNING: GSM8283917 (transpose_once) differs" in capsys.readouterr().out


@pytest.mark.parametrize("system", ["nt", "posix"])
def test_download_command_per_system(system, tmp_path, monkeypatch):
    calls, dst = [], tmp_path / "GSM1_he.tif"
    monkeypatch.setattr(subprocess, "run", lambda cmd, **k: calls.append(cmd) or dst.write_bytes(b"x"))
    monkeypatch.setattr(ex.shutil, "which", lambda name: f"C:/sdk/{name}.CMD")
    monkeypatch.setattr(ex, "os", Mock(wraps=os, path=os.path))
    ex.os.name = system
    ex.fetch("gs://b/GSM1_he.tif", dst)
    program = "C:/sdk/gcloud.CMD" if system == "nt" else "gcloud"
    assert calls == [[program, "storage", "cp", "--quiet", "gs://b/GSM1_he.tif", str(dst)]]


def test_hard_linked_tif_stops_the_section(synthetic, tmp_path):
    spec, out = one_section(synthetic, tmp_path, "F2")
    staging = tmp_path / "staging"
    for role, item in spec["inputs"].items():
        name = item["gcs_uri"][len(gate.BUCKET_ROOT) + 1:]
        dst = staging / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / role).write_bytes((synthetic["root"] / "staging" / name).read_bytes())
        if role == "image":
            os.link(tmp_path / role, dst)
        else:
            (tmp_path / role).rename(dst)
    with pytest.raises(RuntimeError, match="hard link"):
        ex.process_section(spec, out, tmp_path / "work", {}, ex.mock_weights(), staging, True, {})
    assert not out.exists() and not any((tmp_path / "work").iterdir())


def test_changed_input_bytes_fail(synthetic, tmp_path):
    spec, out = one_section(synthetic, tmp_path, "F2")
    bad = dict(spec, inputs=dict(spec["inputs"], positions=dict(spec["inputs"]["positions"], sha256="0" * 64)))
    with pytest.raises(ValueError, match="staging manifest"):
        process(synthetic, bad, out, tmp_path / "work")
    wrong = dict(spec, mpp_pitch=0.4272)
    with pytest.raises(ValueError, match="fitted mpp"):
        process(synthetic, wrong, out, tmp_path / "work")
    assert not out.exists()


def test_incomplete_cohort_gets_no_inventory(synthetic, tmp_path):
    spec, out = one_section(synthetic, tmp_path)
    process(synthetic, spec, out, tmp_path / "work")
    with pytest.raises(ValueError, match="incomplete"):
        ex.build_inventory(out, "F1", synthetic["reg"], ex.mock_weights(), True)
    assert not (out / "units_F1.json").exists()
    with pytest.raises(ValueError, match="must be separate"):
        ex.run(synthetic["reg"], ("F1",), out, out / "work", ex.mock_weights, load)


def test_cli(tmp_path, capsys):
    ex.main(["--mode", "pilot", "--cohort", "F2", "--out", str(tmp_path / "p")])
    assert "'F2': 69" in capsys.readouterr().out
    assert (tmp_path / "p/units_F2.json").exists() and not (tmp_path / "p/units_F1.json").exists()
    for bad in (["--mode", "extract"], ["--mode", "extract", "--out", "gs://b/x"], ["--mode", "extract", "--cohort", "F3"]):
        with pytest.raises(SystemExit):
            ex.main(bad)


def test_cli_preflight_reads_positions_only(synthetic, tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(ex, "load_register", lambda: synthetic["reg"])
    monkeypatch.setattr(ex, "load_image", lambda *a: pytest.fail("image read"))
    ex.main(["--mode", "preflight", "--cohort", "F2", "--work", str(tmp_path / "w"),
             "--staging-root", str(synthetic["root"] / "staging")])
    found = json.loads(capsys.readouterr().out)
    assert found["preflight"] == "passed" and len(found["grids"]) == 23 and found["rna_files_touched"] == []
    assert all("tissue_positions" in p for p in ex.TOUCHED) and len(ex.TOUCHED) >= 23


def test_cli_locks_the_expected_disagreements(synthetic, tmp_path, monkeypatch):
    """The synthetic F1 grids have no disagreement, so the locked list must stop them."""
    monkeypatch.setattr(ex, "load_register", lambda: synthetic["reg"])
    args = ["--mode", "preflight", "--cohort", "F1", "--staging-root", str(synthetic["root"] / "staging")]
    with pytest.raises(ex.BoundaryError) as error:
        ex.main(args)
    assert str(error.value).count("disagree on") == 2 and "r00068_c00044" in str(error.value)
    ex.main([*args, "--expect-disagreements", "none"])


@local_only
def test_live_phase3_code_hash_is_unchanged():
    code = "import run; print(run.code_hash())"
    env = dict(os.environ, PYTHONPATH=str(HERE.parent / "phase3_shootout"), PYTHONDONTWRITEBYTECODE="1")
    r = subprocess.run([sys.executable, "-B", "-c", code], env=env, capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.split()[-1] == PHASE3_CODE, r.stderr


# ---------------------------------------------------------------- VM launcher (not run on the VM)

if "PHASE4_ON_VM" not in os.environ:
    import launch_phase4_extract_vm as launcher

SCRIPT = HERE / "vm_phase4_extract_startup.sh"
JOBS = (HERE / "../../../../tools/ops_dashboard/jobs.json").resolve()  # /opt/phase4 has fewer parents


@local_only
def test_bundle_is_small_complete_and_runs_alone(tmp_path):
    script = launcher.startup()
    print(f"startup script: {len(script)} bytes")
    assert len(script.encode()) < 256 * 1024 and "\r" not in script
    assert "--working-directory=/opt/phase4/partition_f bash vm_phase4_extract_startup.sh" in script
    blob = script.split("<<'PAYLOAD' | tar xJ\n")[1].split("\nPAYLOAD\n")[0]
    with tarfile.open(fileobj=io.BytesIO(base64.b64decode(blob)), mode="r:xz") as archive:
        assert set(archive.getnames()) == set(launcher.FILES)
        assert not any(gate.is_opaque_matrix_file(n) for n in archive.getnames())
        for name, source in launcher.FILES.items():
            assert archive.extractfile(name).read() == (HERE.parent / source).read_bytes()
        archive.extractall(tmp_path)
    # Pins must hold for the unpacked bytes, and the VM must collect the tests without the launcher.
    env = dict(os.environ, PHASE4_ON_VM="1", PYTHONDONTWRITEBYTECODE="1")
    r = subprocess.run(
        [sys.executable, "-B", "-m", "pytest", "-p", "no:dash", "-p", "no:cacheprovider", "-q",
         "test_phase4_extract_images.py", "-k", "register or reference or covariates or architecture"],
        cwd=tmp_path / "partition_f", env=env, capture_output=True, text=True)
    assert r.returncode == 0 and "skipped" not in r.stdout, r.stdout + r.stderr


@local_only
def test_bundle_size_limit(monkeypatch):
    monkeypatch.setattr(launcher.base64, "b64encode", lambda b: b"x" * 256 * 1024)
    with pytest.raises(ValueError, match="too large"):
        launcher.startup()


def cli(monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", ["x", "--zone", "z", *args])
    return launcher.main()


@pytest.fixture
def cloud(monkeypatch):
    """Scripted gcloud replies (code, stdout, stderr). The last describe reply repeats."""
    monkeypatch.setattr(launcher.time, "sleep", lambda s: None)

    def install(describe=(), **replies):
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


@local_only
def test_dry_run_calls_nothing(monkeypatch, cloud, capsys):
    calls = cloud()
    assert cli(monkeypatch) == 0 and calls == []
    out = capsys.readouterr().out
    for flag in (
            "morphot-f-extract-gpu", "--machine-type=a2-highgpu-1g", "--provisioning-model=STANDARD",
            "--max-run-duration=4h", "--instance-termination-action=DELETE", "--boot-disk-auto-delete",
            "--boot-disk-size=150GB", "--no-restart-on-failure"):
        assert f"'{flag}'" in out


@local_only
@pytest.mark.parametrize("cat,expected", [
    ((0, '{"rc": 0, "vm_id": "123"}', ""), 0), ((0, '{"rc": 65, "vm_id": "123"}', ""), 65),
    ((0, '{"rc": 0, "vm_id": "999"}', ""), 70), ((1, "", "404"), 70), (EXPIRED, 77)])
def test_launch_returns_the_result_of_its_own_vm(monkeypatch, cloud, cat, expected):
    calls = cloud([RUNNING, STOPPED], cat=cat)
    assert cli(monkeypatch, "--launch") == expected
    assert [v for c in calls[:4] for v in ("create", "describe", "delete") if v in c] == [
        "create", "describe", "describe", "delete"]
    assert launcher.ROOT + "/exit_status.json" in calls[4]


@local_only
def test_supervision_survives_logins_and_outages(monkeypatch, cloud, capsys):
    cloud([RUNNING, EXPIRED])
    assert cli(monkeypatch, "--launch") == 77
    assert "launch_phase4_extract_vm.py --zone z --supervise 123" in capsys.readouterr().err
    cloud([STOPPED], cat=(0, '{"rc": 0, "vm_id": "123"}', ""))
    assert cli(monkeypatch, "--supervise", "123") == 0
    cloud([(1, "", "connection reset")])
    assert cli(monkeypatch, "--supervise", "123") == 75
    cloud(create=(1, "", "ZONE_RESOURCE_POOL_EXHAUSTED"))
    assert cli(monkeypatch, "--launch") == 1
    calls = cloud([STOPPED])
    with pytest.raises(RuntimeError, match="ownership"):
        cli(monkeypatch, "--supervise", "456")
    assert len(calls) == 1


# The startup script, run for real with fake commands.
FAKES = {
    "gcloud": """echo "gcloud $*" >>"$FAKE/events"
case "$*" in *"rsync"*"--exclude"*) [ -z "${SYNC_FAILS:-}" ] || exit 1 ;; esac
local_path() { case "$1" in gs://*) echo "$FAKE/gcs/${1#gs://}" ;; *) echo "$1" ;; esac; }
from=$(local_path "${@: -2:1}"); to=$(local_path "${!#}")
case "$2" in
cp) mkdir -p "$(dirname "$to")"; cp "$from" "$to" ;;
rsync) [ -d "$from" ] || exit 1; mkdir -p "$to"; cp -r "$from/." "$to/" ;;
esac""",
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
    "python3": """case "$*" in
*torch.cuda*) echo cuda >>"$FAKE/events"; exit "${CUDA_RC:-0}" ;;
*pytest\\ -p*) echo "tests $(cat "$HB_DIR/stage") $*" >>"$FAKE/events"
    for n in 1 2 "${THIRD-3}"; do [ -z "$n" ] || echo "t.py::test_real_symlink_$n PASSED [ 1%]"; done
    [ -z "${SKIP:-}" ] || echo "t.py::test_other SKIPPED [ 2%]"
    exit "${TEST_RC:-0}" ;;
"-B - "*) cat >/dev/null; [ -d "$3" ] && echo "weights $(cat "$HB_DIR/stage")" >>"$FAKE/events"; exit "${WEIGHTS_RC:-0}" ;;
*"--mode extract"*) echo "extract $(cat "$HB_DIR/stage") $*" >>"$FAKE/events" ;;
*) echo "python3 $*" >>"$FAKE/events"; exit 0 ;;
esac
find out -type f | sort >"$FAKE/restored"
mkdir -p out/F1/new_k6; echo '{}' >out/F1/new_k6/meta.json
[ -z "${HANG:-}" ] || { touch "$FAKE/hanging"; exec /usr/bin/sleep 20; }
exit "${EXTRACT_RC:-0}"
""",
}


def find_bash():
    git = shutil.which("git")  # On Windows, plain bash can be WSL.
    if os.name == "nt" and git:
        for parent in Path(git).parents:
            if (parent / "bin/bash.exe").exists():
                return str(parent / "bin/bash.exe")
    return shutil.which("bash")


@pytest.fixture
def box(tmp_path):
    work = tmp_path / "vm"
    work.mkdir()
    for source in (SCRIPT, HERE.parent / "phase3_shootout/vm_heartbeat.sh"):
        shutil.copy(source, work)
    (tmp_path / "bin").mkdir()
    for name, body in FAKES.items():
        path = tmp_path / "bin" / name
        path.write_text("#!/bin/bash\n" + body + "\n", newline="\n")
        path.chmod(0o755)
    env = dict(os.environ, FAKE=tmp_path.as_posix(), HB_DIR=(tmp_path / "hb").as_posix(),
               PHASE4_DIR=work.as_posix())

    def execute(body="bash vm/vm_phase4_extract_startup.sh", **extra):
        head = ('cd "$FAKE"; [ -x /usr/bin/cygpath ] && FAKE=$(cygpath -u "$FAKE")\n'
                'export PATH="$FAKE/bin:$PATH"\n')
        (tmp_path / "t.sh").write_text(head + body, newline="\n")
        return subprocess.run([find_bash(), str(tmp_path / "t.sh")], env=dict(env, **extra),
                              capture_output=True, text=True, timeout=110)

    execute.root = tmp_path / "gcs/agrosbio-morphot-data/experiments/phase4_blinded_images"
    execute.work, execute.tmp = work, tmp_path
    yield execute
    execute("systemctl stop x")


def ended(box, r, rc):
    """The checks that hold for every end of the script. Returns the worker events in order."""
    log = (box.work / "logs/startup.log").read_text()
    assert r.returncode == rc, log + r.stderr
    status = json.loads((box.root / "exit_status.json").read_text())
    assert (status["rc"], status["vm_id"]) == (rc, "12345")
    assert (box.root / "EXTRACT_FAILED").exists() == (rc != 0)
    assert (box.tmp / "shutdown").read_text().strip() == "-h now"
    beat = json.loads((box.root / "heartbeat.json").read_text())
    assert beat["stage"] == ("failed" if rc else "finished") and "Heartbeat" not in log
    assert (box.root / "logs/startup.log").exists()
    events = (box.tmp / "events").read_text().splitlines()
    return [e for e in events if e.split()[0] in ("cuda", "tests", "weights", "extract")]


@local_only
def test_startup_runs_the_steps_in_order(box, monkeypatch):
    done = box.root / "F2/done"
    for name in ("units.npz", "embeddings.npz", "meta.json"):
        done.mkdir(parents=True, exist_ok=True)
        (done / name).write_text("{}")
    (box.root / "F2/torn").mkdir()
    (box.root / "F2/torn/meta.json").write_text("{}")
    events = ended(box, box(), 0)
    assert [e.split()[:2] for e in events] == [["cuda"], ["tests", "tests"], ["weights", "weights"], ["extract", "extract"]]
    assert "-B -m pytest -p no:dash -p no:cacheprovider -v test_phase4_extract_images.py" in events[1]
    # Only the complete grid of the earlier VM is reused.
    assert (box.tmp / "restored").read_text().split() == [
        "out/F2/done/embeddings.npz", "out/F2/done/meta.json", "out/F2/done/units.npz"]
    assert (box.root / "F1/new_k6/meta.json").exists()
    everything = (box.tmp / "events").read_text().splitlines()
    installs = [e for e in everything if " -m pip " in e]
    assert "timm==1.0.32" in installs[0] and "uninstall" in installs[1] and "torchaudio" in installs[1]
    assert "Restart=always" in (box.tmp / "systemd").read_text()
    # The real parser accepts the real command line and keeps the locked boundary list.
    seen = []
    monkeypatch.setattr(ex, "load_register", lambda: {"F2": {}})
    monkeypatch.setattr(ex, "f2_reference", lambda register: "ref")
    monkeypatch.setattr(ex, "run", lambda *a, **k: seen.append((a, k)) or {})
    ex.main(events[3].split("phase4_extract_images.py ")[1].split())
    (_, cohorts, out, work, _, _, root), kw = seen[0]
    assert (cohorts, out, root) == (("F1", "F2"), "out", gate.BUCKET_ROOT) and "/work." in work
    assert kw == dict(expected=ex.LOCKED_DISAGREEMENTS, reference="ref")


@local_only
@pytest.mark.parametrize("fault,rc,last", [
    (dict(CUDA_RC="1"), 1, "cuda"), (dict(TEST_RC="1"), 1, "tests"), (dict(SKIP="1"), 65, "tests"),
    (dict(THIRD=""), 65, "tests"), (dict(WEIGHTS_RC="1"), 1, "weights"), (dict(EXTRACT_RC="3"), 3, "extract"),
    (dict(SYNC_FAILS="1"), 74, "extract")], ids=["cuda", "tests", "skip", "no-symlink", "weights", "extract", "sync"])
def test_startup_faults_stop_the_run(box, fault, rc, last):
    assert ended(box, box(**fault), rc)[-1].split()[0] == last


@local_only
def test_stopped_unit_is_not_a_success(box):
    body = """bash vm/vm_phase4_extract_startup.sh & job=$!
for _ in $(seq 1 300); do [ -f hanging ] && break; /usr/bin/sleep 0.1; done
/usr/bin/sleep 0.5; kill -TERM $job; wait $job"""
    ended(box, box(body, HANG="1"), 143)


@local_only
def test_script_and_dashboard_entry_match_the_launcher(register):
    text = SCRIPT.read_text()
    assert b"\r" not in SCRIPT.read_bytes() and not re.search(r"^\s*wait\s*(#.*)?$", text, re.M)
    assert re.search(r"^root=(\S+)$", text, re.M)[1] == launcher.ROOT
    assert re.search(r"^staging=(\S+)$", text, re.M)[1] == gate.BUCKET_ROOT
    job = next(j for j in json.loads(JOBS.read_text())["jobs"] if j["id"] == "phase4_blinded_extract")
    assert job["vm"] == launcher.VM_NAME
    assert job["watch"]["failed_uri"] == launcher.ROOT + "/EXTRACT_FAILED"
    sys.path.insert(0, str(JOBS.parent))
    import collectors
    rx = collectors.glob_rx(job["uri"])
    grids = [ex.grid_path(s, K) for c in register.values() for s in c.values() for K in ex.grids(s)]
    assert len(grids) == job["total"] == 49
    assert all(rx.match(f"{launcher.ROOT}/{g}/meta.json") for g in grids)
    for other in ("heartbeat.json", "logs/weights.json", "units_F1.json", grids[0] + "/units.npz"):
        assert not rx.match(f"{launcher.ROOT}/{other}")
