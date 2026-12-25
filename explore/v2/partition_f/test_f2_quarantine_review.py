"""Offline F2 checks. Use local reports, synthetic arrays and the three overlays."""
import copy
import io
import sys
from pathlib import Path

import numpy as np
import pytest
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify_f2_quarantine as v

report = v.read_json(v.HERE / "f2_quarantine_review.json")
rows = report["sections"]
v1 = v.read_json(v.V1)
v2 = v.read_json(v.HERE / "eligibility_amendment_v2.json")
orig = v.read_json(v.GATES)["cohorts"]["F2"]["sections"]


@pytest.mark.parametrize("name", ["x.h5", "x.HDF5", "x.mtx", "x.mtx.gz", "barcodes.tsv.gz",
                                 "x_features.tsv", "matrix.mtx.tif.gz",
                                 "raw_feature_bc_matrix.png", "filtered_feature_bc_matrix.csv"])
def test_reject_before_copy(monkeypatch, tmp_path, name):
    assert v.is_opaque_matrix_file(name)
    entries = v.inputs()
    entries[v.TRANSPOSE[-1], "he_file"]["filename"] = name
    monkeypatch.setattr(v, "inputs", lambda: entries)
    monkeypatch.setattr(v.subprocess, "run", lambda *a, **kw: pytest.fail("cloud access"))
    with pytest.raises(ValueError, match="Opaque"):
        v.acquire(tmp_path, True)
    assert not list(tmp_path.iterdir())


def test_exact_allowlist():
    entries = v.inputs()
    assert set(entries) == {(g, r) for g in v.TARGETS for r in v.ROLES}
    assert len(entries) == 12
    assert report["zero_rna_count_access"] is True and report["rna_files_touched"] == []
    assert report["inputs_sha256"] == {e["filename"]: e["sha256"] for e in entries.values()}
    for (gsm, role), entry in entries.items():
        v.validate(gsm, role, entry)
        for edit in [dict(gcs_uri=entry["gcs_uri"] + "*"), dict(opaque_rna_file=True),
                     dict(filename="other.tif.gz"), dict(gsm="GSM0000000")]:
            with pytest.raises(ValueError):
                v.validate(gsm, role, {**entry, **edit})


def test_immutable_sources_and_scope():
    assert v.sha(v.GATES) == v1["source_sha256"] == report["gate_sha256"]
    assert v.sha(v.HERE / "GATES_F_SUMMARY.md") == "1b530a59d2c92736477c835a656324e33653fc1a0bdb4d36390ace979749d9b8"
    assert v.sha(v.V1) == v2["previous_sha256"] == report["v1_sha256"]
    assert v1["version"] == 1 and v2["version"] == 2
    assert v1["cohorts"]["F1"] == v2["cohorts"]["F1"]
    old, new = [x["cohorts"]["F2"]["sections"] for x in (v1, v2)]
    assert set(old) == set(new) == set(orig)
    assert {g for g in old if old[g] != new[g]} == set(v.TARGETS) == set(rows)
    for g in old:
        assert new[g]["original_flags"] == old[g]["original_flags"] == orig[g]["gate_flags"]
        assert new[g]["original_dim_error"] == orig[g]["G1"]["dim_max_rel_err"]
        if g in rows:
            assert old[g]["status"] == "quarantine" and new[g]["status"] == "eligible"
            assert new[g]["review_verdict"] == rows[g]["verdict"] == v.verdict(g, rows[g])


def test_d4_names_relative_to_raw():
    raw = np.random.default_rng(43).integers(0, 256, (44, 61), dtype=np.uint8)
    png = io.BytesIO()
    Image.fromarray(raw.T).save(png, "PNG")
    scores = v.d4_scores(raw.T, png.getvalue(), True)
    assert scores == pytest.approx(v.gate.hires_ncc(raw, png.getvalue())["ncc_by_transform"])
    assert scores["transpose"] == pytest.approx(1)


@pytest.mark.parametrize("gsm", v.TARGETS)
def test_geometry_and_mask(gsm):
    r = rows[gsm]
    transposed = gsm in v.TRANSPOSE
    assert r["fullres_wh"] == (r["raw_wh"][::-1] if transposed else r["raw_wh"])
    expected = np.array(r["hires_wh"]) / r["tissue_hires_scalef"]
    assert r["dim_error"] == pytest.approx(max(abs(r["fullres_wh"] - expected) / expected))
    assert r["dim_error"] < .001
    assert .98 <= r["axis_ratio"] <= 1.02
    assert .4263 <= r["mpp_pitch"] <= .4274
    assert r["mpp_pitch"] == pytest.approx(100 / r["pitch_px"])
    scores = r["ncc_by_raw_orientation"]
    assert set(scores) == set(v.gate.ORIENT)
    assert max(scores, key=scores.get) == ("transpose" if transposed else "identity")
    assert r["hires_ncc"] == max(scores.values()) >= .9
    assert r["margin"] == max(scores.values()) - sorted(scores.values())[-2] > .38
    assert set(r["corners"]) == {"TL", "TR", "BL", "BR"}
    for c in r["corners"].values():
        assert c["inside"] and c["scale_residual_px"] < .17 and c["ncc"] > .997
        assert c["xy_hires"] == pytest.approx(np.array(c["xy_fullres"]) * r["tissue_hires_scalef"])
    m = r["mask"]
    assert m["tp"] + m["fn"] == m["in_tissue"] == m["complete_inside"]
    assert m["fp"] + m["tn"] == m["outside"] == 4992 - m["in_tissue"]
    assert m["dice"] == 2*m["tp"] / (2*m["tp"] + m["fn"] + m["fp"])
    assert m["dice"] == orig[gsm]["gate_flags"]["min_dice"]
    g3 = orig[gsm]["image_gates"]["variants"]["min"]["G3"]
    for t in ("0.50", "0.95"):
        assert m["tf_ge_" + t.replace(".", "_")] == g3["tissue_fraction_ge_" + t]
    if transposed:
        assert r["verdict"] == "release_to_eligible" and r["original_dim_error"] > .01


@pytest.mark.parametrize("gsm", v.TARGETS)
def test_overlay(gsm):
    path = v.HERE / "quarantine_overlays" / rows[gsm]["overlay"]
    assert path.name == gsm + ".png" and path.stat().st_size < 300000
    with Image.open(path) as im:
        assert im.size == (1000, 690) and im.format == "PNG"
        im.verify()


def test_mask_review():
    r = rows[v.MASK_CASE]
    assert r["verdict"] == "release_with_mandatory_sensitivity_exclusion"
    m = r["mask"]
    d = m["diagnosis"]
    assert m["fn_rate_inside"] == 2203/4423 and m["fp_rate_outside"] == 5/569
    assert d["fn_before_cleanup"] + d["fn_added_by_cleanup"] == m["fn"] == 2203
    assert d["fn_above_outside_p95"] == 2040
    assert d["median_mean_min_signal"]["fn"] > d["outside_p95_mean_min_signal"]
    assert (m["tf_ge_0_50"], m["tf_ge_0_95"]) == (2064, 71)


def test_failed_checks_prevent_release():
    for g, r in rows.items():
        for field, value in (("dim_error", .001), ("hires_ncc", .89), ("margin", .01),
                             ("axis_ratio", 1.03), ("mpp_pitch", .362)):
            assert not v.verdict(g, {**r, field: value}).startswith("release_")
        changed = copy.deepcopy(r)
        changed["corners"]["BR"]["inside"] = False
        assert not v.verdict(g, changed).startswith("release_")


def test_slide_inference():
    f2 = v2["cohorts"]["F2"]
    assert f2["mandatory_sensitivity_exclude"] == [v.MASK_CASE]
    for key, n, omit in (("primary", 23, []), ("without_GSM8283912", 22, [v.MASK_CASE])):
        s = v.summary(f2["sections"], omit)
        assert s == report[key] == f2[key]
        assert s["n_sections"] == s["n_donors"] == n
        assert set(s["donors_by_slide"]) == {f"Visium{i}" for i in range(2, 9)}
        assert ("P5659" in s["donors_by_slide"]["Visium6"]) == (n == 23)
        assert s["n_slides"] == 7 and s["slide_p_min"] == 2 / 128

