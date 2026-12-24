"""Assemble gates_results.json and gstar_*.json from the three raw VM outputs (gates_raw/raw_gates_<cohort>.json.gz).
The frozen decision rules (PROTOCOL.md section 3) are applied HERE, to measurements only; no count array is read anywhere.

  python build_gates_results.py
"""
import gzip
import hashlib
import json
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
RAW = HERE / "gates_raw"
PROV = json.loads((HERE / "provenance.json").read_text(encoding="utf-8"))
COH = {c["cohort_id"]: c for c in PROV["cohorts"]}
LUNG, BRCA, LIVER = "visium_ffpe_lung_gse273378", "visium_hd_breast_prostate_gse359140", "visium_hd_liver_zenodo24721402"
MIN_UNITS = 500
# Sections whose deposited HE.tif is a 2x-downsampled CROP of the Space Ranger frame: the frame is RECOVERED from alignment.json
# (recover_frames_vm.py) and accepted only if the HE.tif rendered through the recovered affine matches the hires PNG at NCC >= 0.90.
RECOVERED = ("GSM10279693", "GSM10279695", "GSM10279696")


SPOT_UM_ = 55.0
REC = None


def load(name):
    with gzip.open(RAW / f"raw_gates_{name}.json.gz", "rt", encoding="utf-8") as f:
        return json.load(f)


def sha_text(t):
    return hashlib.sha256(t.encode()).hexdigest()


def pick_variant(secs_ig):
    """Mask variant chosen ONCE for every cohort: higher median Dice at the chosen transform over all sections (ties -> 'min')."""
    med = {}
    for v in ("sat", "min"):
        x = [ig["variants"][v]["G2"]["dice_at_chosen"] for ig in secs_ig if ig["variants"][v]["G2"]["dice_at_chosen"] is not None]
        med[v] = statistics.median(x)
    return ("min" if med["min"] >= med["sat"] else "sat"), med


def decide(ig, g1, variant, hd, owner_dim_err, recovery=None):
    v = ig["variants"][variant]
    g2, g3 = v["G2"], v["G3"]
    ncc = ig["hires_ncc"]
    chosen = g2["chosen_transform"]
    s = g2["search"]
    prec_rec = g2["identity_precision_recall"]
    uninformative = g1["n_in_tissue"] / max(g1["n_positions"], 1) > 0.90      # CytAssist deposits flag (almost) every lattice spot in_tissue
    shift_ok = abs(s["best_shift_pitches_x"]) <= 0.5 and abs(s["best_shift_pitches_y"]) <= 0.5 and abs(s["best_scale"] - 1) <= 0.025
    no_gain = (s["best_dice"] - s["dice_at_zero_shift_unit_scale"]) <= 0.10
    ncc_at_chosen = ncc["ncc_by_transform"].get(chosen) if chosen else None
    checks = {
        "dimensions_within_0.5pct": (owner_dim_err is not None and owner_dim_err <= 0.005),
        "ncc_at_chosen_ge_0.90": bool(ncc_at_chosen is not None and ncc_at_chosen >= 0.90),
        "shift_scale_ok_or_no_dice_gain": bool(uninformative or shift_ok or no_gain),
        "axis_ratio_within_2pct": abs(g1["lattice"]["axis_ratio_mpp_x_over_y"] - 1) <= 0.02,
    }
    if recovery is not None:       # the full-res dimension test is replaced by the checks of the recovered affine
        checks.pop("dimensions_within_0.5pct")
        checks["recovered_affine_fit_rms_le_1_fullres_px"] = bool(recovery["chain"]["fit_rms_fullres_px"] <= 1.0)
        checks["header_mpp_within_2pct_of_pitch"] = bool(recovery["G1_he_tif_frame"]["mpp_header_vs_pitch_rel_diff"] <= 0.02)
        checks["all_spots_inside_he_tif"] = bool(recovery["G1_he_tif_frame"]["spots_inside_image"] == g1["n_positions"])
        checks["template_search_peak_at_recovered_position"] = bool(recovery["verification"]["template_peak_matches_chain_within_2_hires_px"])
        checks["orientation_nulls_and_shifts_below_0.90"] = bool(recovery["verification"]["all_nulls_below_pass"])
    frame_verified = all(checks.values())
    d = g2["dice_at_chosen"]
    if not frame_verified:
        action, reason = "drop", "frame not verified: " + ", ".join(k for k, ok in checks.items() if not ok)
    elif g2["ambiguous_tie"]:
        action, reason = "exclude", "ambiguous transform tie"
    elif uninformative:
        action, reason = "keep_frame_only", ("in_tissue flags %.1f%% of the lattice, so the mask-vs-in_tissue Dice (%.3f) carries no information; frame verified by "
                                             "dimensions and image-to-image NCC only; local lattice displacement cannot be tested" % (100 * g1["n_in_tissue"] / g1["n_positions"], d))
    elif d is None or d < 0.70:
        action, reason = "exclude_confirmatory_S5_mask_limited", f"mask Dice {d:.3f} < 0.70 with frame verified"
    elif d < 0.80:
        action, reason = "keep_flagged", f"mask Dice {d:.3f} in [0.70, 0.80)"
    else:
        action, reason = "keep", f"mask Dice {d:.3f}"
    units = g3["tissue_fraction_ge_0.50"] if not hd else v["G3_hd_tiles"].get("tiles_ge75pct_and_patch_tissue_ge_0.50", 0)
    if action in ("keep", "keep_flagged", "keep_frame_only") and units < MIN_UNITS:
        action, reason = "drop", f"only {units} eligible units (< {MIN_UNITS})"
    return {
        "orientation": {"transform_applied": chosen, "chosen_by": g2["chosen_by"], "dice_by_transform": g2["dice_by_transform"],
                        "dice_at_chosen": d, "dice_identity": g2["identity_dice"], "ncc_identity": ncc["identity_ncc"],
                        "ncc_best": ncc["best_ncc"], "ncc_best_transform": ncc["best_transform"], "ncc_at_chosen": ncc_at_chosen,
                        "dice_best_transform": g2["best_transform"], "dice_best": g2["best_dice"],
                        "search": s, "in_tissue_uninformative": uninformative,
                        "precision_recall_at_identity": g2["identity_precision_recall"]},
        "frame_checks": checks, "frame_verified": frame_verified, "G2_action": action, "G2_reason": reason,
        "mask_variant": variant, "G3": g3, "G3_hd_tiles": v.get("G3_hd_tiles"), "eligible_units_ge_0.50": units,
    }


def g1_view(g1):
    L = g1["lattice"]
    out = {"mpp_pitch": g1["mpp_pitch"], "mpp_median_nn": L["mpp_nn"], "mpp_axis_x": L["mpp_x"], "mpp_axis_y": L["mpp_y"],
           "axis_ratio_x_over_y": L["axis_ratio_mpp_x_over_y"], "lattice_residual_rms_px": L["residual_rms_px"],
           "n_lattice_positions": g1["n_positions"], "n_in_tissue": g1["n_in_tissue"], "lattice_extent_um": g1["lattice_extent_um"],
           "mpp_from_spot_diameter": g1.get("mpp_spot_diameter"), "mpp_scalefactors_field": g1.get("mpp_scalefactors_field"),
           "mpp_aperio_header": g1.get("mpp_aperio_header"), "image_hw_px": g1.get("image_hw_px"), "hires_hw_px": g1.get("hires_hw_px"),
           "dim_rel_err_vs_hires_over_scalef": g1.get("dim_rel_err_vs_expected")}
    for ref in ("mpp_from_spot_diameter", "mpp_scalefactors_field", "mpp_aperio_header"):
        if out[ref]:
            out[f"rel_diff_{ref}_vs_pitch"] = out[ref] / g1["mpp_pitch"] - 1
    out["pitch_disagrees_gt_2pct_with"] = [r for r in ("mpp_from_spot_diameter", "mpp_scalefactors_field", "mpp_aperio_header")
                                           if out.get(f"rel_diff_{r}_vs_pitch") is not None and abs(out[f"rel_diff_{r}_vs_pitch"]) > 0.02]
    return out


def gstar(cohort_tag, feats_by_section, molf_n):
    """G* = MoLF symbols present in EVERY section's Gene Expression table, with any symbol duplicated in any table removed."""
    sets = [set(f["symbols"]) for f in feats_by_section.values()]
    dup = set().union(*[set(f["duplicated_symbols"]) for f in feats_by_section.values()])
    inter = set.intersection(*sets)
    molf = set(json.loads((HERE / "gene_strata.json").read_text())["strata"])           # = the 1,386 MoLF symbols, upper-cased
    g = sorted((inter & molf) - dup)
    tables = sorted({f["feature_table_sha256"] for f in feats_by_section.values()})
    out = {"cohort": cohort_tag, "n_sections": len(sets), "n_molf_genes": len(molf), "n_gstar": len(g),
           "n_molf_in_union_of_tables": len(set().union(*sets) & molf), "n_molf_in_every_table": len(inter & molf),
           "n_molf_removed_as_duplicated_symbol": len((inter & molf) & dup), "duplicated_symbols_in_any_table_among_molf": sorted((inter & molf) & dup),
           "n_distinct_feature_tables": len(tables), "feature_table_sha256": tables,
           "meets_800_threshold": len(g) >= 800, "symbol_normalization": "strip + upper-case; Gene Expression features only",
           "gstar_sha256": sha_text("\n".join(g)), "genes": g}
    assert out["n_molf_genes"] == molf_n
    return out


def write_summary(res):
    rows = ["# Pre-freeze gate outcomes per section (generated by build_gates_results.py from gates_results.json)", "",
            "mpp = pitch-derived um/px; tf = transform applied to the image; NCC = image-to-image vs the Space Ranger hires image; Dice = tissue mask vs `in_tissue` at the chosen transform; "
            "units = eligible units at tissue fraction >= 0.50; tf95 / int = units at >= 0.95 / eroded interior.", "",
            "| cohort | section | donor | mpp | frame owner | tf (by) | NCC | Dice | action | units | tf95 | int |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    names = {LUNG: "L", BRCA: "GSE359140", LIVER: "H"}
    for c, sec in res["sections"].items():
        for k, v in sec.items():
            o, g3 = v["orientation"], v["G3"]
            nc = o["ncc_at_chosen"]
            d = o["dice_at_chosen"]
            rows.append("| %s | %s | %s | %.4f | %s | %s (%s) | %s | %s | %s | %d | %d | %d |" % (
                v.get("cohort", names[c]), k, v["donor"], v["G1"]["mpp_pitch"], v.get("coordinate_frame_owner", "image"), o["transform_applied"], o["chosen_by"],
                "-" if nc is None else "%.3f" % nc, "-" if d is None else "%.3f" % d, v["G2_action"], v["eligible_units_ge_0.50"],
                g3.get("tissue_fraction_ge_0.95", 0), g3.get("interior_eroded_56um", 0)))
    (HERE / "gates_summary.md").write_text("\n".join(rows) + "\n", encoding="utf-8")


def main():
    lung, brca, liver = load("lung"), load("brca"), load("liver")
    global REC
    with gzip.open(RAW / "raw_recover_brca.json.gz", "rt", encoding="utf-8") as f:
        REC = json.load(f)
    # ---- collect image gates for variant choice
    allig = [s["image_gates"] for s in lung["sections"].values()]
    for s in brca["sections"].values():
        own = s["coordinate_frame_owner"]["owner"]
        allig.append(s["images"][own]["image_gates"])
    allig += [s["image_gates"] for k, s in liver["sections"].items() if k != "M6_crop_mapping"]
    variant, med = pick_variant(allig)

    res = {"schema_version": 1, "mask_variant_frozen": variant, "mask_variant_median_dice": med,
           "mask_spec": lung["mask_spec"], "policy": {
               "rna_count_arrays_opened": False,
               "allowed_matrix_file_access": "feature names / ids / feature types only (features.tsv.gz or /matrix/features/*)",
               "h5_dataset_paths_accessed": sorted({p for r in (lung, brca, liver) for p in r["h5_dataset_paths_accessed"]}),
               "h5_open_calls": sum(r["h5_open_calls"] for r in (lung, brca, liver)),
               "vm": "morphot-p2gate-cpu (e2-standard-8, us-central1-c, 100 GB pd-balanced, ephemeral)",
               "frame_recovery_vm": "morphot-p2align-cpu (e2-standard-8, us-central1-c, 100 GB, ephemeral; deleted, 0 morphot-p2align-* VMs or disks remain)",
               "frame_recovery_h5_files_opened": 0, "frame_recovery_matrix_members_extracted": 0}}
    sections = {}

    # ---------------------------------------------------------------- lung
    L = {}
    smp = {s["gsm"]: s for s in COH[LUNG]["samples"]}
    for gsm, s in lung["sections"].items():
        d = decide(s["image_gates"], s["G1"], variant, False, max(s["G1"].get("dim_rel_err_vs_expected", [9, 9])))
        L[gsm] = {"donor": smp[gsm]["donor"], "sample_id": smp[gsm]["sample_id"], "image_file": s["image_file"], "authors_passed_qc": smp[gsm]["authors_passed_qc"],
                  "physical_slide": smp[gsm]["physical_slide"], "flipped_in_file_name": s["flipped_in_name"], "G1": g1_view(s["G1"]), **d}
        L[gsm]["confirmatory"] = d["G2_action"] in ("keep", "keep_flagged", "keep_frame_only") and smp[gsm]["authors_passed_qc"]
    sections[LUNG] = L

    # ---------------------------------------------------------------- GSE359140
    B = {}
    smp = {s["gsm"]: s for s in COH[BRCA]["samples"]}
    for gsm, s in brca["sections"].items():
        hd = "HD" in s["assay"]
        own = s["coordinate_frame_owner"]["owner"]
        per_image = {}
        for nm, im in s["images"].items():
            err = max(im["G1_if_this_image_owns_coordinates"].get("dim_rel_err_vs_expected", [9, 9]))
            per_image[nm] = {"hw_px": im["hw"], "dim_rel_err_vs_hires_over_scalef": im["G1_if_this_image_owns_coordinates"].get("dim_rel_err_vs_expected"),
                             "dice_best": {v: r["G2"]["best_dice"] for v, r in im["image_gates"]["variants"].items()},
                             "ncc_best": im["image_gates"]["hires_ncc"]["best_ncc"], "ncc_best_transform": im["image_gates"]["hires_ncc"]["best_transform"],
                             "owns_coordinates": nm == own}
        im = s["images"][own]
        g1 = im["G1_if_this_image_owns_coordinates"]
        recov = None
        if gsm in RECOVERED:
            recov = REC["sections"][gsm]
            old = g1
            ig = json.loads(json.dumps(recov["image_gates"]))
            nc = recov["ncc_recovered_affine"]
            h = ig["hires_ncc"]
            h["ncc_by_transform"]["identity"] = nc              # 'identity' = no dihedral change AFTER the recovered affine
            h["identity_ncc"], h["best_ncc"], h["best_transform"] = nc, nc, "identity"
            r1 = recov["G1_he_tif_frame"]
            sfac = recov["chain"]["scale_x"]
            g1 = {"lattice": r1["lattice"], "mpp_pitch": r1["mpp_pitch"], "n_positions": old["n_positions"], "n_in_tissue": old["n_in_tissue"],
                  "lattice_extent_um": old["lattice_extent_um"], "image_hw_px": recov["image_hw_px"], "hires_hw_px": recov["hires_hw_px"],
                  "mpp_aperio_header": r1["mpp_header_xres"], "mpp_spot_diameter": SPOT_UM_ / (s["scalefactors"]["spot_diameter_fullres"] / sfac)}
            own = "HE_recovered_affine"
            per_image["HE"]["owns_coordinates"] = True
            d = decide(ig, g1, variant, hd, None, recov)
        else:
            d = decide(im["image_gates"], g1, variant, hd, max(g1.get("dim_rel_err_vs_expected", [9, 9])))
        B[gsm] = {"donor": smp[gsm]["donor"], "assay": s["assay"], "cohort": "B-HD" if hd else "B-V", "label": s["label"],
                  "coordinate_frame_owner": own, "images": per_image, "alignment_json_keys": s["alignment_json_keys"], "G1": g1_view(g1), **d}
        if recov is not None:
            ch = recov["chain"]
            B[gsm]["frame_recovery"] = {
                "rule": "fullres_xy = A @ he_tif_xy + t  (Space Ranger full-res pixel coordinates from HE.tif pixel coordinates); he_tif_xy = inv(A) @ (fullres_xy - t)",
                "A": ch["A"], "t": ch["t"], "fit_rms_fullres_px": ch["fit_rms_fullres_px"], "fit_max_fullres_px": ch["fit_max_fullres_px"],
                "scale_fullres_over_he": ch["scale_x"], "rotation_deg": ch["rotation_deg"], "n_spots_fit": ch["n_spots"],
                "he_tif_hires_affine_scale": "hires_xy = tissue_hires_scalef * (A @ he_tif_xy + t)",
                "chain": "he_tif_xy = inv(alignment.cytAssistInfo.transformImages) @ (oligo.imageX, oligo.imageY, 1)",
                "he_tif_hw_px": recov["image_hw_px"], "he_tif_mpp_pitch": recov["G1_he_tif_frame"]["mpp_pitch"], "he_tif_mpp_header": recov["G1_he_tif_frame"]["mpp_header_xres"],
                "fullres_mpp_pitch": old["mpp_pitch"], "he_tif_header": recov["tiff_header"],
                "ncc_recovered_affine": recov["ncc_recovered_affine"], "ncc_recovered_affine_lattice_bbox": recov["ncc_recovered_affine_lattice_bbox"],
                "template_search": recov["template_search"], "ncc_dihedral_nulls": recov["ncc_dihedral_nulls"], "ncc_shift_hires_px": recov["ncc_shift_hires_px"],
                "ncc_scale_sweep": recov["ncc_scale_sweep"], "verification": recov["verification"], "raw": "gates_raw/raw_recover_brca.json.gz"}
        B[gsm]["confirmatory"] = d["G2_action"] in ("keep", "keep_flagged", "keep_frame_only")
    sections[BRCA] = B

    # ---------------------------------------------------------------- liver
    H = {}
    for u, s in liver["sections"].items():
        if u == "M6_crop_mapping":
            continue
        d = decide(s["image_gates"], s["G1"], variant, True, max(s["G1"].get("dim_rel_err_vs_expected", [9, 9])))
        gv = g1_view(s["G1"])
        bs = s["scalefactors"].get("bin_size_um")
        if bs and s["scalefactors"].get("spot_diameter_fullres"):
            gv["mpp_from_spot_diameter_8um_assumed"] = gv["mpp_from_spot_diameter"]
            gv["mpp_from_spot_diameter"] = bs / s["scalefactors"]["spot_diameter_fullres"]          # bin_size_um as stated (M2, M6_M2 say 2 um)
            gv["rel_diff_mpp_from_spot_diameter_vs_pitch"] = gv["mpp_from_spot_diameter"] / gv["mpp_pitch"] - 1
            gv["pitch_disagrees_gt_2pct_with"] = [r for r in gv["pitch_disagrees_gt_2pct_with"] if r != "mpp_from_spot_diameter"]
            if abs(gv["rel_diff_mpp_from_spot_diameter_vs_pitch"]) > 0.02:
                gv["pitch_disagrees_gt_2pct_with"].append("mpp_from_spot_diameter")
        H[u] = {"donor": u.split("_")[0], "positions_file": s["positions_file"], "G1": gv, "scalefactors_bin_size_um": s["scalefactors"].get("bin_size_um"), **d}
        H[u]["confirmatory"] = False       # descriptive cohort; 'kept' means usable for descriptive estimates
        H[u]["usable_for_descriptive"] = d["G2_action"] in ("keep", "keep_flagged", "keep_frame_only")
    sections[LIVER] = H
    res["sections"] = sections
    res["M6_crop_mapping"] = liver["sections"].get("M6_crop_mapping")

    # ---------------------------------------------------------------- cohort status
    def donors_of(sec, flag="confirmatory"):
        return sorted({v["donor"] for v in sec.values() if v.get(flag)})

    def spread(sec):
        x = [v["G1"]["mpp_pitch"] for v in sec.values() if v.get("frame_verified")]
        return {"n": len(x), "min": min(x), "max": max(x), "mean": statistics.mean(x), "max_over_min_minus_1": max(x) / min(x) - 1} if x else None

    st = {}
    L_donors, L_all = donors_of(L), {v["donor"] for v in L.values()}
    st["L"] = {"sections_confirmatory": sum(v["confirmatory"] for v in L.values()), "donors_confirmatory": len(L_donors), "donor_ids": L_donors,
               "mpp_pitch_spread_frame_verified": spread(L)}
    BV = {k: v for k, v in B.items() if v["cohort"] == "B-V"}
    BH = {k: v for k, v in B.items() if v["cohort"] == "B-HD"}
    st["B-V"] = {"sections_confirmatory": sum(v["confirmatory"] for v in BV.values()), "donors_confirmatory": len(donors_of(BV)), "donor_ids": donors_of(BV),
                 "mpp_pitch_spread_frame_verified": spread(BV)}
    st["B-HD"] = {"sections_usable": sum(v["confirmatory"] for v in BH.values()), "donors_usable": len(donors_of(BH)), "mpp_pitch_spread_frame_verified": spread(BH)}
    st["H"] = {"units_usable": sum(v["usable_for_descriptive"] for v in H.values()), "mpp_pitch_spread_frame_verified": spread(H)}
    for k in ("L", "B-V"):
        n = st[k]["donors_confirmatory"]
        sp = st[k]["mpp_pitch_spread_frame_verified"]
        n_all = len(L_all) if k == "L" else len({v["donor"] for v in BV.values()})
        lost = 1 - n / max(n_all, 1)
        st[k]["donors_in_deposit"] = n_all
        st[k]["fraction_donors_lost_to_gates"] = lost
        st[k]["status"] = "conditional_inference" if (n >= 8 and lost <= 0.25 and True) else "descriptive"
        st[k]["status_note"] = ("cross-section pitch spread %.1f%% is REPORTED, not exclusionary: each section is cropped with its own pitch-derived mpp" % (100 * sp["max_over_min_minus_1"])) if sp else ""
        st[k]["min_attainable_sign_flip_p"] = 2.0 ** (1 - n) if n else None
    # donor-slide components of the retained L sections (union-find on donors and physical slides)
    par = {}

    def find(x):
        par.setdefault(x, x)
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for v in L.values():
        if v["confirmatory"]:
            par[find("D" + v["donor"])] = find("S" + v["physical_slide"])
    comp = {}
    for v in L.values():
        if v["confirmatory"]:
            comp.setdefault(find("D" + v["donor"]), {"donors": set(), "slides": set()})
            comp[find("D" + v["donor"])]["donors"].add(v["donor"])
            comp[find("D" + v["donor"])]["slides"].add(v["physical_slide"])
    st["L"]["donor_slide_components_after_gates"] = sorted(({"donors": sorted(c["donors"]), "slides": sorted(c["slides"])} for c in comp.values()),
                                                         key=lambda c: -len(c["donors"]))
    res["cohort_status"] = st

    # ---------------------------------------------------------------- G4
    lab = {}
    for gsm in L:
        lab[gsm] = {"cohort": "L", "oncotree": "LUNG", "sensitivity": "Unknown", "basis": "GEO metadata: 'lung adenocarcinoma', stage I; LUAD not in MoLF training labels"}
    for gsm, v in B.items():
        lab[gsm] = {"cohort": v["cohort"], "oncotree": "Cancer_Unspecified", "sensitivity": "Unknown",
                    "basis": ("GEO metadata: prostate cancer, histology not stated" if v["donor"].startswith("PC:") else "GEO metadata: breast cancer, histology not stated")}
    for u in H:
        lab[u] = {"cohort": "H", "oncotree": "Healthy", "sensitivity": "Unknown", "basis": "Zenodo record: healthy live donors"}
    res["G4"] = lab

    # ---------------------------------------------------------------- G5
    g5 = {}
    out_g = {}
    molf_n = 1386
    out_g["lung"] = gstar("L", {k: v["features"] for k, v in lung["sections"].items()}, molf_n)
    out_g["brca_cytassist"] = gstar("B-V", {k: v["features"] for k, v in brca["sections"].items() if "HD" not in v["assay"]}, molf_n)
    out_g["brca_hd"] = gstar("B-HD", {k: v["features"] for k, v in brca["sections"].items() if "HD" in v["assay"]}, molf_n)
    out_g["liver"] = gstar("H", {k: v["features"] for k, v in liver["sections"].items() if k != "M6_crop_mapping"}, molf_n)
    for name, o in out_g.items():
        (HERE / f"gstar_{name}.json").write_text(json.dumps(o, indent=1) + "\n", encoding="utf-8")
        g5[name] = {k: v for k, v in o.items() if k != "genes"}
        g5[name]["file"] = f"gstar_{name}.json"
    res["G5"] = g5

    # ---------------------------------------------------------------- G1 summary (the lung conflict, the SIMPlex frames)
    lm = [v["G1"]["mpp_pitch"] for v in L.values()]
    res["G1_lung_resolution"] = {
        "pitch_derived_mpp": {"min": min(lm), "max": max(lm), "mean": statistics.mean(lm), "n_sections": len(lm)},
        "aperio_header_mpp": 0.5036,
        "scalefactor_spot_diameter_mpp": {"min": min(v["G1"]["mpp_from_spot_diameter"] for v in L.values()), "max": max(v["G1"]["mpp_from_spot_diameter"] for v in L.values())},
        "verdict": ("The 100 um lattice pitch gives %.4f um/px (all 16 sections within %.2f%%), agreeing with the Aperio header 0.5036 within %.2f%%. "
                    "The 0.426 value (55 um / spot_diameter_fullres) is %.1f%% below the pitch value and is NOT the pixel size of the deposited TIFFs.") % (
            statistics.mean(lm), 100 * (max(lm) / min(lm) - 1), 100 * abs(0.5036 / statistics.mean(lm) - 1),
            100 * (1 - statistics.mean(v["G1"]["mpp_from_spot_diameter"] for v in L.values()) / statistics.mean(lm)))}
    res["G2_lung_flipped_tiffs"] = {gsm: {"image_file": v["image_file"], "transform_applied": v["orientation"]["transform_applied"], "chosen_by": v["orientation"]["chosen_by"],
                                          "ncc_identity": v["orientation"]["ncc_identity"], "ncc_best": v["orientation"]["ncc_best"], "action": v["G2_action"]}
                                    for gsm, v in L.items()}
    res["GSE359140_frames"] = {gsm: {"label": v["label"], "assay": v["assay"],
                                     "owner": v["coordinate_frame_owner"] if v["frame_verified"] else "none verified (the deposited H&E and CytAssist images do not match the Space Ranger frame)", "mpp_pitch": v["G1"]["mpp_pitch"],
                                     "mpp_from_spot_diameter": v["G1"]["mpp_from_spot_diameter"], "he_hw": v["images"]["HE"]["hw_px"], "cytassist_hw": v["images"]["CytAssist"]["hw_px"],
                                     "frame_verified": v["frame_verified"], "action": v["G2_action"], "reason": v["G2_reason"]} for gsm, v in B.items()}
    (HERE / "gates_results.json").write_text(json.dumps(res, indent=1, default=float) + "\n", encoding="utf-8")
    write_summary(res)
    print(json.dumps({"variant": variant, "median_dice": med, "status": st, "G5": {k: (v["n_gstar"], v["n_distinct_feature_tables"]) for k, v in g5.items()}}, indent=1))


if __name__ == "__main__":
    main()
