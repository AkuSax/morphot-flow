"""Build combined gates_f_results.json and GATES_F_SUMMARY.md from raw VM gate outputs."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def summarize_cohort(raw: dict) -> dict:
    secs = raw["sections"]
    is_hd = raw["slot"] == "F1"

    def stats_for(gsms: list[str]) -> dict:
        mpps = [secs[g]["G1"]["mpp_pitch"] for g in gsms]
        nccs = [secs[g]["image_gates"]["hires_ncc"]["best_ncc"] for g in gsms]
        id_dices = [secs[g]["image_gates"]["variants"]["min"]["G2"]["identity_dice"] for g in gsms]
        dices = [
            secs[g]["image_gates"]["variants"]["min"]["G2"]["dice_at_chosen"]
            if secs[g]["image_gates"]["variants"]["min"]["G2"]["dice_at_chosen"] is not None
            else secs[g]["image_gates"]["variants"]["min"]["G2"]["best_dice"]
            for g in gsms
        ]
        dim_pass = sum(1 for g in gsms if secs[g]["gate_flags"]["dim_match_pass"])
        axis_pass = sum(1 for g in gsms if secs[g]["gate_flags"]["axis_ratio_pass"])
        ncc_pass = sum(1 for g in gsms if secs[g]["gate_flags"]["ncc_pass_ge_0.90"])
        phys_pass = sum(
            1 for g in gsms
            if secs[g]["gate_flags"]["dim_match_pass"]
            and secs[g]["gate_flags"]["axis_ratio_pass"]
            and secs[g]["gate_flags"]["ncc_pass_ge_0.90"]
            and secs[g]["image_gates"]["variants"]["min"]["G2"]["identity_dice"] >= 0.70
        )
        actions: dict[str, int] = {}
        for g in gsms:
            a = secs[g]["gate_flags"]["min_action"]
            actions[a] = actions.get(a, 0) + 1
        out = {
            "n_sections": len(gsms),
            "mpp_min": min(mpps) if mpps else None,
            "mpp_max": max(mpps) if mpps else None,
            "ncc_min": min(nccs) if nccs else None,
            "ncc_max": max(nccs) if nccs else None,
            "identity_dice_min": min(id_dices) if id_dices else None,
            "identity_dice_max": max(id_dices) if id_dices else None,
            "dice_min": min(dices) if dices else None,
            "dice_max": max(dices) if dices else None,
            "dim_match_pass": dim_pass,
            "axis_ratio_pass": axis_pass,
            "ncc_pass_ge_0.90": ncc_pass,
            "physical_alignment_pass": phys_pass,
            "actions": dict(sorted(actions.items())),
        }
        if is_hd:
            t6 = [secs[g]["image_gates"]["variants"]["min"]["G3_hd_tiles_6x6_96um"] for g in gsms]
            t3 = [secs[g]["image_gates"]["variants"]["min"]["G3_hd_tiles_3x3_48um"] for g in gsms]
            out["tiles_6x6_96um_totals"] = {
                "complete": sum(x["tiles_complete"] for x in t6),
                "ge75_and_ge_0.50": sum(x["tiles_ge75pct_and_patch_tissue_ge_0.50"] for x in t6),
                "ge75_and_ge_0.90": sum(x["tiles_ge75pct_and_patch_tissue_ge_0.90"] for x in t6),
                "ge75_and_ge_0.95": sum(x["tiles_ge75pct_and_patch_tissue_ge_0.95"] for x in t6),
                "interior_eroded_56um": sum(x["tiles_ge75pct_and_interior_eroded_56um"] for x in t6),
                "all_centers_match_within_2px": sum(1 for x in t6 if x.get("patch_center_check", {}).get("all_centers_match_within_2px")),
            }
            out["tiles_3x3_48um_totals"] = {
                "complete": sum(x["tiles_complete"] for x in t3),
                "ge75_and_ge_0.50": sum(x["tiles_ge75pct_and_patch_tissue_ge_0.50"] for x in t3),
                "ge75_and_ge_0.90": sum(x["tiles_ge75pct_and_patch_tissue_ge_0.90"] for x in t3),
                "ge75_and_ge_0.95": sum(x["tiles_ge75pct_and_patch_tissue_ge_0.95"] for x in t3),
                "interior_eroded_56um": sum(x["tiles_ge75pct_and_interior_eroded_56um"] for x in t3),
            }
        else:
            g3s = [secs[g]["image_gates"]["variants"]["min"]["G3"] for g in gsms]
            out["spots_totals"] = {
                "in_tissue": sum(x["n_units"] for x in g3s),
                "E_full_ge_0.50": sum(x["tissue_fraction_ge_0.50"] for x in g3s),
                "tf90": sum(x["tissue_fraction_ge_0.90"] for x in g3s),
                "tf95": sum(x["tissue_fraction_ge_0.95"] for x in g3s),
                "interior_eroded_56um": sum(x["interior_eroded_56um"] for x in g3s),
                "interior_eroded_and_ge_0.90": sum(x["interior_eroded_and_ge_0.90"] for x in g3s),
            }
        return out

    prim = [g for g in sorted(secs) if secs[g]["tier"] == "primary"]
    sens = [g for g in sorted(secs) if secs[g]["tier"] == "sensitivity"]
    return {
        "all": stats_for(sorted(secs)),
        "primary": stats_for(prim),
        "sensitivity": stats_for(sens) if sens else None,
    }


def render_markdown(combined: dict) -> str:
    lines = [
        "# Partition F Pre-Freeze Image- & Metadata-Only QC Gates",
        "",
        "**Seal compliance:** `zero_rna_count_access = True` (`rna_count_files_opened = []`, `h5_dataset_paths_accessed = []`).",
        f"**Total staged GCS footprint (`gs://agrosbio-morphot-data/staging_f/`):** **{combined['total_staged_gib']:.3f} GiB**.",
        "",
        "## Summary Table",
        "",
        "| Slot | Accession | Provenance | Tier | Sections / Donors / Slides | Min p (donor / slide) | mpp (um/px) | NCC | Dice (`min`) | Dim / Axis / NCC Pass |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for key in ("F1", "F2"):
        c = combined["cohorts"][key]
        for tier_name, cg_key in (("primary", "component_graph_primary"), ("all", "component_graph_all")):
            st = c["summary"][tier_name]
            cg = c[cg_key]
            if not st or st["n_sections"] == 0:
                continue
            if tier_name == "all" and st["n_sections"] == c["summary"]["primary"]["n_sections"]:
                continue
            lines.append(
                f"| {key} | `{c['accession']}` | `{c['provenance_status']}` | {tier_name} | "
                f"{cg['n_sections']} / {cg['n_donors']} / {cg['n_slides']} | "
                f"{cg['min_two_sided_sign_flip_p_donor']:.4g} / {cg['min_two_sided_sign_flip_p_slide']:.4g} | "
                f"{st['mpp_min']:.4f}–{st['mpp_max']:.4f} | "
                f"{st['ncc_min']:.3f}–{st['ncc_max']:.3f} | "
                f"{st['dice_min']:.3f}–{st['dice_max']:.3f} | "
                f"{st['dim_match_pass']}/{st['n_sections']} · {st['axis_ratio_pass']}/{st['n_sections']} · {st['ncc_pass_ge_0.90']}/{st['n_sections']} |"
            )

    # F1 per-section table
    f1 = combined["cohorts"]["F1"]
    lines += [
        "",
        f"## F1 — `{f1['accession']}` (Aging Human DLPFC, Visium HD 16 um, `{f1['provenance_status']}`)",
        "",
        f"- Staged prefix: `{f1['gcs_prefix']}` ({f1['total_gib']:.3f} GiB)",
        f"- Primary: {f1['component_graph_primary']['n_donors']} donors across {f1['component_graph_primary']['n_slides']} slides ({', '.join(sorted(f1['component_graph_primary']['slide_components']))})",
        f"- Sensitivity: {f1['component_graph_sensitivity']['n_donors']} donors (lower-res ~0.764 um/px)",
        "- **Important G2 diagnostic (full-capture Visium HD arrays):** Every F1 section fills most of the 6.5 × 6.5 mm HD capture array, so shrinking the coordinate grid (`sc = 0.85–0.925`) pulls boundary bins slightly inward off the tissue edge and trips the raw `g2_rule` `shift_ok` heuristic (`action=drop` / `exclude`). Physically, all sections are verified `identity`-oriented by `hires_ncc` (`>= 0.957`, gap `> +0.4` over every non-identity transform on flagged sections like `GSM9824673` and `GSM9824678`). **Downstream extraction must apply `identity` on all F1 sections**, never the Dice-tie mask transform.",
        "",
        "| GSM | Donor | Slide | Tier | mpp | axis_r | dim_err | NCC (`id`) | id_Dice | raw_tf (by) | raw_action | 6x6 comp | 6x6 ≥0.50 | 6x6 ≥0.90 | 6x6 ≥0.95 | 6x6 eroded | 3x3 ≥0.50 | 3x3 eroded | ctr≤2px |",
        "|---|---|---|---|---:|---:|---:|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for gsm in sorted(f1["sections"]):
        s = f1["sections"][gsm]
        g1 = s["G1"]
        ig = s["image_gates"]
        mv = ig["variants"]["min"]
        t6 = mv["G3_hd_tiles_6x6_96um"]
        t3 = mv["G3_hd_tiles_3x3_48um"]
        ctr_ok = t6.get("patch_center_check", {}).get("all_centers_match_within_2px", False)
        lines.append(
            f"| `{gsm}` | `{s['donor']}` | `{s['slide']}` | {s['tier']} | {g1['mpp_pitch']:.4f} | "
            f"{g1['lattice']['axis_ratio_mpp_x_over_y']:.4f} | {g1['dim_max_rel_err']:.5f} | "
            f"{ig['hires_ncc']['identity_ncc']:.3f} | {mv['G2']['identity_dice']:.3f} | "
            f"{mv['G3_transform_applied']} ({mv['G2']['chosen_by']}) | {mv['G2']['action']} | "
            f"{t6['tiles_complete']} | {t6['tiles_ge75pct_and_patch_tissue_ge_0.50']} | "
            f"{t6['tiles_ge75pct_and_patch_tissue_ge_0.90']} | {t6['tiles_ge75pct_and_patch_tissue_ge_0.95']} | "
            f"{t6['tiles_ge75pct_and_interior_eroded_56um']} | "
            f"{t3['tiles_ge75pct_and_patch_tissue_ge_0.50']} | {t3['tiles_ge75pct_and_interior_eroded_56um']} | "
            f"{'YES' if ctr_ok else 'NO'} |"
        )

    # F2 per-section table
    f2 = combined["cohorts"]["F2"]
    lines += [
        "",
        f"## F2 — `{f2['accession']}` (WashU HNSCC, Visium 55 um, `{f2['provenance_status']}`)",
        "",
        f"- Staged prefix: `{f2['gcs_prefix']}` ({f2['total_gib']:.3f} GiB)",
        f"- Primary: {f2['component_graph_primary']['n_donors']} donors across {f2['component_graph_primary']['n_slides']} independent slides ({', '.join(sorted(f2['component_graph_primary']['slide_components']))})",
        "- **Resolution note:** `mpp_pitch` (`100.0 / measured_pitch_px`) differs from naive `55.0 / spot_diameter_fullres` (`~0.362 um/px`) by the classic Space Ranger `65 um` vs `55 um` diameter ratio (`0.362 × 65/55 ≈ 0.427 um/px`); downstream extraction must use **`mpp_pitch`**.",
        f"- Excluded/Skipped: `{json.dumps(f2['excluded_or_skipped'])}`",
        "",
        "| GSM | Donor | Slide | HPV | mpp_pitch | mpp_sd55 | axis_r | dim_err | tf (by) | NCC | Dice (`min`) | action | in_tissue | E_full (≥0.50) | tf90 | tf95 | eroded 56um |",
        "|---|---|---|---|---:|---:|---:|---:|---|---:|---:|---|---:|---:|---:|---:|---:|",
    ]
    for gsm in sorted(f2["sections"]):
        s = f2["sections"][gsm]
        g1 = s["G1"]
        ig = s["image_gates"]
        mv = ig["variants"]["min"]
        g3 = mv["G3"]
        dval = mv["G2"]["dice_at_chosen"]
        ds = f"{dval:.3f}" if dval is not None else f"TIE({mv['G2']['best_dice']:.3f})"
        sd55 = g1.get("mpp_spot_diameter")
        sd55_s = f"{sd55:.4f}" if sd55 is not None else "n/a"
        lines.append(
            f"| `{gsm}` | `{s['donor']}` | `{s['slide']}` | {'+' if s['hpv'] else '-'} | {g1['mpp_pitch']:.4f} | {sd55_s} | "
            f"{g1['lattice']['axis_ratio_mpp_x_over_y']:.4f} | {g1['dim_max_rel_err']:.5f} | "
            f"{mv['G3_transform_applied']} ({mv['G2']['chosen_by']}) | {ig['hires_ncc']['best_ncc']:.3f} | "
            f"{ds} | {mv['G2']['action']} | "
            f"{g3['n_units']} | {g3['tissue_fraction_ge_0.50']} | {g3['tissue_fraction_ge_0.90']} | "
            f"{g3['tissue_fraction_ge_0.95']} | {g3['interior_eroded_56um']} |"
        )
    lines.append("")
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-f1", required=True)
    ap.add_argument("--raw-f2", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-md", required=True)
    args = ap.parse_args()

    f1 = json.loads(Path(args.raw_f1).read_text(encoding="utf-8"))
    f2 = json.loads(Path(args.raw_f2).read_text(encoding="utf-8"))
    assert f1["zero_rna_count_access"] is True and not f1["audit_log"]["rna_count_files_opened"]
    assert f2["zero_rna_count_access"] is True and not f2["audit_log"]["rna_count_files_opened"]

    f1["summary"] = summarize_cohort(f1)
    f2["summary"] = summarize_cohort(f2)

    combined = {
        "schema_version": "1.0",
        "zero_rna_count_access": True,
        "rna_count_files_opened": [],
        "h5_dataset_paths_accessed": [],
        "total_staged_bytes": f1["total_bytes"] + f2["total_bytes"],
        "total_staged_gib": round((f1["total_bytes"] + f2["total_bytes"]) / (1024 ** 3), 6),
        "cohorts": {"F1": f1, "F2": f2},
    }
    Path(args.out_json).write_text(json.dumps(combined, indent=2), encoding="utf-8")
    Path(args.out_md).write_text(render_markdown(combined), encoding="utf-8")
    print(f"Wrote {args.out_json} and {args.out_md}")


if __name__ == "__main__":
    main()
