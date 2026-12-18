"""Assemble the compact review evidence for EXP-002-PHIKON from the check outputs.

Reads only results/review/phikon_*check.json (written by the other review modules) and writes
results/review/phikon_evidence.json. No new computation. Run from the repository root:
    powershell.exe -NoProfile -File run.ps1 python -m streams.review.phikon_evidence
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REV = ROOT / "results" / "review"
OUT = REV / "phikon_evidence.json"


def load(name):
    return json.loads((REV / name).read_text(encoding="utf-8"))


def main():
    scores = load("phikon_scores_check.json")
    fold = load("phikon_fold_check.json")
    refit = load("phikon_refit_check.json")
    marker = load("phikon_marker_check.json")
    panel = load("phikon_panel_check.json")

    primary = scores["contrasts"]["combined_NEST_minus_C"]
    slide = scores["contrasts"]["combined_NEST_minus_C_slide_level"]
    sens = refit["sensitivity_fixed_penalties_post_hoc"]

    def gain_range(ue):
        vals = [v["mean_equal_study_gain"] for k, v in sens.items() if k.endswith(f"uE={ue}")]
        pvals = [v["signflip_p"] for k, v in sens.items() if k.endswith(f"uE={ue}")]
        pos = [v["n_positive"] for k, v in sens.items() if k.endswith(f"uE={ue}")]
        return {"gain_min": min(vals), "gain_max": max(vals), "p_min": min(pvals), "p_max": max(pvals),
                "n_positive_min": min(pos), "n_positive_max": max(pos), "n_configs": len(vals),
                "configs_p_below_0.05": sum(p < 0.05 for p in pvals)}

    marker_res = marker["results"]
    panel_folds = panel["folds"]
    evidence = {
        "stage": "EXP-002-PHIKON",
        "scope": "independent review, development evidence only; kidney and brain slide data not opened",
        "A_primary_recomputed_from_scores_csv": {
            "mean_equal_study": primary["mean_equal_study"],
            "t95_ci": primary["t95_ci"],
            "n_positive": primary["n_positive"],
            "signflip_p_two_sided": primary["signflip_p_two_sided"],
            "loso_min": primary["loso_min"],
            "loso_max": primary["loso_max"],
            "per_study": primary["per_study"],
            "slide_level_mean": slide["mean_slide_weighted"],
            "slide_level_positive": f"{slide['n_positive_slides']} of {slide['n_slides']}",
            "slide_level_p": slide["signflip_p_two_sided_slides"],
            "fractions_mean": scores["contrasts"]["fractions_NEST_minus_C"]["mean_equal_study"],
            "all28_mean": scores["contrasts"]["all28_NEST_minus_C"]["mean_equal_study"],
            "influence": scores["influence"],
            "share_of_study_sum": scores["influence_share_of_sum"],
        },
        "E_wide_grid_quoted_check": scores["wide_grid_quoted_deltas_check"],
        "leakage_and_alignment_audit": {
            "validation_max_abs_pcc_diff_all_8_folds": refit["validation_max_abs_pcc_diff_vs_frozen"],
            "TENX152_fold_rebuild": {
                "train_split_matches_manifest": fold["train_split_matches_manifest"],
                "panel_sha_matches_manifest": fold["panel_sha_matches_manifest"],
                "rows_sha_matches_manifest": fold["rows_sha_matches_manifest"],
                "refit_vs_saved_max_rel_diff": fold["refit_vs_saved"]["NEST_max_rel_diff"],
                "adversarial_mismatch_pcc": fold["adversarial_mismatch_pcc"],
            },
        },
        "fixed_penalty_sensitivity_post_hoc": {
            "uE=1": gain_range(1.0),
            "uE=2": gain_range(2.0),
            "uE=3": gain_range(3.0),
            "uC=2_uE=1_per_study": sens["uC=2.0,uE=1.0"]["per_study"],
            "uC=-1_uE=1_per_study": sens["uC=-1.0,uE=1.0"]["per_study"],
        },
        "C_marker_fixed_penalty": {
            k: {"baseline": v["baseline_mean_equal_study"], "gain": v["gain_mean_equal_study"],
                "n_positive": v["n_positive"], "signflip_p": v["signflip_p"],
                "loso": [v["loso_min"], v["loso_max"]]}
            for k, v in marker_res.items()
        },
        "panel_composition": {
            "outer_folds": len(panel_folds),
            "marker_list_genes_per_fold": {k.replace("BOW_", ""): v["n_in_marker_lists"] for k, v in panel_folds.items()},
            "union_of_outer_panels": panel["union_of_outer_panels"],
            "union_unclassified_non_marker_genes": len({g for v in panel_folds.values() for g in v["unclassified_genes"]}),
        },
        "pending_not_read_or_not_run": [
            "frozen composition-matched shuffle and Gaussian block controls (folders exist; not opened)",
            "handcrafted paired difference (not in the read set)",
            "ImageNet-pretrained ViT control (not available locally; not downloaded)",
            "third H2 curve with noise propagated through derived columns (not in the read set)",
        ],
    }
    OUT.write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
