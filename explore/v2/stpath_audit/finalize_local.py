"""Combine repaired p1_results.json and p2_results.json into unified results.json.

Preserves archived v1 whitened PCA-768 headline numbers under `pca768_whitened_sensitivity`
and historical P1 Z-score correlations under `P1.public_zscore_corr`.
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _extract_whitened_pca768(arch_dir: Path):
    out = {"P1": {}, "P2": {}}
    p1_arch = arch_dir / "p1_results.json"
    p2_arch = arch_dir / "p2_results.json"
    if p1_arch.exists():
        p1 = json.loads(p1_arch.read_text(encoding="utf-8"))
        for arm in ("uni2h_pca768_public", "gigapath_pca768_public", "uni2h_pca768_local", "gigapath_pca768_local"):
            if arm in p1.get("summary", {}):
                s = p1["summary"][arm]
                out["P1"][arm] = {
                    mt: s[mt]["mean"]
                    for mt in ("raw_r", "cp_full_r", "cp_panel_r", "lin_delta_id_res_match", "spl_delta_id_res_match", "G_s", "delta_G_s_spatial", "S_t")
                    if mt in s
                }
        for pair in ("gigapath_pca768_vs_dinov2", "uni2h_pca768_vs_dinov2", "gigapath_pca768_vs_uni2h_pca768"):
            if pair in p1.get("scaling_transfer_dissociation", {}):
                out["P1"][f"dissoc_{pair}"] = {
                    mt: p1["scaling_transfer_dissociation"][pair][mt]["diff_in_diff"]
                    for mt in ("raw_r", "cp_full_r", "lin_delta_id_res_match", "G_s", "S_t")
                    if mt in p1["scaling_transfer_dissociation"][pair]
                }
    if p2_arch.exists():
        p2 = json.loads(p2_arch.read_text(encoding="utf-8"))
        for cohort, cobj in p2.get("cohorts", {}).items():
            out["P2"][cohort] = {}
            for gname, g in cobj.get("groups", {}).items():
                row = {}
                for arm in ("uni2h_pca768_local", "gigapath_pca768_local"):
                    a = g.get("E_full_gap", {}).get(arm, {})
                    if a and a.get("raw_r"):
                        row[arm] = {
                            mt: a[mt]["mean"]
                            for mt in ("raw_r", "cp_full_r", "spl_delta_id_res_match", "G_s", "delta_G_s_spatial", "S_t")
                            if a.get(mt)
                        }
                out["P2"][cohort][gname] = row
    return out


def _extract_p1_v1_public_ridge(arch_dir: Path):
    p1_arch = arch_dir / "p1_results.json"
    if not p1_arch.exists():
        return {}
    p1 = json.loads(p1_arch.read_text(encoding="utf-8"))
    out = {}
    for arm in ("dinov2_public", "phikon_public", "uni2h_public", "gigapath_public", "uni2h_pca768_public", "gigapath_pca768_public"):
        if arm in p1.get("summary", {}):
            s = p1["summary"][arm]
            out[arm] = {
                mt: s[mt]["mean"]
                for mt in ("raw_r", "cp_full_r", "cp_panel_r", "cp_panel_pred_r", "lin_shared", "lin_residual", "spl_residual", "lin_delta_id_res_match", "G_s", "delta_G_s_spatial", "G_s_best_T", "S_t")
                if mt in s
            }
    return out


def main():
    p1 = json.loads((HERE / "p1_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((HERE / "p2_results.json").read_text(encoding="utf-8"))
    arch_dir = HERE / "archive_v1"
    out = {
        "schema_version": 2,
        "provenance_separation": {
            "PROVEN_DISJOINT": {
                "P1": list(p1["study_provenance"].keys()),
                "P2": ["B-V", "B-HD"],
            },
            "NO_MATCHING_IDENTIFIER_FOUND": {
                "P1": [],
                "P2": ["L", "H"],
            },
        },
        "pca768_whitened_sensitivity": _extract_whitened_pca768(arch_dir),
        "p1_v1_zscore_public_ridge_archive": _extract_p1_v1_public_ridge(arch_dir),
        "P1": p1,
        "P2": p2,
    }
    (HERE / "results.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("WROTE results.json v2 (P1 studies=%d, P2 cohorts=%d, whitened_archive=%s)" % (
        p1["n_studies"], len(p2["cohorts"]), bool(out["pca768_whitened_sensitivity"]["P1"])
    ))


if __name__ == "__main__":
    main()
