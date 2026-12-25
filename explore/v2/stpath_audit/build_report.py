"""Build repaired tables.md and REPORT.md from smoke_test.json, results.json (v2), and run_record.json.

Implements review-astra-phase2.md reporting repairs:
- Ret % = 100 * (paired weighted mean shuf_r) / (paired weighted mean raw_r) from full precision,
  always showing raw_r, shuf_r, raw_r - shuf_r, and suppressing Ret % with "—" when mean(raw_r) <= 0.02.
- Labels G_s(T*) explicitly as `G_s (oracle T*)` (optimized on scored section counts; sensitivity only).
- Reports repaired unstandardized log1p Public Ridge alongside preserved Z-score correlations.
- Reports P1 common-support panel (>= 4 studies) p_ref sensitivity.
- Reports floor-frequency & marginal-bias diagnostics on P1 and P2.
- Reports repaired centered nested PCA-768 alongside archived whitened PCA-768 sensitivity and rank < 768 audit.
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def f(v, d=4):
    if v is None:
        return "—"
    try:
        v = float(v)
    except Exception:
        return str(v)
    if v != v:
        return "—"
    return f"{v:.{d}f}"


def ci(c, d=4):
    if not c or len(c) != 2:
        return "—"
    return f"[{f(c[0], d)}, {f(c[1], d)}]"


def fmt_ret(ret_obj, d=1):
    if not ret_obj or ret_obj.get("suppressed") or ret_obj.get("ret_pct") is None:
        return "—"
    return f"{float(ret_obj['ret_pct']):.{d}f}%"


def build_tables(res, smoke):
    L = ["# Phase 2 Stream 2B — STPath & 4-Encoder Audit Tables (v2 Repaired)", ""]
    p1 = res["P1"]
    p2 = res["P2"]["cohorts"]
    rr1 = p1.get("retention_ratio", {})

    # --- 1. P1 STPath vs MoLF vs Encoders (PROVEN_DISJOINT)
    L += [
        "## 1. Priority 1 External Xenium (`PROVEN_DISJOINT`, 8 studies, 39 sections)",
        "",
        "> **Note on repairs:** Public Ridge rows are refit directly on unstandardized `log1p(count)` targets with source-only intercepts (zero leakage). PCA-768 rows are centered without per-PC Z-scaling, rank-capped, and refit inside each inner CV fold. `Ret %` is `100 * paired_mean(shuf_r) / paired_mean(raw_r)` (suppressed with `—` when `mean(raw_r) <= 0.02`). `G_s (oracle T*)` optimizes `T*` on the scored section counts and is an oracle sensitivity only.",
        "",
        "### Head-to-head metrics (study-equal means, matched paired genes)",
        "",
        "| Arm | Raw r | Shuf r | Raw−Shuf | Ret % | Lin shared | Lin resid | Spl resid | Lin Δ_id,res (match) | Spl Δ_id,res (match) | CP100 r | Panel CP10K r | Panel CP10K (pred) | G_s (nats/mol) | ΔG_s spatial | G_s (oracle T*) | S(t) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    p1_arms = [
        "stpath", "stpath_others", "molf_5draws", "molf_1draw", "hne_density",
        "dinov2_public", "phikon_public", "uni2h_public", "gigapath_public",
        "uni2h_pca768_public", "gigapath_pca768_public",
        "dinov2_local", "phikon_local", "uni2h_local", "gigapath_local",
        "uni2h_pca768_local", "gigapath_pca768_local",
    ]
    for arm in p1_arms:
        s = p1["summary"][arm]
        ret = rr1.get(arm, {}).get("unres")
        diff_rs = ret["diff"] if ret else None
        L.append(
            f"| `{arm}` | {f(s['raw_r']['mean'])} | {f(s['shuf_unres_r']['mean'])} | {f(diff_rs)} | {fmt_ret(ret)} "
            f"| {f(s['lin_shared']['mean'])} | {f(s['lin_residual']['mean'])} | {f(s['spl_residual']['mean'])} "
            f"| {f(s['lin_delta_id_res_match']['mean'])} | {f(s['spl_delta_id_res_match']['mean'])} "
            f"| {f(s['cp_full_r']['mean'])} | {f(s['cp_panel_r']['mean'])} | {f(s['cp_panel_pred_r']['mean'])} "
            f"| {f(s['G_s']['mean'])} | {f(s['delta_G_s_spatial']['mean'])} | {f(s['G_s_best_T']['mean'])} "
            f"| {f(s['S_t']['mean'], 5)} |"
        )

    # Preserved Z-score Public Ridge correlation rows
    L += [
        "",
        "### P1 Preserved Historical Z-Score Public Ridge Correlations (`public_zscore_corr`)",
        "",
        "| Arm (Z-score target, no intercept) | Raw r | CP100 r | Panel CP10K r | Lin shared | Lin resid | Spl resid |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for arm, zrow in p1.get("public_zscore_corr", {}).items():
        L.append(
            f"| `{arm}` | {f(zrow['raw_r']['mean'])} | {f(zrow['cp_full_r']['mean'])} | {f(zrow['cp_panel_r']['mean'])} "
            f"| {f(zrow['lin_shared']['mean'])} | {f(zrow['lin_residual']['mean'])} | {f(zrow['spl_residual']['mean'])} |"
        )

    # Floor-frequency & marginal-bias + common-support p_ref diagnostics
    L += [
        "",
        "### P1 Floor-Frequency, Marginal-Bias & Common-Support `p_ref` (`>= 4` studies) Diagnostics",
        "",
        "| Arm | frac_at_floor_1e3 | mean_pred_log1p | mean_true_log1p | gene_mean_corr | G_s (full) | G_s (common≥4) | ΔG_s spatial (common≥4) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for arm in p1_arms:
        s = p1["summary"][arm]
        L.append(
            f"| `{arm}` | {f(s['frac_at_floor_1e3']['mean'], 4)} | {f(s['mean_pred_log1p']['mean'])} "
            f"| {f(s['mean_true_log1p']['mean'])} | {f(s['gene_mean_corr']['mean'])} "
            f"| {f(s['G_s']['mean'])} | {f(s['G_s_common4']['mean'])} | {f(s['delta_G_s_spatial_common4']['mean'])} |"
        )

    L += [
        "",
        "### P1 G_s Controls (constant-composition, reference self-check, shuffled, oracle T*)",
        "",
        "| Arm | G_s | G_s (const pooled) | G_s (const mean) | G_s (ref=0) | G_s (shuf) | ΔG_s spatial | ΔG_s vs const | Oracle T* | G_s (oracle T*) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for arm in ("stpath", "stpath_others", "molf_5draws", "dinov2_public", "phikon_public", "uni2h_public", "gigapath_public", "uni2h_local", "gigapath_local", "uni2h_pca768_local", "gigapath_pca768_local"):
        s = p1["summary"][arm]
        L.append(
            f"| `{arm}` | {f(s['G_s']['mean'])} | {f(s['G_s_const_pooled']['mean'])} | {f(s['G_s_const_mean']['mean'])} "
            f"| {f(s['G_s_ref_check']['mean'], 6)} | {f(s['G_s_shuf']['mean'])} | {f(s['delta_G_s_spatial']['mean'])} "
            f"| {f(s['delta_G_s_vs_const']['mean'])} | {f(s['G_s_best_T_val']['mean'], 2)} | {f(s['G_s_best_T']['mean'])} |"
        )

    L += [
        "",
        "### P1 Key Contrasts (study-equal exact sign-flip p, 10,000-draw study bootstrap 95% CI)",
        "",
        "| Contrast | Raw r | 95% CI | p | Lin Δ_id,res (match) | p | G_s | p | S(t) | p |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for cname, c in p1["contrasts"].items():
        L.append(
            f"| `{cname}` | {f(c['raw_r']['mean'])} | {ci(c['raw_r']['ci95'])} | {f(c['raw_r']['p_signflip'])} "
            f"| {f(c['lin_delta_id_res_match']['mean'])} | {f(c['lin_delta_id_res_match']['p_signflip'])} "
            f"| {f(c['G_s']['mean'])} | {f(c['G_s']['p_signflip'])} "
            f"| {f(c['S_t']['mean'], 5)} | {f(c['S_t']['p_signflip'])} |"
        )

    L += [
        "",
        "### P1 4-Encoder Scaling–Transfer Dissociation: `(local_e - public_e) - (local_f - public_f)`",
        "",
        "| Pair (e vs f) | Metric | Gap_e (L−P) | Gap_f (L−P) | Diff-in-Diff | 95% CI | Pos studies | Exact p |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for pair, row in p1["scaling_transfer_dissociation"].items():
        for mt in ("raw_r", "cp_full_r", "lin_delta_id_res_match", "G_s", "S_t"):
            v = row[mt]
            L.append(
                f"| `{pair}` | `{mt}` | {f(v['mean_gap_e'])} | {f(v['mean_gap_f'])} | {f(v['diff_in_diff'])} "
                f"| {ci(v['ci95'])} | {v['positive_studies']}/8 | {f(v['p_signflip'])} |"
            )

    L += [
        "",
        "### P1 Yield-Swap 2×2 Factorial Checks",
        "",
        "| Pair (A vs B) | Cell | Raw r | G_s | S(t) | Concordance | Mean log1p pred |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for pname, cells in p1["yield_swap"].items():
        for cell in ("qA_TA", "qA_TB", "qB_TA", "qB_TB"):
            c = cells[cell]
            L.append(
                f"| `{pname}` | `{cell}` | {f(c['raw_r'])} | {f(c['G_s'])} | {f(c['S_t'], 5)} | {f(c['concordance'])} | {f(c['mean_log1p_pred'])} |"
            )

    # --- 2. P2 Cohorts (STRICT provenance separation!)
    for label, cohorts in (
        ("PROVEN_DISJOINT", ["B-V", "B-HD"]),
        ("NO_MATCHING_IDENTIFIER_FOUND", ["L", "H"]),
    ):
        L += ["", f"## 2. Priority 2 Cohorts — `{label}`", ""]
        for c in cohorts:
            cobj = p2[c]
            for gname, g in cobj["groups"].items():
                rr_ef = g.get("retention_ratio", {}).get("E_full", {})
                rr_eg = g.get("retention_ratio", {}).get("E_full_gap", {})
                L += [
                    f"### Cohort `{c}` ({gname}, {g['n_sections']} sections, provenance=`{cobj['provenance']}`)",
                    "",
                    "#### `E_full` (zero-context models)",
                    "",
                    "| Arm | Raw r | Shuf r | Raw−Shuf | Ret % | Spl resid | Lin resid | Spl Δ_id,res (match) | CP10K r | Panel CP10K r | G_s | ΔG_s spatial | G_s (oracle T*) | S(t) | frac_floor_1e3 | mean_pred | mean_true | gene_mean_r |",
                    "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
                ]
                for arm in ("stpath", "stpath_others", "molf", "molf_unk", "hne_density"):
                    a = g["E_full"][arm]
                    if not a["raw_r"]:
                        continue
                    ret = rr_ef.get(arm, {}).get("unres")
                    L.append(
                        f"| `{arm}` | {f((a['raw_r'] or {}).get('mean'))} | {f((a['shuf_unres_r'] or {}).get('mean'))} | {f(ret['diff'] if ret else None)} | {fmt_ret(ret)} "
                        f"| {f((a['spl_residual'] or {}).get('mean'))} | {f((a['lin_residual'] or {}).get('mean'))} | {f((a['spl_delta_id_res_match'] or {}).get('mean'))} "
                        f"| {f((a['cp_full_r'] or {}).get('mean'))} | {f((a['cp_panel_r'] or {}).get('mean'))} | {f((a['G_s'] or {}).get('mean'))} "
                        f"| {f((a['delta_G_s_spatial'] or {}).get('mean'))} | {f((a['G_s_best_T'] or {}).get('mean'))} | {f((a['S_t'] or {}).get('mean'), 5)} "
                        f"| {f((a['frac_at_floor_1e3'] or {}).get('mean'), 4)} | {f((a['mean_pred_log1p'] or {}).get('mean'))} | {f((a['mean_true_log1p'] or {}).get('mean'))} | {f((a['gene_mean_corr'] or {}).get('mean'))} |"
                    )
                L += [
                    "",
                    "#### `E_full_gap` (head-to-head incl. 4-encoder Same-Section Ridge A4)",
                    "",
                    "| Arm | Raw r | Shuf r | Raw−Shuf | Ret % | Spl resid | Lin resid | Spl Δ_id,res (match) | CP10K r | G_s | ΔG_s spatial | S(t) | frac_floor_1e3 | gene_mean_r |",
                    "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
                ]
                for arm in ("stpath", "molf", "hne_density", "dinov2_local", "phikon_local", "uni2h_local", "gigapath_local", "uni2h_pca768_local", "gigapath_pca768_local"):
                    a = g["E_full_gap"][arm]
                    if not a["raw_r"]:
                        continue
                    ret = rr_eg.get(arm, {}).get("unres")
                    L.append(
                        f"| `{arm}` | {f((a['raw_r'] or {}).get('mean'))} | {f((a['shuf_unres_r'] or {}).get('mean'))} | {f(ret['diff'] if ret else None)} | {fmt_ret(ret)} "
                        f"| {f((a['spl_residual'] or {}).get('mean'))} | {f((a['lin_residual'] or {}).get('mean'))} | {f((a['spl_delta_id_res_match'] or {}).get('mean'))} "
                        f"| {f((a['cp_full_r'] or {}).get('mean'))} | {f((a['G_s'] or {}).get('mean'))} | {f((a['delta_G_s_spatial'] or {}).get('mean'))} | {f((a['S_t'] or {}).get('mean'), 5)} "
                        f"| {f((a['frac_at_floor_1e3'] or {}).get('mean'), 4)} | {f((a['gene_mean_corr'] or {}).get('mean'))} |"
                    )
                L += ["", "#### Yield-Swap 2×2", "", "| Pair | Cell | Raw r | G_s | S(t) |", "|---|---|---:|---:|---:|"]
                for yname, cells in g["yield_swap"].items():
                    for cell in ("qA_TA", "qA_TB", "qB_TA", "qB_TB"):
                        cc = cells[cell]
                        L.append(f"| `{yname}` | `{cell}` | {f(cc['raw_r'])} | {f(cc['G_s'])} | {f(cc['S_t'], 5)} |")
                L.append("")

    # --- 3. Archived whitened PCA-768 sensitivity & rank < 768 audit
    wh = res.get("pca768_whitened_sensitivity", {})
    L += [
        "## 3. PCA-768 Audit: Archived Whitened Sensitivity & Numerical Rank < 768 Events",
        "",
        f"- P1 folds/sections with numerical `rank < 768`: **{len(p1.get('pca_rank_below_768', []))}**",
        f"- P2 folds/sections with numerical `rank < 768`: **{len(res['P2'].get('pca_rank_below_768', []))}**",
        "",
        "### Archived v1 Whitened PCA-768 (P1)",
        "",
        "| Arm (v1 whitened) | Raw r | CP100 r | Lin Δ_id,res (match) | G_s | S(t) |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for arm, v in wh.get("P1", {}).items():
        if arm.startswith("dissoc_"):
            continue
        L.append(
            f"| `{arm}` | {f(v.get('raw_r'))} | {f(v.get('cp_full_r'))} | {f(v.get('lin_delta_id_res_match'))} | {f(v.get('G_s'))} | {f(v.get('S_t'), 5)} |"
        )

    # --- 4. Smoke test summary
    L += [
        "",
        "## 4. Smoke Test Summary",
        "",
        f"- STPath commit SHA: `{smoke['stpath_commit']}`",
        f"- GPU: `{smoke['cuda_device']}`, PyTorch `{smoke['torch_version']}`",
        f"- Chunked vs unchunked STPath Attention (`n={smoke['chunked_attention_check']['n']}`, chunk=`{smoke['chunked_attention_check']['chunk']}`): max_abs_diff=`{smoke['chunked_attention_check']['max_abs_diff']:.2e}`, min_cos=`{smoke['chunked_attention_check']['min_cos']:.8f}`",
        f"- Organ case check (`Ovary` -> id `{smoke['organ_case_bug_check']['Ovary_upper_id']}`, `ovary` -> id `{smoke['organ_case_bug_check']['ovary_lower_id']}`, `Others` -> id `{smoke['organ_case_bug_check']['Others_id']}`)",
    ]
    return "\n".join(L) + "\n"


def build_report(res, smoke, run_rec):
    p1 = res["P1"]
    p2 = res["P2"]["cohorts"]
    rr1 = p1.get("retention_ratio", {})
    s_stp = p1["summary"]["stpath"]
    s_molf = p1["summary"]["molf_5draws"]

    bv_g = p2["B-V"]["groups"]["primary"]
    bhd_g = p2["B-HD"]["groups"]["primary"]
    l_g = p2["L"]["groups"]["primary"]
    h_g = p2["H"]["groups"]["primary"]

    c_p1 = p1["contrasts"]["stpath__minus__molf_5draws"]
    dd_gp_d2 = p1["scaling_transfer_dissociation"]["gigapath_vs_dinov2"]
    dd_u2_d2 = p1["scaling_transfer_dissociation"]["uni2h_vs_dinov2"]

    lines = [
        "# Phase 2 Stream 2B Report — STPath Zero-Context & 4-Encoder Audit (v2 Repaired)",
        "",
        f"**STPath commit:** `{smoke['stpath_commit']}` | **Repairs:** unstandardized `log1p` P1 Public Ridge with source-only intercepts, centered nested rank-capped PCA-768, exact ratio-of-means `Ret %`, SHA-256 deterministic seeds, P2 LODO gene-order assertions, floor/marginal-bias diagnostics, and common-support `p_ref` (`>= 4` studies).",
        "",
        "## 1. Executive Summary",
        "",
        "### A. STPath vs MoLF (Strict Provenance Separation)",
        "",
        "| Cohort | Provenance | Model | Raw r | Shuf r | Ret % (ratio) | Lin Δ_id,res (match) | Spl Δ_id,res (match) | Full CP r | G_s (nats/mol) | ΔG_s spatial | G_s (oracle T*) | frac_floor_1e3 | S(t) |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
        f"| **P1 Xenium** (8 studies, 39 sec) | `PROVEN_DISJOINT` | STPath | {f(s_stp['raw_r']['mean'])} | {f(s_stp['shuf_unres_r']['mean'])} | {fmt_ret(rr1['stpath']['unres'])} | {f(s_stp['lin_delta_id_res_match']['mean'])} | {f(s_stp['spl_delta_id_res_match']['mean'])} | {f(s_stp['cp_full_r']['mean'])} | {f(s_stp['G_s']['mean'])} | {f(s_stp['delta_G_s_spatial']['mean'])} | {f(s_stp['G_s_best_T']['mean'])} | {f(s_stp['frac_at_floor_1e3']['mean'],4)} | {f(s_stp['S_t']['mean'],5)} |",
        f"| **P1 Xenium** | `PROVEN_DISJOINT` | MoLF (5-draw) | {f(s_molf['raw_r']['mean'])} | {f(s_molf['shuf_unres_r']['mean'])} | {fmt_ret(rr1['molf_5draws']['unres'])} | {f(s_molf['lin_delta_id_res_match']['mean'])} | {f(s_molf['spl_delta_id_res_match']['mean'])} | {f(s_molf['cp_full_r']['mean'])} | {f(s_molf['G_s']['mean'])} | {f(s_molf['delta_G_s_spatial']['mean'])} | {f(s_molf['G_s_best_T']['mean'])} | {f(s_molf['frac_at_floor_1e3']['mean'],4)} | {f(s_molf['S_t']['mean'],5)} |",
    ]
    for label, prov, g in (
        ("P2 B-V (8 donors, primary)", "PROVEN_DISJOINT", bv_g),
        ("P2 B-HD (2 donors, desc.)", "PROVEN_DISJOINT", bhd_g),
        ("P2 L (11 donors, primary)", "NO_MATCHING_ID", l_g),
        ("P2 H (3 donors, desc.)", "NO_MATCHING_ID", h_g),
    ):
        for arm, alabel in (("stpath", "STPath"), ("molf", "MoLF (ens)")):
            a = g["E_full"][arm]
            ret = g["retention_ratio"]["E_full"][arm]["unres"]
            lines.append(
                f"| **{label}** | `{prov}` | {alabel} | {f(a['raw_r']['mean'])} | {f(a['shuf_unres_r']['mean'])} | {fmt_ret(ret)} "
                f"| {f(a['lin_delta_id_res_match']['mean'])} | {f(a['spl_delta_id_res_match']['mean'])} | {f(a['cp_full_r']['mean'])} "
                f"| {f(a['G_s']['mean'])} | {f(a['delta_G_s_spatial']['mean'])} | {f(a['G_s_best_T']['mean'])} "
                f"| {f(a['frac_at_floor_1e3']['mean'],4)} | {f(a['S_t']['mean'],5)} |"
            )

    lines += [
        "",
        f"On P1, **STPath − MoLF**: raw `r` = `{f(c_p1['raw_r']['mean'])}` (95% CI {ci(c_p1['raw_r']['ci95'])}, exact p={f(c_p1['raw_r']['p_signflip'])}), "
        f"linear `Δ_id,res (match)` = `{f(c_p1['lin_delta_id_res_match']['mean'])}` (p={f(c_p1['lin_delta_id_res_match']['p_signflip'])}), "
        f"`G_s` = `{f(c_p1['G_s']['mean'])}` (p={f(c_p1['G_s']['p_signflip'])}), `S(t)` = `{f(c_p1['S_t']['mean'],5)}` (p={f(c_p1['S_t']['p_signflip'])}).",
        "",
        "> **Caveat:** `G_s (oracle T*)` optimizes temperature `T*` on the scored section's own counts and is reported strictly as an oracle sensitivity, never as a deployable or confirmatory score. `Ret %` is suppressed (`—`) whenever `mean(raw_r) <= 0.02`.",
        "",
        "### B. 4-Encoder Scaling–Transfer Dissociation (P1, Unstandardized `log1p` Public Ridge + Centered Nested PCA-768)",
        "",
        "| Encoder | Dim | Public Raw r | Local Raw r | Gap (L−P) | Public CP100 r | Local CP100 r | Public Δ_id,res | Local Δ_id,res | Public G_s | Public G_s (common≥4) | Local G_s | Public S(t) | Local S(t) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for e, dim in (("dinov2", 768), ("phikon", 768), ("uni2h", 1536), ("gigapath", 1536), ("uni2h_pca768", 768), ("gigapath_pca768", 768)):
        pu = p1["summary"][f"{e}_public"]
        lo = p1["summary"][f"{e}_local"]
        lines.append(
            f"| `{e}` | {dim} | {f(pu['raw_r']['mean'])} | {f(lo['raw_r']['mean'])} | {f(lo['raw_r']['mean'] - pu['raw_r']['mean'])} "
            f"| {f(pu['cp_full_r']['mean'])} | {f(lo['cp_full_r']['mean'])} "
            f"| {f(pu['lin_delta_id_res_match']['mean'])} | {f(lo['lin_delta_id_res_match']['mean'])} "
            f"| {f(pu['G_s']['mean'])} | {f(pu['G_s_common4']['mean'])} | {f(lo['G_s']['mean'])} "
            f"| {f(pu['S_t']['mean'],5)} | {f(lo['S_t']['mean'],5)} |"
        )
    lines += [
        "",
        f"- **Prov-GigaPath vs DINOv2-base** `(local_e - public_e) - (local_f - public_f)`: "
        f"raw `r` = `{f(dd_gp_d2['raw_r']['diff_in_diff'])}` (CI {ci(dd_gp_d2['raw_r']['ci95'])}, p={f(dd_gp_d2['raw_r']['p_signflip'])}), "
        f"CP100 `r` = `{f(dd_gp_d2['cp_full_r']['diff_in_diff'])}` (p={f(dd_gp_d2['cp_full_r']['p_signflip'])}), "
        f"`G_s` = `{f(dd_gp_d2['G_s']['diff_in_diff'])}` (p={f(dd_gp_d2['G_s']['p_signflip'])}).",
        f"- **UNI2-h vs DINOv2-base** `(local_e - public_e) - (local_f - public_f)`: "
        f"raw `r` = `{f(dd_u2_d2['raw_r']['diff_in_diff'])}` (CI {ci(dd_u2_d2['raw_r']['ci95'])}, p={f(dd_u2_d2['raw_r']['p_signflip'])}), "
        f"CP100 `r` = `{f(dd_u2_d2['cp_full_r']['diff_in_diff'])}` (p={f(dd_u2_d2['cp_full_r']['p_signflip'])}), "
        f"`G_s` = `{f(dd_u2_d2['G_s']['diff_in_diff'])}` (p={f(dd_u2_d2['G_s']['p_signflip'])}).",
        "",
        "### C. Floor-Frequency & Marginal-Bias Summary (Diagnosing Negative Visium `G_s`)",
        "",
        "| Cohort | Arm | frac_at_floor_1e3 | mean_pred_log1p | mean_true_log1p | gene_mean_corr | G_s | ΔG_s spatial |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for arm in ("stpath", "molf_5draws", "uni2h_public", "gigapath_public"):
        s = p1["summary"][arm]
        lines.append(
            f"| P1 Xenium | `{arm}` | {f(s['frac_at_floor_1e3']['mean'],4)} | {f(s['mean_pred_log1p']['mean'])} "
            f"| {f(s['mean_true_log1p']['mean'])} | {f(s['gene_mean_corr']['mean'])} | {f(s['G_s']['mean'])} | {f(s['delta_G_s_spatial']['mean'])} |"
        )
    for clabel, g in (("P2 B-V", bv_g), ("P2 L", l_g), ("P2 H", h_g)):
        for arm in ("stpath", "molf"):
            a = g["E_full"][arm]
            lines.append(
                f"| {clabel} | `{arm}` | {f(a['frac_at_floor_1e3']['mean'],4)} | {f(a['mean_pred_log1p']['mean'])} "
                f"| {f(a['mean_true_log1p']['mean'])} | {f(a['gene_mean_corr']['mean'])} | {f(a['G_s']['mean'])} | {f(a['delta_G_s_spatial']['mean'])} |"
            )

    lines += [
        "",
        "## 2. Verification & Full Tables",
        "",
        f"- **Archived v1 whitened PCA-768** preserved in `results.json['pca768_whitened_sensitivity']` and `archive_v1/`.",
        f"- **Historical P1 Z-score correlations** preserved in `results.json['P1']['public_zscore_corr']`.",
        f"- **PCA rank < 768 events:** P1 = `{len(p1.get('pca_rank_below_768', []))}`, P2 = `{len(res['P2'].get('pca_rank_below_768', []))}`.",
        "- **Full numerical tables:** see [tables.md](tables.md) and [results.json](results.json).",
        "",
    ]
    return "\n".join(lines) + "\n"


def main():
    smoke = json.loads((HERE / "smoke_test.json").read_text(encoding="utf-8"))
    res = json.loads((HERE / "results.json").read_text(encoding="utf-8"))
    run_rec = json.loads((HERE / "run_record.json").read_text(encoding="utf-8")) if (HERE / "run_record.json").exists() else {}
    (HERE / "tables.md").write_text(build_tables(res, smoke), encoding="utf-8")
    (HERE / "REPORT.md").write_text(build_report(res, smoke, run_rec), encoding="utf-8")
    print("WROTE v2 tables.md and REPORT.md")


if __name__ == "__main__":
    main()
