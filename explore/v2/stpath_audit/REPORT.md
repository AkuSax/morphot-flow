# Phase 2 Stream 2B Report — STPath Zero-Context & 4-Encoder Audit (v2 Repaired)

**STPath commit:** `3b10e6d67ad72e06b2291e2ca2ab801b2c0c511c` | **Repairs:** unstandardized `log1p` P1 Public Ridge with source-only intercepts, centered nested rank-capped PCA-768, exact ratio-of-means `Ret %`, SHA-256 deterministic seeds, P2 LODO gene-order assertions, floor/marginal-bias diagnostics, and common-support `p_ref` (`>= 4` studies).

## 1. Executive Summary

### A. STPath vs MoLF (Strict Provenance Separation)

| Cohort | Provenance | Model | Raw r | Shuf r | Ret % (ratio) | Lin Δ_id,res (match) | Spl Δ_id,res (match) | Full CP r | G_s (nats/mol) | ΔG_s spatial | G_s (oracle T*) | frac_floor_1e3 | S(t) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **P1 Xenium** (8 studies, 39 sec) | `PROVEN_DISJOINT` | STPath | 0.2968 | 0.2068 | 69.7% | 0.0652 | 0.0594 | 0.0963 | 0.4630 | 0.2110 | 0.5071 | 0.0750 | -1.51270 |
| **P1 Xenium** | `PROVEN_DISJOINT` | MoLF (5-draw) | 0.3379 | 0.2519 | 74.5% | 0.0604 | 0.0535 | 0.1035 | 0.4086 | 0.1908 | 0.5267 | 0.1352 | -0.41664 |
| **P2 B-V (8 donors, primary)** | `PROVEN_DISJOINT` | STPath | 0.2129 | 0.1482 | 69.6% | 0.0449 | 0.0431 | 0.1083 | -0.1919 | 0.1630 | -0.1042 | 0.0411 | -0.02934 |
| **P2 B-V (8 donors, primary)** | `PROVEN_DISJOINT` | MoLF (ens) | 0.2274 | 0.1810 | 79.6% | 0.0328 | 0.0312 | 0.0929 | -0.1045 | 0.1561 | 0.0925 | 0.0551 | -0.02469 |
| **P2 B-HD (2 donors, desc.)** | `PROVEN_DISJOINT` | STPath | 0.2806 | 0.1675 | 59.7% | 0.0881 | 0.0774 | 0.1448 | -0.2317 | 0.3043 | -0.2317 | 0.0785 | -0.03422 |
| **P2 B-HD (2 donors, desc.)** | `PROVEN_DISJOINT` | MoLF (ens) | 0.3120 | 0.1933 | 62.0% | 0.0900 | 0.0784 | 0.1492 | -0.0849 | 0.3226 | -0.0819 | 0.0580 | 0.05820 |
| **P2 L (11 donors, primary)** | `NO_MATCHING_ID` | STPath | 0.1238 | 0.0705 | 57.0% | 0.0432 | 0.0414 | 0.0765 | -0.4475 | 0.2458 | -0.3384 | 0.0212 | -0.02775 |
| **P2 L (11 donors, primary)** | `NO_MATCHING_ID` | MoLF (ens) | 0.1770 | 0.1232 | 69.6% | 0.0433 | 0.0414 | 0.0867 | -0.3219 | 0.1332 | -0.2310 | 0.0136 | 0.00081 |
| **P2 H (3 donors, desc.)** | `NO_MATCHING_ID` | STPath | -0.0030 | -0.0373 | — | 0.0302 | 0.0293 | 0.0057 | -0.6722 | 0.0786 | -0.6693 | 0.0471 | -0.01654 |
| **P2 H (3 donors, desc.)** | `NO_MATCHING_ID` | MoLF (ens) | 0.0538 | 0.0263 | 48.8% | 0.0223 | 0.0215 | 0.0176 | -0.6377 | 0.0205 | -0.4949 | 0.1200 | -0.00657 |

On P1, **STPath − MoLF**: raw `r` = `-0.0411` (95% CI [-0.1007, 0.0230], exact p=0.1719), linear `Δ_id,res (match)` = `0.0048` (p=0.2891), `G_s` = `0.0544` (p=0.3203), `S(t)` = `-1.09606` (p=0.1484).

> **Caveat:** `G_s (oracle T*)` optimizes temperature `T*` on the scored section's own counts and is reported strictly as an oracle sensitivity, never as a deployable or confirmatory score. `Ret %` is suppressed (`—`) whenever `mean(raw_r) <= 0.02`.

### B. 4-Encoder Scaling–Transfer Dissociation (P1, Unstandardized `log1p` Public Ridge + Centered Nested PCA-768)

| Encoder | Dim | Public Raw r | Local Raw r | Gap (L−P) | Public CP100 r | Local CP100 r | Public Δ_id,res | Local Δ_id,res | Public G_s | Public G_s (common≥4) | Local G_s | Public S(t) | Local S(t) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `dinov2` | 768 | 0.3611 | 0.4458 | 0.0847 | 0.0824 | 0.1534 | 0.0378 | 0.0932 | 0.3053 | 0.1688 | 0.9289 | -0.38169 | 0.20571 |
| `phikon` | 768 | 0.3896 | 0.5158 | 0.1262 | 0.1101 | 0.1886 | 0.0593 | 0.1198 | 0.3932 | 0.2440 | 0.9733 | -0.03002 | 0.46502 |
| `uni2h` | 1536 | 0.4164 | 0.5257 | 0.1093 | 0.1276 | 0.2012 | 0.0692 | 0.1326 | 0.4281 | 0.2670 | 0.9944 | 0.06892 | 0.51996 |
| `gigapath` | 1536 | 0.4267 | 0.5284 | 0.1016 | 0.1210 | 0.1939 | 0.0683 | 0.1270 | 0.4226 | 0.2601 | 0.9892 | -0.07638 | 0.48704 |
| `uni2h_pca768` | 768 | 0.3888 | 0.5224 | 0.1337 | 0.1246 | 0.2024 | 0.0682 | 0.1333 | 0.4181 | 0.2597 | 0.9917 | 0.07201 | 0.51968 |
| `gigapath_pca768` | 768 | 0.3815 | 0.5214 | 0.1399 | 0.1103 | 0.1941 | 0.0657 | 0.1290 | 0.4010 | 0.2363 | 0.9948 | -0.43033 | 0.49147 |

- **Prov-GigaPath vs DINOv2-base** `(local_e - public_e) - (local_f - public_f)`: raw `r` = `0.0170` (CI [-0.0043, 0.0363], p=0.1641), CP100 `r` = `0.0018` (p=0.8281), `G_s` = `-0.0570` (p=0.2969).
- **UNI2-h vs DINOv2-base** `(local_e - public_e) - (local_f - public_f)`: raw `r` = `0.0246` (CI [-0.0008, 0.0480], p=0.1016), CP100 `r` = `0.0025` (p=0.7344), `G_s` = `-0.0573` (p=0.1797).

### C. Floor-Frequency & Marginal-Bias Summary (Diagnosing Negative Visium `G_s`)

| Cohort | Arm | frac_at_floor_1e3 | mean_pred_log1p | mean_true_log1p | gene_mean_corr | G_s | ΔG_s spatial |
|---|---|---:|---:|---:|---:|---:|---:|
| P1 Xenium | `stpath` | 0.0750 | 0.5799 | 1.2780 | 0.6308 | 0.4630 | 0.2110 |
| P1 Xenium | `molf_5draws` | 0.1352 | 0.3448 | 1.2780 | 0.5439 | 0.4086 | 0.1908 |
| P1 Xenium | `uni2h_public` | 0.0342 | 0.9046 | 1.2780 | 0.6521 | 0.4281 | 0.2071 |
| P1 Xenium | `gigapath_public` | 0.0404 | 0.9511 | 1.2780 | 0.6697 | 0.4226 | 0.2133 |
| P2 B-V | `stpath` | 0.0411 | 0.9269 | 0.4657 | 0.6011 | -0.1919 | 0.1630 |
| P2 B-V | `molf` | 0.0551 | 0.3185 | 0.4657 | 0.6179 | -0.1045 | 0.1561 |
| P2 L | `stpath` | 0.0212 | 1.2000 | 0.4751 | 0.6491 | -0.4475 | 0.2458 |
| P2 L | `molf` | 0.0136 | 0.7192 | 0.4751 | 0.6818 | -0.3219 | 0.1332 |
| P2 H | `stpath` | 0.0471 | 0.6911 | 0.3816 | 0.5871 | -0.6722 | 0.0786 |
| P2 H | `molf` | 0.1200 | 0.2021 | 0.3816 | 0.6800 | -0.6377 | 0.0205 |

## 2. Verification & Full Tables

- **Archived v1 whitened PCA-768** preserved in `results.json['pca768_whitened_sensitivity']` and `archive_v1/`.
- **Historical P1 Z-score correlations** preserved in `results.json['P1']['public_zscore_corr']`.
- **PCA rank < 768 events:** P1 = `594`, P2 = `820`.
- **Full numerical tables:** see [tables.md](tables.md) and [results.json](results.json).

