# Allocation audit: all tables

S is in nats per sampled 2 × 2 table (all tables) unless marked informative. MC SE comes from the finite table sample. Unit SE is over studies (P1) or donors (P2). Floor 1e-3 is primary. Everything is exploratory.

## Support

| Cohort | Sections | Units | Spots | Tables | Informative fraction | Lowest unit | Median support size | Max support | Null Var(X) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| P1 | 39 | 8 | 97726 | 3900312 | 0.576 | 0.112 | 5 | 7946 | 2.014 |
| L | 12 | 11 | 20897 | 1200096 | 0.360 | 0.156 | 3 | 288 | 0.170 |
| B-V | 9 | 8 | 50865 | 900072 | 0.309 | 0.013 | 3 | 271 | 0.171 |
| B-HD | 2 | 2 | 8200 | 200016 | 0.341 | 0.199 | 2 | 137 | 0.152 |
| H | 3 | 3 | 5019 | 300024 | 0.213 | 0.102 | 2 | 240 | 0.087 |

## P1: S leaderboard (floor 1e-3)

| Predictor | S uncal | MC SE | Unit SE | Units >0 | S per informative | T | S cal | Unit SE | Units >0 | Cal per informative | Concordance | Tie fraction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf1 | -0.541902 | 0.010581 | 0.402478 | 1/8 | -0.702680 | 0.187 | 0.008298 | 0.036114 | 6/8 | 0.018792 | 0.5327 | 0.026 |
| molf5 | -0.346915 | 0.008672 | 0.297359 | 2/8 | -0.447548 | 0.238 | 0.013816 | 0.042529 | 6/8 | 0.027417 | 0.5353 | 0.026 |
| public | 0.099101 | 0.001897 | 0.039545 | 8/8 | 0.134309 | 0.860 | 0.097945 | 0.039683 | 8/8 | 0.133684 | 0.5397 | 0.016 |
| within | 0.348288 | 0.003173 | 0.142620 | 7/8 | 0.443312 | 0.981 | 0.346312 | 0.141683 | 7/8 | 0.441366 | 0.5820 | 0.016 |
| A1 | 0.000000 | 0.000000 | 0.000000 | 0/8 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/8 | 0.000000 | 0.5000 | 1.000 |
| A1p | 0.000000 | 0.000000 | 0.000000 | 0/8 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/8 | 0.000000 | 0.5000 | 1.000 |
| sep | 0.000000 | 0.000000 | 0.000000 | 0/8 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/8 | 0.000000 | 0.5000 | 1.000 |
| comp_exact | -0.541902 | 0.010581 | 0.402478 | 1/8 | -0.702680 | 0.187 | 0.008298 | 0.036114 | 6/8 | 0.018792 | 0.5327 | 0.026 |
| comp_pipeline | -0.292921 | 0.005971 | 0.187128 | 2/8 | -0.431754 | 0.187 | 0.030844 | 0.017312 | 6/8 | 0.043691 | 0.5331 | 0.026 |
| comp_pseudocount | -0.479951 | 0.010047 | 0.373902 | 2/8 | -0.616397 | 0.187 | 0.011599 | 0.032784 | 6/8 | 0.022323 | 0.5328 | 0.026 |
| comp_log_as_lograte | 0.022145 | 0.000565 | 0.011299 | 8/8 | 0.031274 | 0.187 | 0.004708 | 0.001961 | 8/8 | 0.006505 | 0.5277 | 0.025 |

## P1: floor sensitivity (S per sampled)

| Predictor | uncal 1e-4 | uncal 1e-3 | uncal 1e-2 | cal 1e-4 | cal 1e-3 | cal 1e-2 | T 1e-4 | T 1e-3 | T 1e-2 | Floored share at 1e-3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf1 | -1.182729 | -0.541902 | -0.131269 | -0.007273 | 0.008298 | 0.045669 | 0.104 | 0.187 | 0.345 | 0.140 |
| molf5 | -0.855599 | -0.346915 | -0.040983 | -0.007945 | 0.013816 | 0.058836 | 0.131 | 0.238 | 0.431 | 0.133 |
| public | 0.086156 | 0.099101 | 0.106315 | 0.088233 | 0.097945 | 0.103077 | 0.765 | 0.860 | 0.946 | 0.013 |
| within | 0.341508 | 0.348288 | 0.354316 | 0.339346 | 0.346312 | 0.352462 | 0.968 | 0.981 | 0.995 | 0.049 |

## P1: paired contrasts and Monte-Carlo error

| Contrast | Temperature | Difference | MC SE | Unit SE | MC / unit SE | Units >0 | Units with |diff| > 2 MC SE |
|---|---:|---:|---:|---:|---:|---:|---:|
| public-molf5 | uncal | 0.446016 | 0.008599 | 0.308592 | 0.028 | 7/8 | 8/8 |
| public-molf5 | cal | 0.084129 | 0.002690 | 0.047434 | 0.057 | 7/8 | 7/8 |
| within-public | uncal | 0.249187 | 0.002906 | 0.117102 | 0.025 | 6/8 | 8/8 |
| within-public | cal | 0.248367 | 0.002923 | 0.116094 | 0.025 | 6/8 | 8/8 |
| within-molf5 | uncal | 0.695203 | 0.008916 | 0.420370 | 0.021 | 7/8 | 8/8 |
| within-molf5 | cal | 0.332496 | 0.003581 | 0.161809 | 0.022 | 6/8 | 7/8 |
| molf5-molf1 | uncal | 0.194987 | 0.007289 | 0.109231 | 0.067 | 8/8 | 8/8 |
| molf5-molf1 | cal | 0.005517 | 0.001566 | 0.006584 | 0.238 | 6/8 | 7/8 |

## P1: convergence with the number of tables per section (calibrated)

| Quantity | 12501 tables: estimate / MC÷unit SE | 25002 tables: estimate / MC÷unit SE | 50004 tables: estimate / MC÷unit SE | 100008 tables: estimate / MC÷unit SE |
|---|---:|---:|---:|---:|
| molf1 | 0.018733 / 0.194 | 0.010461 / 0.106 | 0.010682 / 0.083 | 0.008298 / 0.058 |
| molf5 | 0.016767 / 0.173 | 0.015215 / 0.107 | 0.015182 / 0.080 | 0.013816 / 0.057 |
| public | 0.093633 / 0.125 | 0.098337 / 0.088 | 0.099858 / 0.063 | 0.097945 / 0.045 |
| within | 0.347007 / 0.065 | 0.344714 / 0.045 | 0.346903 / 0.032 | 0.346312 / 0.023 |
| public-molf5 | 0.076865 / 0.187 | 0.083122 / 0.110 | 0.084676 / 0.082 | 0.084129 / 0.057 |
| within-public | 0.253374 / 0.072 | 0.246377 / 0.051 | 0.247045 / 0.036 | 0.248367 / 0.025 |
| within-molf5 | 0.330239 / 0.065 | 0.329499 / 0.044 | 0.331721 / 0.032 | 0.332496 / 0.022 |
| molf5-molf1 | -0.001965 / 0.343 | 0.004754 / 0.433 | 0.004500 / 0.304 | 0.005517 / 0.238 |

## P1: independent table sample

| Predictor | uncal main | uncal replicate | cal main | cal replicate |
|---|---:|---:|---:|---:|
| molf1 | -0.541902 | -0.560724 | 0.008298 | 0.004983 |
| molf5 | -0.346915 | -0.365384 | 0.013816 | 0.008314 |
| public | 0.099101 | 0.093823 | 0.097945 | 0.093065 |
| within | 0.348288 | 0.344137 | 0.346312 | 0.342202 |

## P1: by distance band (0: ≤150 µm, 1: 150–400, 2: 400–1000, 3: 1000–2500)

| Stratum | Sections | Informative fraction | molf1 cal S (sampled) | molf5 cal S (sampled) | public cal S (sampled) | within cal S (sampled) | molf1 cal S (informative) | molf5 cal S (informative) | public cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 39 | 0.581 | -0.014727 | -0.011496 | 0.038312 | 0.169559 | -0.013834 | -0.008868 | 0.053155 | 0.214010 |
| 1 | 39 | 0.579 | -0.000285 | 0.011936 | 0.081766 | 0.320639 | 0.007696 | 0.023991 | 0.111531 | 0.407090 |
| 2 | 39 | 0.576 | 0.023663 | 0.028652 | 0.123640 | 0.421101 | 0.038662 | 0.046656 | 0.166398 | 0.532467 |
| 3 | 39 | 0.567 | 0.024543 | 0.026172 | 0.148060 | 0.473947 | 0.042643 | 0.047887 | 0.203652 | 0.611894 |

## P1: by gene-pair type (0: random, 1: matched abundance, 2: co-expressed)

| Stratum | Sections | Informative fraction | molf1 cal S (sampled) | molf5 cal S (sampled) | public cal S (sampled) | within cal S (sampled) | molf1 cal S (informative) | molf5 cal S (informative) | public cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 39 | 0.546 | 0.027108 | 0.035941 | 0.118766 | 0.352001 | 0.044087 | 0.057709 | 0.167088 | 0.464516 |
| 1 | 39 | 0.556 | 0.022710 | 0.032985 | 0.153590 | 0.419815 | 0.038527 | 0.053773 | 0.207798 | 0.546830 |
| 2 | 39 | 0.626 | -0.024922 | -0.027478 | 0.021478 | 0.267119 | -0.026239 | -0.029232 | 0.026166 | 0.312751 |

## P1: by training abundance tertile of the rarer gene (-1: unknown)

| Stratum | Sections | Informative fraction | molf1 cal S (sampled) | molf5 cal S (sampled) | public cal S (sampled) | within cal S (sampled) | molf1 cal S (informative) | molf5 cal S (informative) | public cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 39 | 0.493 | 0.006940 | 0.010423 | 0.035978 | 0.158815 | 0.017238 | 0.024195 | 0.055483 | 0.233500 |
| 1 | 39 | 0.616 | 0.011572 | 0.018942 | 0.112840 | 0.341228 | 0.019684 | 0.029458 | 0.139228 | 0.398924 |
| 2 | 39 | 0.665 | 0.013042 | 0.021773 | 0.198213 | 0.718311 | 0.028165 | 0.040405 | 0.234985 | 0.799621 |

## P1: composition variants against their base model, table by table (uncalibrated, 1e-3)

| Variant | Max |ΔS| | Mean |ΔS| |
|---|---:|---:|
| comp_exact | 1.36e-12 | 3.94e-16 |
| comp_pipeline | 2.64e+03 | 2.90e-01 |
| comp_pseudocount | 3.06e+02 | 6.70e-02 |
| comp_log_as_lograte | 5.24e+03 | 1.15e+00 |

## P1: published-convention map scores

| Map | r | residual | wrong | D | cp100_published | linear-D gap |
|---|---:|---:|---:|---:|---:|---:|
| molf1 | 0.32098 | 0.14344 | 0.08661 | 0.05683 | 0.09832 | 8.3e-17 |
| molf5 | 0.33751 | 0.15143 | 0.09102 | 0.06041 | 0.10338 | 9.7e-17 |
| molf_composition | 0.14520 | 0.10815 | 0.03502 | 0.07313 | 0.12037 | 8.3e-17 |
| public | 0.43066 | 0.21609 | 0.14989 | 0.06621 | 0.14677 | 1.1e-16 |
| within | 0.52644 | 0.30462 | 0.17120 | 0.13342 | 0.27168 | 1.9e-16 |

## P1: yield swap, raw log1p r (rows = composition, columns = total)

| Composition | own | const1 | constK | common | density | of_molf1 | of_molf5 | of_public | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf1 | 0.3198 | 0.1397 | 0.1448 | 0.3700 | 0.3142 | 0.3198 | 0.3283 | 0.3512 | 0.4313 | 0.5304 |
| molf5 | 0.3359 | 0.1535 | 0.1551 | 0.3866 | 0.3289 | 0.3255 | 0.3359 | 0.3703 | 0.4443 | 0.5423 |
| public | 0.4311 | 0.1559 | 0.1579 | 0.4239 | 0.3621 | 0.3181 | 0.3288 | 0.4311 | 0.4639 | 0.5595 |
| within | 0.5274 | 0.1762 | 0.1904 | 0.4279 | 0.3536 | 0.3522 | 0.3625 | 0.4048 | 0.5274 | 0.6129 |
| hist | 0.3949 | 0.0000 | 0.0000 | 0.3949 | 0.3469 | 0.2823 | 0.2929 | 0.4117 | 0.4350 | 0.5330 |

## P1: yield swap, D (matched residual lift) (rows = composition, columns = total)

| Composition | own | const1 | constK | common | density | of_molf1 | of_molf5 | of_public | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf1 | 0.0557 | 0.0775 | 0.0777 | 0.0678 | 0.0595 | 0.0557 | 0.0573 | 0.0695 | 0.0589 | 0.0552 |
| molf5 | 0.0592 | 0.0850 | 0.0847 | 0.0710 | 0.0629 | 0.0572 | 0.0592 | 0.0735 | 0.0607 | 0.0561 |
| public | 0.0664 | 0.0924 | 0.0914 | 0.0546 | 0.0511 | 0.0352 | 0.0368 | 0.0664 | 0.0414 | 0.0337 |
| within | 0.1340 | 0.1487 | 0.1515 | 0.1408 | 0.1198 | 0.1024 | 0.1057 | 0.1434 | 0.1340 | 0.1131 |
| hist | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | -0.0001 | -0.0001 | -0.0000 | 0.0000 | 0.0001 |

## P1: yield swap, correct residual (rows = composition, columns = total)

| Composition | own | const1 | constK | common | density | of_molf1 | of_molf5 | of_public | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf1 | 0.1415 | 0.0957 | 0.1003 | 0.1913 | 0.0734 | 0.1415 | 0.1450 | 0.1860 | 0.2223 | 0.3177 |
| molf5 | 0.1492 | 0.1053 | 0.1084 | 0.2004 | 0.0767 | 0.1446 | 0.1492 | 0.1970 | 0.2295 | 0.3252 |
| public | 0.2163 | 0.1107 | 0.1128 | 0.2026 | 0.0577 | 0.1256 | 0.1299 | 0.2163 | 0.2266 | 0.3261 |
| within | 0.3051 | 0.1470 | 0.1569 | 0.2572 | 0.1208 | 0.1810 | 0.1864 | 0.2507 | 0.3051 | 0.3906 |
| hist | 0.1604 | 0.0000 | 0.0000 | 0.1604 | -0.0033 | 0.0913 | 0.0948 | 0.1769 | 0.1915 | 0.2974 |

Composition CP r (unaffected by totals): molf1 0.1230, molf5 0.1336, public 0.1408, within 0.2524, hist 0.0000.
Largest change of any table's S under a total swap: 2.27e-12 nats.

## P1: raw-r ranking flips from totals alone

| Pair (a-b) | own r(a) − r(b) | both common | both constant | totals exchanged | a takes b's total | b takes a's total | Grid cells with pooled flip |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf1-molf5 | -0.0161 | -0.0166 (0/8 units flip) | -0.0103 (0/8 units flip) | 0.0028 (7/8 units flip) | -0.0076 (0/8 units flip) | -0.0057 (0/8 units flip) | 29/81 |
| molf1-public | -0.1113 | -0.0539 (2/8 units flip) | -0.0131 (1/8 units flip) | 0.0331 (7/8 units flip) | -0.0799 (2/8 units flip) | 0.0017 (5/8 units flip) | 28/81 |
| molf1-within | -0.2076 | -0.0579 (3/8 units flip) | -0.0456 (1/8 units flip) | 0.0791 (7/8 units flip) | -0.0961 (0/8 units flip) | -0.0324 (2/8 units flip) | 22/81 |
| molf5-public | -0.0952 | -0.0373 (2/8 units flip) | -0.0028 (1/8 units flip) | 0.0415 (7/8 units flip) | -0.0608 (2/8 units flip) | 0.0070 (7/8 units flip) | 33/81 |
| molf5-within | -0.1916 | -0.0413 (3/8 units flip) | -0.0353 (2/8 units flip) | 0.0819 (8/8 units flip) | -0.0831 (0/8 units flip) | -0.0266 (2/8 units flip) | 25/81 |
| public-within | -0.0964 | -0.0041 (2/8 units flip) | -0.0325 (3/8 units flip) | 0.0591 (5/8 units flip) | -0.0635 (1/8 units flip) | 0.0262 (4/8 units flip) | 35/81 |

## P1: binomial thinning (about 50% of molecules kept)

| Condition | Retained | Informative fraction |
|---|---:|---:|
| original | 1.000 | 0.576 |
| uniform | 0.500 | 0.478 |
| density_up | 0.500 | 0.398 |
| density_down | 0.500 | 0.480 |
| smooth_field | 0.500 | 0.437 |

### P1: r under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf5 | 0.34225 | 0.30939 | 0.36601 | 0.19291 | 0.27850 |
| public | 0.43593 | 0.39069 | 0.44714 | 0.25310 | 0.34426 |
| within | 0.53319 | 0.48089 | 0.51175 | 0.34077 | 0.41740 |
| A1 | 0.35532 | 0.31866 | 0.55566 | -0.02029 | 0.27525 |
| sep | 0.40030 | 0.35525 | 0.44451 | 0.20098 | 0.31538 |

### P1: residual under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf5 | 0.15281 | 0.13934 | 0.11170 | 0.14962 | 0.12603 |
| public | 0.21828 | 0.19530 | 0.14227 | 0.22444 | 0.17261 |
| within | 0.30777 | 0.27689 | 0.20914 | 0.29985 | 0.23974 |
| A1 | -0.00000 | 0.00000 | 0.00000 | -0.00000 | 0.00000 |
| sep | 0.16250 | 0.14216 | 0.09720 | 0.17989 | 0.12798 |

### P1: D under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf5 | 0.06050 | 0.05758 | 0.04879 | 0.05426 | 0.05007 |
| public | 0.06610 | 0.06259 | 0.04957 | 0.06166 | 0.05380 |
| within | 0.13320 | 0.12411 | 0.09847 | 0.12036 | 0.10548 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00004 | 0.00005 | 0.00007 | 0.00001 | 0.00005 |

### P1: cp_r under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf5 | 0.13496 | 0.12204 | 0.10504 | 0.12039 | 0.11194 |
| public | 0.14104 | 0.12694 | 0.10503 | 0.12647 | 0.11624 |
| within | 0.25348 | 0.22556 | 0.17845 | 0.22574 | 0.20417 |
| A1 | 0.01074 | 0.00956 | 0.00961 | 0.00959 | 0.00889 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### P1: S_uncal under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf5 | -0.35674 | -0.17520 | -0.14466 | -0.17074 | -0.16414 |
| public | 0.10117 | 0.05050 | 0.03982 | 0.04541 | 0.04658 |
| within | 0.34912 | 0.17344 | 0.12997 | 0.16940 | 0.15939 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### P1: S_cal under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf5 | 0.01518 | 0.00755 | 0.00457 | 0.00787 | 0.00652 |
| public | 0.09986 | 0.04978 | 0.03889 | 0.04555 | 0.04588 |
| within | 0.34690 | 0.17234 | 0.12908 | 0.16838 | 0.15841 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### P1: S_cal_informative under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf5 | 0.02904 | 0.01961 | 0.02065 | 0.01828 | 0.02021 |
| public | 0.13695 | 0.08225 | 0.08215 | 0.07260 | 0.08221 |
| within | 0.44308 | 0.25865 | 0.24454 | 0.24228 | 0.25506 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### P1: S_cal_per_var under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf5 | 0.02785 | 0.02818 | 0.02716 | 0.02557 | 0.02702 |
| public | 0.05262 | 0.05266 | 0.05155 | 0.04692 | 0.05232 |
| within | 0.12079 | 0.12792 | 0.13351 | 0.10425 | 0.12558 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### P1: concordance under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf5 | 0.53591 | 0.53554 | 0.53489 | 0.53478 | 0.53621 |
| public | 0.53957 | 0.53695 | 0.53451 | 0.53888 | 0.53696 |
| within | 0.58199 | 0.57714 | 0.57172 | 0.57746 | 0.57613 |
| A1 | 0.50000 | 0.50000 | 0.50000 | 0.50000 | 0.50000 |
| sep | 0.50000 | 0.50000 | 0.50000 | 0.50000 | 0.50000 |

### P1: model orderings kept after thinning (unit level; pooled)

| Metric | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|
| r | 24/24; 3/3 | 23/24; 3/3 | 23/24; 3/3 | 24/24; 3/3 |
| D | 24/24; 3/3 | 23/24; 3/3 | 24/24; 3/3 | 24/24; 3/3 |
| cp_r | 23/24; 3/3 | 20/24; 2/3 | 24/24; 3/3 | 22/24; 3/3 |
| S_uncal | 24/24; 3/3 | 22/24; 3/3 | 23/24; 3/3 | 24/24; 3/3 |
| S_cal | 24/24; 3/3 | 21/24; 3/3 | 22/24; 3/3 | 22/24; 3/3 |
| S_cal_per_var | 24/24; 3/3 | 20/24; 3/3 | 23/24; 3/3 | 22/24; 3/3 |
| concordance | 24/24; 3/3 | 23/24; 2/3 | 24/24; 3/3 | 24/24; 3/3 |

## P1: one-draw MoLF against its composition transform

| Convention | Quantity | One draw | Composition | Change | Studies up | Studies down |
|---|---:|---:|---:|---:|---:|---:|
| published | r | 0.32098 | 0.14520 | -0.17578 | 0 | 8 |
| published | residual | 0.14344 | 0.10815 | -0.03528 | 1 | 7 |
| published | wrong | 0.08661 | 0.03502 | -0.05159 | 1 | 7 |
| published | D | 0.05683 | 0.07313 | 0.01630 | 7 | 1 |
| common_mask | r | 0.32219 | 0.14562 | -0.17657 | 0 | 8 |
| common_mask | residual | 0.14393 | 0.10854 | -0.03539 | 1 | 7 |
| common_mask | wrong | 0.08704 | 0.03518 | -0.05186 | 1 | 7 |
| common_mask | D | 0.05689 | 0.07336 | 0.01648 | 7 | 1 |

## P1: per study, calibrated and uncalibrated S (floor 1e-3)

| Study | Informative | molf1 uncal | molf5 uncal | public uncal | within uncal | molf1 cal | molf5 cal | public cal | within cal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.769 | -3.295658 | -2.408764 | 0.138165 | 1.077718 | -0.218078 | -0.247612 | 0.140241 | 1.073190 |
| GSE311609 lung and breast | 0.859 | -0.038834 | -0.004887 | 0.048818 | 0.162660 | 0.017570 | 0.022197 | 0.046633 | 0.162924 |
| GSE312932 systemic sclerosis skin | 0.186 | -0.024659 | -0.011193 | 0.010614 | 0.006982 | 0.008267 | 0.010226 | 0.010287 | 0.007276 |
| GSE335962 bone marrow | 0.112 | -0.016806 | -0.012157 | 0.000387 | -0.002404 | -0.000355 | -0.000457 | 0.000416 | -0.002277 |
| GSE349917 brain tumours | 0.866 | -0.689893 | -0.329038 | 0.227178 | 0.759603 | 0.084996 | 0.108040 | 0.223009 | 0.751700 |
| GSE351850 breast atlas | 0.699 | -0.001460 | 0.024916 | 0.069347 | 0.234394 | 0.037560 | 0.046024 | 0.062504 | 0.233694 |
| Zenodo 15789780 kidney | 0.464 | 0.016106 | 0.018603 | 0.001422 | 0.009310 | 0.006123 | 0.007621 | 0.001566 | 0.009665 |
| Zenodo 17508360 diabetic skin | 0.652 | -0.284008 | -0.052800 | 0.296875 | 0.538039 | 0.130303 | 0.164488 | 0.298900 | 0.534321 |

## L: S leaderboard (floor 1e-3)

| Predictor | S uncal | MC SE | Unit SE | Units >0 | S per informative | T | S cal | Unit SE | Units >0 | Cal per informative | Concordance | Tie fraction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf | -0.003491 | 0.000262 | 0.000618 | 0/11 | -0.008658 | 0.237 | 0.002274 | 0.000476 | 11/11 | 0.006625 | 0.5224 | 0.033 |
| within | 0.003054 | 0.000192 | 0.001610 | 9/11 | 0.007118 | 0.984 | 0.003153 | 0.001590 | 9/11 | 0.007453 | 0.5323 | 0.033 |
| A1 | 0.000000 | 0.000000 | 0.000000 | 0/11 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/11 | 0.000000 | 0.5000 | 1.000 |
| A1p | 0.000000 | 0.000000 | 0.000000 | 0/11 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/11 | 0.000000 | 0.5000 | 1.000 |
| sep | 0.000000 | 0.000000 | 0.000000 | 0/11 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/11 | 0.000000 | 0.5000 | 1.000 |
| comp_exact | -0.003491 | 0.000262 | 0.000618 | 0/11 | -0.008658 | 0.237 | 0.002274 | 0.000476 | 11/11 | 0.006625 | 0.5224 | 0.033 |
| comp_pipeline | -0.001358 | 0.000232 | 0.000674 | 1/11 | -0.002770 | 0.237 | 0.002391 | 0.000508 | 11/11 | 0.006949 | 0.5224 | 0.033 |
| comp_pseudocount | -0.000809 | 0.000226 | 0.000686 | 3/11 | -0.001271 | 0.237 | 0.002369 | 0.000500 | 11/11 | 0.006881 | 0.5224 | 0.033 |
| comp_log_as_lograte | 0.001374 | 0.000077 | 0.000355 | 11/11 | 0.003943 | 0.237 | 0.000432 | 0.000094 | 11/11 | 0.001235 | 0.5182 | 0.033 |

## L: floor sensitivity (S per sampled)

| Predictor | uncal 1e-4 | uncal 1e-3 | uncal 1e-2 | cal 1e-4 | cal 1e-3 | cal 1e-2 | T 1e-4 | T 1e-3 | T 1e-2 | Floored share at 1e-3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf | -0.005893 | -0.003491 | -0.001547 | 0.001438 | 0.002274 | 0.003029 | 0.128 | 0.237 | 0.433 | 0.015 |
| within | 0.002152 | 0.003054 | 0.003840 | 0.002357 | 0.003153 | 0.003855 | 0.972 | 0.984 | 0.997 | 0.032 |

## L: paired contrasts and Monte-Carlo error

| Contrast | Temperature | Difference | MC SE | Unit SE | MC / unit SE | Units >0 | Units with |diff| > 2 MC SE |
|---|---:|---:|---:|---:|---:|---:|---:|
| within-molf | uncal | 0.006545 | 0.000268 | 0.001913 | 0.140 | 10/11 | 10/11 |
| within-molf | cal | 0.000880 | 0.000175 | 0.001136 | 0.154 | 8/11 | 4/11 |

## L: convergence with the number of tables per section (calibrated)

| Quantity | 12501 tables: estimate / MC÷unit SE | 25002 tables: estimate / MC÷unit SE | 50004 tables: estimate / MC÷unit SE | 100008 tables: estimate / MC÷unit SE |
|---|---:|---:|---:|---:|
| molf | 0.002381 / 0.304 | 0.002343 / 0.262 | 0.002293 / 0.206 | 0.002274 / 0.138 |
| within | 0.003303 / 0.306 | 0.003153 / 0.214 | 0.003104 / 0.173 | 0.003153 / 0.119 |
| within-molf | 0.000922 / 0.431 | 0.000810 / 0.276 | 0.000810 / 0.221 | 0.000880 / 0.154 |

## L: independent table sample

| Predictor | uncal main | uncal replicate | cal main | cal replicate |
|---|---:|---:|---:|---:|
| molf | -0.003491 | -0.004003 | 0.002274 | 0.002157 |
| within | 0.003054 | 0.003278 | 0.003153 | 0.003376 |

## L: by distance band (0: ≤150 µm, 1: 150–400, 2: 400–1000, 3: 1000–2500)

| Stratum | Sections | Informative fraction | molf cal S (sampled) | within cal S (sampled) | molf cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 12 | 0.364 | 0.000973 | -0.000709 | 0.002706 | -0.002751 |
| 1 | 12 | 0.364 | 0.002111 | 0.002008 | 0.005884 | 0.004442 |
| 2 | 12 | 0.363 | 0.002888 | 0.003839 | 0.008029 | 0.007772 |
| 3 | 12 | 0.350 | 0.003122 | 0.007476 | 0.009881 | 0.020350 |

## L: by gene-pair type (0: random, 1: matched abundance, 2: co-expressed)

| Stratum | Sections | Informative fraction | molf cal S (sampled) | within cal S (sampled) | molf cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 12 | 0.296 | 0.002724 | 0.003997 | 0.008711 | 0.009908 |
| 1 | 12 | 0.315 | 0.003180 | 0.005340 | 0.009395 | 0.014348 |
| 2 | 12 | 0.469 | 0.000917 | 0.000123 | 0.001770 | -0.001896 |

## L: by training abundance tertile of the rarer gene (-1: unknown)

| Stratum | Sections | Informative fraction | molf cal S (sampled) | within cal S (sampled) | molf cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|
| -1 | 12 | 0.291 | 0.003743 | 0.002892 | 0.010351 | 0.003825 |
| 0 | 12 | 0.269 | 0.000709 | -0.000901 | 0.002892 | -0.005812 |
| 1 | 12 | 0.393 | 0.001895 | 0.002531 | 0.004961 | 0.004290 |
| 2 | 12 | 0.474 | 0.005589 | 0.011832 | 0.011785 | 0.024245 |

## L: composition variants against their base model, table by table (uncalibrated, 1e-3)

| Variant | Max |ΔS| | Mean |ΔS| |
|---|---:|---:|
| comp_exact | 3.73e-14 | 4.98e-17 |
| comp_pipeline | 2.36e+01 | 2.75e-03 |
| comp_pseudocount | 2.39e+01 | 4.48e-03 |
| comp_log_as_lograte | 4.63e+01 | 5.41e-02 |

## L: published-convention map scores

| Map | r | residual | wrong | D | cp_r | D_concatenated | linear-D gap |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.16300 | 0.13192 | 0.09262 | 0.03930 | 0.08003 | 0.04159 | 2.1e-17 |
| within | 0.23375 | 0.20070 | 0.13138 | 0.06933 | 0.10134 | 0.03725 | 2.8e-17 |

## L: yield swap, raw log1p r (rows = composition, columns = total)

| Composition | own | const1 | constK | common | of_molf | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.1629 | 0.0899 | 0.0897 | 0.1450 | 0.1629 | 0.2024 | 0.3642 |
| within | 0.2339 | 0.1021 | 0.1025 | 0.1503 | 0.1576 | 0.2339 | 0.3824 |
| hist | 0.1222 | 0.0000 | -0.0000 | 0.1222 | 0.1362 | 0.1982 | 0.3507 |

## L: yield swap, D (matched residual lift) (rows = composition, columns = total)

| Composition | own | const1 | constK | common | of_molf | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.0394 | 0.0611 | 0.0609 | 0.0512 | 0.0394 | 0.0492 | 0.0343 |
| within | 0.0694 | 0.0812 | 0.0802 | 0.0596 | 0.0420 | 0.0694 | 0.0447 |
| hist | 0.0001 | -0.0000 | 0.0000 | 0.0001 | 0.0005 | 0.0002 | 0.0021 |

## L: yield swap, correct residual (rows = composition, columns = total)

| Composition | own | const1 | constK | common | of_molf | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.1318 | 0.0732 | 0.0724 | 0.1087 | 0.1318 | 0.1712 | 0.3340 |
| within | 0.2008 | 0.0873 | 0.0879 | 0.1167 | 0.1295 | 0.2008 | 0.3514 |
| hist | 0.0867 | -0.0009 | -0.0008 | 0.0867 | 0.1099 | 0.1688 | 0.3239 |

Composition CP r (unaffected by totals): molf 0.0800, within 0.1013, hist 0.0000.
Largest change of any table's S under a total swap: 3.11e-14 nats.

## L: raw-r ranking flips from totals alone

| Pair (a-b) | own r(a) − r(b) | both common | both constant | totals exchanged | a takes b's total | b takes a's total | Grid cells with pooled flip |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf-within | -0.0710 | -0.0053 (4/11 units flip) | -0.0129 (3/11 units flip) | 0.0449 (9/11 units flip) | -0.0314 (2/11 units flip) | 0.0053 (8/11 units flip) | 14/36 |

## L: binomial thinning (about 50% of molecules kept)

| Condition | Retained | Informative fraction |
|---|---:|---:|
| original | 1.000 | 0.360 |
| uniform | 0.500 | 0.215 |
| density_up | 0.500 | 0.181 |
| density_down | 0.500 | 0.196 |
| smooth_field | 0.500 | 0.192 |

### L: r under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.16634 | 0.13379 | 0.17210 | 0.07245 | 0.11866 |
| within | 0.23916 | 0.19125 | 0.21093 | 0.13766 | 0.17101 |
| A1 | 0.06464 | 0.05177 | 0.29579 | -0.20280 | 0.04967 |
| sep | 0.12485 | 0.09952 | 0.18461 | -0.00385 | 0.08910 |

### L: residual under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.13461 | 0.10845 | 0.09170 | 0.10680 | 0.09509 |
| within | 0.20528 | 0.16418 | 0.14549 | 0.15504 | 0.14635 |
| A1 | -0.00000 | -0.00000 | -0.00000 | -0.00000 | 0.00000 |
| sep | 0.08850 | 0.07045 | 0.05219 | 0.07645 | 0.06140 |

### L: D under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.03956 | 0.03288 | 0.02951 | 0.03014 | 0.02961 |
| within | 0.06954 | 0.05725 | 0.05136 | 0.05257 | 0.05140 |
| A1 | -0.00000 | 0.00000 | -0.00000 | -0.00000 | -0.00000 |
| sep | 0.00012 | 0.00007 | -0.00005 | 0.00014 | 0.00003 |

### L: cp_r under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.08166 | 0.06629 | 0.06532 | 0.05807 | 0.06081 |
| within | 0.10350 | 0.08246 | 0.08004 | 0.07101 | 0.07487 |
| A1 | 0.01159 | 0.01415 | 0.10954 | -0.03641 | 0.01409 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### L: S_uncal under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | -0.00360 | -0.00141 | -0.00118 | -0.00167 | -0.00133 |
| within | 0.00300 | 0.00155 | 0.00138 | 0.00120 | 0.00124 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### L: S_cal under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.00229 | 0.00103 | 0.00083 | 0.00090 | 0.00097 |
| within | 0.00310 | 0.00159 | 0.00141 | 0.00124 | 0.00128 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### L: S_cal_informative under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.00683 | 0.00558 | 0.00538 | 0.00537 | 0.00571 |
| within | 0.00745 | 0.00741 | 0.00783 | 0.00527 | 0.00648 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### L: S_cal_per_var under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.01329 | 0.01356 | 0.01276 | 0.01266 | 0.01334 |
| within | 0.00942 | 0.01336 | 0.01380 | 0.00897 | 0.01016 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### L: concordance under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.52309 | 0.52231 | 0.52013 | 0.52272 | 0.52066 |
| within | 0.53300 | 0.53290 | 0.53247 | 0.53105 | 0.53090 |
| A1 | 0.50000 | 0.50000 | 0.50000 | 0.50000 | 0.50000 |
| sep | 0.50000 | 0.50000 | 0.50000 | 0.50000 | 0.50000 |

### L: model orderings kept after thinning (unit level; pooled)

| Metric | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|
| r | 11/11; 1/1 | 11/11; 1/1 | 11/11; 1/1 | 11/11; 1/1 |
| D | 11/11; 1/1 | 11/11; 1/1 | 11/11; 1/1 | 11/11; 1/1 |
| cp_r | 11/11; 1/1 | 10/11; 1/1 | 10/11; 1/1 | 10/11; 1/1 |
| S_uncal | 11/11; 1/1 | 11/11; 1/1 | 11/11; 1/1 | 11/11; 1/1 |
| S_cal | 10/11; 1/1 | 9/11; 1/1 | 9/11; 1/1 | 10/11; 1/1 |
| S_cal_per_var | 10/11; 1/1 | 9/11; 0/1 | 9/11; 1/1 | 10/11; 1/1 |
| concordance | 11/11; 1/1 | 11/11; 1/1 | 11/11; 1/1 | 11/11; 1/1 |

## L: A4 − A3 matched residual lift on buffered rows (exact common mask)

| Convention | A3 | A4 | A4 − A3 | Positive donors |
|---|---:|---:|---:|---:|
| within_halves | 0.03930 | 0.06933 | 0.03003 | 11/11 |
| concatenated | 0.04159 | 0.03725 | -0.00434 | 7/11 |

Frozen scorer recomputed: A3 0.03930, A4 0.06933, difference 0.03003; largest gap to score.json 1.1e-09.

Leave-one-donor-out temperature (sensitivity): molf S 0.002623 (mean T 0.36), within S 0.004085 (mean T 0.65).

## B-V: S leaderboard (floor 1e-3)

| Predictor | S uncal | MC SE | Unit SE | Units >0 | S per informative | T | S cal | Unit SE | Units >0 | Cal per informative | Concordance | Tie fraction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf | -0.018340 | 0.000503 | 0.005637 | 0/8 | -0.053019 | 0.237 | 0.002120 | 0.000862 | 6/8 | 0.005862 | 0.5197 | 0.030 |
| within | 0.008569 | 0.000365 | 0.004001 | 6/8 | 0.020720 | 0.984 | 0.008684 | 0.004019 | 6/8 | 0.021041 | 0.5341 | 0.030 |
| A1 | 0.000000 | 0.000000 | 0.000000 | 0/8 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/8 | 0.000000 | 0.5000 | 1.000 |
| A1p | 0.000000 | 0.000000 | 0.000000 | 0/8 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/8 | 0.000000 | 0.5000 | 1.000 |
| sep | 0.000000 | 0.000000 | 0.000000 | 0/8 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/8 | 0.000000 | 0.5000 | 1.000 |
| comp_exact | -0.018340 | 0.000503 | 0.005637 | 0/8 | -0.053019 | 0.237 | 0.002120 | 0.000862 | 6/8 | 0.005862 | 0.5197 | 0.030 |
| comp_pipeline | -0.013169 | 0.000431 | 0.004532 | 0/8 | -0.039218 | 0.237 | 0.002357 | 0.000901 | 6/8 | 0.006552 | 0.5200 | 0.030 |
| comp_pseudocount | -0.010191 | 0.000400 | 0.003472 | 0/8 | -0.030378 | 0.237 | 0.002472 | 0.000888 | 6/8 | 0.006918 | 0.5199 | 0.030 |
| comp_log_as_lograte | 0.001284 | 0.000086 | 0.000447 | 7/8 | 0.003761 | 0.237 | 0.000408 | 0.000128 | 8/8 | 0.001213 | 0.5149 | 0.030 |

## B-V: floor sensitivity (S per sampled)

| Predictor | uncal 1e-4 | uncal 1e-3 | uncal 1e-2 | cal 1e-4 | cal 1e-3 | cal 1e-2 | T 1e-4 | T 1e-3 | T 1e-2 | Floored share at 1e-3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf | -0.032830 | -0.018340 | -0.008383 | 0.001448 | 0.002120 | 0.002489 | 0.128 | 0.237 | 0.433 | 0.058 |
| within | 0.007318 | 0.008569 | 0.009672 | 0.007558 | 0.008684 | 0.009688 | 0.972 | 0.984 | 0.997 | 0.025 |

## B-V: paired contrasts and Monte-Carlo error

| Contrast | Temperature | Difference | MC SE | Unit SE | MC / unit SE | Units >0 | Units with |diff| > 2 MC SE |
|---|---:|---:|---:|---:|---:|---:|---:|
| within-molf | uncal | 0.026909 | 0.000521 | 0.008477 | 0.061 | 8/8 | 7/8 |
| within-molf | cal | 0.006564 | 0.000330 | 0.003341 | 0.099 | 6/8 | 6/8 |

## B-V: convergence with the number of tables per section (calibrated)

| Quantity | 12501 tables: estimate / MC÷unit SE | 25002 tables: estimate / MC÷unit SE | 50004 tables: estimate / MC÷unit SE | 100008 tables: estimate / MC÷unit SE |
|---|---:|---:|---:|---:|
| molf | 0.001897 / 0.315 | 0.001955 / 0.236 | 0.002164 / 0.172 | 0.002120 / 0.138 |
| within | 0.008034 / 0.178 | 0.008432 / 0.145 | 0.008520 / 0.109 | 0.008684 / 0.090 |
| within-molf | 0.006137 / 0.193 | 0.006477 / 0.165 | 0.006356 / 0.121 | 0.006564 / 0.099 |

## B-V: independent table sample

| Predictor | uncal main | uncal replicate | cal main | cal replicate |
|---|---:|---:|---:|---:|
| molf | -0.018340 | -0.017928 | 0.002120 | 0.002161 |
| within | 0.008569 | 0.008819 | 0.008684 | 0.008933 |

## B-V: by distance band (0: ≤150 µm, 1: 150–400, 2: 400–1000, 3: 1000–2500)

| Stratum | Sections | Informative fraction | molf cal S (sampled) | within cal S (sampled) | molf cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 9 | 0.312 | 0.000057 | -0.000131 | 0.000571 | -0.003816 |
| 1 | 9 | 0.313 | 0.001336 | 0.004049 | 0.003113 | 0.009455 |
| 2 | 9 | 0.312 | 0.002343 | 0.010798 | 0.006793 | 0.029266 |
| 3 | 9 | 0.301 | 0.004743 | 0.020019 | 0.012970 | 0.049258 |

## B-V: by gene-pair type (0: random, 1: matched abundance, 2: co-expressed)

| Stratum | Sections | Informative fraction | molf cal S (sampled) | within cal S (sampled) | molf cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 9 | 0.272 | 0.002946 | 0.009934 | 0.008668 | 0.025010 |
| 1 | 9 | 0.288 | 0.003176 | 0.011899 | 0.008388 | 0.030482 |
| 2 | 9 | 0.368 | 0.000238 | 0.004219 | 0.000529 | 0.007631 |

## B-V: by training abundance tertile of the rarer gene (-1: unknown)

| Stratum | Sections | Informative fraction | molf cal S (sampled) | within cal S (sampled) | molf cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|
| -1 | 9 | 0.244 | 0.001646 | 0.007067 | 0.007173 | 0.025951 |
| 0 | 9 | 0.258 | 0.000669 | 0.002326 | 0.002259 | 0.004182 |
| 1 | 9 | 0.333 | 0.001643 | 0.006806 | 0.004275 | 0.014314 |
| 2 | 9 | 0.370 | 0.006350 | 0.025329 | 0.013821 | 0.053228 |

## B-V: composition variants against their base model, table by table (uncalibrated, 1e-3)

| Variant | Max |ΔS| | Mean |ΔS| |
|---|---:|---:|
| comp_exact | 8.53e-14 | 5.78e-17 |
| comp_pipeline | 3.18e+01 | 8.61e-03 |
| comp_pseudocount | 3.16e+01 | 1.24e-02 |
| comp_log_as_lograte | 1.41e+02 | 8.88e-02 |

## B-V: published-convention map scores

| Map | r | residual | wrong | D | cp_r | D_concatenated | linear-D gap |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.21338 | 0.13114 | 0.10183 | 0.02931 | 0.08554 | 0.03150 | 1.7e-17 |
| within | 0.32590 | 0.22265 | 0.15138 | 0.07127 | 0.11652 | 0.06069 | 4.2e-17 |

## B-V: yield swap, raw log1p r (rows = composition, columns = total)

| Composition | own | const1 | constK | common | of_molf | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.2130 | 0.1149 | 0.1177 | 0.2453 | 0.2130 | 0.2735 | 0.3927 |
| within | 0.3261 | 0.0994 | 0.1029 | 0.2774 | 0.2233 | 0.3261 | 0.4271 |
| hist | 0.2711 | -0.0000 | -0.0000 | 0.2711 | 0.1893 | 0.2897 | 0.3972 |

## B-V: yield swap, D (matched residual lift) (rows = composition, columns = total)

| Composition | own | const1 | constK | common | of_molf | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.0292 | 0.0489 | 0.0486 | 0.0395 | 0.0292 | 0.0354 | 0.0330 |
| within | 0.0715 | 0.0878 | 0.0873 | 0.0750 | 0.0489 | 0.0715 | 0.0554 |
| hist | 0.0001 | 0.0000 | -0.0001 | 0.0001 | 0.0006 | 0.0003 | 0.0014 |

## B-V: yield swap, correct residual (rows = composition, columns = total)

| Composition | own | const1 | constK | common | of_molf | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.1310 | 0.0830 | 0.0842 | 0.1491 | 0.1310 | 0.1804 | 0.3008 |
| within | 0.2228 | 0.0819 | 0.0844 | 0.1735 | 0.1386 | 0.2228 | 0.3341 |
| hist | 0.1477 | 0.0024 | 0.0024 | 0.1477 | 0.1039 | 0.1795 | 0.3027 |

Composition CP r (unaffected by totals): molf 0.0853, within 0.1165, hist 0.0000.
Largest change of any table's S under a total swap: 8.53e-14 nats.

## B-V: raw-r ranking flips from totals alone

| Pair (a-b) | own r(a) − r(b) | both common | both constant | totals exchanged | a takes b's total | b takes a's total | Grid cells with pooled flip |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf-within | -0.1130 | -0.0320 (1/8 units flip) | 0.0148 (6/8 units flip) | 0.0502 (7/8 units flip) | -0.0525 (1/8 units flip) | -0.0103 (3/8 units flip) | 14/36 |

## B-V: binomial thinning (about 50% of molecules kept)

| Condition | Retained | Informative fraction |
|---|---:|---:|
| original | 1.000 | 0.309 |
| uniform | 0.500 | 0.193 |
| density_up | 0.500 | 0.159 |
| density_down | 0.500 | 0.187 |
| smooth_field | 0.500 | 0.172 |

### B-V: r under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.21558 | 0.17623 | 0.22906 | 0.09962 | 0.16518 |
| within | 0.32911 | 0.26786 | 0.31597 | 0.18164 | 0.24507 |
| A1 | 0.18286 | 0.14665 | 0.33994 | -0.06415 | 0.13420 |
| sep | 0.27379 | 0.22068 | 0.30801 | 0.10495 | 0.19873 |

### B-V: residual under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.13242 | 0.10929 | 0.08835 | 0.11462 | 0.10370 |
| within | 0.22468 | 0.18360 | 0.14761 | 0.19215 | 0.16821 |
| A1 | -0.00000 | -0.00000 | -0.00000 | -0.00000 | 0.00000 |
| sep | 0.14911 | 0.12044 | 0.08725 | 0.13506 | 0.10687 |

### B-V: D under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.02929 | 0.02473 | 0.02303 | 0.02293 | 0.02295 |
| within | 0.07121 | 0.06011 | 0.05358 | 0.05752 | 0.05496 |
| A1 | -0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00015 | 0.00005 | -0.00020 | 0.00026 | 0.00005 |

### B-V: cp_r under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.08626 | 0.07428 | 0.07641 | 0.06279 | 0.06757 |
| within | 0.11747 | 0.09624 | 0.08371 | 0.09461 | 0.08713 |
| A1 | 0.05229 | 0.05372 | 0.14534 | 0.00172 | 0.05068 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### B-V: S_uncal under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | -0.01843 | -0.00796 | -0.00653 | -0.00831 | -0.00756 |
| within | 0.00840 | 0.00410 | 0.00337 | 0.00363 | 0.00345 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### B-V: S_cal under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.00216 | 0.00100 | 0.00070 | 0.00097 | 0.00089 |
| within | 0.00852 | 0.00414 | 0.00340 | 0.00369 | 0.00350 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### B-V: S_cal_informative under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.00593 | 0.00461 | 0.00431 | 0.00444 | 0.00541 |
| within | 0.02091 | 0.01583 | 0.01743 | 0.01438 | 0.01721 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### B-V: S_cal_per_var under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.01053 | 0.01127 | 0.01015 | 0.01031 | 0.01218 |
| within | 0.03524 | 0.03730 | 0.03691 | 0.03318 | 0.03522 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### B-V: concordance under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.51850 | 0.52399 | 0.52007 | 0.51744 | 0.52358 |
| within | 0.53409 | 0.52783 | 0.52743 | 0.53324 | 0.53393 |
| A1 | 0.50000 | 0.50000 | 0.50000 | 0.50000 | 0.50000 |
| sep | 0.50000 | 0.50000 | 0.50000 | 0.50000 | 0.50000 |

### B-V: model orderings kept after thinning (unit level; pooled)

| Metric | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|
| r | 8/8; 1/1 | 8/8; 1/1 | 8/8; 1/1 | 8/8; 1/1 |
| D | 8/8; 1/1 | 7/8; 1/1 | 8/8; 1/1 | 8/8; 1/1 |
| cp_r | 6/8; 1/1 | 4/8; 1/1 | 8/8; 1/1 | 5/8; 1/1 |
| S_uncal | 8/8; 1/1 | 8/8; 1/1 | 8/8; 1/1 | 8/8; 1/1 |
| S_cal | 8/8; 1/1 | 8/8; 1/1 | 7/8; 1/1 | 8/8; 1/1 |
| S_cal_per_var | 8/8; 1/1 | 8/8; 1/1 | 7/8; 1/1 | 8/8; 1/1 |
| concordance | 7/8; 1/1 | 6/8; 1/1 | 7/8; 1/1 | 7/8; 1/1 |

## B-V: A4 − A3 matched residual lift on buffered rows (exact common mask)

| Convention | A3 | A4 | A4 − A3 | Positive donors |
|---|---:|---:|---:|---:|
| within_halves | 0.02931 | 0.07127 | 0.04197 | 8/8 |
| concatenated | 0.03150 | 0.06069 | 0.02919 | 6/8 |

Frozen scorer recomputed: A3 0.02931, A4 0.07127, difference 0.04197; largest gap to score.json 1.3e-10.

Leave-one-donor-out temperature (sensitivity): molf S 0.001990 (mean T 0.25), within S 0.009374 (mean T 0.76).

## B-HD: S leaderboard (floor 1e-3)

| Predictor | S uncal | MC SE | Unit SE | Units >0 | S per informative | T | S cal | Unit SE | Units >0 | Cal per informative | Concordance | Tie fraction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.009560 | 0.000926 | 0.000257 | 2/2 | 0.038703 | 0.237 | 0.008517 | 0.001003 | 2/2 | 0.030722 | 0.5573 | 0.031 |
| within | 0.028572 | 0.000963 | 0.009721 | 2/2 | 0.093297 | 0.984 | 0.028691 | 0.009745 | 2/2 | 0.093694 | 0.5818 | 0.031 |
| A1 | 0.000000 | 0.000000 | 0.000000 | 0/2 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/2 | 0.000000 | 0.5000 | 1.000 |
| A1p | 0.000000 | 0.000000 | 0.000000 | 0/2 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/2 | 0.000000 | 0.5000 | 1.000 |
| sep | 0.000000 | 0.000000 | 0.000000 | 0/2 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/2 | 0.000000 | 0.5000 | 1.000 |
| comp_exact | 0.009560 | 0.000926 | 0.000257 | 2/2 | 0.038703 | 0.237 | 0.008517 | 0.001003 | 2/2 | 0.030722 | 0.5573 | 0.031 |
| comp_pipeline | 0.012266 | 0.000865 | 0.001203 | 2/2 | 0.046087 | 0.237 | 0.008594 | 0.001082 | 2/2 | 0.030890 | 0.5570 | 0.031 |
| comp_pseudocount | 0.013726 | 0.000834 | 0.001533 | 2/2 | 0.051043 | 0.237 | 0.008474 | 0.001070 | 2/2 | 0.030432 | 0.5569 | 0.031 |
| comp_log_as_lograte | 0.004570 | 0.000293 | 0.000034 | 2/2 | 0.017064 | 0.237 | 0.001267 | 0.000002 | 2/2 | 0.004657 | 0.5494 | 0.031 |

## B-HD: floor sensitivity (S per sampled)

| Predictor | uncal 1e-4 | uncal 1e-3 | uncal 1e-2 | cal 1e-4 | cal 1e-3 | cal 1e-2 | T 1e-4 | T 1e-3 | T 1e-2 | Floored share at 1e-3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.001848 | 0.009560 | 0.015274 | 0.005125 | 0.008517 | 0.013251 | 0.128 | 0.237 | 0.433 | 0.058 |
| within | 0.026619 | 0.028572 | 0.030362 | 0.026884 | 0.028691 | 0.030377 | 0.972 | 0.984 | 0.997 | 0.040 |

## B-HD: paired contrasts and Monte-Carlo error

| Contrast | Temperature | Difference | MC SE | Unit SE | MC / unit SE | Units >0 | Units with |diff| > 2 MC SE |
|---|---:|---:|---:|---:|---:|---:|---:|
| within-molf | uncal | 0.019011 | 0.000851 | 0.009978 | 0.085 | 2/2 | 2/2 |
| within-molf | cal | 0.020174 | 0.000792 | 0.008742 | 0.091 | 2/2 | 2/2 |

## B-HD: convergence with the number of tables per section (calibrated)

| Quantity | 12501 tables: estimate / MC÷unit SE | 25002 tables: estimate / MC÷unit SE | 50004 tables: estimate / MC÷unit SE | 100008 tables: estimate / MC÷unit SE |
|---|---:|---:|---:|---:|
| molf | 0.007729 / 0.628 | 0.008475 / 0.989 | 0.008144 / 0.449 | 0.008517 / 0.290 |
| within | 0.028070 / 0.256 | 0.028413 / 0.241 | 0.027067 / 0.151 | 0.028691 / 0.098 |
| within-molf | 0.020342 / 0.246 | 0.019939 / 0.206 | 0.018923 / 0.138 | 0.020174 / 0.091 |

## B-HD: independent table sample

| Predictor | uncal main | uncal replicate | cal main | cal replicate |
|---|---:|---:|---:|---:|
| molf | 0.009560 | 0.009308 | 0.008517 | 0.008456 |
| within | 0.028572 | 0.026714 | 0.028691 | 0.026863 |

## B-HD: by distance band (0: ≤150 µm, 1: 150–400, 2: 400–1000, 3: 1000–2500)

| Stratum | Sections | Informative fraction | molf cal S (sampled) | within cal S (sampled) | molf cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 2 | 0.344 | 0.003189 | 0.009920 | 0.009302 | 0.025769 |
| 1 | 2 | 0.344 | 0.007644 | 0.026390 | 0.025763 | 0.084160 |
| 2 | 2 | 0.341 | 0.010713 | 0.034557 | 0.039187 | 0.114223 |
| 3 | 2 | 0.336 | 0.012521 | 0.043896 | 0.048637 | 0.150625 |

## B-HD: by gene-pair type (0: random, 1: matched abundance, 2: co-expressed)

| Stratum | Sections | Informative fraction | molf cal S (sampled) | within cal S (sampled) | molf cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 2 | 0.300 | 0.009837 | 0.032801 | 0.040431 | 0.119852 |
| 1 | 2 | 0.316 | 0.010018 | 0.033571 | 0.037242 | 0.114307 |
| 2 | 2 | 0.407 | 0.005696 | 0.019700 | 0.014494 | 0.046924 |

## B-HD: by training abundance tertile of the rarer gene (-1: unknown)

| Stratum | Sections | Informative fraction | molf cal S (sampled) | within cal S (sampled) | molf cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|
| -1 | 2 | 0.261 | 0.006604 | 0.023176 | 0.028175 | 0.111077 |
| 0 | 2 | 0.268 | 0.003786 | 0.010290 | 0.018918 | 0.039562 |
| 1 | 2 | 0.380 | 0.007286 | 0.024455 | 0.021812 | 0.069177 |
| 2 | 2 | 0.419 | 0.019684 | 0.070409 | 0.053388 | 0.175147 |

## B-HD: composition variants against their base model, table by table (uncalibrated, 1e-3)

| Variant | Max |ΔS| | Mean |ΔS| |
|---|---:|---:|
| comp_exact | 7.99e-15 | 5.31e-17 |
| comp_pipeline | 8.94e+00 | 4.29e-03 |
| comp_pseudocount | 1.20e+01 | 7.79e-03 |
| comp_log_as_lograte | 2.52e+01 | 8.42e-02 |

## B-HD: published-convention map scores

| Map | r | residual | wrong | D | cp_r | D_concatenated | linear-D gap |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.31091 | 0.14739 | 0.07302 | 0.07437 | 0.17845 | 0.07803 | 2.8e-17 |
| within | 0.40012 | 0.21198 | 0.06136 | 0.15062 | 0.22230 | 0.14741 | 2.8e-17 |

## B-HD: yield swap, raw log1p r (rows = composition, columns = total)

| Composition | own | const1 | constK | common | of_molf | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.3108 | 0.2438 | 0.2365 | 0.3265 | 0.3108 | 0.3512 | 0.4076 |
| within | 0.4010 | 0.2889 | 0.2758 | 0.3691 | 0.3550 | 0.4010 | 0.4498 |
| hist | 0.2718 | 0.0000 | -0.0000 | 0.2718 | 0.2398 | 0.2904 | 0.3432 |

## B-HD: yield swap, D (matched residual lift) (rows = composition, columns = total)

| Composition | own | const1 | constK | common | of_molf | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.0745 | 0.1164 | 0.1122 | 0.1011 | 0.0745 | 0.1009 | 0.0910 |
| within | 0.1513 | 0.1633 | 0.1534 | 0.1450 | 0.1148 | 0.1513 | 0.1356 |
| hist | 0.0003 | -0.0000 | -0.0000 | 0.0003 | 0.0007 | 0.0004 | 0.0015 |

## B-HD: yield swap, correct residual (rows = composition, columns = total)

| Composition | own | const1 | constK | common | of_molf | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.1475 | 0.1475 | 0.1418 | 0.1581 | 0.1475 | 0.1695 | 0.2185 |
| within | 0.2128 | 0.1870 | 0.1750 | 0.1947 | 0.1835 | 0.2128 | 0.2534 |
| hist | 0.0740 | 0.0008 | 0.0008 | 0.0740 | 0.0764 | 0.0830 | 0.1487 |

Composition CP r (unaffected by totals): molf 0.1786, within 0.2224, hist 0.0000.
Largest change of any table's S under a total swap: 8.88e-15 nats.

## B-HD: raw-r ranking flips from totals alone

| Pair (a-b) | own r(a) − r(b) | both common | both constant | totals exchanged | a takes b's total | b takes a's total | Grid cells with pooled flip |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf-within | -0.0902 | -0.0426 (0/2 units flip) | -0.0393 (1/2 units flip) | -0.0038 (1/2 units flip) | -0.0498 (0/2 units flip) | -0.0442 (0/2 units flip) | 8/36 |

## B-HD: binomial thinning (about 50% of molecules kept)

| Condition | Retained | Informative fraction |
|---|---:|---:|
| original | 1.000 | 0.341 |
| uniform | 0.500 | 0.200 |
| density_up | 0.500 | 0.157 |
| density_down | 0.500 | 0.199 |
| smooth_field | 0.500 | 0.177 |

### B-HD: r under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.31391 | 0.25632 | 0.33107 | 0.14504 | 0.23200 |
| within | 0.40401 | 0.32977 | 0.40385 | 0.20074 | 0.29775 |
| A1 | 0.26860 | 0.21247 | 0.38487 | 0.00930 | 0.19314 |
| sep | 0.27440 | 0.21765 | 0.32209 | 0.08636 | 0.20222 |

### B-HD: residual under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.14861 | 0.12427 | 0.11455 | 0.11666 | 0.11185 |
| within | 0.21393 | 0.17766 | 0.16187 | 0.16967 | 0.16069 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.07459 | 0.05962 | 0.04266 | 0.06846 | 0.05767 |

### B-HD: D under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.07502 | 0.06369 | 0.06283 | 0.05501 | 0.05751 |
| within | 0.15166 | 0.12716 | 0.12013 | 0.11586 | 0.11452 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00030 | 0.00018 | -0.00000 | 0.00030 | 0.00018 |

### B-HD: cp_r under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.18020 | 0.15251 | 0.15648 | 0.13704 | 0.14154 |
| within | 0.22425 | 0.18789 | 0.19074 | 0.16704 | 0.17263 |
| A1 | 0.04692 | 0.04240 | 0.07458 | 0.02885 | 0.04077 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### B-HD: S_uncal under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.00776 | 0.00410 | 0.00320 | 0.00255 | 0.00316 |
| within | 0.02693 | 0.01255 | 0.01049 | 0.01049 | 0.01095 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### B-HD: S_cal under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.00814 | 0.00373 | 0.00284 | 0.00333 | 0.00327 |
| within | 0.02707 | 0.01259 | 0.01051 | 0.01057 | 0.01100 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### B-HD: S_cal_informative under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.02848 | 0.02503 | 0.02493 | 0.02151 | 0.02416 |
| within | 0.08700 | 0.07484 | 0.08214 | 0.06203 | 0.07478 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### B-HD: S_cal_per_var under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.07150 | 0.07648 | 0.06891 | 0.06762 | 0.07082 |
| within | 0.20957 | 0.22447 | 0.21957 | 0.19265 | 0.21161 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### B-HD: concordance under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.55653 | 0.55924 | 0.56057 | 0.55113 | 0.55538 |
| within | 0.58154 | 0.58071 | 0.58063 | 0.58054 | 0.58058 |
| A1 | 0.50000 | 0.50000 | 0.50000 | 0.50000 | 0.50000 |
| sep | 0.50000 | 0.50000 | 0.50000 | 0.50000 | 0.50000 |

### B-HD: model orderings kept after thinning (unit level; pooled)

| Metric | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|
| r | 2/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 |
| D | 2/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 |
| cp_r | 2/2; 1/1 | 1/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 |
| S_uncal | 2/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 |
| S_cal | 2/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 |
| S_cal_per_var | 2/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 |
| concordance | 2/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 | 2/2; 1/1 |

## B-HD: A4 − A3 matched residual lift on buffered rows (exact common mask)

| Convention | A3 | A4 | A4 − A3 | Positive donors |
|---|---:|---:|---:|---:|
| within_halves | 0.07437 | 0.15062 | 0.07626 | 2/2 |
| concatenated | 0.07803 | 0.14741 | 0.06938 | 2/2 |

Frozen scorer recomputed: A3 0.07437, A4 0.15062, difference 0.07626; largest gap to score.json 5.9e-11.

Leave-one-donor-out temperature (sensitivity): molf S 0.013329 (mean T 0.64), within S 0.028802 (mean T 0.80).

## H: S leaderboard (floor 1e-3)

| Predictor | S uncal | MC SE | Unit SE | Units >0 | S per informative | T | S cal | Unit SE | Units >0 | Cal per informative | Concordance | Tie fraction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf | -0.004052 | 0.000306 | 0.001810 | 0/3 | -0.018256 | 0.237 | 0.000188 | 0.000051 | 3/3 | 0.001393 | 0.5099 | 0.030 |
| within | 0.002999 | 0.000265 | 0.001191 | 3/3 | 0.013693 | 0.984 | 0.003025 | 0.001192 | 3/3 | 0.013826 | 0.5400 | 0.029 |
| A1 | 0.000000 | 0.000000 | 0.000000 | 0/3 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/3 | 0.000000 | 0.5000 | 1.000 |
| A1p | 0.000000 | 0.000000 | 0.000000 | 0/3 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/3 | 0.000000 | 0.5000 | 1.000 |
| sep | 0.000000 | 0.000000 | 0.000000 | 0/3 | 0.000000 | 1.000 | 0.000000 | 0.000000 | 0/3 | 0.000000 | 0.5000 | 1.000 |
| comp_exact | -0.004052 | 0.000306 | 0.001810 | 0/3 | -0.018256 | 0.237 | 0.000188 | 0.000051 | 3/3 | 0.001393 | 0.5099 | 0.030 |
| comp_pipeline | -0.002115 | 0.000228 | 0.001463 | 0/3 | -0.008812 | 0.237 | 0.000226 | 0.000055 | 3/3 | 0.001458 | 0.5086 | 0.030 |
| comp_pseudocount | -0.001597 | 0.000210 | 0.001232 | 0/3 | -0.006160 | 0.237 | 0.000246 | 0.000043 | 3/3 | 0.001570 | 0.5104 | 0.030 |
| comp_log_as_lograte | 0.000064 | 0.000030 | 0.000014 | 3/3 | 0.000438 | 0.237 | 0.000023 | 0.000002 | 3/3 | 0.000145 | 0.5065 | 0.030 |

## H: floor sensitivity (S per sampled)

| Predictor | uncal 1e-4 | uncal 1e-3 | uncal 1e-2 | cal 1e-4 | cal 1e-3 | cal 1e-2 | T 1e-4 | T 1e-3 | T 1e-2 | Floored share at 1e-3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf | -0.009498 | -0.004052 | -0.001200 | 0.000122 | 0.000188 | 0.000212 | 0.128 | 0.237 | 0.433 | 0.122 |
| within | 0.002217 | 0.002999 | 0.003652 | 0.002289 | 0.003025 | 0.003654 | 0.972 | 0.984 | 0.997 | 0.046 |

## H: paired contrasts and Monte-Carlo error

| Contrast | Temperature | Difference | MC SE | Unit SE | MC / unit SE | Units >0 | Units with |diff| > 2 MC SE |
|---|---:|---:|---:|---:|---:|---:|---:|
| within-molf | uncal | 0.007050 | 0.000382 | 0.002746 | 0.139 | 3/3 | 3/3 |
| within-molf | cal | 0.002837 | 0.000258 | 0.001212 | 0.213 | 3/3 | 2/3 |

## H: convergence with the number of tables per section (calibrated)

| Quantity | 12501 tables: estimate / MC÷unit SE | 25002 tables: estimate / MC÷unit SE | 50004 tables: estimate / MC÷unit SE | 100008 tables: estimate / MC÷unit SE |
|---|---:|---:|---:|---:|
| molf | 0.000210 / 0.701 | 0.000255 / 0.859 | 0.000223 / 2.451 | 0.000188 / 1.407 |
| within | 0.003035 / 0.517 | 0.003310 / 0.431 | 0.003390 / 0.310 | 0.003025 / 0.219 |
| within-molf | 0.002824 / 0.430 | 0.003054 / 0.378 | 0.003167 / 0.309 | 0.002837 / 0.213 |

## H: independent table sample

| Predictor | uncal main | uncal replicate | cal main | cal replicate |
|---|---:|---:|---:|---:|
| molf | -0.004052 | -0.003958 | 0.000188 | 0.000260 |
| within | 0.002999 | 0.002979 | 0.003025 | 0.003003 |

## H: by distance band (0: ≤150 µm, 1: 150–400, 2: 400–1000, 3: 1000–2500)

| Stratum | Sections | Informative fraction | molf cal S (sampled) | within cal S (sampled) | molf cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 0.217 | 0.000068 | 0.001030 | 0.000604 | 0.002897 |
| 1 | 3 | 0.211 | 0.000083 | 0.002484 | 0.000340 | 0.012865 |
| 2 | 3 | 0.205 | 0.000304 | 0.003920 | 0.002409 | 0.018289 |
| 3 | 3 | 0.221 | 0.000296 | 0.004665 | 0.002219 | 0.021255 |

## H: by gene-pair type (0: random, 1: matched abundance, 2: co-expressed)

| Stratum | Sections | Informative fraction | molf cal S (sampled) | within cal S (sampled) | molf cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 0.180 | 0.000307 | 0.003618 | 0.002444 | 0.016802 |
| 1 | 3 | 0.196 | 0.000202 | 0.002945 | 0.001296 | 0.015816 |
| 2 | 3 | 0.264 | 0.000054 | 0.002511 | 0.000439 | 0.008861 |

## H: by training abundance tertile of the rarer gene (-1: unknown)

| Stratum | Sections | Informative fraction | molf cal S (sampled) | within cal S (sampled) | molf cal S (informative) | within cal S (informative) |
|---|---:|---:|---:|---:|---:|---:|
| -1 | 3 | 0.133 | 0.000126 | 0.003786 | 0.000048 | 0.020904 |
| 0 | 3 | 0.193 | 0.000057 | 0.001066 | 0.000467 | 0.006391 |
| 1 | 3 | 0.234 | 0.000277 | 0.002616 | 0.001707 | 0.012131 |
| 2 | 3 | 0.218 | 0.000332 | 0.006086 | 0.002665 | 0.026768 |

## H: composition variants against their base model, table by table (uncalibrated, 1e-3)

| Variant | Max |ΔS| | Mean |ΔS| |
|---|---:|---:|
| comp_exact | 1.07e-14 | 3.65e-17 |
| comp_pipeline | 1.13e+01 | 4.44e-03 |
| comp_pseudocount | 1.33e+01 | 5.61e-03 |
| comp_log_as_lograte | 2.88e+01 | 2.61e-02 |

## H: published-convention map scores

| Map | r | residual | wrong | D | cp_r | D_concatenated | linear-D gap |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.05007 | 0.04191 | 0.02223 | 0.01968 | 0.02720 | 0.02153 | 1.0e-17 |
| within | 0.20841 | 0.19616 | 0.12478 | 0.07138 | 0.11558 | 0.05572 | 4.2e-17 |

## H: yield swap, raw log1p r (rows = composition, columns = total)

| Composition | own | const1 | constK | common | of_molf | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.0500 | 0.0177 | 0.0159 | 0.0139 | 0.0500 | 0.1478 | 0.2945 |
| within | 0.2087 | 0.0983 | 0.0968 | 0.0832 | 0.1095 | 0.2087 | 0.3287 |
| hist | -0.0066 | -0.0000 | 0.0000 | -0.0066 | 0.0431 | 0.1680 | 0.2982 |

## H: yield swap, D (matched residual lift) (rows = composition, columns = total)

| Composition | own | const1 | constK | common | of_molf | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.0194 | 0.0212 | 0.0202 | 0.0186 | 0.0194 | 0.0316 | 0.0247 |
| within | 0.0715 | 0.0671 | 0.0653 | 0.0550 | 0.0503 | 0.0715 | 0.0486 |
| hist | 0.0002 | -0.0005 | 0.0000 | 0.0002 | 0.0003 | -0.0003 | 0.0019 |

## H: yield swap, correct residual (rows = composition, columns = total)

| Composition | own | const1 | constK | common | of_molf | of_within | oracle_rna |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf | 0.0424 | 0.0122 | 0.0104 | 0.0094 | 0.0424 | 0.1363 | 0.2809 |
| within | 0.1964 | 0.0920 | 0.0905 | 0.0763 | 0.0994 | 0.1964 | 0.3140 |
| hist | -0.0068 | -0.0035 | -0.0029 | -0.0068 | 0.0370 | 0.1587 | 0.2859 |

Composition CP r (unaffected by totals): molf 0.0280, within 0.1157, hist 0.0000.
Largest change of any table's S under a total swap: 1.07e-14 nats.

## H: raw-r ranking flips from totals alone

| Pair (a-b) | own r(a) − r(b) | both common | both constant | totals exchanged | a takes b's total | b takes a's total | Grid cells with pooled flip |
|---|---:|---:|---:|---:|---:|---:|---:|
| molf-within | -0.1587 | -0.0693 (0/3 units flip) | -0.0809 (0/3 units flip) | 0.0383 (3/3 units flip) | -0.0609 (0/3 units flip) | -0.0595 (0/3 units flip) | 4/36 |

## H: binomial thinning (about 50% of molecules kept)

| Condition | Retained | Informative fraction |
|---|---:|---:|
| original | 1.000 | 0.212 |
| uniform | 0.500 | 0.116 |
| density_up | 0.500 | 0.101 |
| density_down | 0.500 | 0.102 |
| smooth_field | 0.500 | 0.106 |

### H: r under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.05367 | 0.04379 | 0.05639 | 0.01869 | 0.03898 |
| within | 0.22162 | 0.17986 | 0.14470 | 0.17160 | 0.15168 |
| A1 | -0.00480 | -0.00442 | 0.23172 | -0.23260 | 0.00575 |
| sep | -0.00547 | -0.00614 | 0.06956 | -0.07860 | 0.00091 |

### H: residual under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.04484 | 0.03703 | 0.03072 | 0.03214 | 0.03349 |
| within | 0.20868 | 0.16906 | 0.15420 | 0.14841 | 0.14166 |
| A1 | -0.00000 | -0.00000 | -0.00000 | -0.00000 | -0.00000 |
| sep | -0.00634 | -0.00614 | -0.01199 | -0.00275 | 0.00007 |

### H: D under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.02023 | 0.01744 | 0.01394 | 0.01613 | 0.01562 |
| within | 0.07195 | 0.05886 | 0.05099 | 0.05354 | 0.05150 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00018 | 0.00012 | -0.00013 | 0.00029 | 0.00014 |

### H: cp_r under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.02873 | 0.02305 | 0.02040 | 0.02093 | 0.02123 |
| within | 0.12243 | 0.09435 | 0.07493 | 0.08995 | 0.08489 |
| A1 | -0.00591 | -0.00437 | 0.05218 | -0.02841 | -0.00356 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### H: S_uncal under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | -0.00398 | -0.00157 | -0.00150 | -0.00144 | -0.00164 |
| within | 0.00337 | 0.00152 | 0.00130 | 0.00138 | 0.00141 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### H: S_cal under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.00022 | 0.00011 | 0.00004 | 0.00013 | 0.00007 |
| within | 0.00339 | 0.00153 | 0.00131 | 0.00139 | 0.00142 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### H: S_cal_informative under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.00135 | 0.00133 | 0.00033 | 0.00211 | 0.00095 |
| within | 0.01671 | 0.01413 | 0.01383 | 0.01506 | 0.01455 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### H: S_cal_per_var under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.00384 | 0.00428 | 0.00111 | 0.00725 | 0.00345 |
| within | 0.04449 | 0.04477 | 0.04482 | 0.04702 | 0.04585 |
| A1 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| sep | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |

### H: concordance under thinning

| Model | original | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|---:|
| molf | 0.51140 | 0.51356 | 0.51065 | 0.51200 | 0.50971 |
| within | 0.54727 | 0.54235 | 0.54676 | 0.54649 | 0.54681 |
| A1 | 0.50000 | 0.50000 | 0.50000 | 0.50000 | 0.50000 |
| sep | 0.50000 | 0.50000 | 0.50000 | 0.50000 | 0.50000 |

### H: model orderings kept after thinning (unit level; pooled)

| Metric | uniform | density_up | density_down | smooth_field |
|---|---:|---:|---:|---:|
| r | 3/3; 1/1 | 2/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 |
| D | 3/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 |
| cp_r | 3/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 |
| S_uncal | 3/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 |
| S_cal | 3/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 |
| S_cal_per_var | 3/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 |
| concordance | 3/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 | 3/3; 1/1 |

## H: A4 − A3 matched residual lift on buffered rows (exact common mask)

| Convention | A3 | A4 | A4 − A3 | Positive donors |
|---|---:|---:|---:|---:|
| within_halves | 0.01968 | 0.07138 | 0.05170 | 3/3 |
| concatenated | 0.02153 | 0.05572 | 0.03419 | 3/3 |

Frozen scorer recomputed: A3 0.01968, A4 0.07138, difference 0.05170; largest gap to score.json 2.6e-10.

Leave-one-donor-out temperature (sensitivity): molf S 0.000146 (mean T 0.21), within S 0.002641 (mean T 0.79).

## P1 recomputation against the frozen results.json

Largest absolute gap: 1.89e-15.

| Map | r | residual | wrong | D | CP100 |
|---|---:|---:|---:|---:|---:|
| molf1 | 0.32098 / 0.32098 | 0.14344 / 0.14344 | 0.08661 / 0.08661 | 0.05683 / 0.05683 | 0.09832 / 0.09832 |
| molf5 | 0.33751 / 0.33751 | 0.15143 / 0.15143 | 0.09102 / 0.09102 | 0.06041 / 0.06041 | 0.10338 / 0.10338 |
| molf_composition | 0.14520 / 0.14520 | 0.10815 / 0.10815 | 0.03502 / 0.03502 | 0.07313 / 0.07313 | 0.12037 / 0.12037 |
| public | 0.43066 / 0.43066 | 0.21609 / 0.21609 | 0.14989 / 0.14989 | 0.06621 / 0.06621 | 0.14677 / 0.14677 |
| within | 0.52644 / 0.52644 | 0.30462 / 0.30462 | 0.17120 / 0.17120 | 0.13342 / 0.13342 | 0.27168 / 0.27168 |

