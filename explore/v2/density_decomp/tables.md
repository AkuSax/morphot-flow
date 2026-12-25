# Native 112 µm results

Each arm uses the original spatial split. All predictors use the same rows in each arm.

| Arm | Spots | Halves | Smallest half | Sections | Blocks | Studies |
|---|---:|---:|---:|---:|---:|---:|
| baseline | 97726 | 78 | 152 | 39 | 26 | 8 |
| t90 | 71654 | 78 | 69 | 39 | 26 | 8 |
| t95 | 60807 | 78 | 42 | 39 | 26 | 8 |
| grid4 | 82280 | 78 | 95 | 39 | 26 | 8 |
| grid8 | 76893 | 78 | 29 | 39 | 26 | 8 |
| abundant | 97726 | 78 | 152 | 39 | 26 | 8 |

## baseline · raw

Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.

| Predictor | r | H&E shared | H&E residual | H&E partial | Cells shared | Cells residual | Cells partial | Joint shared | Joint residual | Joint partial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.33751 | 0.18608 | 0.15143 | 0.20039 | 0.19815 | 0.13935 | 0.19439 | 0.19566 | 0.14184 | 0.19352 |
| molf | 0.32098 | 0.17754 | 0.14344 | 0.18740 | 0.18889 | 0.13209 | 0.18273 | 0.18667 | 0.13431 | 0.18052 |
| molf_composition | 0.14520 | 0.03704 | 0.10815 | 0.12870 | 0.03830 | 0.10690 | 0.13219 | 0.04212 | 0.10308 | 0.12644 |
| public | 0.43066 | 0.21457 | 0.21609 | 0.30268 | 0.27375 | 0.15691 | 0.24840 | 0.22786 | 0.20281 | 0.29638 |
| fixed | 0.42798 | 0.21506 | 0.21292 | 0.29899 | 0.26880 | 0.15918 | 0.24931 | 0.22792 | 0.20006 | 0.29296 |
| within | 0.52644 | 0.22181 | 0.30462 | 0.41953 | 0.27167 | 0.25477 | 0.37928 | 0.24408 | 0.28236 | 0.41019 |
| hne_density | 0.35082 | 0.35082 | -0.00000 | 0.00000 | 0.28643 | 0.06438 | 0.11784 | 0.35082 | -0.00000 | 0.00000 |
| tissue | 0.09842 | 0.06028 | 0.03814 | 0.04683 | 0.08822 | 0.01020 | 0.01280 | 0.09842 | -0.00000 | 0.00000 |
| cell_count | 0.43694 | 0.24640 | 0.19054 | 0.28697 | 0.43694 | -0.00000 | 0.00000 | 0.26224 | 0.17471 | 0.27634 |
| hne_count | 0.35162 | 0.29018 | 0.06143 | 0.12839 | 0.32566 | 0.02596 | 0.06063 | 0.29849 | 0.05312 | 0.12071 |
| rna_minus_gene | 0.48372 | 0.19966 | 0.28406 | 0.38345 | 0.35923 | 0.12449 | 0.23902 | 0.22001 | 0.26372 | 0.37498 |
| public-molf_5draws | 0.09315 | 0.02849 | 0.06466 | 0.10229 | 0.07560 | 0.01756 | 0.05400 | 0.03219 | 0.06096 | 0.10287 |
| public-molf | 0.10968 | 0.03703 | 0.07265 | 0.11528 | 0.08486 | 0.02482 | 0.06567 | 0.04119 | 0.06849 | 0.11586 |
| hne_density-molf_5draws | 0.01331 | 0.16474 | -0.15143 | -0.20039 | 0.08828 | -0.07497 | -0.07655 | 0.15515 | -0.14184 | -0.19352 |
| cell_count-molf_5draws | 0.09943 | 0.06032 | 0.03911 | 0.08658 | 0.23879 | -0.13935 | -0.19439 | 0.06657 | 0.03286 | 0.08283 |
| within-public | 0.09577 | 0.00724 | 0.08853 | 0.11685 | -0.00208 | 0.09786 | 0.13088 | 0.01622 | 0.07955 | 0.11381 |

Unrestricted. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.25140 | 0.08611 | 0.08337 | 0.06806 | 0.11494 | 0.08545 |
| molf | 0.23892 | 0.08207 | 0.07921 | 0.06423 | 0.10732 | 0.08009 |
| molf_composition | 0.03944 | 0.10575 | 0.02465 | 0.08350 | 0.03015 | 0.09855 |
| public | 0.33633 | 0.09433 | 0.13725 | 0.07884 | 0.19801 | 0.10467 |
| fixed | 0.32910 | 0.09888 | 0.13106 | 0.08186 | 0.19014 | 0.10885 |
| within | 0.33993 | 0.18651 | 0.15231 | 0.15231 | 0.22067 | 0.19885 |
| hne_density | 0.35082 | 0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | 0.09842 | 0.00000 | 0.03814 | 0.00000 | 0.04683 | 0.00000 |
| cell_count | 0.43694 | -0.00000 | 0.19054 | 0.00000 | 0.28697 | -0.00000 |
| hne_count | 0.35162 | -0.00000 | 0.06143 | 0.00000 | 0.12839 | 0.00000 |
| rna_minus_gene | 0.48463 | -0.00091 | 0.28493 | -0.00087 | 0.38468 | -0.00123 |
| public-molf_5draws | 0.08493 | 0.00822 | 0.05388 | 0.01078 | 0.08307 | 0.01922 |
| public-molf | 0.09741 | 0.01227 | 0.05804 | 0.01461 | 0.09070 | 0.02458 |
| hne_density-molf_5draws | 0.09942 | -0.08611 | -0.08337 | -0.06806 | -0.11494 | -0.08545 |
| cell_count-molf_5draws | 0.18555 | -0.08611 | 0.10717 | -0.06806 | 0.17203 | -0.08545 |
| within-public | 0.00360 | 0.09217 | 0.01506 | 0.07347 | 0.02266 | 0.09418 |

Expression and prevalence. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.26258 | 0.07493 | 0.09102 | 0.06041 | 0.12476 | 0.07563 |
| molf | 0.24994 | 0.07104 | 0.08661 | 0.05683 | 0.11679 | 0.07061 |
| molf_composition | 0.05337 | 0.09182 | 0.03502 | 0.07313 | 0.04279 | 0.08591 |
| public | 0.35099 | 0.07968 | 0.14989 | 0.06621 | 0.21579 | 0.08689 |
| fixed | 0.34543 | 0.08255 | 0.14440 | 0.06852 | 0.20923 | 0.08976 |
| within | 0.36407 | 0.16237 | 0.17120 | 0.13342 | 0.24692 | 0.17260 |
| hne_density | 0.35082 | -0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | 0.09842 | 0.00000 | 0.03814 | -0.00000 | 0.04683 | 0.00000 |
| cell_count | 0.43694 | 0.00000 | 0.19054 | -0.00000 | 0.28697 | -0.00000 |
| hne_count | 0.35162 | -0.00000 | 0.06143 | -0.00000 | 0.12839 | 0.00000 |
| rna_minus_gene | 0.48461 | -0.00088 | 0.28490 | -0.00084 | 0.38465 | -0.00120 |
| public-molf_5draws | 0.08841 | 0.00475 | 0.05887 | 0.00580 | 0.09103 | 0.01126 |
| public-molf | 0.10105 | 0.00864 | 0.06327 | 0.00938 | 0.09900 | 0.01628 |
| hne_density-molf_5draws | 0.08824 | -0.07493 | -0.09102 | -0.06041 | -0.12476 | -0.07563 |
| cell_count-molf_5draws | 0.17436 | -0.07493 | 0.09952 | -0.06041 | 0.16221 | -0.07563 |
| within-public | 0.01308 | 0.08269 | 0.02131 | 0.06722 | 0.03114 | 0.08571 |

Expression and spatial variability. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.26558 | 0.07193 | 0.09277 | 0.05866 | 0.12715 | 0.07324 |
| molf | 0.25272 | 0.06826 | 0.08818 | 0.05526 | 0.11893 | 0.06847 |
| molf_composition | 0.05837 | 0.08683 | 0.03725 | 0.07090 | 0.04587 | 0.08283 |
| public | 0.35380 | 0.07686 | 0.15154 | 0.06456 | 0.21850 | 0.08419 |
| fixed | 0.34805 | 0.07993 | 0.14579 | 0.06713 | 0.21169 | 0.08730 |
| within | 0.36546 | 0.16098 | 0.17140 | 0.13322 | 0.24770 | 0.17182 |
| hne_density | 0.35082 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | 0.09842 | -0.00000 | 0.03814 | -0.00000 | 0.04683 | 0.00000 |
| cell_count | 0.43694 | -0.00000 | 0.19054 | -0.00000 | 0.28697 | -0.00000 |
| hne_count | 0.35162 | -0.00000 | 0.06143 | -0.00000 | 0.12839 | -0.00000 |
| rna_minus_gene | 0.48461 | -0.00089 | 0.28491 | -0.00085 | 0.38465 | -0.00121 |
| public-molf_5draws | 0.08822 | 0.00493 | 0.05877 | 0.00590 | 0.09134 | 0.01095 |
| public-molf | 0.10107 | 0.00861 | 0.06335 | 0.00930 | 0.09956 | 0.01571 |
| hne_density-molf_5draws | 0.08524 | -0.07193 | -0.09277 | -0.05866 | -0.12715 | -0.07324 |
| cell_count-molf_5draws | 0.17137 | -0.07193 | 0.09777 | -0.05866 | 0.15982 | -0.07324 |
| within-public | 0.01166 | 0.08411 | 0.01987 | 0.06866 | 0.02921 | 0.08764 |

| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |
|---|---|---:|---:|---:|---:|
| molf_5draws | r | 0.33751 | [0.26844, 0.40549] | 8 | 0.007812 |
| molf_5draws | cells_shared | 0.19815 | [0.15207, 0.24472] | 8 | 0.007812 |
| molf_5draws | cells_residual | 0.13935 | [0.10208, 0.17663] | 8 | 0.007812 |
| molf_5draws | cells_partial | 0.19439 | [0.13856, 0.25327] | 8 | 0.007812 |
| molf_5draws | hne_residual | 0.15143 | [0.11209, 0.18895] | 8 | 0.007812 |
| molf_5draws | hne_partial | 0.20039 | [0.15274, 0.24891] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_prevalence | 0.06041 | [0.03969, 0.07873] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_prevalence | 0.07563 | [0.04996, 0.09891] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_spatial | 0.05866 | [0.03852, 0.07707] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_spatial | 0.07324 | [0.04860, 0.09695] | 8 | 0.007812 |
| molf | r | 0.32098 | [0.25255, 0.38857] | 8 | 0.007812 |
| molf | cells_shared | 0.18889 | [0.14302, 0.23497] | 8 | 0.007812 |
| molf | cells_residual | 0.13209 | [0.09609, 0.16870] | 8 | 0.007812 |
| molf | cells_partial | 0.18273 | [0.12887, 0.23885] | 8 | 0.007812 |
| molf | hne_residual | 0.14344 | [0.10527, 0.18047] | 8 | 0.007812 |
| molf | hne_partial | 0.18740 | [0.14120, 0.23548] | 8 | 0.007812 |
| molf | hne_residual_delta_prevalence | 0.05683 | [0.03704, 0.07464] | 8 | 0.007812 |
| molf | hne_partial_delta_prevalence | 0.07061 | [0.04606, 0.09316] | 8 | 0.007812 |
| molf | hne_residual_delta_spatial | 0.05526 | [0.03605, 0.07329] | 8 | 0.007812 |
| molf | hne_partial_delta_spatial | 0.06847 | [0.04511, 0.09156] | 8 | 0.007812 |
| molf_composition | r | 0.14520 | [0.10250, 0.19445] | 8 | 0.007812 |
| molf_composition | cells_shared | 0.03830 | [0.01444, 0.07029] | 7 | 0.015625 |
| molf_composition | cells_residual | 0.10690 | [0.06551, 0.15412] | 8 | 0.007812 |
| molf_composition | cells_partial | 0.13219 | [0.08282, 0.19025] | 8 | 0.007812 |
| molf_composition | hne_residual | 0.10815 | [0.07535, 0.14206] | 8 | 0.007812 |
| molf_composition | hne_partial | 0.12870 | [0.09161, 0.16999] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_prevalence | 0.07313 | [0.04577, 0.09677] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_prevalence | 0.08591 | [0.05522, 0.11313] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_spatial | 0.07090 | [0.04502, 0.09522] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_spatial | 0.08283 | [0.05381, 0.10976] | 8 | 0.007812 |
| public | r | 0.43066 | [0.34583, 0.51090] | 8 | 0.007812 |
| public | cells_shared | 0.27375 | [0.22523, 0.32966] | 8 | 0.007812 |
| public | cells_residual | 0.15691 | [0.10565, 0.20225] | 8 | 0.007812 |
| public | cells_partial | 0.24840 | [0.16378, 0.32316] | 8 | 0.007812 |
| public | hne_residual | 0.21609 | [0.15325, 0.27350] | 8 | 0.007812 |
| public | hne_partial | 0.30268 | [0.21604, 0.37919] | 8 | 0.007812 |
| public | hne_residual_delta_prevalence | 0.06621 | [0.04010, 0.09200] | 8 | 0.007812 |
| public | hne_partial_delta_prevalence | 0.08689 | [0.05368, 0.11976] | 8 | 0.007812 |
| public | hne_residual_delta_spatial | 0.06456 | [0.03768, 0.09345] | 8 | 0.007812 |
| public | hne_partial_delta_spatial | 0.08419 | [0.05024, 0.11999] | 8 | 0.007812 |
| public-molf_5draws | r | 0.09315 | [0.04654, 0.13375] | 7 | 0.023438 |
| public-molf_5draws | cells_shared | 0.07560 | [0.04076, 0.10970] | 7 | 0.015625 |
| public-molf_5draws | cells_residual | 0.01756 | [-0.01026, 0.04585] | 5 | 0.296875 |
| public-molf_5draws | cells_partial | 0.05400 | [0.01323, 0.09303] | 6 | 0.046875 |
| public-molf_5draws | hne_residual | 0.06466 | [0.03127, 0.09722] | 7 | 0.015625 |
| public-molf_5draws | hne_partial | 0.10229 | [0.05593, 0.14842] | 8 | 0.007812 |
| public-molf_5draws | hne_residual_delta_prevalence | 0.00580 | [-0.01438, 0.02272] | 5 | 0.585938 |
| public-molf_5draws | hne_partial_delta_prevalence | 0.01126 | [-0.01368, 0.03257] | 6 | 0.406250 |
| public-molf_5draws | hne_residual_delta_spatial | 0.00590 | [-0.01343, 0.02257] | 5 | 0.585938 |
| public-molf_5draws | hne_partial_delta_spatial | 0.01095 | [-0.01290, 0.03112] | 6 | 0.390625 |
| public-molf | r | 0.10968 | [0.06221, 0.15133] | 7 | 0.015625 |
| public-molf | cells_shared | 0.08486 | [0.05036, 0.11922] | 7 | 0.015625 |
| public-molf | cells_residual | 0.02482 | [-0.00289, 0.05328] | 5 | 0.171875 |
| public-molf | cells_partial | 0.06567 | [0.02420, 0.10472] | 6 | 0.031250 |
| public-molf | hne_residual | 0.07265 | [0.03784, 0.10630] | 7 | 0.015625 |
| public-molf | hne_partial | 0.11528 | [0.06736, 0.16361] | 8 | 0.007812 |
| public-molf | hne_residual_delta_prevalence | 0.00938 | [-0.01099, 0.02660] | 5 | 0.398438 |
| public-molf | hne_partial_delta_prevalence | 0.01628 | [-0.00911, 0.03793] | 6 | 0.242188 |
| public-molf | hne_residual_delta_spatial | 0.00930 | [-0.01010, 0.02604] | 5 | 0.375000 |
| public-molf | hne_partial_delta_spatial | 0.01571 | [-0.00844, 0.03616] | 6 | 0.242188 |
| hne_density-molf_5draws | r | 0.01331 | [-0.01896, 0.05195] | 5 | 0.578125 |
| hne_density-molf_5draws | cells_shared | 0.08828 | [0.05614, 0.11983] | 8 | 0.007812 |
| hne_density-molf_5draws | cells_residual | -0.07497 | [-0.10692, -0.04115] | 1 | 0.015625 |
| hne_density-molf_5draws | cells_partial | -0.07655 | [-0.12138, -0.03248] | 1 | 0.015625 |
| hne_density-molf_5draws | hne_residual | -0.15143 | [-0.18895, -0.11209] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial | -0.20039 | [-0.24891, -0.15274] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_prevalence | -0.06041 | [-0.07873, -0.03969] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_prevalence | -0.07563 | [-0.09891, -0.04996] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_spatial | -0.05866 | [-0.07707, -0.03852] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_spatial | -0.07324 | [-0.09695, -0.04860] | 0 | 0.007812 |
| cell_count-molf_5draws | r | 0.09943 | [0.06196, 0.13705] | 8 | 0.007812 |
| cell_count-molf_5draws | cells_shared | 0.23879 | [0.19683, 0.27317] | 8 | 0.007812 |
| cell_count-molf_5draws | cells_residual | -0.13935 | [-0.17663, -0.10208] | 0 | 0.007812 |
| cell_count-molf_5draws | cells_partial | -0.19439 | [-0.25327, -0.13856] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual | 0.03911 | [-0.00758, 0.08617] | 6 | 0.179688 |
| cell_count-molf_5draws | hne_partial | 0.08658 | [0.03798, 0.13470] | 7 | 0.015625 |
| cell_count-molf_5draws | hne_residual_delta_prevalence | -0.06041 | [-0.07873, -0.03969] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_prevalence | -0.07563 | [-0.09891, -0.04996] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual_delta_spatial | -0.05866 | [-0.07707, -0.03852] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_spatial | -0.07324 | [-0.09695, -0.04860] | 0 | 0.007812 |
| within-public | r | 0.09577 | [0.06376, 0.12754] | 8 | 0.007812 |
| within-public | cells_shared | -0.00208 | [-0.02335, 0.02206] | 3 | 0.851562 |
| within-public | cells_residual | 0.09786 | [0.05990, 0.13277] | 8 | 0.007812 |
| within-public | cells_partial | 0.13088 | [0.08703, 0.17171] | 8 | 0.007812 |
| within-public | hne_residual | 0.08853 | [0.05545, 0.12208] | 8 | 0.007812 |
| within-public | hne_partial | 0.11685 | [0.08169, 0.15119] | 8 | 0.007812 |
| within-public | hne_residual_delta_prevalence | 0.06722 | [0.04194, 0.09181] | 8 | 0.007812 |
| within-public | hne_partial_delta_prevalence | 0.08571 | [0.05608, 0.11394] | 8 | 0.007812 |
| within-public | hne_residual_delta_spatial | 0.06866 | [0.04368, 0.09203] | 8 | 0.007812 |
| within-public | hne_partial_delta_spatial | 0.08764 | [0.05789, 0.11559] | 8 | 0.007812 |

| Study | molf_5draws | molf | molf_composition | public | fixed | within | hne_density | tissue | cell_count | hne_count | rna_minus_gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.2085 | 0.1933 | 0.0415 | 0.3090 | 0.3043 | 0.4825 | 0.3372 | 0.1844 | 0.3996 | 0.3160 | 0.4511 |
| GSE311609 lung and breast | 0.2843 | 0.2701 | 0.1113 | 0.4699 | 0.4741 | 0.5414 | 0.2761 | 0.1640 | 0.4107 | 0.3131 | 0.5634 |
| GSE312932 systemic sclerosis skin | 0.4680 | 0.4444 | 0.1049 | 0.6029 | 0.5964 | 0.6144 | 0.4924 | -0.0205 | 0.5793 | 0.3907 | 0.5980 |
| GSE335962 bone marrow | 0.3759 | 0.3600 | 0.1592 | 0.3434 | 0.3462 | 0.4089 | 0.3815 | -0.1542 | 0.4163 | 0.4002 | 0.3785 |
| GSE349917 brain tumours | 0.2618 | 0.2380 | 0.1294 | 0.3912 | 0.3948 | 0.5205 | 0.2790 | 0.1537 | 0.3716 | 0.2750 | 0.4685 |
| GSE351850 breast atlas | 0.4696 | 0.4569 | 0.2865 | 0.5752 | 0.5670 | 0.6902 | 0.4498 | 0.2593 | 0.4853 | 0.4720 | 0.5432 |
| Zenodo 15789780 kidney | 0.2241 | 0.2125 | 0.1479 | 0.2522 | 0.2526 | 0.3713 | 0.2473 | 0.0256 | 0.3650 | 0.2561 | 0.4404 |
| Zenodo 17508360 diabetic skin | 0.4079 | 0.3928 | 0.1809 | 0.5015 | 0.4885 | 0.5824 | 0.3433 | 0.1751 | 0.4677 | 0.3898 | 0.4267 |

## baseline · cp

Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.

| Predictor | r | H&E shared | H&E residual | H&E partial | Cells shared | Cells residual | Cells partial | Joint shared | Joint residual | Joint partial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.10338 | 0.03507 | 0.06831 | 0.08099 | 0.04910 | 0.05429 | 0.06187 | 0.03784 | 0.06555 | 0.07911 |
| molf | 0.09832 | 0.03355 | 0.06477 | 0.07602 | 0.04697 | 0.05135 | 0.05819 | 0.03622 | 0.06210 | 0.07410 |
| molf_composition | 0.12037 | 0.02559 | 0.09478 | 0.10330 | 0.02579 | 0.09458 | 0.10281 | 0.03044 | 0.08993 | 0.10020 |
| public | 0.14677 | 0.03575 | 0.11102 | 0.12515 | 0.04006 | 0.10671 | 0.12021 | 0.04161 | 0.10516 | 0.12259 |
| fixed | 0.13899 | 0.02989 | 0.10909 | 0.12076 | 0.03266 | 0.10633 | 0.11782 | 0.03557 | 0.10342 | 0.11809 |
| within | 0.27168 | 0.05594 | 0.21573 | 0.24548 | 0.06003 | 0.21164 | 0.24064 | 0.06959 | 0.20209 | 0.23961 |
| hne_density | 0.03789 | 0.03789 | -0.00000 | 0.00000 | 0.05257 | -0.01467 | -0.01753 | 0.03789 | 0.00000 | 0.00000 |
| tissue | -0.00500 | 0.00439 | -0.00939 | -0.01051 | 0.01138 | -0.01638 | -0.01892 | -0.00500 | -0.00000 | 0.00000 |
| cell_count | 0.09347 | 0.02628 | 0.06719 | 0.08653 | 0.09347 | 0.00000 | 0.00000 | 0.02807 | 0.06540 | 0.08781 |
| hne_count | 0.04621 | 0.03151 | 0.01470 | 0.02796 | 0.06162 | -0.01541 | -0.02290 | 0.03108 | 0.01512 | 0.02873 |
| rna_minus_gene | 0.07456 | 0.02082 | 0.05374 | 0.06164 | 0.08073 | -0.00617 | 0.00521 | 0.02301 | 0.05155 | 0.06100 |
| public-molf_5draws | 0.04339 | 0.00068 | 0.04271 | 0.04416 | -0.00904 | 0.05243 | 0.05834 | 0.00377 | 0.03961 | 0.04349 |
| public-molf | 0.04845 | 0.00220 | 0.04625 | 0.04913 | -0.00691 | 0.05536 | 0.06202 | 0.00539 | 0.04306 | 0.04850 |
| hne_density-molf_5draws | -0.06549 | 0.00282 | -0.06831 | -0.08099 | 0.00347 | -0.06896 | -0.07940 | 0.00006 | -0.06555 | -0.07911 |
| cell_count-molf_5draws | -0.00991 | -0.00879 | -0.00112 | 0.00554 | 0.04437 | -0.05429 | -0.06187 | -0.00977 | -0.00014 | 0.00870 |
| within-public | 0.12491 | 0.02020 | 0.10471 | 0.12032 | 0.01997 | 0.10493 | 0.12042 | 0.02798 | 0.09693 | 0.11701 |

Unrestricted. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.03059 | 0.07279 | 0.00766 | 0.06065 | 0.01028 | 0.07072 |
| molf | 0.02918 | 0.06914 | 0.00747 | 0.05730 | 0.00974 | 0.06628 |
| molf_composition | 0.01367 | 0.10670 | 0.00936 | 0.08542 | 0.01020 | 0.09311 |
| public | 0.02121 | 0.12556 | 0.01500 | 0.09603 | 0.01654 | 0.10861 |
| fixed | 0.01722 | 0.12177 | 0.01246 | 0.09663 | 0.01360 | 0.10716 |
| within | 0.03219 | 0.23948 | 0.02489 | 0.19084 | 0.02717 | 0.21830 |
| hne_density | 0.03789 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | -0.00500 | 0.00000 | -0.00939 | 0.00000 | -0.01051 | -0.00000 |
| cell_count | 0.09347 | -0.00000 | 0.06719 | 0.00000 | 0.08653 | -0.00000 |
| hne_count | 0.04621 | -0.00000 | 0.01470 | -0.00000 | 0.02796 | 0.00000 |
| rna_minus_gene | 0.07593 | -0.00137 | 0.05506 | -0.00131 | 0.06338 | -0.00174 |
| public-molf_5draws | -0.00938 | 0.05277 | 0.00733 | 0.03538 | 0.00627 | 0.03789 |
| public-molf | -0.00798 | 0.05642 | 0.00753 | 0.03872 | 0.00680 | 0.04233 |
| hne_density-molf_5draws | 0.00730 | -0.07279 | -0.00766 | -0.06065 | -0.01028 | -0.07072 |
| cell_count-molf_5draws | 0.06288 | -0.07279 | 0.05953 | -0.06065 | 0.07625 | -0.07072 |
| within-public | 0.01098 | 0.11392 | 0.00989 | 0.09481 | 0.01063 | 0.10969 |

Expression and prevalence. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.03555 | 0.06783 | 0.01230 | 0.05602 | 0.01570 | 0.06530 |
| molf | 0.03395 | 0.06437 | 0.01193 | 0.05284 | 0.01493 | 0.06109 |
| molf_composition | 0.02173 | 0.09864 | 0.01634 | 0.07844 | 0.01773 | 0.08558 |
| public | 0.03005 | 0.11672 | 0.02255 | 0.08847 | 0.02491 | 0.10024 |
| fixed | 0.02553 | 0.11346 | 0.01977 | 0.08932 | 0.02150 | 0.09927 |
| within | 0.04553 | 0.22614 | 0.03548 | 0.18025 | 0.03951 | 0.20597 |
| hne_density | 0.03789 | 0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | -0.00500 | -0.00000 | -0.00939 | -0.00000 | -0.01051 | 0.00000 |
| cell_count | 0.09347 | 0.00000 | 0.06719 | -0.00000 | 0.08653 | -0.00000 |
| hne_count | 0.04621 | 0.00000 | 0.01470 | 0.00000 | 0.02796 | -0.00000 |
| rna_minus_gene | 0.07591 | -0.00135 | 0.05504 | -0.00129 | 0.06336 | -0.00172 |
| public-molf_5draws | -0.00550 | 0.04888 | 0.01025 | 0.03246 | 0.00921 | 0.03495 |
| public-molf | -0.00389 | 0.05234 | 0.01062 | 0.03564 | 0.00998 | 0.03915 |
| hne_density-molf_5draws | 0.00234 | -0.06783 | -0.01230 | -0.05602 | -0.01570 | -0.06530 |
| cell_count-molf_5draws | 0.05792 | -0.06783 | 0.05490 | -0.05602 | 0.07083 | -0.06530 |
| within-public | 0.01548 | 0.10943 | 0.01293 | 0.09178 | 0.01460 | 0.10572 |

Expression and spatial variability. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.03899 | 0.06440 | 0.01409 | 0.05422 | 0.01781 | 0.06318 |
| molf | 0.03718 | 0.06114 | 0.01350 | 0.05127 | 0.01678 | 0.05925 |
| molf_composition | 0.02610 | 0.09427 | 0.01846 | 0.07631 | 0.02028 | 0.08302 |
| public | 0.03607 | 0.11070 | 0.02531 | 0.08571 | 0.02839 | 0.09677 |
| fixed | 0.02902 | 0.10997 | 0.02090 | 0.08819 | 0.02297 | 0.09779 |
| within | 0.04894 | 0.22274 | 0.03653 | 0.17920 | 0.04078 | 0.20470 |
| hne_density | 0.03789 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | -0.00500 | -0.00000 | -0.00939 | -0.00000 | -0.01051 | 0.00000 |
| cell_count | 0.09347 | 0.00000 | 0.06719 | -0.00000 | 0.08653 | -0.00000 |
| hne_count | 0.04621 | 0.00000 | 0.01470 | 0.00000 | 0.02796 | -0.00000 |
| rna_minus_gene | 0.07591 | -0.00135 | 0.05504 | -0.00130 | 0.06336 | -0.00172 |
| public-molf_5draws | -0.00292 | 0.04631 | 0.01122 | 0.03149 | 0.01057 | 0.03359 |
| public-molf | -0.00111 | 0.04956 | 0.01182 | 0.03444 | 0.01161 | 0.03752 |
| hne_density-molf_5draws | -0.00109 | -0.06440 | -0.01409 | -0.05422 | -0.01781 | -0.06318 |
| cell_count-molf_5draws | 0.05448 | -0.06440 | 0.05310 | -0.05422 | 0.06872 | -0.06318 |
| within-public | 0.01287 | 0.11203 | 0.01121 | 0.09349 | 0.01239 | 0.10793 |

| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |
|---|---|---:|---:|---:|---:|
| molf_5draws | r | 0.10338 | [0.08305, 0.12444] | 8 | 0.007812 |
| molf_5draws | cells_shared | 0.04910 | [0.03146, 0.06642] | 8 | 0.007812 |
| molf_5draws | cells_residual | 0.05429 | [0.02958, 0.07520] | 7 | 0.015625 |
| molf_5draws | cells_partial | 0.06187 | [0.03209, 0.08611] | 7 | 0.015625 |
| molf_5draws | hne_residual | 0.06831 | [0.04704, 0.08645] | 8 | 0.007812 |
| molf_5draws | hne_partial | 0.08099 | [0.05798, 0.10119] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_prevalence | 0.05602 | [0.03462, 0.07439] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_prevalence | 0.06530 | [0.04055, 0.08700] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_spatial | 0.05422 | [0.03338, 0.07246] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_spatial | 0.06318 | [0.03918, 0.08478] | 8 | 0.007812 |
| molf | r | 0.09832 | [0.07830, 0.11947] | 8 | 0.007812 |
| molf | cells_shared | 0.04697 | [0.02967, 0.06385] | 8 | 0.007812 |
| molf | cells_residual | 0.05135 | [0.02790, 0.07121] | 7 | 0.015625 |
| molf | cells_partial | 0.05819 | [0.03028, 0.08127] | 7 | 0.015625 |
| molf | hne_residual | 0.06477 | [0.04437, 0.08223] | 8 | 0.007812 |
| molf | hne_partial | 0.07602 | [0.05395, 0.09603] | 8 | 0.007812 |
| molf | hne_residual_delta_prevalence | 0.05284 | [0.03249, 0.07043] | 8 | 0.007812 |
| molf | hne_partial_delta_prevalence | 0.06109 | [0.03769, 0.08176] | 8 | 0.007812 |
| molf | hne_residual_delta_spatial | 0.05127 | [0.03154, 0.06860] | 8 | 0.007812 |
| molf | hne_partial_delta_spatial | 0.05925 | [0.03646, 0.07986] | 8 | 0.007812 |
| molf_composition | r | 0.12037 | [0.08226, 0.15589] | 8 | 0.007812 |
| molf_composition | cells_shared | 0.02579 | [0.02036, 0.03125] | 8 | 0.007812 |
| molf_composition | cells_residual | 0.09458 | [0.05706, 0.12901] | 8 | 0.007812 |
| molf_composition | cells_partial | 0.10281 | [0.06157, 0.14003] | 8 | 0.007812 |
| molf_composition | hne_residual | 0.09478 | [0.06004, 0.12746] | 8 | 0.007812 |
| molf_composition | hne_partial | 0.10330 | [0.06632, 0.13786] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_prevalence | 0.07844 | [0.04808, 0.10448] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_prevalence | 0.08558 | [0.05279, 0.11388] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_spatial | 0.07631 | [0.04628, 0.10302] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_spatial | 0.08302 | [0.05086, 0.11181] | 8 | 0.007812 |
| public | r | 0.14677 | [0.10081, 0.19302] | 8 | 0.007812 |
| public | cells_shared | 0.04006 | [0.03336, 0.04658] | 8 | 0.007812 |
| public | cells_residual | 0.10671 | [0.06168, 0.15141] | 8 | 0.007812 |
| public | cells_partial | 0.12021 | [0.07029, 0.16947] | 8 | 0.007812 |
| public | hne_residual | 0.11102 | [0.06991, 0.15310] | 8 | 0.007812 |
| public | hne_partial | 0.12515 | [0.07961, 0.17150] | 8 | 0.007812 |
| public | hne_residual_delta_prevalence | 0.08847 | [0.05492, 0.12034] | 8 | 0.007812 |
| public | hne_partial_delta_prevalence | 0.10024 | [0.06246, 0.13639] | 8 | 0.007812 |
| public | hne_residual_delta_spatial | 0.08571 | [0.05157, 0.11856] | 8 | 0.007812 |
| public | hne_partial_delta_spatial | 0.09677 | [0.05884, 0.13345] | 8 | 0.007812 |
| public-molf_5draws | r | 0.04339 | [0.00025, 0.08339] | 6 | 0.109375 |
| public-molf_5draws | cells_shared | -0.00904 | [-0.02756, 0.00717] | 3 | 0.398438 |
| public-molf_5draws | cells_residual | 0.05243 | [0.02159, 0.08645] | 7 | 0.015625 |
| public-molf_5draws | cells_partial | 0.05834 | [0.02493, 0.09439] | 7 | 0.015625 |
| public-molf_5draws | hne_residual | 0.04271 | [0.01055, 0.07599] | 7 | 0.046875 |
| public-molf_5draws | hne_partial | 0.04416 | [0.00794, 0.07963] | 7 | 0.070312 |
| public-molf_5draws | hne_residual_delta_prevalence | 0.03246 | [0.00922, 0.05184] | 7 | 0.039062 |
| public-molf_5draws | hne_partial_delta_prevalence | 0.03495 | [0.00848, 0.05680] | 7 | 0.046875 |
| public-molf_5draws | hne_residual_delta_spatial | 0.03149 | [0.00906, 0.04990] | 7 | 0.046875 |
| public-molf_5draws | hne_partial_delta_spatial | 0.03359 | [0.00874, 0.05373] | 7 | 0.046875 |
| public-molf | r | 0.04845 | [0.00495, 0.08895] | 6 | 0.093750 |
| public-molf | cells_shared | -0.00691 | [-0.02495, 0.00877] | 5 | 0.507812 |
| public-molf | cells_residual | 0.05536 | [0.02413, 0.08968] | 7 | 0.015625 |
| public-molf | cells_partial | 0.06202 | [0.02804, 0.09867] | 7 | 0.015625 |
| public-molf | hne_residual | 0.04625 | [0.01322, 0.07948] | 7 | 0.046875 |
| public-molf | hne_partial | 0.04913 | [0.01199, 0.08478] | 7 | 0.054688 |
| public-molf | hne_residual_delta_prevalence | 0.03564 | [0.01218, 0.05552] | 7 | 0.031250 |
| public-molf | hne_partial_delta_prevalence | 0.03915 | [0.01272, 0.06172] | 7 | 0.039062 |
| public-molf | hne_residual_delta_spatial | 0.03444 | [0.01192, 0.05338] | 7 | 0.031250 |
| public-molf | hne_partial_delta_spatial | 0.03752 | [0.01273, 0.05844] | 7 | 0.031250 |
| hne_density-molf_5draws | r | -0.06549 | [-0.09086, -0.03886] | 0 | 0.007812 |
| hne_density-molf_5draws | cells_shared | 0.00347 | [-0.00943, 0.01529] | 4 | 0.632812 |
| hne_density-molf_5draws | cells_residual | -0.06896 | [-0.08939, -0.04487] | 0 | 0.007812 |
| hne_density-molf_5draws | cells_partial | -0.07940 | [-0.10425, -0.05158] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual | -0.06831 | [-0.08645, -0.04704] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial | -0.08099 | [-0.10119, -0.05798] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_prevalence | -0.05602 | [-0.07439, -0.03462] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_prevalence | -0.06530 | [-0.08700, -0.04055] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_spatial | -0.05422 | [-0.07246, -0.03338] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_spatial | -0.06318 | [-0.08478, -0.03918] | 0 | 0.007812 |
| cell_count-molf_5draws | r | -0.00991 | [-0.05403, 0.03435] | 4 | 0.687500 |
| cell_count-molf_5draws | cells_shared | 0.04437 | [0.01176, 0.08015] | 6 | 0.046875 |
| cell_count-molf_5draws | cells_residual | -0.05429 | [-0.07520, -0.02958] | 1 | 0.015625 |
| cell_count-molf_5draws | cells_partial | -0.06187 | [-0.08611, -0.03209] | 1 | 0.015625 |
| cell_count-molf_5draws | hne_residual | -0.00112 | [-0.04147, 0.04010] | 4 | 0.960938 |
| cell_count-molf_5draws | hne_partial | 0.00554 | [-0.04144, 0.05353] | 4 | 0.835938 |
| cell_count-molf_5draws | hne_residual_delta_prevalence | -0.05602 | [-0.07439, -0.03462] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_prevalence | -0.06530 | [-0.08700, -0.04055] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual_delta_spatial | -0.05422 | [-0.07246, -0.03338] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_spatial | -0.06318 | [-0.08478, -0.03918] | 0 | 0.007812 |
| within-public | r | 0.12491 | [0.07295, 0.17447] | 8 | 0.007812 |
| within-public | cells_shared | 0.01997 | [0.00879, 0.03117] | 7 | 0.023438 |
| within-public | cells_residual | 0.10493 | [0.06160, 0.14587] | 8 | 0.007812 |
| within-public | cells_partial | 0.12042 | [0.07012, 0.16905] | 8 | 0.007812 |
| within-public | hne_residual | 0.10471 | [0.06469, 0.14168] | 8 | 0.007812 |
| within-public | hne_partial | 0.12032 | [0.07226, 0.16636] | 8 | 0.007812 |
| within-public | hne_residual_delta_prevalence | 0.09178 | [0.05192, 0.13049] | 8 | 0.007812 |
| within-public | hne_partial_delta_prevalence | 0.10572 | [0.05826, 0.15244] | 8 | 0.007812 |
| within-public | hne_residual_delta_spatial | 0.09349 | [0.05331, 0.13278] | 8 | 0.007812 |
| within-public | hne_partial_delta_spatial | 0.10793 | [0.06001, 0.15532] | 8 | 0.007812 |

| Study | molf_5draws | molf | molf_composition | public | fixed | within | hne_density | tissue | cell_count | hne_count | rna_minus_gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.0916 | 0.0835 | 0.0986 | 0.1408 | 0.1443 | 0.3513 | -0.0147 | -0.0120 | -0.0050 | -0.0533 | -0.0227 |
| GSE311609 lung and breast | 0.0815 | 0.0766 | 0.1203 | 0.1620 | 0.1520 | 0.2839 | -0.0004 | -0.0069 | 0.0143 | 0.0092 | 0.0179 |
| GSE312932 systemic sclerosis skin | 0.0732 | 0.0702 | 0.0512 | 0.0925 | 0.0811 | 0.0955 | 0.0524 | -0.0049 | 0.1164 | 0.0632 | 0.1283 |
| GSE335962 bone marrow | 0.0621 | 0.0595 | 0.0349 | 0.0582 | 0.0558 | 0.0918 | 0.0576 | -0.0625 | 0.1055 | 0.0860 | 0.1201 |
| GSE349917 brain tumours | 0.1021 | 0.0929 | 0.1547 | 0.2100 | 0.2086 | 0.4400 | 0.0023 | -0.0091 | 0.0684 | 0.0232 | 0.0247 |
| GSE351850 breast atlas | 0.1501 | 0.1460 | 0.1760 | 0.1935 | 0.1750 | 0.3492 | 0.0383 | 0.0159 | 0.0684 | 0.0475 | 0.0828 |
| Zenodo 15789780 kidney | 0.1374 | 0.1320 | 0.1319 | 0.0618 | 0.0387 | 0.1655 | 0.0950 | 0.0237 | 0.2299 | 0.1068 | 0.2368 |
| Zenodo 17508360 diabetic skin | 0.1290 | 0.1259 | 0.1954 | 0.2555 | 0.2564 | 0.3963 | 0.0726 | 0.0157 | 0.1499 | 0.0871 | 0.0085 |

## t90 · raw

Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.

| Predictor | r | H&E shared | H&E residual | H&E partial | Cells shared | Cells residual | Cells partial | Joint shared | Joint residual | Joint partial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.32710 | 0.17952 | 0.14758 | 0.18947 | 0.17713 | 0.14997 | 0.20644 | 0.18651 | 0.14059 | 0.18429 |
| molf | 0.30783 | 0.16990 | 0.13792 | 0.17566 | 0.16749 | 0.14034 | 0.19187 | 0.17661 | 0.13121 | 0.17037 |
| molf_composition | 0.14840 | 0.03939 | 0.10901 | 0.12905 | 0.03804 | 0.11035 | 0.13547 | 0.04343 | 0.10497 | 0.12706 |
| public | 0.41143 | 0.20929 | 0.20214 | 0.28508 | 0.24612 | 0.16530 | 0.25283 | 0.21766 | 0.19377 | 0.28057 |
| fixed | 0.40985 | 0.20978 | 0.20007 | 0.28187 | 0.24113 | 0.16872 | 0.25502 | 0.21757 | 0.19228 | 0.27768 |
| within | 0.51953 | 0.22808 | 0.29146 | 0.40530 | 0.25761 | 0.26193 | 0.38309 | 0.24249 | 0.27704 | 0.39856 |
| hne_density | 0.34842 | 0.34842 | -0.00000 | 0.00000 | 0.27295 | 0.07546 | 0.13564 | 0.34842 | 0.00000 | 0.00000 |
| tissue | -0.00094 | 0.00537 | -0.00631 | -0.00366 | 0.01451 | -0.01545 | -0.01802 | -0.00094 | -0.00000 | 0.00000 |
| cell_count | 0.41765 | 0.24907 | 0.16859 | 0.25861 | 0.41765 | -0.00000 | 0.00000 | 0.25716 | 0.16050 | 0.25417 |
| hne_count | 0.33853 | 0.28716 | 0.05138 | 0.11081 | 0.30859 | 0.02994 | 0.06781 | 0.28643 | 0.05211 | 0.11379 |
| rna_minus_gene | 0.47018 | 0.20687 | 0.26330 | 0.36489 | 0.33722 | 0.13296 | 0.23856 | 0.21833 | 0.25184 | 0.35988 |
| public-molf_5draws | 0.08433 | 0.02977 | 0.05456 | 0.09561 | 0.06900 | 0.01534 | 0.04639 | 0.03115 | 0.05318 | 0.09628 |
| public-molf | 0.10360 | 0.03939 | 0.06422 | 0.10942 | 0.07864 | 0.02496 | 0.06095 | 0.04105 | 0.06255 | 0.11019 |
| hne_density-molf_5draws | 0.02132 | 0.16890 | -0.14758 | -0.18947 | 0.09583 | -0.07451 | -0.07081 | 0.16191 | -0.14059 | -0.18429 |
| cell_count-molf_5draws | 0.09056 | 0.06955 | 0.02101 | 0.06914 | 0.24053 | -0.14997 | -0.20644 | 0.07065 | 0.01990 | 0.06988 |
| within-public | 0.10811 | 0.01879 | 0.08932 | 0.12022 | 0.01148 | 0.09662 | 0.13026 | 0.02484 | 0.08327 | 0.11799 |

Unrestricted. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.24061 | 0.08649 | 0.07935 | 0.06823 | 0.10483 | 0.08464 |
| molf | 0.22537 | 0.08245 | 0.07349 | 0.06444 | 0.09612 | 0.07954 |
| molf_composition | 0.04287 | 0.10553 | 0.02610 | 0.08291 | 0.03145 | 0.09760 |
| public | 0.31534 | 0.09609 | 0.12212 | 0.08002 | 0.17893 | 0.10614 |
| fixed | 0.30902 | 0.10083 | 0.11709 | 0.08298 | 0.17184 | 0.11002 |
| within | 0.33214 | 0.18740 | 0.13992 | 0.15154 | 0.20673 | 0.19857 |
| hne_density | 0.34842 | -0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.00094 | 0.00000 | -0.00631 | 0.00000 | -0.00366 | 0.00000 |
| cell_count | 0.41765 | -0.00000 | 0.16859 | 0.00000 | 0.25861 | 0.00000 |
| hne_count | 0.33853 | -0.00000 | 0.05138 | -0.00000 | 0.11081 | 0.00000 |
| rna_minus_gene | 0.47121 | -0.00104 | 0.26429 | -0.00099 | 0.36627 | -0.00139 |
| public-molf_5draws | 0.07473 | 0.00960 | 0.04277 | 0.01179 | 0.07411 | 0.02150 |
| public-molf | 0.08997 | 0.01363 | 0.04863 | 0.01558 | 0.08281 | 0.02661 |
| hne_density-molf_5draws | 0.10781 | -0.08649 | -0.07935 | -0.06823 | -0.10483 | -0.08464 |
| cell_count-molf_5draws | 0.17705 | -0.08649 | 0.08924 | -0.06823 | 0.15379 | -0.08464 |
| within-public | 0.01680 | 0.09131 | 0.01780 | 0.07153 | 0.02780 | 0.09242 |

Expression and prevalence. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.25165 | 0.07545 | 0.08677 | 0.06081 | 0.11417 | 0.07529 |
| molf | 0.23624 | 0.07159 | 0.08068 | 0.05724 | 0.10513 | 0.07053 |
| molf_composition | 0.05630 | 0.09209 | 0.03599 | 0.07302 | 0.04346 | 0.08559 |
| public | 0.33001 | 0.08142 | 0.13495 | 0.06718 | 0.19703 | 0.08805 |
| fixed | 0.32535 | 0.08450 | 0.13055 | 0.06952 | 0.19111 | 0.09075 |
| within | 0.35669 | 0.16285 | 0.15838 | 0.13308 | 0.23262 | 0.17267 |
| hne_density | 0.34842 | -0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.00094 | 0.00000 | -0.00631 | -0.00000 | -0.00366 | 0.00000 |
| cell_count | 0.41765 | 0.00000 | 0.16859 | -0.00000 | 0.25861 | -0.00000 |
| hne_count | 0.33853 | -0.00000 | 0.05138 | -0.00000 | 0.11081 | 0.00000 |
| rna_minus_gene | 0.47119 | -0.00101 | 0.26427 | -0.00097 | 0.36624 | -0.00136 |
| public-molf_5draws | 0.07836 | 0.00597 | 0.04819 | 0.00637 | 0.08286 | 0.01275 |
| public-molf | 0.09377 | 0.00983 | 0.05427 | 0.00994 | 0.09191 | 0.01751 |
| hne_density-molf_5draws | 0.09677 | -0.07545 | -0.08677 | -0.06081 | -0.11417 | -0.07529 |
| cell_count-molf_5draws | 0.16601 | -0.07545 | 0.08182 | -0.06081 | 0.14444 | -0.07529 |
| within-public | 0.02668 | 0.08143 | 0.02342 | 0.06590 | 0.03559 | 0.08463 |

Expression and spatial variability. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.25516 | 0.07193 | 0.08907 | 0.05851 | 0.11711 | 0.07236 |
| molf | 0.23946 | 0.06836 | 0.08272 | 0.05520 | 0.10773 | 0.06793 |
| molf_composition | 0.06183 | 0.08657 | 0.03875 | 0.07026 | 0.04714 | 0.08191 |
| public | 0.33328 | 0.07815 | 0.13696 | 0.06518 | 0.20017 | 0.08491 |
| fixed | 0.32849 | 0.08136 | 0.13229 | 0.06778 | 0.19394 | 0.08792 |
| within | 0.35819 | 0.16135 | 0.15882 | 0.13264 | 0.23363 | 0.17167 |
| hne_density | 0.34842 | 0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.00094 | 0.00000 | -0.00631 | -0.00000 | -0.00366 | 0.00000 |
| cell_count | 0.41765 | 0.00000 | 0.16859 | 0.00000 | 0.25861 | -0.00000 |
| hne_count | 0.33853 | -0.00000 | 0.05138 | 0.00000 | 0.11081 | -0.00000 |
| rna_minus_gene | 0.47119 | -0.00102 | 0.26428 | -0.00097 | 0.36625 | -0.00136 |
| public-molf_5draws | 0.07812 | 0.00621 | 0.04789 | 0.00666 | 0.08306 | 0.01255 |
| public-molf | 0.09382 | 0.00978 | 0.05423 | 0.00998 | 0.09244 | 0.01698 |
| hne_density-molf_5draws | 0.09325 | -0.07193 | -0.08907 | -0.05851 | -0.11711 | -0.07236 |
| cell_count-molf_5draws | 0.16249 | -0.07193 | 0.07952 | -0.05851 | 0.14151 | -0.07236 |
| within-public | 0.02491 | 0.08320 | 0.02186 | 0.06746 | 0.03346 | 0.08676 |

| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |
|---|---|---:|---:|---:|---:|
| molf_5draws | r | 0.32710 | [0.25833, 0.39615] | 8 | 0.007812 |
| molf_5draws | cells_shared | 0.17713 | [0.13073, 0.22489] | 8 | 0.007812 |
| molf_5draws | cells_residual | 0.14997 | [0.11801, 0.18302] | 8 | 0.007812 |
| molf_5draws | cells_partial | 0.20644 | [0.15588, 0.25877] | 8 | 0.007812 |
| molf_5draws | hne_residual | 0.14758 | [0.11184, 0.18147] | 8 | 0.007812 |
| molf_5draws | hne_partial | 0.18947 | [0.14547, 0.23363] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_prevalence | 0.06081 | [0.03781, 0.08166] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_prevalence | 0.07529 | [0.04702, 0.10087] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_spatial | 0.05851 | [0.03685, 0.07866] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_spatial | 0.07236 | [0.04594, 0.09786] | 8 | 0.007812 |
| molf | r | 0.30783 | [0.24003, 0.37486] | 8 | 0.007812 |
| molf | cells_shared | 0.16749 | [0.12242, 0.21367] | 8 | 0.007812 |
| molf | cells_residual | 0.14034 | [0.10809, 0.17349] | 8 | 0.007812 |
| molf | cells_partial | 0.19187 | [0.14304, 0.24241] | 8 | 0.007812 |
| molf | hne_residual | 0.13792 | [0.10149, 0.17249] | 8 | 0.007812 |
| molf | hne_partial | 0.17566 | [0.13121, 0.22049] | 8 | 0.007812 |
| molf | hne_residual_delta_prevalence | 0.05724 | [0.03544, 0.07744] | 8 | 0.007812 |
| molf | hne_partial_delta_prevalence | 0.07053 | [0.04406, 0.09549] | 8 | 0.007812 |
| molf | hne_residual_delta_spatial | 0.05520 | [0.03458, 0.07468] | 8 | 0.007812 |
| molf | hne_partial_delta_spatial | 0.06793 | [0.04324, 0.09252] | 8 | 0.007812 |
| molf_composition | r | 0.14840 | [0.10371, 0.20015] | 8 | 0.007812 |
| molf_composition | cells_shared | 0.03804 | [0.01591, 0.06535] | 7 | 0.015625 |
| molf_composition | cells_residual | 0.11035 | [0.06743, 0.16063] | 8 | 0.007812 |
| molf_composition | cells_partial | 0.13547 | [0.08721, 0.19476] | 8 | 0.007812 |
| molf_composition | hne_residual | 0.10901 | [0.07037, 0.14875] | 8 | 0.007812 |
| molf_composition | hne_partial | 0.12905 | [0.08716, 0.17543] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_prevalence | 0.07302 | [0.04287, 0.09957] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_prevalence | 0.08559 | [0.05183, 0.11600] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_spatial | 0.07026 | [0.04163, 0.09709] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_spatial | 0.08191 | [0.04993, 0.11190] | 8 | 0.007812 |
| public | r | 0.41143 | [0.32581, 0.49491] | 8 | 0.007812 |
| public | cells_shared | 0.24612 | [0.19710, 0.30741] | 8 | 0.007812 |
| public | cells_residual | 0.16530 | [0.11519, 0.21143] | 8 | 0.007812 |
| public | cells_partial | 0.25283 | [0.17198, 0.32500] | 8 | 0.007812 |
| public | hne_residual | 0.20214 | [0.14174, 0.25718] | 8 | 0.007812 |
| public | hne_partial | 0.28508 | [0.19955, 0.36029] | 8 | 0.007812 |
| public | hne_residual_delta_prevalence | 0.06718 | [0.03924, 0.09514] | 8 | 0.007812 |
| public | hne_partial_delta_prevalence | 0.08805 | [0.05238, 0.12412] | 8 | 0.007812 |
| public | hne_residual_delta_spatial | 0.06518 | [0.03661, 0.09613] | 8 | 0.007812 |
| public | hne_partial_delta_spatial | 0.08491 | [0.04867, 0.12445] | 8 | 0.007812 |
| public-molf_5draws | r | 0.08433 | [0.02595, 0.13148] | 7 | 0.023438 |
| public-molf_5draws | cells_shared | 0.06900 | [0.02482, 0.10796] | 7 | 0.031250 |
| public-molf_5draws | cells_residual | 0.01534 | [-0.01481, 0.04456] | 5 | 0.367188 |
| public-molf_5draws | cells_partial | 0.04639 | [-0.00103, 0.08801] | 6 | 0.109375 |
| public-molf_5draws | hne_residual | 0.05456 | [0.01988, 0.08815] | 7 | 0.031250 |
| public-molf_5draws | hne_partial | 0.09561 | [0.04652, 0.14506] | 7 | 0.015625 |
| public-molf_5draws | hne_residual_delta_prevalence | 0.00637 | [-0.01528, 0.02467] | 5 | 0.585938 |
| public-molf_5draws | hne_partial_delta_prevalence | 0.01275 | [-0.01410, 0.03514] | 6 | 0.390625 |
| public-molf_5draws | hne_residual_delta_spatial | 0.00666 | [-0.01462, 0.02503] | 5 | 0.570312 |
| public-molf_5draws | hne_partial_delta_spatial | 0.01255 | [-0.01325, 0.03448] | 6 | 0.375000 |
| public-molf | r | 0.10360 | [0.04917, 0.14889] | 7 | 0.023438 |
| public-molf | cells_shared | 0.07864 | [0.03612, 0.11731] | 7 | 0.015625 |
| public-molf | cells_residual | 0.02496 | [-0.00383, 0.05312] | 5 | 0.156250 |
| public-molf | cells_partial | 0.06095 | [0.01655, 0.10007] | 6 | 0.046875 |
| public-molf | hne_residual | 0.06422 | [0.02933, 0.09718] | 7 | 0.015625 |
| public-molf | hne_partial | 0.10942 | [0.06047, 0.15890] | 8 | 0.007812 |
| public-molf | hne_residual_delta_prevalence | 0.00994 | [-0.01206, 0.02869] | 5 | 0.414062 |
| public-molf | hne_partial_delta_prevalence | 0.01751 | [-0.00914, 0.04033] | 6 | 0.250000 |
| public-molf | hne_residual_delta_spatial | 0.00998 | [-0.01142, 0.02883] | 5 | 0.437500 |
| public-molf | hne_partial_delta_spatial | 0.01698 | [-0.00892, 0.03946] | 6 | 0.234375 |
| hne_density-molf_5draws | r | 0.02132 | [-0.01685, 0.06916] | 4 | 0.492188 |
| hne_density-molf_5draws | cells_shared | 0.09583 | [0.06331, 0.13172] | 8 | 0.007812 |
| hne_density-molf_5draws | cells_residual | -0.07451 | [-0.11097, -0.03727] | 1 | 0.015625 |
| hne_density-molf_5draws | cells_partial | -0.07081 | [-0.11978, -0.02209] | 2 | 0.046875 |
| hne_density-molf_5draws | hne_residual | -0.14758 | [-0.18147, -0.11184] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial | -0.18947 | [-0.23363, -0.14547] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_prevalence | -0.06081 | [-0.08166, -0.03781] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_prevalence | -0.07529 | [-0.10087, -0.04702] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_spatial | -0.05851 | [-0.07866, -0.03685] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_spatial | -0.07236 | [-0.09786, -0.04594] | 0 | 0.007812 |
| cell_count-molf_5draws | r | 0.09056 | [0.04788, 0.13270] | 7 | 0.015625 |
| cell_count-molf_5draws | cells_shared | 0.24053 | [0.20453, 0.27423] | 8 | 0.007812 |
| cell_count-molf_5draws | cells_residual | -0.14997 | [-0.18302, -0.11801] | 0 | 0.007812 |
| cell_count-molf_5draws | cells_partial | -0.20644 | [-0.25877, -0.15588] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual | 0.02101 | [-0.03172, 0.07184] | 4 | 0.484375 |
| cell_count-molf_5draws | hne_partial | 0.06914 | [0.00865, 0.12659] | 7 | 0.070312 |
| cell_count-molf_5draws | hne_residual_delta_prevalence | -0.06081 | [-0.08166, -0.03781] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_prevalence | -0.07529 | [-0.10087, -0.04702] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual_delta_spatial | -0.05851 | [-0.07866, -0.03685] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_spatial | -0.07236 | [-0.09786, -0.04594] | 0 | 0.007812 |
| within-public | r | 0.10811 | [0.07637, 0.13912] | 8 | 0.007812 |
| within-public | cells_shared | 0.01148 | [-0.01483, 0.04322] | 3 | 0.523438 |
| within-public | cells_residual | 0.09662 | [0.05856, 0.13186] | 8 | 0.007812 |
| within-public | cells_partial | 0.13026 | [0.08758, 0.17107] | 8 | 0.007812 |
| within-public | hne_residual | 0.08932 | [0.05719, 0.12182] | 8 | 0.007812 |
| within-public | hne_partial | 0.12022 | [0.08455, 0.15577] | 8 | 0.007812 |
| within-public | hne_residual_delta_prevalence | 0.06590 | [0.04034, 0.09100] | 8 | 0.007812 |
| within-public | hne_partial_delta_prevalence | 0.08463 | [0.05462, 0.11332] | 8 | 0.007812 |
| within-public | hne_residual_delta_spatial | 0.06746 | [0.04241, 0.09162] | 8 | 0.007812 |
| within-public | hne_partial_delta_spatial | 0.08676 | [0.05699, 0.11468] | 8 | 0.007812 |

| Study | molf_5draws | molf | molf_composition | public | fixed | within | hne_density | tissue | cell_count | hne_count | rna_minus_gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.1864 | 0.1728 | 0.0399 | 0.2793 | 0.2817 | 0.4650 | 0.3527 | 0.0848 | 0.3807 | 0.3060 | 0.4418 |
| GSE311609 lung and breast | 0.2518 | 0.2388 | 0.1270 | 0.4407 | 0.4431 | 0.5222 | 0.2507 | 0.0071 | 0.3863 | 0.2767 | 0.5548 |
| GSE312932 systemic sclerosis skin | 0.4744 | 0.4496 | 0.0957 | 0.6078 | 0.6033 | 0.6290 | 0.5287 | -0.0216 | 0.5902 | 0.4234 | 0.6079 |
| GSE335962 bone marrow | 0.3890 | 0.3549 | 0.1520 | 0.3086 | 0.3137 | 0.4120 | 0.4173 | -0.1837 | 0.4241 | 0.4027 | 0.3554 |
| GSE349917 brain tumours | 0.2521 | 0.2281 | 0.1288 | 0.3625 | 0.3667 | 0.5049 | 0.2388 | 0.0537 | 0.3394 | 0.2345 | 0.4476 |
| GSE351850 breast atlas | 0.4310 | 0.4184 | 0.3018 | 0.5421 | 0.5334 | 0.6741 | 0.4132 | 0.0545 | 0.4206 | 0.4235 | 0.5232 |
| Zenodo 15789780 kidney | 0.2363 | 0.2188 | 0.1606 | 0.2548 | 0.2531 | 0.3765 | 0.2505 | -0.0807 | 0.3625 | 0.2629 | 0.4346 |
| Zenodo 17508360 diabetic skin | 0.3957 | 0.3812 | 0.1814 | 0.4956 | 0.4839 | 0.5726 | 0.3355 | 0.0785 | 0.4374 | 0.3785 | 0.3961 |

## t90 · cp

Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.

| Predictor | r | H&E shared | H&E residual | H&E partial | Cells shared | Cells residual | Cells partial | Joint shared | Joint residual | Joint partial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.11230 | 0.03978 | 0.07253 | 0.08562 | 0.05161 | 0.06070 | 0.06981 | 0.04279 | 0.06952 | 0.08389 |
| molf | 0.10581 | 0.03767 | 0.06814 | 0.07970 | 0.04870 | 0.05711 | 0.06537 | 0.04062 | 0.06520 | 0.07789 |
| molf_composition | 0.12365 | 0.02782 | 0.09583 | 0.10495 | 0.02823 | 0.09542 | 0.10444 | 0.03111 | 0.09254 | 0.10338 |
| public | 0.14920 | 0.03911 | 0.11008 | 0.12516 | 0.04228 | 0.10692 | 0.12173 | 0.04323 | 0.10596 | 0.12315 |
| fixed | 0.14241 | 0.03415 | 0.10826 | 0.12094 | 0.03577 | 0.10664 | 0.11931 | 0.03778 | 0.10463 | 0.11924 |
| within | 0.27749 | 0.06194 | 0.21556 | 0.24775 | 0.06429 | 0.21320 | 0.24461 | 0.07129 | 0.20620 | 0.24371 |
| hne_density | 0.04544 | 0.04544 | -0.00000 | 0.00000 | 0.05618 | -0.01073 | -0.01297 | 0.04544 | -0.00000 | 0.00000 |
| tissue | -0.01952 | -0.00421 | -0.01531 | -0.01571 | -0.00611 | -0.01340 | -0.01394 | -0.01952 | -0.00000 | 0.00000 |
| cell_count | 0.10108 | 0.03199 | 0.06909 | 0.08993 | 0.10108 | -0.00000 | 0.00000 | 0.03522 | 0.06586 | 0.08837 |
| hne_count | 0.05292 | 0.03742 | 0.01550 | 0.03045 | 0.06643 | -0.01351 | -0.01941 | 0.03673 | 0.01619 | 0.03095 |
| rna_minus_gene | 0.07601 | 0.02701 | 0.04900 | 0.05768 | 0.08478 | -0.00877 | -0.00065 | 0.03033 | 0.04568 | 0.05628 |
| public-molf_5draws | 0.03689 | -0.00067 | 0.03756 | 0.03955 | -0.00933 | 0.04622 | 0.05191 | 0.00045 | 0.03645 | 0.03926 |
| public-molf | 0.04339 | 0.00144 | 0.04194 | 0.04547 | -0.00643 | 0.04981 | 0.05636 | 0.00262 | 0.04077 | 0.04525 |
| hne_density-molf_5draws | -0.06686 | 0.00567 | -0.07253 | -0.08562 | 0.00457 | -0.07143 | -0.08278 | 0.00266 | -0.06952 | -0.08389 |
| cell_count-molf_5draws | -0.01122 | -0.00779 | -0.00343 | 0.00431 | 0.04948 | -0.06070 | -0.06981 | -0.00756 | -0.00366 | 0.00448 |
| within-public | 0.12830 | 0.02282 | 0.10547 | 0.12259 | 0.02201 | 0.10628 | 0.12288 | 0.02806 | 0.10024 | 0.12056 |

Unrestricted. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.03683 | 0.07547 | 0.01018 | 0.06235 | 0.01333 | 0.07229 |
| molf | 0.03406 | 0.07175 | 0.00921 | 0.05893 | 0.01176 | 0.06794 |
| molf_composition | 0.01548 | 0.10817 | 0.01016 | 0.08566 | 0.01108 | 0.09387 |
| public | 0.02310 | 0.12610 | 0.01489 | 0.09519 | 0.01651 | 0.10865 |
| fixed | 0.01927 | 0.12314 | 0.01244 | 0.09582 | 0.01364 | 0.10730 |
| within | 0.03509 | 0.24240 | 0.02585 | 0.18970 | 0.02841 | 0.21934 |
| hne_density | 0.04544 | -0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.01952 | 0.00000 | -0.01531 | 0.00000 | -0.01571 | -0.00000 |
| cell_count | 0.10108 | -0.00000 | 0.06909 | 0.00000 | 0.08993 | 0.00000 |
| hne_count | 0.05292 | 0.00000 | 0.01550 | 0.00000 | 0.03045 | 0.00000 |
| rna_minus_gene | 0.07750 | -0.00149 | 0.05042 | -0.00143 | 0.05958 | -0.00190 |
| public-molf_5draws | -0.01373 | 0.05062 | 0.00471 | 0.03285 | 0.00318 | 0.03636 |
| public-molf | -0.01096 | 0.05435 | 0.00569 | 0.03626 | 0.00475 | 0.04072 |
| hne_density-molf_5draws | 0.00862 | -0.07547 | -0.01018 | -0.06235 | -0.01333 | -0.07229 |
| cell_count-molf_5draws | 0.06425 | -0.07547 | 0.05892 | -0.06235 | 0.07660 | -0.07229 |
| within-public | 0.01199 | 0.11630 | 0.01096 | 0.09451 | 0.01191 | 0.11068 |

Expression and prevalence. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.04207 | 0.07023 | 0.01495 | 0.05758 | 0.01882 | 0.06679 |
| molf | 0.03913 | 0.06669 | 0.01386 | 0.05428 | 0.01709 | 0.06260 |
| molf_composition | 0.02329 | 0.10036 | 0.01698 | 0.07885 | 0.01837 | 0.08658 |
| public | 0.03202 | 0.11718 | 0.02274 | 0.08734 | 0.02522 | 0.09994 |
| fixed | 0.02764 | 0.11477 | 0.01986 | 0.08840 | 0.02169 | 0.09926 |
| within | 0.04872 | 0.22877 | 0.03600 | 0.17956 | 0.04029 | 0.20746 |
| hne_density | 0.04544 | -0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.01952 | 0.00000 | -0.01531 | -0.00000 | -0.01571 | -0.00000 |
| cell_count | 0.10108 | 0.00000 | 0.06909 | -0.00000 | 0.08993 | -0.00000 |
| hne_count | 0.05292 | 0.00000 | 0.01550 | -0.00000 | 0.03045 | -0.00000 |
| rna_minus_gene | 0.07748 | -0.00147 | 0.05041 | -0.00141 | 0.05956 | -0.00188 |
| public-molf_5draws | -0.01005 | 0.04694 | 0.00779 | 0.02977 | 0.00640 | 0.03315 |
| public-molf | -0.00710 | 0.05049 | 0.00888 | 0.03307 | 0.00813 | 0.03734 |
| hne_density-molf_5draws | 0.00337 | -0.07023 | -0.01495 | -0.05758 | -0.01882 | -0.06679 |
| cell_count-molf_5draws | 0.05901 | -0.07023 | 0.05414 | -0.05758 | 0.07110 | -0.06679 |
| within-public | 0.01670 | 0.11160 | 0.01325 | 0.09222 | 0.01507 | 0.10752 |

Expression and spatial variability. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.04591 | 0.06639 | 0.01719 | 0.05534 | 0.02143 | 0.06419 |
| molf | 0.04270 | 0.06311 | 0.01580 | 0.05234 | 0.01934 | 0.06035 |
| molf_composition | 0.02833 | 0.09532 | 0.01966 | 0.07616 | 0.02158 | 0.08336 |
| public | 0.03813 | 0.11107 | 0.02535 | 0.08474 | 0.02858 | 0.09658 |
| fixed | 0.03116 | 0.11125 | 0.02079 | 0.08747 | 0.02297 | 0.09797 |
| within | 0.05223 | 0.22526 | 0.03737 | 0.17819 | 0.04191 | 0.20584 |
| hne_density | 0.04544 | 0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.01952 | 0.00000 | -0.01531 | 0.00000 | -0.01571 | 0.00000 |
| cell_count | 0.10108 | -0.00000 | 0.06909 | -0.00000 | 0.08993 | 0.00000 |
| hne_count | 0.05292 | 0.00000 | 0.01550 | 0.00000 | 0.03045 | -0.00000 |
| rna_minus_gene | 0.07748 | -0.00147 | 0.05041 | -0.00141 | 0.05956 | -0.00188 |
| public-molf_5draws | -0.00779 | 0.04468 | 0.00816 | 0.02940 | 0.00715 | 0.03239 |
| public-molf | -0.00458 | 0.04796 | 0.00955 | 0.03239 | 0.00924 | 0.03623 |
| hne_density-molf_5draws | -0.00047 | -0.06639 | -0.01719 | -0.05534 | -0.02143 | -0.06419 |
| cell_count-molf_5draws | 0.05517 | -0.06639 | 0.05190 | -0.05534 | 0.06849 | -0.06419 |
| within-public | 0.01411 | 0.11419 | 0.01202 | 0.09345 | 0.01333 | 0.10926 |

| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |
|---|---|---:|---:|---:|---:|
| molf_5draws | r | 0.11230 | [0.09222, 0.13376] | 8 | 0.007812 |
| molf_5draws | cells_shared | 0.05161 | [0.03205, 0.07181] | 8 | 0.007812 |
| molf_5draws | cells_residual | 0.06070 | [0.03626, 0.08260] | 7 | 0.015625 |
| molf_5draws | cells_partial | 0.06981 | [0.04259, 0.09379] | 8 | 0.007812 |
| molf_5draws | hne_residual | 0.07253 | [0.04855, 0.09369] | 8 | 0.007812 |
| molf_5draws | hne_partial | 0.08562 | [0.06008, 0.10910] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_prevalence | 0.05758 | [0.03376, 0.07833] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_prevalence | 0.06679 | [0.03930, 0.09091] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_spatial | 0.05534 | [0.03266, 0.07496] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_spatial | 0.06419 | [0.03817, 0.08767] | 8 | 0.007812 |
| molf | r | 0.10581 | [0.08604, 0.12754] | 8 | 0.007812 |
| molf | cells_shared | 0.04870 | [0.03021, 0.06747] | 8 | 0.007812 |
| molf | cells_residual | 0.05711 | [0.03413, 0.07788] | 7 | 0.015625 |
| molf | cells_partial | 0.06537 | [0.03958, 0.08830] | 7 | 0.015625 |
| molf | hne_residual | 0.06814 | [0.04532, 0.08856] | 8 | 0.007812 |
| molf | hne_partial | 0.07970 | [0.05558, 0.10245] | 8 | 0.007812 |
| molf | hne_residual_delta_prevalence | 0.05428 | [0.03175, 0.07410] | 8 | 0.007812 |
| molf | hne_partial_delta_prevalence | 0.06260 | [0.03684, 0.08559] | 8 | 0.007812 |
| molf | hne_residual_delta_spatial | 0.05234 | [0.03088, 0.07114] | 8 | 0.007812 |
| molf | hne_partial_delta_spatial | 0.06035 | [0.03584, 0.08263] | 8 | 0.007812 |
| molf_composition | r | 0.12365 | [0.08266, 0.16116] | 8 | 0.007812 |
| molf_composition | cells_shared | 0.02823 | [0.02212, 0.03414] | 8 | 0.007812 |
| molf_composition | cells_residual | 0.09542 | [0.05515, 0.13213] | 7 | 0.015625 |
| molf_composition | cells_partial | 0.10444 | [0.06050, 0.14445] | 7 | 0.015625 |
| molf_composition | hne_residual | 0.09583 | [0.05758, 0.13094] | 8 | 0.007812 |
| molf_composition | hne_partial | 0.10495 | [0.06418, 0.14237] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_prevalence | 0.07885 | [0.04600, 0.10735] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_prevalence | 0.08658 | [0.05062, 0.11795] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_spatial | 0.07616 | [0.04399, 0.10479] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_spatial | 0.08336 | [0.04862, 0.11444] | 8 | 0.007812 |
| public | r | 0.14920 | [0.10052, 0.19868] | 8 | 0.007812 |
| public | cells_shared | 0.04228 | [0.03379, 0.05052] | 8 | 0.007812 |
| public | cells_residual | 0.10692 | [0.06046, 0.15315] | 8 | 0.007812 |
| public | cells_partial | 0.12173 | [0.07030, 0.17355] | 8 | 0.007812 |
| public | hne_residual | 0.11008 | [0.06707, 0.15436] | 8 | 0.007812 |
| public | hne_partial | 0.12516 | [0.07734, 0.17534] | 8 | 0.007812 |
| public | hne_residual_delta_prevalence | 0.08734 | [0.05127, 0.12144] | 8 | 0.007812 |
| public | hne_partial_delta_prevalence | 0.09994 | [0.05909, 0.13897] | 8 | 0.007812 |
| public | hne_residual_delta_spatial | 0.08474 | [0.04845, 0.12060] | 8 | 0.007812 |
| public | hne_partial_delta_spatial | 0.09658 | [0.05552, 0.13718] | 8 | 0.007812 |
| public-molf_5draws | r | 0.03689 | [-0.01486, 0.08438] | 6 | 0.195312 |
| public-molf_5draws | cells_shared | -0.00933 | [-0.03122, 0.00959] | 4 | 0.437500 |
| public-molf_5draws | cells_residual | 0.04622 | [0.01160, 0.08462] | 7 | 0.046875 |
| public-molf_5draws | cells_partial | 0.05191 | [0.01368, 0.09322] | 7 | 0.046875 |
| public-molf_5draws | hne_residual | 0.03756 | [0.00101, 0.07542] | 7 | 0.093750 |
| public-molf_5draws | hne_partial | 0.03955 | [-0.00105, 0.08034] | 6 | 0.125000 |
| public-molf_5draws | hne_residual_delta_prevalence | 0.02977 | [0.00444, 0.05094] | 7 | 0.054688 |
| public-molf_5draws | hne_partial_delta_prevalence | 0.03315 | [0.00468, 0.05678] | 7 | 0.054688 |
| public-molf_5draws | hne_residual_delta_spatial | 0.02940 | [0.00409, 0.05048] | 7 | 0.054688 |
| public-molf_5draws | hne_partial_delta_spatial | 0.03239 | [0.00450, 0.05537] | 7 | 0.054688 |
| public-molf | r | 0.04339 | [-0.00780, 0.09086] | 6 | 0.156250 |
| public-molf | cells_shared | -0.00643 | [-0.02671, 0.01122] | 5 | 0.554688 |
| public-molf | cells_residual | 0.04981 | [0.01458, 0.08840] | 7 | 0.039062 |
| public-molf | cells_partial | 0.05636 | [0.01711, 0.09840] | 7 | 0.031250 |
| public-molf | hne_residual | 0.04194 | [0.00502, 0.08015] | 7 | 0.070312 |
| public-molf | hne_partial | 0.04547 | [0.00445, 0.08634] | 7 | 0.070312 |
| public-molf | hne_residual_delta_prevalence | 0.03307 | [0.00720, 0.05486] | 7 | 0.046875 |
| public-molf | hne_partial_delta_prevalence | 0.03734 | [0.00845, 0.06193] | 7 | 0.046875 |
| public-molf | hne_residual_delta_spatial | 0.03239 | [0.00679, 0.05419] | 7 | 0.046875 |
| public-molf | hne_partial_delta_spatial | 0.03623 | [0.00784, 0.06024] | 7 | 0.046875 |
| hne_density-molf_5draws | r | -0.06686 | [-0.09540, -0.03517] | 1 | 0.015625 |
| hne_density-molf_5draws | cells_shared | 0.00457 | [-0.00789, 0.01721] | 4 | 0.531250 |
| hne_density-molf_5draws | cells_residual | -0.07143 | [-0.09643, -0.04319] | 0 | 0.007812 |
| hne_density-molf_5draws | cells_partial | -0.08278 | [-0.11267, -0.04962] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual | -0.07253 | [-0.09369, -0.04855] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial | -0.08562 | [-0.10910, -0.06008] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_prevalence | -0.05758 | [-0.07833, -0.03376] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_prevalence | -0.06679 | [-0.09091, -0.03930] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_spatial | -0.05534 | [-0.07496, -0.03266] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_spatial | -0.06419 | [-0.08767, -0.03817] | 0 | 0.007812 |
| cell_count-molf_5draws | r | -0.01122 | [-0.05723, 0.03465] | 4 | 0.656250 |
| cell_count-molf_5draws | cells_shared | 0.04948 | [0.01540, 0.08638] | 6 | 0.046875 |
| cell_count-molf_5draws | cells_residual | -0.06070 | [-0.08260, -0.03626] | 1 | 0.015625 |
| cell_count-molf_5draws | cells_partial | -0.06981 | [-0.09379, -0.04259] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual | -0.00343 | [-0.04614, 0.03932] | 4 | 0.859375 |
| cell_count-molf_5draws | hne_partial | 0.00431 | [-0.04443, 0.05331] | 4 | 0.890625 |
| cell_count-molf_5draws | hne_residual_delta_prevalence | -0.05758 | [-0.07833, -0.03376] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_prevalence | -0.06679 | [-0.09091, -0.03930] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual_delta_spatial | -0.05534 | [-0.07496, -0.03266] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_spatial | -0.06419 | [-0.08767, -0.03817] | 0 | 0.007812 |
| within-public | r | 0.12830 | [0.07517, 0.17885] | 8 | 0.007812 |
| within-public | cells_shared | 0.02201 | [0.00972, 0.03454] | 7 | 0.023438 |
| within-public | cells_residual | 0.10628 | [0.06152, 0.14770] | 8 | 0.007812 |
| within-public | cells_partial | 0.12288 | [0.07113, 0.17152] | 8 | 0.007812 |
| within-public | hne_residual | 0.10547 | [0.06548, 0.14240] | 8 | 0.007812 |
| within-public | hne_partial | 0.12259 | [0.07367, 0.16943] | 8 | 0.007812 |
| within-public | hne_residual_delta_prevalence | 0.09222 | [0.05078, 0.13031] | 8 | 0.007812 |
| within-public | hne_partial_delta_prevalence | 0.10752 | [0.05868, 0.15496] | 8 | 0.007812 |
| within-public | hne_residual_delta_spatial | 0.09345 | [0.05253, 0.13176] | 8 | 0.007812 |
| within-public | hne_partial_delta_spatial | 0.10926 | [0.06011, 0.15692] | 8 | 0.007812 |

| Study | molf_5draws | molf | molf_composition | public | fixed | within | hne_density | tissue | cell_count | hne_count | rna_minus_gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.0933 | 0.0841 | 0.0976 | 0.1404 | 0.1478 | 0.3513 | 0.0012 | -0.0345 | -0.0003 | -0.0509 | -0.0178 |
| GSE311609 lung and breast | 0.0815 | 0.0763 | 0.1243 | 0.1622 | 0.1546 | 0.2834 | -0.0032 | -0.0111 | 0.0050 | 0.0022 | 0.0107 |
| GSE312932 systemic sclerosis skin | 0.0731 | 0.0702 | 0.0436 | 0.0894 | 0.0784 | 0.0952 | 0.0643 | -0.0031 | 0.1223 | 0.0773 | 0.1338 |
| GSE335962 bone marrow | 0.0995 | 0.0920 | 0.0374 | 0.0582 | 0.0572 | 0.0908 | 0.1075 | -0.0712 | 0.1556 | 0.1276 | 0.1583 |
| GSE349917 brain tumours | 0.1088 | 0.0978 | 0.1526 | 0.2070 | 0.2060 | 0.4408 | -0.0021 | -0.0205 | 0.0771 | 0.0235 | 0.0280 |
| GSE351850 breast atlas | 0.1591 | 0.1544 | 0.1842 | 0.2031 | 0.1848 | 0.3806 | 0.0352 | -0.0046 | 0.0607 | 0.0439 | 0.0742 |
| Zenodo 15789780 kidney | 0.1566 | 0.1492 | 0.1488 | 0.0616 | 0.0394 | 0.1662 | 0.0967 | -0.0255 | 0.2307 | 0.1114 | 0.2351 |
| Zenodo 17508360 diabetic skin | 0.1264 | 0.1226 | 0.2008 | 0.2717 | 0.2712 | 0.4118 | 0.0639 | 0.0143 | 0.1576 | 0.0884 | -0.0142 |

## t95 · raw

Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.

| Predictor | r | H&E shared | H&E residual | H&E partial | Cells shared | Cells residual | Cells partial | Joint shared | Joint residual | Joint partial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.32765 | 0.18392 | 0.14373 | 0.18673 | 0.17674 | 0.15091 | 0.20940 | 0.19046 | 0.13719 | 0.18253 |
| molf | 0.30907 | 0.17482 | 0.13425 | 0.17139 | 0.16758 | 0.14149 | 0.19424 | 0.18109 | 0.12798 | 0.16712 |
| molf_composition | 0.14865 | 0.04095 | 0.10770 | 0.12683 | 0.03782 | 0.11083 | 0.13622 | 0.04499 | 0.10367 | 0.12513 |
| public | 0.40079 | 0.20984 | 0.19096 | 0.27125 | 0.23753 | 0.16326 | 0.24810 | 0.21713 | 0.18366 | 0.26747 |
| fixed | 0.39948 | 0.21024 | 0.18923 | 0.26820 | 0.23270 | 0.16678 | 0.25047 | 0.21726 | 0.18222 | 0.26454 |
| within | 0.51110 | 0.23333 | 0.27777 | 0.38827 | 0.25141 | 0.25969 | 0.37959 | 0.24534 | 0.26576 | 0.38288 |
| hne_density | 0.35024 | 0.35024 | -0.00000 | 0.00000 | 0.27186 | 0.07838 | 0.14248 | 0.35024 | -0.00000 | 0.00000 |
| tissue | -0.01328 | 0.00263 | -0.01591 | -0.01579 | 0.00646 | -0.01975 | -0.02249 | -0.01328 | -0.00000 | 0.00000 |
| cell_count | 0.40925 | 0.25679 | 0.15246 | 0.23846 | 0.40925 | -0.00000 | 0.00000 | 0.26391 | 0.14534 | 0.23472 |
| hne_count | 0.33463 | 0.29042 | 0.04421 | 0.09524 | 0.30489 | 0.02973 | 0.06637 | 0.29021 | 0.04442 | 0.09720 |
| rna_minus_gene | 0.46311 | 0.21423 | 0.24888 | 0.35049 | 0.32875 | 0.13436 | 0.23732 | 0.22426 | 0.23884 | 0.34621 |
| public-molf_5draws | 0.07314 | 0.02592 | 0.04722 | 0.08452 | 0.06080 | 0.01235 | 0.03871 | 0.02667 | 0.04647 | 0.08494 |
| public-molf | 0.09173 | 0.03502 | 0.05671 | 0.09985 | 0.06995 | 0.02177 | 0.05386 | 0.03604 | 0.05569 | 0.10035 |
| hne_density-molf_5draws | 0.02259 | 0.16632 | -0.14373 | -0.18673 | 0.09512 | -0.07253 | -0.06692 | 0.15978 | -0.13719 | -0.18253 |
| cell_count-molf_5draws | 0.08160 | 0.07287 | 0.00873 | 0.05173 | 0.23252 | -0.15091 | -0.20940 | 0.07345 | 0.00815 | 0.05219 |
| within-public | 0.11031 | 0.02350 | 0.08681 | 0.11702 | 0.01388 | 0.09643 | 0.13149 | 0.02821 | 0.08210 | 0.11540 |

Unrestricted. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.24114 | 0.08651 | 0.07597 | 0.06776 | 0.10154 | 0.08519 |
| molf | 0.22654 | 0.08252 | 0.07034 | 0.06391 | 0.09146 | 0.07993 |
| molf_composition | 0.04301 | 0.10565 | 0.02545 | 0.08225 | 0.02956 | 0.09726 |
| public | 0.30550 | 0.09529 | 0.11214 | 0.07881 | 0.16621 | 0.10504 |
| fixed | 0.29966 | 0.09981 | 0.10776 | 0.08147 | 0.15967 | 0.10853 |
| within | 0.32512 | 0.18599 | 0.12892 | 0.14885 | 0.19170 | 0.19657 |
| hne_density | 0.35024 | 0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.01328 | 0.00000 | -0.01591 | -0.00000 | -0.01579 | 0.00000 |
| cell_count | 0.40925 | 0.00000 | 0.15246 | -0.00000 | 0.23846 | 0.00000 |
| hne_count | 0.33463 | -0.00000 | 0.04421 | 0.00000 | 0.09524 | 0.00000 |
| rna_minus_gene | 0.46419 | -0.00108 | 0.24991 | -0.00103 | 0.35194 | -0.00145 |
| public-molf_5draws | 0.06436 | 0.00878 | 0.03617 | 0.01105 | 0.06467 | 0.01985 |
| public-molf | 0.07895 | 0.01277 | 0.04180 | 0.01491 | 0.07475 | 0.02510 |
| hne_density-molf_5draws | 0.10910 | -0.08651 | -0.07597 | -0.06776 | -0.10154 | -0.08519 |
| cell_count-molf_5draws | 0.16811 | -0.08651 | 0.07649 | -0.06776 | 0.13692 | -0.08519 |
| within-public | 0.01962 | 0.09069 | 0.01678 | 0.07003 | 0.02549 | 0.09153 |

Expression and prevalence. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.25237 | 0.07528 | 0.08320 | 0.06053 | 0.11078 | 0.07595 |
| molf | 0.23757 | 0.07150 | 0.07731 | 0.05694 | 0.10030 | 0.07109 |
| molf_composition | 0.05653 | 0.09213 | 0.03501 | 0.07269 | 0.04105 | 0.08578 |
| public | 0.32016 | 0.08063 | 0.12479 | 0.06617 | 0.18412 | 0.08712 |
| fixed | 0.31595 | 0.08353 | 0.12095 | 0.06828 | 0.17859 | 0.08961 |
| within | 0.34991 | 0.16119 | 0.14690 | 0.13086 | 0.21709 | 0.17118 |
| hne_density | 0.35024 | 0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.01328 | 0.00000 | -0.01591 | 0.00000 | -0.01579 | -0.00000 |
| cell_count | 0.40925 | 0.00000 | 0.15246 | 0.00000 | 0.23846 | 0.00000 |
| hne_count | 0.33463 | 0.00000 | 0.04421 | -0.00000 | 0.09524 | -0.00000 |
| rna_minus_gene | 0.46416 | -0.00105 | 0.24989 | -0.00100 | 0.35191 | -0.00142 |
| public-molf_5draws | 0.06779 | 0.00535 | 0.04159 | 0.00563 | 0.07335 | 0.01118 |
| public-molf | 0.08259 | 0.00914 | 0.04748 | 0.00923 | 0.08382 | 0.01603 |
| hne_density-molf_5draws | 0.09787 | -0.07528 | -0.08320 | -0.06053 | -0.11078 | -0.07595 |
| cell_count-molf_5draws | 0.15688 | -0.07528 | 0.06926 | -0.06053 | 0.12768 | -0.07595 |
| within-public | 0.02975 | 0.08056 | 0.02212 | 0.06470 | 0.03296 | 0.08406 |

Expression and spatial variability. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.25588 | 0.07177 | 0.08565 | 0.05809 | 0.11402 | 0.07270 |
| molf | 0.24077 | 0.06829 | 0.07950 | 0.05475 | 0.10322 | 0.06818 |
| molf_composition | 0.06218 | 0.08647 | 0.03798 | 0.06972 | 0.04499 | 0.08183 |
| public | 0.32346 | 0.07733 | 0.12703 | 0.06393 | 0.18762 | 0.08362 |
| fixed | 0.31914 | 0.08034 | 0.12291 | 0.06632 | 0.18177 | 0.08642 |
| within | 0.35127 | 0.15983 | 0.14755 | 0.13022 | 0.21824 | 0.17002 |
| hne_density | 0.35024 | 0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.01328 | 0.00000 | -0.01591 | -0.00000 | -0.01579 | -0.00000 |
| cell_count | 0.40925 | 0.00000 | 0.15246 | 0.00000 | 0.23846 | 0.00000 |
| hne_count | 0.33463 | -0.00000 | 0.04421 | -0.00000 | 0.09524 | -0.00000 |
| rna_minus_gene | 0.46417 | -0.00106 | 0.24989 | -0.00101 | 0.35191 | -0.00142 |
| public-molf_5draws | 0.06758 | 0.00556 | 0.04138 | 0.00584 | 0.07360 | 0.01092 |
| public-molf | 0.08269 | 0.00903 | 0.04753 | 0.00918 | 0.08441 | 0.01545 |
| hne_density-molf_5draws | 0.09436 | -0.07177 | -0.08565 | -0.05809 | -0.11402 | -0.07270 |
| cell_count-molf_5draws | 0.15337 | -0.07177 | 0.06682 | -0.05809 | 0.12443 | -0.07270 |
| within-public | 0.02781 | 0.08250 | 0.02052 | 0.06629 | 0.03062 | 0.08640 |

| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |
|---|---|---:|---:|---:|---:|
| molf_5draws | r | 0.32765 | [0.26113, 0.39332] | 8 | 0.007812 |
| molf_5draws | cells_shared | 0.17674 | [0.13317, 0.21960] | 8 | 0.007812 |
| molf_5draws | cells_residual | 0.15091 | [0.11896, 0.18282] | 8 | 0.007812 |
| molf_5draws | cells_partial | 0.20940 | [0.16109, 0.26064] | 8 | 0.007812 |
| molf_5draws | hne_residual | 0.14373 | [0.10040, 0.18125] | 8 | 0.007812 |
| molf_5draws | hne_partial | 0.18673 | [0.13439, 0.23332] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_prevalence | 0.06053 | [0.03748, 0.08184] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_prevalence | 0.07595 | [0.04742, 0.10226] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_spatial | 0.05809 | [0.03621, 0.07855] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_spatial | 0.07270 | [0.04577, 0.09861] | 8 | 0.007812 |
| molf | r | 0.30907 | [0.24371, 0.37416] | 8 | 0.007812 |
| molf | cells_shared | 0.16758 | [0.12548, 0.20958] | 8 | 0.007812 |
| molf | cells_residual | 0.14149 | [0.10902, 0.17423] | 8 | 0.007812 |
| molf | cells_partial | 0.19424 | [0.14651, 0.24408] | 8 | 0.007812 |
| molf | hne_residual | 0.13425 | [0.08936, 0.17279] | 8 | 0.007812 |
| molf | hne_partial | 0.17139 | [0.11466, 0.22081] | 8 | 0.007812 |
| molf | hne_residual_delta_prevalence | 0.05694 | [0.03480, 0.07776] | 8 | 0.007812 |
| molf | hne_partial_delta_prevalence | 0.07109 | [0.04382, 0.09677] | 8 | 0.007812 |
| molf | hne_residual_delta_spatial | 0.05475 | [0.03390, 0.07459] | 8 | 0.007812 |
| molf | hne_partial_delta_spatial | 0.06818 | [0.04254, 0.09331] | 8 | 0.007812 |
| molf_composition | r | 0.14865 | [0.10281, 0.20162] | 8 | 0.007812 |
| molf_composition | cells_shared | 0.03782 | [0.01707, 0.06122] | 7 | 0.015625 |
| molf_composition | cells_residual | 0.11083 | [0.06747, 0.16106] | 8 | 0.007812 |
| molf_composition | cells_partial | 0.13622 | [0.08696, 0.19571] | 8 | 0.007812 |
| molf_composition | hne_residual | 0.10770 | [0.06473, 0.15001] | 8 | 0.007812 |
| molf_composition | hne_partial | 0.12683 | [0.07837, 0.17610] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_prevalence | 0.07269 | [0.04224, 0.09993] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_prevalence | 0.08578 | [0.05144, 0.11665] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_spatial | 0.06972 | [0.04069, 0.09686] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_spatial | 0.08183 | [0.04949, 0.11248] | 8 | 0.007812 |
| public | r | 0.40079 | [0.31036, 0.48960] | 8 | 0.007812 |
| public | cells_shared | 0.23753 | [0.18456, 0.30232] | 8 | 0.007812 |
| public | cells_residual | 0.16326 | [0.10859, 0.21246] | 8 | 0.007812 |
| public | cells_partial | 0.24810 | [0.16138, 0.32537] | 8 | 0.007812 |
| public | hne_residual | 0.19096 | [0.12316, 0.25186] | 8 | 0.007812 |
| public | hne_partial | 0.27125 | [0.17508, 0.35445] | 8 | 0.007812 |
| public | hne_residual_delta_prevalence | 0.06617 | [0.03771, 0.09498] | 8 | 0.007812 |
| public | hne_partial_delta_prevalence | 0.08712 | [0.05053, 0.12461] | 8 | 0.007812 |
| public | hne_residual_delta_spatial | 0.06393 | [0.03450, 0.09565] | 8 | 0.007812 |
| public | hne_partial_delta_spatial | 0.08362 | [0.04619, 0.12444] | 8 | 0.007812 |
| public-molf_5draws | r | 0.07314 | [0.00826, 0.12585] | 6 | 0.093750 |
| public-molf_5draws | cells_shared | 0.06080 | [0.01462, 0.09990] | 7 | 0.046875 |
| public-molf_5draws | cells_residual | 0.01235 | [-0.02467, 0.04645] | 5 | 0.562500 |
| public-molf_5draws | cells_partial | 0.03871 | [-0.01983, 0.08863] | 6 | 0.218750 |
| public-molf_5draws | hne_residual | 0.04722 | [0.00672, 0.08396] | 6 | 0.078125 |
| public-molf_5draws | hne_partial | 0.08452 | [0.02596, 0.14063] | 6 | 0.046875 |
| public-molf_5draws | hne_residual_delta_prevalence | 0.00563 | [-0.01730, 0.02454] | 5 | 0.664062 |
| public-molf_5draws | hne_partial_delta_prevalence | 0.01118 | [-0.01722, 0.03468] | 6 | 0.460938 |
| public-molf_5draws | hne_residual_delta_spatial | 0.00584 | [-0.01641, 0.02517] | 5 | 0.609375 |
| public-molf_5draws | hne_partial_delta_spatial | 0.01092 | [-0.01679, 0.03452] | 6 | 0.468750 |
| public-molf | r | 0.09173 | [0.02984, 0.14348] | 6 | 0.031250 |
| public-molf | cells_shared | 0.06995 | [0.02459, 0.11001] | 7 | 0.031250 |
| public-molf | cells_residual | 0.02177 | [-0.01458, 0.05473] | 5 | 0.281250 |
| public-molf | cells_partial | 0.05386 | [-0.00126, 0.10086] | 6 | 0.101562 |
| public-molf | hne_residual | 0.05671 | [0.01635, 0.09274] | 7 | 0.046875 |
| public-molf | hne_partial | 0.09985 | [0.04151, 0.15428] | 7 | 0.023438 |
| public-molf | hne_residual_delta_prevalence | 0.00923 | [-0.01405, 0.02879] | 5 | 0.460938 |
| public-molf | hne_partial_delta_prevalence | 0.01603 | [-0.01260, 0.04045] | 6 | 0.304688 |
| public-molf | hne_residual_delta_spatial | 0.00918 | [-0.01332, 0.02911] | 5 | 0.468750 |
| public-molf | hne_partial_delta_spatial | 0.01545 | [-0.01270, 0.03988] | 6 | 0.304688 |
| hne_density-molf_5draws | r | 0.02259 | [-0.02240, 0.07873] | 3 | 0.531250 |
| hne_density-molf_5draws | cells_shared | 0.09512 | [0.06325, 0.13349] | 8 | 0.007812 |
| hne_density-molf_5draws | cells_residual | -0.07253 | [-0.11127, -0.03098] | 1 | 0.023438 |
| hne_density-molf_5draws | cells_partial | -0.06692 | [-0.12059, -0.01049] | 2 | 0.070312 |
| hne_density-molf_5draws | hne_residual | -0.14373 | [-0.18125, -0.10040] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial | -0.18673 | [-0.23332, -0.13439] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_prevalence | -0.06053 | [-0.08184, -0.03748] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_prevalence | -0.07595 | [-0.10226, -0.04742] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_spatial | -0.05809 | [-0.07855, -0.03621] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_spatial | -0.07270 | [-0.09861, -0.04577] | 0 | 0.007812 |
| cell_count-molf_5draws | r | 0.08160 | [0.03957, 0.12615] | 7 | 0.015625 |
| cell_count-molf_5draws | cells_shared | 0.23252 | [0.19552, 0.26719] | 8 | 0.007812 |
| cell_count-molf_5draws | cells_residual | -0.15091 | [-0.18282, -0.11896] | 0 | 0.007812 |
| cell_count-molf_5draws | cells_partial | -0.20940 | [-0.26064, -0.16109] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual | 0.00873 | [-0.03971, 0.05615] | 4 | 0.773438 |
| cell_count-molf_5draws | hne_partial | 0.05173 | [-0.00571, 0.10881] | 7 | 0.140625 |
| cell_count-molf_5draws | hne_residual_delta_prevalence | -0.06053 | [-0.08184, -0.03748] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_prevalence | -0.07595 | [-0.10226, -0.04742] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual_delta_spatial | -0.05809 | [-0.07855, -0.03621] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_spatial | -0.07270 | [-0.09861, -0.04577] | 0 | 0.007812 |
| within-public | r | 0.11031 | [0.07783, 0.14289] | 8 | 0.007812 |
| within-public | cells_shared | 0.01388 | [-0.01371, 0.04563] | 4 | 0.445312 |
| within-public | cells_residual | 0.09643 | [0.06010, 0.13079] | 8 | 0.007812 |
| within-public | cells_partial | 0.13149 | [0.08847, 0.17376] | 8 | 0.007812 |
| within-public | hne_residual | 0.08681 | [0.05415, 0.11992] | 8 | 0.007812 |
| within-public | hne_partial | 0.11702 | [0.07873, 0.15572] | 8 | 0.007812 |
| within-public | hne_residual_delta_prevalence | 0.06470 | [0.03901, 0.09048] | 8 | 0.007812 |
| within-public | hne_partial_delta_prevalence | 0.08406 | [0.05356, 0.11304] | 8 | 0.007812 |
| within-public | hne_residual_delta_spatial | 0.06629 | [0.04096, 0.09084] | 8 | 0.007812 |
| within-public | hne_partial_delta_spatial | 0.08640 | [0.05644, 0.11443] | 8 | 0.007812 |

| Study | molf_5draws | molf | molf_composition | public | fixed | within | hne_density | tissue | cell_count | hne_count | rna_minus_gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.1742 | 0.1626 | 0.0371 | 0.2637 | 0.2667 | 0.4583 | 0.3634 | 0.0728 | 0.3782 | 0.3048 | 0.4431 |
| GSE311609 lung and breast | 0.2581 | 0.2406 | 0.1286 | 0.4370 | 0.4382 | 0.5221 | 0.2400 | 0.0118 | 0.3729 | 0.2662 | 0.5508 |
| GSE312932 systemic sclerosis skin | 0.4848 | 0.4609 | 0.0978 | 0.6105 | 0.6078 | 0.6346 | 0.5495 | -0.0381 | 0.5904 | 0.4416 | 0.6102 |
| GSE335962 bone marrow | 0.3491 | 0.3168 | 0.1359 | 0.2443 | 0.2513 | 0.3513 | 0.4052 | -0.1512 | 0.3726 | 0.3460 | 0.2987 |
| GSE349917 brain tumours | 0.2472 | 0.2236 | 0.1275 | 0.3506 | 0.3548 | 0.4947 | 0.2235 | 0.0357 | 0.3265 | 0.2242 | 0.4414 |
| GSE351850 breast atlas | 0.4262 | 0.4136 | 0.3022 | 0.5363 | 0.5277 | 0.6728 | 0.4060 | -0.0025 | 0.4128 | 0.4193 | 0.5187 |
| Zenodo 15789780 kidney | 0.2881 | 0.2752 | 0.1816 | 0.2660 | 0.2629 | 0.3810 | 0.2801 | -0.1100 | 0.3863 | 0.2928 | 0.4493 |
| Zenodo 17508360 diabetic skin | 0.3935 | 0.3793 | 0.1784 | 0.4978 | 0.4865 | 0.5740 | 0.3342 | 0.0751 | 0.4343 | 0.3820 | 0.3927 |

## t95 · cp

Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.

| Predictor | r | H&E shared | H&E residual | H&E partial | Cells shared | Cells residual | Cells partial | Joint shared | Joint residual | Joint partial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.11860 | 0.04553 | 0.07307 | 0.08755 | 0.05600 | 0.06260 | 0.07387 | 0.04874 | 0.06986 | 0.08604 |
| molf | 0.11181 | 0.04364 | 0.06817 | 0.08091 | 0.05329 | 0.05853 | 0.06871 | 0.04667 | 0.06514 | 0.07944 |
| molf_composition | 0.12556 | 0.02966 | 0.09590 | 0.10550 | 0.02909 | 0.09647 | 0.10658 | 0.03315 | 0.09241 | 0.10386 |
| public | 0.14780 | 0.04058 | 0.10721 | 0.12253 | 0.04221 | 0.10559 | 0.12096 | 0.04433 | 0.10347 | 0.12073 |
| fixed | 0.14165 | 0.03578 | 0.10587 | 0.11876 | 0.03607 | 0.10557 | 0.11871 | 0.03900 | 0.10264 | 0.11731 |
| within | 0.27594 | 0.06452 | 0.21142 | 0.24437 | 0.06457 | 0.21137 | 0.24394 | 0.07282 | 0.20312 | 0.24091 |
| hne_density | 0.05362 | 0.05362 | -0.00000 | 0.00000 | 0.06197 | -0.00835 | -0.00953 | 0.05362 | -0.00000 | 0.00000 |
| tissue | -0.02438 | -0.00631 | -0.01808 | -0.01873 | -0.01020 | -0.01418 | -0.01461 | -0.02438 | -0.00000 | 0.00000 |
| cell_count | 0.10801 | 0.03979 | 0.06822 | 0.09129 | 0.10801 | -0.00000 | 0.00000 | 0.04300 | 0.06500 | 0.08968 |
| hne_count | 0.05994 | 0.04487 | 0.01507 | 0.03107 | 0.07236 | -0.01242 | -0.01755 | 0.04450 | 0.01545 | 0.03150 |
| rna_minus_gene | 0.08002 | 0.03365 | 0.04636 | 0.05631 | 0.08965 | -0.00964 | -0.00289 | 0.03731 | 0.04271 | 0.05442 |
| public-molf_5draws | 0.02920 | -0.00494 | 0.03414 | 0.03498 | -0.01379 | 0.04298 | 0.04709 | -0.00441 | 0.03361 | 0.03468 |
| public-molf | 0.03599 | -0.00306 | 0.03904 | 0.04162 | -0.01108 | 0.04706 | 0.05225 | -0.00234 | 0.03833 | 0.04129 |
| hne_density-molf_5draws | -0.06498 | 0.00810 | -0.07307 | -0.08755 | 0.00597 | -0.07095 | -0.08340 | 0.00488 | -0.06986 | -0.08604 |
| cell_count-molf_5draws | -0.01059 | -0.00574 | -0.00485 | 0.00374 | 0.05201 | -0.06260 | -0.07387 | -0.00574 | -0.00486 | 0.00363 |
| within-public | 0.12814 | 0.02394 | 0.10421 | 0.12185 | 0.02236 | 0.10578 | 0.12298 | 0.02849 | 0.09965 | 0.12019 |

Unrestricted. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.04335 | 0.07524 | 0.01102 | 0.06205 | 0.01478 | 0.07277 |
| molf | 0.04021 | 0.07160 | 0.00952 | 0.05865 | 0.01245 | 0.06846 |
| molf_composition | 0.01737 | 0.10819 | 0.01053 | 0.08537 | 0.01131 | 0.09419 |
| public | 0.02362 | 0.12418 | 0.01404 | 0.09317 | 0.01559 | 0.10694 |
| fixed | 0.02021 | 0.12144 | 0.01204 | 0.09383 | 0.01318 | 0.10558 |
| within | 0.03503 | 0.24091 | 0.02422 | 0.18720 | 0.02663 | 0.21774 |
| hne_density | 0.05362 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | -0.02438 | -0.00000 | -0.01808 | 0.00000 | -0.01873 | 0.00000 |
| cell_count | 0.10801 | 0.00000 | 0.06822 | -0.00000 | 0.09129 | -0.00000 |
| hne_count | 0.05994 | -0.00000 | 0.01507 | 0.00000 | 0.03107 | -0.00000 |
| rna_minus_gene | 0.08154 | -0.00152 | 0.04782 | -0.00145 | 0.05826 | -0.00195 |
| public-molf_5draws | -0.01974 | 0.04894 | 0.00302 | 0.03112 | 0.00081 | 0.03417 |
| public-molf | -0.01659 | 0.05258 | 0.00452 | 0.03453 | 0.00314 | 0.03848 |
| hne_density-molf_5draws | 0.01027 | -0.07524 | -0.01102 | -0.06205 | -0.01478 | -0.07277 |
| cell_count-molf_5draws | 0.06465 | -0.07524 | 0.05720 | -0.06205 | 0.07651 | -0.07277 |
| within-public | 0.01141 | 0.11673 | 0.01018 | 0.09403 | 0.01104 | 0.11080 |

Expression and prevalence. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.04874 | 0.06986 | 0.01581 | 0.05726 | 0.02034 | 0.06721 |
| molf | 0.04538 | 0.06643 | 0.01415 | 0.05401 | 0.01784 | 0.06307 |
| molf_composition | 0.02539 | 0.10017 | 0.01746 | 0.07844 | 0.01883 | 0.08667 |
| public | 0.03281 | 0.11499 | 0.02216 | 0.08505 | 0.02461 | 0.09792 |
| fixed | 0.02883 | 0.11282 | 0.01968 | 0.08619 | 0.02147 | 0.09729 |
| within | 0.04878 | 0.22716 | 0.03429 | 0.17713 | 0.03850 | 0.20587 |
| hne_density | 0.05362 | 0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.02438 | -0.00000 | -0.01808 | 0.00000 | -0.01873 | -0.00000 |
| cell_count | 0.10801 | -0.00000 | 0.06822 | 0.00000 | 0.09129 | 0.00000 |
| hne_count | 0.05994 | -0.00000 | 0.01507 | -0.00000 | 0.03107 | -0.00000 |
| rna_minus_gene | 0.08152 | -0.00150 | 0.04780 | -0.00144 | 0.05824 | -0.00193 |
| public-molf_5draws | -0.01593 | 0.04513 | 0.00635 | 0.02779 | 0.00427 | 0.03071 |
| public-molf | -0.01257 | 0.04855 | 0.00801 | 0.03104 | 0.00677 | 0.03485 |
| hne_density-molf_5draws | 0.00488 | -0.06986 | -0.01581 | -0.05726 | -0.02034 | -0.06721 |
| cell_count-molf_5draws | 0.05927 | -0.06986 | 0.05241 | -0.05726 | 0.07095 | -0.06721 |
| within-public | 0.01597 | 0.11217 | 0.01213 | 0.09208 | 0.01389 | 0.10795 |

Expression and spatial variability. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.05255 | 0.06605 | 0.01814 | 0.05493 | 0.02311 | 0.06444 |
| molf | 0.04885 | 0.06296 | 0.01613 | 0.05203 | 0.02019 | 0.06072 |
| molf_composition | 0.03036 | 0.09519 | 0.02022 | 0.07568 | 0.02212 | 0.08338 |
| public | 0.03903 | 0.10877 | 0.02471 | 0.08250 | 0.02799 | 0.09454 |
| fixed | 0.03241 | 0.10924 | 0.02058 | 0.08529 | 0.02276 | 0.09600 |
| within | 0.05248 | 0.22346 | 0.03592 | 0.17550 | 0.04035 | 0.20402 |
| hne_density | 0.05362 | 0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | -0.02438 | 0.00000 | -0.01808 | 0.00000 | -0.01873 | -0.00000 |
| cell_count | 0.10801 | -0.00000 | 0.06822 | -0.00000 | 0.09129 | 0.00000 |
| hne_count | 0.05994 | -0.00000 | 0.01507 | -0.00000 | 0.03107 | -0.00000 |
| rna_minus_gene | 0.08152 | -0.00150 | 0.04780 | -0.00144 | 0.05824 | -0.00193 |
| public-molf_5draws | -0.01352 | 0.04272 | 0.00657 | 0.02757 | 0.00488 | 0.03010 |
| public-molf | -0.00982 | 0.04581 | 0.00858 | 0.03047 | 0.00779 | 0.03382 |
| hne_density-molf_5draws | 0.00107 | -0.06605 | -0.01814 | -0.05493 | -0.02311 | -0.06444 |
| cell_count-molf_5draws | 0.05546 | -0.06605 | 0.05008 | -0.05493 | 0.06818 | -0.06444 |
| within-public | 0.01345 | 0.11469 | 0.01121 | 0.09299 | 0.01236 | 0.10948 |

| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |
|---|---|---:|---:|---:|---:|
| molf_5draws | r | 0.11860 | [0.09582, 0.14486] | 8 | 0.007812 |
| molf_5draws | cells_shared | 0.05600 | [0.03195, 0.08134] | 8 | 0.007812 |
| molf_5draws | cells_residual | 0.06260 | [0.04042, 0.08317] | 8 | 0.007812 |
| molf_5draws | cells_partial | 0.07387 | [0.05107, 0.09549] | 8 | 0.007812 |
| molf_5draws | hne_residual | 0.07307 | [0.04701, 0.09640] | 8 | 0.007812 |
| molf_5draws | hne_partial | 0.08755 | [0.05960, 0.11373] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_prevalence | 0.05726 | [0.03326, 0.07822] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_prevalence | 0.06721 | [0.03930, 0.09204] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_spatial | 0.05493 | [0.03239, 0.07468] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_spatial | 0.06444 | [0.03838, 0.08817] | 8 | 0.007812 |
| molf | r | 0.11181 | [0.08898, 0.13843] | 8 | 0.007812 |
| molf | cells_shared | 0.05329 | [0.03045, 0.07737] | 8 | 0.007812 |
| molf | cells_residual | 0.05853 | [0.03748, 0.07855] | 8 | 0.007812 |
| molf | cells_partial | 0.06871 | [0.04683, 0.09005] | 8 | 0.007812 |
| molf | hne_residual | 0.06817 | [0.04302, 0.09102] | 8 | 0.007812 |
| molf | hne_partial | 0.08091 | [0.05318, 0.10702] | 8 | 0.007812 |
| molf | hne_residual_delta_prevalence | 0.05401 | [0.03121, 0.07412] | 8 | 0.007812 |
| molf | hne_partial_delta_prevalence | 0.06307 | [0.03678, 0.08675] | 8 | 0.007812 |
| molf | hne_residual_delta_spatial | 0.05203 | [0.03063, 0.07086] | 8 | 0.007812 |
| molf | hne_partial_delta_spatial | 0.06072 | [0.03612, 0.08341] | 8 | 0.007812 |
| molf_composition | r | 0.12556 | [0.08511, 0.16301] | 8 | 0.007812 |
| molf_composition | cells_shared | 0.02909 | [0.02166, 0.03732] | 8 | 0.007812 |
| molf_composition | cells_residual | 0.09647 | [0.05692, 0.13264] | 8 | 0.007812 |
| molf_composition | cells_partial | 0.10658 | [0.06345, 0.14568] | 8 | 0.007812 |
| molf_composition | hne_residual | 0.09590 | [0.05684, 0.13118] | 8 | 0.007812 |
| molf_composition | hne_partial | 0.10550 | [0.06379, 0.14405] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_prevalence | 0.07844 | [0.04490, 0.10733] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_prevalence | 0.08667 | [0.05010, 0.11827] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_spatial | 0.07568 | [0.04348, 0.10432] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_spatial | 0.08338 | [0.04850, 0.11457] | 8 | 0.007812 |
| public | r | 0.14780 | [0.09889, 0.19843] | 8 | 0.007812 |
| public | cells_shared | 0.04221 | [0.03344, 0.05114] | 8 | 0.007812 |
| public | cells_residual | 0.10559 | [0.05946, 0.15245] | 8 | 0.007812 |
| public | cells_partial | 0.12096 | [0.06951, 0.17325] | 8 | 0.007812 |
| public | hne_residual | 0.10721 | [0.06306, 0.15362] | 8 | 0.007812 |
| public | hne_partial | 0.12253 | [0.07285, 0.17492] | 8 | 0.007812 |
| public | hne_residual_delta_prevalence | 0.08505 | [0.04847, 0.11997] | 8 | 0.007812 |
| public | hne_partial_delta_prevalence | 0.09792 | [0.05636, 0.13792] | 8 | 0.007812 |
| public | hne_residual_delta_spatial | 0.08250 | [0.04560, 0.11931] | 8 | 0.007812 |
| public | hne_partial_delta_spatial | 0.09454 | [0.05282, 0.13678] | 8 | 0.007812 |
| public-molf_5draws | r | 0.02920 | [-0.03080, 0.08318] | 6 | 0.382812 |
| public-molf_5draws | cells_shared | -0.01379 | [-0.04159, 0.00912] | 4 | 0.421875 |
| public-molf_5draws | cells_residual | 0.04298 | [0.00671, 0.08387] | 6 | 0.078125 |
| public-molf_5draws | cells_partial | 0.04709 | [0.00533, 0.09320] | 6 | 0.085938 |
| public-molf_5draws | hne_residual | 0.03414 | [-0.00561, 0.07589] | 7 | 0.164062 |
| public-molf_5draws | hne_partial | 0.03498 | [-0.01062, 0.08084] | 6 | 0.203125 |
| public-molf_5draws | hne_residual_delta_prevalence | 0.02779 | [0.00174, 0.04982] | 7 | 0.085938 |
| public-molf_5draws | hne_partial_delta_prevalence | 0.03071 | [0.00100, 0.05549] | 7 | 0.078125 |
| public-molf_5draws | hne_residual_delta_spatial | 0.02757 | [0.00144, 0.05037] | 7 | 0.085938 |
| public-molf_5draws | hne_partial_delta_spatial | 0.03010 | [0.00047, 0.05515] | 7 | 0.078125 |
| public-molf | r | 0.03599 | [-0.02352, 0.08996] | 6 | 0.289062 |
| public-molf | cells_shared | -0.01108 | [-0.03767, 0.01072] | 4 | 0.476562 |
| public-molf | cells_residual | 0.04706 | [0.01004, 0.08862] | 7 | 0.054688 |
| public-molf | cells_partial | 0.05225 | [0.00999, 0.09853] | 6 | 0.070312 |
| public-molf | hne_residual | 0.03904 | [-0.00095, 0.08062] | 7 | 0.117188 |
| public-molf | hne_partial | 0.04162 | [-0.00427, 0.08752] | 7 | 0.140625 |
| public-molf | hne_residual_delta_prevalence | 0.03104 | [0.00483, 0.05378] | 7 | 0.062500 |
| public-molf | hne_partial_delta_prevalence | 0.03485 | [0.00457, 0.06044] | 7 | 0.062500 |
| public-molf | hne_residual_delta_spatial | 0.03047 | [0.00416, 0.05371] | 7 | 0.062500 |
| public-molf | hne_partial_delta_spatial | 0.03382 | [0.00348, 0.05987] | 7 | 0.070312 |
| hne_density-molf_5draws | r | -0.06498 | [-0.09510, -0.03094] | 1 | 0.023438 |
| hne_density-molf_5draws | cells_shared | 0.00597 | [-0.00556, 0.01782] | 5 | 0.406250 |
| hne_density-molf_5draws | cells_residual | -0.07095 | [-0.09669, -0.04166] | 1 | 0.015625 |
| hne_density-molf_5draws | cells_partial | -0.08340 | [-0.11465, -0.04794] | 1 | 0.015625 |
| hne_density-molf_5draws | hne_residual | -0.07307 | [-0.09640, -0.04701] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial | -0.08755 | [-0.11373, -0.05960] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_prevalence | -0.05726 | [-0.07822, -0.03326] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_prevalence | -0.06721 | [-0.09204, -0.03930] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_spatial | -0.05493 | [-0.07468, -0.03239] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_spatial | -0.06444 | [-0.08817, -0.03838] | 0 | 0.007812 |
| cell_count-molf_5draws | r | -0.01059 | [-0.05423, 0.03193] | 4 | 0.664062 |
| cell_count-molf_5draws | cells_shared | 0.05201 | [0.02058, 0.08470] | 6 | 0.031250 |
| cell_count-molf_5draws | cells_residual | -0.06260 | [-0.08317, -0.04042] | 0 | 0.007812 |
| cell_count-molf_5draws | cells_partial | -0.07387 | [-0.09549, -0.05107] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual | -0.00485 | [-0.04508, 0.03552] | 4 | 0.828125 |
| cell_count-molf_5draws | hne_partial | 0.00374 | [-0.04174, 0.04903] | 4 | 0.937500 |
| cell_count-molf_5draws | hne_residual_delta_prevalence | -0.05726 | [-0.07822, -0.03326] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_prevalence | -0.06721 | [-0.09204, -0.03930] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual_delta_spatial | -0.05493 | [-0.07468, -0.03239] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_spatial | -0.06444 | [-0.08817, -0.03838] | 0 | 0.007812 |
| within-public | r | 0.12814 | [0.07342, 0.18041] | 8 | 0.007812 |
| within-public | cells_shared | 0.02236 | [0.00993, 0.03541] | 7 | 0.023438 |
| within-public | cells_residual | 0.10578 | [0.06009, 0.14837] | 8 | 0.007812 |
| within-public | cells_partial | 0.12298 | [0.06968, 0.17325] | 8 | 0.007812 |
| within-public | hne_residual | 0.10421 | [0.06315, 0.14294] | 8 | 0.007812 |
| within-public | hne_partial | 0.12185 | [0.07117, 0.17059] | 8 | 0.007812 |
| within-public | hne_residual_delta_prevalence | 0.09208 | [0.05051, 0.13089] | 8 | 0.007812 |
| within-public | hne_partial_delta_prevalence | 0.10795 | [0.05896, 0.15592] | 8 | 0.007812 |
| within-public | hne_residual_delta_spatial | 0.09299 | [0.05201, 0.13150] | 8 | 0.007812 |
| within-public | hne_partial_delta_spatial | 0.10948 | [0.06020, 0.15723] | 8 | 0.007812 |

| Study | molf_5draws | molf | molf_composition | public | fixed | within | hne_density | tissue | cell_count | hne_count | rna_minus_gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.0893 | 0.0797 | 0.0948 | 0.1285 | 0.1386 | 0.3450 | 0.0091 | -0.0423 | 0.0075 | -0.0471 | -0.0151 |
| GSE311609 lung and breast | 0.0804 | 0.0755 | 0.1235 | 0.1589 | 0.1521 | 0.2786 | -0.0037 | -0.0095 | 0.0055 | 0.0026 | 0.0104 |
| GSE312932 systemic sclerosis skin | 0.0784 | 0.0750 | 0.0447 | 0.0924 | 0.0809 | 0.0976 | 0.0727 | -0.0048 | 0.1268 | 0.0859 | 0.1379 |
| GSE335962 bone marrow | 0.1197 | 0.1101 | 0.0434 | 0.0581 | 0.0559 | 0.0857 | 0.1395 | -0.0722 | 0.1691 | 0.1389 | 0.1609 |
| GSE349917 brain tumours | 0.1115 | 0.0995 | 0.1506 | 0.2014 | 0.2015 | 0.4359 | -0.0019 | -0.0197 | 0.0853 | 0.0252 | 0.0343 |
| GSE351850 breast atlas | 0.1603 | 0.1554 | 0.1835 | 0.2029 | 0.1848 | 0.3848 | 0.0353 | -0.0078 | 0.0624 | 0.0454 | 0.0747 |
| Zenodo 15789780 kidney | 0.1867 | 0.1811 | 0.1645 | 0.0620 | 0.0420 | 0.1578 | 0.1162 | -0.0502 | 0.2474 | 0.1368 | 0.2530 |
| Zenodo 17508360 diabetic skin | 0.1225 | 0.1181 | 0.1995 | 0.2782 | 0.2774 | 0.4221 | 0.0618 | 0.0116 | 0.1600 | 0.0919 | -0.0161 |

## grid4 · raw

Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.

| Predictor | r | H&E shared | H&E residual | H&E partial | Cells shared | Cells residual | Cells partial | Joint shared | Joint residual | Joint partial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.32077 | 0.17317 | 0.14760 | 0.18756 | 0.17985 | 0.14092 | 0.18986 | 0.17959 | 0.14118 | 0.18381 |
| molf | 0.30313 | 0.16470 | 0.13843 | 0.17288 | 0.17058 | 0.13255 | 0.17646 | 0.17088 | 0.13225 | 0.16882 |
| molf_composition | 0.14574 | 0.03940 | 0.10633 | 0.12614 | 0.03882 | 0.10692 | 0.12945 | 0.04373 | 0.10201 | 0.12403 |
| public | 0.41311 | 0.20755 | 0.20556 | 0.28587 | 0.25310 | 0.16001 | 0.24487 | 0.21759 | 0.19552 | 0.28065 |
| fixed | 0.41062 | 0.20721 | 0.20342 | 0.28277 | 0.24751 | 0.16311 | 0.24643 | 0.21719 | 0.19343 | 0.27748 |
| within | 0.51626 | 0.22103 | 0.29523 | 0.40483 | 0.25949 | 0.25677 | 0.37279 | 0.23986 | 0.27640 | 0.39756 |
| hne_density | 0.34169 | 0.34169 | -0.00000 | 0.00000 | 0.27893 | 0.06276 | 0.11523 | 0.34169 | 0.00000 | 0.00000 |
| tissue | 0.04823 | 0.03986 | 0.00837 | 0.01028 | 0.04922 | -0.00099 | -0.00022 | 0.04823 | -0.00000 | 0.00000 |
| cell_count | 0.41185 | 0.25224 | 0.15961 | 0.25007 | 0.41185 | 0.00000 | 0.00000 | 0.26155 | 0.15030 | 0.24571 |
| hne_count | 0.33372 | 0.28637 | 0.04734 | 0.10785 | 0.31166 | 0.02206 | 0.05483 | 0.28896 | 0.04476 | 0.10760 |
| rna_minus_gene | 0.46859 | 0.20882 | 0.25976 | 0.35993 | 0.33103 | 0.13756 | 0.24803 | 0.22201 | 0.24657 | 0.35644 |
| public-molf_5draws | 0.09234 | 0.03437 | 0.05797 | 0.09831 | 0.07325 | 0.01909 | 0.05501 | 0.03800 | 0.05434 | 0.09684 |
| public-molf | 0.10998 | 0.04285 | 0.06713 | 0.11299 | 0.08251 | 0.02746 | 0.06841 | 0.04671 | 0.06327 | 0.11183 |
| hne_density-molf_5draws | 0.02092 | 0.16852 | -0.14760 | -0.18756 | 0.09908 | -0.07815 | -0.07463 | 0.16210 | -0.14118 | -0.18381 |
| cell_count-molf_5draws | 0.09108 | 0.07907 | 0.01202 | 0.06251 | 0.23200 | -0.14092 | -0.18986 | 0.08196 | 0.00912 | 0.06190 |
| within-public | 0.10315 | 0.01348 | 0.08967 | 0.11896 | 0.00639 | 0.09676 | 0.12792 | 0.02227 | 0.08088 | 0.11691 |

Unrestricted. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.23677 | 0.08400 | 0.08021 | 0.06738 | 0.10425 | 0.08331 |
| molf | 0.22334 | 0.07979 | 0.07506 | 0.06338 | 0.09510 | 0.07778 |
| molf_composition | 0.04233 | 0.10341 | 0.02443 | 0.08190 | 0.03002 | 0.09612 |
| public | 0.31897 | 0.09414 | 0.12686 | 0.07870 | 0.18036 | 0.10551 |
| fixed | 0.31173 | 0.09889 | 0.12170 | 0.08172 | 0.17334 | 0.10943 |
| within | 0.33158 | 0.18468 | 0.14447 | 0.15077 | 0.20712 | 0.19771 |
| hne_density | 0.34169 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | 0.04823 | 0.00000 | 0.00837 | 0.00000 | 0.01028 | 0.00000 |
| cell_count | 0.41185 | -0.00000 | 0.15961 | -0.00000 | 0.25007 | 0.00000 |
| hne_count | 0.33372 | 0.00000 | 0.04734 | 0.00000 | 0.10785 | -0.00000 |
| rna_minus_gene | 0.46963 | -0.00104 | 0.26076 | -0.00100 | 0.36137 | -0.00143 |
| public-molf_5draws | 0.08220 | 0.01014 | 0.04665 | 0.01132 | 0.07611 | 0.02219 |
| public-molf | 0.09563 | 0.01435 | 0.05181 | 0.01532 | 0.08526 | 0.02773 |
| hne_density-molf_5draws | 0.10492 | -0.08400 | -0.08021 | -0.06738 | -0.10425 | -0.08331 |
| cell_count-molf_5draws | 0.17508 | -0.08400 | 0.07940 | -0.06738 | 0.14583 | -0.08331 |
| within-public | 0.01261 | 0.09054 | 0.01760 | 0.07207 | 0.02676 | 0.09220 |

Expression and prevalence. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.24720 | 0.07357 | 0.08749 | 0.06011 | 0.11348 | 0.07408 |
| molf | 0.23359 | 0.06954 | 0.08204 | 0.05639 | 0.10392 | 0.06896 |
| molf_composition | 0.05532 | 0.09041 | 0.03391 | 0.07242 | 0.04170 | 0.08445 |
| public | 0.33335 | 0.07976 | 0.13921 | 0.06636 | 0.19835 | 0.08752 |
| fixed | 0.32771 | 0.08291 | 0.13463 | 0.06879 | 0.19243 | 0.09034 |
| within | 0.35452 | 0.16174 | 0.16209 | 0.13314 | 0.23207 | 0.17275 |
| hne_density | 0.34169 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | 0.04823 | 0.00000 | 0.00837 | -0.00000 | 0.01028 | -0.00000 |
| cell_count | 0.41185 | -0.00000 | 0.15961 | -0.00000 | 0.25007 | -0.00000 |
| hne_count | 0.33372 | -0.00000 | 0.04734 | 0.00000 | 0.10785 | 0.00000 |
| rna_minus_gene | 0.46961 | -0.00102 | 0.26074 | -0.00097 | 0.36134 | -0.00141 |
| public-molf_5draws | 0.08616 | 0.00618 | 0.05172 | 0.00624 | 0.08486 | 0.01344 |
| public-molf | 0.09977 | 0.01021 | 0.05716 | 0.00997 | 0.09443 | 0.01856 |
| hne_density-molf_5draws | 0.09449 | -0.07357 | -0.08749 | -0.06011 | -0.11348 | -0.07408 |
| cell_count-molf_5draws | 0.16466 | -0.07357 | 0.07213 | -0.06011 | 0.13659 | -0.07408 |
| within-public | 0.02116 | 0.08199 | 0.02288 | 0.06678 | 0.03373 | 0.08523 |

Expression and spatial variability. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.25036 | 0.07041 | 0.08960 | 0.05799 | 0.11618 | 0.07138 |
| molf | 0.23653 | 0.06660 | 0.08398 | 0.05445 | 0.10636 | 0.06652 |
| molf_composition | 0.06081 | 0.08492 | 0.03682 | 0.06951 | 0.04542 | 0.08072 |
| public | 0.33649 | 0.07662 | 0.14124 | 0.06433 | 0.20131 | 0.08456 |
| fixed | 0.33066 | 0.07996 | 0.13639 | 0.06702 | 0.19511 | 0.08766 |
| within | 0.35643 | 0.15983 | 0.16301 | 0.13223 | 0.23347 | 0.17136 |
| hne_density | 0.34169 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | 0.04823 | 0.00000 | 0.00837 | -0.00000 | 0.01028 | -0.00000 |
| cell_count | 0.41185 | -0.00000 | 0.15961 | -0.00000 | 0.25007 | 0.00000 |
| hne_count | 0.33372 | -0.00000 | 0.04734 | 0.00000 | 0.10785 | 0.00000 |
| rna_minus_gene | 0.46961 | -0.00103 | 0.26074 | -0.00098 | 0.36135 | -0.00141 |
| public-molf_5draws | 0.08613 | 0.00621 | 0.05163 | 0.00634 | 0.08513 | 0.01318 |
| public-molf | 0.09996 | 0.01002 | 0.05726 | 0.00987 | 0.09496 | 0.01803 |
| hne_density-molf_5draws | 0.09133 | -0.07041 | -0.08960 | -0.05799 | -0.11618 | -0.07138 |
| cell_count-molf_5draws | 0.16149 | -0.07041 | 0.07001 | -0.05799 | 0.13389 | -0.07138 |
| within-public | 0.01994 | 0.08321 | 0.02177 | 0.06790 | 0.03216 | 0.08680 |

| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |
|---|---|---:|---:|---:|---:|
| molf_5draws | r | 0.32077 | [0.25452, 0.38572] | 8 | 0.007812 |
| molf_5draws | cells_shared | 0.17985 | [0.13174, 0.23008] | 8 | 0.007812 |
| molf_5draws | cells_residual | 0.14092 | [0.10641, 0.17401] | 8 | 0.007812 |
| molf_5draws | cells_partial | 0.18986 | [0.14217, 0.23858] | 8 | 0.007812 |
| molf_5draws | hne_residual | 0.14760 | [0.11028, 0.18052] | 8 | 0.007812 |
| molf_5draws | hne_partial | 0.18756 | [0.13964, 0.23382] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_prevalence | 0.06011 | [0.03804, 0.07966] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_prevalence | 0.07408 | [0.04697, 0.09898] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_spatial | 0.05799 | [0.03746, 0.07658] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_spatial | 0.07138 | [0.04577, 0.09628] | 8 | 0.007812 |
| molf | r | 0.30313 | [0.23936, 0.36582] | 8 | 0.007812 |
| molf | cells_shared | 0.17058 | [0.12390, 0.21934] | 8 | 0.007812 |
| molf | cells_residual | 0.13255 | [0.09847, 0.16563] | 8 | 0.007812 |
| molf | cells_partial | 0.17646 | [0.13002, 0.22376] | 8 | 0.007812 |
| molf | hne_residual | 0.13843 | [0.09995, 0.17216] | 8 | 0.007812 |
| molf | hne_partial | 0.17288 | [0.12165, 0.22073] | 8 | 0.007812 |
| molf | hne_residual_delta_prevalence | 0.05639 | [0.03536, 0.07544] | 8 | 0.007812 |
| molf | hne_partial_delta_prevalence | 0.06896 | [0.04316, 0.09322] | 8 | 0.007812 |
| molf | hne_residual_delta_spatial | 0.05445 | [0.03469, 0.07235] | 8 | 0.007812 |
| molf | hne_partial_delta_spatial | 0.06652 | [0.04204, 0.09049] | 8 | 0.007812 |
| molf_composition | r | 0.14574 | [0.10297, 0.19614] | 8 | 0.007812 |
| molf_composition | cells_shared | 0.03882 | [0.01441, 0.07210] | 7 | 0.015625 |
| molf_composition | cells_residual | 0.10692 | [0.06312, 0.15639] | 8 | 0.007812 |
| molf_composition | cells_partial | 0.12945 | [0.07889, 0.18906] | 8 | 0.007812 |
| molf_composition | hne_residual | 0.10633 | [0.07098, 0.14207] | 8 | 0.007812 |
| molf_composition | hne_partial | 0.12614 | [0.08726, 0.17035] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_prevalence | 0.07242 | [0.04416, 0.09750] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_prevalence | 0.08445 | [0.05195, 0.11362] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_spatial | 0.06951 | [0.04263, 0.09367] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_spatial | 0.08072 | [0.05001, 0.10872] | 8 | 0.007812 |
| public | r | 0.41311 | [0.32695, 0.49539] | 8 | 0.007812 |
| public | cells_shared | 0.25310 | [0.20114, 0.31112] | 8 | 0.007812 |
| public | cells_residual | 0.16001 | [0.10934, 0.20536] | 8 | 0.007812 |
| public | cells_partial | 0.24487 | [0.16445, 0.31596] | 8 | 0.007812 |
| public | hne_residual | 0.20556 | [0.14412, 0.26026] | 8 | 0.007812 |
| public | hne_partial | 0.28587 | [0.20379, 0.35834] | 8 | 0.007812 |
| public | hne_residual_delta_prevalence | 0.06636 | [0.03946, 0.09312] | 8 | 0.007812 |
| public | hne_partial_delta_prevalence | 0.08752 | [0.05239, 0.12266] | 8 | 0.007812 |
| public | hne_residual_delta_spatial | 0.06433 | [0.03715, 0.09315] | 8 | 0.007812 |
| public | hne_partial_delta_spatial | 0.08456 | [0.04973, 0.12251] | 8 | 0.007812 |
| public-molf_5draws | r | 0.09234 | [0.04297, 0.13661] | 7 | 0.023438 |
| public-molf_5draws | cells_shared | 0.07325 | [0.03578, 0.11167] | 7 | 0.015625 |
| public-molf_5draws | cells_residual | 0.01909 | [-0.00650, 0.04283] | 5 | 0.195312 |
| public-molf_5draws | cells_partial | 0.05501 | [0.01543, 0.08897] | 6 | 0.046875 |
| public-molf_5draws | hne_residual | 0.05797 | [0.02350, 0.09012] | 7 | 0.031250 |
| public-molf_5draws | hne_partial | 0.09831 | [0.05409, 0.14033] | 7 | 0.015625 |
| public-molf_5draws | hne_residual_delta_prevalence | 0.00624 | [-0.01432, 0.02363] | 5 | 0.578125 |
| public-molf_5draws | hne_partial_delta_prevalence | 0.01344 | [-0.01157, 0.03414] | 6 | 0.320312 |
| public-molf_5draws | hne_residual_delta_spatial | 0.00634 | [-0.01341, 0.02354] | 5 | 0.562500 |
| public-molf_5draws | hne_partial_delta_spatial | 0.01318 | [-0.01044, 0.03334] | 6 | 0.304688 |
| public-molf | r | 0.10998 | [0.06060, 0.15491] | 7 | 0.015625 |
| public-molf | cells_shared | 0.08251 | [0.04600, 0.12175] | 7 | 0.015625 |
| public-molf | cells_residual | 0.02746 | [0.00198, 0.05138] | 7 | 0.101562 |
| public-molf | cells_partial | 0.06841 | [0.02881, 0.10210] | 7 | 0.023438 |
| public-molf | hne_residual | 0.06713 | [0.03103, 0.10078] | 7 | 0.015625 |
| public-molf | hne_partial | 0.11299 | [0.06642, 0.15658] | 7 | 0.015625 |
| public-molf | hne_residual_delta_prevalence | 0.00997 | [-0.01074, 0.02752] | 5 | 0.390625 |
| public-molf | hne_partial_delta_prevalence | 0.01856 | [-0.00645, 0.03967] | 6 | 0.179688 |
| public-molf | hne_residual_delta_spatial | 0.00987 | [-0.00993, 0.02732] | 5 | 0.375000 |
| public-molf | hne_partial_delta_spatial | 0.01803 | [-0.00567, 0.03869] | 6 | 0.164062 |
| hne_density-molf_5draws | r | 0.02092 | [-0.01120, 0.06598] | 4 | 0.484375 |
| hne_density-molf_5draws | cells_shared | 0.09908 | [0.06797, 0.13286] | 8 | 0.007812 |
| hne_density-molf_5draws | cells_residual | -0.07815 | [-0.11331, -0.04200] | 0 | 0.007812 |
| hne_density-molf_5draws | cells_partial | -0.07463 | [-0.12461, -0.02523] | 2 | 0.046875 |
| hne_density-molf_5draws | hne_residual | -0.14760 | [-0.18052, -0.11028] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial | -0.18756 | [-0.23382, -0.13964] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_prevalence | -0.06011 | [-0.07966, -0.03804] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_prevalence | -0.07408 | [-0.09898, -0.04697] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_spatial | -0.05799 | [-0.07658, -0.03746] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_spatial | -0.07138 | [-0.09628, -0.04577] | 0 | 0.007812 |
| cell_count-molf_5draws | r | 0.09108 | [0.05167, 0.13008] | 7 | 0.015625 |
| cell_count-molf_5draws | cells_shared | 0.23200 | [0.18964, 0.27048] | 8 | 0.007812 |
| cell_count-molf_5draws | cells_residual | -0.14092 | [-0.17401, -0.10641] | 0 | 0.007812 |
| cell_count-molf_5draws | cells_partial | -0.18986 | [-0.23858, -0.14217] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual | 0.01202 | [-0.03554, 0.05799] | 4 | 0.625000 |
| cell_count-molf_5draws | hne_partial | 0.06251 | [0.00800, 0.11373] | 7 | 0.093750 |
| cell_count-molf_5draws | hne_residual_delta_prevalence | -0.06011 | [-0.07966, -0.03804] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_prevalence | -0.07408 | [-0.09898, -0.04697] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual_delta_spatial | -0.05799 | [-0.07658, -0.03746] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_spatial | -0.07138 | [-0.09628, -0.04577] | 0 | 0.007812 |
| within-public | r | 0.10315 | [0.06837, 0.14031] | 8 | 0.007812 |
| within-public | cells_shared | 0.00639 | [-0.01781, 0.03364] | 3 | 0.664062 |
| within-public | cells_residual | 0.09676 | [0.05509, 0.13449] | 7 | 0.015625 |
| within-public | cells_partial | 0.12792 | [0.08022, 0.17128] | 8 | 0.007812 |
| within-public | hne_residual | 0.08967 | [0.05777, 0.12162] | 8 | 0.007812 |
| within-public | hne_partial | 0.11896 | [0.08287, 0.15510] | 8 | 0.007812 |
| within-public | hne_residual_delta_prevalence | 0.06678 | [0.04068, 0.09228] | 8 | 0.007812 |
| within-public | hne_partial_delta_prevalence | 0.08523 | [0.05388, 0.11600] | 8 | 0.007812 |
| within-public | hne_residual_delta_spatial | 0.06790 | [0.04216, 0.09242] | 8 | 0.007812 |
| within-public | hne_partial_delta_spatial | 0.08680 | [0.05555, 0.11689] | 8 | 0.007812 |

| Study | molf_5draws | molf | molf_composition | public | fixed | within | hne_density | tissue | cell_count | hne_count | rna_minus_gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.1896 | 0.1810 | 0.0409 | 0.2842 | 0.2848 | 0.4876 | 0.3513 | 0.1297 | 0.3713 | 0.3096 | 0.4327 |
| GSE311609 lung and breast | 0.2536 | 0.2412 | 0.1247 | 0.4391 | 0.4439 | 0.5230 | 0.2466 | 0.0810 | 0.3819 | 0.2719 | 0.5489 |
| GSE312932 systemic sclerosis skin | 0.4214 | 0.3913 | 0.1011 | 0.5854 | 0.5800 | 0.6055 | 0.4567 | -0.0446 | 0.5642 | 0.3806 | 0.5861 |
| GSE335962 bone marrow | 0.3678 | 0.3414 | 0.1582 | 0.3374 | 0.3372 | 0.3989 | 0.3948 | -0.2012 | 0.4159 | 0.3874 | 0.3740 |
| GSE349917 brain tumours | 0.2556 | 0.2323 | 0.1292 | 0.3771 | 0.3805 | 0.5138 | 0.2608 | 0.1249 | 0.3511 | 0.2578 | 0.4538 |
| GSE351850 breast atlas | 0.4499 | 0.4372 | 0.2948 | 0.5576 | 0.5492 | 0.6802 | 0.4403 | 0.1924 | 0.4476 | 0.4453 | 0.5465 |
| Zenodo 15789780 kidney | 0.2211 | 0.2093 | 0.1499 | 0.2272 | 0.2264 | 0.3493 | 0.2168 | 0.0034 | 0.3162 | 0.2284 | 0.3942 |
| Zenodo 17508360 diabetic skin | 0.4071 | 0.3913 | 0.1671 | 0.4968 | 0.4830 | 0.5717 | 0.3661 | 0.1004 | 0.4466 | 0.3887 | 0.4124 |

## grid4 · cp

Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.

| Predictor | r | H&E shared | H&E residual | H&E partial | Cells shared | Cells residual | Cells partial | Joint shared | Joint residual | Joint partial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.10949 | 0.03920 | 0.07030 | 0.08184 | 0.04899 | 0.06050 | 0.06832 | 0.04246 | 0.06703 | 0.07942 |
| molf | 0.10396 | 0.03749 | 0.06646 | 0.07647 | 0.04666 | 0.05729 | 0.06428 | 0.04074 | 0.06321 | 0.07394 |
| molf_composition | 0.12176 | 0.02830 | 0.09345 | 0.10252 | 0.02757 | 0.09419 | 0.10217 | 0.03276 | 0.08900 | 0.09963 |
| public | 0.14804 | 0.03856 | 0.10948 | 0.12427 | 0.04266 | 0.10538 | 0.11929 | 0.04501 | 0.10303 | 0.12060 |
| fixed | 0.14116 | 0.03325 | 0.10791 | 0.12050 | 0.03565 | 0.10551 | 0.11742 | 0.03933 | 0.10183 | 0.11703 |
| within | 0.27807 | 0.06300 | 0.21506 | 0.24758 | 0.06517 | 0.21290 | 0.24274 | 0.07723 | 0.20083 | 0.24042 |
| hne_density | 0.04334 | 0.04334 | -0.00000 | 0.00000 | 0.05366 | -0.01032 | -0.01380 | 0.04334 | 0.00000 | 0.00000 |
| tissue | -0.01568 | -0.00214 | -0.01354 | -0.01447 | 0.00129 | -0.01698 | -0.01880 | -0.01568 | -0.00000 | 0.00000 |
| cell_count | 0.09018 | 0.03141 | 0.05877 | 0.08003 | 0.09018 | 0.00000 | 0.00000 | 0.03537 | 0.05481 | 0.07799 |
| hne_count | 0.04988 | 0.03655 | 0.01333 | 0.02845 | 0.06165 | -0.01177 | -0.01777 | 0.03793 | 0.01194 | 0.02637 |
| rna_minus_gene | 0.06722 | 0.02556 | 0.04166 | 0.04988 | 0.07562 | -0.00840 | 0.00014 | 0.03012 | 0.03711 | 0.04755 |
| public-molf_5draws | 0.03854 | -0.00064 | 0.03918 | 0.04243 | -0.00634 | 0.04488 | 0.05097 | 0.00255 | 0.03599 | 0.04118 |
| public-molf | 0.04408 | 0.00107 | 0.04302 | 0.04780 | -0.00401 | 0.04809 | 0.05501 | 0.00427 | 0.03982 | 0.04666 |
| hne_density-molf_5draws | -0.06616 | 0.00414 | -0.07030 | -0.08184 | 0.00466 | -0.07082 | -0.08212 | 0.00088 | -0.06703 | -0.07942 |
| cell_count-molf_5draws | -0.01931 | -0.00779 | -0.01153 | -0.00181 | 0.04119 | -0.06050 | -0.06832 | -0.00709 | -0.01222 | -0.00143 |
| within-public | 0.13003 | 0.02444 | 0.10558 | 0.12331 | 0.02251 | 0.10751 | 0.12345 | 0.03223 | 0.09780 | 0.11983 |

Unrestricted. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.03583 | 0.07366 | 0.00915 | 0.06115 | 0.01103 | 0.07081 |
| molf | 0.03406 | 0.06989 | 0.00873 | 0.05773 | 0.01015 | 0.06632 |
| molf_composition | 0.01552 | 0.10624 | 0.00911 | 0.08434 | 0.01030 | 0.09223 |
| public | 0.02324 | 0.12480 | 0.01461 | 0.09487 | 0.01637 | 0.10789 |
| fixed | 0.01939 | 0.12177 | 0.01236 | 0.09555 | 0.01379 | 0.10671 |
| within | 0.03607 | 0.24199 | 0.02533 | 0.18973 | 0.02836 | 0.21922 |
| hne_density | 0.04334 | -0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | -0.01568 | -0.00000 | -0.01354 | -0.00000 | -0.01447 | 0.00000 |
| cell_count | 0.09018 | -0.00000 | 0.05877 | 0.00000 | 0.08003 | -0.00000 |
| hne_count | 0.04988 | 0.00000 | 0.01333 | 0.00000 | 0.02845 | 0.00000 |
| rna_minus_gene | 0.06873 | -0.00150 | 0.04310 | -0.00144 | 0.05183 | -0.00195 |
| public-molf_5draws | -0.01259 | 0.05114 | 0.00546 | 0.03372 | 0.00534 | 0.03708 |
| public-molf | -0.01082 | 0.05491 | 0.00588 | 0.03714 | 0.00623 | 0.04157 |
| hne_density-molf_5draws | 0.00751 | -0.07366 | -0.00915 | -0.06115 | -0.01103 | -0.07081 |
| cell_count-molf_5draws | 0.05435 | -0.07366 | 0.04962 | -0.06115 | 0.06900 | -0.07081 |
| within-public | 0.01283 | 0.11719 | 0.01073 | 0.09486 | 0.01198 | 0.11133 |

Expression and prevalence. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.04068 | 0.06882 | 0.01359 | 0.05671 | 0.01626 | 0.06558 |
| molf | 0.03872 | 0.06524 | 0.01300 | 0.05346 | 0.01515 | 0.06132 |
| molf_composition | 0.02313 | 0.09863 | 0.01547 | 0.07799 | 0.01722 | 0.08530 |
| public | 0.03199 | 0.11605 | 0.02222 | 0.08725 | 0.02486 | 0.09941 |
| fixed | 0.02754 | 0.11362 | 0.01948 | 0.08843 | 0.02156 | 0.09894 |
| within | 0.04894 | 0.22913 | 0.03483 | 0.18024 | 0.03966 | 0.20792 |
| hne_density | 0.04334 | 0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | -0.01568 | 0.00000 | -0.01354 | 0.00000 | -0.01447 | -0.00000 |
| cell_count | 0.09018 | -0.00000 | 0.05877 | 0.00000 | 0.08003 | -0.00000 |
| hne_count | 0.04988 | -0.00000 | 0.01333 | 0.00000 | 0.02845 | 0.00000 |
| rna_minus_gene | 0.06871 | -0.00149 | 0.04309 | -0.00142 | 0.05182 | -0.00194 |
| public-molf_5draws | -0.00868 | 0.04723 | 0.00863 | 0.03055 | 0.00860 | 0.03383 |
| public-molf | -0.00672 | 0.05081 | 0.00922 | 0.03380 | 0.00971 | 0.03809 |
| hne_density-molf_5draws | 0.00266 | -0.06882 | -0.01359 | -0.05671 | -0.01626 | -0.06558 |
| cell_count-molf_5draws | 0.04950 | -0.06882 | 0.04518 | -0.05671 | 0.06377 | -0.06558 |
| within-public | 0.01695 | 0.11308 | 0.01260 | 0.09298 | 0.01480 | 0.10851 |

Expression and spatial variability. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.04426 | 0.06523 | 0.01572 | 0.05458 | 0.01865 | 0.06319 |
| molf | 0.04207 | 0.06189 | 0.01488 | 0.05158 | 0.01725 | 0.05922 |
| molf_composition | 0.02798 | 0.09378 | 0.01822 | 0.07523 | 0.02043 | 0.08209 |
| public | 0.03766 | 0.11038 | 0.02475 | 0.08473 | 0.02804 | 0.09623 |
| fixed | 0.03101 | 0.11015 | 0.02067 | 0.08724 | 0.02308 | 0.09742 |
| within | 0.05267 | 0.22539 | 0.03659 | 0.17847 | 0.04166 | 0.20591 |
| hne_density | 0.04334 | 0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | -0.01568 | 0.00000 | -0.01354 | 0.00000 | -0.01447 | -0.00000 |
| cell_count | 0.09018 | -0.00000 | 0.05877 | 0.00000 | 0.08003 | -0.00000 |
| hne_count | 0.04988 | -0.00000 | 0.01333 | 0.00000 | 0.02845 | 0.00000 |
| rna_minus_gene | 0.06871 | -0.00148 | 0.04309 | -0.00142 | 0.05181 | -0.00194 |
| public-molf_5draws | -0.00660 | 0.04515 | 0.00903 | 0.03015 | 0.00939 | 0.03304 |
| public-molf | -0.00441 | 0.04849 | 0.00987 | 0.03315 | 0.01079 | 0.03701 |
| hne_density-molf_5draws | -0.00093 | -0.06523 | -0.01572 | -0.05458 | -0.01865 | -0.06319 |
| cell_count-molf_5draws | 0.04592 | -0.06523 | 0.04305 | -0.05458 | 0.06138 | -0.06319 |
| within-public | 0.01501 | 0.11502 | 0.01184 | 0.09374 | 0.01363 | 0.10968 |

| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |
|---|---|---:|---:|---:|---:|
| molf_5draws | r | 0.10949 | [0.09121, 0.12817] | 8 | 0.007812 |
| molf_5draws | cells_shared | 0.04899 | [0.02897, 0.07152] | 8 | 0.007812 |
| molf_5draws | cells_residual | 0.06050 | [0.03446, 0.08245] | 7 | 0.015625 |
| molf_5draws | cells_partial | 0.06832 | [0.03701, 0.09401] | 7 | 0.015625 |
| molf_5draws | hne_residual | 0.07030 | [0.04843, 0.08906] | 8 | 0.007812 |
| molf_5draws | hne_partial | 0.08184 | [0.05777, 0.10297] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_prevalence | 0.05671 | [0.03396, 0.07617] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_prevalence | 0.06558 | [0.03926, 0.08876] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_spatial | 0.05458 | [0.03297, 0.07310] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_spatial | 0.06319 | [0.03795, 0.08569] | 8 | 0.007812 |
| molf | r | 0.10396 | [0.08559, 0.12334] | 8 | 0.007812 |
| molf | cells_shared | 0.04666 | [0.02737, 0.06829] | 8 | 0.007812 |
| molf | cells_residual | 0.05729 | [0.03206, 0.07864] | 7 | 0.015625 |
| molf | cells_partial | 0.06428 | [0.03438, 0.08891] | 7 | 0.015625 |
| molf | hne_residual | 0.06646 | [0.04502, 0.08452] | 8 | 0.007812 |
| molf | hne_partial | 0.07647 | [0.05247, 0.09755] | 8 | 0.007812 |
| molf | hne_residual_delta_prevalence | 0.05346 | [0.03203, 0.07211] | 8 | 0.007812 |
| molf | hne_partial_delta_prevalence | 0.06132 | [0.03654, 0.08319] | 8 | 0.007812 |
| molf | hne_residual_delta_spatial | 0.05158 | [0.03116, 0.06938] | 8 | 0.007812 |
| molf | hne_partial_delta_spatial | 0.05922 | [0.03557, 0.08056] | 8 | 0.007812 |
| molf_composition | r | 0.12176 | [0.08460, 0.15617] | 8 | 0.007812 |
| molf_composition | cells_shared | 0.02757 | [0.02074, 0.03505] | 8 | 0.007812 |
| molf_composition | cells_residual | 0.09419 | [0.05535, 0.12952] | 8 | 0.007812 |
| molf_composition | cells_partial | 0.10217 | [0.05992, 0.14053] | 8 | 0.007812 |
| molf_composition | hne_residual | 0.09345 | [0.05850, 0.12497] | 8 | 0.007812 |
| molf_composition | hne_partial | 0.10252 | [0.06579, 0.13618] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_prevalence | 0.07799 | [0.04639, 0.10509] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_prevalence | 0.08530 | [0.05069, 0.11527] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_spatial | 0.07523 | [0.04470, 0.10197] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_spatial | 0.08209 | [0.04907, 0.11135] | 8 | 0.007812 |
| public | r | 0.14804 | [0.10250, 0.19487] | 8 | 0.007812 |
| public | cells_shared | 0.04266 | [0.03338, 0.05135] | 8 | 0.007812 |
| public | cells_residual | 0.10538 | [0.06022, 0.15078] | 8 | 0.007812 |
| public | cells_partial | 0.11929 | [0.06928, 0.16895] | 8 | 0.007812 |
| public | hne_residual | 0.10948 | [0.06894, 0.15097] | 8 | 0.007812 |
| public | hne_partial | 0.12427 | [0.07910, 0.17093] | 8 | 0.007812 |
| public | hne_residual_delta_prevalence | 0.08725 | [0.05231, 0.12069] | 8 | 0.007812 |
| public | hne_partial_delta_prevalence | 0.09941 | [0.05984, 0.13786] | 8 | 0.007812 |
| public | hne_residual_delta_spatial | 0.08473 | [0.05007, 0.11837] | 8 | 0.007812 |
| public | hne_partial_delta_spatial | 0.09623 | [0.05703, 0.13440] | 8 | 0.007812 |
| public-molf_5draws | r | 0.03854 | [-0.00586, 0.07949] | 6 | 0.140625 |
| public-molf_5draws | cells_shared | -0.00634 | [-0.02587, 0.01116] | 5 | 0.531250 |
| public-molf_5draws | cells_residual | 0.04488 | [0.01285, 0.07936] | 7 | 0.039062 |
| public-molf_5draws | cells_partial | 0.05097 | [0.01620, 0.08748] | 7 | 0.031250 |
| public-molf_5draws | hne_residual | 0.03918 | [0.00593, 0.07275] | 7 | 0.070312 |
| public-molf_5draws | hne_partial | 0.04243 | [0.00608, 0.07786] | 7 | 0.070312 |
| public-molf_5draws | hne_residual_delta_prevalence | 0.03055 | [0.00603, 0.05081] | 7 | 0.046875 |
| public-molf_5draws | hne_partial_delta_prevalence | 0.03383 | [0.00648, 0.05627] | 7 | 0.046875 |
| public-molf_5draws | hne_residual_delta_spatial | 0.03015 | [0.00655, 0.04988] | 7 | 0.046875 |
| public-molf_5draws | hne_partial_delta_spatial | 0.03304 | [0.00697, 0.05403] | 7 | 0.046875 |
| public-molf | r | 0.04408 | [-0.00022, 0.08526] | 6 | 0.117188 |
| public-molf | cells_shared | -0.00401 | [-0.02280, 0.01266] | 5 | 0.664062 |
| public-molf | cells_residual | 0.04809 | [0.01555, 0.08289] | 7 | 0.039062 |
| public-molf | cells_partial | 0.05501 | [0.01957, 0.09207] | 7 | 0.031250 |
| public-molf | hne_residual | 0.04302 | [0.00936, 0.07724] | 7 | 0.054688 |
| public-molf | hne_partial | 0.04780 | [0.01075, 0.08380] | 7 | 0.046875 |
| public-molf | hne_residual_delta_prevalence | 0.03380 | [0.00900, 0.05457] | 7 | 0.046875 |
| public-molf | hne_partial_delta_prevalence | 0.03809 | [0.01035, 0.06150] | 7 | 0.046875 |
| public-molf | hne_residual_delta_spatial | 0.03315 | [0.00935, 0.05329] | 7 | 0.046875 |
| public-molf | hne_partial_delta_spatial | 0.03701 | [0.01068, 0.05903] | 7 | 0.046875 |
| hne_density-molf_5draws | r | -0.06616 | [-0.09374, -0.03518] | 1 | 0.015625 |
| hne_density-molf_5draws | cells_shared | 0.00466 | [-0.00795, 0.01705] | 4 | 0.507812 |
| hne_density-molf_5draws | cells_residual | -0.07082 | [-0.09354, -0.04461] | 0 | 0.007812 |
| hne_density-molf_5draws | cells_partial | -0.08212 | [-0.10936, -0.05149] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual | -0.07030 | [-0.08906, -0.04843] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial | -0.08184 | [-0.10297, -0.05777] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_prevalence | -0.05671 | [-0.07617, -0.03396] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_prevalence | -0.06558 | [-0.08876, -0.03926] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_spatial | -0.05458 | [-0.07310, -0.03297] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_spatial | -0.06319 | [-0.08569, -0.03795] | 0 | 0.007812 |
| cell_count-molf_5draws | r | -0.01931 | [-0.06352, 0.02401] | 4 | 0.453125 |
| cell_count-molf_5draws | cells_shared | 0.04119 | [0.01083, 0.07227] | 6 | 0.054688 |
| cell_count-molf_5draws | cells_residual | -0.06050 | [-0.08245, -0.03446] | 1 | 0.015625 |
| cell_count-molf_5draws | cells_partial | -0.06832 | [-0.09401, -0.03701] | 1 | 0.015625 |
| cell_count-molf_5draws | hne_residual | -0.01153 | [-0.04984, 0.02633] | 4 | 0.593750 |
| cell_count-molf_5draws | hne_partial | -0.00181 | [-0.04852, 0.04513] | 4 | 0.945312 |
| cell_count-molf_5draws | hne_residual_delta_prevalence | -0.05671 | [-0.07617, -0.03396] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_prevalence | -0.06558 | [-0.08876, -0.03926] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual_delta_spatial | -0.05458 | [-0.07310, -0.03297] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_spatial | -0.06319 | [-0.08569, -0.03795] | 0 | 0.007812 |
| within-public | r | 0.13003 | [0.07654, 0.18075] | 8 | 0.007812 |
| within-public | cells_shared | 0.02251 | [0.01054, 0.03459] | 7 | 0.023438 |
| within-public | cells_residual | 0.10751 | [0.06302, 0.14914] | 8 | 0.007812 |
| within-public | cells_partial | 0.12345 | [0.07165, 0.17297] | 8 | 0.007812 |
| within-public | hne_residual | 0.10558 | [0.06491, 0.14317] | 8 | 0.007812 |
| within-public | hne_partial | 0.12331 | [0.07336, 0.17066] | 8 | 0.007812 |
| within-public | hne_residual_delta_prevalence | 0.09298 | [0.05171, 0.13242] | 8 | 0.007812 |
| within-public | hne_partial_delta_prevalence | 0.10851 | [0.05924, 0.15633] | 8 | 0.007812 |
| within-public | hne_residual_delta_spatial | 0.09374 | [0.05331, 0.13286] | 8 | 0.007812 |
| within-public | hne_partial_delta_spatial | 0.10968 | [0.06013, 0.15756] | 8 | 0.007812 |

| Study | molf_5draws | molf | molf_composition | public | fixed | within | hne_density | tissue | cell_count | hne_count | rna_minus_gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.0939 | 0.0903 | 0.1058 | 0.1357 | 0.1427 | 0.3640 | -0.0044 | -0.0310 | -0.0065 | -0.0519 | -0.0300 |
| GSE311609 lung and breast | 0.0840 | 0.0786 | 0.1252 | 0.1629 | 0.1538 | 0.2863 | -0.0050 | -0.0102 | 0.0027 | 0.0004 | 0.0091 |
| GSE312932 systemic sclerosis skin | 0.0678 | 0.0628 | 0.0367 | 0.0832 | 0.0746 | 0.0865 | 0.0566 | -0.0156 | 0.1157 | 0.0706 | 0.1281 |
| GSE335962 bone marrow | 0.1014 | 0.0950 | 0.0508 | 0.0775 | 0.0731 | 0.1145 | 0.1088 | -0.1083 | 0.1568 | 0.1347 | 0.1662 |
| GSE349917 brain tumours | 0.1066 | 0.0965 | 0.1557 | 0.2107 | 0.2088 | 0.4409 | 0.0001 | -0.0059 | 0.0675 | 0.0220 | 0.0220 |
| GSE351850 breast atlas | 0.1527 | 0.1483 | 0.1805 | 0.1989 | 0.1806 | 0.3657 | 0.0364 | 0.0066 | 0.0536 | 0.0436 | 0.0638 |
| Zenodo 15789780 kidney | 0.1342 | 0.1285 | 0.1312 | 0.0573 | 0.0374 | 0.1684 | 0.0756 | 0.0189 | 0.1841 | 0.0856 | 0.1898 |
| Zenodo 17508360 diabetic skin | 0.1354 | 0.1316 | 0.1880 | 0.2581 | 0.2582 | 0.3983 | 0.0785 | 0.0202 | 0.1475 | 0.0941 | -0.0111 |

## grid8 · raw

Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.

| Predictor | r | H&E shared | H&E residual | H&E partial | Cells shared | Cells residual | Cells partial | Joint shared | Joint residual | Joint partial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.30709 | 0.16696 | 0.14013 | 0.17796 | 0.17224 | 0.13485 | 0.17994 | 0.17326 | 0.13383 | 0.17396 |
| molf | 0.28926 | 0.15720 | 0.13206 | 0.16416 | 0.16254 | 0.12672 | 0.16650 | 0.16368 | 0.12558 | 0.15949 |
| molf_composition | 0.14310 | 0.03972 | 0.10338 | 0.12077 | 0.03743 | 0.10567 | 0.12654 | 0.04500 | 0.09810 | 0.11759 |
| public | 0.40252 | 0.20368 | 0.19884 | 0.27299 | 0.24386 | 0.15867 | 0.24023 | 0.21396 | 0.18856 | 0.26743 |
| fixed | 0.39986 | 0.20266 | 0.19720 | 0.27023 | 0.23784 | 0.16202 | 0.24184 | 0.21277 | 0.18710 | 0.26483 |
| within | 0.50853 | 0.21930 | 0.28922 | 0.39331 | 0.25282 | 0.25571 | 0.36906 | 0.23945 | 0.26908 | 0.38434 |
| hne_density | 0.33452 | 0.33452 | 0.00000 | 0.00000 | 0.27328 | 0.06124 | 0.11532 | 0.33452 | -0.00000 | 0.00000 |
| tissue | 0.03290 | 0.03018 | 0.00271 | 0.00370 | 0.04027 | -0.00737 | -0.00859 | 0.03290 | -0.00000 | 0.00000 |
| cell_count | 0.39989 | 0.25204 | 0.14785 | 0.23185 | 0.39989 | -0.00000 | 0.00000 | 0.26051 | 0.13937 | 0.22791 |
| hne_count | 0.32668 | 0.28211 | 0.04457 | 0.10216 | 0.30476 | 0.02191 | 0.05497 | 0.28280 | 0.04388 | 0.10475 |
| rna_minus_gene | 0.46121 | 0.20989 | 0.25133 | 0.34959 | 0.31964 | 0.14158 | 0.25070 | 0.22338 | 0.23784 | 0.34563 |
| public-molf_5draws | 0.09543 | 0.03672 | 0.05872 | 0.09503 | 0.07162 | 0.02382 | 0.06028 | 0.04071 | 0.05473 | 0.09346 |
| public-molf | 0.11326 | 0.04647 | 0.06679 | 0.10884 | 0.08132 | 0.03195 | 0.07373 | 0.05028 | 0.06298 | 0.10793 |
| hne_density-molf_5draws | 0.02744 | 0.16756 | -0.14013 | -0.17796 | 0.10104 | -0.07361 | -0.06463 | 0.16127 | -0.13383 | -0.17396 |
| cell_count-molf_5draws | 0.09280 | 0.08508 | 0.00772 | 0.05389 | 0.22765 | -0.13485 | -0.17994 | 0.08726 | 0.00554 | 0.05395 |
| within-public | 0.10600 | 0.01562 | 0.09038 | 0.12032 | 0.00896 | 0.09704 | 0.12883 | 0.02548 | 0.08052 | 0.11692 |

Unrestricted. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.22569 | 0.08139 | 0.07503 | 0.06510 | 0.09763 | 0.08033 |
| molf | 0.21199 | 0.07727 | 0.07086 | 0.06120 | 0.08935 | 0.07480 |
| molf_composition | 0.04160 | 0.10150 | 0.02359 | 0.07979 | 0.02758 | 0.09319 |
| public | 0.30962 | 0.09290 | 0.12170 | 0.07714 | 0.16934 | 0.10365 |
| fixed | 0.30205 | 0.09782 | 0.11693 | 0.08027 | 0.16265 | 0.10758 |
| within | 0.32589 | 0.18264 | 0.14112 | 0.14810 | 0.19915 | 0.19416 |
| hne_density | 0.33452 | 0.00000 | 0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | 0.03290 | 0.00000 | 0.00271 | 0.00000 | 0.00370 | 0.00000 |
| cell_count | 0.39989 | -0.00000 | 0.14785 | 0.00000 | 0.23185 | 0.00000 |
| hne_count | 0.32668 | -0.00000 | 0.04457 | 0.00000 | 0.10216 | -0.00000 |
| rna_minus_gene | 0.46229 | -0.00108 | 0.25235 | -0.00103 | 0.35109 | -0.00150 |
| public-molf_5draws | 0.08392 | 0.01151 | 0.04667 | 0.01205 | 0.07172 | 0.02332 |
| public-molf | 0.09763 | 0.01563 | 0.05085 | 0.01594 | 0.07999 | 0.02885 |
| hne_density-molf_5draws | 0.10883 | -0.08139 | -0.07503 | -0.06510 | -0.09763 | -0.08033 |
| cell_count-molf_5draws | 0.17419 | -0.08139 | 0.07282 | -0.06510 | 0.13422 | -0.08033 |
| within-public | 0.01627 | 0.08973 | 0.01942 | 0.07096 | 0.02980 | 0.09051 |

Expression and prevalence. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.23547 | 0.07161 | 0.08182 | 0.05831 | 0.10635 | 0.07161 |
| molf | 0.22157 | 0.06769 | 0.07735 | 0.05470 | 0.09760 | 0.06656 |
| molf_composition | 0.05394 | 0.08916 | 0.03236 | 0.07102 | 0.03817 | 0.08259 |
| public | 0.32385 | 0.07867 | 0.13385 | 0.06499 | 0.18700 | 0.08599 |
| fixed | 0.31781 | 0.08205 | 0.12960 | 0.06760 | 0.18127 | 0.08896 |
| within | 0.34830 | 0.16022 | 0.15819 | 0.13103 | 0.22344 | 0.16986 |
| hne_density | 0.33452 | 0.00000 | 0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | 0.03290 | 0.00000 | 0.00271 | 0.00000 | 0.00370 | 0.00000 |
| cell_count | 0.39989 | -0.00000 | 0.14785 | 0.00000 | 0.23185 | -0.00000 |
| hne_count | 0.32668 | 0.00000 | 0.04457 | -0.00000 | 0.10216 | 0.00000 |
| rna_minus_gene | 0.46227 | -0.00106 | 0.25234 | -0.00101 | 0.35107 | -0.00149 |
| public-molf_5draws | 0.08838 | 0.00706 | 0.05203 | 0.00669 | 0.08065 | 0.01438 |
| public-molf | 0.10228 | 0.01098 | 0.05650 | 0.01029 | 0.08940 | 0.01943 |
| hne_density-molf_5draws | 0.09905 | -0.07161 | -0.08182 | -0.05831 | -0.10635 | -0.07161 |
| cell_count-molf_5draws | 0.16441 | -0.07161 | 0.06603 | -0.05831 | 0.12549 | -0.07161 |
| within-public | 0.02445 | 0.08155 | 0.02434 | 0.06604 | 0.03644 | 0.08387 |

Expression and spatial variability. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.23880 | 0.06829 | 0.08408 | 0.05604 | 0.10919 | 0.06877 |
| molf | 0.22468 | 0.06458 | 0.07949 | 0.05257 | 0.10025 | 0.06391 |
| molf_composition | 0.05970 | 0.08340 | 0.03559 | 0.06779 | 0.04222 | 0.07855 |
| public | 0.32685 | 0.07567 | 0.13576 | 0.06308 | 0.18988 | 0.08311 |
| fixed | 0.32067 | 0.07919 | 0.13128 | 0.06592 | 0.18389 | 0.08634 |
| within | 0.35033 | 0.15820 | 0.15920 | 0.13002 | 0.22492 | 0.16838 |
| hne_density | 0.33452 | 0.00000 | 0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | 0.03290 | -0.00000 | 0.00271 | 0.00000 | 0.00370 | -0.00000 |
| cell_count | 0.39989 | -0.00000 | 0.14785 | 0.00000 | 0.23185 | -0.00000 |
| hne_count | 0.32668 | 0.00000 | 0.04457 | 0.00000 | 0.10216 | 0.00000 |
| rna_minus_gene | 0.46228 | -0.00106 | 0.25234 | -0.00101 | 0.35107 | -0.00148 |
| public-molf_5draws | 0.08805 | 0.00738 | 0.05168 | 0.00704 | 0.08069 | 0.01434 |
| public-molf | 0.10217 | 0.01109 | 0.05627 | 0.01051 | 0.08963 | 0.01920 |
| hne_density-molf_5draws | 0.09573 | -0.06829 | -0.08408 | -0.05604 | -0.10919 | -0.06877 |
| cell_count-molf_5draws | 0.16109 | -0.06829 | 0.06376 | -0.05604 | 0.12266 | -0.06877 |
| within-public | 0.02348 | 0.08252 | 0.02344 | 0.06694 | 0.03505 | 0.08527 |

| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |
|---|---|---:|---:|---:|---:|
| molf_5draws | r | 0.30709 | [0.24357, 0.37001] | 8 | 0.007812 |
| molf_5draws | cells_shared | 0.17224 | [0.12363, 0.22290] | 8 | 0.007812 |
| molf_5draws | cells_residual | 0.13485 | [0.10150, 0.16831] | 8 | 0.007812 |
| molf_5draws | cells_partial | 0.17994 | [0.13603, 0.22517] | 8 | 0.007812 |
| molf_5draws | hne_residual | 0.14013 | [0.09873, 0.17610] | 8 | 0.007812 |
| molf_5draws | hne_partial | 0.17796 | [0.12670, 0.22683] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_prevalence | 0.05831 | [0.03590, 0.07851] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_prevalence | 0.07161 | [0.04430, 0.09737] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_spatial | 0.05604 | [0.03497, 0.07488] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_spatial | 0.06877 | [0.04306, 0.09376] | 8 | 0.007812 |
| molf | r | 0.28926 | [0.22864, 0.35175] | 8 | 0.007812 |
| molf | cells_shared | 0.16254 | [0.11574, 0.21104] | 8 | 0.007812 |
| molf | cells_residual | 0.12672 | [0.09399, 0.16048] | 8 | 0.007812 |
| molf | cells_partial | 0.16650 | [0.12216, 0.21263] | 8 | 0.007812 |
| molf | hne_residual | 0.13206 | [0.09079, 0.16824] | 8 | 0.007812 |
| molf | hne_partial | 0.16416 | [0.11054, 0.21428] | 8 | 0.007812 |
| molf | hne_residual_delta_prevalence | 0.05470 | [0.03328, 0.07410] | 8 | 0.007812 |
| molf | hne_partial_delta_prevalence | 0.06656 | [0.04041, 0.09183] | 8 | 0.007812 |
| molf | hne_residual_delta_spatial | 0.05257 | [0.03253, 0.07075] | 8 | 0.007812 |
| molf | hne_partial_delta_spatial | 0.06391 | [0.03919, 0.08791] | 8 | 0.007812 |
| molf_composition | r | 0.14310 | [0.10035, 0.19394] | 8 | 0.007812 |
| molf_composition | cells_shared | 0.03743 | [0.01344, 0.06918] | 7 | 0.023438 |
| molf_composition | cells_residual | 0.10567 | [0.06099, 0.15578] | 8 | 0.007812 |
| molf_composition | cells_partial | 0.12654 | [0.07512, 0.18683] | 8 | 0.007812 |
| molf_composition | hne_residual | 0.10338 | [0.06636, 0.14008] | 8 | 0.007812 |
| molf_composition | hne_partial | 0.12077 | [0.07749, 0.16670] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_prevalence | 0.07102 | [0.04239, 0.09663] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_prevalence | 0.08259 | [0.04958, 0.11239] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_spatial | 0.06779 | [0.04105, 0.09184] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_spatial | 0.07855 | [0.04783, 0.10665] | 8 | 0.007812 |
| public | r | 0.40252 | [0.31554, 0.48238] | 8 | 0.007812 |
| public | cells_shared | 0.24386 | [0.19331, 0.29912] | 8 | 0.007812 |
| public | cells_residual | 0.15867 | [0.10673, 0.20591] | 8 | 0.007812 |
| public | cells_partial | 0.24023 | [0.16112, 0.31090] | 8 | 0.007812 |
| public | hne_residual | 0.19884 | [0.13237, 0.25719] | 8 | 0.007812 |
| public | hne_partial | 0.27299 | [0.18299, 0.35004] | 8 | 0.007812 |
| public | hne_residual_delta_prevalence | 0.06499 | [0.03784, 0.09242] | 8 | 0.007812 |
| public | hne_partial_delta_prevalence | 0.08599 | [0.04993, 0.12196] | 8 | 0.007812 |
| public | hne_residual_delta_spatial | 0.06308 | [0.03570, 0.09175] | 8 | 0.007812 |
| public | hne_partial_delta_spatial | 0.08311 | [0.04813, 0.12150] | 8 | 0.007812 |
| public-molf_5draws | r | 0.09543 | [0.04257, 0.14358] | 7 | 0.023438 |
| public-molf_5draws | cells_shared | 0.07162 | [0.03303, 0.11033] | 7 | 0.015625 |
| public-molf_5draws | cells_residual | 0.02382 | [-0.00138, 0.04610] | 6 | 0.132812 |
| public-molf_5draws | cells_partial | 0.06028 | [0.01893, 0.09558] | 6 | 0.046875 |
| public-molf_5draws | hne_residual | 0.05872 | [0.02254, 0.09415] | 7 | 0.031250 |
| public-molf_5draws | hne_partial | 0.09503 | [0.04853, 0.14074] | 7 | 0.015625 |
| public-molf_5draws | hne_residual_delta_prevalence | 0.00669 | [-0.01373, 0.02346] | 5 | 0.546875 |
| public-molf_5draws | hne_partial_delta_prevalence | 0.01438 | [-0.01019, 0.03431] | 6 | 0.281250 |
| public-molf_5draws | hne_residual_delta_spatial | 0.00704 | [-0.01240, 0.02388] | 5 | 0.507812 |
| public-molf_5draws | hne_partial_delta_spatial | 0.01434 | [-0.00873, 0.03424] | 6 | 0.265625 |
| public-molf | r | 0.11326 | [0.06199, 0.16174] | 7 | 0.015625 |
| public-molf | cells_shared | 0.08132 | [0.04343, 0.12111] | 7 | 0.015625 |
| public-molf | cells_residual | 0.03195 | [0.00664, 0.05439] | 7 | 0.054688 |
| public-molf | cells_partial | 0.07373 | [0.03325, 0.10836] | 7 | 0.023438 |
| public-molf | hne_residual | 0.06679 | [0.03004, 0.10307] | 7 | 0.015625 |
| public-molf | hne_partial | 0.10884 | [0.06156, 0.15490] | 7 | 0.015625 |
| public-molf | hne_residual_delta_prevalence | 0.01029 | [-0.01008, 0.02736] | 5 | 0.359375 |
| public-molf | hne_partial_delta_prevalence | 0.01943 | [-0.00496, 0.04028] | 6 | 0.156250 |
| public-molf | hne_residual_delta_spatial | 0.01051 | [-0.00912, 0.02791] | 5 | 0.359375 |
| public-molf | hne_partial_delta_spatial | 0.01920 | [-0.00411, 0.03967] | 6 | 0.156250 |
| hne_density-molf_5draws | r | 0.02744 | [-0.00993, 0.07588] | 5 | 0.343750 |
| hne_density-molf_5draws | cells_shared | 0.10104 | [0.07282, 0.13394] | 8 | 0.007812 |
| hne_density-molf_5draws | cells_residual | -0.07361 | [-0.11211, -0.03257] | 1 | 0.015625 |
| hne_density-molf_5draws | cells_partial | -0.06463 | [-0.12050, -0.00718] | 3 | 0.093750 |
| hne_density-molf_5draws | hne_residual | -0.14013 | [-0.17610, -0.09873] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial | -0.17796 | [-0.22683, -0.12670] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_prevalence | -0.05831 | [-0.07851, -0.03590] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_prevalence | -0.07161 | [-0.09737, -0.04430] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_spatial | -0.05604 | [-0.07488, -0.03497] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_spatial | -0.06877 | [-0.09376, -0.04306] | 0 | 0.007812 |
| cell_count-molf_5draws | r | 0.09280 | [0.04966, 0.13687] | 7 | 0.015625 |
| cell_count-molf_5draws | cells_shared | 0.22765 | [0.18564, 0.26620] | 8 | 0.007812 |
| cell_count-molf_5draws | cells_residual | -0.13485 | [-0.16831, -0.10150] | 0 | 0.007812 |
| cell_count-molf_5draws | cells_partial | -0.17994 | [-0.22517, -0.13603] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual | 0.00772 | [-0.04252, 0.05928] | 3 | 0.781250 |
| cell_count-molf_5draws | hne_partial | 0.05389 | [-0.00339, 0.10826] | 7 | 0.125000 |
| cell_count-molf_5draws | hne_residual_delta_prevalence | -0.05831 | [-0.07851, -0.03590] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_prevalence | -0.07161 | [-0.09737, -0.04430] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual_delta_spatial | -0.05604 | [-0.07488, -0.03497] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_spatial | -0.06877 | [-0.09376, -0.04306] | 0 | 0.007812 |
| within-public | r | 0.10600 | [0.07053, 0.14465] | 8 | 0.007812 |
| within-public | cells_shared | 0.00896 | [-0.01670, 0.03764] | 3 | 0.554688 |
| within-public | cells_residual | 0.09704 | [0.05614, 0.13498] | 8 | 0.007812 |
| within-public | cells_partial | 0.12883 | [0.08437, 0.17203] | 8 | 0.007812 |
| within-public | hne_residual | 0.09038 | [0.05868, 0.12238] | 8 | 0.007812 |
| within-public | hne_partial | 0.12032 | [0.08404, 0.15747] | 8 | 0.007812 |
| within-public | hne_residual_delta_prevalence | 0.06604 | [0.03910, 0.09272] | 8 | 0.007812 |
| within-public | hne_partial_delta_prevalence | 0.08387 | [0.05016, 0.11622] | 8 | 0.007812 |
| within-public | hne_residual_delta_spatial | 0.06694 | [0.04021, 0.09234] | 8 | 0.007812 |
| within-public | hne_partial_delta_spatial | 0.08527 | [0.05190, 0.11768] | 8 | 0.007812 |

| Study | molf_5draws | molf | molf_composition | public | fixed | within | hne_density | tissue | cell_count | hne_count | rna_minus_gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.1799 | 0.1741 | 0.0404 | 0.2748 | 0.2782 | 0.4884 | 0.3526 | 0.1152 | 0.3621 | 0.3083 | 0.4338 |
| GSE311609 lung and breast | 0.2513 | 0.2402 | 0.1293 | 0.4326 | 0.4337 | 0.5094 | 0.2310 | 0.0381 | 0.3683 | 0.2577 | 0.5389 |
| GSE312932 systemic sclerosis skin | 0.3608 | 0.3330 | 0.0944 | 0.5566 | 0.5518 | 0.5809 | 0.4162 | -0.0736 | 0.5446 | 0.3631 | 0.5675 |
| GSE335962 bone marrow | 0.3528 | 0.3226 | 0.1476 | 0.3175 | 0.3167 | 0.3928 | 0.4048 | -0.2098 | 0.4078 | 0.3876 | 0.3642 |
| GSE349917 brain tumours | 0.2547 | 0.2303 | 0.1290 | 0.3760 | 0.3792 | 0.5150 | 0.2568 | 0.1152 | 0.3420 | 0.2524 | 0.4457 |
| GSE351850 breast atlas | 0.4438 | 0.4311 | 0.2958 | 0.5522 | 0.5439 | 0.6771 | 0.4371 | 0.1788 | 0.4358 | 0.4377 | 0.5450 |
| Zenodo 15789780 kidney | 0.2057 | 0.1911 | 0.1456 | 0.2136 | 0.2129 | 0.3362 | 0.2096 | 0.0015 | 0.2976 | 0.2164 | 0.3820 |
| Zenodo 17508360 diabetic skin | 0.4077 | 0.3917 | 0.1628 | 0.4969 | 0.4825 | 0.5684 | 0.3681 | 0.0978 | 0.4410 | 0.3903 | 0.4126 |

## grid8 · cp

Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.

| Predictor | r | H&E shared | H&E residual | H&E partial | Cells shared | Cells residual | Cells partial | Joint shared | Joint residual | Joint partial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.11168 | 0.04245 | 0.06922 | 0.08084 | 0.05019 | 0.06149 | 0.06980 | 0.04656 | 0.06511 | 0.07732 |
| molf | 0.10561 | 0.04028 | 0.06533 | 0.07534 | 0.04749 | 0.05812 | 0.06543 | 0.04448 | 0.06113 | 0.07163 |
| molf_composition | 0.12184 | 0.03038 | 0.09146 | 0.10042 | 0.02912 | 0.09273 | 0.10080 | 0.03545 | 0.08639 | 0.09718 |
| public | 0.14824 | 0.04080 | 0.10744 | 0.12250 | 0.04432 | 0.10391 | 0.11813 | 0.04754 | 0.10070 | 0.11874 |
| fixed | 0.14176 | 0.03521 | 0.10655 | 0.11940 | 0.03719 | 0.10458 | 0.11678 | 0.04144 | 0.10033 | 0.11604 |
| within | 0.27894 | 0.06640 | 0.21254 | 0.24567 | 0.06820 | 0.21074 | 0.24072 | 0.08159 | 0.19735 | 0.23823 |
| hne_density | 0.04720 | 0.04720 | -0.00000 | 0.00000 | 0.05488 | -0.00768 | -0.00955 | 0.04720 | 0.00000 | 0.00000 |
| tissue | -0.01883 | -0.00641 | -0.01242 | -0.01346 | -0.00288 | -0.01595 | -0.01761 | -0.01883 | 0.00000 | 0.00000 |
| cell_count | 0.08963 | 0.03523 | 0.05440 | 0.07513 | 0.08963 | -0.00000 | 0.00000 | 0.03928 | 0.05035 | 0.07279 |
| hne_count | 0.05367 | 0.04044 | 0.01323 | 0.02819 | 0.06231 | -0.00864 | -0.01253 | 0.04165 | 0.01202 | 0.02660 |
| rna_minus_gene | 0.06512 | 0.02845 | 0.03667 | 0.04411 | 0.07485 | -0.00973 | -0.00468 | 0.03326 | 0.03186 | 0.04118 |
| public-molf_5draws | 0.03656 | -0.00165 | 0.03821 | 0.04166 | -0.00587 | 0.04243 | 0.04833 | 0.00097 | 0.03558 | 0.04141 |
| public-molf | 0.04262 | 0.00052 | 0.04210 | 0.04716 | -0.00316 | 0.04579 | 0.05270 | 0.00306 | 0.03957 | 0.04711 |
| hne_density-molf_5draws | -0.06448 | 0.00475 | -0.06922 | -0.08084 | 0.00469 | -0.06917 | -0.07934 | 0.00064 | -0.06511 | -0.07732 |
| cell_count-molf_5draws | -0.02205 | -0.00722 | -0.01483 | -0.00571 | 0.03944 | -0.06149 | -0.06980 | -0.00728 | -0.01476 | -0.00453 |
| within-public | 0.13071 | 0.02560 | 0.10510 | 0.12317 | 0.02388 | 0.10683 | 0.12259 | 0.03406 | 0.09665 | 0.11949 |

Unrestricted. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.03844 | 0.07324 | 0.00882 | 0.06040 | 0.01097 | 0.06987 |
| molf | 0.03622 | 0.06940 | 0.00839 | 0.05694 | 0.01006 | 0.06528 |
| molf_composition | 0.01627 | 0.10557 | 0.00828 | 0.08317 | 0.00919 | 0.09123 |
| public | 0.02487 | 0.12337 | 0.01419 | 0.09324 | 0.01606 | 0.10644 |
| fixed | 0.02090 | 0.12086 | 0.01218 | 0.09437 | 0.01369 | 0.10571 |
| within | 0.03805 | 0.24090 | 0.02514 | 0.18740 | 0.02834 | 0.21733 |
| hne_density | 0.04720 | 0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.01883 | 0.00000 | -0.01242 | -0.00000 | -0.01346 | 0.00000 |
| cell_count | 0.08963 | 0.00000 | 0.05440 | -0.00000 | 0.07513 | 0.00000 |
| hne_count | 0.05367 | 0.00000 | 0.01323 | 0.00000 | 0.02819 | -0.00000 |
| rna_minus_gene | 0.06665 | -0.00153 | 0.03813 | -0.00147 | 0.04613 | -0.00203 |
| public-molf_5draws | -0.01357 | 0.05013 | 0.00537 | 0.03284 | 0.00509 | 0.03657 |
| public-molf | -0.01135 | 0.05397 | 0.00580 | 0.03630 | 0.00600 | 0.04116 |
| hne_density-molf_5draws | 0.00876 | -0.07324 | -0.00882 | -0.06040 | -0.01097 | -0.06987 |
| cell_count-molf_5draws | 0.05119 | -0.07324 | 0.04558 | -0.06040 | 0.06416 | -0.06987 |
| within-public | 0.01318 | 0.11753 | 0.01095 | 0.09416 | 0.01228 | 0.11089 |

Expression and prevalence. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.04310 | 0.06858 | 0.01309 | 0.05613 | 0.01600 | 0.06484 |
| molf | 0.04064 | 0.06497 | 0.01244 | 0.05290 | 0.01480 | 0.06055 |
| molf_composition | 0.02369 | 0.09815 | 0.01433 | 0.07713 | 0.01584 | 0.08458 |
| public | 0.03353 | 0.11471 | 0.02172 | 0.08572 | 0.02447 | 0.09803 |
| fixed | 0.02886 | 0.11290 | 0.01910 | 0.08745 | 0.02127 | 0.09813 |
| within | 0.05077 | 0.22818 | 0.03434 | 0.17820 | 0.03935 | 0.20632 |
| hne_density | 0.04720 | -0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.01883 | -0.00000 | -0.01242 | -0.00000 | -0.01346 | -0.00000 |
| cell_count | 0.08963 | -0.00000 | 0.05440 | -0.00000 | 0.07513 | -0.00000 |
| hne_count | 0.05367 | 0.00000 | 0.01323 | 0.00000 | 0.02819 | -0.00000 |
| rna_minus_gene | 0.06664 | -0.00152 | 0.03812 | -0.00146 | 0.04613 | -0.00202 |
| public-molf_5draws | -0.00957 | 0.04613 | 0.00862 | 0.02959 | 0.00846 | 0.03320 |
| public-molf | -0.00711 | 0.04974 | 0.00928 | 0.03282 | 0.00967 | 0.03749 |
| hne_density-molf_5draws | 0.00410 | -0.06858 | -0.01309 | -0.05613 | -0.01600 | -0.06484 |
| cell_count-molf_5draws | 0.04653 | -0.06858 | 0.04131 | -0.05613 | 0.05913 | -0.06484 |
| within-public | 0.01724 | 0.11347 | 0.01262 | 0.09248 | 0.01488 | 0.10829 |

Expression and spatial variability. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.04672 | 0.06496 | 0.01525 | 0.05398 | 0.01841 | 0.06243 |
| molf | 0.04406 | 0.06155 | 0.01442 | 0.05092 | 0.01699 | 0.05835 |
| molf_composition | 0.02873 | 0.09312 | 0.01724 | 0.07422 | 0.01922 | 0.08120 |
| public | 0.03883 | 0.10940 | 0.02390 | 0.08354 | 0.02727 | 0.09523 |
| fixed | 0.03211 | 0.10965 | 0.02009 | 0.08646 | 0.02257 | 0.09684 |
| within | 0.05460 | 0.22435 | 0.03619 | 0.17635 | 0.04146 | 0.20421 |
| hne_density | 0.04720 | 0.00000 | 0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.01883 | 0.00000 | -0.01242 | 0.00000 | -0.01346 | -0.00000 |
| cell_count | 0.08963 | -0.00000 | 0.05440 | -0.00000 | 0.07513 | -0.00000 |
| hne_count | 0.05367 | 0.00000 | 0.01323 | -0.00000 | 0.02819 | -0.00000 |
| rna_minus_gene | 0.06664 | -0.00152 | 0.03812 | -0.00145 | 0.04612 | -0.00201 |
| public-molf_5draws | -0.00788 | 0.04444 | 0.00865 | 0.02956 | 0.00886 | 0.03280 |
| public-molf | -0.00523 | 0.04785 | 0.00948 | 0.03263 | 0.01028 | 0.03687 |
| hne_density-molf_5draws | 0.00048 | -0.06496 | -0.01525 | -0.05398 | -0.01841 | -0.06243 |
| cell_count-molf_5draws | 0.04291 | -0.06496 | 0.03915 | -0.05398 | 0.05672 | -0.06243 |
| within-public | 0.01576 | 0.11495 | 0.01229 | 0.09281 | 0.01418 | 0.10898 |

| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |
|---|---|---:|---:|---:|---:|
| molf_5draws | r | 0.11168 | [0.09205, 0.13094] | 8 | 0.007812 |
| molf_5draws | cells_shared | 0.05019 | [0.02757, 0.07907] | 8 | 0.007812 |
| molf_5draws | cells_residual | 0.06149 | [0.03538, 0.08356] | 7 | 0.015625 |
| molf_5draws | cells_partial | 0.06980 | [0.03949, 0.09521] | 7 | 0.015625 |
| molf_5draws | hne_residual | 0.06922 | [0.04744, 0.08780] | 8 | 0.007812 |
| molf_5draws | hne_partial | 0.08084 | [0.05712, 0.10190] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_prevalence | 0.05613 | [0.03334, 0.07577] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_prevalence | 0.06484 | [0.03831, 0.08816] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_spatial | 0.05398 | [0.03239, 0.07261] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_spatial | 0.06243 | [0.03720, 0.08473] | 8 | 0.007812 |
| molf | r | 0.10561 | [0.08598, 0.12524] | 8 | 0.007812 |
| molf | cells_shared | 0.04749 | [0.02584, 0.07479] | 8 | 0.007812 |
| molf | cells_residual | 0.05812 | [0.03321, 0.07937] | 7 | 0.015625 |
| molf | cells_partial | 0.06543 | [0.03628, 0.08986] | 7 | 0.015625 |
| molf | hne_residual | 0.06533 | [0.04448, 0.08309] | 8 | 0.007812 |
| molf | hne_partial | 0.07534 | [0.05236, 0.09589] | 8 | 0.007812 |
| molf | hne_residual_delta_prevalence | 0.05290 | [0.03147, 0.07156] | 8 | 0.007812 |
| molf | hne_partial_delta_prevalence | 0.06055 | [0.03559, 0.08250] | 8 | 0.007812 |
| molf | hne_residual_delta_spatial | 0.05092 | [0.03051, 0.06857] | 8 | 0.007812 |
| molf | hne_partial_delta_spatial | 0.05835 | [0.03497, 0.07962] | 8 | 0.007812 |
| molf_composition | r | 0.12184 | [0.08564, 0.15487] | 8 | 0.007812 |
| molf_composition | cells_shared | 0.02912 | [0.02084, 0.03884] | 8 | 0.007812 |
| molf_composition | cells_residual | 0.09273 | [0.05405, 0.12779] | 8 | 0.007812 |
| molf_composition | cells_partial | 0.10080 | [0.05910, 0.13867] | 8 | 0.007812 |
| molf_composition | hne_residual | 0.09146 | [0.05684, 0.12241] | 8 | 0.007812 |
| molf_composition | hne_partial | 0.10042 | [0.06365, 0.13414] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_prevalence | 0.07713 | [0.04568, 0.10447] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_prevalence | 0.08458 | [0.04992, 0.11485] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_spatial | 0.07422 | [0.04396, 0.10075] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_spatial | 0.08120 | [0.04833, 0.11026] | 8 | 0.007812 |
| public | r | 0.14824 | [0.10258, 0.19540] | 8 | 0.007812 |
| public | cells_shared | 0.04432 | [0.03344, 0.05568] | 8 | 0.007812 |
| public | cells_residual | 0.10391 | [0.05883, 0.14976] | 8 | 0.007812 |
| public | cells_partial | 0.11813 | [0.06826, 0.16840] | 8 | 0.007812 |
| public | hne_residual | 0.10744 | [0.06687, 0.14927] | 8 | 0.007812 |
| public | hne_partial | 0.12250 | [0.07710, 0.16958] | 8 | 0.007812 |
| public | hne_residual_delta_prevalence | 0.08572 | [0.05052, 0.11977] | 8 | 0.007812 |
| public | hne_partial_delta_prevalence | 0.09803 | [0.05797, 0.13743] | 8 | 0.007812 |
| public | hne_residual_delta_spatial | 0.08354 | [0.04882, 0.11791] | 8 | 0.007812 |
| public | hne_partial_delta_spatial | 0.09523 | [0.05593, 0.13409] | 8 | 0.007812 |
| public-molf_5draws | r | 0.03656 | [-0.00803, 0.07815] | 6 | 0.156250 |
| public-molf_5draws | cells_shared | -0.00587 | [-0.02709, 0.01244] | 5 | 0.593750 |
| public-molf_5draws | cells_residual | 0.04243 | [0.00940, 0.07717] | 7 | 0.046875 |
| public-molf_5draws | cells_partial | 0.04833 | [0.01323, 0.08515] | 7 | 0.046875 |
| public-molf_5draws | hne_residual | 0.03821 | [0.00649, 0.07106] | 7 | 0.070312 |
| public-molf_5draws | hne_partial | 0.04166 | [0.00658, 0.07645] | 7 | 0.070312 |
| public-molf_5draws | hne_residual_delta_prevalence | 0.02959 | [0.00460, 0.05000] | 7 | 0.062500 |
| public-molf_5draws | hne_partial_delta_prevalence | 0.03320 | [0.00547, 0.05595] | 7 | 0.062500 |
| public-molf_5draws | hne_residual_delta_spatial | 0.02956 | [0.00563, 0.04967] | 7 | 0.054688 |
| public-molf_5draws | hne_partial_delta_spatial | 0.03280 | [0.00621, 0.05446] | 7 | 0.054688 |
| public-molf | r | 0.04262 | [-0.00164, 0.08409] | 6 | 0.125000 |
| public-molf | cells_shared | -0.00316 | [-0.02305, 0.01404] | 5 | 0.765625 |
| public-molf | cells_residual | 0.04579 | [0.01274, 0.08099] | 7 | 0.046875 |
| public-molf | cells_partial | 0.05270 | [0.01678, 0.09013] | 7 | 0.031250 |
| public-molf | hne_residual | 0.04210 | [0.01009, 0.07537] | 7 | 0.062500 |
| public-molf | hne_partial | 0.04716 | [0.01147, 0.08266] | 7 | 0.046875 |
| public-molf | hne_residual_delta_prevalence | 0.03282 | [0.00804, 0.05376] | 7 | 0.046875 |
| public-molf | hne_partial_delta_prevalence | 0.03749 | [0.00981, 0.06108] | 7 | 0.046875 |
| public-molf | hne_residual_delta_spatial | 0.03263 | [0.00862, 0.05339] | 7 | 0.046875 |
| public-molf | hne_partial_delta_spatial | 0.03687 | [0.01032, 0.05929] | 7 | 0.046875 |
| hne_density-molf_5draws | r | -0.06448 | [-0.09460, -0.03068] | 1 | 0.023438 |
| hne_density-molf_5draws | cells_shared | 0.00469 | [-0.01133, 0.01938] | 4 | 0.609375 |
| hne_density-molf_5draws | cells_residual | -0.06917 | [-0.09347, -0.04151] | 0 | 0.007812 |
| hne_density-molf_5draws | cells_partial | -0.07934 | [-0.10914, -0.04572] | 1 | 0.015625 |
| hne_density-molf_5draws | hne_residual | -0.06922 | [-0.08780, -0.04744] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial | -0.08084 | [-0.10190, -0.05712] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_prevalence | -0.05613 | [-0.07577, -0.03334] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_prevalence | -0.06484 | [-0.08816, -0.03831] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_spatial | -0.05398 | [-0.07261, -0.03239] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_spatial | -0.06243 | [-0.08473, -0.03720] | 0 | 0.007812 |
| cell_count-molf_5draws | r | -0.02205 | [-0.06852, 0.02420] | 4 | 0.421875 |
| cell_count-molf_5draws | cells_shared | 0.03944 | [0.00640, 0.07160] | 6 | 0.070312 |
| cell_count-molf_5draws | cells_residual | -0.06149 | [-0.08356, -0.03538] | 1 | 0.015625 |
| cell_count-molf_5draws | cells_partial | -0.06980 | [-0.09521, -0.03949] | 1 | 0.015625 |
| cell_count-molf_5draws | hne_residual | -0.01483 | [-0.05371, 0.02350] | 4 | 0.523438 |
| cell_count-molf_5draws | hne_partial | -0.00571 | [-0.05398, 0.04258] | 4 | 0.804688 |
| cell_count-molf_5draws | hne_residual_delta_prevalence | -0.05613 | [-0.07577, -0.03334] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_prevalence | -0.06484 | [-0.08816, -0.03831] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual_delta_spatial | -0.05398 | [-0.07261, -0.03239] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_spatial | -0.06243 | [-0.08473, -0.03720] | 0 | 0.007812 |
| within-public | r | 0.13071 | [0.07653, 0.18235] | 8 | 0.007812 |
| within-public | cells_shared | 0.02388 | [0.01102, 0.03757] | 7 | 0.023438 |
| within-public | cells_residual | 0.10683 | [0.06252, 0.14855] | 8 | 0.007812 |
| within-public | cells_partial | 0.12259 | [0.07062, 0.17204] | 8 | 0.007812 |
| within-public | hne_residual | 0.10510 | [0.06429, 0.14322] | 8 | 0.007812 |
| within-public | hne_partial | 0.12317 | [0.07245, 0.17173] | 8 | 0.007812 |
| within-public | hne_residual_delta_prevalence | 0.09248 | [0.05093, 0.13188] | 8 | 0.007812 |
| within-public | hne_partial_delta_prevalence | 0.10829 | [0.05865, 0.15653] | 8 | 0.007812 |
| within-public | hne_residual_delta_spatial | 0.09281 | [0.05172, 0.13189] | 8 | 0.007812 |
| within-public | hne_partial_delta_spatial | 0.10898 | [0.05912, 0.15699] | 8 | 0.007812 |

| Study | molf_5draws | molf | molf_composition | public | fixed | within | hne_density | tissue | cell_count | hne_count | rna_minus_gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.0934 | 0.0901 | 0.1088 | 0.1322 | 0.1419 | 0.3656 | -0.0060 | -0.0342 | -0.0228 | -0.0516 | -0.0500 |
| GSE311609 lung and breast | 0.0845 | 0.0794 | 0.1248 | 0.1596 | 0.1523 | 0.2784 | -0.0053 | -0.0114 | 0.0032 | 0.0013 | 0.0085 |
| GSE312932 systemic sclerosis skin | 0.0636 | 0.0581 | 0.0307 | 0.0774 | 0.0700 | 0.0804 | 0.0568 | -0.0176 | 0.1167 | 0.0714 | 0.1301 |
| GSE335962 bone marrow | 0.1285 | 0.1204 | 0.0618 | 0.0912 | 0.0856 | 0.1276 | 0.1487 | -0.1309 | 0.1905 | 0.1717 | 0.1937 |
| GSE349917 brain tumours | 0.1054 | 0.0945 | 0.1557 | 0.2130 | 0.2102 | 0.4432 | -0.0020 | -0.0099 | 0.0630 | 0.0205 | 0.0169 |
| GSE351850 breast atlas | 0.1534 | 0.1488 | 0.1814 | 0.2006 | 0.1822 | 0.3711 | 0.0355 | 0.0054 | 0.0506 | 0.0425 | 0.0602 |
| Zenodo 15789780 kidney | 0.1270 | 0.1200 | 0.1285 | 0.0548 | 0.0347 | 0.1697 | 0.0710 | 0.0196 | 0.1707 | 0.0772 | 0.1746 |
| Zenodo 17508360 diabetic skin | 0.1375 | 0.1336 | 0.1831 | 0.2570 | 0.2571 | 0.3956 | 0.0789 | 0.0283 | 0.1452 | 0.0964 | -0.0131 |

## abundant · raw

Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.

| Predictor | r | H&E shared | H&E residual | H&E partial | Cells shared | Cells residual | Cells partial | Joint shared | Joint residual | Joint partial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.39548 | 0.22062 | 0.17487 | 0.23888 | 0.24388 | 0.15160 | 0.22009 | 0.23263 | 0.16285 | 0.22898 |
| molf | 0.37722 | 0.21129 | 0.16593 | 0.22366 | 0.23335 | 0.14387 | 0.20732 | 0.22277 | 0.15445 | 0.21382 |
| molf_composition | 0.18743 | 0.05575 | 0.13169 | 0.16150 | 0.06605 | 0.12138 | 0.15399 | 0.06378 | 0.12366 | 0.15657 |
| public | 0.50109 | 0.24680 | 0.25429 | 0.36552 | 0.32838 | 0.17271 | 0.28380 | 0.26401 | 0.23707 | 0.35683 |
| fixed | 0.49988 | 0.24876 | 0.25113 | 0.36268 | 0.32454 | 0.17534 | 0.28613 | 0.26558 | 0.23431 | 0.35396 |
| within | 0.61594 | 0.25918 | 0.35676 | 0.50533 | 0.32964 | 0.28630 | 0.44447 | 0.28807 | 0.32787 | 0.49356 |
| hne_density | 0.40080 | 0.40080 | -0.00000 | 0.00000 | 0.33434 | 0.06646 | 0.12903 | 0.40080 | -0.00000 | 0.00000 |
| tissue | 0.09569 | 0.06357 | 0.03211 | 0.03804 | 0.08817 | 0.00752 | 0.00875 | 0.09569 | -0.00000 | 0.00000 |
| cell_count | 0.51022 | 0.28037 | 0.22985 | 0.35502 | 0.51022 | -0.00000 | 0.00000 | 0.30072 | 0.20950 | 0.34106 |
| hne_count | 0.41022 | 0.33111 | 0.07912 | 0.17049 | 0.38055 | 0.02967 | 0.07333 | 0.34256 | 0.06767 | 0.15918 |
| rna_minus_gene | 0.56757 | 0.22701 | 0.34056 | 0.46860 | 0.42344 | 0.14413 | 0.28899 | 0.25325 | 0.31433 | 0.45710 |
| public-molf_5draws | 0.10560 | 0.02618 | 0.07942 | 0.12664 | 0.08449 | 0.02111 | 0.06372 | 0.03138 | 0.07422 | 0.12784 |
| public-molf | 0.12387 | 0.03551 | 0.08836 | 0.14186 | 0.09503 | 0.02884 | 0.07648 | 0.04124 | 0.08263 | 0.14301 |
| hne_density-molf_5draws | 0.00531 | 0.18018 | -0.17487 | -0.23888 | 0.09046 | -0.08515 | -0.09105 | 0.16816 | -0.16285 | -0.22898 |
| cell_count-molf_5draws | 0.11474 | 0.05975 | 0.05498 | 0.11614 | 0.26634 | -0.15160 | -0.22009 | 0.06809 | 0.04665 | 0.11207 |
| within-public | 0.11485 | 0.01239 | 0.10247 | 0.13981 | 0.00126 | 0.11359 | 0.16066 | 0.02406 | 0.09079 | 0.13673 |

Unrestricted. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.31131 | 0.08418 | 0.10650 | 0.06837 | 0.15299 | 0.08589 |
| molf | 0.29704 | 0.08018 | 0.10121 | 0.06472 | 0.14273 | 0.08093 |
| molf_composition | 0.07847 | 0.10896 | 0.04557 | 0.08612 | 0.05904 | 0.10245 |
| public | 0.40582 | 0.09527 | 0.17449 | 0.07980 | 0.25971 | 0.10581 |
| fixed | 0.40132 | 0.09857 | 0.16871 | 0.08242 | 0.25343 | 0.10924 |
| within | 0.42806 | 0.18788 | 0.20141 | 0.15534 | 0.30196 | 0.20337 |
| hne_density | 0.40080 | 0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | 0.09569 | 0.00000 | 0.03211 | 0.00000 | 0.03804 | 0.00000 |
| cell_count | 0.51022 | -0.00000 | 0.22985 | 0.00000 | 0.35502 | 0.00000 |
| hne_count | 0.41022 | -0.00000 | 0.07912 | 0.00000 | 0.17049 | 0.00000 |
| rna_minus_gene | 0.56867 | -0.00110 | 0.34161 | -0.00105 | 0.47008 | -0.00148 |
| public-molf_5draws | 0.09451 | 0.01109 | 0.06799 | 0.01143 | 0.10672 | 0.01993 |
| public-molf | 0.10878 | 0.01509 | 0.07327 | 0.01509 | 0.11698 | 0.02488 |
| hne_density-molf_5draws | 0.08949 | -0.08418 | -0.10650 | -0.06837 | -0.15299 | -0.08589 |
| cell_count-molf_5draws | 0.19891 | -0.08418 | 0.12335 | -0.06837 | 0.20203 | -0.08589 |
| within-public | 0.02224 | 0.09261 | 0.02693 | 0.07554 | 0.04225 | 0.09756 |

Expression and prevalence. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.31954 | 0.07594 | 0.11325 | 0.06162 | 0.16139 | 0.07749 |
| molf | 0.30500 | 0.07222 | 0.10778 | 0.05815 | 0.15084 | 0.07282 |
| molf_composition | 0.08879 | 0.09864 | 0.05467 | 0.07702 | 0.06943 | 0.09207 |
| public | 0.41680 | 0.08429 | 0.18437 | 0.06991 | 0.27305 | 0.09247 |
| fixed | 0.41304 | 0.08685 | 0.17898 | 0.07215 | 0.26750 | 0.09517 |
| within | 0.44574 | 0.17020 | 0.21686 | 0.13989 | 0.32265 | 0.18268 |
| hne_density | 0.40080 | -0.00000 | -0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | 0.09569 | 0.00000 | 0.03211 | -0.00000 | 0.03804 | 0.00000 |
| cell_count | 0.51022 | 0.00000 | 0.22985 | -0.00000 | 0.35502 | -0.00000 |
| hne_count | 0.41022 | -0.00000 | 0.07912 | 0.00000 | 0.17049 | 0.00000 |
| rna_minus_gene | 0.56863 | -0.00106 | 0.34157 | -0.00101 | 0.47004 | -0.00144 |
| public-molf_5draws | 0.09726 | 0.00834 | 0.07112 | 0.00830 | 0.11166 | 0.01498 |
| public-molf | 0.11180 | 0.01207 | 0.07659 | 0.01176 | 0.12221 | 0.01965 |
| hne_density-molf_5draws | 0.08126 | -0.07594 | -0.11325 | -0.06162 | -0.16139 | -0.07749 |
| cell_count-molf_5draws | 0.19068 | -0.07594 | 0.11660 | -0.06162 | 0.19363 | -0.07749 |
| within-public | 0.02894 | 0.08591 | 0.03249 | 0.06998 | 0.04960 | 0.09021 |

Expression and spatial variability. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.32395 | 0.07153 | 0.11498 | 0.05988 | 0.16394 | 0.07494 |
| molf | 0.30920 | 0.06802 | 0.10928 | 0.05665 | 0.15309 | 0.07057 |
| molf_composition | 0.09611 | 0.09132 | 0.05680 | 0.07489 | 0.07310 | 0.08840 |
| public | 0.42202 | 0.07907 | 0.18698 | 0.06730 | 0.27746 | 0.08806 |
| fixed | 0.41854 | 0.08134 | 0.18158 | 0.06955 | 0.27193 | 0.09075 |
| within | 0.44910 | 0.16684 | 0.21769 | 0.13906 | 0.32475 | 0.18058 |
| hne_density | 0.40080 | 0.00000 | -0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | 0.09569 | -0.00000 | 0.03211 | -0.00000 | 0.03804 | 0.00000 |
| cell_count | 0.51022 | 0.00000 | 0.22985 | -0.00000 | 0.35502 | -0.00000 |
| hne_count | 0.41022 | -0.00000 | 0.07912 | 0.00000 | 0.17049 | -0.00000 |
| rna_minus_gene | 0.56864 | -0.00107 | 0.34158 | -0.00102 | 0.47005 | -0.00145 |
| public-molf_5draws | 0.09807 | 0.00754 | 0.07200 | 0.00742 | 0.11352 | 0.01312 |
| public-molf | 0.11282 | 0.01105 | 0.07770 | 0.01066 | 0.12437 | 0.01749 |
| hne_density-molf_5draws | 0.07684 | -0.07153 | -0.11498 | -0.05988 | -0.16394 | -0.07494 |
| cell_count-molf_5draws | 0.18627 | -0.07153 | 0.11487 | -0.05988 | 0.19108 | -0.07494 |
| within-public | 0.02708 | 0.08778 | 0.03071 | 0.07176 | 0.04729 | 0.09252 |

| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |
|---|---|---:|---:|---:|---:|
| molf_5draws | r | 0.39548 | [0.31298, 0.47703] | 8 | 0.007812 |
| molf_5draws | cells_shared | 0.24388 | [0.17862, 0.32055] | 8 | 0.007812 |
| molf_5draws | cells_residual | 0.15160 | [0.11074, 0.19278] | 8 | 0.007812 |
| molf_5draws | cells_partial | 0.22009 | [0.15673, 0.28875] | 8 | 0.007812 |
| molf_5draws | hne_residual | 0.17487 | [0.14218, 0.20751] | 8 | 0.007812 |
| molf_5draws | hne_partial | 0.23888 | [0.19844, 0.28248] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_prevalence | 0.06162 | [0.03939, 0.08247] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_prevalence | 0.07749 | [0.04934, 0.10497] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_spatial | 0.05988 | [0.03833, 0.08089] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_spatial | 0.07494 | [0.04809, 0.10273] | 8 | 0.007812 |
| molf | r | 0.37722 | [0.29548, 0.45896] | 8 | 0.007812 |
| molf | cells_shared | 0.23335 | [0.16861, 0.30855] | 8 | 0.007812 |
| molf | cells_residual | 0.14387 | [0.10426, 0.18409] | 8 | 0.007812 |
| molf | cells_partial | 0.20732 | [0.14599, 0.27321] | 8 | 0.007812 |
| molf | hne_residual | 0.16593 | [0.13376, 0.19908] | 8 | 0.007812 |
| molf | hne_partial | 0.22366 | [0.18386, 0.26751] | 8 | 0.007812 |
| molf | hne_residual_delta_prevalence | 0.05815 | [0.03700, 0.07850] | 8 | 0.007812 |
| molf | hne_partial_delta_prevalence | 0.07282 | [0.04594, 0.09929] | 8 | 0.007812 |
| molf | hne_residual_delta_spatial | 0.05665 | [0.03594, 0.07714] | 8 | 0.007812 |
| molf | hne_partial_delta_spatial | 0.07057 | [0.04516, 0.09731] | 8 | 0.007812 |
| molf_composition | r | 0.18743 | [0.12796, 0.24967] | 8 | 0.007812 |
| molf_composition | cells_shared | 0.06605 | [0.02134, 0.13113] | 7 | 0.015625 |
| molf_composition | cells_residual | 0.12138 | [0.07928, 0.16981] | 8 | 0.007812 |
| molf_composition | cells_partial | 0.15399 | [0.10378, 0.21369] | 8 | 0.007812 |
| molf_composition | hne_residual | 0.13169 | [0.10042, 0.16489] | 8 | 0.007812 |
| molf_composition | hne_partial | 0.16150 | [0.12469, 0.20127] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_prevalence | 0.07702 | [0.04802, 0.10330] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_prevalence | 0.09207 | [0.05978, 0.12155] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_spatial | 0.07489 | [0.04681, 0.10208] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_spatial | 0.08840 | [0.05769, 0.11884] | 8 | 0.007812 |
| public | r | 0.50109 | [0.41598, 0.58410] | 8 | 0.007812 |
| public | cells_shared | 0.32838 | [0.26364, 0.39752] | 8 | 0.007812 |
| public | cells_residual | 0.17271 | [0.11874, 0.22082] | 8 | 0.007812 |
| public | cells_partial | 0.28380 | [0.19264, 0.36719] | 8 | 0.007812 |
| public | hne_residual | 0.25429 | [0.19932, 0.30437] | 8 | 0.007812 |
| public | hne_partial | 0.36552 | [0.28548, 0.43694] | 8 | 0.007812 |
| public | hne_residual_delta_prevalence | 0.06991 | [0.04142, 0.09948] | 8 | 0.007812 |
| public | hne_partial_delta_prevalence | 0.09247 | [0.05509, 0.13087] | 8 | 0.007812 |
| public | hne_residual_delta_spatial | 0.06730 | [0.03748, 0.09966] | 8 | 0.007812 |
| public | hne_partial_delta_spatial | 0.08806 | [0.05007, 0.12881] | 8 | 0.007812 |
| public-molf_5draws | r | 0.10560 | [0.06231, 0.14508] | 7 | 0.015625 |
| public-molf_5draws | cells_shared | 0.08449 | [0.04991, 0.11921] | 7 | 0.015625 |
| public-molf_5draws | cells_residual | 0.02111 | [-0.00824, 0.05052] | 6 | 0.234375 |
| public-molf_5draws | cells_partial | 0.06372 | [0.02150, 0.10295] | 7 | 0.031250 |
| public-molf_5draws | hne_residual | 0.07942 | [0.04251, 0.11479] | 7 | 0.015625 |
| public-molf_5draws | hne_partial | 0.12664 | [0.07738, 0.17888] | 8 | 0.007812 |
| public-molf_5draws | hne_residual_delta_prevalence | 0.00830 | [-0.01217, 0.02567] | 5 | 0.453125 |
| public-molf_5draws | hne_partial_delta_prevalence | 0.01498 | [-0.01082, 0.03634] | 6 | 0.296875 |
| public-molf_5draws | hne_residual_delta_spatial | 0.00742 | [-0.01301, 0.02541] | 5 | 0.500000 |
| public-molf_5draws | hne_partial_delta_spatial | 0.01312 | [-0.01195, 0.03485] | 6 | 0.343750 |
| public-molf | r | 0.12387 | [0.08020, 0.16369] | 8 | 0.007812 |
| public-molf | cells_shared | 0.09503 | [0.06125, 0.12972] | 8 | 0.007812 |
| public-molf | cells_residual | 0.02884 | [-0.00037, 0.05812] | 6 | 0.125000 |
| public-molf | cells_partial | 0.07648 | [0.03275, 0.11529] | 7 | 0.023438 |
| public-molf | hne_residual | 0.08836 | [0.05001, 0.12461] | 7 | 0.015625 |
| public-molf | hne_partial | 0.14186 | [0.09069, 0.19604] | 8 | 0.007812 |
| public-molf | hne_residual_delta_prevalence | 0.01176 | [-0.00926, 0.02936] | 5 | 0.304688 |
| public-molf | hne_partial_delta_prevalence | 0.01965 | [-0.00669, 0.04188] | 6 | 0.187500 |
| public-molf | hne_residual_delta_spatial | 0.01066 | [-0.01022, 0.02896] | 5 | 0.351562 |
| public-molf | hne_partial_delta_spatial | 0.01749 | [-0.00820, 0.03982] | 6 | 0.203125 |
| hne_density-molf_5draws | r | 0.00531 | [-0.03186, 0.05144] | 4 | 0.804688 |
| hne_density-molf_5draws | cells_shared | 0.09046 | [0.05136, 0.12855] | 7 | 0.015625 |
| hne_density-molf_5draws | cells_residual | -0.08515 | [-0.11813, -0.05052] | 0 | 0.007812 |
| hne_density-molf_5draws | cells_partial | -0.09105 | [-0.13833, -0.04534] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual | -0.17487 | [-0.20751, -0.14218] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial | -0.23888 | [-0.28248, -0.19844] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_prevalence | -0.06162 | [-0.08247, -0.03939] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_prevalence | -0.07749 | [-0.10497, -0.04934] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_spatial | -0.05988 | [-0.08089, -0.03833] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_spatial | -0.07494 | [-0.10273, -0.04809] | 0 | 0.007812 |
| cell_count-molf_5draws | r | 0.11474 | [0.07302, 0.15660] | 8 | 0.007812 |
| cell_count-molf_5draws | cells_shared | 0.26634 | [0.22660, 0.30392] | 8 | 0.007812 |
| cell_count-molf_5draws | cells_residual | -0.15160 | [-0.19278, -0.11074] | 0 | 0.007812 |
| cell_count-molf_5draws | cells_partial | -0.22009 | [-0.28875, -0.15673] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual | 0.05498 | [-0.00349, 0.11524] | 6 | 0.148438 |
| cell_count-molf_5draws | hne_partial | 0.11614 | [0.04793, 0.18366] | 7 | 0.015625 |
| cell_count-molf_5draws | hne_residual_delta_prevalence | -0.06162 | [-0.08247, -0.03939] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_prevalence | -0.07749 | [-0.10497, -0.04934] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual_delta_spatial | -0.05988 | [-0.08089, -0.03833] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_spatial | -0.07494 | [-0.10273, -0.04809] | 0 | 0.007812 |
| within-public | r | 0.11485 | [0.07947, 0.15124] | 8 | 0.007812 |
| within-public | cells_shared | 0.00126 | [-0.02266, 0.02887] | 3 | 0.921875 |
| within-public | cells_residual | 0.11359 | [0.07412, 0.15445] | 8 | 0.007812 |
| within-public | cells_partial | 0.16066 | [0.11270, 0.20976] | 8 | 0.007812 |
| within-public | hne_residual | 0.10247 | [0.06409, 0.14579] | 8 | 0.007812 |
| within-public | hne_partial | 0.13981 | [0.09944, 0.18089] | 8 | 0.007812 |
| within-public | hne_residual_delta_prevalence | 0.06998 | [0.04530, 0.09377] | 8 | 0.007812 |
| within-public | hne_partial_delta_prevalence | 0.09021 | [0.06202, 0.11805] | 8 | 0.007812 |
| within-public | hne_residual_delta_spatial | 0.07176 | [0.04824, 0.09470] | 8 | 0.007812 |
| within-public | hne_partial_delta_spatial | 0.09252 | [0.06519, 0.11959] | 8 | 0.007812 |

| Study | molf_5draws | molf | molf_composition | public | fixed | within | hne_density | tissue | cell_count | hne_count | rna_minus_gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.2426 | 0.2262 | 0.0466 | 0.3528 | 0.3482 | 0.5560 | 0.3838 | 0.2029 | 0.4553 | 0.3627 | 0.5175 |
| GSE311609 lung and breast | 0.3023 | 0.2874 | 0.1154 | 0.4997 | 0.5046 | 0.5758 | 0.2980 | 0.1766 | 0.4391 | 0.3372 | 0.6025 |
| GSE312932 systemic sclerosis skin | 0.5515 | 0.5270 | 0.1589 | 0.6982 | 0.6950 | 0.7214 | 0.5576 | -0.0240 | 0.6762 | 0.4527 | 0.7027 |
| GSE335962 bone marrow | 0.5296 | 0.5082 | 0.3098 | 0.5274 | 0.5306 | 0.6452 | 0.5113 | -0.2615 | 0.6053 | 0.5725 | 0.5663 |
| GSE349917 brain tumours | 0.2746 | 0.2490 | 0.1346 | 0.4118 | 0.4156 | 0.5453 | 0.2915 | 0.1649 | 0.3905 | 0.2869 | 0.4940 |
| GSE351850 breast atlas | 0.5102 | 0.4967 | 0.3097 | 0.6275 | 0.6199 | 0.7449 | 0.4910 | 0.2839 | 0.5287 | 0.5154 | 0.5997 |
| Zenodo 15789780 kidney | 0.3034 | 0.2897 | 0.2080 | 0.3322 | 0.3336 | 0.4999 | 0.3107 | 0.0305 | 0.4840 | 0.3382 | 0.5828 |
| Zenodo 17508360 diabetic skin | 0.4497 | 0.4336 | 0.2165 | 0.5591 | 0.5516 | 0.6391 | 0.3625 | 0.1922 | 0.5027 | 0.4163 | 0.4751 |

## abundant · cp

Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.

| Predictor | r | H&E shared | H&E residual | H&E partial | Cells shared | Cells residual | Cells partial | Joint shared | Joint residual | Joint partial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.12823 | 0.04593 | 0.08230 | 0.09982 | 0.06714 | 0.06109 | 0.06981 | 0.05022 | 0.07801 | 0.09581 |
| molf | 0.12240 | 0.04410 | 0.07830 | 0.09393 | 0.06454 | 0.05786 | 0.06575 | 0.04826 | 0.07414 | 0.08999 |
| molf_composition | 0.14738 | 0.03349 | 0.11389 | 0.12481 | 0.03857 | 0.10881 | 0.11885 | 0.04066 | 0.10672 | 0.11969 |
| public | 0.17140 | 0.04442 | 0.12698 | 0.14411 | 0.05186 | 0.11955 | 0.13561 | 0.05292 | 0.11848 | 0.13958 |
| fixed | 0.16116 | 0.03732 | 0.12384 | 0.13821 | 0.04183 | 0.11933 | 0.13315 | 0.04500 | 0.11615 | 0.13399 |
| within | 0.32443 | 0.06922 | 0.25522 | 0.29187 | 0.07977 | 0.24466 | 0.28089 | 0.08761 | 0.23682 | 0.28360 |
| hne_density | 0.05335 | 0.05335 | 0.00000 | 0.00000 | 0.07145 | -0.01810 | -0.02247 | 0.05335 | 0.00000 | 0.00000 |
| tissue | -0.00753 | 0.00537 | -0.01291 | -0.01451 | 0.01102 | -0.01856 | -0.02174 | -0.00753 | -0.00000 | 0.00000 |
| cell_count | 0.12376 | 0.03652 | 0.08724 | 0.11377 | 0.12376 | 0.00000 | 0.00000 | 0.04086 | 0.08290 | 0.11265 |
| hne_count | 0.06693 | 0.04419 | 0.02274 | 0.04313 | 0.08363 | -0.01671 | -0.02514 | 0.04553 | 0.02140 | 0.04138 |
| rna_minus_gene | 0.11053 | 0.02909 | 0.08144 | 0.09550 | 0.10782 | 0.00271 | 0.02484 | 0.03449 | 0.07604 | 0.09269 |
| public-molf_5draws | 0.04317 | -0.00151 | 0.04468 | 0.04428 | -0.01528 | 0.05845 | 0.06579 | 0.00270 | 0.04047 | 0.04377 |
| public-molf | 0.04900 | 0.00032 | 0.04869 | 0.05017 | -0.01269 | 0.06169 | 0.06985 | 0.00466 | 0.04434 | 0.04959 |
| hne_density-molf_5draws | -0.07488 | 0.00742 | -0.08230 | -0.09982 | 0.00431 | -0.07919 | -0.09228 | 0.00313 | -0.07801 | -0.09581 |
| cell_count-molf_5draws | -0.00447 | -0.00941 | 0.00494 | 0.01394 | 0.05662 | -0.06109 | -0.06981 | -0.00936 | 0.00489 | 0.01683 |
| within-public | 0.15303 | 0.02480 | 0.12823 | 0.14777 | 0.02791 | 0.12512 | 0.14528 | 0.03469 | 0.11834 | 0.14402 |

Unrestricted. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.05037 | 0.07786 | 0.01748 | 0.06482 | 0.02364 | 0.07618 |
| molf | 0.04831 | 0.07409 | 0.01693 | 0.06137 | 0.02229 | 0.07164 |
| molf_composition | 0.02782 | 0.11956 | 0.01937 | 0.09452 | 0.02167 | 0.10314 |
| public | 0.03058 | 0.14083 | 0.02089 | 0.10609 | 0.02339 | 0.12071 |
| fixed | 0.02434 | 0.13682 | 0.01687 | 0.10697 | 0.01881 | 0.11940 |
| within | 0.05083 | 0.27360 | 0.03861 | 0.21660 | 0.04322 | 0.24865 |
| hne_density | 0.05335 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | -0.00753 | 0.00000 | -0.01291 | 0.00000 | -0.01451 | 0.00000 |
| cell_count | 0.12376 | -0.00000 | 0.08724 | -0.00000 | 0.11377 | 0.00000 |
| hne_count | 0.06693 | -0.00000 | 0.02274 | -0.00000 | 0.04313 | 0.00000 |
| rna_minus_gene | 0.11224 | -0.00171 | 0.08308 | -0.00164 | 0.09767 | -0.00216 |
| public-molf_5draws | -0.01980 | 0.06297 | 0.00341 | 0.04127 | -0.00024 | 0.04453 |
| public-molf | -0.01773 | 0.06673 | 0.00396 | 0.04472 | 0.00110 | 0.04907 |
| hne_density-molf_5draws | 0.00298 | -0.07786 | -0.01748 | -0.06482 | -0.02364 | -0.07618 |
| cell_count-molf_5draws | 0.07339 | -0.07786 | 0.06976 | -0.06482 | 0.09013 | -0.07618 |
| within-public | 0.02025 | 0.13278 | 0.01772 | 0.11051 | 0.01983 | 0.12794 |

Expression and prevalence. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.05558 | 0.07265 | 0.02252 | 0.05978 | 0.02941 | 0.07041 |
| molf | 0.05328 | 0.06912 | 0.02181 | 0.05649 | 0.02787 | 0.06606 |
| molf_composition | 0.03612 | 0.11126 | 0.02682 | 0.08707 | 0.02952 | 0.09529 |
| public | 0.03714 | 0.13426 | 0.02754 | 0.09944 | 0.03074 | 0.11336 |
| fixed | 0.03057 | 0.13059 | 0.02352 | 0.10031 | 0.02593 | 0.11228 |
| within | 0.06601 | 0.25843 | 0.05060 | 0.20462 | 0.05719 | 0.23468 |
| hne_density | 0.05335 | 0.00000 | 0.00000 | -0.00000 | 0.00000 | 0.00000 |
| tissue | -0.00753 | 0.00000 | -0.01291 | -0.00000 | -0.01451 | -0.00000 |
| cell_count | 0.12376 | 0.00000 | 0.08724 | -0.00000 | 0.11377 | -0.00000 |
| hne_count | 0.06693 | 0.00000 | 0.02274 | 0.00000 | 0.04313 | 0.00000 |
| rna_minus_gene | 0.11221 | -0.00167 | 0.08305 | -0.00161 | 0.09763 | -0.00213 |
| public-molf_5draws | -0.01844 | 0.06161 | 0.00502 | 0.03966 | 0.00133 | 0.04296 |
| public-molf | -0.01614 | 0.06514 | 0.00574 | 0.04295 | 0.00287 | 0.04731 |
| hne_density-molf_5draws | -0.00223 | -0.07265 | -0.02252 | -0.05978 | -0.02941 | -0.07041 |
| cell_count-molf_5draws | 0.06818 | -0.07265 | 0.06472 | -0.05978 | 0.08435 | -0.07041 |
| within-public | 0.02886 | 0.12417 | 0.02306 | 0.10518 | 0.02645 | 0.12132 |

Expression and spatial variability. Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.

| Predictor | Shuffled r | Lift | Shuffled residual | Residual lift | Shuffled partial | Partial lift |
|---|---:|---:|---:|---:|---:|---:|
| molf_5draws | 0.05887 | 0.06936 | 0.02351 | 0.05880 | 0.03073 | 0.06910 |
| molf | 0.05636 | 0.06604 | 0.02258 | 0.05572 | 0.02891 | 0.06503 |
| molf_composition | 0.04259 | 0.10479 | 0.02926 | 0.08464 | 0.03257 | 0.09224 |
| public | 0.04552 | 0.12589 | 0.03053 | 0.09645 | 0.03463 | 0.10947 |
| fixed | 0.03700 | 0.12416 | 0.02567 | 0.09817 | 0.02864 | 0.10957 |
| within | 0.06961 | 0.25482 | 0.05134 | 0.20388 | 0.05835 | 0.23352 |
| hne_density | 0.05335 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| tissue | -0.00753 | 0.00000 | -0.01291 | -0.00000 | -0.01451 | -0.00000 |
| cell_count | 0.12376 | 0.00000 | 0.08724 | -0.00000 | 0.11377 | -0.00000 |
| hne_count | 0.06693 | 0.00000 | 0.02274 | 0.00000 | 0.04313 | 0.00000 |
| rna_minus_gene | 0.11221 | -0.00168 | 0.08306 | -0.00162 | 0.09763 | -0.00213 |
| public-molf_5draws | -0.01336 | 0.05653 | 0.00703 | 0.03766 | 0.00391 | 0.04037 |
| public-molf | -0.01085 | 0.05985 | 0.00795 | 0.04073 | 0.00573 | 0.04445 |
| hne_density-molf_5draws | -0.00552 | -0.06936 | -0.02351 | -0.05880 | -0.03073 | -0.06910 |
| cell_count-molf_5draws | 0.06489 | -0.06936 | 0.06374 | -0.05880 | 0.08304 | -0.06910 |
| within-public | 0.02410 | 0.12893 | 0.02080 | 0.10743 | 0.02372 | 0.12405 |

| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |
|---|---|---:|---:|---:|---:|
| molf_5draws | r | 0.12823 | [0.10524, 0.15346] | 8 | 0.007812 |
| molf_5draws | cells_shared | 0.06714 | [0.03892, 0.09758] | 8 | 0.007812 |
| molf_5draws | cells_residual | 0.06109 | [0.03204, 0.08402] | 7 | 0.015625 |
| molf_5draws | cells_partial | 0.06981 | [0.03226, 0.09774] | 7 | 0.015625 |
| molf_5draws | hne_residual | 0.08230 | [0.05955, 0.10228] | 8 | 0.007812 |
| molf_5draws | hne_partial | 0.09982 | [0.07666, 0.12205] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_prevalence | 0.05978 | [0.03686, 0.07993] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_prevalence | 0.07041 | [0.04395, 0.09448] | 8 | 0.007812 |
| molf_5draws | hne_residual_delta_spatial | 0.05880 | [0.03660, 0.07861] | 8 | 0.007812 |
| molf_5draws | hne_partial_delta_spatial | 0.06910 | [0.04327, 0.09354] | 8 | 0.007812 |
| molf | r | 0.12240 | [0.09943, 0.14810] | 8 | 0.007812 |
| molf | cells_shared | 0.06454 | [0.03684, 0.09402] | 8 | 0.007812 |
| molf | cells_residual | 0.05786 | [0.02964, 0.07998] | 7 | 0.015625 |
| molf | cells_partial | 0.06575 | [0.03019, 0.09256] | 7 | 0.015625 |
| molf | hne_residual | 0.07830 | [0.05617, 0.09831] | 8 | 0.007812 |
| molf | hne_partial | 0.09393 | [0.07111, 0.11652] | 8 | 0.007812 |
| molf | hne_residual_delta_prevalence | 0.05649 | [0.03457, 0.07585] | 8 | 0.007812 |
| molf | hne_partial_delta_prevalence | 0.06606 | [0.04080, 0.08917] | 8 | 0.007812 |
| molf | hne_residual_delta_spatial | 0.05572 | [0.03461, 0.07490] | 8 | 0.007812 |
| molf | hne_partial_delta_spatial | 0.06503 | [0.04042, 0.08859] | 8 | 0.007812 |
| molf_composition | r | 0.14738 | [0.11521, 0.17983] | 8 | 0.007812 |
| molf_composition | cells_shared | 0.03857 | [0.02492, 0.05551] | 8 | 0.007812 |
| molf_composition | cells_residual | 0.10881 | [0.07190, 0.14354] | 8 | 0.007812 |
| molf_composition | cells_partial | 0.11885 | [0.07841, 0.15666] | 8 | 0.007812 |
| molf_composition | hne_residual | 0.11389 | [0.08143, 0.14682] | 8 | 0.007812 |
| molf_composition | hne_partial | 0.12481 | [0.09108, 0.15865] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_prevalence | 0.08707 | [0.05502, 0.11546] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_prevalence | 0.09529 | [0.06056, 0.12617] | 8 | 0.007812 |
| molf_composition | hne_residual_delta_spatial | 0.08464 | [0.05292, 0.11459] | 8 | 0.007812 |
| molf_composition | hne_partial_delta_spatial | 0.09224 | [0.05783, 0.12391] | 8 | 0.007812 |
| public | r | 0.17140 | [0.12962, 0.21567] | 8 | 0.007812 |
| public | cells_shared | 0.05186 | [0.04054, 0.06453] | 8 | 0.007812 |
| public | cells_residual | 0.11955 | [0.07549, 0.16439] | 8 | 0.007812 |
| public | cells_partial | 0.13561 | [0.08690, 0.18530] | 8 | 0.007812 |
| public | hne_residual | 0.12698 | [0.08841, 0.16760] | 8 | 0.007812 |
| public | hne_partial | 0.14411 | [0.10155, 0.18964] | 8 | 0.007812 |
| public | hne_residual_delta_prevalence | 0.09944 | [0.06325, 0.13386] | 8 | 0.007812 |
| public | hne_partial_delta_prevalence | 0.11336 | [0.07300, 0.15257] | 8 | 0.007812 |
| public | hne_residual_delta_spatial | 0.09645 | [0.06107, 0.13132] | 8 | 0.007812 |
| public | hne_partial_delta_spatial | 0.10947 | [0.06995, 0.14899] | 8 | 0.007812 |
| public-molf_5draws | r | 0.04317 | [-0.01030, 0.08629] | 7 | 0.148438 |
| public-molf_5draws | cells_shared | -0.01528 | [-0.04164, 0.00653] | 4 | 0.351562 |
| public-molf_5draws | cells_residual | 0.05845 | [0.02426, 0.09348] | 7 | 0.023438 |
| public-molf_5draws | cells_partial | 0.06579 | [0.02678, 0.10440] | 7 | 0.031250 |
| public-molf_5draws | hne_residual | 0.04468 | [0.00382, 0.08062] | 7 | 0.078125 |
| public-molf_5draws | hne_partial | 0.04428 | [-0.00155, 0.08316] | 7 | 0.109375 |
| public-molf_5draws | hne_residual_delta_prevalence | 0.03966 | [0.01388, 0.05997] | 7 | 0.031250 |
| public-molf_5draws | hne_partial_delta_prevalence | 0.04296 | [0.01362, 0.06551] | 7 | 0.031250 |
| public-molf_5draws | hne_residual_delta_spatial | 0.03766 | [0.01278, 0.05696] | 7 | 0.031250 |
| public-molf_5draws | hne_partial_delta_spatial | 0.04037 | [0.01275, 0.06115] | 7 | 0.031250 |
| public-molf | r | 0.04900 | [-0.00397, 0.09248] | 7 | 0.109375 |
| public-molf | cells_shared | -0.01269 | [-0.03812, 0.00831] | 4 | 0.437500 |
| public-molf | cells_residual | 0.06169 | [0.02704, 0.09706] | 7 | 0.023438 |
| public-molf | cells_partial | 0.06985 | [0.03022, 0.10869] | 7 | 0.023438 |
| public-molf | hne_residual | 0.04869 | [0.00716, 0.08487] | 7 | 0.070312 |
| public-molf | hne_partial | 0.05017 | [0.00397, 0.08969] | 7 | 0.085938 |
| public-molf | hne_residual_delta_prevalence | 0.04295 | [0.01675, 0.06373] | 7 | 0.031250 |
| public-molf | hne_partial_delta_prevalence | 0.04731 | [0.01761, 0.07055] | 7 | 0.031250 |
| public-molf | hne_residual_delta_spatial | 0.04073 | [0.01583, 0.06051] | 7 | 0.031250 |
| public-molf | hne_partial_delta_spatial | 0.04445 | [0.01649, 0.06584] | 7 | 0.031250 |
| hne_density-molf_5draws | r | -0.07488 | [-0.09694, -0.05055] | 0 | 0.007812 |
| hne_density-molf_5draws | cells_shared | 0.00431 | [-0.00624, 0.01485] | 5 | 0.460938 |
| hne_density-molf_5draws | cells_residual | -0.07919 | [-0.10045, -0.05319] | 0 | 0.007812 |
| hne_density-molf_5draws | cells_partial | -0.09228 | [-0.11844, -0.06167] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual | -0.08230 | [-0.10228, -0.05955] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial | -0.09982 | [-0.12205, -0.07666] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_prevalence | -0.05978 | [-0.07993, -0.03686] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_prevalence | -0.07041 | [-0.09448, -0.04395] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_residual_delta_spatial | -0.05880 | [-0.07861, -0.03660] | 0 | 0.007812 |
| hne_density-molf_5draws | hne_partial_delta_spatial | -0.06910 | [-0.09354, -0.04327] | 0 | 0.007812 |
| cell_count-molf_5draws | r | -0.00447 | [-0.05240, 0.04616] | 4 | 0.867188 |
| cell_count-molf_5draws | cells_shared | 0.05662 | [0.02219, 0.09739] | 7 | 0.023438 |
| cell_count-molf_5draws | cells_residual | -0.06109 | [-0.08402, -0.03204] | 1 | 0.015625 |
| cell_count-molf_5draws | cells_partial | -0.06981 | [-0.09774, -0.03226] | 1 | 0.015625 |
| cell_count-molf_5draws | hne_residual | 0.00494 | [-0.04209, 0.05528] | 4 | 0.867188 |
| cell_count-molf_5draws | hne_partial | 0.01394 | [-0.04175, 0.07344] | 4 | 0.664062 |
| cell_count-molf_5draws | hne_residual_delta_prevalence | -0.05978 | [-0.07993, -0.03686] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_prevalence | -0.07041 | [-0.09448, -0.04395] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_residual_delta_spatial | -0.05880 | [-0.07861, -0.03660] | 0 | 0.007812 |
| cell_count-molf_5draws | hne_partial_delta_spatial | -0.06910 | [-0.09354, -0.04327] | 0 | 0.007812 |
| within-public | r | 0.15303 | [0.10630, 0.19636] | 8 | 0.007812 |
| within-public | cells_shared | 0.02791 | [0.01494, 0.04082] | 7 | 0.015625 |
| within-public | cells_residual | 0.12512 | [0.08521, 0.16259] | 8 | 0.007812 |
| within-public | cells_partial | 0.14528 | [0.09929, 0.18883] | 8 | 0.007812 |
| within-public | hne_residual | 0.12823 | [0.09238, 0.16149] | 8 | 0.007812 |
| within-public | hne_partial | 0.14777 | [0.10445, 0.18885] | 8 | 0.007812 |
| within-public | hne_residual_delta_prevalence | 0.10518 | [0.06567, 0.14274] | 8 | 0.007812 |
| within-public | hne_partial_delta_prevalence | 0.12132 | [0.07443, 0.16651] | 8 | 0.007812 |
| within-public | hne_residual_delta_spatial | 0.10743 | [0.06875, 0.14432] | 8 | 0.007812 |
| within-public | hne_partial_delta_spatial | 0.12405 | [0.07833, 0.16948] | 8 | 0.007812 |

| Study | molf_5draws | molf | molf_composition | public | fixed | within | hne_density | tissue | cell_count | hne_count | rna_minus_gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.1087 | 0.1002 | 0.1059 | 0.1559 | 0.1607 | 0.3926 | 0.0018 | -0.0083 | 0.0188 | -0.0362 | 0.0076 |
| GSE311609 lung and breast | 0.0868 | 0.0819 | 0.1255 | 0.1702 | 0.1596 | 0.2988 | 0.0050 | -0.0036 | 0.0193 | 0.0152 | 0.0267 |
| GSE312932 systemic sclerosis skin | 0.0966 | 0.0933 | 0.0785 | 0.1204 | 0.1069 | 0.1411 | 0.0640 | 0.0017 | 0.1369 | 0.0752 | 0.1541 |
| GSE335962 bone marrow | 0.1104 | 0.1055 | 0.1083 | 0.1379 | 0.1245 | 0.2441 | 0.0956 | -0.1240 | 0.1796 | 0.1445 | 0.2080 |
| GSE349917 brain tumours | 0.1089 | 0.0989 | 0.1613 | 0.2192 | 0.2179 | 0.4580 | 0.0058 | -0.0054 | 0.0752 | 0.0269 | 0.0313 |
| GSE351850 breast atlas | 0.1688 | 0.1644 | 0.1945 | 0.2138 | 0.1942 | 0.3782 | 0.0514 | 0.0233 | 0.0817 | 0.0607 | 0.1046 |
| Zenodo 15789780 kidney | 0.1888 | 0.1825 | 0.1828 | 0.0695 | 0.0385 | 0.2391 | 0.1168 | 0.0287 | 0.3050 | 0.1447 | 0.3174 |
| Zenodo 17508360 diabetic skin | 0.1566 | 0.1525 | 0.2222 | 0.2845 | 0.2870 | 0.4436 | 0.0865 | 0.0275 | 0.1737 | 0.1043 | 0.0344 |
