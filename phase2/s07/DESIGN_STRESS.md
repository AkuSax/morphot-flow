# Can disease balance protect the comparison?

No. We tested all balanced nested training pairs before choosing evaluation donors. Each donor contributes the mean across that donor's samples. Each sample contributes the fraction of confident s06 nuclear-vote windows above 5 µm. This fraction measures a warning, not target registration error. The calculation excludes nine other ILD samples. It uses no model data.

| Candidate donors | Nested pairs | Median absolute difference (points) | 95th percentile | Largest | Two balanced evaluation panels possible |
|---|---:|---:|---:|---:|---|
| 13 | 18,900 | 5.20 | 14.35 | 21.11 | No |
| 19 | 831,600 | 5.39 | 14.76 | 25.51 | Yes |

The signed mean is zero by symmetry. Each balanced subset has a complementary subset. The imbalance in TMA5 representation reaches 50 percentage points. The median absolute difference is 12.5 points. The two four-donor arms have identical exposure by construction. They may still react differently to the same error. An atlas basis can suppress local variation that misalignment obscures. An eight-donor arm can also gain from cleaner added samples. Neither mechanism has been tested on outcomes.

Among original donors the mean fractions are 30.83% for controls and 31.40% for IPF. All seven control samples raised flags. A sample flag depends on more than its fraction above 5 µm. Do not infer a disease effect from either statistic.

These are finite design distributions. They are not confidence intervals or actual draws. Restricting to a particular evaluation panel changes the distribution. For 19 donors the two panels leave seven IPF donors and four controls. Every balanced eight-donor draw then uses all four controls. Losing one control breaks that allocation. Record technical imbalance in every actual draw. Do not optimize the split against these diagnostics.

Run `.\run.ps1 python -m phase2.s07.design_check` from the root. See [aggregates and input hashes](design_check.json) and [analysis definition](CONTRACT_S07.md).
