# Matched Draws, Weighting, and Statistical Design (`draws-s03`)

Status: **complete**. Offline production implementation, coded-metadata analysis, and synthetic validation only. No real image-to-RNA models were trained, no real RNA outcomes were opened, no real sealed donors were designated, and no private donor/sample identifiers appear in committed files.

## Question

How should MorphOT Phase 2 replace colliding raw-seed draws with a deterministic, imbalance-minimizing production matched-draw generator and invariant hierarchical tile weighting, and which evaluation design (**Option A** 6-stage `11 dev + 2 sealed` vs **Option B** `13`-donor CV) is best supported by an independent 8-criterion statistical assessment?

## Evidence inventory

- **Measured (production code & synthetic manifests):** `phase2/production/draws/{generator,weighting,design_comparison}.py` executed on deterministic synthetic `7 IPF + 6 Control` cohorts (`draw_seed=0`, `model_seed=17`, `n_draws=5`) across all 4 `(split_scheme, pairing_mode)` combinations:
  - `option_a_cyclic`: 6 folds, digest `c45a40f7d470`, `5/4` pool (`60` `set4`, `5` `set8`, `180` nested pairs), `5/5` unique `set4` & `5/5` unique `set8` (legacy raw seeds `0..4`: `4` unique `set4` / `4` unique `set8` on this synthetic naming; `3/5` unique `set8` in `design-s02`).
  - `option_a_all_pairs`: 30 folds, digest `425651fa9bb9`, `5/4` pool, `5/5` unique `set4` & `5/5` unique `set8`.
  - `option_b_cyclic`: 7 folds, digest `14d7b6198929`, `6/5` pool (`150` `set4`, `75` `set8`, `2,700` nested pairs), `5/5` unique `set4` & `5/5` unique `set8`.
  - `option_b_all_pairs`: 42 folds, digest `396e527cc5e4`, `6/5` pool, `5/5` unique `set4` & `5/5` unique `set8`.
- **Measured (coded B1 aggregate metadata only):** `analyze_coded_b1_evidence()` reading only `phase2/runs/b1-s01/evidence.json` (no `local/` private donor map):
  - `v2_retain_b19`: `15` primary samples (`8 IPF`, `7 Control`), `28,517` kept tiles (`21,928 IPF`, `6,589 Control`), `81` zero-total tiles, TMA samples `4/5/2/4`, TMA tiles `7,003/4,848/10,778/5,888`, max single-sample `equal_tile` share `28.07%`.
  - `v1_exclude_b19`: `14` primary samples (`7 IPF`, `7 Control`), `26,475` kept tiles (`19,886 IPF`, `6,589 Control`), `81` zero-total tiles, TMA samples `4/5/2/3`, TMA tiles `7,003/4,848/10,778/3,846`, max single-sample `equal_tile` share `30.24%`.
- **Measured (tile weighting invariance):** `compute_tile_weights` under `equal_group_donor_sample_tile` verified exact invariance (atol `1e-12`) to triplicating all tiles of one sample across donor weights, sample weights, weighted gene mean, and weighted covariance.
- **Referenced historical context:** `phase2/validity/design/design-s02/REPORT.md` (which reported placeholder-linked real TMA concentration: `66.7%` Option A cyclic vs `42.9%` Option B cyclic same-TMA test pairs; `30.0%` vs `26.2%` all-pairs).

## Assessment

### 1. Production matched-draw generator and split manifests

`generate_matched_draws_for_pool` canonicalizes donor order (`sorted`), rejects duplicates/overlap/infeasible pools with `ValueError`, enforces strict nesting `set(donors_4) < set(donors_8)`, and greedily minimizes incremental sum-of-squares donor inclusion counts with seeded tie-breaking:

| Scheme / Pairing | Folds | Pool (I/C) | `set4 / set8 / nested` | Unique `4 / 8` (prod) | Legacy raw seeds `0..4` (`u4/u8`) | Kish `n_eff` (raw / w) | `set4 / set8` incl. range | Max TMA share gap |
|---|---:|---|---|---|---|---|---|---:|
| `option_a_cyclic` | 6 | 5 / 4 | 60 / 5 / 180 | 5 / 5 | 4 / 4 | 10.29 / 11.00 | 4 / 5 | 0.0741 |
| `option_a_all_pairs` | 30 | 5 / 4 | 60 / 5 / 180 | 5 / 5 | 4 / 4 | 10.91 / 11.00 | 18 / 20 | 0.0130 |
| `option_b_cyclic` | 7 | 6 / 5 | 150 / 75 / 2,700 | 5 / 5 | 5 / 4 | 12.25 / 13.00 | 3 / 7 | 0.0649 |
| `option_b_all_pairs` | 42 | 6 / 5 | 150 / 75 / 2,700 | 5 / 5 | 5 / 4 | 12.92 / 13.00 | 19 / 35 | 0.0087 |

`build_split_manifest` keeps `draw_seed` strictly isolated from `model_seed` (changing `model_seed` leaves `folds`, `matched_draws`, inclusion counts, test weight sums, and imbalance metrics bit-identical while changing the manifest digest), verifies every tested donor's inverse-frequency weight sums to `1.0` across folds, and preserves identical draws across competing methods.

### 2. Hierarchical weighting and `B19` protocol rule

Under `equal_group_donor_sample_tile`, each active tile receives $\frac{1}{|G| \cdot |D_g| \cdot |S_d| \cdot |T_s|}$. On the synthetic fixture mirroring a B19-like duplicate sample, dropping `syn_sB19` keeps the donor's total weight fixed (`0.071429 -> 0.071429`) while transferring the partner sample's weight (`0.035714 -> 0.071429`); under `equal_tile`, the donor's weight drops by more than half (`0.109244 -> 0.053571`). Thus hierarchical weighting isolates protocol decisions on `B19` from tile-count dominance.

### 3. Independent Option A vs Option B evaluation (all 8 criteria)

We evaluate Option A (`11` dev + `2` sealed) and Option B (`13` primary CV) independently without adopting any prior reviewer preference:

1. **Development-driven selection bias:** Option A provides a genuine architectural wall against tuning on 2 donors during development, reducing optimism on the final check. Option B has zero untouched donors if pipeline choices are adjusted after inspecting CV scores, unless strict nested freezing is enforced.
2. **Donor coverage (`11` vs `13`):** Option B evaluates `+18.2%` more donors (`13` vs `11`, `+1` IPF, `+1` Control) in primary cross-validation. With a tiny cohort, excluding 2 donors is a material loss to the primary estimate's stability.
3. **Statistical efficiency:** Option B achieves higher Kish effective sample size (`12.25` raw / `13.0` weighted cyclic; `12.92` / `13.0` all-pairs) than Option A (`10.29` / `11.0` cyclic; `10.91` / `11.0` all-pairs). Because `13` donors still cannot power subtle differences, losing `2` donors meaningfully widens variance.
4. **Training-set diversity (`5` vs `75` `set8`):** Option A exhausts the entire universe of 8-donor training subsets (`5/5` distinct `set8`) in every fold—there is zero sampling variability left in `set8`. Option B draws from `75` distinct `set8` (`2,700` nested pairs vs `180`), yielding `15x` greater subset diversity and genuine variance estimation across 8-donor subsets.
5. **Fold dependence:** Both schemes suffer substantial training overlap across outer folds (Option A shares `7/9`–`8/9` pool donors between folds; Option B shares `9/11`–`10/11`), so true independent `n` is strictly bounded below `11` or `13`. Option B slightly lowers relative leave-one-pair-out perturbation (`2/13 = 15.4%` vs `2/11 = 18.2%` of the cohort rotated per fold).
6. **Slide/TMA imbalance:** In coded `b1-s01`, TMA3 holds only `2` primary samples (`10,778` tiles, `37.8%` of kept tiles) while TMA2 holds `5` (`4,848` tiles, `17.0%`). All-pairs CV dramatically reduces the max train/test TMA share gap on our synthetic assignment (`0.0741 -> 0.0130` Option A; `0.0649 -> 0.0087` Option B) and removes ordering sensitivity in cyclic pairing.
7. **Value of an untouched 2-donor descriptive final check:** The untouched pair has genuine **audit/sanity-check value** against catastrophic overfitting or implementation bugs introduced during development (e.g., leakage through repeated peeking). However, its quantitative precision is extremely weak.
8. **Limits on confirmation (`n=2`):** For a 1-IPF + 1-Control sealed pair, there are only `3` distinct unordered bootstrap means, no valid group-level confidence interval (`n < 2` per group), and the minimum two-sided sign-test p-value is **`0.50`**. Therefore, Option A's sealed pair **cannot** serve as confirmatory statistical evidence and must strictly be classified as `descriptive_final_check`.

## Utilities and tests

- Production modules: `phase2/production/draws/{__init__,generator,weighting,design_comparison}.py`
- Unit tests: `phase2/production/draws/test_draws_s03.py` (13 stdlib `unittest` tests, deterministic offline fixtures)
- Commands run:
  - `.\run.ps1 python -W error -m unittest discover -s phase2/production/draws -p "test_*.py" -v` (`13/13 OK`)
  - `.\run.ps1 python -m phase2.s03.handoff_s03 check draws-s03`

## Unresolved dependencies

- User decision on **Option B primary (with frozen spec)** vs **Option A 6-stage (`descriptive_final_check`) + Option B sensitivity** (owner: `user`, blocking before real fitting).
- User designation of actual sealed `1+1` donor pair if Option A is chosen (owner: `user`, blocking for Option A).
- User decision on `B19` retention (`v2_retain_b19`) vs exclusion (`v1_exclude_b19`) (owner: `user`, blocking before real fitting).
- Verification of real donor-to-sample TMA linkage in the final frozen manifest (owner: `coordinator`, non-blocking for synthetic validation).

## Recommendation

**Independent conclusion (nuanced, not automatic):** Neither pure Option A nor an unfrozen Option B is strictly dominant on all 8 criteria. Because `n=2` cannot provide confirmatory power (min sign-test `p = 0.50`, `3` bootstrap means) while losing `2` donors hurts coverage (`11` vs `13`) and collapses `set8` diversity to the entire universe of `5` subsets, **Option B with a pre-frozen specification and strict nested inner-fold isolation is statistically superior for primary estimation**—**provided** the workflow locks hyperparameters, encoder, and panel before any CV inspection. However, if the user anticipates iterative post-inspection tuning during development and wants a hard firewall against catastrophic overfitting, **Option A (with the sealed pair explicitly labeled `descriptive_final_check`, never confirmatory) followed by Option B sensitivity** remains a defensible governance choice. Regardless of primary choice, deploy `generate_matched_draws_for_pool` (eliminating `set8` collisions), run **all-pairs CV as a mandatory sensitivity** to check cyclic TMA imbalance, and use **`equal_group_donor_sample_tile`** weighting for PCA and training loss.
