# Worker Brief: `draws-s03` — Matched Draws, Weighting, and Statistical Design

- **Run ID:** `draws-s03` (Priority: P0, Wave 1)
- **Read first:** `AGENTS.md`, `phase2/s03/CONTRACT_S03.md`, `phase2/production/types.py`, `phase2/b1/splits.py`, `phase2/design/__init__.py`, `phase2/runs/b1-s01/evidence.json`, `phase2/validity/design/design-s02/REPORT.md`.
- **Write boundaries (ONLY):**
  - Production code & tests: `phase2/production/draws/` (`__init__.py`, `generator.py`, `weighting.py`, `design_comparison.py`, `test_draws_s03.py`)
  - `s03` report & findings: `phase2/s03/reports/draws-s03/` (`__init__.py`, `SUMMARY.md`, `REPORT.md`, `findings.json`)
  - Scratch: `local/phase2/draws-s03/`

## Objective

In `s02`, raw seeds `0..4` produced only 3 unique 8-donor sets per fold under Option A (`5 IPF + 4 Control` training pool). `s02` detected the collision but did not provide a reusable production matched-draw generator. Implement a deterministic production matched-draw generator, hierarchical tile weighting, and an independent Option A vs Option B statistical assessment.

## Required Public Production Interface (`phase2/production/draws/__init__.py`)

Export:
1. `MatchedDrawPair` (frozen dataclass: `draw_index: int`, `donors_4: tuple[str, ...]`, `donors_8: tuple[str, ...]`, `draw_seed_used: int`)
2. `OuterFoldPlan` (frozen dataclass: `fold_index: int`, `test_donors: tuple[str, str]`, `test_donor_weights: dict[str, float]`, `pool_ipf: tuple[str, ...]`, `pool_ctrl: tuple[str, ...]`, `n_eligible_set4: int`, `n_eligible_set8: int`, `n_eligible_nested_pairs: int`, `matched_draws: tuple[MatchedDrawPair, ...]`)
3. `SplitManifest` (frozen dataclass with `split_scheme`, `pairing_mode`, `protocol_rule`, `draw_seed`, `model_seed`, `sealed_donors`, `folds: tuple[OuterFoldPlan, ...]`, `donor_inclusion_counts_4`, `donor_inclusion_counts_8`, `test_weight_sums`, `imbalance_metrics`, `to_dict()`, `digest()`)
4. `generate_matched_draws_for_pool(pool_ipf, pool_ctrl, *, n_draws=5, draw_seed=0) -> tuple[MatchedDrawPair, ...]`:
   - Canonicalizes input ordering (`sorted(set(...))`) so results are **strictly invariant to irrelevant input list ordering**.
   - Explicitly raises `ValueError` on infeasible pools (e.g., `<2` per group when `k=4` requested, `<4` per group when `k=8` requested, duplicate/overlapping donors, or fewer distinct sets than `n_draws` unless `allow_fewer=True` is explicitly requested).
   - Generates `5` **distinct** balanced 4-donor sets (`2 IPF + 2 Control`) and `5` **distinct** balanced 8-donor sets (`4 IPF + 4 Control`) per fold where feasible, strictly enforcing `set(donors_4) < set(donors_8)` for every `MatchedDrawPair`.
   - Under Option A (`5 IPF + 4 Control` pool: `60` `set4`, `5` `set8`, `180` nested pairs), deterministically uses **all 5 eligible distinct 8-donor sets** (`100%` unique `set8` coverage!) and selects `5` distinct balanced 4-donor subsets (`1` nested inside each `set8`) via a deterministic seeded greedy/min-variance balancing objective that **minimizes avoidable donor inclusion imbalance** across the 5 draws (and across outer folds)!
   - Under Option B (`6 IPF + 5 Control` pool: `150` `set4`, `75` `set8`, `2,700` nested pairs), deterministically selects `5` distinct `(set4, set8)` nested pairs (`5/5` unique `set4`, `5/5` unique `set8`) minimizing donor inclusion variance across the pool for the given `draw_seed`.
5. `build_split_manifest(ipf_donors, ctrl_donors, *, split_scheme="option_b", pairing_mode="cyclic", sealed_pair=None, draw_seed=0, model_seed=17, donor_to_tma=None, protocol_rule="v2_retain_b19") -> SplitManifest`:
   - Keeps `draw_seed` strictly separate from `model_seed` (changing `model_seed` leaves all `folds` and `matched_draws` bit-identical!).
   - Preserves identical draws across competing methods.
   - Supports Option A (`6` cyclic folds or `30` all-pairs; `60 / 5 / 180` per fold) and Option B (`7` cyclic folds or `42` all-pairs; `150 / 75 / 2,700` per fold).
   - Computes outer-fold inverse-appearance test weights (`phase2.b1.splits.donor_weights`) verifying every tested donor sums to `1.0` (`equal donor weighting after repeated outer evaluations`).
   - Quantifies disease and TMA slide imbalance (same-TMA test-pair fraction, per-TMA training/test shares) using **coded metadata only** (never private donor IDs; include a helper analyzing coded `phase2/runs/b1-s01/evidence.json` TMA/group structure under `B19` retention vs exclusion using coded/synthetic donor assignments!).
6. `compute_tile_weights(donor, sample, disease_group, *, scheme="equal_group_donor_sample_tile", active_mask=None) -> np.ndarray`:
   - Supports `equal_group_donor_sample_tile` (hierarchical equal-group → equal-donor → equal-sample → equal-tile), `equal_donor_sample_tile`, `equal_sample_tile`, and `equal_tile`.
   - Weights are nonnegative, zero on excluded rows (`active_mask == False`), and sum to `1.0` over active rows.
   - Under `equal_group_donor_sample_tile`, duplicating all tiles of one sample leaves every donor's total weight, every sample's total weight, and any weighted gene mean/covariance **mathematically invariant**!
7. `compare_option_a_vs_option_b(...) -> dict[str, Any]`:
   - Evaluates the **actual** `build_split_manifest` output (not just binomial counts!) across every eligible synthetic outer fold for both Option A and Option B (`cyclic` and `all_pairs`, `B19` retained vs excluded).

## Independent Recommendation Requirement (`REPORT.md`)

Do **not** automatically accept the Codex reviewer's preference for Option B. Provide a rigorous, quantitative independent evaluation and recommendation covering all 8 criteria:
1. Development-driven selection bias; 2. Donor coverage (`11` vs `13`); 3. Statistical efficiency; 4. Training-set diversity (`5` vs `75` `set8`); 5. Fold dependence; 6. Slide/TMA imbalance; 7. Value of an untouched 2-donor descriptive final check; 8. Limits on confirmation (`n=2` min sign-test `p=0.50`). Never select actual real sealed donors.

Validate before returning:
`.\run.ps1 python -W error -m unittest discover -s phase2/production/draws -p "test_*.py" -v`
`.\run.ps1 python -m phase2.s03.handoff_s03 check draws-s03`
