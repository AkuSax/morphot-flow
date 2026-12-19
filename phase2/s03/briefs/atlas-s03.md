# Worker Brief: `atlas-s03` — Atlas Mixtures and Negative Controls

- **Run ID:** `atlas-s03` (Priority: P0, Wave 1)
- **Read first:** `AGENTS.md`, `phase2/s03/CONTRACT_S03.md`, `phase2/production/types.py`, `phase2/EXPERIMENT.md`, `phase2/feasibility/reference/REPORT.md`, `phase2/feasibility/reference/s02_aggregate.json`.
- **Write boundaries (ONLY):**
  - Production code & tests: `phase2/production/atlas/` (`__init__.py`, `mixtures.py`, `controls.py`, `test_atlas_s03.py`)
  - `s03` report & findings: `phase2/s03/reports/atlas-s03/` (`__init__.py`, `SUMMARY.md`, `REPORT.md`, `findings.json`)
  - Scratch: `local/phase2/atlas-s03/`

## Objective

Implement the production single-cell atlas mixture sampler and negative-control framework on synthetic atlas fixtures while preserving the exact documented `GSE136831` status (`336` exact shared genes, `1` potential alias `CTGF -> CCN2`, `6` missing genes, `54/336` genes `<1%` detection, `144,404` eligible IPF cells across `32` donors, `95,303` eligible Control cells across `28` donors, `68.5%–77.3%` myeloid predominance in random sampling, biological donor independence `unknown`).

## Required Public Production Interface (`phase2/production/atlas/__init__.py`)

Export:
1. `GSE136831_STATUS`: immutable metadata constant summarizing the documented reference status (`exact_shared_genes=336`, `potential_aliases={"CTGF": "CCN2"}`, `missing_genes=6`, `eligible_ipf_cells=144404`, `eligible_control_cells=95303`, `biological_donor_independence="unknown"`, `random_myeloid_fraction_range=(0.685, 0.773)`).
2. `MixtureBatch` (frozen dataclass):
   - `mixture_id: np.ndarray` (`[M]`), `donor: np.ndarray` (`[M]`, or `"multi_donor"` only if explicitly configured; default per `EXPERIMENT.md` line 40 samples `cells_per_mixture` within **one** atlas donor per mixture!), `disease_group: np.ndarray` (`[M]`), `genes: np.ndarray` (`[G]`), `raw_sum_counts: np.ndarray` (`[M, G]`, nonnegative integer sums), `membership_cell_indices: np.ndarray` (`[M, cells_per_mixture]`), `membership_cell_ids: np.ndarray` (`[M, cells_per_mixture]`), `lineage_fractions: dict[str, np.ndarray]`, `sampling_seed: int`, `cells_per_mixture: int`, `with_replacement: bool`, `sampling_mode: str`, `independence_status: str` (always `"unknown"` unless documented proof is supplied — reject unverified `"documented_disjoint"` claims lacking evidence string!).
3. `sample_atlas_mixtures(atlas: AtlasReferenceData, *, mixtures_per_group=40, cells_per_mixture=100, seed=29, with_replacement=False, donor_balanced=True, lineage_weights: Mapping[str, float] | None = None, prohibited_donors: Sequence[str] = (), exposure_tracker: ExposureTrackerProtocol | None = None) -> MixtureBatch`:
   - Deterministic `100`-cell (or configurable `cells_per_mixture` for prespecified sensitivity, e.g., `25, 50, 100, 200`, without selecting mixture size on real outcomes!) mixture sampling.
   - Prevents any donor in `prohibited_donors` (including canonical/case-folded collisions!) from entering mixtures; raises `ValueError` if prohibited donors appear or if a group has zero eligible donors/cells.
   - Supports:
     - **Disease-balanced** sampling (equal mixture count across `IPF` and `Control`).
     - **Donor-balanced** sampling within each disease group (cycling equally across eligible donors in sorted order so large-cell-count donors do not dominate).
     - **With vs without replacement** explicitly recorded (`with_replacement=False` default when donor cell count `>= cells_per_mixture`; raises clear `ValueError` if `with_replacement=False` and an eligible donor has `< cells_per_mixture` unless `min_donor_cells_policy="skip_small_donors"` is explicitly selected and logged).
     - **Lineage-stratified** mixtures (`lineage_weights`, e.g. `{"Myeloid": 0.25, "Epithelial": 0.35, "Stromal": 0.25, "Lymphoid": 0.15}` to test sensitivity against the 68–77% myeloid predominance!).
   - Records `sampling_seed` and exact `membership_cell_ids` / `membership_cell_indices`.
4. `ShuffledAtlasControl` & negative controls preserving **identical mixture membership** (`membership_cell_ids` bit-identical to the unshuffled `MixtureBatch`):
   - `make_global_gene_shuffle_control(mixtures: MixtureBatch, *, seed: int) -> ShuffledAtlasControl`:
     - Applies a single deterministic global permutation $\pi$ across all $G$ gene columns (`derangement` / verified $\pi \neq \text{identity}$ and maximum fixed-point fraction check so it **cannot** accidentally reconstruct original gene alignment!). Preserves exact marginal per-gene distribution, row totals, and cell memberships while destroying gene-to-gene spatial alignment.
   - `make_abundance_stratified_gene_shuffle_control(mixtures: MixtureBatch, *, seed: int, n_strata: int = 4, fixed_low_detection_genes: Sequence[str] = ()) -> ShuffledAtlasControl`:
     - Second prespecified gene-shuffle control addressing expression-abundance / sparsity structure (`challenge-s02` `C06`): partitions genes into mean-expression / detection-rate quantile strata (and optionally holds the `54` `<1%` low-detection genes in their own stratum or fixed/permuted within-stratum) and enforces **strictly deranged within-stratum permutations** (zero fixed points in every stratum with size $\ge 2$!). This preserves per-gene abundance tier, sparsity profile, and mixture library totals while breaking true biological co-expression alignment!
   - `verify_control_properties(original: MixtureBatch, control: ShuffledAtlasControl) -> dict[str, Any]`: verifies identical cell memberships, identical row totals, preserved marginal distributions, non-identity alignment (`fixed_gene_fraction` within bound / `0.0` for full derangement), and abundance-tier preservation for the stratified control.

## Required Scientific Assessment (`REPORT.md`) & Tests (`test_atlas_s03.py`)

- In `REPORT.md`, assess quantitatively whether `100`-cell unstructured single-cell sums plausibly represent a `54.4 × 54.4 µm` (`~2,959 µm²`, typically `~15–45` sectioned cells in lung tissue depending on airspace vs fibrotic consolidation!) Xenium spatial tile, document cross-assay UMI vs Xenium probe-count normalization assumptions, and state clearly that **synthetic mixtures do not represent measured spatial neighborhoods** and `GSE136831` biological independence remains `unknown`.
- Test reproducibility across runs, membership preservation across controls, prohibited-donor blocking, replacement modes, lineage composition shifts, mixture-size sensitivity (`25, 50, 100, 200`), and mathematical verification that neither control reconstructs original gene alignment.

Validate before returning:
`.\run.ps1 python -W error -m unittest discover -s phase2/production/atlas -p "test_*.py" -v`
`.\run.ps1 python -m phase2.s03.handoff_s03 check atlas-s03`
