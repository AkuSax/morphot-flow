# atlas-s03 · Atlas Mixtures and Negative Controls

Status: **complete** for the `s03` production implementation and synthetic pre-outcome validation scope. Real outcomes were not opened. `GSE136831` biological donor independence remains `unknown`.

## Question

How should Phase 2 `s03` implement deterministic, provenance-preserving single-cell atlas mixture sampling and matched gene-identity shuffle negative controls—including abundance/detection-stratified controls addressing the 54 `<1%` low-detection genes—while preserving the exact documented `GSE136831` reference status and assessing whether 100-cell unstructured mixtures plausibly represent `54.4 × 54.4 µm` lung Xenium spatial tiles?

## Evidence inventory

| ID | Source | Class | Summary |
|---|---|---|---|
| E1 | `phase2/feasibility/reference/REPORT.md` | documented | `GSE136831` vs `GSE250346` compatibility: 336 exact shared genes, 1 alias candidate (`CTGF -> CCN2`), 6 missing genes, 144,404 IPF cells (32 donors), 95,303 Control cells (28 donors), COPD excluded, biological donor independence `unknown`. |
| E2 | `phase2/feasibility/reference/s02_aggregate.json` | measured | 54/336 genes `<1%` detection in both IPF and Control; random 100-cell mixtures yield 68.5%–77.3% myeloid cells, median 19,922–27,954 panel UMIs, and 0 zero-total mixtures. |
| E3 | `phase2/EXPERIMENT.md` | documented | Specifies 100 cells per mixture within one atlas donor, donor-balanced within disease group, normalized to 10,000 counts + `log1p`, and negative control permuting gene identities with fixed mixture membership. |
| E4 | `phase2/production/atlas/{mixtures,controls,test_atlas_s03}.py` | measured | Production implementation and 13 passing unit tests under `-W error`. |
| E5 | `phase2/production/types.py` lines 681 and 725 | measured | `np.full(..., "synthetic_...", dtype=str)` creates `<U1` arrays truncating `source` to `'s'`; reported to coordinator without modifying shared file. |

## Assessment

### 1. Documented `GSE136831` status preserved

`GSE136831_STATUS` is exported as a frozen dataclass with an immutable `MappingProxyType` for `potential_aliases={"CTGF": "CCN2"}`:

- `exact_shared_genes=336`, `missing_genes=6` (`CD68`, `FKBP11`, `MS4A7`, `PDGFRA`, `SAA2`, `SOX2`), `low_detection_genes_below_1pct=54`.
- `eligible_ipf_cells=144,404` (`32` donors), `eligible_control_cells=95,303` (`28` donors), `excluded_groups=("COPD",)`, `excluded_multiplet_cells=5,278`.
- `random_myeloid_fraction_range=(0.685, 0.773)`.
- `biological_donor_independence="unknown"`. `MixtureBatch` and `sample_atlas_mixtures` reject unverified `"documented_disjoint"` or `"documented_overlap_excluded"` claims lacking a non-empty `independence_evidence` string.

### 2. Quantitative assessment: 100-cell mixtures vs `54.4 × 54.4 µm` lung Xenium tiles

- **Tile footprint:** A `54.4 × 54.4 µm` tile spans `2,959.36 µm²`. At typical FFPE lung section thickness (`4–5 µm`) and observed lung cellularity (ranging from sparse alveolar parenchyma with open airspaces to dense fibrotic consolidation), a sectioned tile typically intersects **`~15–45` partial cell/nucleus profiles** (effective cell area `~65–200 µm²/cell` in consolidated vs partially aerated tissue), far fewer than `100` intact dissociated whole cells.
- **Implication of `cells_per_mixture=100`:** Summing 100 whole single-cell UMI profiles provides a **low-variance, high-depth bulk-like pseudo-tile** (median `19,922–27,954` panel UMIs in `s02_aggregate.json`, `0` zero-total mixtures, median `61–85` zero-count genes per mixture) rather than a matched-count spatial tile. At `25–50` cells (matching spatial density more closely), sampling variance and gene dropout increase substantially; `sample_atlas_mixtures` therefore supports configurable `cells_per_mixture` for prespecified sensitivity (`25, 50, 100, 200`) without selecting mixture size on real outcomes.
- **Composition mismatch:** Random single-donor 100-cell mixtures reproduce the atlas dissociation skew (`68.5%` IPF / `77.3%` Control myeloid vs `~20%–26%` spatial myeloid). Lineage-stratified mixtures (`lineage_weights` via largest-remainder quotas) test sensitivity against this skew but require replacement in sparse Control strata (`Stromal`, `Endothelial`, `Epithelial`).
- **Spatial neighborhood caveat:** **Synthetic mixtures do not represent measured spatial neighborhoods.** Random or stratified within-donor cell sums lack tissue architecture, cell-cell contact structure, lumen/airspace geometry, and stromal-epithelial interface gradients present in Xenium FFPE tiles.

### 3. Cross-assay UMI vs Xenium probe-count normalization assumptions

- **What `10,000 + log1p` corrects:** Global library-depth differences between 3′ whole-cell UMI sums (panel share `~3.7%–3.8%` of total UMIs; `2.4%` lymphoid to `4.4%` IPF stromal) and targeted FFPE Xenium probe counts, plus global mean shift after per-assay centering.
- **What it does NOT correct:** (a) Gene-specific capture/hybridization efficiency differences (3′ poly-A intronic+exonic UMI counting vs fixed FFPE probes); (b) lineage-dependent panel-share variation (e.g., epithelial pooled share `6.68%` vs per-cell median `2.48%` in Control); (c) sectioned-nucleus partial volume vs whole-cell transcriptomes; and (d) dissociation stress/dropout of fragile epithelial and stromal cells.

### 4. Matched negative controls and accidental-alignment prevention

Both negative controls preserve **bit-identical** `membership_cell_ids`, `membership_cell_indices`, `donor`, `disease_group`, `genes`, row totals, and sorted column-sum marginals:

- **`make_global_gene_shuffle_control`:** Single deterministic global derangement across all `G` genes (`fixed_point_count = 0`, `fixed_gene_fraction = 0.0`). Cannot reconstruct original gene alignment.
- **`make_abundance_stratified_gene_shuffle_control`:** Partitions genes into mean-expression/detection quantile strata (merging any size-1 chunk to guarantee derangeability) and enforces strict within-stratum derangements. Supports the 54 `<1%` low-detection genes in two explicit modes: `own_stratum` (0 fixed points globally; all 54 strictly deranged within their dedicated stratum) and `held_fixed` (exact 54 low-detection genes fixed; all 282 non-fixed genes strictly deranged, `alignment_reconstructed = False`).
- **`verify_control_properties`:** Exhaustively verifies membership identity, row-total identity, marginal preservation, permutation validity, stratum preservation, and absence of non-fixed-gene alignment reconstruction.

## Utilities and tests

Public exports in `phase2/production/atlas/__init__.py`:
- `GSE136831_STATUS`, `AtlasReferenceStatus`
- `MixtureBatch`, `allocate_lineage_quota`, `sample_atlas_mixtures`
- `ShuffledAtlasControl`, `make_global_gene_shuffle_control`, `make_abundance_stratified_gene_shuffle_control`, `verify_control_properties`

Verification command:
```powershell
.\run.ps1 python -W error -m unittest discover -s phase2/production/atlas -p "test_*.py" -v
```
Result: **13 tests, 0 failures** (`0.735 s`). Coverage includes `GSE136831_STATUS` immutability, unverified independence rejection, deterministic reproducibility, single-donor-per-mixture default and explicit `multi_donor` mode, disease/donor balancing, NFKC/case-fold/source-alias prohibited-donor blocking, replacement vs `skip_small_donors` policy, lineage-stratified composition shift, mixture-size sensitivity (`25, 50, 100, 200`), `ExposureTrackerProtocol` integration, global derangement across 25 seeds, 336-gene stratified shuffle with all 54 low-detection genes in both modes, and tamper detection.

## Unresolved dependencies

- `U1` (authors/user, non-blocking for synthetic `s03`, blocking for confirmatory claim): Donor crosswalk or documented statement proving `GSE136831` vs `GSE250346` independence; status remains `unknown`.
- `U2` (coordinator, non-blocking): Fix `np.full(..., dtype=str)` `<U1` truncation in `phase2/production/types.py` lines 681 and 725 (use `dtype=object` or `np.asarray([val] * n, dtype=str)`).
- `U3` (coordinator, non-blocking): Confirm whether the primary January 20 run should report both `global_gene_shuffle` and `abundance_stratified_gene_shuffle` (`own_stratum` vs `held_fixed` for the 54 low-detection genes) and whether `cells_per_mixture` sensitivity (`25, 50, 100, 200`) is included in secondary tables.

## Recommendation

Adopt `phase2/production/atlas` for Wave 2 `controls-s03` and coordinator `runner` integration. Keep `cells_per_mixture=100` as the `EXPERIMENT.md` default with `25, 50, 200` as prespecified sensitivity checks, run both global and abundance-stratified deranged controls with identical memberships, and keep `GSE136831` biological independence labeled `unknown` until `U1` is resolved. Do not interpret synthetic atlas mixtures as measured spatial neighborhoods.
