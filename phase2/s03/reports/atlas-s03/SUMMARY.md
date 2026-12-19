# atlas-s03 Summary

- **Status:** `complete` (production implementation and synthetic validation; no real outcomes opened).
- **Headline:** Implemented `phase2/production/atlas/` with `GSE136831_STATUS`, deterministic single-donor-per-mixture sampling (`sample_atlas_mixtures`) with exact membership ledgers, prohibited-donor blocking, replacement/small-donor policies, lineage stratification, `ExposureTrackerProtocol` integration, and two strictly-deranged negative controls (`make_global_gene_shuffle_control`, `make_abundance_stratified_gene_shuffle_control`) plus `verify_control_properties`.
- **Test count:** `13/13` unit tests passed under `-W error` (`0` failures, `0.74 s`).
- **Key scientific caveats:** Synthetic 100-cell mixtures exceed typical sectioned cell density in a `54.4 × 54.4 µm` (`~2,959 µm²`, `~15–45` cells) lung Xenium tile, do not represent measured spatial neighborhoods, and retain `68.5%–77.3%` myeloid skew under random sampling. Cross-assay depth normalization removes total-count shift but not lineage- or gene-specific capture differences. `GSE136831` biological donor independence remains `unknown`.
- **Coordinator bug note:** `build_base_synthetic_fixture` in `phase2/production/types.py` uses `np.full(..., dtype=str)`, truncating `source` to `<U1` (`'s'`).
- **Next dependency:** Wave 2 `controls-s03` and coordinator `runner` integration.
