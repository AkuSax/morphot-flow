# Prepared-input runner bridge

`phase2/production/runner/prepared_inputs.py` connects the metadata-only adapters to the production evaluation pipeline (`run_integrated_synthetic_experiment`). The adapters are `RealB1CohortAdapter` / `inventory_b1_artifacts` and `GSE136831AtlasAdapter`.

## Callables

All of these are exported from `phase2.production.runner`.

| Callable | Purpose |
| --- | --- |
| `SuppliedEmbeddings(by_sample, encoder_name, encoder_digest, feature_source, row_ids=None, tile_coords_um=None, low_level_density=None, image_composition=None)` | Holds the caller-supplied per-sample embeddings, in adapter row order. `SuppliedEmbeddings.from_directory(dir, codes, ...)` reads `<dir>/<code>/X.npy` and an optional `row_ids.txt`. This is the same layout as `RealB1CohortAdapter(encoder_embeddings_dir=...)`. |
| `SyntheticRNAFixture(seed, latent_dim, signal_scale, depth, atlas_cells_per_donor, atlas_donors_per_group)` | The only source of RNA outcomes. It generates Poisson spatial counts from a random latent map of the supplied embeddings. It also generates atlas cells from the same gene programs. |
| `build_prepared_inputs(b1_inventory=, atlas_metadata=, embeddings=, rna_fixture=, genes=, protocol_rule=, shared_genes=None, max_tiles_per_sample=None)` | Builds `PreparedRunnerInputs` (`paired`, `atlas`, `manifest`, `manifest_sha256`). |
| `run_prepared_input_experiment(prepared=, config=, output_dir=, ...)` | Runs the full pipeline with `execution_context="synthetic"`. It returns the runner report plus a `prepared_input` block. |
| `open_real_outcome_bridge(**gates)` | Always raises `RealOutcomeLockedError`. |

Usage:

```python
inv = RealB1CohortAdapter(root, encoder_embeddings_dir=emb_dir, feature_source=src).load_metadata_only()
atlas_meta = GSE136831AtlasAdapter(root).inspect_metadata()
emb = SuppliedEmbeddings.from_directory(emb_dir, codes, encoder_name=..., encoder_digest=..., feature_source=src)
prep = build_prepared_inputs(b1_inventory=inv, atlas_metadata=atlas_meta, embeddings=emb,
                             rna_fixture=SyntheticRNAFixture(), genes=load_reference_panels().spatial_343)
res = run_prepared_input_experiment(prepared=prep, config=ExperimentConfig(split_scheme="option_a",
                                    sealed_donors=(ipf, ctrl)), output_dir=out)
```

## Where each input comes from

- **Taken from the adapters:** the sample, donor, slide and disease-group axes, and the per-sample row counts (`v2.n_rows`). Also the primary-only and `protocol_rule` filtering (`v1_exclude_b19` drops B19), the zero-retained genes (B19 `VPREB3`), the atlas donor-group sizes, the atlas `independence_status`, and the manifest digests.
- **Taken only from the caller:** `X`, plus the optional coordinates, density and composition.
- **Synthetic:** spatial `Y_counts`, atlas counts, and the atlas donor/cell/lineage tokens.

## Safeguards

- **No synthetic feature substitution.** Each of these raises `PreparedInputError`:
  - an active sample with no embeddings
  - a row count that differs from the inventory
  - non-finite values
  - constant embeddings
  - a dimension mismatch
  - a mock, synthetic or placeholder `feature_source`, encoder name or encoder digest

  Density and composition are never derived from the embeddings.
- **Real outcome lock.**
  - `build_prepared_inputs` accepts only a `SyntheticRNAFixture`.
  - It rejects inventories that report `outcomes_loaded`, and atlases that report `counts_loaded`.
  - The run always forces `execution_context="synthetic"`, so every claim has `real_scientific_claim_eligible=False`. If a claim ever came back eligible, the run would raise.
  - `open_real_outcome_bridge` raises even when all four pre-outcome gates are set.
- **Final holdout.**
  - The Option A sealed pair must be present in the cohort.
  - The runner's `SealedOutcomeBoundary`, `GuardedCohortLoader`, declared manifest and `can_unlock_final_evaluation` all run unchanged. Shortened runs never unlock Stage 4.
  - Tests check that the sealed donors never appear in any exposure-ledger event.
- **Binding.**
  - The encoder identity and the prepared-input manifest SHA-256 are bound into `ExperimentConfig` (`encoder_*`, `data_manifest_sha256`). The config's atlas independence status must equal the adapter's.
  - `prepared_input_manifest.json` is written to `output_dir`. Reusing that directory without `resume=True` is refused, and so is resuming with different inputs or config.

## Limitations

- Results are engineering evidence only. RNA is synthetic, so the numbers are not scientific findings.
- Real B1 outcome loading is not implemented here. It needs a separate, approved change once verdict J is no longer NO-GO.
- Atlas donors are synthetic tokens. By default each group is capped at 4 donors (`atlas_donors_per_group=None` uses the adapter counts). GSE136831 cell metadata and lineages are not read.
- Methods that need `low_level_density`, `image_composition` or `tile_coords_um` report unavailable unless those inputs are supplied.
- `max_tiles_per_sample` keeps the first N rows of each sample and sets `manifest.truncated`. Do not use it for full-protocol qualification.
- The atlas/target panel is `genes ∩ shared_genes`. `manifest.atlas_panel_is_full_shared` records whether that is the full 336-gene panel.

## Tests

`python -W error -m unittest phase2.production.runner.test_prepared_inputs` runs 11 tests in about 17 s.

The tests build the B1 inventory with the real `RealB1CohortAdapter`, run over the synthetic temp tree from `adapters/test_adapters_s04.py`. The atlas metadata comes from `GSE136831AtlasAdapter` over a header-only temp tree. Embeddings are loaded through `RealB1CohortAdapter.load_features`.

The tests cover:
- the shortened run and the full Stage 4 run through the real pipeline
- a bitwise replay of the full run
- the resume and binding guards
- every substitution and lock rejection
