"""Tests for the prepared-input runner bridge (adapter structures + supplied embeddings -> runner).

All data is synthetic and written to temporary directories: the B1 tree reuses the s04 adapter test
fixture (coded, header-shaped files) and the GSE136831 reference tree is a minimal header fixture.
No real local data, network or cloud access is used.
"""
from __future__ import annotations

from dataclasses import replace
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from phase2.production.adapters import GSE136831AtlasAdapter, RealB1CohortAdapter
from phase2.production.adapters.test_adapters_s04 import _write_synthetic_b1_tree
from phase2.production.isolation import PersistentExposureLedger
from phase2.production.runner import (
    PreparedInputError,
    RealOutcomeLockedError,
    SuppliedEmbeddings,
    SyntheticRNAFixture,
    build_prepared_inputs,
    open_real_outcome_bridge,
    run_prepared_input_experiment,
)
from phase2.production.types import ExperimentConfig, load_reference_panels

ENCODER_NAME = "unit-test-frozen-encoder"
ENCODER_DIGEST = "a" * 64
FEATURE_SOURCE = "unit_test_supplied_encoder_output"
EMBED_DIM = 12
TILES = 12
METHODS = ("training_mean", "frozen_embedding_ridge", "paired_pca", "atlas_pca")


def _write_atlas_tree(base: Path) -> None:
    ref2 = base / "local" / "phase2" / "reference-s02"
    ref2.mkdir(parents=True, exist_ok=True)
    panels = load_reference_panels(base)
    genes = list(panels.shared_336) + ["CTGF"]
    (ref2 / "stream_info.json").write_text(
        json.dumps({"header": {"rows": 45_947, "cols": 312_928}, "verify": {}}), encoding="utf-8"
    )
    (ref2 / "donor_order.json").write_text(
        json.dumps(
            {
                "IPF": [f"a_ipf_{i}" for i in range(32)],
                "Control": [f"a_ctl_{i}" for i in range(28)],
                "COPD": [f"a_copd_{i}" for i in range(18)],
            }
        ),
        encoding="utf-8",
    )
    np.savez(ref2 / "panel_counts.npz", counts=np.zeros((2, len(genes)), dtype=np.int32))
    np.savez(ref2 / "donor_detection.npz", genes=np.asarray(genes, dtype=str))


class _Fixture:
    """Synthetic repo tree run through the REAL adapters, plus supplied embedding files."""

    def __init__(self, base: Path) -> None:
        self.root = _write_synthetic_b1_tree(base / "repo")
        _write_atlas_tree(self.root)
        self.b1_adapter = RealB1CohortAdapter(
            self.root,
            allow_mock_features=False,
            allow_outcomes=False,
            feature_source="b1_verified_frozen_encoder",
            encoder_embeddings_dir=base / "embeddings",
        )
        self.inventory = self.b1_adapter.load_metadata_only(verify_file_hashes=False)
        self.atlas_meta = GSE136831AtlasAdapter(self.root, independence_status="unknown").inspect_metadata(
            verify_file_hashes=False
        )
        self.codes = [s["code"] for s in self.inventory["samples"] if s["is_primary"]]
        emb_dir = base / "embeddings"
        rng = np.random.default_rng(7)
        for s in self.inventory["samples"]:
            if not s["is_primary"]:
                continue
            d = emb_dir / s["code"]
            d.mkdir(parents=True, exist_ok=True)
            np.save(d / "X.npy", rng.normal(size=(int(s["v2"]["n_rows"]), EMBED_DIM)).astype(np.float32))
        # Embeddings reach the bridge through the adapter's real feature loader (no placeholder X.npy).
        loaded = self.b1_adapter.load_features(self.codes, mmap=False)  # no mmap: Windows temp cleanup
        self.embeddings = SuppliedEmbeddings(
            by_sample=loaded,
            encoder_name=ENCODER_NAME,
            encoder_digest=ENCODER_DIGEST,
            feature_source=FEATURE_SOURCE,
        )
        panels = load_reference_panels(self.root)
        self.genes = list(panels.spatial_343[:22]) + ["VPREB3", "CCN2"]
        self.shared = panels.shared_336
        self.emb_dir = emb_dir

    def prepared(self, **kw):
        args = dict(
            b1_inventory=self.inventory,
            atlas_metadata=self.atlas_meta,
            embeddings=self.embeddings,
            rna_fixture=SyntheticRNAFixture(seed=11, atlas_cells_per_donor=30, atlas_donors_per_group=3),
            genes=self.genes,
            shared_genes=self.shared,
            max_tiles_per_sample=TILES,
        )
        args.update(kw)
        return build_prepared_inputs(**args)

    def sealed_pair(self, prepared) -> tuple[str, str]:
        strata = prepared.paired.donor_strata()
        ipf = sorted(d for d, g in strata.items() if g == "IPF")
        ctl = sorted(d for d, g in strata.items() if g == "Control")
        return ipf[0], ctl[0]


def _config(sealed: tuple[str, str] | None, **kw) -> ExperimentConfig:
    base = dict(
        split_scheme="option_a",
        sealed_donors=sealed,
        budgets=(4, 8),
        draws_per_fold=1,
        pca_rank=4,
        atlas_cells_per_mixture=15,
        atlas_mixtures_per_group=6,
        methods=METHODS,
        hyperparameters={"ridge_alpha": 1.0, "pca_predictor": "ridge", "knn_k": 5, "tuning_mode": "fixed"},
    )
    base.update(kw)
    return ExperimentConfig(**base)


class TestPreparedInputBuild(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._td = tempfile.TemporaryDirectory()
        cls.fx = _Fixture(Path(cls._td.name))

    @classmethod
    def tearDownClass(cls) -> None:
        cls._td.cleanup()

    def test_adapter_structures_drive_cohort_axes(self) -> None:
        p = self.fx.prepared()
        paired, atlas = p.paired, p.atlas
        self.assertEqual(len(set(paired.sample.tolist())), 15)
        strata = paired.donor_strata()
        self.assertEqual(sum(g == "IPF" for g in strata.values()), 7)
        self.assertEqual(sum(g == "Control" for g in strata.values()), 6)
        self.assertEqual(paired.X.shape, (15 * TILES, EMBED_DIM))
        # X is exactly the supplied embeddings (first TILES rows of each sample), never substituted.
        for code in ("B03", "B19", "B17"):
            np.testing.assert_array_equal(
                paired.X[paired.sample == code], np.asarray(self.fx.embeddings.by_sample[code][:TILES])
            )
        # B19 documented zero-retained VPREB3 survives into structure and synthetic outcomes.
        self.assertEqual(paired.zero_retained_genes.get("B19"), ("VPREB3",))
        vp = list(paired.genes).index("VPREB3")
        self.assertEqual(float(paired.Y_counts[paired.sample == "B19", vp].sum()), 0.0)
        self.assertGreater(float(paired.Y_counts[paired.sample != "B19", vp].sum()), 0.0)
        # Atlas: adapter status, shared-panel restriction (CCN2 not in shared_336), synthetic donors.
        self.assertEqual(atlas.independence_status, "unknown")
        self.assertNotIn("CCN2", atlas.genes.tolist())
        self.assertIn("VPREB3", atlas.genes.tolist())
        self.assertTrue(set(atlas.donor.tolist()).isdisjoint(set(paired.donor.tolist())))
        self.assertEqual(p.manifest["atlas"]["adapter_donor_counts"], {"IPF": 32, "Control": 28})
        self.assertFalse(p.real_outcomes_loaded)
        self.assertTrue(p.manifest["truncated"])
        self.assertEqual(p.manifest["rna_source"], "synthetic_rna_fixture")

    def test_deterministic_manifest(self) -> None:
        a, b = self.fx.prepared(), self.fx.prepared()
        self.assertEqual(a.manifest_sha256, b.manifest_sha256)
        np.testing.assert_array_equal(a.paired.Y_counts, b.paired.Y_counts)
        c = self.fx.prepared(rna_fixture=SyntheticRNAFixture(seed=12, atlas_donors_per_group=3))
        self.assertNotEqual(a.manifest_sha256, c.manifest_sha256)

    def test_v1_protocol_excludes_b19_without_needing_its_embeddings(self) -> None:
        emb = dict(self.fx.embeddings.by_sample)
        emb.pop("B19")
        p = self.fx.prepared(
            protocol_rule="v1_exclude_b19",
            embeddings=replace(self.fx.embeddings, by_sample=emb),
        )
        self.assertNotIn("B19", set(p.paired.sample.tolist()))
        self.assertEqual(len(set(p.paired.sample.tolist())), 14)

    def test_from_directory_matches_adapter_loader(self) -> None:
        d = SuppliedEmbeddings.from_directory(
            self.fx.emb_dir,
            self.fx.codes,
            encoder_name=ENCODER_NAME,
            encoder_digest=ENCODER_DIGEST,
            feature_source=FEATURE_SOURCE,
            mmap=False,
        )
        self.assertEqual(d.digest(self.fx.codes), self.fx.embeddings.digest(self.fx.codes))
        with self.assertRaises(PreparedInputError):
            SuppliedEmbeddings.from_directory(
                self.fx.emb_dir,
                self.fx.codes + ["B99"],
                encoder_name=ENCODER_NAME,
                encoder_digest=ENCODER_DIGEST,
                feature_source=FEATURE_SOURCE,
            )

    def test_no_synthetic_feature_substitution(self) -> None:
        emb = dict(self.fx.embeddings.by_sample)
        # Missing sample -> error, not filler.
        missing = {k: v for k, v in emb.items() if k != "B04"}
        with self.assertRaisesRegex(PreparedInputError, "missing"):
            self.fx.prepared(embeddings=replace(self.fx.embeddings, by_sample=missing))
        # Row count disagrees with adapter inventory.
        short = dict(emb, B04=np.asarray(emb["B04"])[:-1])
        with self.assertRaisesRegex(PreparedInputError, "inventory declares"):
            self.fx.prepared(embeddings=replace(self.fx.embeddings, by_sample=short))
        # Non-finite values.
        bad = np.array(emb["B04"], dtype=np.float32)
        bad[0, 0] = np.nan
        with self.assertRaisesRegex(PreparedInputError, "non-finite"):
            self.fx.prepared(embeddings=replace(self.fx.embeddings, by_sample=dict(emb, B04=bad)))
        # Degenerate constant embeddings.
        const = np.ones_like(np.asarray(emb["B04"]))
        with self.assertRaisesRegex(PreparedInputError, "constant"):
            self.fx.prepared(embeddings=replace(self.fx.embeddings, by_sample=dict(emb, B04=const)))
        # Dimension mismatch.
        wide = np.zeros((np.asarray(emb["B04"]).shape[0], EMBED_DIM + 1), dtype=np.float32)
        with self.assertRaisesRegex(PreparedInputError, "dim mismatch"):
            self.fx.prepared(embeddings=replace(self.fx.embeddings, by_sample=dict(emb, B04=wide)))
        # Mock / synthetic / placeholder labels rejected.
        for src in ("mock", "synthetic-mock-256to224", "placeholder_rgb_stats", "", "random"):
            with self.assertRaises(PreparedInputError):
                SuppliedEmbeddings(emb, ENCODER_NAME, ENCODER_DIGEST, src)
        for name, digest in (("synthetic-mock-256to224", ENCODER_DIGEST), (ENCODER_NAME, "synthetic-mock-sha256-v1")):
            with self.assertRaises(PreparedInputError):
                SuppliedEmbeddings(emb, name, digest, FEATURE_SOURCE)

    def test_inputs_must_be_outcome_free_and_rna_synthetic(self) -> None:
        with self.assertRaises(PreparedInputError):
            self.fx.prepared(b1_inventory=dict(self.fx.inventory, outcomes_loaded=True))
        with self.assertRaises(PreparedInputError):
            self.fx.prepared(atlas_metadata=dict(self.fx.atlas_meta, counts_loaded=True))
        with self.assertRaises(RealOutcomeLockedError):
            self.fx.prepared(rna_fixture=object())

    def test_real_outcome_bridge_always_locked(self) -> None:
        with self.assertRaisesRegex(RealOutcomeLockedError, "missing pre-outcome gates"):
            open_real_outcome_bridge()
        with self.assertRaisesRegex(RealOutcomeLockedError, "not implemented"):
            open_real_outcome_bridge(
                human_registration_reviewed=True,
                encoder_embeddings_ready=True,
                user_protocol_approved=True,
                allow_outcomes=True,
            )


class TestPreparedInputRunner(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._td = tempfile.TemporaryDirectory()
        cls.base = Path(cls._td.name)
        cls.fx = _Fixture(cls.base)
        cls.prep = cls.fx.prepared()
        cls.sealed = cls.fx.sealed_pair(cls.prep)

    @classmethod
    def tearDownClass(cls) -> None:
        cls._td.cleanup()

    def test_shortened_run_through_real_pipeline_keeps_holdout_locked(self) -> None:
        out = self.base / "short"
        res = run_prepared_input_experiment(
            prepared=self.prep, config=_config(self.sealed), output_dir=out, max_folds=1, max_draws=1
        )
        self.assertEqual(res["execution_context"], "synthetic")
        self.assertTrue(res["is_shortened"])
        self.assertFalse(res["final_evaluation_unlocked"])
        self.assertIsNone(res["stage4_metrics"])
        self.assertEqual(res["config"]["encoder_name"], ENCODER_NAME)
        self.assertEqual(res["config"]["encoder_digest"], ENCODER_DIGEST)
        self.assertEqual(res["config"]["data_manifest_sha256"], self.prep.manifest_sha256)
        self.assertEqual(res["config"]["atlas_independence_status"], "unknown")
        self.assertFalse(res["prepared_input"]["real_scientific_claim_eligible"])
        for claim in res["claims"].values():
            self.assertFalse(claim["real_scientific_claim_eligible"])
        acct = res["prediction_accounting"]
        self.assertEqual(acct["requested_runs"], 1 * 1 * 2 * len(METHODS))
        records = res["method_status_records"]
        self.assertEqual(len(records), len(METHODS) * 2)
        for rec in records.values():
            self.assertEqual(rec["status"], "completed", rec)
            self.assertTrue(rec["has_valid_prediction_hash"])
        self._assert_sealed_never_exposed(out)

    def _assert_sealed_never_exposed(self, out: Path) -> None:
        ledger = PersistentExposureLedger.load(out / "exposure_ledger.json").to_dict()
        sealed_tokens = {f"b1_prepared_synthetic_rna:{d}" for d in self.sealed}
        # The ledger registers the sealed pair (raw or source-qualified) ...
        self.assertEqual(len(set(ledger["sealed_donors"]) & (set(self.sealed) | sealed_tokens)), 2)
        # ... and no outcome-exposure event (dev folds or Stage 4 fit) ever includes it.
        self.assertTrue(ledger["events"])
        for ev in ledger["events"]:
            self.assertFalse(sealed_tokens & set(ev["paired_donors"]), ev)
            self.assertFalse(set(self.sealed) & set(ev["paired_donors"]), ev)

    def test_full_manifest_unlocks_stage4_on_sealed_pair(self) -> None:
        out = self.base / "full"
        res = run_prepared_input_experiment(prepared=self.prep, config=_config(self.sealed), output_dir=out)
        self.assertFalse(res["is_shortened"])
        self.assertTrue(res["final_evaluation_unlocked"])
        self.assertIsNotNone(res["stage4_metrics"])
        self.assertTrue(all(len(h) == 64 for h in res["prediction_digests"].values() if isinstance(h, str)))
        for claim in res["claims"].values():
            self.assertFalse(claim["real_scientific_claim_eligible"])
        self._assert_sealed_never_exposed(out)
        # Replay from identical prepared inputs is bitwise identical.
        res2 = run_prepared_input_experiment(
            prepared=self.fx.prepared(), config=_config(self.sealed), output_dir=self.base / "full2"
        )
        self.assertEqual(res["reproducibility_digest"], res2["reproducibility_digest"])

    def test_resume_refuses_different_inputs_and_reuse_without_resume(self) -> None:
        out = self.base / "resume"
        run_prepared_input_experiment(
            prepared=self.prep, config=_config(self.sealed), output_dir=out, max_folds=1, max_draws=1
        )
        with self.assertRaisesRegex(PreparedInputError, "resume=True"):
            run_prepared_input_experiment(
                prepared=self.prep, config=_config(self.sealed), output_dir=out, max_folds=1, max_draws=1
            )
        other = self.fx.prepared(rna_fixture=SyntheticRNAFixture(seed=99, atlas_donors_per_group=3))
        with self.assertRaisesRegex(PreparedInputError, "different inputs"):
            run_prepared_input_experiment(
                prepared=other, config=_config(self.sealed), output_dir=out, max_folds=1, max_draws=1, resume=True
            )

    def test_config_binding_guards(self) -> None:
        with self.assertRaisesRegex(PreparedInputError, "encoder identity"):
            run_prepared_input_experiment(
                prepared=self.prep,
                config=_config(self.sealed, encoder_name="other-encoder", encoder_digest="b" * 64),
                output_dir=self.base / "g1",
            )
        with self.assertRaisesRegex(PreparedInputError, "independence_status"):
            run_prepared_input_experiment(
                prepared=self.prep,
                config=_config(self.sealed, atlas_independence_status="documented_disjoint"),
                output_dir=self.base / "g2",
            )
        with self.assertRaisesRegex(PreparedInputError, "sealed_donors"):
            run_prepared_input_experiment(
                prepared=self.prep, config=_config(("nope_ipf", "nope_ctl")), output_dir=self.base / "g3"
            )
        with self.assertRaisesRegex(PreparedInputError, "data_manifest"):
            run_prepared_input_experiment(
                prepared=self.prep,
                config=_config(self.sealed, data_manifest_sha256="c" * 64),
                output_dir=self.base / "g4",
            )
        tampered = replace(self.prep, manifest=dict(self.prep.manifest, rna_source="real"))
        with self.assertRaises((PreparedInputError, RealOutcomeLockedError)):
            run_prepared_input_experiment(prepared=tampered, config=_config(self.sealed), output_dir=self.base / "g5")
        relabeled = replace(self.prep, rna_source="real_b1")
        with self.assertRaises(RealOutcomeLockedError):
            run_prepared_input_experiment(prepared=relabeled, config=_config(self.sealed), output_dir=self.base / "g6")


if __name__ == "__main__":
    unittest.main()
