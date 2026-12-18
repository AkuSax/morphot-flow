"""Tests for the Phikon development protocol: NEST, alignment guard and lock (synthetic only)."""
import json
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

from core.eval import loso
from streams.methods import alignment as al
from streams.methods import evaluator as ev
from streams.methods import phikon_eval as pe
from streams.methods.simulate import simulate


def small_aligned(seed=4, d=12):
    slides, genes = simulate(seed, "c_real_signal", n_studies=4, slides_per_study=2, n_spots=120,
                             d=d, n_genes=120)
    aligned = {}
    for s in slides:
        C = np.asarray(s.C, float)
        E = np.asarray(s.E, float)
        Y = np.asarray(s.Y, float)
        aligned[s.slide_id] = pe.Aligned(
            s.slide_id, s.study_id, s.donor_id, np.asarray(s.xy, float), np.asarray(s.barcodes),
            {"combined": al.Block("C", C, s.barcodes, al.sha_array(C), "test")},
            al.Block("E", E, s.barcodes, al.sha_array(E), "test"),
            al.Block("Y", Y, s.barcodes, al.sha_array(Y), "test"))
    return aligned, genes


class Penalty(unittest.TestCase):
    def test_ties_go_to_larger_penalty(self):
        cands = [-2.0, -1.0, 0.0, math.inf]
        self.assertEqual(pe.choose_penalty(cands, [0.5, 0.7, 0.7, 0.7]), math.inf)
        self.assertEqual(pe.choose_penalty(cands, [0.5, 0.7, 0.2, 0.1]), -1.0)

    def test_grid_has_infinity_last(self):
        self.assertEqual(len(pe.UE_GRID), 13)
        self.assertEqual(pe.UE_CANDS[-1], math.inf)
        self.assertEqual(pe.UE_GRID[0], -2.0)
        self.assertEqual(pe.UE_GRID[-1], 4.0)


class NestIdentity(unittest.TestCase):
    def test_infinity_reproduces_C_bit_for_bit(self):
        aligned, genes = small_aligned()
        with tempfile.TemporaryDirectory() as tmp:
            rows, man = pe.run_variant(aligned, genes, "combined", tmp, methods=("C", "NEST"), curve=True)
        for fold in man["folds"]:
            info = fold["inf_equals_C"]
            self.assertTrue(info["bit_identical"] or info["max_abs_gap"] <= 1e-10)
            self.assertLessEqual(info["max_abs_gap"], 1e-10)

    def test_nest_at_infinity_matches_direct_C_fit(self):
        slides, genes = simulate(6, "c_real_signal", n_studies=4, slides_per_study=2, n_spots=120, d=12, n_genes=120)
        valid, g, p, d = ev.validate(slides, genes)
        feats = ev.make_features(valid)
        ctx = ev.Context(feats)
        train = [s for s in valid if feats[s].study != "study0"]
        Y = {i: valid[i].Y for i in train}
        P = ev.select_panel(train, Y, g)
        mom = ev.moments(ctx, train, Y, P)
        m_nest = pe.nest_model(-1.0, math.inf, mom)
        m_c = ev.fit("C", (-1.0,), mom)
        test = [s for s in valid if feats[s].study == "study0"]
        for s in test:
            self.assertTrue(np.array_equal(ev.predict(m_nest, feats[s]), ev.predict(m_c, feats[s])))


class Alignment(unittest.TestCase):
    def setUp(self):
        self.aligned, self.genes = small_aligned()
        self.sid = sorted(self.aligned)[0]

    def test_clean_blocks_pass(self):
        slides = pe.to_slides(self.aligned, "combined")
        self.assertEqual(len(slides), len(self.aligned))

    def test_row_roll_with_untouched_barcodes_refused(self):
        a = self.aligned[self.sid]
        rolled = np.roll(a.C["combined"].array, 1, axis=0)
        blk = al.Block("C", rolled, a.C["combined"].barcodes, a.C["combined"].loaded_sha, "test")
        self.aligned[self.sid] = pe.Aligned(a.slide_id, a.study_id, a.donor_id, a.xy, a.barcodes,
                                            {"combined": blk}, a.E, a.Y)
        with self.assertRaises(al.AlignmentError):
            pe.to_slides(self.aligned, "combined")

    def test_row_roll_with_rolled_barcodes_refused(self):
        a = self.aligned[self.sid]
        rolled = np.roll(a.C["combined"].array, 1, axis=0)
        rb = np.roll(a.C["combined"].barcodes, 1)
        blk = al.Block("C", rolled, rb, al.sha_array(rolled), "test")
        self.aligned[self.sid] = pe.Aligned(a.slide_id, a.study_id, a.donor_id, a.xy, a.barcodes,
                                            {"combined": blk}, a.E, a.Y)
        with self.assertRaises(al.AlignmentError):
            pe.to_slides(self.aligned, "combined")

    def test_E_and_Y_roll_refused(self):
        a = self.aligned[self.sid]
        for field in ("E", "Y"):
            blk = getattr(a, field)
            rolled = np.roll(blk.array, 1, axis=0)
            bad = al.Block(blk.name, rolled, blk.barcodes, blk.loaded_sha, "test")
            aa = pe.Aligned(a.slide_id, a.study_id, a.donor_id, a.xy, a.barcodes, a.C,
                            bad if field == "E" else a.E, bad if field == "Y" else a.Y)
            with self.assertRaises(al.AlignmentError):
                pe.to_slides({self.sid: aa}, "combined")

    def test_missing_barcodes_refused(self):
        a = self.aligned[self.sid]
        blk = al.Block("E", a.E.array, None, a.E.loaded_sha, "test")
        aa = pe.Aligned(a.slide_id, a.study_id, a.donor_id, a.xy, a.barcodes, a.C, blk, a.Y)
        with self.assertRaises(al.AlignmentError):
            pe.to_slides({self.sid: aa}, "combined")

    def test_canonical_join_refuses_duplicates_and_misses(self):
        ids = np.array(["a", "b", "b"])
        with self.assertRaises(al.AlignmentError):
            al.canonical_rows(ids, np.zeros((3, 2)), np.array(["a", "b"]))
        with self.assertRaises(al.AlignmentError):
            al.canonical_rows(np.array(["a", "b"]), np.zeros((2, 2)), np.array(["a", "c"]))


class LockAndVision(unittest.TestCase):
    def test_lock_mismatch_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            lock = Path(tmp) / "lock.json"
            lock.write_text(json.dumps({"evaluation_code": {"streams/methods/evaluator.py": "0" * 64}}))
            with self.assertRaises(al.LockError):
                pe.verify_lock(lock)

    def test_lock_without_codes_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            lock = Path(tmp) / "lock.json"
            lock.write_text(json.dumps({}))
            with self.assertRaises(al.LockError):
                pe.verify_lock(lock)

    def test_vision_metadata_sha_mismatch_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp) / "enc" / "s1"
            base.mkdir(parents=True)
            np.save(base / "embeddings.npy", np.zeros((4, 3), dtype=np.float32))
            np.save(base / "spot_ids.npy", np.array(["a", "b", "c", "d"]))
            (base / "metadata.json").write_text(json.dumps({"embeddings_sha256": "f" * 64}))
            old = pe.VISION
            pe.VISION = Path(tmp)
            try:
                with self.assertRaises(al.AlignmentError):
                    pe.load_vision("enc", "s1", np.array(["a", "b", "c", "d"]))
            finally:
                pe.VISION = old

    def test_missing_embeddings_are_blocked_not_failed(self):
        with tempfile.TemporaryDirectory() as tmp:
            old = pe.VISION
            pe.VISION = Path(tmp)
            try:
                with self.assertRaises(al.BlockedError):
                    pe.build_aligned("phikon", {"s1": {}}, None)
            finally:
                pe.VISION = old


class LockInputs(unittest.TestCase):
    def test_missing_inputs_mapping_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            lock = Path(tmp) / "lock.json"
            codes = pe.evaluation_code_hashes()
            lock.write_text(json.dumps({"evaluation_code": codes}))
            with self.assertRaises(al.LockError):
                pe.verify_lock(lock)

    def test_wrong_input_hash_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            lock = Path(tmp) / "lock.json"
            codes = pe.evaluation_code_hashes()
            inputs = {rel: "0" * 64 for rel in pe.input_paths()}
            lock.write_text(json.dumps({"evaluation_code": codes, "inputs": inputs}))
            with self.assertRaises(al.LockError):
                pe.verify_lock(lock)

    def test_correct_lock_passes(self):
        with tempfile.TemporaryDirectory() as tmp:
            lock = Path(tmp) / "lock.json"
            lock.write_text(json.dumps({"evaluation_code": pe.evaluation_code_hashes(),
                                        "inputs": pe.input_hashes()}))
            self.assertIn("evaluation_code", pe.verify_lock(lock))


class MeasurementAndMeans(unittest.TestCase):
    def test_measurement_E_is_clean_combined(self):
        aligned, _ = small_aligned()
        E_map = pe.measurement_E_map(aligned)
        for sid, a in aligned.items():
            self.assertTrue(np.array_equal(E_map[sid], a.C["combined"].array))

    def test_c_means_two_definitions(self):
        rows = [{"method": "C", "study_id": "a", "pcc": 0.1},
                {"method": "C", "study_id": "a", "pcc": 0.2},
                {"method": "C", "study_id": "b", "pcc": 0.6}]
        m = pe.c_means(rows)
        self.assertAlmostEqual(m["C_mean_pcc_slide_average"], 0.3)
        self.assertAlmostEqual(m["C_mean_pcc_equal_study"], (0.15 + 0.6) / 2)


def fake_summary(mean_deltas, curve_mean=0.0, n_pos=8, loso_min=None):
    studies = [f"g{k}" for k in range(8)]
    per = {g: mean_deltas[k] for k, g in enumerate(studies)}
    m = float(np.mean(list(per.values())))
    lm = loso_min if loso_min is not None else m
    nest = {"per_study_delta": per, "mean_equal_study_weight": m, "n_positive": n_pos,
            "loso_mean_min": lm, "loso_mean_max": m}
    curve = {pe.fmt_u(u): {"mean_equal_study_weight": curve_mean} for u in pe.UE_GRID}
    return {"NEST": nest, "uE_curve_fixed_across_folds": curve}


class Labels(unittest.TestCase):
    def strong_summary(self):
        s = {v: fake_summary([0.04] * 8, curve_mean=0.02) for v in pe.VARIANTS}
        return s

    def test_promising_when_all_conditions_hold(self):
        summ = self.strong_summary()
        cm = {"controls": [{"control": "E_comp_shuffle", "seed": 1, "NEST_minus_C_mean": 0.001},
                           {"control": "E_gaussian", "seed": 1, "NEST_minus_C_mean": -0.002}]}
        label, mean, checks = pe.protocol_label(summ, cm, ref_summ={"handcrafted": 0.01, "untrained_vitb16": 0.02})
        self.assertEqual(label, "PROMISING", checks)

    def test_weak_when_one_condition_fails(self):
        summ = self.strong_summary()
        cm = {"controls": [{"control": "E_gaussian", "seed": 1, "NEST_minus_C_mean": 0.5}]}
        label, _, checks = pe.protocol_label(summ, cm, ref_summ={"handcrafted": 0.01, "untrained_vitb16": 0.02})
        self.assertEqual(label, "WEAK")
        self.assertFalse(checks["controls_within_0.01_of_zero"])

    def test_not_supported_below_0_01(self):
        summ = {v: fake_summary([0.001] * 8) for v in pe.VARIANTS}
        cm = {"controls": []}
        label, _, _ = pe.protocol_label(summ, cm, ref_summ=None)
        self.assertEqual(label, "NOT SUPPORTED")

    def test_compare_contrasts_and_refusal_when_missing(self):
        enc = {"phikon": (({v: fake_summary([0.05] * 8) for v in pe.VARIANTS}), {"controls": []}),
               "handcrafted": (({v: fake_summary([0.01] * 8) for v in pe.VARIANTS}), {"controls": []}),
               "untrained_vitb16": (({v: fake_summary([0.0] * 8) for v in pe.VARIANTS}), {"controls": []})}
        out = pe.compare_encoders(enc)
        diff = out["contrasts"]["phikon_minus_handcrafted"]["combined"]
        self.assertAlmostEqual(diff["mean"], 0.04)
        self.assertEqual(diff["n_positive"], 8)
        self.assertEqual(len(diff["t95"]), 2)
        with self.assertRaises(al.BlockedError):
            pe.compare_encoders({"phikon": enc["phikon"]})


if __name__ == "__main__":
    unittest.main()
