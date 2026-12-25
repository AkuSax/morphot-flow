"""Checks of the P2 run.  No skips: needs sections/, results.json, run_record.json.

  python -m unittest discover -s explore/v2/visium_prospective/run -p "test_p2_run.py" -v
"""
import json
import sys
import unittest
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
RUN = Path(__file__).resolve().parent
sys.path.insert(0, str(RUN))
import analyze as A  # noqa: E402
import common as C  # noqa: E402
import score as SC  # noqa: E402
import score_p2 as S  # noqa: E402
import verify_freeze as V  # noqa: E402

RES = json.loads((RUN / "results.json").read_text())
REC = json.loads((RUN / "run_record.json").read_text())
SPECS, DATA = A.load()


def walk(o, key):
    if isinstance(o, dict):
        for k, v in o.items():
            if k == key:
                yield v
            yield from walk(v, key)
    elif isinstance(o, list):
        for v in o:
            yield from walk(v, key)


class Freeze(unittest.TestCase):
    def test_every_frozen_hash_matches(self):
        res, bad = V.verify()
        self.assertEqual(bad, [])
        self.assertGreaterEqual(len(res), 36)

    def test_recorded_before_the_run_and_on_the_machine(self):
        self.assertEqual(REC["freeze_verification"]["mismatches"], [])
        self.assertTrue(REC["freeze_verification"]["sanity_checks"])
        self.assertEqual(REC["vm_verification"]["frozen_mismatches"], [])
        self.assertEqual(REC["vm_verification"]["data_mismatches"], [])
        self.assertLess(REC["freeze_verification"]["utc"], REC["vm"]["created_utc"])

    def test_model_weights_verified(self):
        man = json.loads((C.P2 / "frozen_gates/model_weights_manifest.json").read_text())
        for k, v in man["molf_checkpoints"].items():
            self.assertEqual(REC["weights_verified"][k], v["sha256"])
        self.assertEqual(REC["weights_verified"]["uni2h_pytorch_model.bin"], man["uni2h_weights"]["pytorch_model.bin"]["sha256"])

    def test_sanity_checks(self):
        self.assertTrue(S.sanity_checks())


class Sections(unittest.TestCase):
    def test_all_sections_scored_with_the_gate_unit_counts(self):
        self.assertEqual(sorted(DATA), sorted(SPECS))
        for sid, d in DATA.items():
            if SPECS[sid]["gate_eligible"] is not None:
                self.assertEqual(d["score"]["n_units"], SPECS[sid]["gate_eligible"], sid)

    def test_identity_gaps(self):
        gaps = [g for d in DATA.values() for g in walk(d["score"], "identity_gap")]
        self.assertGreater(len(gaps), 500)
        self.assertLess(max(gaps), 1e-9)

    def test_common_mask_is_shared_by_all_arms(self):
        """Every arm is scored on the same genes.  The one permitted difference is PROTOCOL 2.3: an arm whose constant
        predictions remove > 1% of the universe loses its veto and is listed; each difference must be explained that way."""
        for sid in DATA:
            z = np.load(RUN / "sections" / sid / "genes.npz")
            for target in ("raw", "cp10k"):
                sets = DATA[sid]["score"]["variants"]["primary"]["targets"][target]["sets"]
                for sset, arms in (("E_full", ("A1", "A2", "A3", "A3_0", "A3_1")), ("E_full_gap", ("A1", "A3", "A4"))):
                    listed = {}
                    for h in sets[sset].get("halves", [sets[sset]]):
                        for arm, lost in h["veto_removed_for"]:
                            listed[arm] = listed.get(arm, 0) + lost
                    ref = np.isfinite(z[f"{target}|{sset}|density|A3|r"])
                    for a in arms:
                        got = np.isfinite(z[f"{target}|{sset}|density|{a}|r"])
                        self.assertFalse((got & ~ref).any(), (sid, sset, a))
                        self.assertLessEqual(int((ref & ~got).sum()), listed.get(a, 0), (sid, sset, a))
                for a in ("A1", "A3"):
                    r, sh, rs = (z[f"{target}|E_full|density|{a}|{s}"] for s in ("r", "shared", "residual"))
                    self.assertLess(np.nanmax(np.abs(r - sh - rs)), 1e-6)       # float32 storage

    def test_frozen_gene_universe(self):
        for sid, d in DATA.items():
            genes = json.loads((C.P2 / C.GSTAR[d["spec"]["cohort"]]).read_text())["genes"]
            self.assertEqual(np.load(RUN / "sections" / sid / "genes.npz")["genes"].tolist(), genes)

    def test_stacked_total_rna_loop_equals_frozen_function(self):
        rng = np.random.default_rng(0)
        n, G = 300, 7
        c = rng.poisson(2.0, (n, G)).astype(float)
        T = c.sum(1) + rng.poisson(50, n)
        Y, P = np.log1p(c), rng.random((n, G))
        D = rng.random(n)
        q = SC.score_rows(Y, {"A3": P, "A2": np.log1p(T[:, None] - c)}, np.ones(n, bool), D, rng.uniform(.5, 1, n), T, c,
                          np.array(["a"] * G, dtype=object), True)
        ref = S.decompose_retrospective(P, Y, T, c)
        for k in SC.STATS:
            np.testing.assert_allclose(q["cov"]["total_rna"]["A3"][k], ref[k], atol=1e-12)


class Inference(unittest.TestCase):
    def test_holm_and_signflip_recomputed(self):
        for c in A.INFER:
            r = RES["confirmatory"][c]
            p = {h: S.sign_flip_p([r[h]["donors"][k] for k in sorted(r[h]["donors"])]) for h in A.HYP}
            order = sorted(p, key=p.get)
            alive = True
            for i, h in enumerate(order):
                alive = alive and p[h] <= 0.05 / (4 - i)
                self.assertAlmostEqual(p[h], r[h]["p_signflip"])
                self.assertEqual(alive, r["holm"][h]["reject"])
        self.assertEqual({c: RES["confirmatory"][c]["H1"]["n_donors"] for c in A.INFER}, {"L": 11, "B-V": 8})

    def test_donor_values_recomputed_from_section_files(self):
        for c in A.INFER:
            by = {}
            for sid, d in DATA.items():
                if d["spec"]["cohort"] != c or d["spec"]["role"] != "primary":
                    continue
                v = d["score"]["variants"]["primary"]["targets"]
                full = v["raw"]["sets"]["E_full"]
                gap = v["raw"]["sets"]["E_full_gap"]["cov"]["density"]
                h1 = (full["shuffle"]["A3"]["unrestricted"]["r_shuffle"], full["cov"]["density"]["A3"]["m_total"])
                h2 = full["cov"]["density"]["A3"]["m_total"] - v["cp10k"]["sets"]["E_full"]["cov"]["density"]["A3"]["m_total"]
                by.setdefault(d["spec"]["donor"], []).append((h1[0] - 0.5 * h1[1], h2, full["shuffle"]["A3"]["matched"]["delta_residual"],
                                                              gap["A4"]["m_residual"] - gap["A3"]["m_residual"]))
            for donor, rows in by.items():
                for h, x in zip(A.HYP, np.mean(rows, 0)):
                    self.assertAlmostEqual(x, RES["confirmatory"][c][h]["donors"][donor], places=10)

    def test_replication_logic(self):
        def conf(rej, sign):
            return {c: {"holm": {h: {"reject": rej[c]} for h in A.HYP}, **{h: {"mean": sign[c]} for h in A.HYP}} for c in A.INFER}
        yes, no = {"L": True, "B-V": True}, {"L": False, "B-V": False}
        self.assertEqual(A.replication(conf(yes, {"L": 1, "B-V": 1}))["H1"]["verdict"], "replicated")
        self.assertEqual(A.replication(conf(yes, {"L": 1, "B-V": -1}))["H1"]["verdict"], "not supported")
        self.assertEqual(A.replication(conf({"L": True, "B-V": False}, {"L": 1, "B-V": 1}))["H1"]["verdict"], "cohort-specific (L)")
        self.assertEqual(A.replication(conf(no, {"L": 1, "B-V": 1}))["H1"]["verdict"], "not supported")
        self.assertEqual(A.replication(RES["confirmatory"]), RES["replication"])

    def test_trust_holm_family_of_four(self):
        for c in A.INFER:
            t = RES["trust"][c]
            self.assertEqual(len(t["holm"]), 4)
            p = {k: v["p_signflip"] for k, v in t["contrasts"].items()}
            self.assertEqual({k: v["reject"] for k, v in S.holm(p).items()}, {k: v["reject"] for k, v in t["holm"].items()})


class Sealed(unittest.TestCase):
    def test_no_dependency_on_the_sealed_series(self):
        bad = ("GSE250" + "346", "phase2_lung_" + "sealed")
        for f in list(RUN.glob("*.py")) + list(RUN.glob("*.sh")) + list((RUN / "sections").glob("*/score.json")):
            text = f.read_text(encoding="utf-8")
            for b in bad:
                self.assertNotIn(b, text, f.name)


if __name__ == "__main__":
    unittest.main()
