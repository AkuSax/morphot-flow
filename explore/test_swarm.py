import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

from explore import data, swarm


class Funnel(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        r = Path(self.t.name)
        (r / "cards").mkdir(), (r / "results").mkdir()
        self.m = mock.patch.multiple(swarm, CARDS=r / "cards", RESULTS=r / "results", PRIVATE=r / "p", LEDGER=r / "l.jsonl")
        self.m.start()
        swarm.save({"id": "T1", "title": "t", "claim": "c", "payoff": "x", "prior": "", "probe": "p", "stage": "scouted",
                    "p": .5, "novelty": .5, "value": 5, "ktokens": 50,
                    "pass": [{"metric": "a", "op": ">=", "value": 1}]})

    def tearDown(self):
        self.m.stop(), self.t.cleanup()

    def result(self, run, **metrics):
        (swarm.RESULTS / f"{run}.json").write_text(json.dumps({"metrics": metrics}))

    def test_rule_is_applied_as_frozen(self):
        swarm.main(["freeze", "T1"])
        with self.assertRaises(SystemExit):
            swarm.main(["set", "T1", "claim=other"])
        self.result("T1", a=0.5)
        swarm.main(["record", "T1"])
        self.assertEqual(swarm.load("T1")["stage"], "killed")

    def test_editing_a_frozen_card_blocks_recording(self):
        swarm.main(["freeze", "T1"])
        c = swarm.load("T1")
        c["pass"][0]["value"] = 0
        swarm.save(c)
        self.result("T1", a=0.5)
        with self.assertRaises(SystemExit):
            swarm.main(["record", "T1"])

    def test_no_freezing_after_a_result(self):
        self.result("T1", a=2)
        with self.assertRaises(SystemExit):
            swarm.main(["freeze", "T1"])

    def test_missing_or_nan_metric_fails(self):
        c = swarm.load("T1")
        self.assertFalse(swarm.judge(c, {})[0][0])
        self.assertFalse(swarm.judge(c, {"a": float("nan")})[0][0])
        self.assertTrue(swarm.judge(c, {"a": 1})[0][0])

    def test_sham_run_never_moves_the_card(self):
        swarm.main(["freeze", "T1"])
        swarm.main(["sham", "T1"])
        run = json.loads((swarm.PRIVATE / "sham.json").read_text())[0]
        self.result(run, a=9)
        swarm.main(["record", "T1", run])
        self.assertEqual(swarm.load("T1")["stage"], "frozen")
        self.assertTrue(swarm.ledger("result")[0]["sham"])

    def test_lond_controls_false_discoveries_on_nulls(self):
        rng = np.random.default_rng(0)
        any_hit = np.mean([any(h for _, h in swarm.lond(rng.uniform(size=30))) for _ in range(2000)])
        self.assertLess(any_hit, 0.12)  # all nulls: chance of any discovery is the FDR
        self.assertAlmostEqual(swarm.lond([0.01])[0][0], 0.0608, 3)

    def test_sealed_donor_is_refused(self):
        with self.assertRaises(PermissionError):
            data.load("B01", "T1")


@unittest.skipUnless((data.DIR / "B04.feat.npz").exists(), "local arrays absent")
class Loader(unittest.TestCase):
    def test_nuclei_map_to_nearby_cells_and_sham_breaks_rna_only(self):
        d = data.load("B04", "real")
        he = np.load(data.DIR / "B04.he.npz")["xy"][np.load(data.DIR / "B04.feat.npz")["idx"]]
        self.assertLessEqual(np.hypot(*(he - d["xy"][d["idx"]]).T).max(), 5)
        with mock.patch.object(data, "_sham", return_value=True):
            s = data.load("B04", "x")
        self.assertTrue((s["Y"].sum(0) == d["Y"].sum(0)).all())
        self.assertFalse((s["Y"] == d["Y"]).all())
        self.assertTrue((s["X"] == d["X"]).all())


if __name__ == "__main__":
    unittest.main()
