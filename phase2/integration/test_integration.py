import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from phase2.integration import benchmark as bench, records


class BenchmarkTests(unittest.TestCase):
    def setUp(self):
        self.batch, self.strata = bench.fixture()
        self.splits = bench.schedule(self.strata, 42, 5)

    def test_keys_and_nested_partitions(self):
        b = self.batch
        self.assertEqual(b["genes"].tolist(), ["G2", "G1", "G3"])
        self.assertEqual(b["row_id"].tolist(), [f"{s}-{i % 8}" for i, s in enumerate(b["sample"])])
        np.testing.assert_array_equal(b["Y"], 1 + 6 * b["X"][:, :3])
        self.assertEqual(self.splits, bench.schedule(self.strata, 42, 5))
        test = set(self.splits["test"])
        val = set(self.splits["validation"])
        self.assertFalse(test & val)
        self.assertEqual(len(set(b["sample"][b["patient"] == "P14"])), 2)
        for order in self.splits["orders"]:
            previous = set()
            for k in bench.BUDGETS:
                train = set(order["training"][str(k)])
                self.assertTrue(previous <= train)
                self.assertFalse(train & (test | val))
                self.assertEqual(len(train), 12 if k == "all" else k)
                previous = train
        for k in ("1", "2", "4", "8"):
            self.assertEqual(len({o["training"][k] for o in self.splits["orders"]}), 5)

    def test_heldout_labels_do_not_reach_fit_or_prediction(self):
        b = self.batch
        train = self.splits["orders"][0]["training"]["4"]
        test = self.splits["test"]
        use = np.isin(b["patient"], train)
        query = np.isin(b["patient"], test)
        altered = dict(b, Y=b["Y"].copy())
        altered["Y"][~use] = np.nan  # poison all validation, test and unused labels
        with patch.object(bench.models, "fit_predict", wraps=bench.models.fit_predict) as fit:
            for method in bench.METHODS:
                base = bench.predict(b, train, test, method, 42)
                actual = bench.predict(altered, train, test, method, 42)
                np.testing.assert_array_equal(actual, base)
                _, x, y, q, _ = fit.call_args.args
                np.testing.assert_array_equal(x, b["X"][use])
                np.testing.assert_array_equal(y, np.log1p(b["Y"][use]))
                np.testing.assert_array_equal(q, b["X"][query])
        for invalid in ([], test):
            with self.assertRaises(ValueError):
                bench.predict(b, invalid, test, "mean", 42)

    def test_permutation_control_uses_training_labels_only(self):
        b = self.batch
        train = self.splits["orders"][0]["training"]["all"]
        with patch.object(bench.models, "fit_predict") as fit:
            bench.predict(b, train, self.splits["test"], "ridge", 42, shuffle=True)
            y = fit.call_args.args[2]
        original = np.log1p(b["Y"][np.isin(b["patient"], train)])
        self.assertFalse(np.array_equal(y, original))
        np.testing.assert_array_equal(y, np.random.default_rng(42).permutation(original))


class RecordTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.enterContext(patch.object(records, "LOCAL", Path(tmp.name).resolve()))

    def test_replay_collision_and_corruption(self):
        a = records.run_experiment("exp-a", 42, 1, bench.evaluate)
        b = records.run_experiment("exp-b", 42, 1, bench.evaluate)
        self.assertEqual(a, records.verify("exp-a"))
        self.assertEqual(len(a["metrics"]), 20)
        for key in ("artifacts", "metrics", "config_sha256", "source"):
            self.assertEqual(a[key], b[key])
        with self.assertRaises(FileExistsError):
            records.run_experiment("exp-a", 42, 1, bench.evaluate)
        self.assertEqual(a, records.verify("exp-a"))
        path = records.folder("exp-a")
        for changes in (dict(metrics=a["metrics"][:-1]), dict(version=2),
                        dict(duration_s=-1), dict(command="invalid"), dict(parameters={})):
            bad = dict(a, **changes)
            bad["record_sha256"] = records.checksum(bad)
            with self.assertRaises(ValueError):
                records.validate(bad, path)
        (path / "splits.json").write_text("{}")
        with self.assertRaises(ValueError):
            records.verify("exp-a")
        path = records.folder("exp-b")
        b["metrics"][0]["mse"] += 1
        records.save(path, b)
        with self.assertRaises(ValueError):
            records.verify("exp-b")

    def test_failed_runs_do_not_capture_exception_text(self):
        def fail(*args):
            raise RuntimeError("sensitive detail")

        with self.assertRaises(RuntimeError):
            records.run_experiment("exp-fail", 42, 1, fail)
        raw = (records.folder("exp-fail") / "manifest.json").read_text()
        self.assertNotIn("sensitive detail", raw)
        self.assertEqual(json.loads(raw)["status"], "failed")
        self.assertEqual(json.loads(raw)["error"], "RuntimeError")

    def test_nonfinite_and_bad_input(self):
        for i, value in enumerate((np.inf, -np.inf, np.nan)):
            run = f"exp-bad{i}"
            def malformed(*args):
                return {"metrics": [{"pcc": value}]}
            with self.assertRaises(ValueError):
                records.run_experiment(run, 42, 1, malformed)
            raw = (records.folder(run) / "manifest.json").read_text()
            self.assertEqual(json.loads(raw)["status"], "failed")
        for args in (("../escape", 42, 1), ("exp-a", -1, 1), ("exp-a", 42, 0)):
            with self.assertRaises(ValueError):
                records.run_experiment(*args, bench.evaluate)
