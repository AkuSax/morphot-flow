import io
import json
import sys
import tempfile
import time
import unittest
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import learning_curves as lc
import metrics as m
import models as net
import run

torch.set_num_threads(1)
rng = np.random.default_rng(41)
C = rng.poisson(4, (48, 6)).astype(float)
X = rng.normal(size=(48, 8)).astype("f")
x, c = torch.tensor(X), torch.tensor(C).float()
p = m.reference(C)
study = np.repeat(np.arange(4), 12)
donor = np.repeat(np.arange(1, 13), 4)
rows = [dict(study=str(i), donor=str(i), id=str(i)) for i in range(4)]


class Metrics(unittest.TestCase):
    def test_gain(self):
        r = C + 0.1
        self.assertEqual(m.gain(C, np.tile(p, (48, 1)), p), (0, 0))
        np.testing.assert_allclose(
            m.gain(C, r, p),
            m.gain(C, r * 10.0 ** np.linspace(-7, 5, 48)[:, None], p),
            atol=1e-14,
            rtol=0,
        )
        self.assertGreater(m.gain(C, r, p)[0], 0)
        self.assertAlmostEqual(
            m.gain(C, r, p)[1],
            np.mean([m.gain(a[None], b[None], p)[0] for a, b in zip(C, r)]),
        )

    def test_controls(self):
        y = C.copy()
        y[0] = 0
        out = m.evaluate(
            y, C + 0.1, p, [list(range(6))], X[:, :2], (C.sum(1) + 10, y.sum(1) + 10)
        )
        self.assertEqual(out["spots"], 47)
        self.assertLess(out["shuffle"][0], out["G"])
        self.assertEqual(out["constant"][0], 0)
        self.assertIn("full", out)
        with self.assertRaises(ValueError):
            m.gain(y[:1], C[:1], p)

    def test_linear(self):
        q = np.linalg.qr(X[:, :2].astype(float))[0]
        a, b = [z - q @ (q.T @ z) for z in map(m.standard, (C, X[:, :6]))]
        groups = [[0, 1], [2, 3, 4, 5]]
        out = m.identity(C, X[:, :6], groups, q)
        cross = a.T @ b
        wrong = np.mean(
            [np.mean([cross[i, j] for j in g if j != i]) for g in groups for i in g]
        )
        self.assertAlmostEqual(out["wrong"], wrong)
        self.assertAlmostEqual(out["D"], cross.trace() / 6 - wrong)

    def test_programs(self):
        a = C.copy()
        a[:, 0] = a[:, 1]
        z = m.covariance(a, a, {"A": [2, 3]}, [[0, 1]])
        self.assertEqual(z["near_identical"]["obs"]["contrast"], 0)
        self.assertAlmostEqual(z["A"]["pred"]["cov"], np.cov(a.T, bias=True)[2, 3])

    def test_components(self):
        self.assertEqual(m.aggregate([(0, 0, 1), (0, 0, 3), (0, 1, 6)])[0], 4)
        mean, prob, ci = m.inference([1] * 6)
        self.assertEqual(prob, 2 / 64)
        np.testing.assert_array_equal(ci, [1, 1])
        self.assertAlmostEqual(m.simple95(1, 2, 3), -0.9)


class Models(unittest.TestCase):
    def test_poisson(self):
        y = c.double()
        z = torch.tensor(X[:, :6]).double()
        mass = y.sum(1)
        total = (mass - mass * mass.log()).mean()
        self.assertAlmostEqual(
            float(net.count_loss(z, y, "poisson") - total),
            float(net.count_loss(z, y, "mult")),
            places=12,
        )
        self.assertAlmostEqual(
            float(net.count_loss(z, y, "equal")),
            float(-(z.log_softmax(1) * y / mass[:, None]).sum(1).mean()),
        )

    def test_gradients(self):
        for mode in ("shared", "detached", "separate"):
            model = net.Head(8, 6, mode)
            model(x)[1].sum().backward()
            self.assertEqual(model.body[0].weight.grad is None, mode != "shared")

    def test_bank(self):
        for steps in (0, 1):
            a = net.retrieve(x, c, donor, {1}, x[:2], steps, batch=4)
            torch.testing.assert_close(a, c[:4].mean(0).expand(2, -1))
        with self.assertRaises(ValueError):
            net.retrieve(x, c, donor, set(), x)

    def test_bleep_temperature(self):
        a = torch.eye(3)
        t = (a / 0.2).softmax(1)
        torch.testing.assert_close(
            net.bleep_loss(a, a, 0.2), -(t * t.log()).sum(1).mean()
        )
        self.assertEqual(net.ProjectionHead(1536)(torch.ones(2, 1536)).shape, (2, 256))

    def test_gradient_equivalence(self):
        z = torch.randn_like(c, dtype=torch.double, requires_grad=True)
        grads = [
            torch.autograd.grad(net.count_loss(z, c.double(), kind), z)[0]
            for kind in ("poisson", "mult")
        ]
        torch.testing.assert_close(*grads)


class Curves(unittest.TestCase):
    def test_ledger(self):
        rr = lc.ledger()
        self.assertEqual(len(rr), 389)
        self.assertEqual(len(set(r["study"] for r in rr)), 31)
        self.assertTrue(all(r["donor"] is None for r in rr if not r["patient"]))

    def test_folds(self):
        rr = rows + [
            dict(study="4", donor="4"),
            dict(study="0", donor="1"),
            dict(study="1", donor=None),
        ]
        for a, b in lc.folds(rr, 3):
            for key in ("study", "donor"):
                self.assertFalse({rr[i][key] for i in a} & {rr[i][key] for i in b})

    def test_mask(self):
        labels, mask, total = lc.coverage(C, study, 2)
        changed = C.copy()
        changed[~mask] += 10000
        for a, b in zip((labels, mask, total), lc.coverage(changed, study, 2)):
            np.testing.assert_array_equal(a, b)
        np.testing.assert_array_equal(total, labels.sum(1))
        np.testing.assert_array_equal(mask.sum(0), np.full(6, 24))

        def train(y):
            return net.fit(
                x, torch.tensor(y).float(), x[:2], "mult", 2, visible=torch.tensor(mask)
            )

        torch.testing.assert_close(train(C), train(changed))

    def test_experiments(self):
        start = time.perf_counter()
        nested = list(lc.draws(study, donor, [4, 8, 12], 3))
        for a, b in zip(nested[::3], nested[1::3]):
            self.assertTrue(set(a[2]) <= set(b[2]))
        for _, size, idx in lc.draws(study, donor, [2, 3, 4], 3, 6):
            self.assertEqual(
                (len(set(study[idx])), len(set(donor[idx])), len(idx)), (size, 6, 18)
            )
        lc.coverage(C, study, 3)
        bags = [(x[i : i + 4], c[i : i + 4]) for i in range(20, 36, 4)]
        audit = {}
        out = lc.gate(
            x[:20],
            c[:20],
            bags,
            ["A", "A", "B", "B"],
            x[36:],
            4,
            base_group=([0], [1]),
            bag_group=([1] * 4, [2, 3, 4, 5]),
            query_group=([2], [6]),
            audit=audit,
        )
        self.assertEqual(audit, {2: 3, 3: 2, 4: 5, 5: 4})
        self.assertEqual(set(out), {"true", "base", "spatial", "shuffled"})
        for z in out.values():
            torch.testing.assert_close(z.sum(1), torch.ones(12))
        elapsed = time.perf_counter() - start
        print("Curve and gate seconds", round(elapsed, 4))
        self.assertLess(elapsed, 2)

    def test_gate(self):
        torch.testing.assert_close(lc.bulk(c), c.sum(0) / c.sum())
        results = {
            s: [
                dict(
                    seed=i,
                    G=[0, 0.02, 0.01, 0.03],
                    panel=[0, 0.005, 0.001, 0.02],
                    program_ok=True,
                )
                for i in range(3)
            ]
            for s in ("A", "B")
        }

        def passes():
            return lc.passes_gate(results, 0.01, organs=("A", "B"))

        self.assertTrue(passes())
        for key, value in [
            ("seed", 1),
            ("G", [0, 0.001, 0.01, 0.03]),
            ("panel", [0, 0.004, 0.001, 0.02]),
            ("program_ok", False),
        ]:
            row = results["B"][0]
            old = row[key]
            row[key] = value
            self.assertFalse(passes())
            row[key] = old
        del results["A"]
        self.assertFalse(passes())

    def test_addition(self):
        exposure = {}

        def call(chem):
            return lc.addition(
                x,
                c,
                x[36:],
                np.arange(12),
                np.arange(12, 24),
                np.arange(24, 36),
                1,
                studies=study,
                donors=donor,
                chemistry=chem,
                tissue=np.repeat(["A", "A", "B", "A"], 12),
                query_group=([3], [10]),
                exposure=exposure,
            )

        out = call(["FF"] * 48)
        self.assertEqual(exposure["same"], exposure["other"])
        with self.assertRaises(ValueError):
            call(["FF"] * 24 + ["FFPE"] * 24)
        self.assertEqual(len(out), 6)
        self.assertAlmostEqual(lc.interaction(0.1, 0.2, 0.3, 0.6), 0.2)


class Cache(unittest.TestCase):
    def test_schema(self):
        import anndata
        from scipy.sparse import csr_matrix

        def npz(**kw):
            buf = io.BytesIO()
            np.savez(buf, **kw)
            return buf.getvalue()

        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as tmp:
            path = Path(tmp) / "A.h5ad"
            a = anndata.AnnData(csr_matrix(C[:2]))
            a.write_h5ad(path)
            files = {
                "A.h5ad": path.read_bytes(),
                "meta.json": json.dumps(
                    dict(id="A", is_integer_counts=True, n_aligned=2)
                ),
                "features.npz": npz(uni2h=np.ones((2, 1536))),
                "units.npz": npz(
                    st_row_idx=[1, 0],
                    barcodes=["1", "0"],
                    tissue_fraction=[1, 1],
                    macenko_h_od=[1, 2],
                    T_b=C[:2].sum(1)[::-1],
                ),
            }
            meta = dict(id="A", is_integer_counts=True, n_aligned=2, n_patches_raw=2)
            files["meta.json"] = json.dumps(meta)
            row = dict(
                id="A",
                n=2,
                metadata_sha256=run.lock.digest(meta),
                gene_order=run.hashlib.sha256(
                    "\n".join(a.var_names).encode()
                ).hexdigest(),
            )
            cfg = dict(sections=["A"], panel=["1", "0"])
            files["features.npz"] = npz(uni2h=np.ones((2, 1536), "f2"))

            def units(idx, bc):
                return npz(
                    st_row_idx=idx,
                    patch_row_idx=[0, 1],
                    barcodes=bc,
                    tissue_fraction=[1, 1],
                    macenko_h_od=[1, 2],
                    T_b=C[:2].sum(1)[::-1],
                )

            files["units.npz"] = units([1, 0], ["1", "0"])
            _, y, _ = run.read_section(files.get, row, cfg)
            np.testing.assert_array_equal(y, C[:2][::-1, [1, 0]])
            with self.assertRaises(ValueError):
                run.read_section(files.get, row, dict(cfg, panel=["missing"]))
            for idx, bc in [
                ([-1, 0], ["1", "0"]),
                ([1, 0], ["1", "1"]),
                ([1, 2], ["1", "0"]),
            ]:
                files["units.npz"] = units(idx, bc)
                with self.assertRaises(ValueError):
                    run.read_section(files.get, row, cfg)
            files["units.npz"] = units([1, 0], ["1", "0"])
            files["features.npz"] = npz(uni2h=np.full((2, 1536), np.inf, "f2"))
            with self.assertRaises(ValueError):
                run.read_section(files.get, row, cfg)


class Paired(unittest.TestCase):
    def test_fixed_queries(self):
        for design, sizes in (
            ("studies", [2, 3]),
            ("donors", [4, 8]),
            ("coverage", [2, 4]),
        ):
            results = list(
                lc.experiment(
                    x,
                    c,
                    study,
                    donor,
                    torch.tensor(-X[:8]),
                    C[:8, ::-1],
                    np.ones(6) / 6,
                    design,
                    sizes,
                    3,
                    2,
                    1,
                    6,
                    query_studies=[9],
                    query_donors=[99],
                )
            )
            self.assertEqual(len(results), 2)
            self.assertTrue(np.isfinite([r["G"] for r in results]).all())
            if design == "studies":
                self.assertEqual(results[0]["spots"], [18] * 6)
            if design == "coverage":
                self.assertEqual(results[0]["studies"], [2] * 6)


class Integration(unittest.TestCase):
    def test_lock(self):
        cfg = run.lock.load()
        self.assertEqual(cfg, run.lock.build())
        self.assertEqual(len(cfg["arms"]), 34)
        for change in (
            dict(pairs=[[0, 1], [1, 0]]),
            dict(programs={"a": [-1, 3]}),
            dict(programs={"b": [2]}),
            dict(simple={"kind": "xx"}),
        ):
            with self.assertRaises(ValueError):
                run.lock.validate(dict(cfg, **change))
        with self.assertRaises(ValueError):
            list(lc.folds(rows[:3], 3))
        with self.assertRaises(ValueError):
            net.ridge_cv(x, c, x, torch.zeros(len(x)), torch.tensor(study), "raw")
        for fold, tr, val, inner in run.splits(cfg):

            def ids(idx):
                return {cfg["rows"][i]["component_id"] for i in idx}

            self.assertFalse(ids(tr) & ids(val))
            self.assertTrue(
                all(cfg["rows"][i]["fold"] not in cfg["holdout"] for i in tr)
            )
            for a, b in inner:
                self.assertFalse(ids(a) & ids(b))
                self.assertEqual(ids(tr), ids(a) | ids(b))
                self.assertGreaterEqual(len(ids(a)), 2)

    def test_pilot(self):
        from unittest.mock import patch

        cfg, data = run.synthetic()
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            records = list(run.run(cfg, root, data))
            self.assertEqual(len(records), 34 * 6 * 2)
            json.dumps(records, allow_nan=False)
            scores = {(r["section"], r["seed"], r["arm"]): r["scores"] for r in records}
            for sid, seed, arm in scores:
                s = scores[sid, seed, arm]
                self.assertAlmostEqual(s["constant"][0], 0)
                if arm == "normalized":
                    self.assertAlmostEqual(
                        s["G_T1"], scores[sid, seed, "raw"]["G_T1"], places=6
                    )
                if arm == "tissue":
                    self.assertAlmostEqual(s["delta_G_spatial"], 0)
                if arm == "separable":
                    self.assertAlmostEqual(s["G_T1"], 0, places=6)
            with patch.object(run, "predict", side_effect=AssertionError):
                self.assertEqual(records, list(run.run(cfg, root, data)))
            selected = run.select_winners(cfg, records)
            for key in ("rule_A", "rule_B"):
                self.assertEqual(cfg["arms"][selected[key]], "candidate")
            with self.assertRaises(ValueError):
                run.select_winners(cfg, records[:-1])
            path = root / "done/0_raw.json"
            obj = json.loads(path.read_text())
            obj["records"].pop()
            run.atomic(path, obj)
            with self.assertRaises(ValueError):
                list(run.run(cfg, root, data))

    def test_winner_safeguards(self):
        cfg, _ = run.synthetic()
        records = []
        for row in cfg["rows"]:
            for arm, role in cfg["arms"].items():
                for seed in cfg["seeds"]:
                    # Controls and transductive arms beat every candidate on both metrics.
                    raw = 1 if role != "candidate" else 0.5 if arm == "raw" else 0
                    gain = (
                        1
                        if role != "candidate"
                        else 0.1
                        if arm in ("cp", "mult")
                        else 0
                    )
                    z = dict(pred=dict(cov=0, contrast=0), obs=dict(cov=0, contrast=0))
                    scores = dict(
                        raw_r=raw,
                        G=gain,
                        panel=gain,
                        programs={"A": z, "near_identical": z},
                    )
                    records.append(
                        dict(
                            arm=arm,
                            seed=seed,
                            section=row["id"],
                            donor=row["donor"],
                            fold=row["fold"],
                            component_id=row["component_id"],
                            scores=scores,
                        )
                    )
        out = run.select_winners(cfg, records)
        self.assertEqual((out["rule_A"], out["rule_B"]), ("raw", "cp"))
        self.assertFalse(out["advance"])  # Two test components cannot confirm the gain.
        for r in records:
            if r["fold"] in cfg["holdout"]:
                r["scores"]["G"] = -1
        self.assertEqual(run.select_winners(cfg, records)["rule_B"], "cp")
        for r in records:
            if r["arm"] == "cp":
                r["scores"]["programs"]["A"]["pred"]["cov"] = 2
        self.assertEqual(run.select_winners(cfg, records)["rule_B"], "mult")

    def test_temperature_mass_and_weight(self):
        a = m.positive(C + 0.1)
        np.testing.assert_allclose(m.temper(a, 0.25).sum(1), a.sum(1))
        grid = [0.0, 1.0]
        oof = [(0, C, a, p)] * 8 + [(1, C, a[:, ::-1], p), (2, C, a[:, ::-1], p)]
        _, curve = m.fit_oof_temperature(oof, grid)
        self.assertAlmostEqual(
            curve[1], (m.gain(C, a, p)[0] + 2 * m.gain(C, a[:, ::-1], p)[0]) / 3
        )
        self.assertEqual(
            m.fit_oof_temperature([(k, C, np.ones_like(a), p) for k in range(3)], grid)[
                0
            ],
            0,
        )

    def test_outer_counts(self):
        cfg, data = run.synthetic()
        split = next(run.splits(cfg))

        def fit():
            return run.arm_records(cfg, data, split, "ridge_raw_0.5", "cpu", {})

        panel = cfg["panel"].copy()
        a = fit()
        for i in split[2]:
            data[i][1][:] *= 2
            data[i][2][:, 2] *= 2
        b = fit()
        self.assertEqual(panel, cfg["panel"])
        self.assertEqual(a["audit"], b["audit"])
        self.assertEqual(a["curve"], b["curve"])
        self.assertEqual(a["records"][0]["T"], b["records"][0]["T"])

    def test_largest_fold_memory_budget(self):
        cfg = run.lock.load()

        def n(ids):
            return sum(cfg["rows"][i]["n"] for i in ids)

        _, tr, val, _ = max(run.splits(cfg), key=lambda s: n(s[1]) + n(s[2]))
        # Meta tensors execute the full ridge shape path without allocating GPU storage.
        d, g = 1536, len(cfg["panel"])
        a, b, q = [
            torch.empty(shape, device="meta")
            for shape in ((n(tr), d), (n(tr), g), (n(val), d))
        ]
        self.assertEqual(net.ridge(a, b, q, 100.0).shape, (n(val), g))
        feature = (a.numel() + q.numel()) * 4
        bank = a.numel() * 4
        scratch = (8 * d * d + 8 * net.CHUNK * d + 4 * 256 * 32768) * 4
        self.assertLess(feature + bank + scratch + 12 * 2**30, 40 * 2**30)
        self.assertLess(n(range(389)) * (d * 2 + g * 4 + 12) + 16 * 2**30, 85 * 2**30)
        from unittest.mock import patch

        with patch.object(net, "CHUNK", 5):
            actual = net.ridge(x, c, x, 1.0)
        torch.testing.assert_close(actual, net.ridge(x, c, x, 1.0))
        z = torch.randn(32780, 8)
        y = torch.rand(32780, 6)
        idx = (
            (torch.nn.functional.normalize(x) @ torch.nn.functional.normalize(z).T)
            .topk(10)
            .indices
        )
        torch.testing.assert_close(
            net.retrieve(z, y, [1] * len(z), {1}, x), y[idx].mean(1)
        )

    def test_locked_curve_sizes(self):
        cfg = run.lock.load()
        spec = cfg["curves"]
        for f, tr, _, _ in run.splits(cfg):
            if f in cfg["holdout"]:
                continue
            ids = np.repeat(tr, [min(64, cfg["rows"][i]["n"]) for i in tr])
            groups, donors = [
                [cfg["rows"][i][k] for i in ids] for k in ("component_id", "donor")
            ]
            for design in ("studies", "donors"):
                fixed = spec["fixed_donors"] if design == "studies" else None
                self.assertEqual(
                    len(list(lc.draws(groups, donors, spec[design], 64, fixed))), 20
                )
            for n in spec["coverage"]:
                lc.coverage(np.ones((len(ids), len(cfg["panel"]))), groups, n)

    def test_detached_launch(self):
        from unittest.mock import Mock, patch

        import launch_phase3_vm as launcher

        self.assertIn("systemd-run", launcher.startup())
        script = (run.lock.HERE / "vm_phase3_startup.sh").read_text()
        self.assertIn("setsid nohup", script)
        self.assertIn("</dev/null &", script)
        with (
            patch.object(launcher.time, "sleep"),
            patch.object(launcher.subprocess, "run") as call,
        ):
            call.return_value = Mock(stdout="123 TERMINATED", returncode=0)
            launcher.cleanup_when_stopped("gcloud", "zone", "123")
            self.assertIn("delete", call.call_args.args[0])
            call.reset_mock()
            with self.assertRaises(RuntimeError):
                launcher.cleanup_when_stopped("gcloud", "zone", "456")
            self.assertEqual(call.call_count, 1)

    def test_amendment(self):
        root = run.lock.ROOT / "partition_f"
        doc = run.lock.read(root / "eligibility_amendment.json")
        self.assertEqual(
            doc["source_sha256"],
            run.hashlib.sha256(
                (root / "gates_f_results.json").read_bytes()
            ).hexdigest(),
        )
        f1, f2 = [doc["cohorts"][k]["sections"] for k in ("F1", "F2")]
        primary = [a for a in f1.values() if a["status"] == "eligible"]
        self.assertEqual(len(primary), 10)
        self.assertEqual(
            {a["slide"] for a in primary}, set("HD2 HD3 HD4 HD6 HD7 HD8".split())
        )
        self.assertEqual(
            {k for k, a in f2.items() if a["status"] == "excluded"},
            {"GSM8283916", "GSM8283918"},
        )
        self.assertEqual(
            {k for k, a in f2.items() if a["status"] == "quarantine"},
            {"GSM8283912", "GSM8283917", "GSM8283919"},
        )

    def test_curve_guards(self):
        for query in (([1], [99]), ([9], [2])):
            with self.assertRaises(ValueError):
                lc.disjoint((study, donor), query)
        _, mask, _ = lc.coverage(C, np.repeat([1, 2, 3], 16), 1)
        self.assertFalse(lc.co_observation(mask)["identifiable"])
        with self.assertRaises(ValueError):
            lc.gate(
                x,
                c,
                [(x, c)] * 2,
                ["a"] * 2,
                x,
                2,
                base_group=([1], [1]),
                bag_group=([2, 2], [2, 2]),
                query_group=([3], [4]),
                audit={},
            )

    def test_oof_temperature_flat_tie_and_guards(self):
        # Constant-across-genes non-unit rates (like tissue/hematoxylin/total controls) must pick lowest T=0.0.
        local_rng = np.random.default_rng(123)
        for trial in range(20):
            oof = []
            for comp in ("A", "B", "C"):
                counts = local_rng.poisson(3.0, (32, 12)).astype(float)
                scales = local_rng.uniform(0.05, 50.0, (32, 1))
                rates = np.repeat(scales, 12, axis=1)
                oof.append((comp, counts, rates, m.reference(counts)))
            t, _ = m.fit_oof_temperature(oof, run.lock.GRID)
            self.assertEqual(t, 0.0, f"Flat tie broken wrongly on trial {trial}: {t}")

        # Every bad input must still raise ValueError (matching gain()'s validation guards).
        good_c = C[:12].copy()
        good_r = C[:12].copy() + 0.5
        good_p = m.reference(good_c)

        def make_oof(bc, br, bp):
            return [("A", bc, br, bp), ("B", good_c, good_r, good_p), ("C", good_c, good_r, good_p)]

        bad_r_nan = good_r.copy(); bad_r_nan[0, 0] = np.nan
        bad_r_neg = good_r.copy(); bad_r_neg[0, 0] = -1.0
        bad_c_neg = good_c.copy(); bad_c_neg[0, 0] = -1.0
        bad_c_nan = good_c.copy(); bad_c_nan[0, 0] = np.nan
        bad_c_inf = good_c.copy(); bad_c_inf[0, 0] = np.inf
        bad_c_zero_row = good_c.copy(); bad_c_zero_row[0] = 0.0
        bad_r_zero_row_nan = good_r.copy(); bad_r_zero_row_nan[0, 0] = np.nan
        bad_p_zero = good_p.copy(); bad_p_zero[0] = 0.0
        bad_p_sum = good_p.copy() * 2.0
        for case in (
            (good_c, bad_r_nan, good_p),
            (good_c, bad_r_neg, good_p),
            (bad_c_neg, good_r, good_p),
            (bad_c_nan, good_r, good_p),
            (bad_c_inf, good_r, good_p),
            (bad_c_zero_row, bad_r_zero_row_nan, good_p),
            (good_c, good_r[:, :1], good_p),
            (good_c, good_r, bad_p_zero),
            (good_c, good_r, bad_p_sum),
        ):
            with self.assertRaises(ValueError):
                m.fit_oof_temperature(make_oof(*case), run.lock.GRID)


def larger(genes=24, steps=3, seed=9):
    """Synthetic folds with zero-count rows, FP16 features and uneven sections."""
    cfg, _ = run.synthetic()
    cfg.pop("sha256")
    cfg.update(panel=[f"g{i}" for i in range(genes)], steps=steps)
    r, data = np.random.default_rng(seed), []
    for i, row in enumerate(cfg["rows"]):
        n = 30 + 7 * i
        c = r.poisson(r.gamma(1, 2, (1, genes)), (n, genes)).astype("f")
        c[r.choice(n, i % 3, replace=False)] = 0
        units = np.column_stack((r.random((n, 2)), c.sum(1) + 10)).astype("f")
        data.append((r.normal(size=(n, 8)).astype("f2"), c, units))
        row["n"] = n
    return dict(cfg, sha256=run.lock.digest(cfg)), data


def reference_arm(cfg, data, split, name):
    """The straightforward pipeline: every arm and seed copies, fits and scores in NumPy."""
    fold, train, val, inner = split
    rows = cfg["rows"]

    def predict(tr, held, seed, final):
        x, c, a, sections = run.join(data, tr, "cpu", True)
        q = torch.cat([torch.from_numpy(data[i][0]).float() for i in held])
        aux = torch.cat([torch.from_numpy(data[i][2][:, :2]) for i in held])
        labels = sorted({rows[i]["component_id"] for i in tr})
        comp = np.array([labels.index(rows[i]["component_id"]) for i in sections])
        audit = dict(
            train=labels,
            held=sorted({rows[i]["component_id"] for i in held}),
            p_ref=m.reference(c.numpy()).tolist(),
            inner=[],
            penalty=None,
            seed=seed,
        )
        share = None
        if final:
            share = net.ridge(x, c.sum(1, True) / a[:, 2:3], q, 100.0)
            share = share.clamp(0.0001, 1).numpy()[:, 0]
            audit["share_penalty"] = 100
        steps = cfg["steps"]
        if cfg["arms"][name] == "control":
            r = net.controls(x, c, q, aux[:, 0], aux[:, 1])[name]
            audit["penalty"] = 100 if name in ("total", "separable") else None
        elif name.startswith("ridge_"):
            _, kind, eps = name.split("_")
            ids = torch.as_tensor(comp), torch.as_tensor(sections)
            _, r, audit["penalty"] = net.ridge_cv(
                x, c, q, *ids, kind, float(eps), cfg["ridge_grid"], audit["inner"]
            )
        elif name in ("cosine", "bleep"):
            n = steps if name == "bleep" else 0
            r = net.retrieve(x, c, comp, set(comp.tolist()), q, n, seed=seed)
        elif name.startswith("challenge_"):
            _, orth, contrast = name.split("_")
            pathway = torch.zeros(c.shape[1], c.shape[1], dtype=torch.bool)
            for g in cfg["programs"].values():
                for i in g:
                    pathway[i, g] = True
            contrast = None if contrast == "None" else contrast
            r = net.fit(x, c, q, "mult", steps, seed, "separate", contrast, orth == "True", pathway)
        elif name in ("shared", "separate", "detached"):
            r = net.fit(x, c, q, "mult", steps, seed, name)
        elif name in run.RAW_ARMS[1:]:
            r = net.fit(x, c, q, "raw", steps, seed)
            if name == "normalized":
                r = torch.nn.functional.normalize(r.clamp_min(m.FLOOR), p=1)
            else:
                mean = c.log1p().mean(0) if name == "source_subtracted" else None
                r = net.posthoc(r, mean)[1]
        else:
            r = net.fit(x, c, q, name, steps, seed)
        r = r.numpy().astype(float)
        r = r if name == "normalized" else m.positive(r)
        audit["prediction_sha256"] = run.hashlib.sha256(r.tobytes()).hexdigest()
        return r, m.reference(c.numpy()), share, audit

    audit, oof, records = [], [], []
    for tr, held in inner:
        for seed in cfg["seeds"]:
            r, ref, _, info = predict(tr, held, seed, False)
            audit.append(info)
            for i, sl in run.slices(data, held):
                oof.append((rows[i]["component_id"], data[i][1], r[sl], ref))
    t, curve = m.fit_oof_temperature(oof, cfg["grid"])
    for seed in cfg["seeds"]:
        r, ref, share, info = predict(train, val, seed, True)
        audit.append(info)
        for i, sl in run.slices(data, val):
            _, c, units = data[i]
            row = rows[i]
            records.append(
                dict(
                    arm=name,
                    fold=fold,
                    seed=seed,
                    section=row["id"],
                    component_id=row["component_id"],
                    donor=row["donor"],
                    T=t,
                    scores=m.section_scores(c, r[sl], ref, units, share[sl], cfg, seed, t),
                )
            )
    return dict(records=records, audit=audit, curve=curve)


def plain(obj):
    return json.loads(json.dumps(obj, allow_nan=False))


class Optimized(unittest.TestCase):
    def close(self, a, b, tol=1e-12, path=()):
        """Same schema, same strings and integers, floats within tol."""
        self.assertIs(type(a), type(b), path)
        if isinstance(a, dict):
            self.assertEqual(a.keys(), b.keys(), path)
            for k in a:
                self.close(a[k], b[k], tol, (*path, k))
        elif isinstance(a, list):
            self.assertEqual(len(a), len(b), path)
            for i, (u, v) in enumerate(zip(a, b)):
                self.close(u, v, tol, (*path, i))
        elif isinstance(a, float):
            self.assertLessEqual(abs(a - b), tol, path)
        else:
            self.assertEqual(a, b, path)

    def test_arms_match_reference(self):
        from unittest.mock import patch

        cfg, data = larger()
        split = list(run.splits(cfg))[1]
        groups = {run.siblings(cfg, a)[0]: run.siblings(cfg, a) for a in cfg["arms"]}
        self.assertEqual(sorted(sum(groups.values(), [])), sorted(cfg["arms"]))
        cache, torch_cache = {}, {}
        for names in groups.values():
            got = run.group_records(cfg, data, split, names, "cpu", cache)
            with patch.object(run, "use_torch_scoring", return_value=True):
                scored = run.group_records(cfg, data, split, names, "cpu", torch_cache)
            for name in names:
                want = plain(reference_arm(cfg, data, split, name))
                self.assertEqual(plain(got[name]), want, name)
                self.close(plain(scored[name]), want, path=(name,))

    def test_scorer_parity(self):
        cfg, data = larger(40)
        c = np.concatenate([d[1] for d in data[:3]] )
        units = np.concatenate([d[2] for d in data[:3]])
        self.assertTrue((c.sum(1) == 0).any())
        self.assertLessEqual(run.scoring_parity(cfg, data, range(6), "cpu", [0, 1, 2]), 1e-12)
        r = np.random.default_rng(3)
        ref, share = m.reference(c), r.uniform(0.1, 1, len(c)).astype("f")
        scorer = m.Scorer(ref, cfg, "cpu")
        noise = r.gamma(2, 1, c.shape)
        rates = {
            "separable": np.tile(ref, (len(c), 1)) * r.uniform(1, 9, (len(c), 1)),
            "floored": np.where(noise < 1, m.FLOOR, noise),
            "normalized": m.fractions(np.maximum(noise - 1, m.FLOOR)),
            "wide": np.exp(r.uniform(-7, 88, c.shape)),
            # exp underflows to zero or a subnormal value for these.
            "underflow": np.exp(r.uniform(-340, 340, c.shape)),
            "subnormal": np.exp(r.choice([-186.2, 0, 186.2], c.shape)),
        }
        args = [torch.as_tensor(a) for a in (c, np.log1p(c))]
        for name, a in rates.items():
            a_t = torch.as_tensor(a)
            want = m._oof_section_curve(("A", c, a, ref), cfg["grid"])
            self.close(plain(scorer.curve("A", args[0], a_t)), plain(want), path=(name,))
            for t in (0.0, 0.75, 2.0):
                got = scorer.section_scores(*args, a_t, units, share, [0, 5], t)
                want = [
                    m.section_scores(c, a, ref, units, share, cfg, s, t) for s in (0, 5)
                ]
                self.close(plain(got), plain(want), path=(name, t))
                if t:
                    self.assertNotEqual(got[0]["shuffle"], got[1]["shuffle"])

    def test_scorer_ties_and_guards(self):
        cfg, _ = larger(12)
        r = np.random.default_rng(123)
        for _ in range(20):
            curves = []
            for k in "ABC":
                c = r.poisson(3.0, (32, 12)).astype("f")
                flat = np.repeat(r.uniform(0.05, 50.0, (32, 1)), 12, axis=1)
                scorer = m.Scorer(m.reference(c), cfg, "cpu")
                curves.append(scorer.curve(k, torch.as_tensor(c), torch.as_tensor(flat)))
            self.assertEqual(m.select_temperature(curves, cfg["grid"])[0], 0.0)
        self.assertEqual(m.pick_temperature([1, 1 + 9e-13, 0], [0.0, 1.0, 2.0]), 0.0)
        self.assertEqual(m.pick_temperature([1, 1 + 2e-12, 0], [0.0, 1.0, 2.0]), 1.0)

        good = c.astype(float), c.astype(float) + 0.5, m.reference(c)
        units, share = np.full((32, 3), 1e4, "f"), np.ones(32, "f")
        units[:, 0] = r.random(32)

        def score(c, a, ref):
            scorer = m.Scorer(ref, cfg, "cpu")
            c_t, a_t = torch.as_tensor(c), torch.as_tensor(a)
            yield lambda: scorer.curve("A", c_t, a_t)
            yield lambda: scorer.section_scores(
                c_t, c_t.log1p(), a_t, units, share, [0], 1.0
            )

        for call in score(*good):
            call()
        cases = [(0, 0, v) for v in (np.nan, np.inf, -1.0)]
        cases += [(1, 0, v) for v in (np.nan, np.inf, -1.0)] + [(2, 0, 0.0), (2, 0, 5.0)]
        for which, at, value in cases:
            bad = [a.copy() for a in good]
            bad[which].flat[at] = value
            for k, call in enumerate(score(*bad)):
                if k == 1 and which == 0 and np.isnan(value):
                    continue  # section_scores drops a row with a NaN total on both paths.
                with self.subTest(which=which, value=value), self.assertRaises(ValueError):
                    call()
        for bad in (
            (np.zeros_like(good[0]), *good[1:]),
            (good[0], good[1][:, :1], good[2]),
            (good[0], good[1], good[2] * 2),
        ):
            with self.assertRaises(ValueError):
                next(score(*bad))()
        # Invalid full-assay totals are an error on both paths.
        with self.assertRaises(ValueError):
            m.Scorer(good[2], cfg, "cpu").section_scores(
                torch.as_tensor(good[0]), torch.as_tensor(np.log1p(good[0])),
                torch.as_tensor(good[1]), units * 0, share, [0], 1.0,
            )  # fmt: skip

    def test_fold_tensors(self):
        cfg, data = larger()
        for _, train, val, inner in list(run.splits(cfg))[:2]:
            fold = run.FoldTensors(data, train, val, "cpu")
            for tr, held in [*inner, (train, val)]:
                view = fold.view(cfg, tr, held)
                x_, c_, a_, sections = run.join(data, tr, "cpu", True)
                for got, want in zip((view.x, view.c, view.a), (x_, c_, a_)):
                    self.assertTrue(torch.equal(got, want))
                np.testing.assert_array_equal(view.sections, sections)
                np.testing.assert_array_equal(view.ref, m.reference(c_.numpy()))
                q, _, a_, _ = run.join(data, held, "cpu", False)
                self.assertTrue(torch.equal(view.q, q))
                self.assertTrue(torch.equal(view.aux, a_[:, :2]))
            # The outer source is a view, not a second copy.
            self.assertEqual(view.x.data_ptr(), fold.arrays[0].data_ptr())
            with self.assertRaises(ValueError):
                fold.view(cfg, train[:1], train[1:2])

    def test_in_place_model_math(self):
        y = torch.tensor(C).float()
        keep = y.clone()
        ref, phi = net.stats(y)
        mu = y.sum(1, True) * ref
        raw = ((y - mu).square() - mu).sum(0) / mu.square().sum(0).clamp_min(1)
        raw = raw.clamp_min(0)
        self.assertTrue(torch.equal(phi, (0.8 * raw + 0.2 * raw.mean()).clamp_min(1e-5)))
        sd = (mu + phi * mu.square()).clamp_min(1e-6).sqrt()
        z = (y + 0.5).log()
        want = dict(
            pearson=(y - mu) / sd,
            clr=z - z.mean(1, True),
            cp=(1e4 * y / y.sum(1, True).clamp_min(1)).log1p(),
        )
        for kind, value in want.items():
            got = net.target(y, kind, None, (ref, phi))
            self.assertTrue(torch.equal(got, value), kind)
        r = y + 0.1
        log = r.log1p()
        common = (log - log.mean(0)).mean(1, True)
        shares, rates = net.posthoc(r)
        self.assertTrue(torch.equal(shares, torch.nn.functional.normalize(r, p=1)))
        self.assertTrue(
            torch.equal(rates, (log - common).clamp(max=20).expm1().clamp_min(0.001))
        )
        # Inputs stay untouched.
        self.assertTrue(torch.equal(y, keep) and torch.equal(r, keep + 0.1))

    def test_shared_fits(self):
        from unittest.mock import patch

        cfg, data = larger(steps=1)
        splits = {sp[0]: sp for sp in run.splits(cfg)}
        with tempfile.TemporaryDirectory() as d:
            root, calls = Path(d), []
            real = {k: getattr(net, k) for k in ("fit", "ridge_cv", "retrieve", "controls")}

            def spy(key):
                def call(*a, **k):
                    calls.append((key, k.get("kind", a[3:4]) if key == "fit" else None))
                    return real[key](*a, **k)

                return call

            def patched():
                return patch.multiple(net, **{k: spy(k) for k in real})

            with patched():
                full = list(run.run(cfg, root, data, folds=[0]))
            seeds, n = len(cfg["seeds"]), 4  # Three inner splits and one outer split.
            self.assertEqual(calls.count(("fit", ("raw",))), n * seeds)
            self.assertEqual(calls.count(("ridge_cv", None)), 7 * n)
            self.assertEqual(calls.count(("controls", None)), n)
            self.assertEqual(calls.count(("retrieve", None)), n + n * seeds)

            # Resume when raw is on disk but arms derived from it are not.
            done = root / "done"
            saved = {k: (done / f"0_{k}.json").read_bytes() for k in run.RAW_ARMS}
            for k in ("normalized", "source_subtracted"):
                (done / f"0_{k}.json").unlink()
            calls.clear()
            with patched():
                again = list(run.run(cfg, root, data, folds=[0]))
            self.assertEqual(calls, [("fit", ("raw",))] * n * seeds)
            self.assertEqual(again, full)
            for k, blob in saved.items():
                self.assertEqual((done / f"0_{k}.json").read_bytes(), blob)

            # Holdout folds share all calibration fits, and the result equals a fresh run.
            self.assertEqual(splits[4][1:2] + splits[4][3:], splits[5][1:2] + splits[5][3:])
            list(run.run(cfg, root, data, folds=[4]))
            calls.clear()
            with patched():
                reused = list(run.run(cfg, root, data, folds=[5]))
            self.assertEqual(calls.count(("fit", ("raw",))), seeds)
            self.assertEqual(calls.count(("ridge_cv", None)), 7)
            fresh = root / "fresh"
            self.assertEqual(reused, list(run.run(cfg, fresh, data, folds=[5])))
            for path in (fresh / "done").glob("*.json"):
                self.assertEqual(path.read_bytes(), (done / path.name).read_bytes())

            # A damaged donor checkpoint must not calibrate another fold.
            path = done / "4_mult.json"
            obj = json.loads(path.read_text())
            obj["curve"][0] += 1
            run.atomic(path, obj)
            (done / "5_mult.json").unlink()
            with self.assertRaises(ValueError):
                list(run.run(cfg, root, data, folds=[5]))

    def test_fold_shards_and_select(self):
        import contextlib
        from unittest.mock import patch

        def main(*args):
            text = io.StringIO()
            argv = ["run.py", "--out", str(root), *args]
            with patch.object(sys, "argv", argv), contextlib.redirect_stdout(text):
                run.main()
            return text.getvalue()

        cfg, data = run.synthetic()
        cfg.pop("inputs", None)
        locked = patch.object(run.lock, "load", lambda: dict(cfg))
        cached = patch.object(run, "download", lambda c: (data, {"a": "b"}))
        with tempfile.TemporaryDirectory() as d, locked, cached:
            root = Path(d) / "shards"
            text = main("--mode", "shootout", "--device", "cpu", "--folds", "1,0")
            summary = json.loads(text.splitlines()[-1])
            self.assertTrue(summary["shard_done"])
            self.assertEqual((summary["folds"], summary["checkpoints"]), ([0, 1], 68))
            self.assertEqual(len(list((root / "done").glob("*.json"))), 68)
            self.assertFalse((root / "selection.json").exists())
            with self.assertRaises(ValueError):
                main("--mode", "select")
            main("--mode", "shootout", "--device", "cpu", "--folds", "2,3,4,5")
            self.assertFalse((root / "selection.json").exists())
            main("--mode", "select")
            sharded = (root / "selection.json").read_bytes()
            root = Path(d) / "whole"
            main("--mode", "shootout", "--device", "cpu")
            self.assertEqual((root / "selection.json").read_bytes(), sharded)
            for bad in ("6", "0,0", "-1", "x", ""):
                with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                    main("--mode", "shootout", "--device", "cpu", "--folds=" + bad)
            with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                main("--mode", "select", "--folds", "0")

    def test_hasher(self):
        from unittest.mock import patch

        a = np.random.default_rng(0).normal(size=(50, 7)).astype("f")
        wide = torch.tensor(a[:, :1]).expand(-1, 7)
        for r in (torch.tensor(a), wide):
            for name in ("raw", "normalized"):
                want = r.numpy().astype(float)
                want = want if name == "normalized" else m.positive(want)
                want = run.hashlib.sha256(want.tobytes()).hexdigest()
                self.assertEqual(run.prediction_hash(r.numpy(), name, 8), want)
        size, live, peak = a.nbytes, [], []

        def slow(r, name):
            live.append(1)
            peak.append(len(live))
            time.sleep(0.02)
            live.pop()
            return "x"

        with (
            patch.object(run, "prediction_hash", slow),
            patch.object(run.Hasher, "BUDGET", 2 * size),
            run.Hasher() as hasher,
        ):
            for _ in range(8):
                hasher.submit(torch.tensor(a), "raw")
                self.assertLessEqual(sum(n for _, n in hasher.pending), 2 * size)
        self.assertLessEqual(max(peak), 2)

    def test_gpu_pilot_on_cpu(self):
        import contextlib

        cfg, data = larger(steps=1)
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            report = run.gpu_pilot(cfg, data, Path(d), "cpu", 1.0)
            self.assertEqual(
                json.loads((Path(d) / "gpu_pilot_report.json").read_text()), plain(report)
            )
        self.assertLessEqual(report["scoring_parity_max"], 1e-12)
        self.assertEqual(report["pilot_arms"]["raw"]["arms"], [a for a in run.RAW_ARMS])
        self.assertEqual(report["pilot_arms"]["cosine"]["n_fits"], 4)
        self.assertEqual(report["pilot_arms"]["mult"]["n_fits"], 8)

    def test_projection_and_memory_budget(self):
        cfg = run.lock.load()
        n = [r["n"] for r in cfg["rows"]]

        def rows(ids):
            return sum(n[i] for i in ids)

        kinds = set(run.PILOT_ARMS.values())
        self.assertEqual(kinds, {run.family(cfg, a) for a in cfg["arms"]})
        for arm, kind in run.PILOT_ARMS.items():
            self.assertEqual(run.family(cfg, arm), kind)
        per_fold, total = run.project_hours(cfg, dict.fromkeys(kinds, 3600.0), 1, 0.0, 0.0, 1.0)
        # Controls, 7 ridges, 2 retrievals, raw group, 8 heads and 9 challenges.
        self.assertEqual(per_fold["1"], 28)
        self.assertLess(per_fold["4"], per_fold["3"] / 2)
        self.assertAlmostEqual(total, sum(per_fold.values()), places=1)

        # Upper bounds in bytes, matching the FoldTensors docstring.
        d, g = 1536, len(cfg["panel"])
        worst = 0
        for _, train, val, inner in run.splits(cfg):
            resident = 4 * (rows(train) * (d + g + 3) + rows(val) * (d + 2 * g + 3))
            for tr, held in [*inner, (train, val)]:
                outer = held == val
                gather = 0 if outer else 4 * (rows(tr) * (d + g + 3) + rows(held) * d)
                scratch = max(
                    3 * 4 * rows(tr) * g,  # ridge statistics
                    4 * rows(tr) * d,  # retrieval bank
                    5 * 4 * rows(held) * g,  # raw, log, shares and rates
                )
                worst = max(worst, resident + gather + scratch)
        self.assertLess(worst, 28e9)
        self.assertGreater(4 * max(rows(b) for s in run.splits(cfg) for _, b in s[3]) * g, 1.5e9)
        host = rows(range(389)) * (2 * d + 4 * g + 12) + run.Hasher.BUDGET
        self.assertLess(host + 16e9, 70e9)

    def test_sharded_launch(self):
        import contextlib
        from unittest.mock import Mock, patch

        import launch_phase3_vm as launcher

        self.assertNotIn("PHASE3_FOLDS=", launcher.startup().split("PAYLOAD")[-1])
        self.assertIn("--setenv=PHASE3_FOLDS=0,1 ", launcher.startup(folds="0,1"))
        calls = []

        def call(cmd, **_):
            calls.append(cmd)
            if "create" in cmd:
                return Mock(returncode=0, stdout="123\n", stderr="")
            if "cat" in cmd:
                return Mock(returncode=0, stdout='{"rc": 0, "vm_id": "123"}', stderr="")
            return Mock(returncode=1, stdout="", stderr="was not found")

        def main(*args):
            with (
                patch.object(sys, "argv", ["x", "--zone", "z", *args]),
                patch.object(launcher.subprocess, "run", call),
                patch.object(launcher.time, "sleep"),
                contextlib.redirect_stdout(io.StringIO()),
                contextlib.redirect_stderr(io.StringIO()),
            ):
                return launcher.main()

        self.assertEqual(main("--launch", "--folds", "4,3"), 0)
        self.assertIn("morphot-p3-gpu-folds-3-4", calls[0])
        self.assertIn("/shards/folds-3-4/exit_status.json", " ".join(calls[-1]))
        for bad in (["5"], ["0,0"], ["a"], ["0", "--mode", "gpu_pilot"]):
            with self.assertRaises(SystemExit):
                main("--folds", *bad)
        script = (run.lock.HERE / "vm_phase3_startup.sh").read_text()
        self.assertIn('run_args=(--folds "$folds")', script)
        self.assertIn('sync_outputs() {\n    timeout 900 gcloud storage rsync', script)
        self.assertEqual(script.count("$status_root/"), 3)


if __name__ == "__main__":
    unittest.main()
