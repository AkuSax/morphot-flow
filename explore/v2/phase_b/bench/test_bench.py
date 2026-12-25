"""python -m unittest explore.v2.phase_b.bench.test_bench      (NE08 needs a finished run: see TestNE08)"""
import json
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy import sparse

from explore.v2.a3_calibration import calibrator as K
from explore.v2.phase_b import acquired, compare as old_compare, windows as old_windows

from . import check_ne08, data, fit as F, gate, place, run as R

SEED = 20261224


class Fake:
    """A small section with tiles, nuclei, a wide image with a second component, and external windows."""

    def __init__(self, genes=60, cells=2500, p=6, depth=1.0, seed=1):
        rng = np.random.default_rng(seed)
        self.id, self.study, self.info = "FAKE", "s", dict(px=.5)
        grid = np.stack(np.meshgrid(np.arange(0, 3400, 56.), np.arange(0, 1450, 56.)), -1).reshape(-1, 2)
        A = rng.normal(size=(p, p)) / 3
        field = lambda x: np.tanh(np.c_[x / 700, np.sin(x / 300), np.cos(x[:, ::-1] / 200)][:, :p] @ A)
        self.um = rng.uniform((-28, -28), (3380, 1430), (cells, 2))
        self.he = self.um / .5 + 100
        self.Z = dict(frozen=(field(self.um) + .3 * rng.normal(size=(cells, p))).astype(np.float32), lora=(field(self.um) + .2 * rng.normal(size=(cells, p))).astype(np.float32))
        self.tz = {k: (field(grid) + .1 * rng.normal(size=(len(grid), p))).astype(np.float32) for k in self.Z}
        self.genes = np.array([f"g{k:04d}" for k in range(genes)])
        self.W = rng.normal(size=(p, genes)) * .2
        mu = np.exp(rng.normal(size=genes) - .3 + (field(self.um) @ rng.normal(size=(p, genes))) * .8) * depth
        self.counts = sparse.csr_matrix(rng.poisson(mu).astype(np.int32))
        self.counts.sort_indices()
        self.tiles = dict(um=grid, he=grid / .5 + 100, tissue=len(grid), nuclei=rng.poisson(5, len(grid)))
        far = grid[:40] + [0, 5000]
        self.wide = dict(um=np.r_[grid, far], he=np.r_[grid, far] / .5 + 100, component=np.r_[np.zeros(len(grid), int), np.ones(40, int)],
                         in_assay=np.r_[np.ones(len(grid), bool), np.zeros(40, bool)], nuclei=np.r_[self.tiles["nuclei"], np.ones(40, int)])
        self.panel = np.arange(2, genes)

    def feat(self, p):
        return self.Z[p]

    def tilef(self, p, kind="tile"):
        return self.tz[p] if kind == "tile" else np.r_[self.tz[p], self.tz[p][:40]]

    def external(self):
        return {}


def public(sec):
    return lambda genes, p: (sec.panel, sec.W[:, sec.panel])


def go(sec, folder, **o):
    keep, data.public = data.public, public(sec)
    try:
        R.run(sec, folder, ("lora", "frozen"), **o)
    finally:
        data.public = keep
    return {p: json.loads((Path(folder) / f"{sec.id}.{p}.json").read_text()) for p in ("lora", "frozen")}


def direct(sec, folds, target, arm, seed, p="lora"):
    """Small-case calculation with calibrator.py and dense matrices: (status, prediction, losses, strength)."""
    train, Z, panel = np.concatenate(folds), sec.Z[p].astype(float), sec.panel
    y, b, c = acquired.prepare(sec.counts, train, panel, seed)
    P = Z @ sec.W[:, panel]
    if arm == "local":
        P = P * 0
    at = np.split(np.arange(len(train)), np.cumsum([len(f) for f in folds])[:-1])
    z = Z[train]
    if arm == "fixed":
        k = K.Block(z, y, P[train], mask=np.ones(len(panel), bool))
        D, center = k.weights("ridge", F.FIXED * k.size, np.arange(len(panel))), k.zm
        return "fitted", P[target] + (Z[target] - center) @ D, None, F.FIXED
    if arm in ("ridge", "local", "cap800"):
        f = K.calibrate(z, y, P[train], at, sigma="cap800" if arm == "cap800" else "ridge", halves=(b, c))
        return f.status, P[target] + (Z[target] - f.center) @ f.D, f.losses, f.g

    def two(k, g):                                              # posterior mean with penalties inside and outside the modules, by its normal equations
        V = np.zeros((len(panel), min(10, k.spec[0].shape[1])))
        V[k.genes] = k.spec[0][:, :10]
        x, R_ = k.features, np.zeros((k.n, len(panel)))
        R_[:, k.genes] = k.R
        zz, zr = k.gram, k.zt @ R_
        solve = lambda a: np.zeros_like(zr) if not a else np.linalg.solve(zz + np.eye(len(zz)) * k.size / a, zr)
        inner = V @ V.T
        return solve(g[0]) @ (np.eye(len(panel)) - inner) + solve(g[1]) @ inner
    losses, grid = np.zeros((4, 26, 26)), F.GRID

    def block(t):
        k = K.Block(z[t], y[t], P[train][t], (b[t], c[t]))
        k.zt = (z[t] - k.zm).T
        k.gram = k.zt @ k.zt.T
        return k
    for q, v in enumerate(at):
        k = block(np.setdiff1d(np.arange(len(train)), v))
        res = (y[v] - 0)[:, k.genes]
        res = k.residual(res, P[train][v][:, k.genes])
        parts = [[two(k, (g, 0))[:, k.genes] for g in grid], [two(k, (0, g))[:, k.genes] for g in grid]]
        zv = z[v] - k.zm
        for i in range(26):
            for j in range(26):
                losses[q, i, j] = ((res - zv @ (parts[0][i] + parts[1][j])) ** 2).mean()
    i, j = np.unravel_index(np.argmin(losses.mean(0)), (26, 26))
    k = block(np.arange(len(train)))
    g = [grid[i], grid[j]]
    return "fitted" if any(g) else "zero", P[target] + (Z[target] - k.zm) @ two(k, g), losses.reshape(4, -1), g


def scored(sec, target, pred, seed):
    """compare.py's own score, dense."""
    _, b, c = acquired.prepare(sec.counts, target, sec.panel, seed, scoring=True)
    rel = old_compare.corr(b, c)
    good, raw = rel >= .1, (old_compare.corr(pred, b) + old_compare.corr(pred, c)) / 2
    return dict(raw=raw.mean(), corrected=(raw[good] / np.sqrt(rel[good])).mean())


class TestFit(unittest.TestCase):
    def setUp(self):
        self.rotations = set()

    def compare_arms(self, sec, least=1):
        plan = place.plan(sec.id, sec.tiles["um"], sec.tz["frozen"], sec.tiles["tissue"], sec.tiles["nuclei"])
        fitted = 0
        for half in (0, 1):
            seed, d = SEED + half, plan["directions"][half]
            rows = old_windows.cell_rows(plan, half, sec.um)
            np.testing.assert_array_equal(place.sides(plan, half, sec.um)[1], rows["target"])
            for name, old in (("vopt", rows["vopt"]), ("random3", rows["random"][3])):
                w = place.rows(d["designs"][name], sec.um)
                for a, b in zip(w, old):
                    np.testing.assert_array_equal(a, b)
                W = sec.W[:, sec.panel]
                got = F.fit([F.moments(sec.Z["lora"], sec.counts, x, sec.panel) for x in w], W, thinned=F.halves(sec.counts, w, sec.panel, seed))
                score = F.Score(sec.Z["lora"], sec.counts, rows["target"], sec.panel, seed, W)
                again, V = F.fit_cells(sec.Z["lora"], sec.counts, w, W, sec.panel, seed)
                self.rotations.add(V is not None)
                turned = score.rotated(V)
                for arm in F.ARMS:
                    status, pred, losses, g = direct(sec, w, rows["target"], arm, seed)
                    f = got[arm]
                    self.assertEqual(f.status, status, arm)
                    np.testing.assert_allclose(f.strength, g, rtol=1e-12)
                    if losses is not None:
                        np.testing.assert_allclose(f.losses, losses, rtol=1e-9, atol=1e-9)
                    mine, ref = score(f.D, base=arm != "local"), scored(sec, rows["target"], pred, seed)
                    for k in ref:
                        self.assertAlmostEqual(mine[k], ref[k], delta=1e-9, msg=f"{arm} {k}")
                    h = again[arm]
                    self.assertEqual((h.status, h.failures), (f.status, f.failures))
                    np.testing.assert_allclose(h.strength, f.strength, rtol=1e-12)
                    np.testing.assert_allclose(h.center, f.center, atol=1e-10)
                    if f.D is not None:
                        np.testing.assert_allclose(h.D if V is None else V @ h.D, f.D, rtol=0, atol=1e-9 * np.abs(f.D).max())
                    for k, v in turned(h.D, base=arm != "local").items():
                        self.assertAlmostEqual(v, ref[k], delta=1e-9, msg=f"{arm} {k} rotated")
                    fitted += status == "fitted"
        self.assertGreaterEqual(fitted, least)

    def test_small_panel(self):
        self.compare_arms(Fake(), 12)

    def test_few_cells_route(self):                             # more genes than twice the cells: the QR route of the co-expression
        self.compare_arms(Fake(genes=700, cells=900, seed=2), 12)

    def test_more_features_than_cells(self):                    # calibrator takes its dual route
        rng, sec = np.random.default_rng(0), Fake(cells=900, seed=3)
        extra = {k: rng.normal(size=(900, 200)).astype(np.float32) for k in sec.Z}
        sec.Z = {k: np.c_[v, extra[k]] for k, v in sec.Z.items()}
        sec.W = np.r_[sec.W, rng.normal(size=(200, sec.W.shape[1])) * .02]
        self.compare_arms(sec, 8)
        self.assertIn(True, self.rotations)

    def test_spectrum_routes(self):
        rng = np.random.default_rng(5)
        for n, G in ((400, 300), (300, 900), (900, 1700)):
            mu = np.exp(rng.normal(size=(n, 3)) @ rng.normal(size=(3, G)) * .5 - 1)
            B, C = (np.log1p(rng.poisson(mu)) for _ in "BC")
            V, lam = K.spectrum(B, C)[:2]
            U, l = F.spectrum(sparse.csr_matrix(B), sparse.csr_matrix(C))
            np.testing.assert_allclose(l, lam, rtol=1e-9)
            np.testing.assert_allclose(U[:, :3] @ U[:, :3].T, V[:, :3] @ V[:, :3].T, atol=1e-9)

    def test_thinning_in_pieces(self):
        sec = Fake()
        i = np.random.default_rng(1).permutation(2500)[:900]
        rng = np.random.default_rng([7, 1])
        parts = [F.thin(sec.counts[i[k:k + 100]], rng) for k in range(0, 900, 100)]
        for half, dense in zip((sparse.vstack([p[k] for p in parts]) for k in (0, 1)), acquired.prepare(sec.counts, i, sec.panel, 7, scoring=True)[1:]):
            np.testing.assert_allclose(F.lognorm(half.tocsr(), sec.panel).toarray(), dense, rtol=1e-14)

    def test_chunks(self):
        sec, keep = Fake(), F.CHUNK
        i, W = np.arange(2500), sec.W[:, sec.panel]
        a, s = F.moments(sec.Z["lora"], sec.counts, i, sec.panel), F.Score(sec.Z["lora"], sec.counts, i, sec.panel, 3, W)
        try:
            F.CHUNK = 333
            b, t = F.moments(sec.Z["lora"], sec.counts, i, sec.panel), F.Score(sec.Z["lora"], sec.counts, i, sec.panel, 3, W)
        finally:
            F.CHUNK = keep
        for k in a.__dataclass_fields__:
            np.testing.assert_allclose(getattr(a, k), getattr(b, k), rtol=1e-11, atol=1e-9)
        self.assertAlmostEqual(s()["corrected"], t()["corrected"], delta=1e-12)

    def test_side_strips(self):
        sec = Fake()
        side, target = place.sides(dict(axis=0, cut_um=1600.), 0, sec.um)
        folds, W = place.strips(side, sec.um, 0), sec.W[:, sec.panel]
        self.assertLessEqual(np.ptp([len(f) for f in folds]), 1)
        self.assertLess(sec.um[folds[0], 0].max(), sec.um[folds[1], 0].min())
        f = F.fit([F.moments(sec.Z["lora"], sec.counts, x, sec.panel) for x in folds], W, ("ridge",))["ridge"]
        status, pred, *_ = direct(sec, folds, target, "ridge", 5)
        self.assertEqual(f.status, status)
        got, ref = F.Score(sec.Z["lora"], sec.counts, target, sec.panel, 5, W)(f.D), scored(sec, target, pred, 5)
        self.assertAlmostEqual(got["corrected"], ref["corrected"], delta=1e-9)


class TestFailures(unittest.TestCase):
    def fits(self, sizes, seed=1, **o):
        sec = Fake(seed=seed)
        rows = np.split(np.arange(sum(sizes)), np.cumsum(sizes)[:-1])
        return sec, F.fit([F.moments(sec.Z["lora"], sec.counts, x, sec.panel) for x in rows], sec.W[:, sec.panel], thinned=F.halves(sec.counts, rows, sec.panel, 1), **o)

    def test_empty_window(self):
        _, f = self.fits([80, 0, 70, 90])
        for a in ("ridge", "local", "cap800", "two"):
            self.assertEqual(f[a].failures, {1: "no held-out cells"})
            self.assertNotEqual(f[a].status, "failed")
            self.assertTrue(np.isnan(f[a].losses[1]).all())

    def test_two_valid_folds_needed(self):
        _, f = self.fits([0, 0, 0, 90])
        for a in ("ridge", "local", "cap800", "two"):
            self.assertEqual(f[a].status, "failed")
            self.assertIn("2 needed", f[a].reason)
        self.assertEqual(f["fixed"].status, "fitted")           # no folds, no tuning
        _, f = self.fits([0, 0, 60, 90])
        self.assertNotEqual(f["ridge"].status, "failed")

    def test_no_or_one_cell(self):
        for sizes in ([0, 0, 0, 0], [0, 1, 0, 0]):
            sec, f = self.fits(sizes)
            self.assertTrue(all(x.status == "failed" and x.D is None and x.reason for x in f.values()))
            score = F.Score(sec.Z["lora"], sec.counts, np.arange(500, 2000), sec.panel, 1, sec.W[:, sec.panel])
            self.assertEqual(score(f["ridge"].D), score())
            self.assertEqual(score(f["local"].D, base=False), dict(raw=0., corrected=0.))

    def test_zero_strength(self):
        sec = Fake()
        rng = np.random.default_rng(3)
        sec.counts = sparse.csr_matrix(rng.poisson(1.5, sec.counts.shape).astype(np.int32))
        sec.W = sec.W * 0
        rows = np.split(np.arange(200), 4)
        f = F.fit([F.moments(sec.Z["lora"], sec.counts, x, sec.panel) for x in rows], sec.W[:, sec.panel], ("ridge", "local"))
        self.assertEqual({x.status for x in f.values()}, {"zero"})
        self.assertEqual(f["ridge"].strength, 0)


class TestRun(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dir = tempfile.TemporaryDirectory()
        cls.sec = Fake()
        cls.res = go(cls.sec, Path(cls.dir.name) / "a", reps=2)

    @classmethod
    def tearDownClass(cls):
        cls.dir.cleanup()

    def test_noise_in_evaluation(self):
        """Counts of the target side replaced by noise: bit-identical fits, so identical artefacts; other scores."""
        for half in (0, 1):
            sec = Fake()
            target = place.sides(place.plan(sec.id, sec.tiles["um"], sec.tz["frozen"], sec.tiles["tissue"]), half, sec.um)[1]
            x = sec.counts.toarray()
            x[target] = np.random.default_rng(9).poisson(2, (len(target), x.shape[1]))
            sec.counts = sparse.csr_matrix(x)
            out = Path(self.dir.name) / f"noise{half}"
            res = go(sec, out, reps=2)
            for p in ("lora", "frozen"):
                a, b = (np.load(d / f"art/FAKE.{p}.{half}.npz") for d in (Path(self.dir.name) / "a", out))
                for k in a.files:
                    if k != "reliability":
                        self.assertEqual(a[k].tobytes(), b[k].tobytes(), k)
                z = sec.Z[p].astype(float)[target]
                pred = [z @ q["W_public"] + (z - q["center"][0]) @ q["D"][0] for q in (a, b)]
                self.assertEqual(pred[0].tobytes(), pred[1].tobytes())
                r, s = self.res[p]["directions"][half], res[p]["directions"][half]
                self.assertEqual(r["windows_um"], s["windows_um"])
                strip = lambda q: [{k: v for k, v in x.items() if k not in ("raw", "corrected")} for x in q["records"]]
                self.assertEqual(strip(r), strip(s))
                self.assertNotEqual([x["raw"] for x in r["records"]], [x["raw"] for x in s["records"]])

    def test_records(self):
        for p, res in self.res.items():
            for d in res["directions"]:
                names = {"vopt", "density", *gate.RANDOM}
                self.assertEqual(set(d["yields"]), names)
                self.assertEqual(d["m"], min(d["yields"].values()))
                every = [r for r in d["records"] if r["mode"] == "all" and r["arm"] == "two"]
                self.assertEqual({r["design"] for r in every}, names)
                equal = [r for r in d["records"] if r["mode"] == "equal"]
                self.assertEqual(len(equal), 22 * 2 * 5)
                self.assertTrue(all(sum(r["cells"]) == d["m"] for r in equal))
                self.assertEqual({r["arm"] for r in d["records"]}, {*F.ARMS, "side", "side_local", "public"})

    def test_resume(self):
        f = Path(self.dir.name) / "a/FAKE.lora.json"
        before = f.stat().st_mtime_ns
        go(self.sec, Path(self.dir.name) / "a", reps=2)
        self.assertEqual(before, f.stat().st_mtime_ns)

    def test_replay_and_tiles(self):
        res = self.res["frozen"]
        self.assertEqual(res["replay"]["components"], [0])       # the component outside the assay is not used
        self.assertEqual(res["replay"]["cut_shift_um"], 0)
        for r in res["replay"]["directions"]:
            self.assertEqual((r["target_mask_jaccard"], r["designs"]["vopt"]["area_shared_with_assay_plan"], r["vopt_fully_covered"]), (1, 1, 1))
        self.assertTrue(all(d["records"] and d["tiles"] for d in res["tiles"]["directions"]))

    def test_subsample(self):
        w = [np.arange(5), np.arange(0), np.arange(10, 40), np.arange(50, 60)]
        a = place.subsample("X", 0, "vopt", 1, w, 12)
        self.assertEqual(sum(map(len, a)), 12)
        self.assertTrue(all(np.isin(x, y).all() for x, y in zip(a, w)))
        self.assertNotEqual([x.tolist() for x in a], [x.tolist() for x in place.subsample("X", 0, "vopt", 2, w, 12)])

    def test_tile_truth(self):
        keep, S, n = place.tile_truth(self.sec.he, self.sec.counts, self.sec.tiles["he"], 112.)
        for k in range(0, len(keep), 40):
            i = (np.abs(self.sec.he - self.sec.tiles["he"][keep[k]]) < 56).all(1)
            self.assertEqual(i.sum(), n[k])
            np.testing.assert_array_equal(S[k].toarray(), np.asarray(self.sec.counts[i].sum(0)))

    def test_density(self):
        um = np.stack(np.meshgrid(np.arange(28, 2000, 56.), np.arange(28, 600, 56.)), -1).reshape(-1, 2)
        lo = np.array([[0, 0], [150, 0], [600, 0], [900, 0], [1200, 0], [1500, 0]], float)
        nuclei = np.ones(len(um))
        nuclei[place.inside(um, lo[3])] = 5
        got, n = place.density(lo, um, nuclei)
        self.assertEqual(got[0], 3)
        rest = [k for k in (0, 1, 2, 4, 5)]
        self.assertEqual(got[1], rest[int(np.argmax(n[rest]))])   # the lowest index on ties

    def test_few_cells(self):
        """m below 20 is reported, kept, and falls back to the public model where the fit fails."""
        sec = Fake(cells=60)
        d = go(sec, Path(self.dir.name) / "few", reps=2, tiles=False, side=False)["lora"]["directions"]
        self.assertTrue(all(x["few_cells"] and x["m"] < 20 for x in d))
        for x in d:
            known = [r for r in x["records"] if r["arm"] == "public"][0]
            failed = [r for r in x["records"] if r["arm"] == "ridge" and r["status"] == "failed"]
            self.assertTrue(failed)
            self.assertTrue(all(r["corrected"] == known["corrected"] for r in failed))


class TestLayout(unittest.TestCase):
    def test_section_files(self):
        """Files of SPEC section 1 with the cells in another order, S2-omics windows and old_order: the same results as from memory."""
        sec, o = Fake(cells=1500), dict(reps=1, side=False)
        plan = place.plan(sec.id, sec.tiles["um"], sec.tz["frozen"], sec.tiles["tissue"])
        windows = {str(h): plan["directions"][h]["designs"]["random5"].tolist() for h in (0, 1)}
        sec.external = lambda: {int(h): np.array(w) for h, w in windows.items()}
        with tempfile.TemporaryDirectory() as d:
            root, q = Path(d) / "pb", np.random.default_rng(4).permutation(1500)
            for sub in ("cells", "counts", "tiles", "wide", "meta", "s2omics", "feat/lora", "feat/frozen", "tilef/lora", "tilef/frozen", "widef/lora", "widef/frozen"):
                (root / sub).mkdir(parents=True)
            np.savez(root / "cells/FAKE.npz", um=sec.um[q], he=sec.he[q], genes=sec.genes, old_row=q, cell_id=np.arange(1500))
            sparse.save_npz(root / "counts/FAKE.npz", sec.counts[q])
            np.savez(root / "tiles/FAKE.npz", **sec.tiles)
            np.savez(root / "wide/FAKE.npz", **sec.wide)
            (root / "meta/FAKE.json").write_text(json.dumps(dict(study="s", px=.5)))
            (root / "s2omics/FAKE.json").write_text(json.dumps(windows))
            for p in ("lora", "frozen"):
                np.save(root / f"feat/{p}/FAKE.npy", sec.Z[p][q])
                np.save(root / f"tilef/{p}/FAKE.npy", sec.tilef(p))
                np.save(root / f"widef/{p}/FAKE.npy", sec.tilef(p, "wide"))
            disk = data.Section("FAKE", root, True)
            disk.panel, disk.W = sec.panel, sec.W
            a, b = go(sec, Path(d) / "a", **o), go(disk, Path(d) / "b", **o)
            for p in a:
                self.assertEqual(json.dumps(a[p]["directions"]), json.dumps(b[p]["directions"]))
                self.assertEqual(json.dumps(a[p]["tiles"]), json.dumps(b[p]["tiles"]))
                for x in a[p]["directions"]:
                    self.assertEqual({r["design"] for r in x["records"] if r["mode"] == "equal_s2"}, {"vopt", "density", "s2omics", *gate.RANDOM})
                    self.assertFalse(any(r["design"] == "s2omics" for r in x["records"] if r["mode"] == "equal"))
            (root / "meta/FAKE.json").write_text(json.dumps(dict(study="GSE319940", px=.5)))
            with self.assertRaises(SystemExit):
                data.Section("FAKE", root)


def fake_results(gain=.02, fixed=.01, public=.0, studies=8, sections=39):
    ids = {f"X{k:02d}": f"study {k % studies}" for k in range(sections)}
    out = {}
    for i in ids:
        for p in gate.PREDICTORS:
            ds = []
            for h in (0, 1):
                rec = lambda a, d, m, v, rep=None: dict(arm=a, design=d, mode=m, rep=rep, status="fitted", failures={}, cells=[5] * 4, raw=v / 4, corrected=v)
                x = [dict(arm="public", design="public", mode="all", status="public", raw=.05, corrected=.2 + public)]
                for m in ("all", "equal"):
                    for a in F.ARMS:
                        x += [rec(a, d, m, .2 + (gain if d == "vopt" and a != "fixed" else fixed if d == "vopt" else 0)) for d in ("vopt", "density", *gate.RANDOM)]
                x += [rec(a, "side", "all", .3) for a in ("side", "side_local")]
                ds.append(dict(half=h, records=x, yields=dict(vopt=1), m=30))
            out[i, p] = dict(id=i, study=ids[i], predictor=p, directions=ds, tiles={}, code={}, options={})
    return out, ids


class TestGate(unittest.TestCase):
    seen = dict(X00=1e-8, X01=0.)

    def verdict(self, r, ids, **k):
        return gate.evaluate(r, ids, verified=k.pop("verified", self.seen), **k)

    def test_verdicts(self):
        r, ids = fake_results()
        g = self.verdict(r, ids)
        self.assertEqual(g["verdict"], "pass")
        self.assertAlmostEqual(g["gate"]["clusters"]["gain"], .02)
        gate.markdown(g)
        json.dumps(g, allow_nan=False)
        self.assertEqual(self.verdict(*fake_results(gain=.008, fixed=0))["verdict"], "fail")
        self.assertEqual(self.verdict(*fake_results(fixed=.03))["verdict"], "fail")
        self.assertEqual(self.verdict(*fake_results(public=.026))["verdict"], "fail")
        self.assertEqual(self.verdict(r, ids, verified=dict(X00=0))["verdict"], "blocked")
        self.assertEqual(self.verdict(r, ids, verified=dict(X00=0, X01=1e-5))["verdict"], "blocked")

    def test_missing_blocks(self):
        for lose in ("file", "direction", "score"):
            r, ids = fake_results()
            if lose == "file":
                r["X05", "frozen"] = None
            elif lose == "direction":
                r["X05", "lora"]["directions"][1] = dict(half=1, blocker="none", records=[])
            else:
                r["X05", "lora"]["directions"][1]["records"][1]["corrected"] = None
            g = self.verdict(r, ids)
            self.assertEqual(g["verdict"], "blocked", lose)
            if lose != "file":
                self.assertIsNone(g["gate"]["clusters"]["gain"])  # no smaller denominator
            gate.markdown(g)
        r, ids = fake_results(sections=38)
        self.assertEqual(self.verdict(r, ids)["verdict"], "blocked")

    def test_clusters(self):
        study = dict(a="1", b="1", c="1", d="1", e="2")
        blank = dict(donor="", block="", slide="", unknown=set())
        links = {k: dict(blank, **v) for k, v in dict(a=dict(donor="p"), b=dict(donor="p", slide="s"), c=dict(slide="s"), d={}, e=dict(donor="p")).items()}
        c = gate.clusters(study, links)
        self.assertEqual((c["a"], c["b"], c["c"]), ("a", "a", "a"))
        self.assertEqual((c["d"], c["e"]), ("d", "e"))           # blanks do not link, studies do not join
        self.assertEqual(gate.clusters(study, links, ("donor",))["c"], "c")
        v = gate.aggregate(dict(a=0., b=0., c=3., d=5., e=1.), study, c)
        self.assertEqual(v, {"1": 3., "2": 1.})
        links["b"]["unknown"] = {"slide"}                       # named unknown: the entry does not link
        self.assertEqual(gate.clusters(study, links)["c"], "c")

    def test_links_file(self):
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "links.csv"
            f.write_text("id,study,donor,block,slide,source,unknown\nX00,s,P1,,S1,GEO,block\nX01,s,P1,B1,S2,GEO,\n")
            got = gate.read_links(f)
        self.assertEqual((got["X00"]["unknown"], got["X01"]["unknown"]), ({"block"}, set()))
        self.assertIsNone(gate.read_links("nowhere.csv"))

    def test_statistics(self):
        x = np.array([.3, -.1, .2, .4, .1, .25, .05, .3])
        self.assertEqual(gate.signflip(np.ones(8)), 2 / 256)
        s = gate.summary({str(k): v for k, v in enumerate(x)})
        from scipy.stats import ttest_1samp
        np.testing.assert_allclose(s["interval"], ttest_1samp(x, 0).confidence_interval(.95))
        self.assertAlmostEqual(s["leave_one_out"]["1"], np.delete(x, 1).mean())


class TestNE08(unittest.TestCase):
    """The finished development run against local/review/ne08-b1. BENCH_NE08: its folder."""

    def test_pilot(self):
        folder = Path(os.environ.get("BENCH_NE08", data.ROOT / "local/explore/phase_b_bench/NE08"))
        if not (folder / "NE08.frozen.json").exists():
            self.skipTest("run NE08 first")
        self.assertLess(check_ne08.difference(folder), 1e-6)


if __name__ == "__main__":
    unittest.main()
