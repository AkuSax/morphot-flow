import tempfile
import unittest

import numpy as np

from streams.methods import correlated_noise as cn
from streams.methods import orion_eval as oe
from streams.methods import orion_sim as os_


def fake_slide(n, rng):
    """A cells.npy-shaped table built from class counts, plus spot coordinates."""
    n35 = rng.poisson(6, (n, 5)).astype(float); n150 = n35 * 4 + rng.poisson(10, (n, 5))
    cells = cn.rebuild_cells(np.zeros((n, 28)), n35, n150)
    side = int(np.ceil(np.sqrt(n)))
    xy = np.array([(i % side * 100.0, i // side * 100.0) for i in range(n)])
    return cells, xy


class InjectTest(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(0)
        self.slides = ["a", "b", "c", "d"]
        self.cells = {}; self.xy = {}
        for s in self.slides:
            self.cells[s], self.xy[s] = fake_slide(120, rng)
        self.clean = os_.inject(self.cells, self.xy, {s: ("zero", 0.0) for s in self.slides}, 0)

    def test_zero_noise_changes_nothing(self):
        again = os_.inject(self.cells, self.xy, {s: ("zero", 0.0) for s in self.slides}, 3)
        for s in self.slides:
            self.assertTrue(np.allclose(self.clean[s], again[s]))
        self.assertAlmostEqual(os_.reliability(self.clean, again), 1.0, places=6)

    def test_checkpoint_specific_error_hits_only_its_group(self):
        ckpt = {"a": "SAM-H-x40", "b": "SAM-H-x40", "c": "256-x40", "d": "256-x40"}
        spec = {s: (("region", (300.0, 1.4)) if ckpt[s] == "256-x40" else ("zero", 0.0)) for s in self.slides}
        noisy = os_.inject(self.cells, self.xy, spec, 1)
        by = {c: os_.reliability({s: self.clean[s] for s in self.slides if ckpt[s] == c},
                                 {s: noisy[s] for s in self.slides if ckpt[s] == c})
              for c in ("SAM-H-x40", "256-x40")}
        self.assertAlmostEqual(by["SAM-H-x40"], 1.0, places=6)
        self.assertLess(by["256-x40"], 0.9)

    def test_more_noise_lowers_reliability(self):
        r = [os_.reliability(self.clean, os_.inject(self.cells, self.xy,
             {s: ("region", (300.0, v)) for s in self.slides}, 2)) for v in (0.4, 1.6)]
        self.assertGreater(r[0], r[1])


class SyntheticNullTest(unittest.TestCase):
    def test_composition_only_rna_gives_no_gain_to_an_unrelated_block(self):
        """Mode C's world: RNA built from composition alone, so an unrelated image block adds nothing."""
        rng = np.random.default_rng(1)
        slides = [f"s{i}" for i in range(8)]
        cells, xy, rows, at = {}, {}, {}, 0
        for s in slides:
            cells[s], xy[s] = fake_slide(150, rng); rows[s] = slice(at, at + 150); at += 150
        comp = os_.inject(cells, xy, {s: ("zero", 0.0) for s in slides}, 0)
        Y = os_.synthetic_rna(comp, rows, slides, n_genes=6, seed=1, noise=0.8)
        X = np.vstack([comp[s] for s in slides])
        arms = {"unrelated": {s: rng.normal(size=(150, 4)) for s in slides}}
        with tempfile.TemporaryDirectory() as d:
            out = oe.increment(X, Y, arms, slides, rows, [f"g{i}" for i in range(6)], d,
                               families=("ridge",), rff_d=120, tag="null-test")
        self.assertLess(abs(out["summary"]["unrelated"]["mean"]), 0.01)
        self.assertGreater(out["folds"][slides[0]]["families"]["ridge"]["baseline"], 0.2)

    def test_cache_tag_covers_the_whole_specification(self):
        """Regression: the old tag read one slide's noise kind, so different runs shared a cache."""
        base = {"a": ("region", (300.0, 1.0)), "b": ("region", (300.0, 1.0))}
        same = os_.spec_tag("sensitivity", base, ["phikon"], 1, ("ridge",), 100, 1.0)
        self.assertEqual(same, os_.spec_tag("sensitivity", dict(base), ["phikon"], 1, ("ridge",), 100, 1.0))
        variants = {
            "noise level": {"a": ("region", (300.0, 1.4)), "b": ("region", (300.0, 1.0))},
            "second slide": {"a": ("region", (300.0, 1.0)), "b": ("region", (300.0, 1.4))},
            "length": {"a": ("region", (900.0, 1.0)), "b": ("region", (300.0, 1.0))},
        }
        for name, spec in variants.items():
            self.assertNotEqual(same, os_.spec_tag("sensitivity", spec, ["phikon"], 1, ("ridge",), 100, 1.0), name)
        for kw in ({"mode": "null"}, {"seed": 2}, {"arms": ["imagenet"]}, {"families": ("ridge", "kernel")},
                   {"n_panel": 50}, {"noise": 0.5}):
            args = dict(mode="sensitivity", spec=base, arms=["phikon"], seed=1, families=("ridge",),
                        n_panel=100, noise=1.0); args.update(kw)
            self.assertNotEqual(same, os_.spec_tag(**args), kw)

    def test_different_specifications_get_different_tree_caches(self):
        from streams.methods import orion_eval as oe2
        a = os_.spec_tag("sensitivity", {"a": ("region", (300.0, 1.0))}, ["phikon"], 1, ("trees",), 100, 1.0)
        b = os_.spec_tag("sensitivity", {"a": ("region", (300.0, 1.4))}, ["phikon"], 1, ("trees",), 100, 1.0)
        with tempfile.TemporaryDirectory() as d:
            self.assertNotEqual(oe2.tree_cache(d, a), oe2.tree_cache(d, b))

    def test_modes_are_named_and_checked(self):
        self.assertEqual(os_.MODES, ("idealized", "sensitivity", "null"))
        with self.assertRaises(ValueError):
            os_.run("attribution", None, {}, {}, ".")


if __name__ == "__main__":
    unittest.main()
