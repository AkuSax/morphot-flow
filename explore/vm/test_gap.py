"""Planted truth for gap.py: a changed image-to-RNA link must need local RNA; a changed image scale must not."""
import tempfile
import unittest
from pathlib import Path

import numpy as np

import gap
import ladder
from test_ladder import make


class Gap(unittest.TestCase):
    def go(self, shift, warp=False):
        ladder.N_PC = 24
        with tempfile.TemporaryDirectory() as t:
            t = Path(t)
            make(t, shift, np.random.default_rng(0))
            if warp:                                    # each section's image axes stretched differently, link unchanged
                rng = np.random.default_rng(1)
                for p in (t / "f").glob("*.npy"):
                    np.save(p, (np.load(p) * np.exp(rng.normal(0, 1.2, 24))).astype(np.float16))
            S = ladder.load(t / "x", t / "f")
            gap.thirds(S, t / "x", False)
            return gap.metrics(gap.table(gap.run(S, log=lambda *a, **k: None)))

    def test_link_shift_needs_local_rna(self):
        m = self.go(1.5)
        self.assertGreater(m["gap"], 0.05)
        self.assertLess(m["image_only_closes"], 0.25)
        self.assertGreater(m["local_300_closes"], 0.5)

    def test_image_shift_is_fixed_without_rna(self):
        m = self.go(0.0, warp=True)
        self.assertGreater(m["gap"], 0.05)
        self.assertGreater(m["image_only_closes"], 0.6)


if __name__ == "__main__":
    unittest.main()
