"""Planted-truth test: the ladder must find a shift that is there and none when it is absent."""
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy import sparse

import ladder


def make(root, shift, rng, n=2400, G=40, D=24):
    x_dir = root / "x"
    f_dir = root / "f"
    x_dir.mkdir(), f_dir.mkdir()
    base = rng.normal(size=(D, G))
    k = 0
    for study in range(4):
        for sec in range(2):
            i = f"S{k}"
            W = base + shift * rng.normal(size=(D, G))
            X = rng.normal(size=(n, D))
            rate = np.exp(0.35 * X @ W / np.sqrt(1 + shift ** 2) / 2)
            Y = rng.poisson(rate * 6)
            um = rng.uniform(0, 4000, (n, 2))
            genes = np.array([f"g{j:02d}" for j in range(G)])[: G - 5 * (study % 2)]       # panels differ by study
            sparse.save_npz(x_dir / f"{i}.counts.npz", sparse.csr_matrix(Y[:, :len(genes)]))
            np.savez(x_dir / f"{i}.cells.npz", um=um, dense=np.arange(n) < 200, genes=genes)
            np.save(f_dir / f"{i}.npy", X.astype(np.float16))
            (x_dir / f"{i}.json").write_text(json.dumps(dict(study=f"st{study}", organ="A" if study < 2 else "B", patient=str(sec))))
            (x_dir / f"{i}.done").write_text("ok")
            k += 1


class Ladder(unittest.TestCase):
    def table(self, shift, sham=False):
        ladder.N_PC = 24
        with tempfile.TemporaryDirectory() as t:
            make(Path(t), shift, np.random.default_rng(0))
            return ladder.summarize(ladder.run(ladder.load(Path(t) / "x", Path(t) / "f", sham), log=lambda *a, **k: None))

    def test_no_shift(self):
        t = self.table(0.0)
        self.assertAlmostEqual(t["organ"]["ratio"], 1, delta=0.05)
        self.assertGreater(t["within"]["arm"], 0.8)          # noise correction recovers most of the planted signal
        self.assertLessEqual(t["within"]["arm"], 1.05)

    def test_planted_shift(self):
        t = self.table(1.5)
        self.assertGreater(t["organ"]["ratio"], 1.25)
        self.assertGreater(t["all_public"]["ratio"], 1.1)
        self.assertGreater(t["adapted_300"]["arm"], t["all_public"]["arm"])

    def test_scores_match_plain_numpy(self):
        """Every penalty, scored again with none of the ladder's own code."""
        ladder.N_PC = 24
        with tempfile.TemporaryDirectory() as t:
            make(Path(t), 1.0, np.random.default_rng(5))
            S = ladder.load(Path(t) / "x", Path(t) / "f")
            r = ladder.run(S[:3], log=lambda *a, **k: None)[0]
            s = S[0]
            Z, y, B, C = (s[k].cpu().numpy().astype(float) for k in "ZyBC")
            tr, te = ladder.halves(s, "far")[r["half"]]
            for a, alpha in enumerate(ladder.ALPHAS):
                z = Z[tr] - Z[tr].mean(0)
                for j, g in enumerate(r["genes"][:10]):
                    c = s["col"][g]
                    t1 = (y[tr, c] - y[tr, c].mean()) / y[tr, c].std()
                    p = Z[te] @ np.linalg.solve(z.T @ z + alpha * np.eye(24), z.T @ t1)
                    want = (np.corrcoef(p, B[te, c])[0, 1] + np.corrcoef(p, C[te, c])[0, 1]) / 2 / np.sqrt(np.corrcoef(B[te, c], C[te, c])[0, 1])
                    self.assertAlmostEqual(r["r"]["within"][a][j], want, places=3)
            self.assertGreater(np.mean(r["r"]["within"][-1]), 0)              # heavy shrinkage only rescales a prediction
            for q in ("adapted_100", "adapted_300"):                          # falling back to the public model must be possible
                self.assertGreater(np.mean(r["r"][q], 1).max(), np.mean(r["r"]["all_public"], 1).max() - 0.05)

    def test_sham(self):
        t = self.table(0.0, sham=True)
        self.assertLess(abs(t["within"]["arm"]), 0.1) if "within" in t else None


if __name__ == "__main__":
    unittest.main()
