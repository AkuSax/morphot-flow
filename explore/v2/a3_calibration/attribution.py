"""Why did cross-validation fail with the old prior on the LoRA features (H24, regions)? Only the choice of the strength changes; the final fit is that of the sweep.

python attribution.py run PART N | table

leaky        targets standardised on all 300 cells, every gene of the panel (explore/method.py, scales.py)
leaky+mask   the same without genes that are seen in fewer than three training cells
clean-mask   standardised inside the fold, every gene
clean        calibrator.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import calibrator as K
import data_a3 as D
import report as T
import run_benchmark as R

OUT, ARMS = D.CACHE / "rows_attr", (("ridge", "I"), ("full", "F"))


class Global(K.Block):
    """Targets come standardised; the fold only centres them."""

    def residual(self, Y, P):
        return (Y - self.ym) - (P - self.pm)


def section(i):
    s, old, F = D.Section(i, "lora"), np.load(D.CACHE / "designs.npz"), R.factor("none", "lora")
    public, out = R.Public(s, "lora"), {}
    y, B, C = (m[:, public.col].tocsr() for m in (s.y, s.B, s.C))
    for h, (tr, te) in enumerate(s.halves()):
        if f"lora:{i}|{h}|chosen" not in old:
            continue
        _, p, folds = list(R.design_rows(s, h, tr, old[f"lora:{i}|{h}|chosen"]))[-1]
        Z, P, (Y, b, c) = s.Z[p], public(s.Z[p]), (m[p].toarray() for m in (y, B, C))
        m, sd = K.standardiser(Y)
        for name, cls, X, masked in (("leaky", Global, (Y - m) / sd, False), ("leaky+mask", Global, (Y - m) / sd, True), ("clean-mask", K.Block, Y, False), ("clean", K.Block, Y, True)):
            for kind, g in ARMS:
                loss = []
                for v in folds:
                    t = np.setdiff1d(np.arange(300), v)
                    q = cls(Z[t], X[t], P[t], (b[t], c[t]) if kind == "full" else None, F if g == "F" else None, K.gene_mask(Y[t]) if masked else np.ones(Y.shape[1], bool))
                    loss.append(q.losses([kind], Z[v], X[v], P[v])[0].tolist())
                out[f"{h}|{name}|{kind}|{g}"] = loss
    return out


def table():
    rows, res = T.load(D.CACHE / "rows_sweep", "lora", D.KEEP), {}
    loss = {i: json.loads((OUT / f"{i}.json").read_text()) for i in D.KEEP}
    P, W = (T.Table(rows).of("regions", lambda r: r[a]) for a in ("public", "within"))
    gap = np.mean([W[u] - P[u] for u in P])
    for name in ("leaky", "leaky+mask", "clean-mask", "clean"):
        for kind, g in ARMS:
            pick = lambda r: int(np.argmin(np.mean(loss[r["id"]][f"{r['half']}|{name}|{kind}|{g}"], 0)))
            v = T.Table(rows).of("regions", lambda r: r["arms"][f"{kind}|{g}"]["curve"][str(pick(r))])
            res[f"{name}|{kind}|{g}"] = dict(closes=100 * float(np.mean([v[u] - P[u] for u in P]) / gap), zero=int(sum(pick(r) == 0 for r in rows)), picks=np.bincount([pick(r) for r in rows], minlength=26).tolist(), of=len(rows))
            same = [pick(r) == r["arms"][f"{kind}|{g}"]["pick"]["argmin"] for r in rows]
            print(f"{name:11s} {kind}|{g}", {k: x if k != "closes" else round(x, 1) for k, x in res[f"{name}|{kind}|{g}"].items()}, "equal to the sweep", sum(same))
    (D.CACHE / "attribution.json").write_text(json.dumps(res))


if __name__ == "__main__":
    if sys.argv[1] == "table":
        table()
    else:
        OUT.mkdir(exist_ok=True)
        for i in D.KEEP[int(sys.argv[2])::int(sys.argv[3])]:
            (OUT / f"{i}.json").write_text(json.dumps(section(i)))
