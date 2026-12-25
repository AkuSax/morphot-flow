"""s09: train nucleus-level models on clean and displaced labels. See PROTOCOL.md.

python -B -m phase2.s09.experiment [WORKERS]
"""
import json
import sys
import zlib

import numpy as np
from scipy import ndimage as ndi

from phase2.s09.prepare import CLEAN, OUT, ROOT, pair

SEEDS = range(5)
ALPHAS = 10.0 ** np.arange(1, 7)
N_GENES = 100
THREADS = 2
FIELDS = ROOT / "local/phase2/s06/geometry/samples"


def rng(*key):
    return np.random.default_rng(zlib.crc32("|".join(map(str, key)).encode()))


def failed_codes():
    out = []
    for p in sorted(FIELDS.glob("B*.json")):
        if "fail" in json.loads(p.read_text(encoding="utf-8"))["flags"]["status"]:
            out.append(p.stem)
    if set(out) & set(CLEAN):
        raise ValueError("clean sample in the failed list")
    return out


def load_field(code):
    """Gap-filled (nearest) grid of tile vectors in um, 100 um spacing."""
    t = np.load(FIELDS / f"{code}.tiles.npz")
    x, y = t["vote_tx"] - t["vote_tx"].min(), t["vote_ty"] - t["vote_ty"].min()
    g = np.full((y.max() + 1, x.max() + 1, 2), np.nan)
    g[y, x, 0], g[y, x, 1] = t["vote_dx"], t["vote_dy"]
    ix = ndi.distance_transform_edt(np.isnan(g[..., 0]), return_distances=False, return_indices=True)
    return g[tuple(ix)]


def measured(xy, seed, code, fields):
    r = rng("measured", code, seed)
    src = sorted(fields)[r.integers(len(fields))]
    g = fields[src]
    p = (xy - xy.min(0)) / 100 + r.uniform(0, [g.shape[1], g.shape[0]])
    v = np.stack([ndi.map_coordinates(g[..., k], [p[:, 1], p[:, 0]], order=1, mode="grid-wrap")
                  for k in (0, 1)], 1)
    return v, src


def uniform(xy, seed, code, um):
    a = rng("uniform", um, code, seed).uniform(0, 2 * np.pi)
    return np.tile([um * np.cos(a), um * np.sin(a)], (len(xy), 1))


def normalize(Y):
    Y = Y.astype(np.float64)
    return np.log1p(1000 * Y / np.maximum(Y.sum(1, keepdims=True), 1)).astype(np.float32)


def pcc(P, T):
    """Mean per-gene Pearson r; constant truth excluded, constant prediction scores 0."""
    P, T = P - P.mean(0), T - T.mean(0)
    st, sp = np.sqrt((T ** 2).sum(0)), np.sqrt((P ** 2).sum(0))
    ok = st > 1e-6
    r = np.where(sp > 1e-6, (P * T).sum(0) / np.maximum(st * sp, 1e-12), 0.0)
    return float(r[ok].mean())


class Ridge:
    """Donors weighted equally; penalty by inner leave-one-donor-out on the arm's own labels."""

    def __init__(self, Xs, Ys):
        self.S = []
        for X, Y in zip(Xs, Ys):
            w = 1 / len(X)
            self.S.append((w * X.T @ X, w * X.T @ Y, X.mean(0), Y.mean(0)))
        score = np.zeros(len(ALPHAS))
        for k in range(len(Xs)):
            for a, (B, b) in enumerate(self.solve([s for i, s in enumerate(self.S) if i != k])):
                score[a] += pcc(Xs[k] @ B + b, Ys[k])
        self.pick = int(score.argmax())
        self.B, self.b = list(self.solve(self.S))[self.pick]

    @staticmethod
    def solve(S):
        n = len(S)
        A, C, mx, my = (sum(s[i] for s in S) / n for i in range(4))
        A, C = A - np.outer(mx, mx), C - np.outer(mx, my)
        w, V = np.linalg.eigh(A.astype(np.float64))
        VC = V.T @ C
        for a in ALPHAS:
            B = V @ (VC / (w + a / 1e4)[:, None])
            yield B, my - mx @ B

    def predict(self, X):
        return X @ self.B + self.b


class MLP:
    def __init__(self, Xs, Ys, seed=0):
        import torch
        torch.manual_seed(seed)
        X, Y = (torch.from_numpy(np.concatenate(v).astype(np.float32)) for v in (Xs, Ys))
        self.net = torch.nn.Sequential(torch.nn.Dropout(0.2), torch.nn.Linear(X.shape[1], 256),
                                       torch.nn.GELU(), torch.nn.Dropout(0.3),
                                       torch.nn.Linear(256, Y.shape[1]))
        with torch.no_grad():
            self.net[4].bias.copy_(Y.mean(0))
        opt = torch.optim.AdamW(self.net.parameters(), lr=1e-3, weight_decay=0.05)
        for _ in range(15):
            for i in torch.randperm(len(X)).split(256):
                loss = ((self.net(X[i]) - Y[i]) ** 2).mean()
                opt.zero_grad()
                loss.backward()
                opt.step()
        self.net.eval()

    def predict(self, X):
        import torch
        with torch.inference_mode():
            return self.net(torch.from_numpy(X.astype(np.float32))).numpy()


def labels(data, displace, tag):
    """Per sample: (kept feature rows, label matrix, fraction with a changed cell)."""
    out = {}
    for c, d in data.items():
        v = displace(d["he"], c)
        j = pair(d["he"] + v, d["xe"])[d["idx"]]
        keep = j >= 0
        out[c] = (keep, d["Y"][j[keep]], float((j[keep] != d["j"][keep]).mean()), float(keep.mean()),
                  float(np.median(np.hypot(*v[d["idx"]].T))))
    return out


def load():
    genes, data = None, {}
    for c in CLEAN:
        k, h, f = (np.load(OUT / f"{c}.{s}.npz") for s in ("counts", "he", "feat"))
        genes = sorted(k["genes"]) if genes is None else genes
        if sorted(k["genes"]) != genes:
            raise ValueError("gene panels differ")
        j = pair(h["xy"], k["xy"])[f["idx"]]
        if (j < 0).any():
            raise ValueError("clean pairing changed")
        data[c] = dict(X=f["X"], idx=f["idx"], he=h["xy"], xe=k["xy"], j=j,
                       Y=normalize(k["Y"][:, np.argsort(k["genes"])]))
    fields = {c: load_field(c) for c in failed_codes()}
    arms = {("clean", 0): labels(data, lambda xy, c: np.zeros_like(xy), "clean")}
    for s in SEEDS:
        arms["measured", s] = labels(data, lambda xy, c: measured(xy, s, c, fields)[0], "m")
        for um in (2, 5, 8):
            arms[f"uniform{um}", s] = labels(data, lambda xy, c: uniform(xy, s, c, um), "u")
        arms["permuted", s] = {c: (np.ones(len(d["idx"]), bool),
                                   d["Y"][rng("perm", c, s).permutation(d["j"])], 1.0, 1.0, 0.0)
                               for c, d in data.items()}
    return data, arms


_STATE = None


def fit_one(task):
    """One held-out donor, arm and seed; both models. Saved per task so a stopped run resumes."""
    global _STATE
    test, arm, s = task
    dest = OUT / "tasks" / f"{test}.{arm}.{s}.json"
    if dest.exists():
        return
    import torch
    from threadpoolctl import threadpool_limits
    if _STATE is None:
        _STATE = load()
    data, arms = _STATE
    lab = arms[arm, s]
    tr = [c for c in CLEAN if c != test]
    det = np.mean([(data[c]["Y"][data[c]["j"]] > 0).mean(0) for c in tr], 0)
    G = np.sort(np.argsort(-det)[:N_GENES])
    A = np.concatenate([data[c]["X"] for c in tr])
    mu, sd = A.mean(0), A.std(0) + 1e-6
    X = {c: (data[c]["X"] - mu) / sd for c in CLEAN}
    Xs, Ys = [X[c][lab[c][0]] for c in tr], [lab[c][1][:, G] for c in tr]
    torch.set_num_threads(THREADS)
    rows = []
    with threadpool_limits(THREADS):
        for name, cls in (("ridge", Ridge), ("mlp", MLP)):
            m = cls(Xs, Ys)
            P = m.predict(X[test])
            keep, T = lab[test][0], lab[test][1][:, G]
            rows.append(dict(donor=test, arm=arm, seed=s, model=name,
                             test_clean=pcc(P, data[test]["Y"][data[test]["j"]][:, G]),
                             test_same=pcc(P[keep], T), wrong_test=lab[test][2],
                             kept_test=lab[test][3], um_test=lab[test][4],
                             wrong_train=float(np.mean([lab[c][2] for c in tr])),
                             alpha=getattr(m, "pick", None)))
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(rows), encoding="utf-8")
    tmp.replace(dest)


def main(jobs):
    from concurrent.futures import ProcessPoolExecutor
    (OUT / "tasks").mkdir(exist_ok=True)
    tasks = [(t, a, s) for t in CLEAN for a, s in
             [("clean", 0)] + [(a, s) for s in SEEDS for a in
                               ("measured", "uniform2", "uniform5", "uniform8", "permuted")]]
    with ProcessPoolExecutor(jobs) as ex:
        for i, _ in enumerate(ex.map(fit_one, tasks), 1):
            if i % 26 == 0:
                print(i, "of", len(tasks), flush=True)
    rows = [r for t, a, s in tasks
            for r in json.loads((OUT / "tasks" / f"{t}.{a}.{s}.json").read_text(encoding="utf-8"))]
    (OUT / "rows.json").write_text(json.dumps(rows, indent=0), encoding="utf-8")


def report():
    import pandas as pd
    d = pd.DataFrame(json.loads((OUT / "rows.json").read_text(encoding="utf-8")))
    g = d.groupby(["model", "arm", "donor"]).mean(numeric_only=True)
    res = {}
    for m in ("ridge", "mlp"):
        base = g.loc[(m, "clean"), "test_clean"]
        for arm in ("clean", "uniform2", "uniform5", "uniform8", "measured", "permuted"):
            a = g.loc[(m, arm)]
            r = dict(wrong=a["wrong_test"].mean(), kept=a["kept_test"].mean(), clean_r=a["test_clean"].mean(),
                     same_r=a["test_same"].mean())
            for k, col in (("A", "test_clean"), ("B", "test_same")):
                loss = base - a[col]
                bs = rng("boot").integers(0, len(loss), (10000, len(loss)))
                rel = loss.to_numpy()[bs].mean(1) / base.to_numpy()[bs].mean(1)
                r[k] = dict(rel=loss.mean() / base.mean(), mean_of_donor_rel=(loss / base).mean(),
                            ci=np.percentile(rel, [2.5, 97.5]).tolist(), losers=int((loss > 0).sum()))
            res[f"{m}/{arm}"] = r
            print(m, arm, json.dumps(r, default=lambda v: round(float(v), 4)))
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    p = g.loc["ridge"]["test_clean"].unstack(0)
    print(p.round(3))
    print(g.loc["ridge"]["test_same"].unstack(0).round(3))
    print(d[d.model == "ridge"].groupby("arm").alpha.value_counts())


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    report()
