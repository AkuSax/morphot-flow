"""Cached results against plain NumPy: own normalization, own normal equations, np.corrcoef.

python -B numpy_check.py [TARGET] [GENES]     needs cache/exp1, cache/new and cache/penalties.json; prints and writes cache/numpy_check.json

The count split and the spatial halves are taken from the loaders (test_panel_norm.py checks them against the repository's).
"""
import json
import sys

import numpy as np

import panel_norm as P
import exp1

CACHE = P.HERE / "cache"


def log_norm(Y, den):
    total = Y[:, den].sum(1, dtype=np.float64)
    return np.log1p(100 * Y / np.maximum(total, 1)[:, None]).astype(np.float32).astype(np.float64)


def standard(v):
    v = v - v.mean(0)
    return v / np.maximum(np.sqrt((v * v).mean(0)), 1e-6)


def score(pred, B, C, rel_min=.10):
    r, keep = [], []
    for k in range(pred.shape[1]):
        c = lambda x, y: np.corrcoef(x, y)[0, 1] if x.std() * y.std() > 0 else 0.0
        rel = c(B[:, k], C[:, k])
        keep.append(rel >= rel_min)
        r.append((c(pred[:, k], B[:, k]) + c(pred[:, k], C[:, k])) / 2)
    return np.array(r), np.array(keep)


def check_exp1(i="NB01"):
    """Design A, full -> immune: matched and mismatch of both halves."""
    s = P.raw_section(i)
    lists = {j: exp1.genes_of(j) for j in P.hest_ids() + P.external_ids()}
    coverage = {}
    for g in lists.values():
        for x in g:
            coverage[x] = coverage.get(x, 0) + 1
    G, a, _ = exp1.panels_of(i, s["genes"], coverage, exp1.catalog(), exp1.lineage())
    col = {g: j for j, g in enumerate(s["genes"])}
    e = sorted(col[g] for g in G)
    full, sub = sorted(col.values()), sorted(col[g] for g in a["immune"])
    stored = [r for r in json.loads((CACHE / f"exp1/{i}.json").read_text()) if (r["design"], r["train"], r["test"]) == ("A", "full", "immune")]
    Z, worst = s["Z"].numpy(), 0.0
    for r, (tr, te) in zip(stored, P.halves(s, "far")):
        ztr, zte = Z[tr] - Z[tr].mean(0), Z[te] - Z[te].mean(0)
        inv = ztr.T @ ztr + 10.0 ** (exp1.PEN + 1) * np.eye(512)
        B, C = log_norm(s["B"][te], sub)[:, e], log_norm(s["C"][te], sub)[:, e]
        for key, den in (("matched", sub), ("mismatch", full)):
            W = np.linalg.solve(inv, ztr.T @ standard(log_norm(s["Y"][tr], den)[:, e]))
            v, ok = score(zte @ W, B, C)
            worst = max(worst, abs(v[ok].mean() - r["m"][key]["r_raw"]))
    return worst


def check_exp2(i, n_genes, pen):
    """Public model of std, raw, core10 and inter for some genes of one external target."""
    s = P.raw_section(i)
    S = [P.raw_section(j) for j in P.hest_ids()]
    core = P.core_genes([x["genes"] for x in S], 10)
    union = {g for x in S for g in x["genes"]}
    stored = {(r["norm"], r["half"]): r for r in json.loads((CACHE / f"new/{i}.json").read_text())}
    Z, worst, out = s["Z"].numpy(), 0.0, {}
    half = P.halves(s, "far")
    col = [j for j, g in enumerate(s["genes"]) if g in union]
    genes = [s["genes"][j] for j in col]

    def values(x, rows, kind, names):
        cols = [x["genes"].index(g) for g in names]
        Y = x[rows[0]][rows[1]] if rows[1] is not None else x[rows[0]]
        if kind == "raw":
            return np.log1p(Y[:, cols]).astype(np.float32).astype(np.float64)
        keep = dict(std=set(x["genes"]), core10=core, inter=union if x is s else set(s["genes"]))[kind]
        den = [j for j, g in enumerate(x["genes"]) if g in keep]
        return log_norm(Y, den)[:, cols]
    for kind in ("std", "raw", "core10", "inter"):
        a = pen[kind]["all_public"]
        k = np.random.default_rng(3).permutation(len(genes))[:n_genes]
        names = [genes[j] for j in k]
        G = {g: 0 for g in names}
        X = {g: 0 for g in names}
        for x in S:
            if x["study"] == s["study"]:
                continue
            have = [g for g in names if g in x["genes"]]
            if not have:
                continue
            z = x["Z"].numpy()
            z = z - z.mean(0)
            gram, cross = z.T @ z, z.T @ standard(values(x, ("Y", None), kind, have))
            for q, g in enumerate(have):
                G[g], X[g] = G[g] + gram, X[g] + cross[:, q]
        for h, (tr, te) in enumerate(half):
            W = np.stack([np.linalg.solve(G[g] + 10.0 ** (a + 1) * np.eye(512), X[g]) for g in names], 1)
            zte = Z[te] - Z[te].mean(0)
            B, C = values(s, ("B", te), kind, names), values(s, ("C", te), kind, names)
            v, _ = score(zte @ W, B, C)
            # The cache holds means over genes, so compare the same mean: recompute it from the module for these genes.
            got = module_public(s, kind, te, names, a)
            worst = max(worst, float(np.abs(got - v).max()))
            out[f"{kind}|{h}"] = float(v.mean())
        print(kind, "largest difference so far", worst, flush=True)
    return worst


def module_public(s, kind, te, names, a):
    """The same per-gene numbers from exp2's own functions."""
    import torch
    import exp2
    if not hasattr(module_public, "S"):
        module_public.S = exp2.load_sources()
        module_public.cores = {k: P.core_genes([x["genes"] for x in module_public.S.values()], k) for k in (10, 20)}
        module_public.sums = {}
    S, cores = module_public.S, module_public.cores
    key = kind if kind != "inter" else (kind, s["id"])
    if key not in module_public.sums:
        module_public.sums[key] = exp2.public_sums(S, kind, cores, set(s["genes"]))
    T = {j: x for j, x in module_public.sums[key].items() if x["study"] != s["study"]}
    union = {g for x in S.values() for g in x["genes"]}
    den = exp2.denominator(kind, s["genes"], cores, union)
    cols = np.array([s["genes"].index(g) for g in names])
    val = lambda Y: torch.tensor(exp2.target_values(Y[te], kind, den, cols)).to(P.F)
    W = P.home.pooled(T, list(T), names)
    return P.Test(s["Z"][te], val(s["B"]), val(s["C"]))(W[a]).numpy()


def main(i="NB01", n_genes=25):
    pen = json.loads((CACHE / "penalties.json").read_text())
    out = dict(target=i, genes=int(n_genes), exp1_full_to_immune=check_exp1(i), exp2_public=check_exp2(i, int(n_genes), pen))
    print(out)
    (CACHE / "numpy_check.json").write_text(json.dumps(out))
    if max(out["exp1_full_to_immune"], out["exp2_public"]) > 1e-5:
        raise SystemExit("NumPy disagrees")


if __name__ == "__main__":
    main(*sys.argv[1:3])
