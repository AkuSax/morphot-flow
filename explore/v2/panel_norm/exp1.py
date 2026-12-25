"""Experiment 1: same cells, same images, same genes, same spatial halves; only the normalization panel changes.

python -B exp1.py THREADS PART STEP     every section with more than 1,000 genes (HEST and external); one JSON per section in cache/exp1

For each half: a ridge on the train half with targets normalized by panel P_train, scored on the test half against targets
normalized by P_test. "matched" is P_train = P_test. "mismatch" differs in P_train only. "calibrated" adds the residual ridge of 300
train-half cells labelled in P_test units. Design A forces one gene set G_eval into every panel; design B uses real panels as they are.
"""
import json
import sys
import zlib

import numpy as np
import torch

import panel_norm as P
from panel_norm import F, centre, corr, halves, zscore

OUT = P.HERE / "cache/exp1"
WIDE, N_FIX, SIZE, SEEDS = 1000, 100, 350, 5
PEN = 4                                                  # H19: penalty index of `within` and of the 300-cell residual
CATALOG_IDS = ("TENX191", "NCBI784", "TENX118", "TENX190", "TENX147", "TENX138", "TENX122", "NCBI885", "ND01", "NG01", "NI01")


def genes_of(i):
    X = (P.confirm.NEW / "x") if i not in P.home.IDS else P.home.X
    return [str(g) for g in np.load(X / f"{i}.cells.npz")["genes"]]


def catalog():
    """Gene lists of real smaller panels (no expression), near-duplicates dropped."""
    out = {}
    for i in CATALOG_IDS:
        g = set(genes_of(i))
        if all(len(g & h) / len(g | h) < .95 for h in out.values()):
            out[i] = g
    return out


def lineage():
    sys.path.insert(0, str(P.ROOT / "explore/v2/a4_biology"))
    from ontology import LEAF
    pick = lambda *k: {g for q in k for g in LEAF[q]}
    return dict(immune=pick("T/NK", "B/plasma", "Myeloid", "Checkpoint/activation", "Cytokine/interferon"),
                epithelial=pick("Epithelial", "Breast", "Lung", "Skin", "Kidney", "Proliferation"),
                stromal=pick("Fibroblast/mural", "ECM/fibrosis", "EMT/TGF-beta", "Endothelial"))


def panels_of(i, genes, coverage, real, kinds):
    """Design A panels (all contain fixed G), and the real panels as they are. Sets of gene names."""
    G = set(sorted(genes, key=lambda g: (-coverage.get(g, 0), g))[:N_FIX])
    rest = sorted(set(genes) - G)
    a = {"full": set(genes)}
    for k in range(SEEDS):
        rng = np.random.default_rng([zlib.crc32(i.encode()), 31, k])
        a[f"random{k}"] = G | set(rng.choice(rest, SIZE - len(G), replace=False).tolist())
    for name, marks in kinds.items():
        rng = np.random.default_rng([zlib.crc32(i.encode()), 32, len(name)])
        first = [g for g in rest if g in marks][: SIZE - len(G)]
        other = [g for g in rest if g not in marks]
        a[name] = G | set(first) | set(rng.choice(other, SIZE - len(G) - len(first), replace=False).tolist())
    b = {}
    for r, g in real.items():
        a[f"real_{r}"] = G | (g & set(genes))
        if r != i and len(g & set(genes)) >= 50:
            b[r] = g & set(genes)
    return G, a, b


def pairs_a(panels):
    subs = [k for k in panels if k != "full"]
    out = [("full", s) for s in subs] + [(s, "full") for s in subs]
    for x, y in (("immune", "epithelial"), ("epithelial", "stromal"), ("immune", "stromal"), ("random0", "random1")):
        out += [(x, y), (y, x)]
    return out


def pairs_b(panels):
    names = [k for k in panels if k != "full"]
    ring = [(x, names[(k + 1) % len(names)]) for k, x in enumerate(names)] if len(names) > 1 else []
    return [("full", s) for s in names] + [(s, "full") for s in names] + ring


def one(i, coverage, real, kinds):
    s = P.raw_section(i)
    genes = s["genes"]
    G, a, b = panels_of(i, genes, coverage, real, kinds)
    col = {g: j for j, g in enumerate(genes)}
    ix = lambda names: np.array(sorted(col[g] for g in names), dtype=np.int64)
    rows = []
    for h, (tr, te) in enumerate(halves(s, "far")):
        if min(len(tr), len(te)) < P.MIN_TEST:
            continue
        ztr = centre(s["Z"][tr])
        gram = ztr.T @ ztr
        eye = torch.eye(512, dtype=F)
        chol = lambda A: torch.linalg.cholesky(A + float(P.L.ALPHAS[PEN]) * eye)
        fac = chol(gram)
        local = []
        at = {int(c): k for k, c in enumerate(tr)}
        for d in P.draws_of(i, h, tr):
            z = centre(s["Z"][d])
            local.append((z, chol(z.T @ z), [at[int(c)] for c in d]))
        parts = dict(y_tr=(s["Y"], tr), y_te=(s["Y"], te), b_tr=(s["B"], tr), b_te=(s["B"], te), c_tr=(s["C"], tr), c_te=(s["C"], te))
        parts = {k: M[r] for k, (M, r) in parts.items()}
        total, part, memo = {}, {}, {}

        def val(which, panel, names_key, e):
            """log1p(100 c / panel total) of the eval genes, from cached totals."""
            if (which, panel) not in total:
                d = ix(panel[1])
                total[which, panel] = parts[which].take(d, axis=1).sum(1, dtype=np.int64)
            if (which, names_key) not in part:
                part[which, names_key] = parts[which].take(e, axis=1)
            return torch.tensor(np.log1p(100 * part[which, names_key] / np.maximum(total[which, panel], 1)[:, None]).astype(np.float32)).to(F)

        for design, panels, pairs in (("A", a, pairs_a(a)), ("B", {"full": set(genes), **b}, pairs_b({"full": set(genes), **b}))):
            for train, test in pairs:
                names = G if design == "A" else panels[train] & panels[test]
                e = ix(names)
                if len(e) < P.MIN_GENES:
                    continue
                key = e.tobytes()
                Ptr_, Pte_ = (train, frozenset(panels[train])), (test, frozenset(panels[test]))
                if (test, key) not in memo:                      # everything that depends on the test panel only
                    B, C = val("b_te", Pte_, key, e), val("c_te", Pte_, key, e)
                    rel = corr(B, C)
                    ok = rel >= P.MIN_REL
                    if int(ok.sum()) < P.MIN_GENES:
                        memo[test, key] = None
                    else:
                        m = dict(test=P.Test(s["Z"][te], B, C), B=B, C=C, rel=rel, ok=ok, ytr=val("y_tr", Pte_, key, e),
                                 yte=val("y_te", Pte_, key, e), Btr=val("b_tr", Pte_, key, e), Ctr=val("c_tr", Pte_, key, e))
                        W = torch.cholesky_solve(ztr.T @ zscore(m["ytr"]), fac)
                        total_w = 0
                        v = [zscore(m["ytr"][k]) for _, _, k in local]
                        for (z, Fz, _), y in zip(local, v):
                            total_w = total_w + m["test"](W + torch.cholesky_solve(z.T @ (y - z @ W), Fz))
                        mse, r2 = P.rescaled(W, s["Z"][tr], m["Btr"], m["Ctr"], s["Z"][te], B, C)
                        m.update(W=W, v=v, matched=m["test"](W), calibrated_matched=total_w / len(local), ex=(mse, r2))
                        memo[test, key] = m
                m = memo[test, key]
                if m is None:
                    continue
                test_, B, C, rel, ok = m["test"], m["B"], m["C"], m["rel"], m["ok"]
                Wx = torch.cholesky_solve(ztr.T @ zscore(val("y_tr", Ptr_, key, e)), fac)
                total_x = 0
                for (z, Fz, _), y in zip(local, m["v"]):
                    total_x = total_x + test_(Wx + torch.cholesky_solve(z.T @ (y - z @ Wx), Fz))
                got = dict(matched=m["matched"], mismatch=test_(Wx), calibrated=total_x / len(local), calibrated_matched=m["calibrated_matched"])
                extra = dict(matched=m["ex"], mismatch=P.rescaled(Wx, s["Z"][tr], m["Btr"], m["Ctr"], s["Z"][te], B, C))
                root = rel[ok].sqrt()
                out = {k: dict(r_all=float(v.mean()), r_raw=float(v[ok].mean()), r_corr=float((v[ok] / root).mean())) for k, v in got.items()}
                for k, (mse, r2) in extra.items():
                    out[k].update(mse=float(mse[ok].mean()), r2=float(r2[ok].mean()))
                rows.append(dict(id=i, study=s["study"], half=h, design=design, train=train, test=test, n_genes=len(e), n_reliable=int(ok.sum()),
                                 size_train=len(panels[train]), size_test=len(panels[test]),
                                 label_agreement=float(corr(val("y_te", Ptr_, key, e), m["yte"])[ok].mean()), rel=float(rel[ok].median()), m=out))
    return rows


def main(part=0, step=1):
    OUT.mkdir(parents=True, exist_ok=True)
    ids = P.hest_ids() + P.external_ids()
    lists = {i: genes_of(i) for i in ids}
    coverage = {}
    for g in lists.values():
        for x in g:
            coverage[x] = coverage.get(x, 0) + 1
    real, kinds = catalog(), lineage()
    print("catalog panels", {k: len(v) for k, v in real.items()}, flush=True)
    for i in [i for i in ids if len(lists[i]) > WIDE][part::step]:
        if (OUT / f"{i}.json").exists():
            continue
        rows = one(i, coverage, real, kinds)
        (OUT / f"{i}.tmp").write_text(json.dumps(rows))
        (OUT / f"{i}.tmp").replace(OUT / f"{i}.json")
        print(i, len(rows), flush=True)
    print("exp1 done", flush=True)


if __name__ == "__main__":
    torch.set_num_threads(int(sys.argv[1]) if len(sys.argv) > 1 else 6)
    main(*(int(v) for v in sys.argv[2:4]))
