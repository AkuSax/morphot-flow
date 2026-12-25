"""Experiment 2: the real transfer from the 60 HEST sections to the external sections under several target normalizations.

python -B exp2.py calibrate THREADS PART STEP     rows of the HEST sections, leaving each study out: all 8 penalties -> cache/hest
python -B exp2.py new           rows of the external sections, penalties from HEST -> cache/new

Normalizations (targets of public sources, local cells and test cells alike):
  std     log1p(100 c / own panel sum)                       the repository's target
  med     log1p(median panel total x c / own panel sum)
  raw     log1p(c)
  sqrt    sqrt(c)
  core10  denominator = panel genes measured by >= 10 HEST sections (source and target; 100 c / sum)
  core20  the same with >= 20
  inter   source denominator = genes shared with the target panel; target denominator = its genes that any HEST source has
"""
import json
import sys

import numpy as np
import torch

import panel_norm as P
from panel_norm import F, L, centre, corr, halves, zscore

NORMS = ("std", "med", "raw", "sqrt", "core10", "core20", "inter")
BASES = (2, 3, 4, 5, 6, 7)                               # public penalties under which the 300-cell residual is tried when calibrating
CACHE = P.HERE / "cache"


def load_sources():
    """Counts (sparse), feature sums and metadata of the HEST sections."""
    from scipy import sparse
    S = {}
    for i in P.hest_ids():
        s = P.raw_section(i)
        z = centre(s["Z"])
        S[i] = dict(id=i, study=s["study"], genes=s["genes"], col={g: j for j, g in enumerate(s["genes"])}, gram=z.T @ z,
                    Z=s["Z"].to(torch.float32), Y=sparse.csr_matrix(s["Y"]), n=len(z))
        print("source", i, flush=True)
    return S


def denominator(kind, genes, cores, shared=None):
    """Columns of `genes` that make the denominator; None = all."""
    if kind.startswith("core"):
        return P.positions(genes, cores[int(kind[4:])])
    if kind == "inter":
        return P.positions(genes, shared)
    return None


def target_values(Y, kind, denom, cols):
    k = "std" if kind in ("std", "inter") or kind.startswith("core") else kind
    return P.normalize(Y, k, denom, cols)


def public_sums(S, kind, cores, shared=None):
    """{id: gram, cross, col, study} under one normalization. For inter, `shared` is the gene set of the target."""
    out = {}
    for i, s in S.items():
        y = target_values(s["Y"].toarray(), kind, denominator(kind, s["genes"], cores, shared), None)
        z = centre(s["Z"].to(F))
        out[i] = dict(gram=s["gram"], cross=z.T @ zscore(torch.tensor(y).to(F)), col=s["col"], study=s["study"])
    return out


def rows_of(t, S, cores, sums, pen=None):
    """Both halves of one target under every normalization. pen None: calibration (all penalties, no MSE)."""
    study = t["study"]
    union = set()
    for s in S.values():
        if s["study"] != study:
            union.update(s["genes"])
    out = []
    splits = [(h, tr, te) for h, (tr, te) in enumerate(halves(t, "far")) if min(len(tr), len(te)) >= P.MIN_TEST]
    std = {}
    for kind in NORMS:
        T = sums[kind] if kind != "inter" else public_sums(S, "inter", cores, set(t["genes"]))
        T = {j: x for j, x in T.items() if x["study"] != study}
        den = denominator(kind, t["genes"], cores, union)
        for h, tr, te in splits:
            val = lambda Y, r, cols: torch.tensor(target_values(Y[r], kind, den, cols)).to(F)
            B_all, C_all = val(t["B"], te, None), val(t["C"], te, None)
            rel_all = corr(B_all, C_all)
            col = P.positions(t["genes"], union)             # all nominal genes that the public pool measured
            genes = [t["genes"][c] for c in col]
            rel = rel_all[col]
            if kind == "std":
                std[h] = dict(rel=rel, B=B_all[:, col], C=C_all[:, col])
            fixed = std[h]["rel"] >= P.MIN_REL
            own = rel >= P.MIN_REL
            if int(fixed.sum()) < P.MIN_GENES:
                continue
            B, C = B_all[:, col], C_all[:, col]
            y = val(t["Y"], tr, col)
            score = P.Test(t["Z"][te], B, C)
            on_std = P.Test(t["Z"][te], std[h]["B"], std[h]["C"])
            ztr = centre(t["Z"][tr])
            gram, cross = ztr.T @ ztr, ztr.T @ zscore(y)
            W0 = P.home.pooled(T, list(T), genes)             # penalties x features x genes
            Ww = L.solver(gram, cross)
            at = {int(c): k for k, c in enumerate(tr)}
            local = []
            for d in P.draws_of(t["id"], h, tr):
                z = centre(t["Z"][d])
                local.append((z, z.T @ z, zscore(y[[at[int(c)] for c in d]])))

            def adapted(base, k=None):
                total = 0
                for z, A, v in local:
                    rhs = z.T @ (v - z @ W0[base])
                    R = L.solver(A, rhs) if k is None else P.ridge(A, rhs, k)[None]
                    total = total + score(W0[base] + R)
                return total / len(local)

            def pack(v, ref_rel, ref_ok):
                """Means over genes, for one penalty or for all 8 (last axis: genes)."""
                v = v.numpy()
                o, f, r = own.numpy(), ref_ok.numpy(), ref_rel.numpy()
                m = lambda x: np.round(x.mean(-1), 6).tolist()
                d = dict(all_raw=m(v), fixed_raw=m(v[..., f]))
                if o.sum() >= P.MIN_GENES:
                    d.update(own_raw=m(v[..., o]), own_corr=m(v[..., o] / np.sqrt(rel.numpy()[o])))
                return d
            row = dict(id=t["id"], study=study, patient=t["patient"], half=h, norm=kind, n_all=len(genes), n_own=int(own.sum()), n_fixed=int(fixed.sum()),
                       rel_own=float(rel[own].median()) if own.any() else None, size=len(t["genes"]),
                       denom=len(t["genes"]) if den is None else len(den), r={})
            public = score(W0)
            within = score(Ww)
            row["r"]["within"] = pack(within, std[h]["rel"], fixed)
            row["r"]["all_public"] = pack(public, std[h]["rel"], fixed)
            sr = std[h]["rel"][fixed].sqrt()
            for name, W in (("all_public", W0), ("within", Ww)):
                v = on_std(W)[:, fixed]
                row["r"][name].update(on_std_raw=np.round(v.mean(-1).numpy(), 6).tolist(), on_std_corr=np.round((v / sr).mean(-1).numpy(), 6).tolist())
            if pen is None:
                for base in BASES:
                    row["r"][f"adapted_base{base}"] = pack(adapted(base), std[h]["rel"], fixed)
            else:
                p = pen[kind]
                row["r"]["adapted_300"] = pack(adapted(p["all_public"], p["adapted_300"]), std[h]["rel"], fixed)
                weights = dict(within=Ww[p["within"]], all_public=W0[p["all_public"]])
                Btr, Ctr = val(t["B"], tr, col), val(t["C"], tr, col)
                sets = dict(fixed=fixed, own=own)
                for name, W in [*weights.items(), ("adapted_300", None)]:
                    if W is None:                            # mean MSE and R2 of the five local samples
                        got = []
                        for z, A, v in local:
                            Wa = W0[p["all_public"]] + P.ridge(A, z.T @ (v - z @ W0[p["all_public"]]), p["adapted_300"])
                            got.append(P.rescaled(Wa, t["Z"][tr], Btr, Ctr, t["Z"][te], B, C))
                        mse, r2 = (sum(x[k] for x in got) / len(got) for k in (0, 1))
                    else:
                        mse, r2 = P.rescaled(W, t["Z"][tr], Btr, Ctr, t["Z"][te], B, C)
                    for sn, ok in sets.items():
                        if int(ok.sum()) >= P.MIN_GENES:
                            row["r"][name].update({f"{sn}_r2": float(r2[ok].mean()), f"{sn}_mse": float(mse[ok].mean()), f"{sn}_r2_median": float(r2[ok].median())})
            out.append(row)
    return out


def penalties():
    """Per normalization, chosen on HEST like confirm.penalties: flat mean over halves of the noise-corrected r on its own reliable genes."""
    rows = [r for p in sorted((CACHE / "hest").glob("*.json")) for r in json.loads(p.read_text())]
    if {r["id"] for r in rows} != set(P.hest_ids()):
        raise ValueError("calibration is not complete")
    out = {}
    for kind in NORMS:
        R = [r for r in rows if r["norm"] == kind and "own_corr" in r["r"]["within"]]
        mean = lambda arm: np.mean([r["r"][arm]["own_corr"] for r in R], 0)
        base = int(mean("all_public").argmax())
        if base not in BASES:
            raise ValueError("public penalty outside the tried bases")
        out[kind] = dict(within=int(mean("within").argmax()), all_public=base, adapted_300=int(mean(f"adapted_base{base}").argmax()), rows=len(R))
    return out


def main(mode, part=0, step=1):
    cores = {k: P.core_genes([[str(g) for g in np.load(P.home.X / f"{i}.cells.npz")["genes"]] for i in P.hest_ids()], k) for k in (10, 20)}
    pen = None
    if mode == "new":
        pen = penalties()
        print(pen, flush=True)
        (CACHE / f"penalties.{part}").write_text(json.dumps(pen))
        (CACHE / f"penalties.{part}").replace(CACHE / "penalties.json")
    out = CACHE / mode.replace("calibrate", "hest")
    out.mkdir(parents=True, exist_ok=True)
    ids = P.hest_ids() if mode == "calibrate" else P.external_ids()
    todo = [i for i in ids[part::step] if not (out / f"{i}.json").exists()]
    if not todo:
        return
    S = load_sources()
    sums = {k: public_sums(S, k, cores) for k in NORMS if k != "inter"}
    for i in todo:
        rows = rows_of(P.raw_section(i), S, cores, sums, pen)
        (out / f"{i}.tmp").write_text(json.dumps(rows))
        (out / f"{i}.tmp").replace(out / f"{i}.json")
        print("done", i, len(rows), flush=True)
    print(mode, "done", flush=True)


if __name__ == "__main__":
    torch.set_num_threads(int(sys.argv[2]) if len(sys.argv) > 2 else 6)
    main(sys.argv[1], *(int(v) for v in sys.argv[3:5]))
