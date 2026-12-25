"""python run_bio.py prep PART N | run new|hest PART N | local new|hest PART N | sham ID ...    (from the repository root: .\\run.ps1 python explore/v2/a4_biology/run_bio.py ...)"""
import json
import sys
import time
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "vm")]


def prep(part, n):
    """Labels of every section, and public weights of every pool for the genes that its sections measured. The only step that needs the 0.4 GB of HEST sums."""
    import numpy as np
    import confirm
    import home
    import shift
    from final import new_ids
    from stats import units
    T, C = home.sums("uni2h_56"), HERE / "cache"
    U, meta = units(T), {}
    if any("250346" in t["study"] for t in T.values()):
        raise SystemExit("sealed study")
    names = {u: k for k, u in enumerate(sorted(set(U.values())))}
    for i in home.IDS:
        meta[i] = dict(new=False, unit=U[i], patient=T[i]["patient"] or i, organ=T[i]["organ"], study=T[i]["study"], pool=str(names[U[i]]), seed=home.IDS.index(i))
    for i in new_ids():
        d = json.loads((confirm.NEW / f"x/{i}.json").read_text())
        meta[i] = dict(new=True, unit=d["study"], patient=f"{d['study']}|{d['patient']}", organ=d["organ"], study=d["study"], pool="new", seed=[zlib.crc32(i.encode()), 9])
    (C / "meta.json").write_text(json.dumps(meta, indent=1)) if part == 0 else None
    for u, k in [("none", "new"), *names.items()][part::n]:
        if (C / f"public_{k}.npz").exists():
            continue
        pool = {j: t for j, t in T.items() if U[j] != u}
        genes = sorted({g for t in pool.values() for g in t["col"]} & (set.union(*(set(T[j]["col"]) for j in T if U[j] == u)) if u != "none" else {g for t in T.values() for g in t["col"]}))
        np.savez(C / f"public_{k}.npz", W=shift.pooled_one(pool, genes).numpy(), genes=genes, titles=[len({t["study"] for t in pool.values() if g in t["col"]}) for g in genes])
        print(k, u[:40], len(pool), len(genes), flush=True)


def run(kind, part, n):
    import bio_eval as E
    out = HERE / "cache/out"
    out.mkdir(exist_ok=True)
    ids = [i for i, m in E.META.items() if m["new"] == (kind == "new")]
    for i in ids[part::n]:
        if not (out / f"{i}.json").exists():
            t = time.time()
            d = E.section(i)
            (out / f"{i}.json").write_text(json.dumps(d))
            print(i, d["organ"], "halves", len(d["halves"]), "repeat", [f"{h['repeat']:.0e}" for h in d["halves"]], round(time.time() - t, 1), "s", flush=True)


def local(kind, part, n):
    """E2 inside 500 um blocks, post hoc."""
    import numpy as np
    import bio_eval as E
    import ontology as O
    out = HERE / "cache/local"
    out.mkdir(exist_ok=True)
    for i in [i for i, m in E.META.items() if m["new"] == (kind == "new")][part::n]:
        if (out / f"{i}.json").exists():
            continue
        s, z0, rows = E.Section(i), np.load(HERE / f"cache/regions/{i}.npz"), []
        for h, (tr, te) in enumerate(s.halves()):
            if f"{h}|genes" not in z0:
                continue
            B, C = (s.dense(a, te, slice(None)) for a in "BC")
            free = np.flatnonzero((E.corr(B, C) >= E.MIN_REL) & ~np.isin(s.names, list(O.HELD_OUT)))
            lab = E.drop_small(E.assign(s.Y[te][:, s.pub], s.names), 50)
            block = np.unique(np.floor(s.um[te] / 500).astype(int), axis=0, return_inverse=True)[1].ravel()
            group = E.drop_small(np.where(lab >= 0, block * 3 + lab, -1), 10)
            if (group >= 0).sum() < 300:
                continue
            zt, near = s.Z[te] - s.Z[te].mean(0), E.candidates(s, h, tr)[1]
            P = {a: [(zt @ w).astype(np.float32) for w in v] for a, v in E.weights(s, tr, near, z0, h, free).items()}
            w = E.within(P, B[:, free], C[:, free], group, np.arange(len(free)))
            if w:
                rows.append(dict(half=h, cells=int((group >= 0).sum()), groups=len(np.unique(group)) - 1, genes=len(w["genes"]), **{x: {a: float(v.mean()) for a, v in w[x].items()} for x in ("total", "within")}))
        (out / f"{i}.json").write_text(json.dumps(rows))
        print(i, [(r["cells"], r["groups"], r["genes"]) for r in rows], flush=True)


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "prep":
        prep(int(a[2]), int(a[3]))
    elif a[1] == "run":
        run(a[2], int(a[3]), int(a[4]))
    elif a[1] == "local":
        local(a[2], int(a[3]), int(a[4]))
    elif a[1] == "sham":
        import bio_eval as E
        out = HERE / "cache/sham"
        out.mkdir(exist_ok=True)
        for i in a[2:]:
            (out / f"{i}.json").write_text(json.dumps(E.section(i, sham=True)))
