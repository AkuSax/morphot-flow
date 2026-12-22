"""H19, the confirmation: new sections against the 60 HEST sections, every choice fixed on HEST. Runs at home.

python confirm.py check N                     the same code on N HEST sections against the stored H12 rows
python confirm.py numpy ID ...                the five-draw route of HEST sections, both halves, written out in plain NumPy
python confirm.py calibrate PART [FIRST STEP] rows of all HEST sections, leaving each study out, to fix one penalty per arm
python confirm.py project FEATURES            raw UNI2-h features of new sections -> the 512 HEST components
python confirm.py inputs                      lists every file and choice the test depends on, with checksums, for the card
python confirm.py run                         scores all sections that passed gate.py, once, if the card is frozen on exactly these inputs
python confirm.py secondary                   the analyses the card promises whatever the outcome; needs a finished run

No choice sees test RNA: the public model that 300 cells correct is the one with the HEST penalty, the residual penalty is the HEST one,
and the cells are drawn from the section name alone, five times. H12 picked the public penalty on the local cells and drew once.
"""
import hashlib
import json
import sys
import time
import zlib
from pathlib import Path

import numpy as np
import torch

import home
import ladder as L
from ladder import F, centre, corr, halves, solver, zscore

NEW = home.HOME.parent / "new"
NS, DRAWS, START = (30, 100, 300, 1000, 3000), 5, 5         # START: index of the all_public penalty over all HEST rows of H12
ENC = "uni2h_56"
ARMS = ("within", "all_public", "diag", "coral", *(f"adapted_{n}" for n in NS))


def penalties(rows=None):
    """Best penalty of every arm over all HEST rows, as gap.table chooses it on other studies."""
    rows = rows or sum((json.loads(p.read_text()) for p in sorted((home.HOME.parent / "paper").glob("calibrate_*.json"))), [])
    if {r["id"] for r in rows} != set(home.IDS) or len({(r["id"], r["half"]) for r in rows}) != len(rows):
        raise ValueError("calibration is not complete")
    pen = {a: int(np.mean([r["r"][a] for r in rows if a in r["r"]], 0).argmax()) for a in ARMS}
    if pen["all_public"] != START:
        raise ValueError("the public penalty that 300 cells correct is not the best one on HEST")
    return pen


def root(M, power, eps=1e-2):
    w, U = torch.linalg.eigh(M + eps * M.diagonal().mean() * torch.eye(len(M), dtype=F))
    return (U * w.clamp_min(1e-12) ** power) @ U.T


def aligned(T, s, kind):
    """Public sums moved to this section's feature spread (diag) or covariance (coral). Uses its images, never its RNA."""
    z = centre(s["Z"])
    cov = z.T @ z / len(z)
    out = {}
    for j, t in T.items():
        c = t["gram"] / t["n"]
        if kind == "diag":
            r = (cov.diagonal() / c.diagonal()).sqrt()
            out[j] = dict(t, gram=t["gram"] * r * r[:, None], cross=t["cross"] * r[:, None])
        else:
            M = root(c, -0.5) @ root(cov, 0.5)
            out[j] = dict(t, gram=M.T @ t["gram"] @ M, cross=M.T @ t["cross"])
    return out


def one(s, T, arms=ARMS, h12=None):
    """Rows for both halves of a section. T holds the sums of the public sections, none of this study.

    h12: seed of the old procedure (penalty of the public model chosen on the local cells, one draw), for check() only.
    """
    rows, who = [], list(T)
    old = np.random.default_rng(h12)
    measured = {g for t in T.values() for g in t["col"]}
    moved = {k: aligned(T, s, k) for k in ("diag", "coral") if k in arms}
    for h, (tr, te) in enumerate(halves(s, "far")):
        if min(len(te), len(tr)) < L.MIN_TEST:
            continue
        rng = np.random.default_rng([zlib.crc32(s["id"].encode()), h])
        draws = [rng.permutation(tr) for _ in range(DRAWS)]            # drawn before anything is known about the test RNA
        rel = corr(s["B"][te].to(F), s["C"][te].to(F))
        good = [g for g, r in zip(s["genes"], rel.tolist()) if r >= L.MIN_REL and g in measured]
        if len(good) < L.MIN_GENES:
            continue
        col = [s["col"][g] for g in good]
        rt, Z = rel[col].sqrt(), centre(s["Z"][te])
        B, C, y = s["B"][te][:, col].to(F), s["C"][te][:, col].to(F), s["y"][:, col].to(F)

        def score(W):
            P = Z @ W
            return ((corr(P, B) + corr(P, C)) / 2 / rt).mean(1).tolist()
        W0 = home.pooled(T, who, good)
        r = {"within": score(L.fit([(s, tr)], good)), "all_public": score(W0)}
        r.update({k: score(home.pooled(t, who, good)) for k, t in moved.items()})
        if h12 is not None:
            draws = [old.permutation(tr)]
        for n in NS:
            if n <= len(tr) and f"adapted_{n}" in arms:
                got = []
                for p in draws:
                    z, v = centre(s["Z"][p[:n]]), zscore(y[p[:n]])
                    k = START if h12 is None else int(corr(z @ W0, v).mean(1).argmax())
                    got.append(score(W0[k] + solver(z.T @ z, z.T @ (v - z @ W0[k]))))
                r[f"adapted_{n}"] = np.mean(got, 0).tolist()
        rows.append(dict(id=s["id"], study=s["study"], patient=s["patient"], organ=s["organ"], half=h, genes=good, rel=float(rel[col].median()),
                         n_train=len(tr), n_test=len(te), r=r))
    return rows


def new_section(i, enc=ENC):
    """home.section for the new data, seeded by the section name."""
    from scipy import sparse
    X = NEW / "x"
    info, z = json.loads((X / f"{i}.json").read_text()), np.load(X / f"{i}.cells.npz")
    keep = ~z["dense"]
    Y = sparse.load_npz(X / f"{i}.counts.npz")[np.flatnonzero(keep)].toarray()
    B = np.random.default_rng([zlib.crc32(i.encode()), 9]).binomial(Y, 0.5)
    s = dict(id=i, study=info["study"], organ=info["organ"], um=z["um"][keep], genes=[str(g) for g in z["genes"]], patient=f"{info['study']}|{info['patient']}",
             Z=torch.tensor(np.load(NEW / f"features/{enc}/{i}.npy")[keep]).to(F), y=torch.tensor(L.scale(Y)),
             B=torch.tensor(L.scale(B)), C=torch.tensor(L.scale(Y - B)))
    s["col"] = {g: j for j, g in enumerate(s["genes"])}
    return s


def table(rows, pen):
    """Study means: halves, sections, patients, studies. The penalty of each arm comes from HEST."""
    out = {}
    for a in ARMS:
        tree = {}
        for r in rows:
            if a in r["r"]:
                tree.setdefault(r["study"], {}).setdefault(r["patient"], {}).setdefault(r["id"], []).append(r["r"][a][pen[a]])
        out[a] = {u: float(np.mean([np.mean([np.mean(h) for h in p.values()]) for p in ps.values()])) for u, ps in tree.items()}
    return out


def signflip(d):
    """One-sided exact test that the mean of d is above zero."""
    d = np.asarray(d, float)
    signs = 1 - 2 * ((np.arange(2 ** len(d))[:, None] >> np.arange(len(d))) & 1)
    return float((signs @ d >= d.sum() - 1e-12).mean())


def metrics(t):
    """The frozen rule uses the first six numbers. The rest is secondary."""
    ss = sorted(u for u in t["within"] if all(u in t[a] for a in ("all_public", "diag", "coral", "adapted_300")))
    v = {a: np.array([t[a][u] for u in ss]) for a in ("within", "all_public", "diag", "coral", "adapted_300")}
    if not all(np.isfinite(x).all() for x in v.values()):
        raise ValueError("a score is not finite")

    def ratio(k):
        w, p, d, c, a = (x[k].mean() for x in v.values())
        return dict(within_over_public=float(w / p), local_300_closes=float((a - p) / (w - p)), diag_closes=float((d - p) / (w - p)), coral_closes=float((c - p) / (w - p)))
    every = np.arange(len(ss))
    loo = [ratio(np.delete(every, k)) for k in every] if len(ss) > 2 else []
    return dict(studies=len(ss), gap=float((v["within"] - v["all_public"]).mean()), **ratio(every), local_300_beats_public_p=signflip(v["adapted_300"] - v["all_public"]),
                within_beats_public_p=signflip(v["within"] - v["all_public"]), within_beats_public_frac=float((v["within"] > v["all_public"]).mean()),
                leave_one_study_out={k: [min(x[k] for x in loo), max(x[k] for x in loo)] for k in loo[0]} if loo else {},
                r={a: float(x.mean()) for a, x in v.items()}, by_study={u: {a: float(v[a][k]) for a in v} for k, u in enumerate(ss)})


def check(n):
    """Must repeat the stored GPU rows of H12, and the correlation must equal plain NumPy."""
    old, worst = json.loads((home.HOME / "runs/H12.rows.json").read_text()), {}
    T = home.sums("uni2h_56")
    for i in home.IDS[:: max(len(home.IDS) // n, 1)]:
        s = home.section(i, "uni2h_56")
        for r in one(s, {j: t for j, t in T.items() if t["study"] != s["study"]}, h12=2000 + home.IDS.index(i)):
            o = next(q for q in old if q["id"] == i and q["half"] == r["half"])
            for a, v in r["r"].items():
                worst[a] = max(worst.get(a, 0), float(np.abs(np.array(v) - o["r"][a]).max()))
        print(i, {a: round(v, 6) for a, v in worst.items()}, flush=True)
    rng = np.random.default_rng(0)
    P, Q = rng.normal(size=(50, 7)), rng.normal(size=(50, 7))
    plain = np.array([np.corrcoef(P[:, k], Q[:, k])[0, 1] for k in range(7)])
    print("corr against NumPy", float(np.abs(corr(torch.tensor(P), torch.tensor(Q)).numpy() - plain).max()))
    from itertools import product
    d = rng.normal(.3, 1, 8)
    print("sign flip against loop", signflip(d), np.mean([np.dot(q, d) >= d.sum() - 1e-12 for q in product((1, -1), repeat=8)]))
    if max(worst.values()) > 2e-5:
        raise ValueError("does not repeat H12")


def calibrate(out, ids):
    T, rows = home.sums(ENC), []
    for i in ids:
        s = home.section(i, ENC)
        rows += one(s, {j: t for j, t in T.items() if t["study"] != s["study"]})
        print(i, flush=True)
    Path(out).write_text(json.dumps(rows))


def project(feats):
    b = np.load(home.HOME / f"features/{ENC}/basis.npz")
    out = NEW / f"features/{ENC}"
    out.mkdir(parents=True, exist_ok=True)
    for p in sorted(Path(feats).glob("N*.npy")):
        np.save(out / p.name, ((np.load(p).astype(np.float64) - b["mean"]) / b["sd"] @ b["V"]).astype(np.float16))


def numpy_check(ids):
    """Rows of calibrate_*.json again with nothing but NumPy: own normal equations per gene, np.corrcoef, loops over genes and draws."""
    pen = penalties()
    stored = {(r["id"], r["half"]): r for p in (home.HOME.parent / "paper").glob("calibrate_*.json") for r in json.loads(p.read_text())}
    raw = lambda t: {k: (v.numpy() if hasattr(v, "numpy") else v) for k, v in t.items()}
    T = {j: raw(t) for j, t in home.sums(ENC).items()}
    c = lambda x, y: np.corrcoef(x, y)[0, 1]
    std = lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)
    for i in ids:
        s = home.section(i, ENC)
        Z, B, C, y, um = s["Z"].numpy(), s["B"].numpy().astype(float), s["C"].numpy().astype(float), s["y"].numpy().astype(float), s["um"]
        pool = {j: t for j, t in T.items() if t["study"] != s["study"]}
        ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
        cut, worst = np.median(um[:, ax]), {}
        low, high = np.flatnonzero(um[:, ax] < cut - 100), np.flatnonzero(um[:, ax] > cut + 100)
        zc = Z - Z.mean(0)
        spread = zc.var(0)
        for h, (tr, te) in enumerate(((low, high), (high, low))):
            if (i, h) not in stored:
                continue
            old, eye = stored[i, h], np.eye(512)
            rng = np.random.default_rng([zlib.crc32(i.encode()), h])
            draws = [rng.permutation(tr)[:300] for _ in range(5)]
            rel = {g: c(B[te, k], C[te, k]) for g, k in s["col"].items() if B[te, k].std() > 0 and C[te, k].std() > 0}
            good = [g for g in s["genes"] if rel.get(g, 0) >= .10 and any(g in t["col"] for t in pool.values())]
            if good != old["genes"]:
                raise ValueError("other genes")
            got = {a: [] for a in ("within", "all_public", "diag", "adapted_300")}
            for g in good:
                k = s["col"][g]
                r = lambda p: (c(p, B[te, k]) + c(p, C[te, k])) / 2 / np.sqrt(rel[g])
                who = [t for t in pool.values() if g in t["col"]]
                w0 = np.linalg.solve(sum(t["gram"] for t in who) + 10. ** (pen["all_public"] + 1) * eye, sum(t["cross"][:, t["col"][g]] for t in who))
                got["all_public"].append(r(Z[te] @ w0))
                f = [np.sqrt(spread / (np.diag(t["gram"]) / t["n"])) for t in who]
                w = np.linalg.solve(sum(t["gram"] * np.outer(q, q) for t, q in zip(who, f)) + 10. ** (pen["diag"] + 1) * eye, sum(t["cross"][:, t["col"][g]] * q for t, q in zip(who, f)))
                got["diag"].append(r(Z[te] @ w))
                z = Z[tr] - Z[tr].mean(0)
                got["within"].append(r(Z[te] @ np.linalg.solve(z.T @ z + 10. ** (pen["within"] + 1) * eye, z.T @ std(y[tr, k]))))
                v = []
                for q in draws:
                    z = Z[q] - Z[q].mean(0)
                    v.append(r(Z[te] @ (w0 + np.linalg.solve(z.T @ z + 10. ** (pen["adapted_300"] + 1) * eye, z.T @ (std(y[q, k]) - z @ w0)))))
                got["adapted_300"].append(np.mean(v))
            for a, v in got.items():
                worst[a] = max(worst.get(a, 0), abs(np.mean(v) - old["r"][a][pen[a]]))
        print(i, {a: f"{v:.1e}" for a, v in worst.items()}, flush=True)
        if not worst or not max(worst.values()) < 1e-5:
            raise ValueError("NumPy disagrees")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def inputs():
    """Everything the test reads: ordered sections with their weights, files, code and penalties."""
    gate = json.loads((NEW / "gate.json").read_text())
    man = {m["id"]: m for m in json.loads((NEW / "manifest.json").read_text())}
    if gate["manifest"] != sha(NEW / "manifest.json"):
        raise ValueError("gate.json was made from another manifest")
    tree, files = {}, {}
    for i in gate["keep"]:
        d, a = json.loads((NEW / f"x/{i}.json").read_text()), json.loads((NEW / f"align/{i}.align.json").read_text())
        if abs(d["px"] - a["mpp"]) > 1e-6 or [str(d[k]) for k in ("patient", "study", "organ")] != [str(man[i][k]) for k in ("donor", "study", "organ")]:
            raise ValueError(f"{i}: the crops were made with another map or label")
        tree.setdefault(d["study"], {}).setdefault(str(d["patient"]), []).append(i)
        for e in ("json", "cells.npz", "counts.npz"):
            files[f"{i}.{e}"] = sha(NEW / f"x/{i}.{e}")
        files[f"{i}.npy"] = sha(NEW / f"features/{ENC}/{i}.npy")
    weight = {i: 1 / len(tree) / len(ps) / len(v) for ps in tree.values() for v in ps.values() for i in v}
    here = Path(__file__).parent
    text = lambda p: hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    return dict(sections=gate["keep"], groups=tree, weights=weight, penalties=penalties(), files=files,
                code={n: text(here / n) for n in ("confirm.py", "home.py", "ladder.py", "gate.py")}, gate=sha(NEW / "gate.json"),
                basis=sha(home.HOME / f"features/{ENC}/basis.npz"), public={i: sha(home.HOME / f"sums/{ENC}/{i}.npz") for i in home.IDS})


def digest(d):
    return hashlib.sha256(json.dumps(d, sort_keys=True).encode()).hexdigest()


def run():
    card = json.loads((home.HOME.parents[2] / "explore/cards/H19.json").read_text(encoding="utf-8"))
    d, note, out = inputs(), NEW / "H19.started.json", NEW / "H19.rows.json"
    if card["stage"] != "frozen" or digest(d) not in card["probe"]:
        raise SystemExit("the card is not frozen on these inputs")
    if note.exists() or out.exists():
        raise SystemExit("the test has been run")
    note.write_text(json.dumps(dict(time=time.strftime("%Y-%m-%dT%H:%M:%S"), card=card["sha"], inputs=digest(d))))
    T, rows, pen, few = home.sums(ENC), [], d["penalties"], []
    for i in d["sections"]:
        got = one(new_section(i), T)
        rows += got
        few += [i] if len(got) < 2 else []
        print("done", i, len(got), "halves", flush=True)              # no score is shown before the end
    t = table(rows, pen)
    out.write_text(json.dumps(dict(metrics=metrics(t), table=t, penalties=pen, fewer_than_two_halves=few, inputs=digest(d), rows=rows)))


def secondary():
    """Fixed before the run; none of it changes the verdict."""
    from scipy.stats import spearmanr
    main, gate, T = json.loads((NEW / "H19.rows.json").read_text()), json.loads((NEW / "gate.json").read_text()), home.sums(ENC)
    pen, rows, line, out = main["penalties"], main["rows"], {x["id"]: x for x in gate["lines"]}, {}
    n = {}
    for t in T.values():
        n[t["organ"]] = n.get(t["organ"], 0) + 1
    sub = lambda ok: metrics(table([r for r in rows if ok(r)], pen))
    out["organ in at least 3 HEST sections"] = sub(lambda r: n.get(r["organ"], 0) >= 3)
    out["other organs"] = sub(lambda r: n.get(r["organ"], 0) < 3)
    out["pixel up to 0.364 um"] = sub(lambda r: line[r["id"]]["mpp"] <= .364)
    more = [x["id"] for x in gate["lines"] if x["reasons"] == ["pixel over 0.55 um"]]
    extra = sum((one(new_section(i), T) for i in more), [])
    out["with sections excluded only by the pixel rule"] = metrics(table(rows + extra, pen))
    keep = gate["keep"]
    S = {}
    for i in keep:                                      # new studies join the public pool, never the one tested
        s = new_section(i)
        z = centre(s["Z"])
        S[i] = dict(gram=z.T @ z, cross=z.T @ zscore(s["y"].to(F)), col=s["col"], study=s["study"], organ=s["organ"], patient=s["patient"], n=len(z))
    big = sum((one(new_section(i), {**T, **{j: t for j, t in S.items() if t["study"] != S[i]["study"]}}) for i in keep), [])
    out["pool with the other new studies"] = metrics(table(big, pen))
    out["cells"] = {a: float(np.mean(list(v.values()))) for a, v in main["table"].items()}
    out["cells_studies"] = {a: len(v) for a, v in main["table"].items()}
    gap = {}
    for r in rows:
        gap.setdefault(r["id"], []).append(r["r"]["within"][pen["within"]] - r["r"]["all_public"][pen["all_public"]])
    ids = sorted(gap)
    for k in ("mpp", "offset", "contrast", "genes"):
        q = spearmanr([line[i][k] for i in ids], [np.mean(gap[i]) for i in ids])
        out[f"rank correlation of the gap with {k}"] = [float(q[0]), float(q[1])]
    best = {a: int(np.mean([r["r"][a] for r in rows if a in r["r"]], 0).argmax()) for a in ARMS}
    out["penalties chosen on the new sections themselves"] = dict(metrics(table(rows, best)), penalties=best)
    (NEW / "H19.secondary.json").write_text(json.dumps(out, indent=1))
    for k, v in out.items():
        print(k, {a: v[a] for a in ("studies", "within_over_public", "local_300_closes", "diag_closes", "local_300_beats_public_p")} if isinstance(v, dict) and "gap" in v else v)


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "check":
        check(int(a[2]))
    elif a[1] == "numpy":
        numpy_check(a[2:])
    elif a[1] == "calibrate":
        first, step = (int(v) for v in a[3:5]) if len(a) > 4 else (0, 1)
        calibrate(a[2], home.IDS[first::step])
    elif a[1] == "project":
        project(a[2])
    elif a[1] == "inputs":
        d = inputs()
        (NEW / "inputs.json").write_text(json.dumps(d, indent=1))
        print(digest(d), len(d["sections"]), "sections", len(d["groups"]), "studies", d["penalties"])
    elif a[1:] == ["run"]:
        run()
    elif a[1:] == ["secondary"]:
        secondary()
    else:
        raise SystemExit(__doc__)
