"""H24: the strongest public models of H18 on the new studies, alone and with the method of the paper. Runs after deep_all.py.

python finetuned.py sums GPU_OUT                       covariance of the fine-tuned features of HEST
python finetuned.py run GPU_OUT LEARNED OUT PART N     one npz per new section; refuses to start unless the card is frozen on these files
python finetuned.py test GPU_OUT LEARNED OUT ID ...    network, correction and chosen regions again in plain NumPy, prints differences only
python finetuned.py digest GPU_OUT LEARNED             checksum for the card
python finetuned.py verdict OUT STORED RESULT.json     STORED: folder with the frozen-feature runs of H21 (o_new)

The code of shift.py and region.py runs unchanged. The public weights are the head that was trained with the adapters, the features are those of the adapted
encoder, and every scale, the feature prior and the rule for regions stay as frozen in H21 and H22. The in-section model is a ridge on the fine-tuned features.
The small network keeps the frozen features: its prediction is corrected with 300 cells by the ridge and by the learned prior.
"""
import hashlib
import json
import sys
import zlib
from pathlib import Path

import numpy as np
import torch

import confirm
import home
import ladder as L
import region
import shift
from final import average, new_ids, signflip
from ladder import F, centre, corr, halves, zscore

GELU = torch.nn.functional.gelu


def section(i, folder):
    s = confirm.new_section(i)
    z = np.load(confirm.NEW / f"x/{i}.cells.npz")
    return dict(s, frozen=s["Z"], Z=torch.tensor(np.load(Path(folder) / f"lora/{i}.npy")[~z["dense"]]).to(F))


def sums(folder):
    C = 0
    for i in home.IDS:
        z = centre(torch.tensor(np.load(Path(folder) / f"lora/{i}.npy")[~np.load(home.X / f"{i}.cells.npz")["dense"]]).to(F))
        C = C + z.T @ z / len(z) / len(home.IDS)
    np.savez(Path(folder) / "spread.npz", C=C.numpy())


def small(folder, z):
    """The small network, written out."""
    q = torch.load(Path(folder) / "mlp.pt")
    w, x = {k: v.to(F) for k, v in q["state"].items()}, z / q["state"]["scale"].to(F)
    for k in (0, 3):
        x = GELU(x @ w[f"body.{k}.weight"].T + w[f"body.{k}.bias"])
    return z @ w["skip"] + x @ w["body.6.weight"].T, q["genes"]


def one(i, folder, T, learned):
    s, head = section(i, folder), np.load(Path(folder) / "head.npz")
    at = {str(g): k for k, g in enumerate(head["genes"])}
    shift.pooled_one = lambda pool, genes, k=5: torch.tensor(head["W"][:, [at[g] for g in genes]]).to(F)
    C = torch.tensor(np.load(Path(folder) / "spread.npz")["C"])
    out = {f"shift|{k}": v for k, v in shift.one(i, s, T, learned, C).items()}
    out.update({f"region|{k}": v for k, v in region.one(i, s, T, learned, C).items()})
    P, names = small(folder, s["frozen"])
    at, f = {g: k for k, g in enumerate(names)}, shift.prior(learned, shift.spread(T))
    pub = [g for g in s["genes"] if g in at]
    col, P = [s["col"][g] for g in pub], P[:, [at[g] for g in pub]]
    for h, (tr, te) in enumerate(halves(s, "far")):
        if f"shift|{h}|genes" not in out:
            continue
        k = torch.tensor([pub.index(g) for g in out[f"shift|{h}|genes"]])
        B, C2 = (s[c][te][:, col][:, k].to(F) for c in "BC")
        score = lambda Q: ((corr(Q, B) + corr(Q, C2)) / 2).numpy()
        rng, got = np.random.default_rng([zlib.crc32(i.encode()), h]), {}
        for _ in range(shift.DRAWS):
            p = rng.permutation(tr)[:300]
            z, R = centre(s["frozen"][p]), zscore(s["y"][p][:, col].to(F)) - centre(P[p])
            for name in ("ridge", "both"):
                sigma = shift.genes_of(s["B"][p][:, col].to(F), s["C"][p][:, col].to(F), shift.MIX[name][1])
                D = shift.correction(z, R, f if name == "both" else shift.EYE, sigma, [region.SCALE[name]], k)[0]
                got[name] = got.get(name, 0) + score(P[te][:, k] + centre(s["frozen"][te]) @ D) / shift.DRAWS
        out.update({f"mlp|{h}|public": score(P[te][:, k]), **{f"mlp|{h}|{a}_300": v for a, v in got.items()}})
    return out


def digest(folder, learned):
    h, here = hashlib.sha256(shift.digest(learned).encode()), Path(__file__).parent
    for n in ("finetuned.py", "deep_all.py", "deep.py"):
        h.update((here / n).read_bytes().replace(b"\r\n", b"\n"))
    for n in ("head.npz", "mlp.pt", "spread.npz", *(f"lora/{i}.npy" for i in new_ids())):
        h.update((Path(folder) / n).read_bytes())
    return h.hexdigest()


def run(folder, learned, out, first, step):
    c = json.loads((home.HOME.parents[2] / "explore/cards/H24.json").read_text(encoding="utf-8"))
    if c["stage"] != "frozen" or digest(folder, learned) not in c["probe"]:
        raise SystemExit("H24 is not frozen on these files")
    T, z = home.sums(shift.ENC), np.load(Path(learned) / "new.npz")
    Path(out).mkdir(parents=True, exist_ok=True)
    for i in new_ids()[first::step]:
        if not (Path(out) / f"{i}.npz").exists():
            s = confirm.new_section(i)
            np.savez(Path(out) / f"{i}.tmp.npz", unit=s["study"], patient=s["patient"] or i, **one(i, folder, T, z))
            (Path(out) / f"{i}.tmp.npz").rename(Path(out) / f"{i}.npz")
            print(i, flush=True)


def test(folder, learned, out, ids):
    """Head, in-section ridge, both corrections (scipy's Sylvester solver) and the score of the regions that region.py stored."""
    from scipy.linalg import solve_sylvester
    from scipy.special import erf
    std, c, eye = lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6), lambda x, y: np.corrcoef(x, y)[0, 1] if x.std() > 1e-12 and y.std() > 0 else 0., np.eye(512)
    head, S0, done = np.load(Path(folder) / "head.npz"), np.load(Path(folder) / "spread.npz")["C"], {}
    names = [str(g) for g in head["genes"]]
    G = np.load(Path(learned) / "new.npz")["gamma"]
    w, E = np.linalg.eigh((G + G.T) / 2)
    G = (E * np.maximum(w, 0)) @ E.T
    T = [dict(gram=t["gram"].numpy(), n=t["n"]) for t in home.sums(shift.ENC).values()]
    S1 = sum(t["gram"] / t["n"] for t in T) / len(T)
    prior = lambda S: .5 * eye + .5 * G * np.trace(S) / (G * S).sum()

    def fix(z, y, B, C, W, a, full, S):
        z = z - z.mean(0)
        g, s = a * eye, np.eye(y.shape[1])
        if full:
            M = std(B).T @ std(C)
            w, E = np.linalg.eigh((M + M.T) / 2)
            M = (E[:, -10:] * np.maximum(w[-10:], 0)) @ E[:, -10:].T
            g, s = a * prior(S), .9 * s + .1 * M * len(s) / np.trace(M)
        return solve_sylvester(g @ z.T @ z, np.linalg.inv(s), g @ z.T @ (std(y) - W))
    for i in ids:
        s, z0, worst = section(i, folder), np.load(Path(out) / f"{i}.npz"), {}
        pub, um = [g for g in s["genes"] if g in names], s["um"]
        W0, col = head["W"][:, [names.index(g) for g in pub]].astype(float), [s["genes"].index(g) for g in pub]
        Z, X, y, B, C = s["Z"].numpy(), s["frozen"].numpy(), *(s[k].numpy()[:, col].astype(float) for k in "yBC")
        q = torch.load(Path(folder) / "mlp.pt")
        n, x = {k: v.double().numpy() for k, v in q["state"].items()}, X / q["state"]["scale"].item()
        for k in (0, 3):
            x = x @ n[f"body.{k}.weight"].T + n[f"body.{k}.bias"]
            x = x * (1 + erf(x / 2 ** .5)) / 2
        P = (X @ n["skip"] + x @ n["body.6.weight"].T)[:, [list(q["genes"]).index(g) for g in pub]]
        ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
        cut = np.median(um[:, ax])
        low, high = np.flatnonzero(um[:, ax] < cut - 100), np.flatnonzero(um[:, ax] > cut + 100)
        for h, (tr, te) in enumerate(((low, high), (high, low))):
            if f"shift|{h}|genes" not in z0:
                continue
            keep = [pub.index(g) for g in z0[f"shift|{h}|genes"]]
            r = lambda Q: np.array([(c(Q[:, k], B[te, k]) + c(Q[:, k], C[te, k])) / 2 for k in keep])
            diff = lambda a, v, w: worst.__setitem__(a, max(worst.get(a, 0), float(np.abs(v - w).max())))
            diff("public", r(Z[te] @ W0), z0[f"shift|{h}|r|public"][0])
            z = Z[tr] - Z[tr].mean(0)
            diff("within", r(Z[te] @ np.linalg.solve(z.T @ z + 1e5 * eye, z.T @ std(y[tr]))), z0[f"shift|{h}|r|within"][4])
            rng = np.random.default_rng([zlib.crc32(i.encode()), h])
            draws, got = [rng.permutation(tr)[:300] for _ in range(5)], {}
            for p in draws:
                for name, a, full in (("ridge", 5, False), ("both", 4, True)):
                    D = fix(Z[p], y[p], B[p], C[p], (Z[p] - Z[p].mean(0)) @ W0, shift.SCALES[a], full, S0)
                    got[f"shift|{h}|r|{name}_300"] = got.get(f"shift|{h}|r|{name}_300", 0) + r(Z[te] @ (W0 + D)) / 5
                    D = fix(X[p], y[p], B[p], C[p], P[p] - P[p].mean(0), region.SCALE[name], full, S1)
                    got[f"mlp|{h}|{name}_300"] = got.get(f"mlp|{h}|{name}_300", 0) + r(P[te] + X[te] @ D) / 5
            for a, v in got.items():
                diff(a.replace(f"|{h}", ""), v, z0[a][dict(ridge_300=5, both_300=4)[a.split("|")[-1]]] if a[0] == "s" else z0[a])
            diff("mlp|public", r(P[te]), z0[f"mlp|{h}|public"])
            # the four stored discs, their cells taken one disc after the other
            cen = np.random.default_rng([zlib.crc32(i.encode()), h, 5]).permutation(len(tr))[:100]
            left, rows = set(range(len(tr))), []
            for a in z0[f"region|{h}|i|4x75|chosen"]:
                near = [k for k in np.argsort(((um[tr] - um[tr][cen[a]]) ** 2).sum(1), kind="stable") if k in left][:75]
                left -= set(near)
                rows += near
            p = tr[rows]
            diff("regions", r(Z[te] @ (W0 + fix(Z[p], y[p], B[p], C[p], (Z[p] - Z[p].mean(0)) @ W0, 1.4e-5, True, S0))), z0[f"region|{h}|r|4x75|chosen"][0])
        print(i, {a: f"{v:.1e}" for a, v in worst.items()}, flush=True)
        if not worst or not max(worst.values()) < 1e-6:
            raise ValueError("NumPy disagrees")
        done[i] = worst
    (Path(out) / f"tested_{ids[0]}.json").write_text(json.dumps(done))


def verdict(out, stored, result):
    if sum(len(json.loads(p.read_text())) for p in Path(out).glob("tested_*.json")) < 2:
        raise SystemExit("not checked against NumPy yet")
    pen, rows, old = json.loads((Path(stored) / "scales.json").read_text()), [], []
    for i in new_ids():
        z, y = np.load(Path(out) / f"{i}.npz"), np.load(Path(stored) / f"{i}.npz")
        for h in "01":
            if f"shift|{h}|genes" not in z:
                continue
            if list(z[f"shift|{h}|genes"]) != list(y[f"{h}|genes"]):
                raise ValueError("other genes than in H21")
            n, v = np.sqrt(z[f"shift|{h}|rel"]), {}
            for k in z.files:
                a = k.split("|")
                if k.startswith(f"shift|{h}|r|"):
                    v[f"lora|{a[3]}"] = z[k][pen[a[3]]]
                elif k.startswith(f"region|{h}|r|") and a[3] in ("4x75", "1x300"):
                    v.update({f"lora|{a[3]}|{a[4]}|{m}": z[k][q] for q, m in enumerate(("both", "ridge"))})
                elif k.startswith(f"mlp|{h}|"):
                    v[f"mlp|{a[2]}"] = z[k]
            v.update({f"frozen|{a}": y[f"{h}|r|{a}"][pen[a]] for a in ("public", "within", "ridge_300", "both_300")})
            rows.append((str(z["unit"]), str(z["patient"]), i, {a: float((x / n).mean()) for a, x in v.items()}))
    t = {a: average([(u, p, i, v[a]) for u, p, i, v in rows if a in v]) for a in rows[0][3]}
    us = sorted(t["frozen|within"])
    v = {a: np.array([x[u] for u in us]) for a, x in t.items() if set(x) == set(us)}
    gap = v["lora|within"] - v["lora|public"]
    closes = {a: float((x - v["lora|public"]).mean() / gap.mean()) for a, x in v.items() if a.startswith("lora")}
    d = v["lora|4x75|chosen|both"] - v["lora|4x75|random|ridge"]
    f = (v["frozen|within"] - v["frozen|public"]).mean()
    g = v["frozen|within"] - v["mlp|public"]
    m = dict(studies=len(us), gap_left=float(gap.mean() / f), ratio=float(v["lora|within"].mean() / v["lora|public"].mean()), ridge_closes=closes["lora|ridge_300"], ridge_p=signflip(v["lora|ridge_300"] - v["lora|public"]),
             method_points=100 * float(d.mean() / gap.mean()), method_p=signflip(d), method_wins=int((d > 0).sum()), wins_gap=int((gap > 0).sum()), closes=closes, r={a: float(x.mean()) for a, x in v.items()},
             better_public=dict(wins=int((v["lora|public"] > v["frozen|public"]).sum()), p=signflip(v["lora|public"] - v["frozen|public"])),
             mlp=dict(gap_left=float(g.mean() / f), wins=int((v["mlp|public"] > v["frozen|public"]).sum()), closes={a: float((v[f"mlp|{a}"] - v["mlp|public"]).mean() / g.mean()) for a in ("ridge_300", "both_300")}),
             prior=dict(points=100 * float((v["lora|both_300"] - v["lora|ridge_300"]).mean() / gap.mean()), p=signflip(v["lora|both_300"] - v["lora|ridge_300"]), wins=int((v["lora|both_300"] > v["lora|ridge_300"]).sum())),
             by_study={a: dict(zip(us, x.tolist())) for a, x in v.items()})
    Path(result).write_text(json.dumps(dict(metrics=m, notes="finetuned.py verdict"), indent=1))
    print(json.dumps({k: x for k, x in m.items() if k != "by_study"}, indent=1))


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "sums":
        sums(a[2])
    elif a[1] == "run":
        run(a[2], a[3], a[4], int(a[5]), int(a[6]))
    elif a[1] == "test":
        test(a[2], a[3], a[4], a[5:])
    elif a[1] == "digest":
        print(digest(a[2], a[3]))
    else:
        verdict(*a[2:5])
