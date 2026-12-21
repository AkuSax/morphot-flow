"""Score s06 vision v2 judgments against the sealed key, using CRITERIA_V2.md as frozen.

    python phase2/s06/vision2/score_v2.py KEY.json [REVIEWER ...]

Reads phase2/s06/machine_judgments/v2/<reviewer>/raw.jsonl (never modified); writes
<reviewer>/score.json, baselines.json and agreement.json next to it.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
MJ = ROOT / "phase2/s06/machine_judgments/v2"


def load(path):
    rows, bad = {}, 0
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            r = json.loads(line)
            rows[r["file"]] = r
        except (json.JSONDecodeError, KeyError, TypeError):
            bad += 1
    return rows, bad


def wilson(k, n, z=1.96):
    if n == 0:
        return None
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return [round(c - h, 3), round(c + h, 3)]


def auc(pos, neg):
    if not pos or not neg:
        return None
    s = sum((p > q) + 0.5 * (p == q) for p in pos for q in neg)
    return round(s / (len(pos) * len(neg)), 3)


def spearman(x, y):
    from scipy.stats import spearmanr
    if len(set(y)) < 2:
        return None
    r = spearmanr(x, y)
    return dict(rho=round(float(r.correlation), 3), p=round(float(r.pvalue), 4))


def group(it):
    if it["condition"] == "D":
        return f"D{it['level_um']}"
    return it["condition"]


def vec(v):
    return v if isinstance(v, list) and len(v) == 2 and all(isinstance(t, (int, float)) for t in v) else None


def metrics(items, verdict, conf, he, tx):
    """verdict/conf/he/tx: item id -> value (None if missing)."""
    groups = ("S", "D3", "D4", "D5", "D6", "D7", "M")
    by = {g: [i for i in items if group(i) == g] for g in groups}
    cnt = {}
    for g, v in by.items():
        a = sum(verdict.get(i["item"]) == "match" for i in v)
        r = sum(verdict.get(i["item"]) == "no_match" for i in v)
        cnt[g] = dict(n=len(v), accept=a, reject=r, abstain=len(v) - a - r, accept_ci=wilson(a, len(v)))

    def sc(i):
        v, c = verdict.get(i["item"]), conf.get(i["item"])
        c = float(c) if isinstance(c, (int, float)) else 50.0
        return c if v == "match" else (-c if v == "no_match" else 0.0)

    S, M = by["S"], by["M"]
    D67 = by["D6"] + by["D7"]
    sd = [i for i in items if i["condition"] in "SD"]
    m_base = {i["he_src"]: i for i in M}
    paired = sum(verdict.get(i["item"]) == "match" and verdict.get(m_base[i["he_src"]]["item"]) != "match"
                 for i in S)
    signed = []
    for i in items:
        if i["condition"] != "D" or not (he.get(i["item"]) and tx.get(i["item"])):
            continue
        ax = 0 if i["sign"][1] == "x" else 1
        est = he[i["item"]][ax] - tx[i["item"]][ax]
        signed.append(dict(item=i["item"], d=i["d_um"][ax], est=round(est, 2)))
    near = [i for i in M if i["landmark_sep_um"] < 5]
    far = [i for i in M if i["landmark_sep_um"] >= 5]
    s_err = [math.dist(tx[i["item"]], i["tx_truth_um"]) for i in S if tx.get(i["item"])]
    s_ctr = [math.dist((10, 10), i["tx_truth_um"]) for i in S if tx.get(i["item"])]
    return dict(
        counts=cnt,
        D34_accept=cnt["D3"]["accept"] + cnt["D4"]["accept"],
        D67_accept=cnt["D6"]["accept"] + cnt["D7"]["accept"],
        differential=dict(
            auc_S_vs_M=auc([sc(i) for i in S], [sc(i) for i in M]),
            auc_S_vs_D67=auc([sc(i) for i in S], [sc(i) for i in D67]),
            paired_S_accept_M_not=paired,
            spearman_score_vs_absd=spearman([abs(i["level_um"]) for i in sd], [sc(i) for i in sd])),
        signed=dict(n=len(signed),
                    sign_agree=int(sum(np.sign(s["est"]) == np.sign(s["d"]) for s in signed)),
                    median_abs_err_um=round(float(np.median([abs(s["est"] - s["d"]) for s in signed])), 2)
                    if signed else None, rows=signed),
        M_by_landmark_sep=dict(
            near_lt5=dict(n=len(near), accept=sum(verdict.get(i["item"]) == "match" for i in near)),
            far_ge5=dict(n=len(far), accept=sum(verdict.get(i["item"]) == "match" for i in far))),
        coords=dict(S_n=len(s_err), S_tx_median_err_um=round(float(np.median(s_err)), 2) if s_err else None,
                    S_centre_shortcut_median_err_um=round(float(np.median(s_ctr)), 2) if s_ctr else None))


def criteria(m, receipt_ok):
    c = m["counts"]
    T = dict(R1=receipt_ok >= 59, R2=c["M"]["accept"] <= 2, R3=c["M"]["reject"] >= 12,
             R4=c["S"]["accept"] >= 14, R5=m["D67_accept"] <= 1)
    A = dict(A1=m["D34_accept"] >= 6, A2=m["D34_accept"] - m["D67_accept"] >= 5)
    t = all(T.values())
    e, s = m["coords"]["S_tx_median_err_um"], m["coords"]["S_centre_shortcut_median_err_um"]
    return dict(T=T, A=A, T_pass=t, A_pass=t and all(A.values()),
                coords_reliable=e is not None and e <= 2.5 and e < s)


def judgments(key, reviewer):
    renders = {r["file"]: r for r in key["renders"][reviewer]}
    rows, bad = load(MJ / reviewer / "raw.jsonl")
    out = dict(verdict={}, conf={}, he={}, tx={}, receipt_ok=0, rows=rows, bad=bad, renders=renders)
    for f, r in renders.items():
        j = rows.get(f) or {}
        ok = bool(j) and str(j.get("receipt", "")).strip().upper() == r["token"]
        out["receipt_ok"] += ok
        r["_ok"] = ok
        out["verdict"][r["item"]] = j.get("correspondence")
        out["conf"][r["item"]] = j.get("confidence")
        out["he"][r["item"]] = vec(j.get("he_center_um"))
        out["tx"][r["item"]] = vec(j.get("tx_center_um"))
    return out


def score(key_path, reviewer):
    key = json.loads(Path(key_path).read_text(encoding="utf-8"))
    items = key["items"]
    j = judgments(key, reviewer)
    m = metrics(items, j["verdict"], j["conf"], j["he"], j["tx"])
    c = criteria(m, j["receipt_ok"])
    per = []
    for it in items:
        per.append(dict(item=it["item"], group=group(it), expected=it["expected"],
                        verdict=j["verdict"].get(it["item"]), confidence=j["conf"].get(it["item"]),
                        landmark_sep_um=it["landmark_sep_um"]))
    out = dict(reviewer=reviewer, lines=len(j["rows"]), unparsable_lines=j["bad"],
               missing=len(set(j["renders"]) - set(j["rows"])), extra=len(set(j["rows"]) - set(j["renders"])),
               receipt_ok=j["receipt_ok"], metrics=m, criteria=c, per_item=per)
    (MJ / reviewer / "score.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


def baselines(key_path):
    items = json.loads(Path(key_path).read_text(encoding="utf-8"))["items"]
    res = {}
    for name, v, c in (("always_match_centre", "match", [10.0, 10.0]), ("always_no_match", "no_match", None),
                       ("always_uncertain", "uncertain", None)):
        ids = [i["item"] for i in items]
        m = metrics(items, dict.fromkeys(ids, v), dict.fromkeys(ids, 50), dict.fromkeys(ids, c),
                    dict.fromkeys(ids, c))
        res[name] = dict(metrics=m, criteria=criteria(m, 60))
    (MJ / "baselines.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    return res


def agreement(key_path, a, b):
    key = json.loads(Path(key_path).read_text(encoding="utf-8"))
    va, vb = judgments(key, a)["verdict"], judgments(key, b)["verdict"]
    labs = ("match", "no_match", "uncertain")
    ids = [i["item"] for i in key["items"]]
    x = [va.get(i) if va.get(i) in labs else "uncertain" for i in ids]
    y = [vb.get(i) if vb.get(i) in labs else "uncertain" for i in ids]
    po = sum(p == q for p, q in zip(x, y)) / len(ids)
    pe = sum((x.count(lab) / len(ids)) * (y.count(lab) / len(ids)) for lab in labs)
    both_m = sum(va.get(i["item"]) == "match" and vb.get(i["item"]) == "match"
                 for i in key["items"] if i["condition"] == "M")
    out = dict(reviewers=[a, b], agree=sum(p == q for p, q in zip(x, y)), n=len(ids),
               kappa=round((po - pe) / (1 - pe), 3) if pe < 1 else None, both_accept_M=both_m)
    (MJ / "agreement.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


if __name__ == "__main__":
    kp = sys.argv[1]
    for k, v in baselines(kp).items():
        print(k, json.dumps(v["criteria"]))
    for rv in sys.argv[2:]:
        s = score(kp, rv)
        print(json.dumps({k: s[k] for k in ("reviewer", "lines", "missing", "extra", "unparsable_lines",
                                             "receipt_ok", "criteria")}))
        print(json.dumps({g: (c["accept"], c["reject"], c["abstain"]) for g, c in s["metrics"]["counts"].items()}))
    if len(sys.argv) == 4:
        print(json.dumps(agreement(kp, sys.argv[2], sys.argv[3])))
