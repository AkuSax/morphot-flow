"""Score predictions against the private key under the frozen CRITERIA.json.

    python -m phase2.s06.challenge.score METHOD [METHOD ...]

Refuses to score if CRITERIA.json differs from FREEZE.json or the key was built under other
criteria. Writes local/phase2/s06/challenge/scores/METHOD.json (full) and the aggregate-only
phase2/s06/challenge/RESULTS.json / RESULTS.md (no per-case truth).
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
OUT = Path("local/phase2/s06/challenge")
ABSTAIN, TOL = 0.2, 5.0
P1_CATS = ("translation", "dense", "adjacent")
GATES = ("P1", "P2", "P3", "P4", "P6", "P7")
NBOOT = 2000


def frozen_hash():
    h = hashlib.sha256((HERE / "CRITERIA.json").read_bytes()).hexdigest()
    if h != json.loads((HERE / "FREEZE.json").read_text())["criteria_sha256"]:
        raise RuntimeError("CRITERIA.json changed after freezing; refusing to score")
    return h


def decide(pred):
    try:
        dx, dy, cf, err = (list(pred) + [None] * 4)[:4]
        vals = [float(dx), float(dy), float(cf)]
    except (TypeError, ValueError):
        return "abstain", None
    if err is not None or not np.all(np.isfinite(vals)) or vals[2] < ABSTAIN:
        return "abstain", None
    est = np.array(vals[:2])
    return ("accept" if np.hypot(*est) <= TOL else "reject"), est


def table(cases, preds):
    rows = {}
    for s in cases:
        dec, est = decide(preds.get(s["code"], [None, None, None, "missing"]))
        cf = preds.get(s["code"], [None, None, None])[2]
        ok = isinstance(cf, (int, float)) and np.isfinite(cf)
        rows[s["code"]] = dict(s, decision=dec, est=est, conf=float(cf) if ok else None)
    for r in rows.values():
        r["diff_err"] = None
        if r["kind"] == "translate" and r.get("ref") and r["est"] is not None:
            ref = rows[r["ref"]]
            if ref["est"] is not None:
                r["diff_err"] = float(np.hypot(*((r["est"] - ref["est"]) - np.asarray(r["params"]["d"]))))
                r["diff_est"] = (r["est"] - ref["est"]).tolist()
        if r["est"] is not None and np.all(np.isfinite(r["truth_dxdy_um"])):
            r["abs_err"] = float(np.hypot(*(r["est"] - np.asarray(r["truth_dxdy_um"]) - np.asarray(r["render_offset_um"]))))
    return list(rows.values())


def rate(rows, pred):
    return float(np.mean([pred(r) for r in rows])) if rows else None


def q(v, p):
    return float(np.percentile(v, p)) if len(v) else None


def p1_rows(R):
    return [r for r in R if r["category"] in P1_CATS and r["params"]["magnitude"] <= 10]


def stats(R):
    """Gate statistics for one set of rows (also used inside the bootstrap)."""
    p1 = p1_rows(R)
    e1 = [r["diff_err"] for r in p1 if r["diff_err"] is not None]
    inc = [r for r in R if r["class"] == "incorrect_clear"]
    acc = [r for r in R if r["class"] == "acceptable_clean"]
    nos = [r for r in R if r["class"] == "no_signal"]
    jit = [r["diff_err"] for r in R if r["category"] == "translation" and r["params"]["magnitude"] in (3, 8, 15)
           and r["diff_err"] is not None]
    leg = [r["diff_err"] for r in R if r["category"] == "legacy_translation" and r["diff_err"] is not None]
    return dict(
        p1_n=len(p1), p1_coverage=len(e1) / len(p1) if p1 else None, p1_median=q(e1, 50), p1_p90=q(e1, 90),
        far=rate(inc, lambda r: r["decision"] == "accept"), n_incorrect=len(inc),
        abstain_incorrect=rate(inc, lambda r: r["decision"] == "abstain"),
        frr=rate(acc, lambda r: r["decision"] == "reject"), abstain_acceptable=rate(acc, lambda r: r["decision"] == "abstain"),
        n_acceptable=len(acc), nosignal_accept=rate(nos, lambda r: r["decision"] == "accept"), n_nosignal=len(nos),
        jitter_median=q(jit, 50), legacy_median=q(leg, 50))


def bootstrap(R, rng):
    samples = sorted({r["sample"] for r in R})
    by = {s: [r for r in R if r["sample"] == s] for s in samples}
    out = {k: [] for k in ("far", "frr", "p1_median")}
    for _ in range(NBOOT):
        pick = rng.choice(samples, len(samples), replace=True)
        st = stats([r for s in pick for r in by[s]])
        for k in out:
            if st[k] is not None:
                out[k].append(st[k])
    return {k: [q(v, 2.5), q(v, 97.5)] for k, v in out.items()}


def calibration(R):
    rows = [r for r in R if r["decision"] != "abstain" and r["class"] in
            ("acceptable_clean", "acceptable_degraded", "incorrect_clear")]
    if not rows:
        return None
    conf = np.clip(np.array([r["conf"] for r in rows], float), 0, 1)
    ok = np.array([(r["decision"] == "accept") == r["class"].startswith("acceptable") for r in rows], float)
    bins = np.minimum((conf * 10).astype(int), 9)
    ece, rel = 0.0, []
    for b in range(10):
        m = bins == b
        if m.any():
            ece += m.mean() * abs(conf[m].mean() - ok[m].mean())
            rel.append(dict(bin=b, n=int(m.sum()), conf=float(conf[m].mean()), correct=float(ok[m].mean())))
    return dict(n=len(rows), accuracy=float(ok.mean()), ece=float(ece), brier=float(np.mean((conf - ok) ** 2)),
                auroc=auroc(conf, ok), reliability=rel)


def auroc(score, label):
    label = np.asarray(label, bool)
    if label.all() or not label.any():
        return None
    from scipy.stats import rankdata
    r = rankdata(score)
    n1, n0 = label.sum(), (~label).sum()
    return float((r[label].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def breakdown(R, key):
    out = {}
    for r in R:
        out.setdefault(key(r), []).append(r)
    res = {}
    for k, rows in sorted(out.items(), key=lambda kv: str(kv[0])):
        de = [r["diff_err"] for r in rows if r["diff_err"] is not None]
        ae = [r["abs_err"] for r in rows if r.get("abs_err") is not None]
        res[str(k)] = dict(n=len(rows), accept=rate(rows, lambda r: r["decision"] == "accept"),
                           reject=rate(rows, lambda r: r["decision"] == "reject"),
                           abstain=rate(rows, lambda r: r["decision"] == "abstain"),
                           diff_median=q(de, 50), diff_p90=q(de, 90), abs_median=q(ae, 50))
    return res


def near_threshold(R):
    rows = [r for r in R if r["category"] == "translation" and r["params"]["magnitude"] in (4, 5, 6)]
    out = {}
    for m in (4, 5, 6):
        rr = [r for r in rows if r["params"]["magnitude"] == m]
        want = m <= TOL
        absd = [(r["decision"] == "accept") == want for r in rr if r["decision"] != "abstain"]
        dif = [(np.hypot(*r["diff_est"]) <= TOL) == want for r in rr if r.get("diff_est") is not None]
        out[str(m)] = dict(n=len(rr), side_accuracy=float(np.mean(absd)) if absd else None,
                           differential_side_accuracy=float(np.mean(dif)) if dif else None)
    return out


def score(method, key, preds):
    R = table(key["cases"], preds)
    st = stats(R)
    ci = bootstrap(R, np.random.default_rng(0))
    slides = {}
    for sl in sorted({r["slide"] for r in R}):
        s2 = stats([r for r in R if r["slide"] == sl])
        slides[sl] = dict(far=s2["far"], frr=s2["frr"], p1_median=s2["p1_median"], p1_coverage=s2["p1_coverage"],
                          nosignal_accept=s2["nosignal_accept"])
    le = lambda v, t: v is not None and v <= t  # noqa: E731
    gates = dict(
        P1=le(st["p1_median"], 1.0) and le(st["p1_p90"], 2.5) and (st["p1_coverage"] or 0) >= 0.80,
        P2=le(st["far"], 0.05) and le(ci["far"][1], 0.10),
        P3=le(st["frr"], 0.10) and le(st["abstain_acceptable"], 0.20),
        P4=le(st["nosignal_accept"], 0.05),
        # TMA5 is the unfamiliar slide: reported, not gated (CRITERIA pass.verdict)
        P6=all(le(v["far"], 0.10) and le(v["p1_median"], 1.5) for k, v in slides.items() if k != "TMA5"),
        P7=st["jitter_median"] is not None and st["legacy_median"] is not None
        and st["jitter_median"] - st["legacy_median"] <= 0.5)
    failed = [g for g in GATES if not gates[g]]
    trans = [r for r in R if r["category"] == "translation"]
    return dict(
        method=method, verdict="PASS" if not failed else "FAIL", failed=failed, gates=gates, stats=st, ci95=ci,
        slides=slides, calibration=calibration(R),
        decisions=dict(zip(("accept", "reject", "abstain"),
                           [rate(R, lambda r, d=d: r["decision"] == d) for d in ("accept", "reject", "abstain")])),
        by_class=breakdown(R, lambda r: r["class"]),
        by_category=breakdown(R, lambda r: r["category"]),
        by_magnitude=breakdown(trans, lambda r: f"{r['params']['magnitude']:02d}"),
        by_direction=breakdown(trans, lambda r: r["params"]["direction"]),
        near_threshold=near_threshold(R),
        tma5_unfamiliar=breakdown([r for r in R if r["slide"] == "TMA5"], lambda r: r["class"]),
        mismatch=breakdown([r for r in R if r["category"].startswith("mismatch")], lambda r: r["category"]),
        abstention_auroc_signal=auroc(
            [-(r["conf"] if r["conf"] is not None else 0) for r in R if r["class"] in ("no_signal", "acceptable_clean")
             or r["category"].startswith("mismatch")],
            [r["class"] == "no_signal" or r["category"].startswith("mismatch") for r in R
             if r["class"] in ("no_signal", "acceptable_clean") or r["category"].startswith("mismatch")]),
        rows=[{k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in r.items()} for r in R])


def summary_md(res, pred_meta):
    def f(v, d=3):
        return "–" if v is None else (f"{v:.{d}f}" if isinstance(v, float) else str(v))
    lines = ["# s06 synthetic challenge results (aggregate)", "",
             "Criteria frozen before scoring: see CRITERIA.json and FREEZE.json. "
             "Synthetic sensitivity only; this does not show that the original alignment is correct.", "",
             "| method | verdict | failed | P1 median / P90 µm (coverage) | FAR [95% CI] | FRR | abstain on acceptable | "
             "no-signal accept | jittered vs legacy median µm | ECE |", "|" + "---|" * 10]
    for m, r in res.items():
        s, ci = r["stats"], r["ci95"]
        cal = r["calibration"] or {}
        lines.append(f"| {m} | {r['verdict']} | {', '.join(r['failed']) or '–'} | {f(s['p1_median'],2)} / "
                     f"{f(s['p1_p90'],2)} ({f(s['p1_coverage'],2)}) | {f(s['far'])} [{f(ci['far'][0])}, {f(ci['far'][1])}] | "
                     f"{f(s['frr'])} | {f(s['abstain_acceptable'])} | {f(s['nosignal_accept'])} | "
                     f"{f(s['jitter_median'],2)} vs {f(s['legacy_median'],2)} | {f(cal.get('ece'))} |")
    lines += ["", "Methods: " + "; ".join(f"{m}: n={v['n']}, {v['seconds']} s, source {str(v.get('method_source_sha256'))[:12]}"
                                     for m, v in pred_meta.items())]
    return "\n".join(lines) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("methods", nargs="+")
    a = p.parse_args(argv)
    h = frozen_hash()
    key = json.loads((OUT / "key_private.json").read_text())
    if key["criteria_sha256"] != h:
        raise RuntimeError("key built under different criteria")
    (OUT / "scores").mkdir(exist_ok=True)
    rpath = HERE / "RESULTS.json"
    agg = json.loads(rpath.read_text()) if rpath.exists() else {}
    meta = agg.pop("_predictions", {})
    for m in a.methods:
        pr = json.loads((OUT / "predictions" / f"{m}.json").read_text())
        if len(pr["preds"]) != len(key["cases"]):
            print(f"warning: {m} has {len(pr['preds'])} of {len(key['cases'])} predictions; missing = abstain")
        res = score(m, key, pr["preds"])
        (OUT / "scores" / f"{m}.json").write_text(json.dumps(res, default=float))
        agg[m] = {k: v for k, v in res.items() if k != "rows"}
        meta[m] = {k: pr[k] for k in ("n", "seconds", "method_source_sha256", "manifest_sha256", "utc")}
        print(m, res["verdict"], res["failed"])
    agg["_predictions"] = meta
    rpath.write_text(json.dumps(agg, indent=1, default=float) + "\n")
    (HERE / "RESULTS.md").write_text(summary_md({k: v for k, v in agg.items() if k != "_predictions"}, meta),
                                     encoding="utf-8")


if __name__ == "__main__":
    main()
