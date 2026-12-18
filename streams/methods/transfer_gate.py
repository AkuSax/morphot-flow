"""H3 transfer gate (frozen protocol; does not edit frozen files).

Four study pairs each contain two slides: MEND33/36, MEND91/92, MISC42/52, ZEN38/45. For each
held-out slide h with study mate m:
- within arm: train on m alone;
- cross arm: train on all slides outside the pair's study (7 studies, 10 slides);
- same held-out slide, same panel (chosen from the cross training slides, never the pair),
  same method, same penalty (tuned by inner leave-one-study-out on the cross training slides only).
- size-matched cross arm: subsample spots from the cross training slides to m's spot count, 10 seeds.
  The penalty keeps its relative value u, so lambda = n_rows * 10**u for the subsample size.

Deficit = within minus cross, per held-out slide, averaged over the pair's two held-out slides.
Gate: deficit above 0.03 in at least three of the four pairs (full arm; size-matched reported too).

Feature blocks: combined, fractions, handcrafted. `--encoder phikon` adds the embedding block through
streams.methods.phikon_eval.load_vision and is blocked until the vision stream has extracted it.
"""
from __future__ import annotations

import argparse
import csv
import json
import zlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from core.eval import correlations
from streams.methods import alignment as al
from streams.methods import evaluator as ev
from streams.methods import phikon_eval as pe

PAIRS = (("MEND33", "MEND36"), ("MEND91", "MEND92"), ("MISC42", "MISC52"), ("ZEN38", "ZEN45"))
BLOCKS = ("combined", "fractions", "handcrafted")
SIZE_SEEDS = tuple(range(1, 11))
GATE = 0.03
SEED = ev.PRIMARY_SEED


@dataclass
class Suff:
    """Sufficient statistics for a set of rows, held as one 'study' per slide so ev.fit can use them."""
    studies: list
    G: dict
    H: dict
    n: dict
    p: int


def slide_stats(Z, Y):
    return Z.T @ Z, Z.T @ Y, Z.shape[0]


def suff_from_rows(parts, p):
    """parts: list of (name, Z, Y) with Z per-slide standardised rows. Sums, no stacking across slides."""
    G, H, n = {}, {}, {}
    for name, Z, Y in parts:
        g, h, m = slide_stats(Z, Y)
        G[name], H[name], n[name] = g, h, m
    return Suff(list(G), G, H, n, p)


def pcc_slide(Y, pred):
    return float(np.mean(correlations(Y, pred)[0]))


def fit_predict(method, cand, suff, feat, Yp):
    """Fit with fixed candidate and return slide PCC against Yp on the panel."""
    mom = ev.Moments(suff.studies, suff.G, suff.H, suff.n, suff.p)
    model = ev.fit(method, cand, mom)
    return pcc_slide(Yp, ev.predict(model, feat))


def feature_matrix(valid_feats, sid, block):
    f = valid_feats[sid]
    return f.zC if block == "C" else f.zE


def build_blocks(data, encoder):
    """Feature blocks per slide: {block_name: {sid: raw array}}."""
    blocks = {"combined": {s: data[s]["C"]["combined"] for s in data},
              "fractions": {s: data[s]["C"]["fractions"] for s in data},
              "handcrafted": {s: data[s]["E"] for s in data}}
    if encoder != "handcrafted":
        blocks[encoder] = {}
        for s in data:
            E, _, _ = pe.load_vision(encoder, s, data[s]["spots"])
            blocks[encoder][s] = E
    return blocks


def run_pair_block(data, U_ids, study_of, block_name, raw, rng_seeds=SIZE_SEEDS):
    """Within, cross and size-matched cross deficits for one feature block over all four pairs."""
    slides = sorted(data)
    feat_slides = [ev.Slide(sid, study_of[sid], data[sid]["spots"], raw[sid], raw[sid], data[sid]["Y"],
                            data[sid]["donor"], data[sid]["xy"]) for sid in slides]
    valid, genes, p, d = ev.validate(feat_slides, U_ids)
    feats = ev.make_features(valid)
    Yv = {sid: valid[sid].Y for sid in valid}
    rows = []
    for a, b in PAIRS:
        pair_studies = {study_of[a]}
        cross_train = [s for s in slides if study_of[s] not in pair_studies]
        pair_slides = [a, b]
        ctx = ev.Context({s: feats[s] for s in cross_train})
        # penalty and panel: from cross training slides only (never the pair)
        Ytr = {s: Yv[s] for s in cross_train}
        P = ev.select_panel(cross_train, Ytr, genes, ev.N_PANEL)
        cand, _ = ev.tune("C", ctx, cross_train, Ytr, genes, ev.N_PANEL)
        method = "C"
        # the feature block is the C block for every arm (method C), so the E block is a placeholder
        for held, mate in ((a, b), (b, a)):
            Yp = Yv[held][:, P]
            # within arm: mate only
            mate_Y = Yv[mate][:, P]
            within_suff = suff_from_rows([(mate, feats[mate].zC, mate_Y)], feats[mate].zC.shape[1])
            pcc_within = fit_predict(method, cand, within_suff, feats[held], Yp)
            # cross arm: all cross training slides, per-slide statistics then summed
            parts = [(s, feats[s].zC, Yv[s][:, P]) for s in cross_train]
            cross_suff = suff_from_rows(parts, feats[held].zC.shape[1])
            pcc_cross = fit_predict(method, cand, cross_suff, feats[held], Yp)
            rows.append({"block": block_name, "pair": f"{a}/{b}", "held_out": held, "mate": mate,
                         "arm": "full", "seed": 0, "pcc_within": round(pcc_within, 6),
                         "pcc_cross": round(pcc_cross, 6), "deficit": round(pcc_within - pcc_cross, 6),
                         "n_mate_spots": int(feats[mate].zC.shape[0]), "candidate_u": cand[0]})
            # size-matched cross arm: subsample spots to the mate's spot count
            m_n = feats[mate].zC.shape[0]
            pool = [(s, feats[s].zC, Yv[s][:, P]) for s in cross_train]
            Zall = np.vstack([x[1] for x in pool])
            Yall = np.vstack([x[2] for x in pool])
            for seed in rng_seeds:
                rng = np.random.default_rng([SEED, seed, zlib.crc32(f"{held}|{block_name}".encode("utf-8"))])
                idx = rng.choice(Zall.shape[0], size=m_n, replace=False)
                sub = suff_from_rows([("sub", Zall[idx], Yall[idx])], feats[held].zC.shape[1])
                pcc_sub = fit_predict(method, cand, sub, feats[held], Yp)
                rows.append({"block": block_name, "pair": f"{a}/{b}", "held_out": held, "mate": mate,
                             "arm": "size_matched", "seed": seed, "pcc_within": round(pcc_within, 6),
                             "pcc_cross": round(pcc_sub, 6), "deficit": round(pcc_within - pcc_sub, 6),
                             "n_mate_spots": int(m_n), "candidate_u": cand[0]})
    return rows


def summarize(rows):
    out = {"pairs": {}, "gate": {}}
    for block in sorted({r["block"] for r in rows}):
        for arm in ("full", "size_matched"):
            pair_def = {}
            for a, b in PAIRS:
                key = f"{a}/{b}"
                vals = [r["deficit"] for r in rows if r["block"] == block and r["arm"] == arm and r["pair"] == key]
                if vals:
                    pair_def[key] = float(np.mean(vals))
            if not pair_def:
                continue
            n_pass = sum(v > GATE for v in pair_def.values())
            out["pairs"].setdefault(block, {})[arm] = {k: round(v, 6) for k, v in pair_def.items()}
            out["gate"].setdefault(block, {})[arm] = {"pairs_above_0.03": int(n_pass), "passes": bool(n_pass >= 3)}
    return out


def run(encoder="handcrafted", out_dir=None):
    from streams.methods import bowel_stage2 as b2
    data, genes_all, U_ids, U_idx, study, mean_expr, info = b2.prepare()
    blocks = build_blocks(data, encoder)
    study_of = {s: data[s]["study"] for s in data}
    rows = []
    for name, raw in blocks.items():
        rows.extend(run_pair_block(data, U_ids, study_of, name, raw))
    summ = summarize(rows)
    out_dir = Path(out_dir) if out_dir else pe.RES_ROOT / "transfer"
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "transfer_gate.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    (out_dir / "transfer_gate.json").write_text(json.dumps({"encoder": encoder, "gate_threshold": GATE,
                                                            "summary": summ, "rows_n": len(rows)},
                                                           indent=1) + "\n", encoding="utf-8")
    return rows, summ


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--encoder", default="handcrafted", choices=pe.ENCODERS)
    args = ap.parse_args(argv)
    try:
        rows, summ = run(args.encoder)
    except al.BlockedError as exc:
        print(f"BLOCKED: {exc}")
        return 2
    print(json.dumps(summ, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
