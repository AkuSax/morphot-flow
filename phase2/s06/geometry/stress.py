"""Write phase2/s06/geometry/stress.json: estimator change log after the B07 pilot, and per-sample
null (chance-match) and injection (sensitivity) stress results. Coded identifiers only.

    python -B -m phase2.s06.geometry.stress
"""
import json
from pathlib import Path

from phase2.s06.geometry import core

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[2] / "local/phase2/s06/geometry"

CHANGES = [
    dict(when="after B07 pilot (first sample only; no other sample computed)",
         change="P2 primary estimator: per-tile median of mutual-NN pair vectors -> per-tile mode of all "
                "H&E - Xenium vectors within 12 um (vote mode)",
         reason="B07 +3 um x injection: NN median changed by -1.49 um (gain ~0.50, re-matching attenuates); "
                "vote mode changed by -2.96 um. NN median kept as diagnostic P2nn.",
         effect_on_criteria="none; CRITERIA thresholds unchanged"),
    dict(when="after B07 pilot",
         change="border and P3 validity: 10-um tissue mask -> tissue-core outline (50-um Gaussian, level 0.2, holes filled)",
         reason="B07: 99.4% of pairs fell within 50 um of alveolar air spaces, so 'border' meant nothing; "
                "P3 had 0 valid windows. With the outline: 6.9% border pairs, 111 P3 windows.",
         effect_on_criteria="none"),
    dict(when="after B07 pilot, before any other sample",
         change="secondary view 'agreed' tiles: both parity halves confident and within 2 um",
         reason="B07 vote-mode split-half p90 8.8 um; reported separately, never replaces the primary flags",
         effect_on_criteria="none"),
    dict(when="during the batch (after B13)",
         change="image band height 256 -> 128 rows; stain computed by per-channel weighted lookups",
         reason="peak memory headroom on the largest images; speed. Detection and binning are chunk-invariant "
                "(tests); lookup change gave max |diff| 0.0 on a random 128x17000 band. B07 is re-run after the "
                "batch to confirm identical outputs.",
         effect_on_criteria="none expected"),
]


def main():
    rows = []
    for p in sorted((OUT / "samples").glob("*.json")):
        r = json.loads(p.read_text(encoding="utf-8"))
        p1, p2, p3 = r["P1"], r["P2"], r["P3"]
        delta = lambda inj, base: None if inj is None or base is None else round(inj - base, 3)
        rows.append(dict(
            code=r["code"], cohort=r["cohort"],
            null_shift_um=core.PARAMS["null_shift_um"],
            null_pairs=p1["null"].get("n"), observed_pairs=p1["pairs"]["n"],
            null_frac_le=dict((k[8:], round(v, 4)) for k, v in p1["null"].items() if k.startswith("frac_le_")),
            observed_frac_le=dict((k[8:], round(v, 4)) for k, v in p1["pairs"].items() if k.startswith("frac_le_")),
            inject_um=core.PARAMS["inject_um"], expected_change=-core.PARAMS["inject_um"],
            vote_change=delta(p2["inject"]["recovered_dx"], p2["inject"]["baseline_dx"]),
            nn_change=delta(r["P2nn"]["inject"]["recovered_dx"], r["P2nn"]["inject"]["baseline_dx"]),
            p3_change=delta(p3["inject"]["recovered_dx"], p3["median_dx"]),
            vote_recovered=p2["inject"]["recovered_dx"] is not None and
            abs(delta(p2["inject"]["recovered_dx"], p2["inject"]["baseline_dx"]) + core.PARAMS["inject_um"])
            <= core.CRITERIA["inject_tol_um"]))
    doc = dict(scope="s06 geometry (worker B); separate from phase2/s06/stress.json, which stress.py regenerates",
               params=core.PARAMS, vote=core.VOTE, criteria=core.CRITERIA, changes=CHANGES, samples=rows)
    (HERE / "stress.json").write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(dict(samples=len(rows), vote_recovered=sum(r["vote_recovered"] for r in rows))))


if __name__ == "__main__":
    main()
