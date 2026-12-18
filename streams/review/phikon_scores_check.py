"""Review check A (EXP-002-PHIKON): recompute the H1 contrasts from saved score CSVs only.

No project scorer is imported. Inputs are the per-slide score files under
results/methods/phikon_dev/phikon/ (read-only). Output is a compact JSON in
results/review/phikon_scores_check.json.

Run from the repository root:
    powershell.exe -NoProfile -File run.ps1 python -m streams.review.phikon_scores_check
"""
import csv
import itertools
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCORES = ROOT / "results" / "methods" / "phikon_dev" / "phikon"
OUT = ROOT / "results" / "review" / "phikon_scores_check.json"
T975_7DF = 2.364624  # two-sided 95 % t quantile, 7 degrees of freedom (8 studies)


def read_rows(name):
    with open(SCORES / name, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def slide_values(rows, method):
    """slide_id -> (study_id, pcc) for one method."""
    out = {}
    for r in rows:
        if r["method"] == method:
            if r["slide_id"] in out:
                raise ValueError(f"duplicate slide row {method} {r['slide_id']}")
            out[r["slide_id"]] = (r["study_id"], float(r["pcc"]))
    return out


def study_means(slides):
    """Average slide values within each study first (equal-study weighting)."""
    acc = {}
    for _, (study, value) in slides.items():
        acc.setdefault(study, []).append(value)
    return {s: sum(v) / len(v) for s, v in acc.items()}


def signflip_two_sided(values):
    """Exact two-sided sign-flip test on the mean of paired differences."""
    n = len(values)
    observed = abs(sum(values) / n)
    hits = 0
    for signs in itertools.product((1.0, -1.0), repeat=n):
        m = abs(sum(s * x for s, x in zip(signs, values)) / n)
        if m >= observed - 1e-12:
            hits += 1
    return hits / 2 ** n


def paired_deltas(rows, base, alt):
    """Study-level deltas alt - base, slides averaged within study first."""
    b = slide_values(rows, base)
    a = slide_values(rows, alt)
    if set(a) != set(b):
        raise ValueError("slide sets differ between methods")
    sb = study_means(b)
    sa = study_means(a)
    return {s: sa[s] - sb[s] for s in sorted(sb)}


def summarise(deltas):
    studies = list(deltas)
    d = [deltas[s] for s in studies]
    n = len(d)
    mean = sum(d) / n
    sd = math.sqrt(sum((x - mean) ** 2 for x in d) / (n - 1))
    half = T975_7DF * sd / math.sqrt(n)
    loo = {s: sum(v for k, v in deltas.items() if k != s) / (n - 1) for s in studies}
    return {
        "n_studies": n,
        "mean_equal_study": round(mean, 5),
        "t95_ci": [round(mean - half, 5), round(mean + half, 5)],
        "n_positive": sum(x > 0 for x in d),
        "signflip_p_two_sided": round(signflip_two_sided(d), 5),
        "loso_min": round(min(loo.values()), 5),
        "loso_max": round(max(loo.values()), 5),
        "loso_min_drops": min(loo, key=loo.get),
        "per_study": {s: round(v, 5) for s, v in deltas.items()},
    }


def slide_level(rows, base, alt):
    b = slide_values(rows, base)
    a = slide_values(rows, alt)
    d = {sid: a[sid][1] - b[sid][1] for sid in sorted(b)}
    vals = list(d.values())
    return {
        "n_slides": len(vals),
        "mean_slide_weighted": round(sum(vals) / len(vals), 5),
        "n_positive_slides": sum(v > 0 for v in vals),
        "signflip_p_two_sided_slides": round(signflip_two_sided(vals), 5),
        "per_slide": {k: round(v, 5) for k, v in d.items()},
    }


def main():
    result = {"inputs": {}, "contrasts": {}}
    combined = read_rows("scores_combined.csv")
    result["inputs"]["scores_combined_rows"] = len(combined)
    result["inputs"]["methods_present"] = sorted({r["method"] for r in combined})

    primary = paired_deltas(combined, "C", "NEST")
    result["contrasts"]["combined_NEST_minus_C"] = summarise(primary)
    result["contrasts"]["combined_NEST_minus_C_slide_level"] = slide_level(combined, "C", "NEST")

    for label, fname in (("fractions", "scores_fractions.csv"), ("all28", "scores_all28.csv")):
        rows = read_rows(fname)
        result["contrasts"][f"{label}_NEST_minus_C"] = summarise(paired_deltas(rows, "C", "NEST"))

    # Fixed image-penalty curve, display only: mean gain at each fixed penalty.
    curve = {}
    for r in sorted({r["method"] for r in combined if r["method"].startswith("curve_")}):
        d = paired_deltas(combined, "C", r)
        curve[r.replace("curve_", "")] = {
            "mean_equal_study": round(sum(d.values()) / len(d), 5),
            "n_positive": sum(v > 0 for v in d.values()),
        }
    result["fixed_penalty_curve_vs_C"] = curve

    # Influence: drop the large studies and recompute the equal-study mean.
    d = primary
    influence = {}
    for drop in ([], ["BOW_TENX152_OLIVEIRA2024"], ["BOW_ILEUM_BERGENSTRAHLE2022"],
                 ["BOW_TENX152_OLIVEIRA2024", "BOW_ILEUM_BERGENSTRAHLE2022"]):
        kept = [v for k, v in d.items() if k not in drop]
        influence["drop_" + ("+".join(x.replace("BOW_", "") for x in drop) or "none")] = {
            "mean": round(sum(kept) / len(kept), 5),
            "n_positive": sum(x > 0 for x in kept),
            "n_studies": len(kept),
        }
    total = sum(d.values())
    result["influence_share_of_sum"] = {k.replace("BOW_", ""): round(v / total, 3) for k, v in d.items()}
    result["influence"] = influence

    # Wide composition grid numbers quoted from results/integration/penalty_grid.txt (not recomputed here).
    wide = [0.046, -0.041, 0.021, 0.103, 0.013, 0.136, 0.212, -0.020]
    result["wide_grid_quoted_deltas_check"] = {
        "mean": round(sum(wide) / len(wide), 5),
        "n_positive": sum(x > 0 for x in wide),
        "signflip_p_two_sided": round(signflip_two_sided(wide), 5),
    }

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)

    p = result["contrasts"]["combined_NEST_minus_C"]
    print("combined NEST-C mean %.5f pos %d/8 p %.5f LOSO [%.4f, %.4f] t95 %s"
          % (p["mean_equal_study"], p["n_positive"], p["signflip_p_two_sided"],
             p["loso_min"], p["loso_max"], p["t95_ci"]))
    print("per study", p["per_study"])
    print("slide level", result["contrasts"]["combined_NEST_minus_C_slide_level"]["mean_slide_weighted"],
          result["contrasts"]["combined_NEST_minus_C_slide_level"]["n_positive_slides"], "of 12",
          "p", result["contrasts"]["combined_NEST_minus_C_slide_level"]["signflip_p_two_sided_slides"])
    for k in ("fractions_NEST_minus_C", "all28_NEST_minus_C"):
        q = result["contrasts"][k]
        print(k, "mean", q["mean_equal_study"], "pos", q["n_positive"], "p", q["signflip_p_two_sided"])
    print("curve", curve)
    print("influence", influence)
    print("wide grid check", result["wide_grid_quoted_deltas_check"])


if __name__ == "__main__":
    main()
