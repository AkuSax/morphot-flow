"""Pool per-sample s06 geometry results into coded tables (codes, slide and disease group only).

    python -B -m phase2.s06.geometry.run summarize

Writes local/phase2/s06/geometry/summary.json and summary.md.
"""
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[3] / "local/phase2/s06/geometry"
GROUPS = {"IPF": "IPF", "Control": "Control"}


def group(dx):
    return GROUPS.get(dx, "Other ILD")


def f(v, nd=2):
    return "—" if v is None else (f"{v:.{nd}f}" if isinstance(v, float) else str(v))


def pct(v):
    return "—" if v is None else f"{100 * v:.0f}%"


def load():
    rows = []
    for p in sorted((OUT / "samples").glob("*.json")):
        rows.append(json.loads(p.read_text(encoding="utf-8")))
    order = lambda r: (r["cohort"] != "B1", r["code"] if r["cohort"] == "B1" else r["code"].zfill(8))
    return sorted(rows, key=order)


def sample_row(r):
    p1, p2, p3 = r["P1"]["pairs"], r["P2"], r["P3"]
    m = p2["magnitude"]
    hold = r.get("holdout", {}).get("holdout_tiles", {})
    return dict(
        code=r["code"], cohort=r["cohort"], slide=r["slide"], group=group(r["diagnosis"]),
        hashes_ok=r["inputs_hash"]["he"]["match"] and r["inputs_hash"]["coords"]["match"],
        transforms_unchanged=r["transform_records"]["unchanged"],
        xenium_coverage=r["xenium"]["coverage"], xenium_nuclei=r["xenium"]["inside"],
        pairs=p1["n"], pair_mean=p1.get("mean"), pair_median=p1.get("median"), pair_p90=p1.get("p90"),
        pair_p95=p1.get("p95"), pair_max=p1.get("max"), pair_le2=p1.get("frac_le_2"), pair_le4=p1.get("frac_le_4"),
        pair_le5=p1.get("frac_le_5"), pair_le10=p1.get("frac_le_10"),
        null_le2=r["P1"]["null"].get("frac_le_2"), null_le5=r["P1"]["null"].get("frac_le_5"),
        unmatched_xe=p1.get("unmatched_xenium_fraction"), unmatched_he=p1.get("unmatched_he_fraction"),
        border_fraction=r["image"]["border_pair_fraction"],
        interior_median=r["P1"]["interior"].get("median"), border_median=r["P1"]["border"].get("median"),
        tiles=p2["confident_tiles"], eligible=p2["eligible_tiles"], tile_coverage=p2["coverage"],
        tile_mean=m.get("mean"), tile_median=m.get("median"), tile_p90=m.get("p90"), tile_p95=m.get("p95"),
        tile_max=m.get("max"), tile_le2=m.get("frac_le_2"), tile_le4=m.get("frac_le_4"),
        tile_le5=m.get("frac_le_5"), tile_le10=m.get("frac_le_10"), tiles_gt5=p2["tiles_gt5"],
        # Contract convention: spatial minus H&E (the per-sample JSON stores H&E minus spatial).
        global_dx=-p2["median_dx"] if p2["median_dx"] is not None else None,
        global_dy=-p2["median_dy"] if p2["median_dy"] is not None else None,
        contrast_median=p2["contrast"].get("median"), split_half_median=p2["split_half"].get("median"),
        split_half_p90=p2["split_half"].get("p90"),
        neighbour_median=p2["neighbour_variation"].get("median"), neighbour_p95=p2["neighbour_variation"].get("p95"),
        agreed_tiles=p2["agreed"].get("tiles"), agreed_median=p2["agreed"].get("magnitude", {}).get("median"),
        agreed_p95=p2["agreed"].get("magnitude", {}).get("p95"),
        inject_change=(p2["inject"]["recovered_dx"] - p2["inject"]["baseline_dx"])
        if p2["inject"]["recovered_dx"] is not None and p2["inject"]["baseline_dx"] is not None else None,
        nn_inject_change=(r["P2nn"]["inject"]["recovered_dx"] - r["P2nn"]["inject"]["baseline_dx"])
        if r["P2nn"]["inject"]["recovered_dx"] is not None and r["P2nn"]["inject"]["baseline_dx"] is not None else None,
        p3_windows=p3["confident"], p3_median=p3["magnitude"].get("median"), p3_p95=p3["magnitude"].get("p95"),
        p3_r=p3["median_r"], p3_inject_change=(p3["inject"]["recovered_dx"] - p3["median_dx"])
        if p3["inject"]["recovered_dx"] is not None and p3["median_dx"] is not None else None,
        p3_agree_median=p3["agreement_with_P2"].get("median"), p3_agree_p90=p3["agreement_with_P2"].get("p90"),
        holdout_tiles=hold.get("n"), holdout_median=hold.get("median"), holdout_p95=hold.get("p95"),
        fit_tiles=r.get("holdout", {}).get("fit_region_tiles", {}).get("n"),
        fit_median=r.get("holdout", {}).get("fit_region_tiles", {}).get("median"),
        status=r["flags"]["status"], reasons=r["flags"]["reasons"],
        wall_s=r["compute"]["wall_s"], peak_gb=r["compute"]["peak_mem_gb"])


def aggregate(rows, key):
    out = {}
    for k in sorted({r[key] for r in rows}):
        sub = [r for r in rows if r[key] == k]
        meds = [r["tile_median"] for r in sub if r["tile_median"] is not None]
        out[k] = dict(samples=len(sub), passed=sum(r["status"] == "pass" for r in sub),
                      failed=sum("fail" in r["status"] for r in sub),
                      insufficient=sum(r["status"].startswith("insufficient") for r in sub),
                      tiles=sum(r["tiles"] for r in sub), tiles_gt5=sum(r["tiles_gt5"] for r in sub),
                      tile_median_of_medians=float(np.median(meds)) if meds else None)
        out[k]["frac_tiles_gt5"] = out[k]["tiles_gt5"] / out[k]["tiles"] if out[k]["tiles"] else None
    return out


def markdown(rows, by_slide, by_group):
    L = ["# s06 geometry summary (coded, private folder)", ""]
    L += ["## P1 nucleus pairs (um; mutual NN within 10 um)", "",
          "| Code | Slide | Group | Pairs | Mean | Median | p90 | p95 | Max | ≤2 | ≤4 | ≤5 | ≤10 | Null ≤2 | Null ≤5 | Unmatched Xe | Unmatched HE | Border pairs | Interior / border median |",
          "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
    for r in rows:
        L.append(f"| {r['code']} | {r['slide']} | {r['group']} | {r['pairs']} | {f(r['pair_mean'])} | {f(r['pair_median'])} | "
                 f"{f(r['pair_p90'])} | {f(r['pair_p95'])} | {f(r['pair_max'])} | {pct(r['pair_le2'])} | {pct(r['pair_le4'])} | "
                 f"{pct(r['pair_le5'])} | {pct(r['pair_le10'])} | {pct(r['null_le2'])} | {pct(r['null_le5'])} | "
                 f"{pct(r['unmatched_xe'])} | {pct(r['unmatched_he'])} | {pct(r['border_fraction'])} | "
                 f"{f(r['interior_median'])} / {f(r['border_median'])} |")
    L += ["", "## P2 local tile offsets (vote mode per 100 um tile) and P3 window cross-correlation", "",
          "| Code | Tiles (cov.) | Mean | Median | p90 | p95 | Max | ≤2 | ≤4 | ≤5 | ≤10 | Median tile vector, spatial − H&E (dx, dy) | Split-half med / p90 | Neighbour var med / p95 | Agreed tiles: n, median, p95 | Inject +3 → Δdx (vote / NN / P3) | P3 windows, median, p95, r | P3 vs P2 median | Status |",
          "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|---|---|---|---:|---|"]
    for r in rows:
        L.append(f"| {r['code']} | {r['tiles']} ({pct(r['tile_coverage'])}) | {f(r['tile_mean'])} | {f(r['tile_median'])} | "
                 f"{f(r['tile_p90'])} | {f(r['tile_p95'])} | {f(r['tile_max'])} | {pct(r['tile_le2'])} | {pct(r['tile_le4'])} | "
                 f"{pct(r['tile_le5'])} | {pct(r['tile_le10'])} | {f(r['global_dx'])}, {f(r['global_dy'])} | "
                 f"{f(r['split_half_median'])} / {f(r['split_half_p90'])} | {f(r['neighbour_median'])} / {f(r['neighbour_p95'])} | "
                 f"{r['agreed_tiles']}, {f(r['agreed_median'])}, {f(r['agreed_p95'])} | "
                 f"{f(r['inject_change'])} / {f(r['nn_inject_change'])} / {f(r['p3_inject_change'])} | "
                 f"{r['p3_windows']}, {f(r['p3_median'])}, {f(r['p3_p95'])}, {f(r['p3_r'])} | {f(r['p3_agree_median'])} | "
                 f"{r['status']}: {', '.join(r['reasons']) or '—'} |")
    t5 = [r for r in rows if r["cohort"] == "TMA5"]
    if t5:
        L += ["", "## TMA5 holdout (tiles outside the s05 fit-prefix bounding box + 50 um)", "",
              "| Code | Fit-region tiles, median | Holdout tiles, median, p95 |", "|---|---|---|"]
        for r in t5:
            L.append(f"| {r['code']} | {r['fit_tiles']}, {f(r['fit_median'])} | {r['holdout_tiles']}, "
                     f"{f(r['holdout_median'])}, {f(r['holdout_p95'])} |")
    for name, agg in (("slide", by_slide), ("disease group", by_group)):
        L += ["", f"## By {name}", "", "| Key | Samples | Pass | Fail | Insufficient | Confident tiles | Tiles > 5 um | Median of sample tile medians |",
              "|---|---:|---:|---:|---:|---:|---:|---:|"]
        for k, a in agg.items():
            L.append(f"| {k} | {a['samples']} | {a['passed']} | {a['failed']} | {a['insufficient']} | {a['tiles']} | "
                     f"{a['tiles_gt5']} ({pct(a['frac_tiles_gt5'])}) | {f(a['tile_median_of_medians'])} |")
    return "\n".join(L) + "\n"


def main():
    rows = [sample_row(r) for r in load()]
    by_slide, by_group = aggregate(rows, "slide"), aggregate(rows, "group")
    (OUT / "summary.json").write_text(json.dumps(dict(samples=rows, by_slide=by_slide, by_group=by_group),
                                                 indent=1), encoding="utf-8")
    (OUT / "summary.md").write_text(markdown(rows, by_slide, by_group), encoding="utf-8")
    print(json.dumps(dict(samples=len(rows), status={s: sum(r["status"] == s for r in rows)
                                                     for s in sorted({r["status"] for r in rows})})))


if __name__ == "__main__":
    main()
