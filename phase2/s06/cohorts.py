"""Independent reduction of fixed geometry outputs. Write coded statuses only."""
import json
from collections import Counter
import numpy as np
from .screen import LOCAL, HERE, read


def median(rows,key):
    v=[r[key] for r in rows if r[key] is not None]
    return round(float(np.median(v)),4) if v else None


def main():
    fields = read(HERE/"coherence.json")
    original = read(HERE/"status.json")
    meta = read(LOCAL/"adapters-s04/preflight_report.json")["b1"]["samples"]
    primary = {r["code"] for r in meta if r["is_primary"]}
    assert len(primary)==15 and set(fields)==set(original)
    rows = []
    for code,a in sorted(fields.items()):
        p = LOCAL/"s06/geometry/samples"/(code+".json")
        d = read(p)
        assert d["code"]==code and d["transform_records"]["unchanged"]
        assert all(v["observed"]==v["expected"] for v in d["inputs_hash"].values())
        assert d["transform"]["applied_unchanged"]
        with np.load(p.with_suffix(".pairs.npz")) as data:
            dist = np.linalg.norm(data["d"],axis=1)
            assert np.isclose(np.percentile(dist,95),d["P1"]["pairs"]["p95"],atol=.0001)
        group = "primary" if code in primary else ("TMA5" if code.startswith("extra") else "other")
        p2 = d["P2"]
        row = dict(code=code,group=group,diagnosis=d["diagnosis"] if group!="other" else "other",
                   field_status=a["flags"]["status"],review="pending",eligible=False,
                   coarse=original[code]["he_minus_spatial_xy_um"],vote95=a["vote_p95"],
                   correlate95=a["correlation_p95"],agreement=a["comparison"].get("median"),
                   over5=p2["tiles_gt5"],n=p2["confident_tiles"],coverage=p2["coverage"],
                   holdout95=d.get("holdout",{}).get("holdout_tiles",{}).get("p95"),
                   component=a["largest_component"],above_shuffle=a["consistent_high"]>a["shuffled_max"],
                   area95=a["lost_area_median_p95"][1] if a["lost_area_median_p95"] else None)
        rows.append(row)
    summary = {}
    for group in ["all","primary","TMA5","other","primary_IPF","primary_Control"]:
        subset = [r for r in rows if group in ("all",r["group"],r["group"]+"_"+r["diagnosis"])]
        summary[group]=dict(samples=len(subset),status=Counter(r["field_status"] for r in subset),
                            over5=sum(r["over5"] for r in subset),n=sum(r["n"] for r in subset),
                            above_shuffle=sum(r["above_shuffle"] for r in subset),
                            medians={k:median(subset,k) for k in ["vote95","correlate95","agreement","coverage","area95"]})
    print(json.dumps(summary,indent=1))
    (HERE/"cohorts.json").write_text(json.dumps(dict(summary=summary,samples=rows),indent=2)+"\n")
    lines = ["# Xenium registration status","","All human gates remain pending. No sample has release approval.",
             "The coarse vector gives H&E minus spatial position. All distances use µm. P95 refers to local displacement magnitudes.",
             "The component column counts adjacent 100 µm windows with consistent vectors above 5 µm. See LOCAL_TESTS.md.",
             "","| Code | Group | Coarse vector | Vote p95 | Correlation p95 | Holdout vote p95 | Component | Diagnostic |",
             "|---|---|---|---:|---:|---:|---:|---|"]
    def f(v):
        return "—" if v is None else f"{v:.2f}"
    for r in rows:
        lines.append("| " + " | ".join(map(str,[r["code"],r["group"],r["coarse"],f(r["vote95"]),f(r["correlate95"]),
                                               f(r["holdout95"]),r["component"],r["field_status"]]))+" |")
    (HERE/"SAMPLE_STATUS.md").write_text("\n".join(lines)+"\n")


if __name__=="__main__":
    main()
