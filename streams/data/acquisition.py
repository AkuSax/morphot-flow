"""Costed, non-downloading acquisition options for kidney and brain (replication organs).

Sizes come from the public HEST tree listing (results/data/hest_file_sizes.csv) and the cohort
table. Nothing is downloaded. Resolve URLs for this gated dataset return HTTP 401, so retrieval
needs an authorised account and licence acceptance, which this task does not perform.
Usage (repository root): python -B -m streams.data.acquisition
"""
import csv
from collections import defaultdict
from pathlib import Path

from tools.project import ROOT

OUT = ROOT / "results" / "data"
GiB = 1024 ** 3


def load_sizes():
    sizes = defaultdict(dict)
    with (OUT / "hest_file_sizes.csv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            name = r["path"].split("/")[-1]
            sid = name.split(".")[0].replace("_cellvit_seg", "")
            if r["folder"] == "st" and name.endswith(".h5ad"):
                sizes[sid]["st"] = int(r["bytes"])
            elif r["folder"] == "patches" and name.endswith(".h5"):
                sizes[sid]["patches"] = int(r["bytes"])
            elif r["folder"] == "cellvit_seg" and name.endswith(".parquet"):
                sizes[sid]["cellvit"] = int(r["bytes"])
    return sizes


def main():
    sizes = load_sizes()
    with (OUT / "cohort.csv").open(encoding="utf-8", newline="") as f:
        cohort = list(csv.DictReader(f))
    with (OUT / "source_map.csv").open(encoding="utf-8", newline="") as f:
        smap = {r["slide_id"]: r for r in csv.DictReader(f)}
    options = []
    for organ, option_defs in [
        ("Kidney", [
            ("K1_one_per_eligible_group", ["KID_LAKE_ATLAS2023", "KID_PAPILLA_CANELA2023", "KID_TLS_MEYLAN2022", "KID_10X_FFPE_2023"]),
            ("K2_minimum_three_credible_groups", ["KID_LAKE_ATLAS2023", "KID_PAPILLA_CANELA2023", "KID_TLS_MEYLAN2022"]),
        ]),
        ("Brain", [
            ("B1_one_per_eligible_group", ["BR_SPATIALLIBD_MAYNARD2021", "BR_DEGRADED_MIRZAZADEH2023", "BR_PD_VICARI2024",
                                           "BR_EPEN_DONSON2022", "BR_10X_GBM_2020", "BR_10X_BRAINCANCER_2023"]),
            ("B2_minimum_four_credible_groups", ["BR_SPATIALLIBD_MAYNARD2021", "BR_DEGRADED_MIRZAZADEH2023",
                                                 "BR_PD_VICARI2024", "BR_EPEN_DONSON2022"]),
        ]),
    ]:
        elig = [r for r in cohort if r["organ"] == organ and r["eligible"] == "1"]
        for name, studies in option_defs:
            chosen = []
            for st in studies:
                members = [r["slide_id"] for r in elig if r["study_id"] == st]
                if not members:
                    raise ValueError(f"no eligible slide in {st}")
                best = min(members, key=lambda s: (smap[s]["donor_id"] == "", sizes[s]["st"] + sizes[s]["patches"] + sizes[s]["cellvit"], s))
                chosen.append(best)
            total = sum(sizes[s]["st"] + sizes[s]["patches"] + sizes[s]["cellvit"] for s in chosen)
            options.append({
                "organ": organ, "option": name, "slides": ";".join(chosen), "groups": len(studies),
                "st_bytes": sum(sizes[s]["st"] for s in chosen), "patches_bytes": sum(sizes[s]["patches"] for s in chosen),
                "cellvit_parquet_bytes": sum(sizes[s]["cellvit"] for s in chosen), "total_bytes": total,
                "total_GiB": round(total / GiB, 3),
                "panel_or_risk": "; ".join(sorted({smap[s]["panel_class"] for s in chosen})),
                "preservation": "; ".join(sorted({smap[s]["preservation"] for s in chosen})),
            })
    every = [r for r in cohort if r["organ"] in ("Kidney", "Brain") and r["eligible"] == "1"]
    for organ in ("Kidney", "Brain"):
        ids = [r["slide_id"] for r in every if r["organ"] == organ]
        total = sum(sizes[s]["st"] + sizes[s]["patches"] + sizes[s]["cellvit"] for s in ids)
        options.append({"organ": organ, "option": "F_all_eligible_slides", "slides": f"{len(ids)} slides",
                        "groups": len({r["study_id"] for r in every if r["organ"] == organ}),
                        "st_bytes": sum(sizes[s]["st"] for s in ids), "patches_bytes": sum(sizes[s]["patches"] for s in ids),
                        "cellvit_parquet_bytes": sum(sizes[s]["cellvit"] for s in ids), "total_bytes": total,
                        "total_GiB": round(total / GiB, 3), "panel_or_risk": "mixed WTA gene references; see source_map",
                        "preservation": "mixed"})
    fields = list(options[0].keys())
    tmp = OUT / "acquisition_options.tmp"
    with tmp.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(options)
    tmp.replace(OUT / "acquisition_options.csv")
    for o in options:
        print(o["organ"], o["option"], o["groups"], "groups", o["total_GiB"], "GiB", o["slides"][:80])


if __name__ == "__main__":
    main()
