"""How many untouched human Visium studies does HEST v1.3 hold? Metadata only: no image, count or score is read.

.\\run.ps1 python explore/v2/a6_protocol/visium_supply.py      writes visium_supply.json

Leaves out: the sealed lung study, vendor datasets (id TENX...), every title among the 60 development sections, and the Visium part of the
Janesick breast study, whose Xenium part is a development section. Two titles of one fixed-tissue study count once.
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
LOCAL = HERE.parents[2] / "local/explore"
SAME = {"Genome-wide Spatial Expression Profiling in Formalin-fixed Tissues: Supplementary Data": "Genome-wide Spatial Expression Profiling in Formalin-fixed Tissues"}

d = pd.read_csv(LOCAL / "w2/HEST_v1_3_0.csv", low_memory=False)
d = d[~(d.dataset_title.str.contains("distal lung", case=False, na=False) | d.astype(str).apply(lambda c: c.str.contains("GSE250346")).any(axis=1))]
dev = {json.loads(p.read_text())["study"] for p in (LOCAL / "h11/features/x").glob("*.json")}
h = d[(d.species == "Homo sapiens") & d.st_technology.str.contains("Visium") & ~d.dataset_title.isin(dev)]
vendor = h.id.str.startswith("TENX")
a = h[~vendor & ~h.dataset_title.str.startswith("High resolution mapping of the tumor microenvironment")].copy()
a["study"] = a.dataset_title.replace(SAME)
t = [dict(study=s, technology=sorted(set(g.st_technology)), organs=sorted(set(g.organ.astype(str))), sections=len(g), patients_stated=int(g.patient.nunique()), um_per_pixel=round(float(g.pixel_size_um_estimated.median()), 3), sections_at_055=int((g.pixel_size_um_estimated <= .55).sum())) for s, g in a.groupby("study")]
out = dict(source="HEST_v1_3_0.csv", human_visium_studies=len(t), sections=len(a), studies_with_pixels_up_to_055=sum(x["sections_at_055"] > 0 for x in t), studies_up_to_055_and_3_sections=sum(x["sections_at_055"] >= 3 for x in t),
           visium_hd_non_vendor_titles=int(a[a.st_technology.str.contains("HD")].dataset_title.nunique()), visium_hd_vendor_titles=int(h[vendor & h.st_technology.str.contains("HD")].dataset_title.nunique()),
           note="Upper bounds. Donor overlap between titles, tissue quality, image alignment and gene overlap are not checked.", studies=t)
(HERE / "visium_supply.json").write_text(json.dumps(out, indent=1))
print({k: v for k, v in out.items() if k != "studies"})
