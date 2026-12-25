"""Section list and fixed choices of the P2 run. Everything about geometry comes from the frozen gates_results.json.

Choices the protocol leaves open, fixed here BEFORE any count array was opened (also written to run_record.json):
  * primary covariate projector = score_p2.score_section default (4-df natural spline, PROTOCOL 5 formula); linear-in-D is a sensitivity
  * ridge halves: each direction's test half is scored on its own and the two halves are averaged; the concatenation is a sensitivity
  * ridge: features standardised with training-half mean / sd, sum-form penalty (X'X + lambda I), CV criterion = mean Pearson over genes,
    5 folds = quantile strips along the axis perpendicular to the split, 200 um gap
  * A1' haematoxylin = column 0 of the pseudo-inverse deconvolution with the Macenko et al. 2009 matrix, I0 = 240, not clipped
  * a spot set with < 20 units in a section is not scored (counts are reported)
  * MoLF sequence order = raster (array_row, array_col) over the eligible units
"""
import json
from pathlib import Path

RUN = Path(__file__).resolve().parent
P2 = RUN.parent
ORDER = ("L", "B-V", "B-HD", "H")
MIN_SET = 20
GCS = "gs://agrosbio-morphot-data/experiments/visium_prospective/run"
STAGING = "gs://agrosbio-morphot-data/staging"
GSTAR = {"L": "gstar_lung.json", "B-V": "gstar_brca_cytassist.json", "B-HD": "gstar_brca_hd.json", "H": "gstar_liver.json"}
S5_IDS = ("GSM8427430", "GSM8427434", "GSM8427435", "GSM8427440", "GSM10279695", "GSM10279703")


def gates():
    return json.loads((P2 / "gates_results.json").read_text())


def sections():
    g = gates()
    out = []
    L = g["sections"]["visium_ffpe_lung_gse273378"]
    B = g["sections"]["visium_hd_breast_prostate_gse359140"]
    H = g["sections"]["visium_hd_liver_zenodo24721402"]
    for sid, r in sorted(L.items()):
        role = "primary" if r["confirmatory"] else "S5"
        out.append(dict(sid=sid, cohort="L", donor=r["donor"], kind="visium", mpp=r["G1"]["mpp_pitch"], role=role,
                        transform=r["orientation"]["transform_applied"], image_file=r["image_file"], slide=r["physical_slide"],
                        onco=g["G4"][sid]["oncotree"], gate_eligible=r["eligible_units_ge_0.50"], authors_qc=r["authors_passed_qc"]))
    for sid, r in sorted(B.items()):
        hd = r["assay"].startswith("HD")
        if not r["confirmatory"] and sid not in S5_IDS:
            continue
        rec = r.get("frame_recovery")
        out.append(dict(sid=sid, cohort="B-HD" if hd else "B-V", donor=r["donor"], kind="hd" if hd else "visium",
                        mpp=r["G1"]["mpp_pitch"], role="primary" if r["confirmatory"] else "S5",
                        transform=r["orientation"]["transform_applied"], onco=g["G4"][sid]["oncotree"],
                        gate_eligible=r["eligible_units_ge_0.50"], affine=None if not rec else dict(A=rec["A"], t=rec["t"])))
    for sid, key, sub, donor, role in (("M1", "M1", None, "M1", "primary"), ("M2", "M2", None, "M2", "primary"),
                                       ("M6", "M6_M2", "M6", "M6", "primary"), ("M6_M2-M2tissue", "M6_M2", "notM6", "M2", "S4")):
        r = H[key]
        out.append(dict(sid=sid, cohort="H", donor=donor, kind="hd", mpp=r["G1"]["mpp_pitch"], role=role, capture=key, subset=sub,
                        transform=r["orientation"]["transform_applied"], onco="Healthy", positions_file=r["positions_file"],
                        gate_eligible=None if sub else r["eligible_units_ge_0.50"]))
    return sorted(out, key=lambda s: (ORDER.index(s["cohort"]), s["sid"]))
