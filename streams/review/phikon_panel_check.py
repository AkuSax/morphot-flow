"""Review check C (EXP-002-PHIKON): what kinds of genes are in the scored panels?

Recomputes the outer-fold 100-gene panels from local/data counts (training slides only, same
variance rule as the protocol), checks each panel hash against the manifest, and classifies
panel genes into marker families. The marker dictionary is copied from
streams/integration/marker_controls.py (post hoc) so the gap between that list and the panel
is visible. Output: results/review/phikon_panel_check.json.

Run from the repository root:
    powershell.exe -NoProfile -File run.ps1 python -m streams.review.phikon_panel_check
"""
import csv
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "local" / "data"
MANIFEST = ROOT / "local" / "methods" / "phikon_dev" / "phikon" / "combined" / "manifest.json"
COHORT = ROOT / "results" / "data" / "cohort.csv"
OUT = ROOT / "results" / "review" / "phikon_panel_check.json"

# Copied verbatim from streams/integration/marker_controls.py (post hoc marker list).
MARKER_LISTS = {
    "plasma": "JCHAIN IGHA1 IGHA2 IGKC IGHM IGHG1 IGHG2 IGHG3 IGHG4 IGLC1 IGLC2 IGLC3 MZB1 DERL3",
    "goblet": "ZG16 MUC2 FCGBP TFF3 CLCA1 SPINK4 AGR2 REP15 ITLN1",
    "macroph": "SELENOP APOE CD74 CD68 CD14 C1QA C1QB C1QC CTSD LYZ HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1",
    "enterocyte": "KRT20 ANPEP FABP1 FABP2 APOA1 APOA4 CA1 CA2 AQP8 SLC26A3 CEACAM7 GUCA2A",
    "epithelium": "EPCAM KRT8 KRT18 KRT19 CDH1 PIGR",
    "fibro": "COL1A1 COL1A2 COL3A1 DCN LUM COL6A1 COL6A2 COL6A3",
    "muscle": "ACTA2 MYH11 DES TAGLN ACTG2 CNN1 SYNM SYNPO2",
    "endoth": "PECAM1 VWF PLVAP CLDN5 ENG",
    "tcell": "CD3D CD3E CD2 TRAC IL7R",
    "bcell": "MS4A1 CD79A CD19 CR2",
}
MARKERS = {g for v in MARKER_LISTS.values() for g in v.split()}

FAMILIES = {
    "immunoglobulin_or_plasma": re.compile(r"^(IG[HKL][A-Z]?\d*|IGLL\d|JCHAIN|MZB1|DERL3)"),
    "mitochondrial": re.compile(r"^MT-"),
    "ribosomal": re.compile(r"^RP[LS]\d"),
    "mhc_or_b2m": re.compile(r"^(HLA-|B2M$)"),
    "smooth_muscle_or_stroma": re.compile(r"^(ACTA2|MYH11|DES|TAGLN|MYL9|CNN1|ACTG2|SYNM|SYNPO2|FLNA|COL\d|DCN|LUM|MGP|TPM2)"),
    "goblet_or_paneth_or_secretory": re.compile(r"^(MUC\d|DEFA|REG\d|TFF\d|CLCA|ZG16|FCGBP|SPINK|CLU|LCN2|ITLN)"),
    "haemoglobin": re.compile(r"^HB[AB]"),
}


def sha_ids(ids):
    return hashlib.sha256("".join(f"{x}\n" for x in ids).encode("utf-8")).hexdigest()


def main():
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    with open(COHORT, encoding="utf-8", newline="") as fh:
        study_of = {r["slide_id"]: r["study_id"] for r in csv.DictReader(fh)}
    slides = sorted(s for s in study_of if (DATA / s).is_dir())
    genes = np.load(DATA / slides[0] / "genes.npy").astype(str)

    var = {}
    for s in slides:
        c = sp.load_npz(DATA / s / "counts.npz").tocsr().astype("f8")
        total = np.asarray(c.sum(1)).ravel()
        c = (sp.diags(1e4 / np.maximum(total, 1)) @ c).tocsr()
        c.data = np.log1p(c.data)
        c = c.tocsc()
        n = c.shape[0]
        m = np.asarray(c.mean(0)).ravel()
        var[s] = (np.asarray(c.multiply(c).mean(0)).ravel() - m * m) * n / (n - 1)

    out = {"n_genes_shared": int(len(genes)), "folds": {}}
    union_panel = set()
    for fold in manifest["folds"]:
        held = fold["test_ids"]
        train = [s for s in slides if s not in held]
        panel_idx = np.lexsort((genes, -np.mean([var[s] for s in train], 0)))[:100]
        names = genes[panel_idx].tolist()
        union_panel |= set(names)
        fam = {k: sorted(g for g in names if rx.search(g)) for k, rx in FAMILIES.items()}
        unclassified = sorted(
            g for g in names
            if g not in MARKERS and not any(rx.search(g) for rx in FAMILIES.values())
        )
        out["folds"][fold["test_study"]] = {
            "test_ids": held,
            "panel_hash_matches_manifest": sha_ids(names) == fold["panel_sha256"],
            "n_in_marker_lists": sum(g in MARKERS for g in names),
            "marker_genes_in_panel": sorted(g for g in names if g in MARKERS),
            "family_counts": {k: len(v) for k, v in fam.items()},
            "family_genes": fam,
            "n_unclassified": len(unclassified),
            "unclassified_genes": unclassified,
        }

    # Pooled view across outer folds.
    pooled = {}
    for k in FAMILIES:
        pooled[k] = sorted({g for f in out["folds"].values() for g in f["family_genes"][k]})
    out["union_of_outer_panels"] = len(union_panel)
    out["union_marker_overlap"] = sorted(union_panel & MARKERS)
    out["union_family_gene_counts"] = {k: len(v) for k, v in pooled.items()}

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")
    for name, f in out["folds"].items():
        print(name, "hash_ok", f["panel_hash_matches_manifest"], "in_marker_lists", f["n_in_marker_lists"],
              "unclassified", f["n_unclassified"], f["family_counts"])
    print("union of outer panels", out["union_of_outer_panels"], "marker overlap", out["union_marker_overlap"])
    print("union family counts", out["union_family_gene_counts"])


if __name__ == "__main__":
    main()
