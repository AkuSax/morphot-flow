"""Cohort identity, eligibility, exclusion log and effective sample sizes for the 177 HEST Visium candidates.

Study grouping is assigned by explicit rules that cite publication or source evidence (see
results/data/citations.csv and the link_basis column of results/data/source_map.csv). Donor IDs
are namespaced by study and taken only from the HEST patient column. Blank means unknown.
Usage (repository root): python -B -m streams.data.cohort
"""
import csv
import re
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

from tools.project import PLAN, ROOT, rows

OUT = ROOT / "results" / "data"
LIST_CSV = OUT / "hest_file_sizes.csv"
LOCAL12 = set(PLAN["pilot"] + [PLAN["extra"]])
SPOT_SENSITIVITY_MIN = 500  # sensitivity flag only, not a protocol threshold


def ids(prefix, lo, hi, pad=""):
    return [f"{prefix}{i}" for i in range(lo, hi + 1)]


# study_id -> (organ, role, label, publication or source, link basis)
STUDIES = OrderedDict([
    ("BOW_COLONMAP_HEISER2023", ("Bowel", "development", "COLON MAP sporadic CRC Visium",
        "doi:10.1016/j.cell.2023.11.006 (Heiser 2023 Cell); MISC40 and MISC67 also cite Cell 2021 PII S0092-8674(21)01381-7, not resolved",
        "dataset_title plus publication link; one HTAN Vanderbilt atlas")),
    ("BOW_ZEN_CMS2023", ("Bowel", "development", "CRC consensus molecular subtypes (ZEN)",
        "doi:10.1101/2023.01.23.525135 (Valdeolivas 2023 preprint); zenodo 7760264", "dataset_title and publication")),
    ("BOW_ILEUM_BERGENSTRAHLE2022", ("Bowel", "development", "Human ileum Visium",
        "pmid:34845373 (Bergenstrahle 2022 Nat Biotechnol)", "publication; MEND33/36 linked by instruction, same image dims")),
    ("BOW_DEGRADED_MIRZAZADEH2023", ("Bowel", "development", "Degraded fresh frozen (colon)",
        "doi:10.1038/s41467-023-36071-5 (Mirzazadeh 2023 Nat Commun); also contains brain samples", "publication")),
    ("BOW_TENX152_OLIVEIRA2024", ("Bowel", "development", "CRC immune profiling CytAssist (TENX152)",
        "doi:10.1101/2024.06.04.597233 (Oliveira 2024 preprint)", "single-slide publication")),
    ("BOW_10X_CRC_2020", ("Bowel", "development", "10x Human CRC targeted and WTA (same specimen)",
        "10x Genomics dataset pages (no publication); TENX28 and TENX29 share spot count and image size",
        "shared specimen evidence from metadata (identical spot counts and image dimensions)")),
    ("BOW_10X_INTESTINE_2022", ("Bowel", "development", "10x Human intestine cancer FFPE", "10x Genomics dataset page", "single dataset")),
    ("BOW_10X_CRC11MM_2023", ("Bowel", "development", "10x Human CRC 11 mm FFPE", "10x Genomics dataset page", "single dataset")),
    ("BOW_10X_POSTXENIUM_2023", ("Bowel", "development", "10x Post-Xenium CytAssist colon", "10x Genomics dataset pages", "dataset_title")),
    ("KID_LAKE_ATLAS2023", ("Kidney", "replication", "Human kidney spatial atlas (Lake 2023)",
        "doi:10.1038/s41586-023-05769-3 (Lake 2023 Nature; PMC10356613). NCBI599 is a probable duplicate of NCBI714",
        "publication; NCBI599 linked by identical spot count, gene count, image size and pixel size")),
    ("KID_PAPILLA_CANELA2023", ("Kidney", "replication", "Kidney papilla stone disease",
        "doi:10.1038/s41467-023-38975-8 (Canela 2023 Nat Commun)", "dataset_title and publication")),
    ("KID_PFA_GRACIA2021", ("Kidney", "replication", "PFA-fixed kidney and organoid",
        "doi:10.1016/j.xgen.2021.100065 (Gracia Villacampa 2021 Cell Genomics); PMID 36776149",
        "publication; human and organoid arrays have identical spot counts and image sizes")),
    ("KID_10X_FFPE_2023", ("Kidney", "replication", "10x Human kidney 11 mm FFPE", "10x Genomics dataset page", "single dataset")),
    ("KID_TLS_MEYLAN2022", ("Kidney", "replication", "ccRCC tertiary lymphoid structures",
        "doi:10.1016/j.immuni.2022.02.001 (Meylan 2022 Immunity); PMID 35231421", "dataset_title and publication")),
    ("BR_SPATIALLIBD_MAYNARD2021", ("Brain", "replication", "spatialLIBD dorsolateral prefrontal cortex",
        "doi:10.1038/s41593-020-00787-0 (Maynard 2021 Nat Neurosci); publication reports three donors, sample mapping unverified",
        "dataset_title and publication")),
    ("BR_DEGRADED_MIRZAZADEH2023", ("Brain", "replication", "Degraded fresh frozen (brain)",
        "doi:10.1038/s41467-023-36071-5 (Mirzazadeh 2023 Nat Commun); shared with bowel development group",
        "publication; cross-organ publication link")),
    ("BR_PD_VICARI2024", ("Brain", "replication", "PD striatum MALDI and Visium",
        "doi:10.1038/s41587-023-01937-y (Vicari 2024 Nat Biotechnol)", "dataset_title and publication")),
    ("BR_EPEN_DONSON2022", ("Brain", "replication", "PFA ependymoma wound repair",
        "doi:10.1093/neuonc/noac079.165 (Donson 2022 Neuro-Oncology abstract, 14 samples)", "dataset_title and publication")),
    ("BR_10X_CEREBELLUM_2020", ("Brain", "replication", "10x Human cerebellum targeted and WTA (same specimen)",
        "10x Genomics dataset pages; TENX27 and TENX56 share spot count and image size",
        "shared specimen evidence from metadata")),
    ("BR_10X_GBM_2020", ("Brain", "replication", "10x Human glioblastoma targeted and WTA (same specimen)",
        "10x Genomics dataset pages; TENX30 and TENX31 share spot count and image size",
        "shared specimen evidence from metadata")),
    ("BR_10X_BRAINCANCER_2023", ("Brain", "replication", "10x Human brain cancer 11 mm FFPE", "10x Genomics dataset page", "single dataset")),
])

ASSIGN = {}
for sid in ids("MISC", 33, 73):
    ASSIGN[sid] = "BOW_COLONMAP_HEISER2023"
for sid in ids("ZEN", 36, 49):
    ASSIGN[sid] = "BOW_ZEN_CMS2023"
for sid in ["MEND33", "MEND34", "MEND35", "MEND36"]:
    ASSIGN[sid] = "BOW_ILEUM_BERGENSTRAHLE2022"
for sid in ["MEND91", "MEND92", "MEND93", "MEND95", "MEND96"]:
    ASSIGN[sid] = "BOW_DEGRADED_MIRZAZADEH2023"
ASSIGN["TENX152"] = "BOW_TENX152_OLIVEIRA2024"
ASSIGN.update({"TENX28": "BOW_10X_CRC_2020", "TENX29": "BOW_10X_CRC_2020"})
ASSIGN["TENX49"] = "BOW_10X_INTESTINE_2022"
ASSIGN["TENX70"] = "BOW_10X_CRC11MM_2023"
for sid in ["TENX89", "TENX90", "TENX91", "TENX92"]:
    ASSIGN[sid] = "BOW_10X_POSTXENIUM_2023"
for sid in ids("NCBI", 692, 714) + ["NCBI599"]:
    ASSIGN[sid] = "KID_LAKE_ATLAS2023"
for sid in ids("NCBI", 562, 568):
    ASSIGN[sid] = "KID_PAPILLA_CANELA2023"
for sid in ["MEND48", "MEND49", "MEND54", "NCBI538", "NCBI539", "NCBI540"]:
    ASSIGN[sid] = "KID_PFA_GRACIA2021"
ASSIGN["TENX71"] = "KID_10X_FFPE_2023"
for sid in ids("INT", 1, 24):
    ASSIGN[sid] = "KID_TLS_MEYLAN2022"
for sid in ids("MISC", 1, 12):
    ASSIGN[sid] = "BR_SPATIALLIBD_MAYNARD2021"
for sid in ["MEND63", "MEND64", "MEND65", "MEND66", "MEND67", "MEND68"]:
    ASSIGN[sid] = "BR_DEGRADED_MIRZAZADEH2023"
for sid in ids("NCBI", 653, 657):
    ASSIGN[sid] = "BR_PD_VICARI2024"
for sid in ids("NCBI", 628, 641):
    ASSIGN[sid] = "BR_EPEN_DONSON2022"
ASSIGN.update({"TENX27": "BR_10X_CEREBELLUM_2020", "TENX56": "BR_10X_CEREBELLUM_2020"})
ASSIGN.update({"TENX30": "BR_10X_GBM_2020", "TENX31": "BR_10X_GBM_2020"})
ASSIGN["TENX73"] = "BR_10X_BRAINCANCER_2023"

# Rule table: (rule_id, slide ids, action, detail)
EXCLUDE_RULES = [
    ("R1_organoid", ["NCBI538", "NCBI539", "NCBI540"], "excluded",
     "HEST disease_state Treated and subseries kidney_organoid: not primary human tissue"),
    ("R2_identity_conflict", ["MEND48", "MEND49", "MEND54"], "excluded",
     "Identical spot count, image size and pixel size to organoid arrays NCBI539, NCBI540 and NCBI538 respectively; identity unverified"),
    ("R3_probable_duplicate", ["NCBI599"], "excluded",
     "Identical spot count (3007), gene count (33538), image size (10470x11293) and pixel size to NCBI714; kept in group, excluded to avoid double counting"),
    ("R4_targeted_panel", ["TENX28", "TENX30", "TENX56"], "excluded",
     "Targeted panel (1142, 1253 or 1186 genes), not whole transcriptome; would collapse the shared assay intersection"),
    ("R5_panel_metadata_conflict", ["TENX27"], "excluded",
     "Title says whole transcriptome but nb_genes is 1186, identical to targeted TENX56; unresolved"),
]
FLAG_RULES = [
    ("F1_pilot_exploratory", sorted(LOCAL12), "flag",
     "Examined in pilot; remains exploratory per protocol, still eligible for the development analysis"),
    ("F2_cross_organ_publication", ["MEND91", "MEND92", "MEND93", "MEND95", "MEND96", "MEND63", "MEND64", "MEND65", "MEND66", "MEND67", "MEND68"], "flag",
     "Same publication (Mirzazadeh 2023) supplies bowel development and brain replication slides; not independent across organs"),
    ("F3_technology_title_conflict", ["TENX152"], "flag",
     "Title and link describe Visium HD, but HEST says Visium and local spot spacing is about 100 um (Visium grid, see adapter_checks.csv); spot-level treatment kept"),
    ("F4_shared_publication_kidney_organoid", ["NCBI538", "NCBI539", "NCBI540"], "flag",
     "Organoid arrays in the same publication as the excluded human PFA arrays"),
    ("F5_spot_count_sensitivity", None, "flag", f"Fewer than {SPOT_SENSITIVITY_MIN} spots under tissue (sensitivity only)"),
    ("F6_single_slide_group", None, "flag", "Study group contains one slide; not a credible independent group by itself"),
    ("F7_metadata_patient_missing_donor", None, "flag", "No donor label in HEST patient column; donor unknown"),
]

TISSUE_CLASS = {"Healthy": "healthy", "Diseased": "diseased", "Cancer": "tumour", "Tumor": "tumour", "Treated": "organoid"}


def panel_class(nb):
    n = int(nb)
    if n < 5000:
        return "targeted"
    if n in (33538, 36601):
        return "wta_visium_v1_era"
    return "wta_cytassist_or_other"


def specimen_key(sub, sid):
    m = re.search(r"(V\d+[A-Z]\d+-\d+)", sub)
    if m:
        return m.group(1)
    m = re.match(r"(\d{4})_AS", sub)
    if m:
        return m.group(1)
    return sub.strip()


def preservation(row):
    if row["preservation_method"].strip():
        return row["preservation_method"].strip(), "manifest"
    low = row["subseries"].lower()
    if " ffpe_" in low or low.endswith("ffpe"):
        return "FFPE", "subseries keyword"
    if " frozen_" in low:
        return "Fresh Frozen", "subseries keyword"
    return "unknown", "not in manifest"


def hf_listing():
    import csv as _csv
    listed = defaultdict(dict)
    if not LIST_CSV.exists():
        return listed
    with LIST_CSV.open(encoding="utf-8", newline="") as f:
        for r in _csv.DictReader(f):
            name = r["path"].split("/")[-1]
            sid = name.split(".")[0].replace("_cellvit_seg", "")
            key = r["folder"]
            if key == "cellvit_seg" and name.endswith(".parquet"):
                listed[sid]["cellvit_parquet_bytes"] = int(r["bytes"])
            elif key == "st" and name.endswith(".h5ad"):
                listed[sid]["st_bytes"] = int(r["bytes"])
            elif key == "patches" and name.endswith(".h5"):
                listed[sid]["patches_bytes"] = int(r["bytes"])
    return listed


def local_barcode_counts():
    path = OUT / "adapter_checks.csv"
    if not path.exists():
        return {}
    with path.open(encoding="utf-8", newline="") as f:
        return {r["slide_id"]: int(r["n_patch_barcodes"]) for r in csv.DictReader(f) if r["status"] == "pass"}


def build():
    cand = rows()
    local_n = local_barcode_counts()
    listing = hf_listing()
    cohort, exclusions, source, per_slide = [], [], [], {}
    rule_hits = defaultdict(list)
    for rule_id, sids, action, detail in EXCLUDE_RULES:
        for s in sids:
            rule_hits[s].append((rule_id, action, detail))
    flag_hits = defaultdict(list)
    for rule_id, sids, action, detail in FLAG_RULES:
        for s in sids or []:
            flag_hits[s].append((rule_id, detail))
    all_ids = {r["id"] for r in cand}
    for rid, sids, _, _ in EXCLUDE_RULES + FLAG_RULES:
        for s in sids or []:
            if s not in all_ids:
                raise ValueError(f"rule {rid} names unknown slide {s}")
    if set(ASSIGN) != all_ids:
        raise ValueError(f"unassigned or extra slides: {sorted(all_ids ^ set(ASSIGN))}")
    siblings = Counter(ASSIGN.values())
    group_slides = defaultdict(list)
    for r in cand:
        group_slides[ASSIGN[r["id"]]].append(r["id"])

    for r in sorted(cand, key=lambda x: (x["organ"], x["id"])):
        sid, organ = r["id"], r["organ"]
        study = ASSIGN[sid]
        meta_organ, role, _, _, _ = (STUDIES[study][0], STUDIES[study][1], None, None, None)
        if meta_organ != organ:
            raise ValueError(f"{sid} assigned to {study} of another organ")
        patient = r["patient"].strip()
        donor = f"{study}:{patient}" if patient else ""
        identity = "source_patient_label" if donor else "unknown"
        reasons = []
        excl = rule_hits.get(sid, [])
        eligible = 0 if excl else 1
        if excl:
            reasons += [f"excluded:{rid}" for rid, _, _ in excl]
        else:
            reasons.append("eligible")
        flags = [rid for rid, _ in flag_hits.get(sid, [])]
        spots = int(r["spots_under_tissue"])
        spot_src = "manifest"
        if sid in local_n:
            spots = local_n[sid]
            spot_src = "local_barcodes"
        if spots < SPOT_SENSITIVITY_MIN:
            flags.append("F5_spot_count_sensitivity")
        if len(group_slides[study]) == 1:
            flags.append("F6_single_slide_group")
        if not donor:
            flags.append("F7_metadata_patient_missing_donor")
        flags = sorted(set(flags))
        pres, pres_src = preservation(r)
        tclass = TISSUE_CLASS.get(r["disease_state"], "unknown")
        pclass = panel_class(r["nb_genes"])
        cohort.append({
            "slide_id": sid, "organ": organ, "study_id": study, "donor_id": donor,
            "identity_status": identity, "role": role, "eligible": eligible,
            "reason": ";".join(reasons + ["flag:" + f for f in flags] + ["n_spots_source:" + spot_src]),
            "n_spots": spots,
        })
        for rid, action, detail in excl:
            exclusions.append({"slide_id": sid, "organ": organ, "study_id": study, "action": action,
                               "rule_id": rid, "detail": detail})
        for rid, detail in flag_hits.get(sid, []):
            exclusions.append({"slide_id": sid, "organ": organ, "study_id": study, "action": "flag",
                               "rule_id": rid, "detail": detail})
        if "F5_spot_count_sensitivity" in flags:
            exclusions.append({"slide_id": sid, "organ": organ, "study_id": study, "action": "flag",
                               "rule_id": "F5_spot_count_sensitivity",
                               "detail": f"{spots} spots under tissue"})
        lst = listing.get(sid, {})
        source.append({
            "slide_id": sid, "organ": organ, "dataset_title": r["dataset_title"], "study_id": study,
            "study_basis": STUDIES[study][4], "publication_or_source": STUDIES[study][3],
            "subseries": r["subseries"], "specimen_key": specimen_key(r["subseries"], sid),
            "manifest_patient_label": patient, "donor_id": donor, "preservation": pres,
            "preservation_source": pres_src, "disease_state": r["disease_state"], "tissue": r["tissue"],
            "tissue_class": tclass, "nb_genes": r["nb_genes"], "panel_class": pclass,
            "spots_under_tissue_manifest": r["spots_under_tissue"], "n_spots": spots,
            "n_spots_source": spot_src, "pixel_size_um_estimated": r["pixel_size_um_estimated"],
            "pixel_size_um_embedded": r["pixel_size_um_embedded"], "fullres_px_width": r["fullres_px_width"],
            "fullres_px_height": r["fullres_px_height"], "hf_st_listed": int("st_bytes" in lst),
            "hf_patches_listed": int("patches_bytes" in lst),
            "hf_cellvit_parquet_listed": int("cellvit_parquet_bytes" in lst),
            "local_cache": int(sid in LOCAL12), "eligible": eligible,
            "study_link": r["study_link"], "download_link": r["download_page_link1"],
        })
        per_slide[sid] = dict(organ=organ, study=study, donor=donor, eligible=eligible, spots=spots,
                              pres=pres, tclass=tclass, pclass=pclass, excl=[x[0] for x in excl],
                              listing=lst, role=role)
    return cohort, exclusions, source, per_slide, group_slides


def write_csv(path, records, fields=None):
    fields = fields or list(records[0].keys())
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(records)
    tmp.replace(path)


def ess(per_slide, organ):
    """Cumulative intersections for one organ, returning a list of stage dicts."""
    slides = {s: v for s, v in per_slide.items() if v["organ"] == organ}
    stages = OrderedDict()

    def summarize(label, keep):
        sel = {s: v for s, v in slides.items() if keep(v)}
        studies = {v["study"] for v in sel.values()}
        known = {v["donor"] for v in sel.values() if v["donor"]}
        known_slides = [s for s, v in sel.items() if v["donor"]]
        unknown = [s for s, v in sel.items() if not v["donor"]]
        unknown_studies = {sel[s]["study"] for s in unknown}
        per_study = Counter(v["study"] for v in sel.values())
        n_tot = sum(per_study.values())
        kish = (n_tot ** 2) / sum(n * n for n in per_study.values()) if per_study else 0.0
        credible = [g for g, n in per_study.items() if n >= 2]
        stages[label] = {
            "organ": organ, "stage": label, "slides": len(sel), "studies": len(studies),
            "slides_known_donor": len(known_slides), "known_donors": len(known),
            "slides_unknown_donor": len(unknown),
            "donor_units_lower": len(known) + len(unknown_studies),
            "donor_units_upper": len(known) + len(unknown),
            "ffpe": sum(v["pres"] == "FFPE" for v in sel.values()),
            "fresh_frozen": sum(v["pres"] == "Fresh Frozen" for v in sel.values()),
            "pfa": sum(v["pres"].startswith("PFA") for v in sel.values()),
            "preservation_unknown": sum(v["pres"] == "unknown" for v in sel.values()),
            "healthy": sum(v["tclass"] == "healthy" for v in sel.values()),
            "diseased": sum(v["tclass"] == "diseased" for v in sel.values()),
            "tumour": sum(v["tclass"] == "tumour" for v in sel.values()),
            "organoid": sum(v["tclass"] == "organoid" for v in sel.values()),
            "studies_with_ge2_slides": len(credible),
            "kish_effective_studies_slide_weighted": round(kish, 2),
            "wta": sum(v["pclass"] != "targeted" for v in sel.values()),
            "targeted": sum(v["pclass"] == "targeted" for v in sel.values()),
            "verification": "metadata-only; local files for 12 bowel slides only",
        }
        return sel

    summarize("A_nominal_candidates", lambda v: True)
    summarize("B_minus_duplicate_or_identity_conflict", lambda v: not ({"R2_identity_conflict", "R3_probable_duplicate"} & set(v["excl"])))
    summarize("C_minus_organoid", lambda v: not ({"R1_organoid", "R2_identity_conflict", "R3_probable_duplicate"} & set(v["excl"])))
    eligible = summarize("D_eligible_whole_transcriptome_non_organoid", lambda v: v["eligible"] == 1)
    summarize("E_eligible_fresh_frozen_only", lambda v: v["eligible"] == 1 and v["pres"] == "Fresh Frozen")
    summarize("F_eligible_ffpe_only", lambda v: v["eligible"] == 1 and v["pres"] == "FFPE")
    summarize("G_eligible_healthy_only", lambda v: v["eligible"] == 1 and v["tclass"] == "healthy")
    summarize("H_eligible_tumour_only", lambda v: v["eligible"] == 1 and v["tclass"] == "tumour")
    summarize("I_eligible_local_cache_only", lambda v: v["eligible"] == 1 and v["local"])
    return list(stages.values())


def main():
    cohort, exclusions, source, per_slide, group_slides = build()
    for sid, v in per_slide.items():
        v["local"] = sid in LOCAL12
    write_csv(OUT / "cohort.csv", cohort, ["slide_id", "organ", "study_id", "donor_id", "identity_status",
                                           "role", "eligible", "reason", "n_spots"])
    write_csv(OUT / "exclusion_log.csv", exclusions, ["slide_id", "organ", "study_id", "action", "rule_id", "detail"])
    write_csv(OUT / "source_map.csv", source)
    stages = []
    for organ in PLAN["organs"]:
        stages += ess(per_slide, organ)
    write_csv(OUT / "ess_by_organ.csv", stages)
    strata = []
    for study in STUDIES:
        members = [s for s, v in per_slide.items() if v["study"] == study]
        if not members:
            continue
        strata.append({
            "study_id": study, "organ": STUDIES[study][0], "role": STUDIES[study][1],
            "label": STUDIES[study][2], "slides": len(members),
            "eligible_slides": sum(per_slide[s]["eligible"] for s in members),
            "known_donors": len({per_slide[s]["donor"] for s in members if per_slide[s]["donor"]}),
            "tissue_classes": ";".join(sorted({per_slide[s]["tclass"] for s in members})),
            "preservation": ";".join(sorted({per_slide[s]["pres"] for s in members})),
            "panel_classes": ";".join(sorted({per_slide[s]["pclass"] for s in members})),
            "spots_total": sum(per_slide[s]["spots"] for s in members),
            "publication_or_source": STUDIES[study][3],
        })
    write_csv(OUT / "study_strata.csv", strata)
    print("cohort rows", len(cohort), "eligible", sum(c["eligible"] for c in cohort))
    print("studies", len(strata), "exclusion log rows", len(exclusions))


if __name__ == "__main__":
    main()
