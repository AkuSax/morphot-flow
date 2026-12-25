"""Configuration, provenance classification, and STPath token mappings for Phase 2 Stream 2B."""

P1_STUDY_PROVENANCE = {
    "GSE351850 breast atlas": "PROVEN_DISJOINT",
    "GSE311609 lung and breast": "PROVEN_DISJOINT",
    "GSE349917 brain tumours": "PROVEN_DISJOINT",
    "GSE312932 systemic sclerosis skin": "PROVEN_DISJOINT",
    "GSE335962 bone marrow": "PROVEN_DISJOINT",
    "GSE300147 head and neck": "PROVEN_DISJOINT",
    "Zenodo 15789780 kidney": "PROVEN_DISJOINT",
    "Zenodo 17508360 diabetic skin": "PROVEN_DISJOINT",
}

P2_COHORT_PROVENANCE = {
    "L": "NO_MATCHING_IDENTIFIER_FOUND",     # GSE273378: submitted 2024-07-29, public 2026-01-26
    "B-V": "PROVEN_DISJOINT",                # GSE359140: submitted 2026-12-10, public 2026-12-15
    "B-HD": "PROVEN_DISJOINT",               # GSE359140: submitted 2026-12-10, public 2026-12-15
    "H": "NO_MATCHING_IDENTIFIER_FOUND",     # Zenodo 24721402 v10; concept v1.0 was 2024-12-10
}

# Exact STPath organ_voc strings (case-sensitive! note "Ovary" vs "ovary" bug in STPath).
# Verified against stpath_utils_constants.py organ_voc:
# ["<pad>", "<mask>", "<unk>", "Spinal cord", "Brain", "Breast", "Bowel", "Skin", "Heart",
#  "Kidney", "Prostate", "Lung", "Liver", "Uterus", "Bone", "Muscle", "Eye", "Pancreas",
#  "Mouth", "Ovary", "Glioma", "Glioblastoma", "Stomach", "Colon", "Others"]
STPATH_ORGAN_VOC = {
    "Spinal cord", "Brain", "Breast", "Bowel", "Skin", "Heart", "Kidney", "Prostate",
    "Lung", "Liver", "Uterus", "Bone", "Muscle", "Eye", "Pancreas", "Mouth", "Ovary",
    "Glioma", "Glioblastoma", "Stomach", "Colon", "Others",
}

STPATH_TECH_VOC = {
    "Spatial Transcriptomics", "Visium", "Xenium", "Visium HD",
}

P1_SECTION_ORGAN = {
    # GSE351850 breast atlas
    **{f"NB0{i}": "Breast" for i in range(1, 7)},
    # GSE311609 lung NSCLC
    "NC05": "Lung", "NC06": "Lung", "NC07": "Lung", "NC08": "Lung",
    # GSE349917 brain tumours (gliomas and brain metastases)
    "ND01": "Brain",          # breast met to brain
    "ND02": "Glioblastoma",   # GBM
    "ND03": "Glioma",         # Grade 3 glioma
    "ND04": "Brain",          # kidney met to brain
    "ND05": "Brain",          # lung met to brain
    "ND06": "Brain",          # melanoma met to brain
    "ND07": "Brain",          # normal brain
    "ND08": "Brain",          # thyroid met to brain
    # GSE312932 systemic sclerosis skin
    **{f"NE0{i}": "Skin" for i in range(1, 9)},
    # GSE335962 bone marrow
    "NF01": "Bone", "NF02": "Bone", "NF03": "Bone",
    # GSE300147 head and neck SCC
    "NG01": "Others", "NG03": "Others", "NG08": "Others",
    # Zenodo 15789780 kidney
    "NH01": "Kidney", "NH03": "Kidney", "NH04": "Kidney",
    # Zenodo 17508360 diabetic skin
    **{f"NI0{i}": "Skin" for i in range(1, 5)},
}

# Verified from visium_prospective/gates_results.json G4 metadata
P2_SECTION_ORGAN = {
    # L (GSE273378 lung FFPE)
    "GSM8427428": "Lung", "GSM8427429": "Lung", "GSM8427430": "Lung", "GSM8427431": "Lung",
    "GSM8427432": "Lung", "GSM8427433": "Lung", "GSM8427434": "Lung", "GSM8427435": "Lung",
    "GSM8427436": "Lung", "GSM8427437": "Lung", "GSM8427438": "Lung", "GSM8427439": "Lung",
    "GSM8427440": "Lung", "GSM8427441": "Lung", "GSM8427442": "Lung", "GSM8427443": "Lung",
    # B-V (GSE359140 breast CytAssist 55um)
    "GSM10279691": "Breast", "GSM10279693": "Breast", "GSM10279694": "Breast",
    "GSM10279695": "Breast", "GSM10279696": "Breast", "GSM10279697": "Breast",
    "GSM10279698": "Breast", "GSM10279699": "Breast", "GSM10279700": "Breast",
    "GSM10279701": "Breast",
    # B-HD (GSE359140 HD 8um: GSM10279703 is breast, GSM10279704/705 are prostate!)
    "GSM10279703": "Breast",
    "GSM10279704": "Prostate",
    "GSM10279705": "Prostate",
    # H (Zenodo 24721402 liver HD)
    "M1": "Liver", "M2": "Liver", "M6": "Liver", "M6_M2-M2tissue": "Liver",
}

P2_COHORT_TECH = {
    "L": "Visium",
    "B-V": "Visium",
    "B-HD": "Visium HD",
    "H": "Visium HD",
}

# Exact ORF case normalization needed by STPath's case-sensitive symbol2ensembl.json
ORF_CASE_FIXES = {
    "C11ORF96": "C11orf96",
    "C1ORF43": "C1orf43",
}


def normalize_gene_symbol_for_stpath(symbol, symbol2gene):
    """Map gene symbol to STPath's symbol2gene key with ORF-case normalization.
    Checks exact hit first, then explicit ORF fix, then generic CxORFyy -> Cxorfyy fallback."""
    s = str(symbol).strip()
    if s in symbol2gene:
        return s
    up = s.upper()
    if up in ORF_CASE_FIXES and ORF_CASE_FIXES[up] in symbol2gene:
        return ORF_CASE_FIXES[up]
    import re
    m = re.fullmatch(r"(C(?:\d+|X|Y))ORF(\d+[A-Z0-9]*)", up)
    if m:
        cand = f"{m.group(1)}orf{m.group(2)}"
        if cand in symbol2gene:
            return cand
    return None
