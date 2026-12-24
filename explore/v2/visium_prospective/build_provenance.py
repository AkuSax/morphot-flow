"""Build provenance.json for the three staged Visium / Visium HD cohorts.

METADATA ONLY. Reads: the three staging manifests, GEO series matrices and the GEO file list (copied into
geo_metadata/), two Zenodo record JSONs, HEST v1.1.0 / v1.3.0 metadata tables, MoLF split files (ref/),
the A1 manifest and visium_supply.json. It never opens a count matrix, never reads an RNA outcome and never
touches the network or Git.

Run from morphot_flow:  .\\run.ps1 python explore/v2/visium_prospective/build_provenance.py
"""
import csv
import glob
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
FLOW = HERE.parents[2]                 # morphot_flow
ROOT = FLOW.parent                     # new-chat
MANIFESTS = ROOT / "work" / "staging_manifests"
GEO = HERE / "geo_metadata"
REF = HERE / "ref"
HEST13 = FLOW / "local" / "explore" / "w2" / "HEST_v1_3_0.csv"
HEST11 = REF / "data_Hest_Bench_HEST_v1_1_0.csv"
A1 = FLOW / "explore" / "v2" / "a1_data_audit" / "manifest.json"
SUPPLY = FLOW / "explore" / "v2" / "a6_protocol" / "visium_supply.json"
MOLF_GENES = FLOW / "explore" / "v2" / "molf_audit" / "molf_genes.yaml"
OUT = HERE / "provenance.json"


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def rel(p):
    p = Path(p).resolve()
    for base in (ROOT, ):
        try:
            return p.relative_to(base).as_posix()
        except ValueError:
            pass
    return p.as_posix()


class UF:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        self.p[self.find(a)] = self.find(b)

    def groups(self, items):
        g = defaultdict(list)
        for i in items:
            g[self.find(i)].append(i)
        return sorted((sorted(v) for v in g.values()), key=lambda v: (-len(v), v[0]))


def toks(s):
    return set(re.findall(r"[a-z0-9]+", s.lower())) - {"the", "of", "and", "in", "a", "for", "with", "to", "by", "on"}


def jacc(a, b):
    a, b = toks(a), toks(b)
    return len(a & b) / max(1, len(a | b))


# ---------------------------------------------------------------- cohort 1: GSE273378 lung FFPE Visium
def lung():
    m = json.load(open(MANIFESTS / "gse273378.json", encoding="utf-8"))
    mapping = {r["GSM_ID"]: r for r in csv.DictReader(open(GEO / "zenodo21842070_HE_image_GSM_mapping.csv", encoding="utf-8-sig"))}
    samples = []
    for s in m["series_matrix_metadata"]["samples"]:
        c = {x.split(": ", 1)[0]: x.split(": ", 1)[1] for x in s["characteristics"]}
        mp = mapping[s["gsm"]]
        sf = next(v for k, v in m["scalefactors"].items() if k.startswith(s["gsm"]))
        th = m["tiff_headers"][mp["Filename"]]
        slide = c["slide id"]
        phys, area = slide.rsplit("-", 1)
        cav = []
        if "flipped" in mp["Filename"]:
            cav.append("flipped_tiff: single-page re-saved image, 72-dpi placeholder resolution tags; orientation vs Space Ranger coordinates must pass gate G2")
        if c["passed qc"] != "TRUE":
            cav.append("authors_passed_qc=FALSE")
        if th["samplesperpixel"] == 4:
            cav.append("tiff_has_alpha_channel (4 samples per pixel)")
        samples.append({
            "gsm": s["gsm"], "sample_id": s["title"], "donor": c["patient id"], "block": c["block id"],
            "slide_id": slide, "physical_slide": phys, "capture_area": area, "image_file": mp["Filename"],
            "platform_id": s["platform"], "preservation": c["sample type"], "sequence_batch": c["sequence batch"],
            "site": c["site"], "authors_passed_qc": c["passed qc"] == "TRUE", "stage": c["tnm 8th_edition_stage"],
            "mpp_scalefactors": sf["derived_mpp_55um_spot"], "mpp_aperio_header": th["aperio_desc_mpp"],
            "tiff_shape": th["page0_shape"], "caveats": cav,
        })
    uf = UF()
    for s in samples:
        uf.union("D:" + s["donor"], "S:" + s["physical_slide"])
    comps = []
    for g in uf.groups(sorted({"D:" + s["donor"] for s in samples} | {"S:" + s["physical_slide"] for s in samples})):
        comps.append({"donors": sorted(x[2:] for x in g if x[0] == "D"), "physical_slides": sorted(x[2:] for x in g if x[0] == "S"),
                      "sections": sorted(s["gsm"] for s in samples if "D:" + s["donor"] in g)})
    ufq = UF()
    qc = [s for s in samples if s["authors_passed_qc"]]
    for s in qc:
        ufq.union("D:" + s["donor"], "S:" + s["physical_slide"])
    comps_qc = []
    for g in ufq.groups(sorted({"D:" + s["donor"] for s in qc} | {"S:" + s["physical_slide"] for s in qc})):
        comps_qc.append({"donors": sorted(x[2:] for x in g if x[0] == "D"), "physical_slides": sorted(x[2:] for x in g if x[0] == "S"),
                         "sections": sorted(s["gsm"] for s in qc if "D:" + s["donor"] in g)})
    donors = sorted({s["donor"] for s in samples})
    multi = {d: [s["gsm"] for s in samples if s["donor"] == d] for d in donors if sum(1 for s in samples if s["donor"] == d) > 1}
    mpps = [s["mpp_scalefactors"] for s in samples]
    return {
        "cohort_id": m["cohort_id"], "accessions": m["accessions"],
        "titles": {"geo_series": m["series_matrix_metadata"]["series_title"][0],
                   "zenodo": json.load(open(GEO / "zenodo21842070_record.json"))["metadata"]["title"]},
        "publication": {"doi": "10.1038/s41467-026-70600-2", "pmid": "41876493", "journal": "Nature Communications (2026)",
                        "source": "Zenodo 21842070 record related_identifiers/description"},
        "license": {"stated": m["license"], "zenodo_record": json.load(open(GEO / "zenodo21842070_record.json"))["metadata"]["license"]["id"],
                    "geo": "no explicit license field in the staged GEO metadata (open GEO)"},
        "platform": {"name": m["platform"], "assay": "10x Visium FFPE", "spot_diameter_um": 55, "center_pitch_um": 100,
                     "bin_layout": "native hexagonal spots", "mpp_range_scalefactors": [min(mpps), max(mpps)],
                     "mpp_aperio_header": 0.5036},
        "counts": {"sections": len(samples), "donors": len(donors), "blocks": len({s["block"] for s in samples}),
                   "physical_slides": len({s["physical_slide"] for s in samples}), "image_files": m["summary"]["zenodo_tif_count"],
                   "tar_members": m["summary"]["tar_member_count"], "authors_qc_pass_sections": sum(s["authors_passed_qc"] for s in samples),
                   "authors_qc_pass_donors": len({s["donor"] for s in samples if s["authors_passed_qc"]}),
                   "flipped_tiffs": sum("flipped" in s["image_file"] for s in samples)},
        "donors_with_multiple_sections": multi,
        "donor_slide_components": comps,
        "confirmatory_donor_slide_components": comps_qc,
        "samples": sorted(samples, key=lambda s: s["gsm"]),
        "gcs": {"prefix": m["gcs_verification"]["gcs_prefix"], "bytes": m["gcs_verification"]["gcs_bytes"],
                "verified_exact_match": m["gcs_verification"]["verified_exact_match"], "file_count": m["gcs_verification"]["file_count"]},
        "caveats": [
            "LM_SD_6 (GSM8427435, donor 9475, slide SNV10N16-321-B) has authors' passed_qc=FALSE; it is the donor's only section and its TIFF has an alpha channel.",
            "Two TIFFs are 'flipped' (V10N16-321_D1 -> GSM8427437, V10N16-322_A1 -> GSM8427428): single-page, 72-dpi placeholder tags, no pyramid.",
            "Scale conflict: scalefactors imply 0.4258-0.4264 um/px (spot_diameter_fullres / 55 um) but the Aperio header says 0.5036 um/px (18% apart). Resolve with gate G1 (spot pitch in pixels) before any patch is cut.",
            "Four physical slides carry 16 capture areas; donors 30868 and 21448 each have two blocks on different slides, so slides 322/323/324 form one donor-slide component (10 donors) and slide 321 another (4 donors).",
            "All samples are labelled 'validation cohort'; a discovery cohort is not in the deposit.",
            "Sequence batch 1 holds only four sections (the '1216' sample ids).",
        ],
    }


# ---------------------------------------------------------------- cohort 2: GSE359140 SIMPlex
def parse_series(path):
    rows = defaultdict(list)
    for line in gzip.open(path, "rt", encoding="utf-8", errors="replace"):
        if line.startswith("!"):
            p = line.rstrip("\n").split("\t")
            rows[p[0]].append([x.strip('"') for x in p[1:]])
    return rows


def simplex():
    m = json.load(open(MANIFESTS / "gse359140.json", encoding="utf-8"))
    samples, series_titles, hashes = [], set(), {}
    for f in sorted(GEO.glob("GSE359140-GPL*_series_matrix.txt.gz")):
        hashes[f.name] = sha(f)
        r = parse_series(f)
        series_titles.add(r["!Series_title"][0][0])
        n = len(r["!Sample_geo_accession"][0])
        for i in range(n):
            sup = [v[0][i].split("/")[-1] for k, v in r.items() if k.startswith("!Sample_supplementary_file") and len(v[0]) > i and v[0][i]]
            ch = [c[i] for c in r["!Sample_characteristics_ch1"]]
            samples.append({
                "gsm": r["!Sample_geo_accession"][0][i], "title": r["!Sample_title"][0][i], "platform_id": r["!Sample_platform_id"][0][i],
                "source": r["!Sample_source_name_ch1"][0][i], "characteristics": ch, "supplementary": sup})
    out_spatial, out_sn, mouse = [], [], []
    for s in sorted(samples, key=lambda x: int(x["gsm"][3:])):
        t = s["title"]
        if "snRNA" in t:
            donors = re.findall(r"(patient\d+|pt\d+|MB_\d+)", t)
            s2 = {"gsm": s["gsm"], "title": t, "platform_id": s["platform_id"], "libraries": re.findall(r"filtered_feature_bc_matrix", " ".join(s["supplementary"])) and
                  sorted({x.split("_", 1)[1].replace("_filtered_feature_bc_matrix.h5", "") for x in s["supplementary"] if x.endswith(".h5")}),
                  "donor_tokens": donors}
            out_sn.append(s2)
            continue
        if s["source"] == "brain":
            mouse.append({"gsm": s["gsm"], "title": t})
            continue
        hd = "Visium HD" in t
        tag = "BC" if "Breast" in t else "PC"
        mm = re.search(r"(visHD?(?:BC|PC)_)(patient\d+(?:_\d+)?|pt\d+)", t) or re.search(r"(vis(?:HD)?(?:BC|PC)_)(patient\d+(?:_\d+)?|pt\d+)", " ".join(s["supplementary"]))
        lib = mm.group(2)
        donor = re.sub(r"_\d+$", "", lib)
        pres = "FFPE" if "FFPE" in t else "fresh frozen"
        he = [x for x in s["supplementary"] if x.endswith("_HE.tif.gz")]
        cav = []
        if lib != donor:
            cav.append("two sections from the same donor (fresh frozen)")
        out_spatial.append({
            "gsm": s["gsm"], "donor": f"{tag}:{donor}", "library": lib, "organ": "breast" if tag == "BC" else "prostate",
            "assay": "Visium HD (8 um bins deposited)" if hd else "Visium CytAssist 55 um", "layout": "square 8 um bins" if hd else "55 um spots",
            "platform_id": s["platform_id"], "preservation": pres, "he_image": he[0] if he else None,
            "cytassist_image": next((x for x in s["supplementary"] if x.endswith("_CytAssist.tif.gz")), None),
            "files": len(s["supplementary"]), "caveats": cav})
    # donor sharing across spatial sections
    by_donor = defaultdict(list)
    for s in out_spatial:
        by_donor[s["donor"]].append(s["gsm"])
    donors = sorted(by_donor)
    shared = {d: v for d, v in by_donor.items() if len(v) > 1}
    # conservative blocks: spatial donors that were pooled in the same snRNA library
    uf = UF()
    for d in donors:
        uf.find(d)
    for s in out_sn:
        toks_ = [t for t in s["donor_tokens"] if t.startswith(("patient", "pt"))]
        keys = [("PC:" if t.startswith("pt") else "BC:") + t for t in toks_]
        for a, b in zip(keys, keys[1:]):
            uf.union(a, b)
    conservative = [g for g in uf.groups(donors)]
    cyt_donors = sorted({s["donor"] for s in out_spatial if s["assay"].startswith("Visium Cyt")})
    conservative_cyt = [sorted(set(g) & set(cyt_donors)) for g in conservative if set(g) & set(cyt_donors)]
    # tar listing
    fl = [l.rstrip("\n").split("\t") for l in open(GEO / "filelist.txt", encoding="utf-8")][1:]
    members = [r for r in fl if r[0] == "File"]
    ext = Counter()
    for r in members:
        n = r[1]
        ext[("tif.gz" if n.endswith(".tif.gz") else n.rsplit(".", 2)[-2] + "." + n.rsplit(".", 1)[-1] if n.endswith(".gz") else n.rsplit(".", 1)[-1])] += 1
    snpool_components = [g for g in conservative if len(g) > 1]
    return {
        "cohort_id": m["cohort"], "accessions": [m["accession"]],
        "titles": {"geo_series": sorted(series_titles)[0]},
        "publication": {"doi": None, "pmid": None, "bioproject": "PRJNA1576438", "note": "No article DOI/PMID in the staged metadata; preprint/paper linkage unverified."},
        "license": {"stated": None, "geo": "no explicit license field in the staged GEO series matrices (open GEO)",
                    "usage_terms": {
                        "governing": "NCBI/GEO standard data-use policy: GEO data are public, NCBI places no restriction on their use or distribution, submitters may hold rights; cite the series and the submitters.",
                        "submitter": "KTH Royal Institute of Technology (contact Marcos Abreu Machado); series public 2026-12-15; BioProject PRJNA1576438; no article citation yet; processed objects and code on Zenodo doi:10.5281/zenodo.25015898.",
                        "controlled_access_twin": "Visium libraries of six breast-cancer sections are also at EGA EGAD00001016794 (controlled access); not used.",
                        "our_use": "read-only analysis; cite GSE359140 / PRJNA1576438; no redistribution of raw images or matrices; no re-identification; contact the submitters before releasing derived per-spot data."}},
        "platform": {"name": "Visium CytAssist (55 um) + Visium HD (8 um square bins only)", "spot_diameter_um": 55, "center_pitch_um": 100,
                     "bin_layout_deposited": ["square_008um"], "mpp_scout_reported": {"cytassist": 0.3472, "visium_hd": 0.4425},
                     "mpp_status": "scout-reported from scalefactors inside RAW.tar; NOT present in the staged manifest; verify at gate G1"},
        "counts": {"geo_samples_total": len(samples), "human_spatial_sections": len(out_spatial),
                   "human_cytassist_sections": sum(s["assay"].startswith("Visium Cyt") for s in out_spatial),
                   "human_visium_hd_sections": sum("HD" in s["assay"] for s in out_spatial),
                   "human_donors": len(donors), "breast_donors": sum(d.startswith("BC:") for d in donors), "prostate_donors": sum(d.startswith("PC:") for d in donors),
                   "mouse_spatial_samples": len(mouse), "snrna_libraries": len(out_sn),
                   "he_tif_files_human": sum(1 for s in out_spatial if s["he_image"]), "tar_members": len(members),
                   "tar_member_count_manifest": m["files"][5]["tar_member_count"], "tar_member_types": dict(sorted(ext.items()))},
        "series_matrix_sha256": hashes,
        "donors_with_multiple_spatial_sections": shared,
        "donor_components": [{"donors": [d], "sections": by_donor[d]} for d in donors],
        "conservative_blocks_snrna_pooling": conservative,
        "conservative_blocks_cytassist_only": conservative_cyt,
        "samples": out_spatial,
        "excluded_mouse_samples": mouse,
        "snrna_libraries": out_sn,
        "gcs": {"total_bytes": m["total_bytes"]},
        "caveats": [
            "SIMPlex design: each section is profiled spatially, then the SAME section is used for single-nucleus Flex RNA-seq. snRNA libraries are not P2 inputs.",
            "Donor sharing across spatial sections: patient4 (CytAssist + HD), patient5 (CytAssist + HD), patient10 (two fresh-frozen sections 10_1 and 10_2). Each is one donor cluster.",
            "patient6 appears in the spatial table once (visBC_patient6); it is shared only in snRNA pools (snBC03/04 with patient4/5, snBC11 ctrl_3x). That is a batch link, not a spatial duplicate.",
            "snRNA 'ctrl' libraries (patient4_ctrl, patient6_ctrl_3x) and multi-patient pools (snBC01/03/04/06, snPC01) are single-nucleus libraries, not spatial samples; only the donor-pooling structure is used for a conservative-block sensitivity.",
            "'patient10' (breast, fresh frozen) and 'pt10' (prostate, FFPE) are different organs; they are namespaced BC:/PC: and treated as different donors. Whether they are the same person cannot be settled from metadata.",
            "Visium HD is deposited only as 8 um square bins (no 2 um or 16 um); 100 um-scale aggregates must be built from 8 um bins.",
            "Two mouse brain Visium samples (visMB_A/B, H&E as .jpg) and one mouse snRNA library are in the series and are out of scope.",
            "mpp values (0.3472 / 0.4425) are not in the manifest; they sit in per-sample scalefactors inside the 27 GB RAW.tar.",
            "Section-to-physical-slide assignment is not in the metadata, so slide blocks cannot be built; donor is the only verified cluster.",
        ],
    }


# ---------------------------------------------------------------- cohort 3: Zenodo 24721402 liver Visium HD
def liver():
    m = json.load(open(MANIFESTS / "zenodo24721402.json", encoding="utf-8"))
    rec = json.load(open(GEO / "zenodo24721402_record.json", encoding="utf-8"))
    names = [e["name"] for e in m["zip_listing"]]
    top = sorted({n.split("/")[1] for n in names if n.count("/") >= 2})
    sf = m["scalefactors"]
    mpp = {k: v["microns_per_pixel"] for k, v in sf.items()}
    tiffs = m["tiff_headers"]
    units = [
        {"unit": "M1", "folder": "VisiumHD_updated/M1", "donor": "M1", "primary": True,
         "full_res_image": "VisiumHD_updated/M1/fullres_image.tif", "bins_deposited_um": [2, 8],
         "mpp_scalefactors": mpp["VisiumHD_updated/M1/scalefactors_json.json"]},
        {"unit": "M2", "folder": "VisiumHD_updated/M2", "donor": "M2", "primary": True,
         "full_res_image": "VisiumHD_updated/M2/fullres_image.tif", "bins_deposited_um": [2, 8],
         "mpp_scalefactors": mpp["VisiumHD_updated/M2/scalefactors_json.json"]},
        {"unit": "M6 (cropped from M6_M2)", "folder": "VisiumHD_updated/M6_M2/M6 only", "donor": "M6", "primary": True,
         "full_res_image": "VisiumHD_updated/M6_M2/M6 only/8um/human_liver_M6_fullres.tif", "bins_deposited_um": [2, 8],
         "mpp_scalefactors": mpp["VisiumHD_updated/M6_M2/M6 only/8um/human_liver_M6_scalefactors_json.json"]},
        {"unit": "M6_M2 full capture", "folder": "VisiumHD_updated/M6_M2", "donor": "M2+M6", "primary": False,
         "full_res_image": "VisiumHD_updated/M6_M2/fullres_image.tif", "bins_deposited_um": [2, 8],
         "mpp_scalefactors": mpp["VisiumHD_updated/M6_M2/scalefactors_json.json"],
         "note": "Capture area that holds both M2 and M6 tissue (M6_bins_*.csv assigns bins to M6); the M2 part is not a verified independent section of the M2 donor."},
    ]
    clinical = rec["metadata"]["description"]
    return {
        "cohort_id": m["cohort_id"], "accessions": ["Zenodo:24721402"],
        "titles": {"zenodo": rec["metadata"]["title"]},
        "publication": {"doi": rec["doi"], "concept_doi": rec["conceptdoi"], "record_version": rec["metadata"].get("version"),
                        "publication_date": rec["metadata"]["publication_date"], "authors": [c["name"] for c in rec["metadata"]["creators"]],
                        "article_doi": None, "note": "Concept record 14276368 predates this version; earlier versions may have been public. Scout cites v7 and 17730701; the staged record is v10."},
        "license": {"stated": m["license"], "zenodo_record": rec["metadata"]["license"]["id"]},
        "platform": {"name": m["platform"], "bin_layout_deposited": ["2um", "8um"], "mpp_range_scalefactors": [min(mpp.values()), max(mpp.values())],
                     "bin_size_um_in_scalefactors": {k.split("VisiumHD_updated/")[1]: v["bin_size_um"] for k, v in sf.items()}},
        "counts": {"donors_staged": 3, "donor_ids": ["M1", "M2", "M6"], "primary_sections": 3, "raw_capture_units": 4,
                   "full_res_tiff_files": m["summary"]["tiff_count"], "zip_files": m["summary"]["zip_file_count"],
                   "healthy_live_donors_in_record": 8, "liver_patients_in_record": 9, "visium_v1_v2_zip_skipped": True},
        "units": units,
        "donor_components": [{"donors": ["M1"], "units": ["M1"]}, {"donors": ["M2", "M6"], "units": ["M2", "M6 (cropped from M6_M2)", "M6_M2 full capture"],
                                                                "basis": "M2 and M6 share the M6_M2 capture area (inferred from folder, h5ad 'M2_M6' and M6_bins files)"}],
        "tiff_header_notes": {k: {"shape": v["page0_shape"], "resolution_unit": v["resolution_unit"], "tiff_tag_mpp": v.get("tiff_tag_mpp_x")}
                              for k, v in tiffs.items() if k.endswith("fullres_image.tif")},
        "gcs": {"prefix": m["gcs_verification"]["gcs_prefix"], "bytes": m["gcs_verification"]["gcs_bytes"],
                "verified_exact_match": m["gcs_verification"]["verified_exact_match"], "file_count": m["gcs_verification"]["file_count"]},
        "caveats": [
            "'M6_M2' folder: one capture area that holds M2 and M6 tissue; 'M6 only' subfolders are crops. M2 is therefore present twice (own folder M2 and inside M6_M2). Whether those are two sections or the same section re-processed is unresolved; both go to donor M2.",
            "Donors M2 and M6 share a capture area, so they form one donor-slide component; M1 is separate.",
            "M2 rule (frozen in PROTOCOL 1): the standalone M2 section is PRIMARY; the M2 tissue inside M6_M2 is SECONDARY (sensitivity S4). A tissue mask alone cannot establish independent section identity.",
            "bin_size_um in scalefactors is inconsistent (M1 says 8, M2 and M6_M2 say 2); the mpp values agree to 0.5%.",
            "TIFF resolution tags are unusable for M1 and M6_M2 (unit NONE, 3.09 px) and differ by 0.85% from scalefactors for M2 (0.3231 vs 0.3204).",
            "Only 3 of 8 healthy donors have Visium HD with a full-resolution image; Visium v1/v2 (16 donors) was skipped at staging and has hires PNG only.",
            "Three donors cannot support inference; the cohort is descriptive.",
            "Record is v10 (2026-12-01); the scout cited v7. Any earlier public version may predate third-party training sets.",
            "GSE311383 (3 liver donors, Visium HD) was judged a different cohort by the scout via PMID 42342734; not re-verified here.",
        ],
        "clinical_sheet_head": ["Patient Code", "Sex", "Age", "BMI", "Diagnosis"],
        "clinical_donors": {"M1": "Healthy live donor, F 57", "M2": "Healthy live donor, M 32", "M6": "Healthy live donor, M 27"},
    }


# ---------------------------------------------------------------- overlap
def load_hest(p):
    return list(csv.DictReader(open(p, encoding="utf-8-sig")))


def hest_hits(rows, needles):
    blob = [" ".join(str(v) for v in r.values()).lower() for r in rows]
    return {n: sum(n.lower() in b for b in blob) for n in needles}


def overlap(cohorts):
    h11, h13 = load_hest(HEST11), load_hest(HEST13)
    ids = {
        "visium_ffpe_lung_gse273378": ["GSE273378", "21842069", "21842070", "10.1038/s41467-026-70600-2", "41876493", "Steiner", "V10N16", "SNV10N16", "LM_SD_",
                                       "Vascular invasion"] + [s["gsm"] for s in cohorts[0]["samples"]],
        "visium_hd_breast_prostate_gse359140": ["GSE359140", "PRJNA1576438", "SIMPlex", "snBC", "visBC", "visHD"] + [s["gsm"] for s in cohorts[1]["samples"]],
        "visium_hd_liver_zenodo24721402": ["24721402", "14276368", "17730701", "Itzkovitz", "Yakubovsky", "Novoselsky", "zonation", "live donors", "live healthy donor"],
    }
    per = {}
    for cid, needles in ids.items():
        per[cid] = {"hest_v1_1_0": hest_hits(h11, needles), "hest_v1_3_0": hest_hits(h13, needles)}
        per[cid]["total_hits_v1_1_0"] = sum(per[cid]["hest_v1_1_0"].values())
        per[cid]["total_hits_v1_3_0"] = sum(per[cid]["hest_v1_3_0"].values())
    titles = {c["cohort_id"]: [t for t in c["titles"].values()] for c in cohorts}
    sim = {}
    for cid, ts in titles.items():
        best = []
        for t in ts:
            sc = sorted(((jacc(t, r["dataset_title"]), r["dataset_title"][:90]) for r in h13), reverse=True)[:1][0]
            best.append({"title": t[:90], "max_token_jaccard_vs_hest_v1_3_0": round(sc[0], 3), "closest": sc[1]})
        sim[cid] = best
    sealed_rows = [r["id"] for r in h11 if "GSE250346" in " ".join(r.values())]
    sealed_rows13 = [r["id"] for r in h13 if "GSE250346" in " ".join(r.values())]
    hest_ids11 = {r["id"] for r in h11}
    molf = {}
    for f in sorted(glob.glob(str(REF / "data_Hest_Bench_hest_pathway_clean_split_*.csv"))):
        n = Path(f).name.split("clean_")[1][:-4]
        rows = list(csv.DictReader(open(f, encoding="utf-8")))
        sid = {r["sample_id"] for r in rows}
        molf[n] = {"samples": len(sid), "not_in_hest_v1_1_0_csv": len(sid - hest_ids11), "sealed_gse250346": len(sid & set(sealed_rows)),
                   "sha256": sha(f), "technologies": dict(Counter(h11_by(h11)[x]["st_technology"] for x in sid if x in h11_by(h11)))}
    onco = Counter()
    for f in glob.glob(str(REF / "data_Hest_Bench_hest_pathway_clean_split_*_train_split.csv")):
        for r in csv.DictReader(open(f, encoding="utf-8")):
            onco[r["oncotree_code_filled"]] += 1
    a1 = json.load(open(A1, encoding="utf-8"))
    a1_blob = json.dumps([a1["retained_sections"], a1["excluded_external"]]).lower()
    flat = [n.lower() for v in ids.values() for n in v if n.startswith(("GSE", "24721402", "21842070", "14276368", "PRJNA"))]
    a1_hits = {n: a1_blob.count(n) for n in flat}
    supply = json.load(open(SUPPLY, encoding="utf-8"))
    sup_sim = max((jacc(t, s["study"]), s["study"][:80]) for ts in titles.values() for t in ts for s in supply["studies"])
    studies = Counter(r["id"][:2] for r in a1["retained_sections"])
    return {
        "per_cohort_text_search": per,
        "title_similarity_vs_hest": sim,
        "hest": {"v1_1_0_rows": len(h11), "v1_3_0_rows": len(h13), "v1_1_0_sha256": sha(HEST11), "v1_3_0_sha256": sha(HEST13),
                 "v1_1_0_technologies": dict(Counter(r["st_technology"] for r in h11)), "v1_3_0_technologies": dict(Counter(r["st_technology"] for r in h13)),
                 "sealed_gse250346_rows_v1_1_0": len(sealed_rows), "sealed_gse250346_rows_v1_3_0": len(sealed_rows13)},
        "molf_splits": molf,
        "molf_oncotree_labels_seen_in_train": dict(onco),
        "molf_split_cross_contamination": split_cross_check(),
        "a1_partition_manifest": {"asof": a1["asof"], "counts": a1["counts"], "section_id_prefix_counts": dict(studies), "staged_identifier_hits": a1_hits},
        "visium_supply": {"studies": len(supply["studies"]), "sections": supply["sections"], "max_title_similarity": [round(sup_sim[0], 3), sup_sim[1]]},
    }


_cache = {}


def split_cross_check():
    """Which test sections of each MoLF checkpoint are NOT held out from the other checkpoint (train or val)."""
    def ids(name):
        return {r["sample_id"] for r in csv.DictReader(open(REF / f"data_Hest_Bench_hest_pathway_clean_split_{name}.csv", encoding="utf-8-sig"))}
    out = {}
    for a, b in ((0, 1), (1, 0)):
        te, tr, va = ids(f"{a}_test_split"), ids(f"{b}_train_split"), ids(f"{b}_val_split")
        out[f"split{a}_test_vs_split{b}"] = {"n_test": len(te), "in_other_train": len(te & tr), "in_other_val": len(te & va),
                                             "held_out_from_both": len(te - tr - va)}
    out["total_test"] = sum(v["n_test"] for v in out.values() if isinstance(v, dict))
    out["total_held_out_from_both"] = sum(v["held_out_from_both"] for v in out.values() if isinstance(v, dict))
    return out


def h11_by(rows):
    if "h" not in _cache:
        _cache["h"] = {r["id"]: r for r in rows}
    return _cache["h"]


def main():
    c = [lung(), simplex(), liver()]
    ov = overlap(c)
    inputs = {}
    for name, p in {
        "manifest_gse273378": MANIFESTS / "gse273378.json", "manifest_gse359140": MANIFESTS / "gse359140.json",
        "manifest_zenodo24721402": MANIFESTS / "zenodo24721402.json", "geo_filelist_gse359140": GEO / "filelist.txt",
        "zenodo21842070_record": GEO / "zenodo21842070_record.json", "zenodo24721402_record": GEO / "zenodo24721402_record.json",
        "zenodo21842070_he_mapping": GEO / "zenodo21842070_HE_image_GSM_mapping.csv",
        "hest_v1_1_0": HEST11, "hest_v1_3_0": HEST13, "a1_manifest": A1, "visium_supply": SUPPLY, "molf_genes_yaml": MOLF_GENES,
    }.items():
        inputs[name] = {"path": rel(p), "sha256": sha(p)}
    for p in sorted(GEO.glob("*_series_matrix.txt.gz")):
        inputs["geo_" + p.name] = {"path": rel(p), "sha256": sha(p)}
    for p in sorted(REF.glob("*split*.csv")):
        inputs["molf_" + p.name] = {"path": rel(p), "sha256": sha(p)}
    blob = {
        "schema_version": 1, "as_of": "2026-12-24",
        "policy": {"metadata_only": True, "rna_matrices_opened": False, "models_run": False, "vms_started": False, "git_commits": False},
        "inputs": inputs, "cohorts": c, "overlap": ov,
        "summary": {x["cohort_id"]: x["counts"] for x in c},
    }
    OUT.write_text(json.dumps(blob, indent=1, sort_keys=False, ensure_ascii=False) + "\n", encoding="utf-8")
    print("wrote", OUT, OUT.stat().st_size)


if __name__ == "__main__":
    main()
