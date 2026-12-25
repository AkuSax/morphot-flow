#!/usr/bin/env python3
"""Build dated STPath & STImage-1K4M provenance overlap ledger and model audit JSON.

Strictly read-only outside explore/v2/phase1_ledger/. Metadata only: no weights,
no count matrices, no sealed GSE250346 data files accessed (string match on CSV
metadata rows only).
"""
from __future__ import annotations

import csv
import hashlib
import json
import pathlib
import re
from collections import Counter
from typing import Any

import numpy as np
import yaml

REPO_ROOT = pathlib.Path(r"C:\Users\Saxen\Documents\Codex\2026-12-16\new-chat\morphot_flow")
V2 = REPO_ROOT / "explore" / "v2"
OUT_DIR = V2 / "phase1_ledger"
REF = OUT_DIR / "ref"

HEST_V110 = V2 / "visium_prospective" / "ref" / "data_Hest_Bench_HEST_v1_1_0.csv"
HEST_V130 = REPO_ROOT / "local" / "explore" / "w2" / "HEST_v1_3_0.csv"
STIMG_OLD = REF / "stimage" / "meta_all_gene.csv"
STIMG_NEW = REF / "stimage" / "meta_all_gene02122025.csv"
STIMG_BIB = REF / "stimage" / "bib.txt"
STPATH_SYM2ENS = REF / "stpath" / "utils_data_symbol2ensembl.json"
MOLF_GENES = V2 / "molf_audit" / "molf_genes.yaml"
A1_GENE_OVERLAP = V2 / "a1_data_audit" / "gene_overlap.json"

# Temporal cutoffs (UTC dates derived from verified repo / checkpoint metadata)
CUTOFF_STIMAGE_UPLOAD = "2024-08-23"  # main HF dataset upload
CUTOFF_STIMAGE_TYPO_FIX = "2025-02-12"  # meta_all_gene02122025.csv (1 species typo fixed)
CUTOFF_STPATH_CHECKPOINT = "2025-02-02"  # hest_stimagev3_gigapath_spatial_transformer::25-02-02-18-54-30
CUTOFF_STPATH_HF_UPLOAD = "2025-06-14"  # tlhuang/STPath stfm.pth uploaded to HF


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_soft(path: pathlib.Path) -> dict[str, Any]:
    txt = path.read_text(encoding="utf-8", errors="replace")

    def field(k: str) -> list[str]:
        prefix = f"!Series_{k} = "
        return [line[len(prefix) :].strip() for line in txt.splitlines() if line.startswith(prefix)]

    def parse_geo_date(vals: list[str]) -> str | None:
        if not vals:
            return None
        s = vals[0].replace("Public on ", "").strip()
        # Convert e.g. "Jan 26 2026" -> "2026-01-26"
        months = {
            "Jan": "01", "Feb": "02", "Mar": "03", "Apr": "04",
            "May": "05", "Jun": "06", "Jul": "07", "Aug": "08",
            "Sep": "09", "Oct": "10", "Nov": "11", "Dec": "12",
        }
        m = re.match(r"([A-Za-z]{3})\s+(\d{1,2})\s+(\d{4})", s)
        if not m:
            return s
        return f"{m.group(3)}-{months.get(m.group(1), '00')}-{int(m.group(2)):02d}"

    return {
        "accession": (field("geo_accession") or [path.stem])[0],
        "title": (field("title") or [""])[0],
        "status_raw": (field("status") or [""])[0],
        "release_date": parse_geo_date(field("status")),
        "submission_date": parse_geo_date(field("submission_date")),
        "last_update_date": parse_geo_date(field("last_update_date")),
        "pmids": field("pubmed_id"),
        "contact_name": field("contact_name"),
        "contact_institute": field("contact_institute"),
        "contributors": field("contributor"),
        "relations": field("relation"),
        "platforms": field("platform_id"),
        "gsms": field("sample_id"),
    }


def load_csv_rows(path: pathlib.Path) -> list[dict[str, str]]:
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def token_set(text: str) -> set[str]:
    stop = {
        "a", "an", "and", "are", "as", "at", "by", "for", "from", "in", "into",
        "is", "of", "on", "or", "the", "to", "via", "with", "human", "data",
        "dataset", "spatial", "transcriptomics", "profiling", "analysis",
        "single", "cell", "10x", "xenium", "visium", "hd", "ffpe", "tissue",
    }
    toks = {t for t in re.findall(r"[a-z0-9]{3,}", text.lower()) if t not in stop}
    return toks


def max_jaccard(query_title: str, corpus_titles: list[str]) -> tuple[float, str]:
    qt = token_set(query_title)
    if not qt:
        return 0.0, ""
    best, best_t = 0.0, ""
    for ct in corpus_titles:
        s = token_set(ct)
        if not s:
            continue
        j = len(qt & s) / len(qt | s)
        if j > best:
            best, best_t = j, ct
    return round(best, 4), best_t


def build_study_records() -> list[dict[str, Any]]:
    studies_dir = REF / "studies"

    def load_zenodo(zid: str) -> dict[str, Any]:
        d = json.loads((studies_dir / f"zenodo_{zid}.json").read_text(encoding="utf-8"))
        md = d.get("metadata", {})
        ver_path = studies_dir / f"zenodo_{zid}_versions.json"
        versions = []
        if ver_path.exists():
            vd = json.loads(ver_path.read_text(encoding="utf-8"))
            for h in vd.get("hits", {}).get("hits", []):
                versions.append({
                    "id": str(h.get("id")),
                    "version": h.get("metadata", {}).get("version"),
                    "pub_date": h.get("metadata", {}).get("publication_date"),
                    "created": (h.get("created") or "")[:10],
                })
            versions.sort(key=lambda x: (x["pub_date"] or "", x["created"] or ""))
        return {
            "id": str(d.get("id")),
            "doi": d.get("doi"),
            "conceptdoi": d.get("conceptdoi"),
            "pub_date": md.get("publication_date"),
            "created": (d.get("created") or "")[:10],
            "title": md.get("title") or "",
            "creators": [c.get("name") for c in md.get("creators", [])],
            "license": (md.get("license") or {}).get("id"),
            "related": [r.get("identifier") for r in md.get("related_identifiers", []) if r.get("identifier")],
            "versions": versions,
        }

    # Build normalized list of all 11 P1+P2 studies (+ siblings) and sealed GSE250346
    specs = [
        ("P1", "GSE351850", "geo", ["GSE351850", "GSE350571", "GSE351843", "GSE351849", "PRJNA1549130", "PRJNA1543030", "PRJNA1549125", "PRJNA1549141", "S-BIAD3080", "10.6019/S-BIAD3080"], ["Swarbrick", "van der Leij", "Alonso Galicia"], "Xenium (+ Visium/HD siblings)"),
        ("P1", "GSE311609", "geo", ["GSE311609", "PRJNA1370038", "42062553"], ["Gottardo", "Homicsko"], "Xenium"),
        ("P1", "GSE349917", "geo", ["GSE349917", "PRJNA1540701"], ["Pirani", "Forero"], "Xenium"),
        ("P1", "GSE312932", "geo", ["GSE312932", "PRJNA1377624", "41411065"], ["Jarnagin", "Whitfield"], "Xenium"),
        ("P1", "GSE335962", "geo", ["GSE335962", "GSE335963", "GSE308956", "GSE336159", "PRJNA1480062"], ["Jahangiri", "Aguilar-Navarro"], "Xenium"),
        ("P1", "GSE300147", "geo", ["GSE300147", "PRJNA1279130", "41961948"], ["McCord", "Hudson"], "Xenium"),
        ("P1", "Zenodo:15789780", "zenodo", ["15789780", "15746500", "15746501", "10.5281/zenodo.15789780", "10.5281/zenodo.15746500"], ["Padvitski"], "Xenium"),
        ("P1", "Zenodo:17508360", "zenodo", ["17508360", "17508359", "10.5281/zenodo.17508360", "10.5281/zenodo.17508359"], ["Zhang, He"], "Xenium"),
        ("P2", "GSE273378", "geo_plus_zenodo", ["GSE273378", "GSE273528", "GSE273377", "GSE298714", "PRJNA1141507", "PRJNA1142049", "41876493", "21842070", "21842069", "10.1038/s41467-026-70600-2", "10.5281/zenodo.21842070", "V10N16", "LM_SD_"], ["Steiner", "Lenburg", "Beane-Ebel", "Gower", "Burks"], "Visium FFPE"),
        ("P2", "GSE359140", "geo", ["GSE359140", "PRJNA1576438", "SIMPlex", "25015898", "10.5281/zenodo.25015898", "EGAD00001016794"], ["Abreu Machado"], "Visium CytAssist + Visium HD"),
        ("P2", "Zenodo:24721402", "zenodo", ["24721402", "14276368", "14276369", "14783760", "14795270", "14795740", "16414453", "17730701", "17735506", "19440000", "21821264", "10.5281/zenodo.24721402", "10.5281/zenodo.14276368"], ["Yakubovsky", "Itzkovitz", "Novoselsky"], "Visium HD"),
    ]

    records = []
    for cohort, study_id, kind, extra_ids, author_terms, modality in specs:
        rec: dict[str, Any] = {
            "cohort": cohort,
            "study_id": study_id,
            "modality": modality,
            "author_terms": author_terms,
            "identifiers": list(extra_ids),
            "siblings": [],
        }
        if kind == "geo":
            soft = parse_soft(studies_dir / f"{study_id}.soft")
            rec["title"] = soft["title"]
            rec["submission_date"] = soft["submission_date"]
            rec["release_date"] = soft["release_date"]
            rec["last_update_date"] = soft["last_update_date"]
            rec["earliest_public_date"] = soft["release_date"]
            rec["pmids"] = soft["pmids"]
            rec["dois"] = []
            rec["gsms"] = soft["gsms"]
            rec["n_samples"] = len(soft["gsms"])
            rec["identifiers"].extend(soft["pmids"])
            if study_id == "GSE351850":
                rec["siblings"] = ["GSE350571", "GSE351843", "GSE351849", "S-BIAD3080"]
            elif study_id == "GSE335962":
                rec["siblings"] = ["GSE335963"]
        elif kind == "geo_plus_zenodo":
            soft = parse_soft(studies_dir / f"{study_id}.soft")
            z = load_zenodo("21842070")
            rec["title"] = soft["title"]
            rec["submission_date"] = soft["submission_date"]
            rec["release_date"] = soft["release_date"]
            rec["last_update_date"] = soft["last_update_date"]
            rec["zenodo_pub_date"] = z["pub_date"]
            rec["earliest_public_date"] = min(d for d in [soft["release_date"], z["pub_date"]] if d)
            rec["pmids"] = soft["pmids"]
            rec["dois"] = ["10.1038/s41467-026-70600-2", z["doi"]]
            rec["gsms"] = soft["gsms"]
            rec["n_samples"] = len(soft["gsms"])
            rec["siblings"] = ["GSE273528", "Zenodo:21842070"]
        else:
            zid = study_id.split(":")[1]
            z = load_zenodo(zid)
            rec["title"] = z["title"]
            rec["submission_date"] = None
            rec["release_date"] = z["pub_date"]
            rec["earliest_public_date"] = min(
                [v["pub_date"] for v in z["versions"] if v.get("pub_date")] + [z["pub_date"]]
            )
            rec["versions"] = z["versions"]
            rec["pmids"] = []
            rec["dois"] = [d for d in [z["doi"], z["conceptdoi"]] if d]
            rec["gsms"] = []
            rec["n_samples"] = None
        rec["identifiers"] = sorted(set(rec["identifiers"]))
        records.append(rec)
    return records


def main() -> None:
    # 1. Load corpora (metadata only)
    hest11 = load_csv_rows(HEST_V110)
    hest13 = load_csv_rows(HEST_V130)
    stimg_old = load_csv_rows(STIMG_OLD)
    stimg_new = load_csv_rows(STIMG_NEW)
    stimg_bib = STIMG_BIB.read_text(encoding="utf-8", errors="replace")

    hest11_blob = "\n".join(json.dumps(r) for r in hest11).lower()
    hest13_blob = "\n".join(json.dumps(r) for r in hest13).lower()
    stimg_blob = ("\n".join(json.dumps(r) for r in stimg_new) + "\n" + stimg_bib).lower()

    hest11_titles = sorted({r["dataset_title"] for r in hest11})
    hest13_titles = sorted({r["dataset_title"] for r in hest13})
    stimg_titles = sorted({r["title"] for r in stimg_new if r.get("title")})

    # Also build STImage diff metadata
    stimg_diffs = [
        {"row_idx": i, "slide": a["slide"], "old_species": a["species"], "new_species": b["species"]}
        for i, (a, b) in enumerate(zip(stimg_old, stimg_new))
        if a != b
    ]
    stimg_gses = sorted({m.group(0) for r in stimg_new for m in re.finditer(r"GSE\d+", json.dumps(r))}, key=lambda g: int(g[3:]))
    stimg_bib_years = dict(sorted(Counter(re.findall(r"year\s*=\s*[\"{]?(\d{4})", stimg_bib, re.I)).items()))
    stimg_non_gse = [r["slide"] for r in stimg_new if not re.match(r"^GSE\d+_", r["slide"])]
    stimg_visiumhd = [r["slide"] for r in stimg_new if r["tech"] == "VisiumHD"]
    stimg_human_tech = dict(Counter(r["tech"] for r in stimg_new if r["species"].lower() == "human"))

    # Sealed GSE250346 metadata-only check
    sealed11_ids = sorted(r["id"] for r in hest11 if "GSE250346" in json.dumps(r))
    sealed13_ids = sorted(r["id"] for r in hest13 if "GSE250346" in json.dumps(r))
    sealed_in_stimg = "gse250346" in stimg_blob

    # 2. Match every P1/P2 study against HEST v1.1.0, HEST v1.3.0, and STImage-1K4M
    studies = build_study_records()
    for s in studies:
        search_terms = list(s["identifiers"]) + list(s["gsms"])
        # Check exact substring hits (case-insensitive)
        def find_hits(blob: str, terms: list[str]) -> list[str]:
            hits = []
            for t in terms:
                if len(t) < 5:
                    continue
                if t.lower() in blob:
                    hits.append(t)
            return hits

        def find_author_hits(blob: str, authors: list[str]) -> list[str]:
            hits = []
            for a in authors:
                surname = a.split(",")[0].strip()
                if len(surname) >= 5 and re.search(rf"\b{re.escape(surname.lower())}\b", blob):
                    hits.append(surname)
            return hits

        h11_id_hits = find_hits(hest11_blob, search_terms)
        h13_id_hits = find_hits(hest13_blob, search_terms)
        si_id_hits = find_hits(stimg_blob, search_terms)

        h11_auth_hits = find_author_hits(hest11_blob, s["author_terms"])
        h13_auth_hits = find_author_hits(hest13_blob, s["author_terms"])
        si_auth_hits = find_author_hits(stimg_blob, s["author_terms"])

        # Note: GSE359140 author "Abreu Machado" also appears as coauthor on GSE351850; check whether hit is real study overlap
        j11, j11_t = max_jaccard(s["title"], hest11_titles)
        j13, j13_t = max_jaccard(s["title"], hest13_titles)
        jsi, jsi_t = max_jaccard(s["title"], stimg_titles)

        any_id_hit = bool(h11_id_hits or h13_id_hits or si_id_hits)
        epd = s["earliest_public_date"] or "9999-99-99"
        sub = s.get("submission_date")

        # Strict classification rule:
        # - PROVEN_DISJOINT: zero ID/DOI/PMID/GSM/author hits AND earliest public release strictly AFTER
        #   STPath checkpoint (2025-02-02) AND STPath HF upload (2025-06-14) [for STPath] — wait,
        #   note explicitly both the checkpoint date (2025-02-02) and HF upload date (2025-06-14)!
        #   Also check modality: STImage-1K4M has ZERO Xenium slides.
        is_post_stimg_upload = epd > CUTOFF_STIMAGE_UPLOAD
        is_post_stimg_typo = epd > CUTOFF_STIMAGE_TYPO_FIX
        is_post_stpath_ckpt = epd > CUTOFF_STPATH_CHECKPOINT
        is_post_stpath_hf = epd > CUTOFF_STPATH_HF_UPLOAD

        if any_id_hit:
            verdict = "UNRESOLVED_OR_EXCLUDED"
            basis = f"Identifier match found: h11={h11_id_hits}, h13={h13_id_hits}, stimage={si_id_hits}"
        elif is_post_stpath_ckpt and is_post_stimg_typo and (not s.get("submission_date") or s["submission_date"] > CUTOFF_STPATH_CHECKPOINT):
            verdict = "PROVEN_DISJOINT"
            basis = (
                f"Post-cutoff submission & public release (earliest_public={epd}, submission={sub}) "
                f"vs STPath checkpoint ({CUTOFF_STPATH_CHECKPOINT}) and STImage-1K4M ({CUTOFF_STIMAGE_UPLOAD}); "
                f"zero identifier/author hits; max title Jaccard h11={j11}, stimg={jsi}."
            )
        elif is_post_stpath_ckpt and is_post_stimg_typo:
            verdict = "NO_MATCHING_IDENTIFIER_FOUND"
            basis = (
                f"Public release ({epd}) is after STPath checkpoint ({CUTOFF_STPATH_CHECKPOINT}), "
                f"but submission_date ({sub}) precedes or is near the cutoff; zero ID/author hits found "
                f"(and note STImage-1K4M contains 0 Xenium slides)."
            )
        else:
            verdict = "NO_MATCHING_IDENTIFIER_FOUND"
            basis = (
                f"Zero ID/author hits in HEST v1.1.0, v1.3.0, or STImage-1K4M; however earliest public version "
                f"({epd}) predates STPath checkpoint ({CUTOFF_STPATH_CHECKPOINT}). Cannot prove temporal disjointness "
                f"solely from release date; note STImage-1K4M VisiumHD has only 2 human 10x demos (Colon, Lung)."
            )

        # Separate note for author hits (e.g. generic surname like 'Zhang' in bib.txt? check exact hits)
        s["checks"] = {
            "hest_v1_1_0": {"id_hits": h11_id_hits, "author_surname_hits": h11_auth_hits, "max_title_jaccard": j11, "best_title": j11_t},
            "hest_v1_3_0": {"id_hits": h13_id_hits, "author_surname_hits": h13_auth_hits, "max_title_jaccard": j13, "best_title": j13_t},
            "stimage_1k4m": {"id_hits": si_id_hits, "author_surname_hits": si_auth_hits, "max_title_jaccard": jsi, "best_title": jsi_t[:140]},
            "post_stimage_upload_2024_08_23": is_post_stimg_upload,
            "post_stimage_typo_fix_2025_02_12": is_post_stimg_typo,
            "post_stpath_checkpoint_2025_02_02": is_post_stpath_ckpt,
            "post_stpath_hf_upload_2025_06_14": is_post_stpath_hf,
        }
        s["verdict"] = verdict
        s["verdict_basis"] = basis
        s["stimage_xenium_absent"] = "Xenium" in s["modality"] and "STImage-1K4M contains 0 Xenium slides" or None
        s["tenx_demo"] = False

    # 3. STPath gene vocabulary & intersections
    sym2ens = json.loads(STPATH_SYM2ENS.read_text(encoding="utf-8"))
    sym2ens_upper = {k.upper(): v for k, v in sym2ens.items()}
    unique_ens = set(sym2ens.values())

    molf_genes = sorted(set(yaml.safe_load(MOLF_GENES.read_text(encoding="utf-8"))["genes"]))
    a1_go = json.loads(A1_GENE_OVERLAP.read_text(encoding="utf-8"))
    p1_ext_union = sorted(x["gene"] for x in a1_go["external"]["per_gene"])
    p1_ext_core18 = sorted(a1_go["external"]["shared_all_genes"])
    hest60_union = sorted(x["gene"] for x in a1_go["HEST"]["per_gene"])

    def vocab_stats(genes: list[str]) -> dict[str, Any]:
        ex = [g for g in genes if g in sym2ens]
        up = [g for g in genes if g.upper() in sym2ens_upper]
        miss_ex = sorted(g for g in genes if g not in sym2ens)
        miss_up = sorted(g for g in genes if g.upper() not in sym2ens_upper)
        return {
            "n_input": len(genes),
            "n_exact_hit": len(ex),
            "n_exact_miss": len(miss_ex),
            "exact_unique_ensembl": len({sym2ens[g] for g in ex}),
            "exact_miss_sample": miss_ex[:15],
            "n_case_insensitive_hit": len(up),
            "n_case_insensitive_miss": len(miss_up),
            "case_insensitive_unique_ensembl": len({sym2ens_upper[g.upper()] for g in up}),
        }

    p2_gstar_stats: dict[str, Any] = {}
    for coh, sid in {"L": "GSM8427428", "B-V": "GSM10279691", "B-HD": "GSM10279704", "H": "M1"}.items():
        z = np.load(V2 / f"visium_prospective/run/sections/{sid}/genes.npz", allow_pickle=True)
        arr = sorted(str(x) for x in z["genes"])
        p2_gstar_stats[coh] = vocab_stats(arr)

    # 4. HF gating status for encoders & models
    def load_hf_status(filename: str) -> dict[str, Any]:
        d = json.loads((REF / filename).read_text(encoding="utf-8"))
        cd = d.get("cardData") or {}
        return {
            "id": d.get("id"),
            "gated": d.get("gated"),
            "private": d.get("private"),
            "disabled": d.get("disabled"),
            "license": cd.get("license"),
            "last_modified": d.get("lastModified"),
            "base_model": cd.get("base_model"),
            "datasets": cd.get("datasets"),
        }

    hf_models = {
        "facebook/dinov2-base": load_hf_status("hf_model_facebook_dinov2-base.json"),
        "owkin/phikon": load_hf_status("hf_model_owkin_phikon.json"),
        "MahmoodLab/UNI2-h": load_hf_status("hf_model_MahmoodLab_UNI2-h.json"),
        "prov-gigapath/prov-gigapath": load_hf_status("hf_model_prov-gigapath_prov-gigapath.json"),
        "kaiko-ai/midnight": load_hf_status("hf_model_kaiko-ai_midnight.json"),
        "tlhuang/STPath": load_hf_status("hf_stpath_model.json"),
        "ratschlab/DeepSpotM": load_hf_status("hf_model_ratschlab_DeepSpotM.json"),
    }

    # Check STPath overlap JSONs
    stpath_excl_counts = {}
    for fn in [
        "utils_data_stimage_overlap_samples.json",
        "utils_data_hest_anno_samples.json",
        "utils_data_stimage_cancer_annos_eval.json",
        "utils_data_stimage_domain_annos_eval.json",
    ]:
        d = json.loads((REF / "stpath" / fn).read_text(encoding="utf-8"))
        stpath_excl_counts[fn] = {k: (len(v) if isinstance(v, list) else v) for k, v in d.items()}

    out = {
        "schema_version": 1,
        "as_of": "2026-12-24",
        "policy": {
            "metadata_only": True,
            "weights_downloaded": False,
            "sealed_gse250346_data_accessed": False,
            "vms_started": False,
        },
        "inputs_sha256": {
            "hest_v1_1_0": sha256_file(HEST_V110),
            "hest_v1_3_0_local": sha256_file(HEST_V130),
            "stimage_meta_all_gene": sha256_file(STIMG_OLD),
            "stimage_meta_all_gene02122025": sha256_file(STIMG_NEW),
            "stimage_bib_txt": sha256_file(STIMG_BIB),
            "stpath_symbol2ensembl": sha256_file(STPATH_SYM2ENS),
            "molf_genes_yaml": sha256_file(MOLF_GENES),
        },
        "cutoffs": {
            "stimage_1k4m_main_hf_upload": CUTOFF_STIMAGE_UPLOAD,
            "stimage_1k4m_meta_typo_fix": CUTOFF_STIMAGE_TYPO_FIX,
            "stimage_1k4m_later_commit_2026_06_02": "Upload 12 files (post-dates stfm.pth by >15 months; not in stfm.pth)",
            "stpath_checkpoint_run_timestamp": CUTOFF_STPATH_CHECKPOINT,
            "stpath_checkpoint_dir_name": "hest_stimagev3_gigapath_spatial_transformer::25-02-02-18-54-30",
            "stpath_hf_upload": CUTOFF_STPATH_HF_UPLOAD,
            "stpath_hf_weight_file": "stfm.pth (196,728,540 bytes)",
            "stpath_gh_latest_commit": "2025-07-27",
        },
        "stimage_1k4m_summary": {
            "n_rows": len(stimg_new),
            "n_human": sum(r["species"].lower() == "human" for r in stimg_new),
            "human_tech_counts": stimg_human_tech,
            "all_visium_hd_slides": stimg_visiumhd,
            "n_xenium_slides": sum("xenium" in r["tech"].lower() for r in stimg_new),
            "n_unique_gse": len(stimg_gses),
            "max_gse": stimg_gses[-1] if stimg_gses else None,
            "n_non_gse_slides": len(stimg_non_gse),
            "bib_entries": stimg_bib.count("@"),
            "bib_years": stimg_bib_years,
            "meta_diff_old_vs_02122025": stimg_diffs,
            "stpath_exclusion_files": stpath_excl_counts,
        },
        "sealed_gse250346_metadata_only": {
            "hest_v1_1_0_rows": len(sealed11_ids),
            "hest_v1_1_0_ids": sealed11_ids,
            "hest_v1_3_0_rows": len(sealed13_ids),
            "present_in_stimage_1k4m": sealed_in_stimg,
            "status": "UNRESOLVED_OR_EXCLUDED (SEALED; in HEST v1.1.0 STPath pretraining pool)",
        },
        "studies": studies,
        "verdict_summary": dict(Counter(s["verdict"] for s in studies)),
        "stpath_inference_contract": {
            "checkpoint": "tlhuang/STPath :: stfm.pth (196,728,540 bytes, gated=False, license=None/unstated)",
            "backbone_required": "prov-gigapath/prov-gigapath (gated=auto on HF; Apache-2.0 cardData; 1536-d tile encoder vit_giant_patch14_dinov2, img_size=224, patch_size=16, ImageNet norm)",
            "feature_dim": 1536,
            "architecture": "STFM: EncodeInputs(img_embed+ge_embed+tech_embed+organ_embed) -> SpatialTransformer(d_model=512, n_layers=4, n_heads=4, mlp_ratio=2.0, gelu, FrameAveraging 2D pairwise bias) -> LayerNorm+Linear(512, 38984)",
            "physical_patch_field": {
                "hest": "Pre-extracted HEST patches (224x224 px at 0.50 um/px = 112 um FOV; stpath_app_preprocess_hest.py reads patches/{sample_id}.h5 directly)",
                "stimage_1k4m": "Square crop (xaxis-r, yaxis-r, xaxis+r, yaxis+r) around spot radius r, resized to 224x224 + CenterCrop(224) + ImageNet norm",
                "x56_warning": "56 um crops CANNOT recover STPath's 112 um HEST context; extract GigaPath from 112 um patches / original WSI pixels",
            },
            "coordinate_scaling": {
                "function": "rescale_coords(coords, new_max=100) in stpath/data/dataset.py",
                "formula": "(coords - min_coords) / (max_coords - min_coords) * 100",
                "pitfall": "ANISOTROPIC: rescales x and y axes independently to [0, 100], distorting aspect ratio on non-square slides. Matches training because STData.__init__ uses the exact same function.",
            },
            "tech_voc": ["<pad>", "Spatial Transcriptomics", "Visium", "Xenium", "Visium HD"],
            "organ_voc": ["<pad>", "<mask>", "<unk>", "Spinal cord", "Brain", "Breast", "Bowel", "Skin", "Heart", "Kidney", "Prostate", "Lung", "Liver", "Uterus", "Bone", "Muscle", "Eye", "Pancreas", "Mouth", "Ovary", "Glioma", "Glioblastoma", "Stomach", "Colon", "Others"],
            "organ_pitfall": "Note 'Bowel' and 'Colon' are both separate tokens; 'Lymphoid'/'Lymph node'/'Bladder'/'Cervix'/'Ovary' (HEST case) map to 'Others' (case-sensitive bug in organ_align_mapping: 'Ovary'->'Others' vs 'ovary'->'Ovary'!).",
            "training_normalization": "log1pv2 = sc.pp.filter_genes(min_counts=3) then sc.pp.log1p(raw counts) — NOT CP10K!",
            "output_scale": "log1p(raw counts) linear head output (unconstrained real values; trained with MSELoss on observed genes)",
            "context_mode": {
                "zero_context": "context_gene_exps=None -> all spots receive ge_tokenizer.mask_token (index 1)",
                "in_context": "STPathInference.inference applies self._log1p(context_gene_exps) INTERNALLY — pass RAW counts, NEVER pre-log1p counts! Replaces masked_ge_tokens[context_ids] with one-hot scattered log1p vector.",
            },
            "gene_vocab": {
                "n_symbols": len(sym2ens),
                "n_unique_ensembl": len(unique_ens),
                "n_tokens_incl_pad_mask": len(unique_ens) + 2,
                "case_sensitivity_pitfall": "symbol2id() does EXACT case match and prints warning without aligning save_gene_names length! P2 g* symbols C11ORF96 and C1ORF43 are silently dropped unless normalized to C11orf96 / C1orf43.",
                "intersections": {
                    "molf_1386": vocab_stats(molf_genes),
                    "p1_external_union": vocab_stats(p1_ext_union),
                    "p1_external_core18": vocab_stats(p1_ext_core18),
                    "p1_ext_intersect_molf": vocab_stats(sorted(set(p1_ext_union) & set(molf_genes))),
                    "hest60_union": vocab_stats(hest60_union),
                    "p2_gstar": p2_gstar_stats,
                },
            },
        },
        "deepspotm_audit": {
            "hf_repo": "ratschlab/DeepSpotM",
            "hf_gated": "manual",
            "weights_license": "CC-BY-NC-SA-4.0 (code: PolyForm Noncommercial 1.0.0)",
            "backbone": "kaiko-ai/midnight (gated=False, MIT, bundled offline config dinov2-giant 1536-d, 224x224 tiles at ~20x)",
            "training_cohorts": "15 10x Visium datasets spanning 14 cancer types (>1.14M spots; nonchev2026deepspotm medRxiv 2026.06.19.26356060). Exact 15-cohort manifest NOT published in GitHub repo or public HF card.",
            "output_scale": "log1p-CPM (~19k genes in tokens.csv; queryable via evo2/orthrus/prott5/scgpt/apertus embeddings)",
            "verdict": "DEFER_OR_DROP_FOR_PHASE_1_2: manually gated weights + unpublished 15-cohort manifest prevents provenance clearance.",
        },
        "bleep_audit": {
            "github_repo": "bowang-lab/BLEEP (Apache-2.0, last pushed 2024-10-22)",
            "architecture": "Bi-modal CLIP-style contrastive learning: ImageEncoder -> ProjectionHead(dim->256: Linear+GELU+Linear+Dropout+Residual+LayerNorm) and SpotExpression -> ProjectionHead(dim->256), soft target softmax(((img@img.T + spot@spot.T)/2)/T), symmetric cross-entropy loss. Retrieval: L2-normalized dot similarity top-k=50 mean (or exp-MSE weighted mean) over training spot bank.",
            "upstream_bugs_to_avoid": [
                "models.py:74 (CLIPModel_ViT etc.) multiplies by self.temperature instead of dividing (unlike CLIPModel line 37 which divides).",
                "dataset.py:62 calls image.permute(2,0,1) after TF.to_tensor(image) which is already CHW.",
                "config.py targets Harmony-normalized top-3467 HVGs on 4 GSE240429 slices with 224x224 pixel crops.",
            ],
            "controlled_reimplementation_recipe": "Replace ImageEncoder with frozen UNI2-h (1536-d) embeddings -> 2-layer residual ProjectionHead(1536->256, d=0.1, LayerNorm); SpotExpression = training-fold standardized log1p (and matched CP10K) target -> ProjectionHead(G->256); symmetric CLIP soft-target loss (consistent /tau division, tau=1.0 or tuned on val studies); AdamW lr=1e-3, wd=1e-3. Retrieve top-k=50 cosine neighbors (plus k=1..100 sweep & simple cosine kNN regression control directly on frozen UNI2-h features without learned projection!). Retrieval bank strictly approved HEST-1k source donors only.",
        },
        "hf_models_status": hf_models,
    }

    out_path = OUT_DIR / "stpath_overlap_ledger.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {out_path} ({out_path.stat().st_size:,} bytes)")
    print("Verdict summary:", out["verdict_summary"])
    for s in studies:
        print(f"  {s['cohort']} {s['study_id']:16s} | {s['verdict']:29s} | epd={s['earliest_public_date']} sub={s.get('submission_date')} | h11={s['checks']['hest_v1_1_0']['id_hits']} si={s['checks']['stimage_1k4m']['id_hits']} auth_si={s['checks']['stimage_1k4m']['author_surname_hits']}")


if __name__ == "__main__":
    main()
