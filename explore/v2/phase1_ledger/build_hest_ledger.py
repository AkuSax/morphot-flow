#!/usr/bin/env python3
"""Build clean human HEST-1k donor, study, and chemistry ledger.

Pins HEST_v1_1_0.csv cleanly (with SHA-256) and reports delta vs local HEST_v1_3_0.csv.
Strictly excludes:
  - all non-human sections (species != 'Homo sapiens')
  - all 20 sealed GSE250346 sections (metadata string match ONLY; no data accessed)
Checks zero overlap with P1 (8 external Xenium studies) and P2 (3 prospective Visium/HD cohorts).
Writes ONLY to explore/v2/phase1_ledger/.
"""
from __future__ import annotations

import csv
import hashlib
import json
import pathlib
import re
from collections import Counter, defaultdict
from typing import Any

REPO_ROOT = pathlib.Path(r"C:\Users\Saxen\Documents\Codex\2026-12-16\new-chat\morphot_flow")
V2 = REPO_ROOT / "explore" / "v2"
OUT_DIR = V2 / "phase1_ledger"

HEST_V110 = V2 / "visium_prospective" / "ref" / "data_Hest_Bench_HEST_v1_1_0.csv"
HEST_V130 = REPO_ROOT / "local" / "explore" / "w2" / "HEST_v1_3_0.csv"
STPATH_LEDGER = OUT_DIR / "stpath_overlap_ledger.json"

SEALED_ACCESSION = "GSE250346"
SEALED_TITLE = "Image-based spatial transcriptomics identifies molecular niche dysregulation associated with distal lung remodeling in pulmonary fibrosis"

# Measured benchmark from user prompt (51 sections / 14 min = ~16.5 s/section)
BENCH_SECS = 51
BENCH_MIN = 14.0
BENCH_SEC_PER_SECTION = (BENCH_MIN * 60.0) / BENCH_SECS


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_csv(path: pathlib.Path) -> list[dict[str, str]]:
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def is_sealed_row(r: dict[str, str]) -> bool:
    blob = " ".join(str(v) for v in r.values())
    return (SEALED_ACCESSION in blob) or (r.get("dataset_title", "").strip() == SEALED_TITLE)


def is_10x_demo(r: dict[str, str]) -> bool:
    dl = (r.get("download_page_link1") or "").lower()
    return r["id"].startswith("TENX") or ("10xgenomics.com" in dl)


def parse_spots(r: dict[str, str]) -> int:
    s = (r.get("spots_under_tissue") or "").strip()
    if not s:
        return 0
    try:
        return int(round(float(s)))
    except ValueError:
        return 0


def canonical_study_key(r: dict[str, str]) -> str:
    """Group sections sharing the exact same non-empty study_link (e.g. PMID 36776149 split across 2 titles),
    else fall back to normalized dataset_title.
    """
    sl = (r.get("study_link") or "").strip().rstrip("/").lower()
    if sl:
        return f"link:{sl}"
    return f"title:{r['dataset_title'].strip().lower()}"


def summarize_subset(rows: list[dict[str, str]]) -> dict[str, Any]:
    titles = sorted({r["dataset_title"].strip() for r in rows})
    studies = sorted({canonical_study_key(r) for r in rows})
    by_study: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in rows:
        by_study[canonical_study_key(r)].append(r)

    explicit_donors: set[tuple[str, str]] = set()
    studies_all_missing_patient: list[str] = []
    studies_partial_missing_patient: list[str] = []
    n_missing_patient_sections = 0

    for sk, rs in by_study.items():
        pats = {r["patient"].strip() for r in rs if r["patient"].strip()}
        miss = sum(not r["patient"].strip() for r in rs)
        n_missing_patient_sections += miss
        for p in pats:
            explicit_donors.add((sk, p))
        if not pats:
            studies_all_missing_patient.append(sk)
        elif miss > 0:
            studies_partial_missing_patient.append(sk)

    spots = sum(parse_spots(r) for r in rows)
    pres = dict(Counter((r["preservation_method"].strip() or "unspecified") for r in rows))
    oncotree = dict(Counter((r["oncotree_code"].strip() or "unspecified") for r in rows).most_common())

    return {
        "n_sections": len(rows),
        "n_dataset_titles": len(titles),
        "n_independent_studies": len(studies),
        "n_explicit_labeled_donors": len(explicit_donors),
        "n_missing_patient_sections": n_missing_patient_sections,
        "missing_patient_frac": round(n_missing_patient_sections / len(rows), 4) if rows else 0.0,
        "n_studies_all_missing_patient": len(studies_all_missing_patient),
        "n_studies_partial_missing_patient": len(studies_partial_missing_patient),
        # Conservative lower bound: every labeled (study, patient) + 1 donor per completely-unlabeled study
        "conservative_donor_lower_bound": len(explicit_donors) + len(studies_all_missing_patient),
        "total_spots": spots,
        "preservation_counts": pres,
        "oncotree_counts": oncotree,
    }


def main() -> None:
    h11_all = load_csv(HEST_V110)
    h13_all = load_csv(HEST_V130)

    # Filter HEST v1.1.0: human only, exclude sealed GSE250346
    h11_non_human = [r for r in h11_all if r["species"].strip() != "Homo sapiens"]
    h11_human = [r for r in h11_all if r["species"].strip() == "Homo sapiens"]
    h11_sealed = [r for r in h11_human if is_sealed_row(r)]
    h11_sealed_non_human = [r for r in h11_non_human if is_sealed_row(r)]
    h11_clean = [r for r in h11_human if not is_sealed_row(r)]

    # Verify zero overlap with P1 & P2 using stpath_overlap_ledger identifiers if available
    p1_p2_ids: list[str] = []
    if STPATH_LEDGER.exists():
        st_led = json.loads(STPATH_LEDGER.read_text(encoding="utf-8"))
        for s in st_led["studies"]:
            p1_p2_ids.extend(t for t in s["identifiers"] if len(t) >= 5)
            p1_p2_ids.extend(t for t in s["gsms"] if len(t) >= 5)
    else:
        p1_p2_ids = [
            "GSE351850", "GSE311609", "GSE349917", "GSE312932", "GSE335962",
            "GSE300147", "15789780", "17508360", "GSE273378", "GSE359140", "24721402",
        ]
    clean_blob = "\n".join(json.dumps(r) for r in h11_clean).lower()
    p1_p2_hits = sorted({t for t in p1_p2_ids if t.lower() in clean_blob})

    # HEST v1.3.0 cross-check summary
    h13_human = [r for r in h13_all if r["species"].strip() == "Homo sapiens"]
    h13_sealed = [r for r in h13_human if is_sealed_row(r)]
    h13_clean = [r for r in h13_human if not is_sealed_row(r)]
    ids11 = {r["id"] for r in h11_all}
    added_in_13 = [r for r in h13_all if r["id"] not in ids11]
    added_human_13 = [r for r in added_in_13 if r["species"].strip() == "Homo sapiens"]

    # Partition clean human HEST v1.1.0 by st_technology
    by_tech: dict[str, Any] = {}
    for tech in sorted({r["st_technology"].strip() for r in h11_clean}):
        sub = [r for r in h11_clean if r["st_technology"].strip() == tech]
        sub_nondemo = [r for r in sub if not is_10x_demo(r)]
        sub_demo = [r for r in sub if is_10x_demo(r)]
        by_tech[tech] = {
            "all": summarize_subset(sub),
            "non_demo_academic": summarize_subset(sub_nondemo),
            "tenx_demo": summarize_subset(sub_demo),
        }

    # Tech x preservation cross-tab
    tech_x_pres: dict[str, int] = dict(
        Counter(
            f"{r['st_technology'].strip()} | {r['preservation_method'].strip() or 'unspecified'}"
            for r in h11_clean
        ).most_common()
    )

    # All-clean organ summary
    by_organ_all: dict[str, Any] = {}
    for org in sorted({r["organ"].strip() for r in h11_clean}):
        sub = [r for r in h11_clean if r["organ"].strip() == org]
        by_organ_all[org] = summarize_subset(sub)

    # Astra §4 Controlled Learning Curves — Visium ONLY (both WITH and WITHOUT 10x demos)
    vis_all = [r for r in h11_clean if r["st_technology"].strip() == "Visium"]
    vis_nondemo = [r for r in vis_all if not is_10x_demo(r)]
    vis_demo = [r for r in vis_all if is_10x_demo(r)]

    organ_map = {
        "Breast": "Breast",
        "Lung": "Lung",
        "Colorectal": "Bowel",
        "Prostate": "Prostate",
        "Kidney": "Kidney",
        "Skin": "Skin",
        "Brain": "Brain",
    }
    visium_learning_curves: dict[str, Any] = {}
    for label, org_val in organ_map.items():
        w = [r for r in vis_all if r["organ"].strip() == org_val]
        wo = [r for r in vis_nondemo if r["organ"].strip() == org_val]
        visium_learning_curves[label] = {
            "hest_organ_label": org_val,
            "with_10x_demos": summarize_subset(w),
            "without_10x_demos": summarize_subset(wo),
            "n_10x_demo_sections": len(w) - len(wo),
        }
    visium_learning_curves["Pan-Cancer (All Visium)"] = {
        "hest_organ_label": "*",
        "with_10x_demos": summarize_subset(vis_all),
        "without_10x_demos": summarize_subset(vis_nondemo),
        "n_10x_demo_sections": len(vis_demo),
    }

    # Detailed non-10x Visium study inventory
    vis_studies_map: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in vis_nondemo:
        vis_studies_map[canonical_study_key(r)].append(r)

    visium_nondemo_studies: list[dict[str, Any]] = []
    for sk, rs in sorted(vis_studies_map.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        titles = sorted({r["dataset_title"].strip() for r in rs})
        orgs = sorted({r["organ"].strip() for r in rs})
        pres = sorted({r["preservation_method"].strip() or "unspecified" for r in rs})
        pats = sorted({r["patient"].strip() for r in rs if r["patient"].strip()})
        n_miss = sum(not r["patient"].strip() for r in rs)
        visium_nondemo_studies.append({
            "study_key": sk,
            "dataset_titles": titles,
            "n_sections": len(rs),
            "organs": orgs,
            "preservation": pres,
            "n_labeled_patients": len(pats),
            "n_missing_patient_sections": n_miss,
            "conservative_donor_lower_bound": len(pats) if pats else 1,
            "total_spots": sum(parse_spots(r) for r in rs),
            "sample_ids": sorted(r["id"] for r in rs),
            "study_link": rs[0].get("study_link", "").strip(),
            "download_page_link1": rs[0].get("download_page_link1", "").strip(),
            "license": rs[0].get("license", "").strip(),
            "data_publication_date": rs[0].get("data_publication_date", "").strip(),
        })

    # Shared study_link merges caught by canonical_study_key
    title_merges = [
        {"study_key": s["study_key"], "merged_titles": s["dataset_titles"], "n_sections": s["n_sections"]}
        for s in visium_nondemo_studies
        if len(s["dataset_titles"]) > 1
    ]

    # Compute download / extraction estimates using measured 51 sec / 14 min benchmark
    # Average HEST Visium section patch+h5ad footprint ~0.25-0.45 GB (224x224x3 uint8 ~150 KB/spot * ~2500 spots ~0.37 GB; raw WSI larger)
    def est_compute(n_sections: int, total_spots: int) -> dict[str, Any]:
        # Benchmark rate (51 sections / 14 min)
        bench_min_1gpu = n_sections * BENCH_SEC_PER_SECTION / 60.0
        # Spot-scaled estimate using measured molf_audit UNI2-h rate: 374,507 crops in 19 min = ~328.5 crops/s
        uni2h_min_1gpu = total_spots / (374507.0 / 19.0)
        est_patches_gb_low = round(total_spots * 0.1505 / 1024.0, 1)  # uncompressed 224x224x3 uint8 = 150.5 KB
        est_patches_gb_high = round(total_spots * 0.25 / 1024.0, 1)   # with overhead / h5ad / WSI margin
        return {
            "n_sections": n_sections,
            "total_spots": total_spots,
            "bench_rate_min_1_a100": round(bench_min_1gpu, 1),
            "bench_rate_min_2_a100": round(bench_min_1gpu / 2.0, 1),
            "uni2h_spot_rate_min_1_a100": round(uni2h_min_1gpu, 1),
            "uni2h_spot_rate_min_2_a100": round(uni2h_min_1gpu / 2.0, 1),
            "est_spot_patches_gb_uncompressed": est_patches_gb_low,
            "est_with_h5ad_overhead_gb": est_patches_gb_high,
            "note": "Bench rate = 51 sections / 14 min (16.47 s/sec). UNI2-h spot rate = 374,507 crops / 19 min (molf_audit). Raw WSI download adds extra bandwidth/disk if not using HEST pre-cut patches/*.h5.",
        }

    # Check Kidney study breakdown in detail
    kidney_vis_nd = [r for r in vis_nondemo if r["organ"].strip() == "Kidney"]
    kidney_by_study: dict[str, Any] = {}
    for sk in sorted({canonical_study_key(r) for r in kidney_vis_nd}):
        rs = [r for r in kidney_vis_nd if canonical_study_key(r) == sk]
        kidney_by_study[sk] = summarize_subset(rs)
        kidney_by_study[sk]["titles"] = sorted({r["dataset_title"].strip() for r in rs})

    # Per-section clean human records (compact)
    sections_compact = [
        {
            "id": r["id"],
            "st_technology": r["st_technology"].strip(),
            "preservation_method": r["preservation_method"].strip() or "unspecified",
            "organ": r["organ"].strip(),
            "oncotree_code": r["oncotree_code"].strip() or "",
            "disease_state": r["disease_state"].strip(),
            "patient": r["patient"].strip(),
            "dataset_title": r["dataset_title"].strip(),
            "study_key": canonical_study_key(r),
            "is_10x_demo": is_10x_demo(r),
            "spots_under_tissue": parse_spots(r),
            "nb_genes": int(float(r["nb_genes"])) if (r.get("nb_genes") or "").strip() else 0,
        }
        for r in h11_clean
    ]

    # Count unique non-demo vs 10x demo across all clean human
    all_clean_summary = {
        "all": summarize_subset(h11_clean),
        "non_demo_academic": summarize_subset([r for r in h11_clean if not is_10x_demo(r)]),
        "tenx_demo": summarize_subset([r for r in h11_clean if is_10x_demo(r)]),
    }

    ledger = {
        "schema_version": 1,
        "as_of": "2026-12-24",
        "pinned_version": "HEST_v1_1_0.csv",
        "inputs": {
            "hest_v1_1_0": {"path": str(HEST_V110), "sha256": sha256_file(HEST_V110), "n_rows": len(h11_all)},
            "hest_v1_3_0_local_crosscheck": {"path": str(HEST_V130), "sha256": sha256_file(HEST_V130), "n_rows": len(h13_all)},
            "hf_api_hest_v1_3_0_publicly_readable": False,
            "hf_api_note": "MahmoodLab/hest is gated=auto on HF; unauthenticated probe returns 401 Restricted. Local verified copy used solely as delta cross-check.",
        },
        "exclusions": {
            "n_total_v1_1_0": len(h11_all),
            "n_non_human_excluded": len(h11_non_human),
            "n_human_before_seal_excl": len(h11_human),
            "n_sealed_gse250346_excluded": len(h11_sealed),
            "n_sealed_non_human": len(h11_sealed_non_human),
            "sealed_gse250346_ids": sorted(r["id"] for r in h11_sealed),
            "n_clean_human": len(h11_clean),
            "p1_p2_identifier_overlap_hits": p1_p2_hits,
        },
        "hest_v1_3_0_delta": {
            "n_total_v1_3_0": len(h13_all),
            "n_added_rows_vs_v1_1_0": len(added_in_13),
            "n_added_human_rows": len(added_human_13),
            "n_added_human_by_tech": dict(Counter(r["st_technology"].strip() for r in added_human_13)),
            "n_clean_human_v1_3_0": len(h13_clean),
            "n_sealed_in_v1_3_0": len(h13_sealed),
            "n_clean_human_xenium_v1_3_0": sum(r["st_technology"].strip().startswith("Xenium") for r in h13_clean),
            "n_clean_human_visium_v1_3_0": sum(r["st_technology"].strip() == "Visium" for r in h13_clean),
            "note": "ZERO standard Visium sections were added between v1.1.0 and v1.3.0 (all 47 added rows are Visium HD, Visium HD 3', Xenium, or Xenium 5k). Therefore pinning v1.1.0 loses 0 standard Visium slides and matches both MoLF and STPath's exact training version!",
        },
        "clean_human_summary": all_clean_summary,
        "by_st_technology": by_tech,
        "tech_x_preservation": tech_x_pres,
        "by_organ_all_clean": by_organ_all,
        "visium_learning_curves": visium_learning_curves,
        "visium_nondemo_title_merges": title_merges,
        "visium_nondemo_studies": visium_nondemo_studies,
        "kidney_visium_nondemo_by_study": kidney_by_study,
        "compute_estimates": {
            "all_clean_human_629": est_compute(len(h11_clean), sum(parse_spots(r) for r in h11_clean)),
            "visium_all_421": est_compute(len(vis_all), sum(parse_spots(r) for r in vis_all)),
            "visium_nondemo_389": est_compute(len(vis_nondemo), sum(parse_spots(r) for r in vis_nondemo)),
            "kidney_visium_nondemo_61": est_compute(len(kidney_vis_nd), sum(parse_spots(r) for r in kidney_vis_nd)),
            "bowel_visium_nondemo_64": est_compute(
                sum(r["organ"].strip() == "Bowel" for r in vis_nondemo),
                sum(parse_spots(r) for r in vis_nondemo if r["organ"].strip() == "Bowel"),
            ),
            "brain_visium_nondemo_37": est_compute(
                sum(r["organ"].strip() == "Brain" for r in vis_nondemo),
                sum(parse_spots(r) for r in vis_nondemo if r["organ"].strip() == "Brain"),
            ),
            "lung_visium_nondemo_35": est_compute(
                sum(r["organ"].strip() == "Lung" for r in vis_nondemo),
                sum(parse_spots(r) for r in vis_nondemo if r["organ"].strip() == "Lung"),
            ),
        },
        "sections": sections_compact,
    }

    out_path = OUT_DIR / "hest_clean_ledger.json"
    out_path.write_text(json.dumps(ledger, indent=2), encoding="utf-8")
    print(f"Wrote {out_path} ({out_path.stat().st_size:,} bytes)")
    print(f"Clean human HEST v1.1.0: {len(h11_clean)} sections (excl {len(h11_non_human)} non-human, {len(h11_sealed)} sealed GSE250346; P1/P2 overlap hits={p1_p2_hits})")
    print("By tech (all | non-demo | 10x demo):")
    for t, d in by_tech.items():
        print(f"  {t:24s}: {d['all']['n_sections']:3d} ({d['all']['n_independent_studies']:2d} st, {d['all']['conservative_donor_lower_bound']:3d} lb-d) | "
              f"{d['non_demo_academic']['n_sections']:3d} ({d['non_demo_academic']['n_independent_studies']:2d} st, {d['non_demo_academic']['conservative_donor_lower_bound']:3d} lb-d) | "
              f"{d['tenx_demo']['n_sections']:2d} demo")
    print("Visium Learning Curves (WITH -> WITHOUT 10x demos):")
    for org, d in visium_learning_curves.items():
        w, wo = d["with_10x_demos"], d["without_10x_demos"]
        print(f"  {org:25s}: WITH {w['n_sections']:3d} sec / {w['n_independent_studies']:2d} st / {w['n_explicit_labeled_donors']:2d} lab / {w['conservative_donor_lower_bound']:3d} lb-d | "
              f"WO {wo['n_sections']:3d} sec / {wo['n_independent_studies']:2d} st / {wo['n_explicit_labeled_donors']:2d} lab / {wo['conservative_donor_lower_bound']:3d} lb-d (spots={wo['total_spots']:,})")


if __name__ == "__main__":
    main()
