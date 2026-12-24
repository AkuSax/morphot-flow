"""Tests for the Priority 2 provenance audit.  Metadata only: no count matrix is opened.

Run from morphot_flow:
  .\\run.ps1 python -m unittest discover -s explore/v2/visium_prospective -p "test_provenance.py" -v
Every check re-derives its numbers from the raw metadata files (manifests, GEO series matrices, HEST tables),
not from provenance.json, and then compares with provenance.json.
"""
import csv
import glob
import gzip
import hashlib
import json
import re
import sys
import unittest
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
FLOW = HERE.parents[2]
ROOT = FLOW.parent
MAN = ROOT / "work" / "staging_manifests"
GEO = HERE / "geo_metadata"
REF = HERE / "ref"
LUNG, BRCA, LIVER = "visium_ffpe_lung_gse273378", "visium_hd_breast_prostate_gse359140", "visium_hd_liver_zenodo24721402"
RECOVERED = ("GSM10279693", "GSM10279695", "GSM10279696")


def jload(p):
    if str(p).endswith(".gz"):
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def ids_of(p):
    with open(p, encoding="utf-8") as f:
        return {r["sample_id"] for r in csv.DictReader(f)}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def manifest(name):
    p = MAN / name
    if not p.exists():
        raise AssertionError(f"mandatory staging manifest missing (a missing input is a FAILURE, never a skip): {p}")
    return jload(p)


def uf_groups(edges, nodes):
    parent = {n: n for n in nodes}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in edges:
        parent[find(a)] = find(b)
    g = defaultdict(set)
    for n in nodes:
        g[find(n)].add(n)
    return sorted(g.values(), key=lambda s: (-len(s), sorted(s)[0]))


def hest_rows(path):
    with open(path, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def series(path):
    rows = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!"):
                p = line.rstrip("\n").split("\t")
                rows[p[0]].append([x.strip('"') for x in p[1:]])
    return rows


PROV = jload(HERE / "provenance.json")
COH = {c["cohort_id"]: c for c in PROV["cohorts"]}


class Schema(unittest.TestCase):
    def test_top_level_and_policy(self):
        for k in ("schema_version", "as_of", "policy", "inputs", "cohorts", "overlap", "summary"):
            self.assertIn(k, PROV)
        self.assertEqual(PROV["schema_version"], 1)
        self.assertEqual(PROV["policy"], {"metadata_only": True, "rna_matrices_opened": False, "models_run": False,
                                          "vms_started": False, "git_commits": False})
        self.assertEqual(set(COH), {LUNG, BRCA, LIVER})
        self.assertEqual(PROV["summary"], {k: v["counts"] for k, v in COH.items()})

    def test_every_cohort_has_required_fields(self):
        for cid, c in COH.items():
            for k in ("accessions", "titles", "license", "platform", "counts", "caveats", "gcs"):
                self.assertIn(k, c, f"{cid} lacks {k}")
            self.assertIsInstance(c["caveats"], list)
            self.assertGreaterEqual(len(c["caveats"]), 5, cid)
            self.assertTrue(all(isinstance(x, str) and x for x in c["caveats"]))

    def test_samples_have_unique_ids_and_known_keys(self):
        for cid in (LUNG, BRCA):
            sm = COH[cid]["samples"]
            self.assertEqual(len({s["gsm"] for s in sm}), len(sm))
            self.assertTrue(all(re.fullmatch(r"GSM\d+", s["gsm"]) for s in sm))
            self.assertTrue(all(s["donor"] for s in sm))

    def test_input_checksums_still_match(self):
        bad, missing = [], []
        for name, v in PROV["inputs"].items():
            p = ROOT / v["path"]
            if not p.exists():
                missing.append(name)          # EVERY mandatory input must exist: no silent continue
                continue
            if sha(p) != v["sha256"]:
                bad.append(name)
        self.assertEqual(missing, [], "mandatory input file missing")
        self.assertEqual(bad, [], "input changed since provenance.json was built; rebuild and re-review")
        self.assertGreaterEqual(len(PROV["inputs"]), 25)

    def test_every_reference_file_is_hashed(self):
        listed = {Path(v["path"]).name for v in PROV["inputs"].values()}
        for f in list(REF.glob("*.csv")) + list(GEO.glob("*")):
            self.assertIn(f.name, listed, f"{f.name} is not hash-listed in provenance.json inputs")


class LungGSE273378(unittest.TestCase):
    def setUp(self):
        self.m = manifest("gse273378.json")
        self.rows = []
        for s in self.m["series_matrix_metadata"]["samples"]:
            c = dict(x.split(": ", 1) for x in s["characteristics"])
            self.rows.append((s["gsm"], c["patient id"], c["block id"], c["slide id"], c["passed qc"]))

    def test_counts_rederived_from_manifest(self):
        c = COH[LUNG]["counts"]
        self.assertEqual(len(self.rows), c["sections"], 16)
        self.assertEqual(len({r[1] for r in self.rows}), c["donors"], 14)
        self.assertEqual(len({r[2] for r in self.rows}), c["blocks"], 16)
        self.assertEqual(len({r[3].rsplit("-", 1)[0] for r in self.rows}), c["physical_slides"], 4)
        self.assertEqual(c["image_files"], self.m["summary"]["zenodo_tif_count"])
        self.assertEqual(c["tar_members"], 160)
        self.assertEqual(self.m["summary"]["unique_patient_count"], 14)

    def test_donors_with_two_blocks_and_components(self):
        by = defaultdict(list)
        for r in self.rows:
            by[r[1]].append(r[0])
        multi = {d: sorted(v) for d, v in by.items() if len(v) > 1}
        self.assertEqual(set(multi), {"21448", "30868"})
        self.assertEqual(COH[LUNG]["donors_with_multiple_sections"], multi)
        nodes = {"D" + r[1] for r in self.rows} | {"S" + r[3].rsplit("-", 1)[0] for r in self.rows}
        g = uf_groups([("D" + r[1], "S" + r[3].rsplit("-", 1)[0]) for r in self.rows], nodes)
        sizes = sorted(len([n for n in s if n[0] == "D"]) for s in g)
        self.assertEqual(sizes, [4, 10])
        prov = sorted(len(c["donors"]) for c in COH[LUNG]["donor_slide_components"])
        self.assertEqual(prov, sizes)
        for c in COH[LUNG]["donor_slide_components"]:
            self.assertEqual(len(c["donors"]), len(set(c["donors"])))
        self.assertEqual(sum(len(c["sections"]) for c in COH[LUNG]["donor_slide_components"]), 16)

    def test_qc_and_flipped_flags(self):
        fail = [r[0] for r in self.rows if r[4] != "TRUE"]
        self.assertEqual(fail, ["GSM8427435"])
        c = COH[LUNG]["counts"]
        self.assertEqual((c["authors_qc_pass_sections"], c["authors_qc_pass_donors"]), (15, 13))
        flipped = sorted(s["gsm"] for s in COH[LUNG]["samples"] if "flipped" in s["image_file"])
        self.assertEqual(flipped, ["GSM8427428", "GSM8427437"])
        self.assertEqual(sorted(k for k in self.m["tiff_headers"] if "flipped" in k),
                         ["V10N16-321_D1_flipped.tif", "V10N16-322_A1_flipped.tif"])
        rgba = [k for k, v in self.m["tiff_headers"].items() if v["samplesperpixel"] == 4]
        self.assertEqual(rgba, ["V10N16-321_B1.tif"])

    def test_scale_conflict_is_recorded(self):
        p = COH[LUNG]["platform"]
        lo, hi = p["mpp_range_scalefactors"]
        self.assertEqual((round(lo, 6), round(hi, 6)), tuple(self.m["summary"]["scalefactor_mpp_range"]))
        self.assertAlmostEqual(p["mpp_aperio_header"], 0.5036)
        self.assertGreater(p["mpp_aperio_header"] / hi, 1.15)
        self.assertTrue(any("0.5036" in x for x in COH[LUNG]["caveats"]))

    def test_gsm_image_mapping_is_one_to_one(self):
        mp = hest_rows(GEO / "zenodo21842070_HE_image_GSM_mapping.csv")
        self.assertEqual(len(mp), 16)
        self.assertEqual({r["GSM_ID"] for r in mp}, {r[0] for r in self.rows})
        self.assertEqual(len({r["Filename"] for r in mp}), 16)

    def test_license_and_gcs(self):
        self.assertEqual(COH[LUNG]["license"]["zenodo_record"], "cc-by-4.0")
        self.assertTrue(COH[LUNG]["gcs"]["verified_exact_match"])
        self.assertEqual(COH[LUNG]["gcs"]["bytes"], self.m["gcs_verification"]["gcs_bytes"])


class SimplexGSE359140(unittest.TestCase):
    def setUp(self):
        self.m = manifest("gse359140.json")
        self.samples = []
        for f in sorted(GEO.glob("GSE359140-GPL*_series_matrix.txt.gz")):
            r = series(f)
            for i, gsm in enumerate(r["!Sample_geo_accession"][0]):
                self.samples.append((gsm, r["!Sample_title"][0][i], r["!Sample_source_name_ch1"][0][i], r["!Sample_platform_id"][0][i]))
        self.samples.sort(key=lambda x: int(x[0][3:]))

    def test_series_matrix_and_filelist_hashes_match_manifest(self):
        want = {Path(f["relpath"]).name: f["sha256"] for f in self.m["files"]}
        for f in GEO.glob("GSE359140-GPL*_series_matrix.txt.gz"):
            self.assertEqual(sha(f), want[f.name], f.name)
        self.assertEqual(sha(GEO / "filelist.txt"), want["filelist.txt"])
        self.assertEqual(len(list(GEO.glob("GSE359140-GPL*_series_matrix.txt.gz"))), 5)

    def test_sample_classes(self):
        self.assertEqual(len(self.samples), 30)
        sn = [s for s in self.samples if "snRNA" in s[1]]
        mouse = [s for s in self.samples if "snRNA" not in s[1] and s[2] == "brain"]
        human = [s for s in self.samples if "snRNA" not in s[1] and s[2] != "brain"]
        self.assertEqual((len(sn), len(mouse), len(human)), (13, 2, 15))
        c = COH[BRCA]["counts"]
        self.assertEqual((c["human_spatial_sections"], c["mouse_spatial_samples"], c["snrna_libraries"]), (15, 2, 13))
        hd = [s for s in human if "Visium HD" in s[1]]
        self.assertEqual((len(hd), len(human) - len(hd)), (4, 11))
        self.assertEqual((c["human_visium_hd_sections"], c["human_cytassist_sections"]), (4, 11))

    def test_donor_counts_and_shared_donors(self):
        human = [s for s in self.samples if "snRNA" not in s[1] and s[2] != "brain"]
        donors = defaultdict(list)
        for gsm, t, src, _ in human:
            m = re.search(r"(patient\d+|pt\d+)", t.split("SIMPlex")[0] + " " + t)
            lib = re.search(r"vis(?:HD)?(BC|PC)_((?:patient\d+|pt\d+)(?:_\d+)?)", t)
            key = ("BC:" if "Breast" in t else "PC:") + re.sub(r"_\d+$", "", re.search(r"(patient\d+|pt\d+)", t).group(1))
            donors[key].append(gsm)
        self.assertEqual(len(donors), 12)
        shared = {d: v for d, v in donors.items() if len(v) > 1}
        self.assertEqual(set(shared), {"BC:patient4", "BC:patient5", "BC:patient10"})
        self.assertEqual({d: sorted(v) for d, v in shared.items()}, {d: sorted(v) for d, v in COH[BRCA]["donors_with_multiple_spatial_sections"].items()})
        self.assertEqual(COH[BRCA]["counts"]["breast_donors"], 10)
        self.assertEqual(COH[BRCA]["counts"]["prostate_donors"], 2)
        self.assertEqual(len(COH[BRCA]["donor_components"]), 12)
        self.assertNotIn("BC:patient6", shared)      # patient6 is shared only in snRNA pools, not in spatial sections

    def test_patient10_and_pt10_are_not_merged(self):
        ds = {s["donor"] for s in COH[BRCA]["samples"]}
        self.assertIn("BC:patient10", ds)
        self.assertIn("PC:pt10", ds)

    def test_conservative_blocks_follow_snrna_pools(self):
        blocks = sorted(sorted(b) for b in COH[BRCA]["conservative_blocks_snrna_pooling"])
        self.assertEqual(blocks, sorted([["BC:patient1", "BC:patient2"], ["BC:patient3"], ["BC:patient10"],
                                         ["BC:patient4", "BC:patient5", "BC:patient6"], ["BC:patient7", "BC:patient8", "BC:patient9"],
                                         ["PC:pt10", "PC:pt20"]]))
        self.assertEqual(sum(len(b) for b in blocks), 12)

    def test_tar_listing_and_images(self):
        with open(GEO / "filelist.txt", encoding="utf-8") as f:
            rows = [l.rstrip("\n").split("\t") for l in f][1:]
        members = [r for r in rows if r[0] == "File"]
        self.assertEqual(len(members), self.m["files"][5]["tar_member_count"], 158)
        self.assertEqual(sum(r[1].endswith("_HE.tif.gz") for r in members), 15)
        self.assertEqual(sum(r[1].endswith("_HE.jpg.gz") for r in members), 2)
        self.assertEqual(sum(r[1].endswith("_CytAssist.tif.gz") for r in members), 17)
        self.assertEqual(COH[BRCA]["counts"]["he_tif_files_human"], 15)
        sq = [r[1] for r in members if "square_" in r[1] and r[1].endswith(".h5")]
        self.assertEqual(len(sq), 4)
        self.assertTrue(all("square_008um" in x for x in sq), "only 8 um bins are deposited for Visium HD")
        self.assertEqual(COH[BRCA]["platform"]["bin_layout_deposited"], ["square_008um"])

    def test_mpp_not_in_manifest_is_flagged(self):
        self.assertNotIn("mpp", json.dumps(self.m).lower())
        self.assertIn("NOT present", COH[BRCA]["platform"]["mpp_status"])
        self.assertIsNone(COH[BRCA]["license"]["stated"])


class LiverZenodo24721402(unittest.TestCase):
    def setUp(self):
        self.m = manifest("zenodo24721402.json")

    def test_units_and_donors(self):
        names = [e["name"] for e in self.m["zip_listing"]]
        top = {n.split("/")[1] for n in names if n.count("/") >= 2}
        self.assertEqual({t for t in top if "." not in t}, {"M1", "M2", "M6_M2"})
        c = COH[LIVER]["counts"]
        self.assertEqual((c["donors_staged"], c["primary_sections"], c["raw_capture_units"]), (3, 3, 4))
        self.assertEqual(sum(1 for n in names if n.lower().endswith((".tif", ".tiff"))), self.m["summary"]["tiff_count"], 9)
        self.assertEqual(len(names), self.m["summary"]["zip_file_count"], 51)
        prim = [u for u in COH[LIVER]["units"] if u["primary"]]
        self.assertEqual([u["donor"] for u in prim], ["M1", "M2", "M6"])

    def test_m2_m6_share_a_capture_component(self):
        comps = sorted(sorted(c["donors"]) for c in COH[LIVER]["donor_components"])
        self.assertEqual(comps, [["M1"], ["M2", "M6"]])
        self.assertTrue(any("M6_M2" in x and "twice" in x for x in COH[LIVER]["caveats"]))

    def test_mpp_range_and_inconsistent_bin_size_flag(self):
        mpps = [v["microns_per_pixel"] for v in self.m["scalefactors"].values()]
        lo, hi = COH[LIVER]["platform"]["mpp_range_scalefactors"]
        self.assertAlmostEqual(lo, min(mpps))
        self.assertAlmostEqual(hi, max(mpps))
        self.assertLess(hi / lo, 1.01)
        bins = {v["bin_size_um"] for k, v in self.m["scalefactors"].items() if "M6 only" not in k}
        self.assertEqual(bins, {2.0, 8.0})        # M1 says 8, M2 and M6_M2 say 2: documented inconsistency

    def test_record_license_version_and_authors(self):
        rec = jload(GEO / "zenodo24721402_record.json")
        self.assertEqual(rec["metadata"]["license"]["id"], "cc-by-4.0")
        self.assertEqual(rec["metadata"]["version"], "v10")
        self.assertEqual(COH[LIVER]["publication"]["record_version"], "v10")
        self.assertEqual(COH[LIVER]["license"]["zenodo_record"], "cc-by-4.0")
        sheet = rec["metadata"]["description"]
        self.assertIn("n = 8", sheet)

    def test_manifest_flags_visium_zip_skipped(self):
        self.assertIn("intentionally skipped", " ".join(self.m["accessions"]))
        self.assertTrue(COH[LIVER]["counts"]["visium_v1_v2_zip_skipped"])


class NoOverlap(unittest.TestCase):
    """Zero accession / sample / publication overlap with every reference partition we can read."""

    @classmethod
    def setUpClass(cls):
        cls.h11 = hest_rows(REF / "data_Hest_Bench_HEST_v1_1_0.csv")
        p13 = FLOW / "local" / "explore" / "w2" / "HEST_v1_3_0.csv"
        assert p13.exists(), f"mandatory HEST_v1_3_0.csv missing: {p13}"
        cls.h13 = hest_rows(p13)
        cls.needles = {
            LUNG: ["GSE273378", "21842070", "21842069", "10.1038/s41467-026-70600-2", "41876493", "V10N16", "LM_SD_"] + [s["gsm"] for s in COH[LUNG]["samples"]],
            BRCA: ["GSE359140", "PRJNA1576438", "SIMPlex"] + [s["gsm"] for s in COH[BRCA]["samples"]],
            LIVER: ["24721402", "14276368", "17730701", "Itzkovitz", "Novoselsky", "Yakubovsky"],
        }

    def _blob(self, rows):
        return [" ".join(r.values()).lower() for r in rows]

    def test_not_in_hest_v110(self):
        b = self._blob(self.h11)
        for cid, ns in self.needles.items():
            for n in ns:
                self.assertFalse(any(n.lower() in x for x in b), f"{cid}: {n} found in HEST v1.1.0")

    def test_not_in_hest_v130(self):
        self.assertIsNotNone(self.h13, "mandatory HEST_v1_3_0.csv missing")
        b = self._blob(self.h13)
        for cid, ns in self.needles.items():
            for n in ns:
                self.assertFalse(any(n.lower() in x for x in b), f"{cid}: {n} found in HEST v1.3.0")

    def test_provenance_overlap_block_agrees(self):
        for cid, v in PROV["overlap"]["per_cohort_text_search"].items():
            self.assertEqual((v["total_hits_v1_1_0"], v["total_hits_v1_3_0"]), (0, 0), cid)
        for cid, lst in PROV["overlap"]["title_similarity_vs_hest"].items():
            for t in lst:
                self.assertLess(t["max_token_jaccard_vs_hest_v1_3_0"], 0.5, (cid, t["closest"]))

    def test_molf_splits_are_subsets_of_hest_v110_and_exclude_staged(self):
        ids = {r["id"] for r in self.h11}
        seen = set()
        files = sorted(glob.glob(str(REF / "data_Hest_Bench_hest_pathway_clean_split_*.csv")))
        self.assertEqual(len(files), 8)
        for f in files:
            s = ids_of(f)
            self.assertTrue(s <= ids, f)
            seen |= s
        staged_tokens = {s["gsm"] for c in (LUNG, BRCA) for s in COH[c]["samples"]}
        self.assertFalse(seen & staged_tokens)
        self.assertTrue(all(re.fullmatch(r"(TENX|NCBI|MEND|INT|ZEN|SPA|TEN)?[A-Z]*\d+", x) for x in seen))

    def test_molf_trained_on_sealed_gse250346_but_no_staged_cohort_is_that_study(self):
        sealed = {r["id"] for r in self.h11 if "GSE250346" in " ".join(r.values())}
        self.assertEqual(len(sealed), 20)
        tr = ids_of(REF / "data_Hest_Bench_hest_pathway_clean_split_0_train_split.csv")
        va = ids_of(REF / "data_Hest_Bench_hest_pathway_clean_split_0_val_split.csv")
        self.assertEqual((len(tr & sealed), len(va & sealed)), (15, 4))
        for c in COH.values():
            self.assertFalse(any("GSE250346" in a for a in c["accessions"]))
            self.assertNotIn("GSE250346", json.dumps(c["titles"]))

    def test_not_in_a1_partition_manifest_or_partition_e(self):
        a1 = jload(FLOW / "explore" / "v2" / "a1_data_audit" / "manifest.json")
        blob = json.dumps([a1["retained_sections"], a1["excluded_external"]]).lower()
        for ns in self.needles.values():
            for n in ns:
                if n.startswith(("GSE", "PRJNA")) or n.isdigit():
                    self.assertNotIn(n.lower(), blob)
        partition_e = {"GSE300147", "GSE311609", "GSE312932", "GSE335962", "GSE349917", "GSE351850", "15789780", "17508360"}
        secondary = {"GSE319940", "S-BIAD2339", "S-BIAD1600", "GSE250346", "GSE276934"}
        siblings = {"GSE351843", "GSE351849", "GSE350571", "S-BIAD3080"}
        mine = {a for c in COH.values() for a in c["accessions"]} | {"21842070"}
        flat = " ".join(mine)
        for x in partition_e | secondary | siblings:
            self.assertNotIn(x, flat)

    def test_not_a_visium_supply_study(self):
        sup = jload(FLOW / "explore" / "v2" / "a6_protocol" / "visium_supply.json")
        titles = " ".join(s["study"].lower() for s in sup["studies"])
        for cid, c in COH.items():
            for t in c["titles"].values():
                self.assertNotIn(t.lower()[:60], titles)
        self.assertEqual((sup["human_visium_studies"], sup["sections"]), (30, 388))

    def test_no_identifier_shared_between_staged_cohorts(self):
        gsm = [s["gsm"] for c in (LUNG, BRCA) for s in COH[c]["samples"]]
        self.assertEqual(len(gsm), len(set(gsm)))
        acc = [a for c in COH.values() for a in c["accessions"]]
        self.assertEqual(len(acc), len(set(acc)))

    def test_oncotree_labels_needed_for_molf_exist(self):
        lab = PROV["overlap"]["molf_oncotree_labels_seen_in_train"]
        for k in ("Healthy", "Cancer_Unspecified", "LUNG", "PRAD", "IDC", "Unknown"):
            self.assertIn(k, lab)
        self.assertNotIn("LUAD", lab)      # lung adenocarcinoma has no own class in the training labels: fall back per PROTOCOL gate G4


class GateOutputs(unittest.TestCase):
    """The pre-freeze gate outputs exist, are internally consistent and prove that no count array was opened."""

    @classmethod
    def setUpClass(cls):
        p = HERE / "gates_results.json"
        assert p.exists(), "gates_results.json is mandatory"
        cls.R = jload(p)

    def test_no_count_array_was_opened(self):
        pol = self.R["policy"]
        self.assertIs(pol["rna_count_arrays_opened"], False)
        self.assertEqual(set(pol["h5_dataset_paths_accessed"]), {"/matrix/features/name", "/matrix/features/id", "/matrix/features/feature_type"})
        self.assertGreaterEqual(pol["h5_open_calls"], 1)

    def test_all_sections_are_decided(self):
        sec = self.R["sections"]
        self.assertEqual((len(sec[LUNG]), len(sec[BRCA]), len(sec[LIVER])), (16, 15, 3))
        self.assertEqual(set(self.R["G4"]), set(sec[LUNG]) | set(sec[BRCA]) | set(sec[LIVER]))
        for cohort in sec.values():
            for k, v in cohort.items():
                self.assertIn(v["G2_action"], {"keep", "keep_flagged", "keep_frame_only", "keep_apply_transform", "drop", "exclude",
                                               "exclude_confirmatory_S5_mask_limited"}, k)

    def test_lung_scale_conflict_is_settled_by_pitch(self):
        r = self.R["G1_lung_resolution"]["pitch_derived_mpp"]
        self.assertEqual(r["n_sections"], 16)
        self.assertTrue(0.495 < r["mean"] < 0.51, r)
        self.assertLess(r["max"] / r["min"] - 1, 0.01)
        sd = self.R["G1_lung_resolution"]["scalefactor_spot_diameter_mpp"]
        self.assertTrue(0.42 < sd["min"] < sd["max"] < 0.43)

    def test_gstar_files_match_gates_results(self):
        import yaml
        with open(HERE.parent / "molf_audit" / "molf_genes.yaml", encoding="utf-8") as fh:
            molf = {g.upper() for g in yaml.safe_load(fh)["genes"]}
        for name, meta in self.R["G5"].items():
            o = jload(HERE / meta["file"])
            self.assertEqual(o["gstar_sha256"], meta["gstar_sha256"])
            self.assertEqual(hashlib.sha256("\n".join(o["genes"]).encode()).hexdigest(), o["gstar_sha256"])
            self.assertEqual(o["genes"], sorted(set(o["genes"])))
            self.assertTrue(set(o["genes"]) <= molf)
            self.assertEqual(len(o["genes"]), o["n_gstar"])
            self.assertGreaterEqual(o["n_gstar"], 800, name)
            self.assertFalse(set(o["genes"]) & set(o["duplicated_symbols_in_any_table_among_molf"]))

    def test_frozen_labels(self):
        for k, v in self.R["G4"].items():
            self.assertEqual(v["sensitivity"], "Unknown")
            self.assertIn(v["oncotree"], PROV["overlap"]["molf_oncotree_labels_seen_in_train"])
        self.assertEqual({v["oncotree"] for v in self.R["G4"].values() if v["cohort"] == "L"}, {"LUNG"})
        self.assertEqual({v["oncotree"] for v in self.R["G4"].values() if v["cohort"] == "H"}, {"Healthy"})

    def test_m6_crop_mapping_is_exact(self):
        m = self.R["M6_crop_mapping"]
        self.assertEqual(m["crop_barcodes_found_in_M6_M2_positions"], m["crop_positions_rows"])
        self.assertEqual(m["M6_bins_8um_csv_rows"], m["M6_bins_in_M6_M2_positions"])
        self.assertEqual((m["pixel_offset_px_dx_mad"], m["pixel_offset_px_dy_mad"]), (0.0, 0.0))
        self.assertTrue(m["crop_array_origin_equals_full"])

    def test_simplex_frame_owner_is_recorded_for_every_section(self):
        fr = self.R["GSE359140_frames"]
        self.assertEqual(len(fr), 15)
        for k, v in fr.items():
            self.assertTrue(v["owner"] in ("HE", "CytAssist", "HE_recovered_affine") or v["owner"].startswith("none verified"), k)   # HD patient4: frozen gate NCC 0.869 (R1 shows 0.994 but G3 drops it anyway)
            self.assertGreater(v["mpp_pitch"], 0)
            self.assertTrue(v["frame_verified"], k) if k in RECOVERED else None
        self.assertEqual(sum(v["owner"] == "HE" for v in fr.values()), 11)
        self.assertEqual(sum(v["owner"] == "CytAssist" for v in fr.values()), 0)
        self.assertEqual({k for k, v in fr.items() if v["owner"] == "HE_recovered_affine"}, set(RECOVERED))

    def test_recovered_frames_obey_the_strict_standard(self):
        """R1: HE.tif of patient3/5/6 = 2x-downsampled crop; frame = affine from alignment.json, verified at NCC >= 0.90."""
        B = self.R["sections"][BRCA]
        for gsm in RECOVERED:
            v = B[gsm]
            fr = v["frame_recovery"]
            self.assertEqual(fr["he_tif_hw_px"], [37738, 37738])
            self.assertGreaterEqual(fr["ncc_recovered_affine"], 0.90)
            self.assertLessEqual(fr["fit_rms_fullres_px"], 1.0)
            self.assertAlmostEqual(fr["scale_fullres_over_he"], 2.0, delta=0.01)
            self.assertLess(abs(fr["rotation_deg"]), 0.1)
            self.assertEqual(fr["n_spots_fit"], 14336)
            self.assertAlmostEqual(fr["he_tif_mpp_pitch"], fr["he_tif_mpp_header"], delta=0.02 * fr["he_tif_mpp_header"])
            self.assertAlmostEqual(fr["he_tif_mpp_header"], 0.34448, places=4)
            self.assertAlmostEqual(fr["fullres_mpp_pitch"] * fr["scale_fullres_over_he"], fr["he_tif_mpp_pitch"], delta=0.003)
            self.assertLessEqual(abs(v["G1"]["axis_ratio_x_over_y"] - 1.0), 0.02)
            self.assertTrue(all(fr["verification"][k] for k in ("ncc_ge_0.90", "template_peak_matches_chain_within_2_hires_px", "all_nulls_below_pass", "axis_ratio_within_2pct")))
            self.assertLess(max(fr["ncc_dihedral_nulls"].values()), 0.90)
            self.assertLessEqual(max(fr["ncc_shift_hires_px"][k] for k in ("-8,0", "8,0", "0,-8", "0,8")), 0.90)
            self.assertTrue(all(v["frame_checks"].values()), (gsm, v["frame_checks"]))
            self.assertTrue(v["frame_verified"])
            # A inverts exactly: he = inv(A)(full - t) round-trips
            import numpy as np
            A, t = np.array(fr["A"]), np.array(fr["t"])
            p = np.array([[50000.0, 40000.0], [7.0, 9.0]])
            self.assertTrue(np.allclose((p - t) @ np.linalg.inv(A).T @ A.T + t, p))
        self.assertEqual({k: B[k]["G2_action"] for k in RECOVERED},
                         {"GSM10279693": "keep_frame_only", "GSM10279695": "exclude_confirmatory_S5_mask_limited", "GSM10279696": "keep_frame_only"})
        for gsm in ("GSM10279693", "GSM10279696"):
            self.assertGreaterEqual(B[gsm]["eligible_units_ge_0.50"], 500)
            self.assertTrue(B[gsm]["confirmatory"])
        self.assertFalse(B["GSM10279695"]["confirmatory"])

    def test_control_and_hd_patient4_checks_are_recorded(self):
        raw = jload(HERE / "gates_raw" / "raw_recover_brca.json.gz")
        c = raw["sections"]["GSM10279691"]
        self.assertGreaterEqual(c["ncc_recovered_affine"], 0.90)
        self.assertAlmostEqual(c["chain"]["scale_x"], 1.0, places=4)          # control: HE.tif IS the full-res frame
        self.assertLess(abs(c["chain"]["t"][0]) + abs(c["chain"]["t"][1]), 0.1)
        hd = jload(HERE / "gates_raw" / "hd_patient4_ncc_check.json")
        self.assertGreaterEqual(hd["ncc_HE_shrunk_to_hires_size_INTER_AREA_by_dihedral"]["identity"], 0.99)
        B = self.R["sections"][BRCA]["GSM10279702"]
        self.assertEqual(B["G2_action"], "drop")                              # still < 500 eligible tiles
        self.assertLess(B["eligible_units_ge_0.50"], 500)

    def test_bv_is_inference_eligible_at_the_minimum(self):
        st = self.R["cohort_status"]["B-V"]
        self.assertEqual((st["donors_confirmatory"], st["sections_confirmatory"], st["donors_in_deposit"]), (8, 9, 10))
        self.assertEqual(st["status"], "conditional_inference")
        self.assertIn("BC:patient3", st["donor_ids"])
        self.assertIn("BC:patient6", st["donor_ids"])
        self.assertNotIn("BC:patient5", st["donor_ids"])
        self.assertAlmostEqual(st["fraction_donors_lost_to_gates"], 0.2)
        self.assertEqual(self.R["cohort_status"]["L"]["status"], "conditional_inference")
        self.assertEqual(self.R["cohort_status"]["B-HD"]["donors_usable"], 2)

    def test_recovery_opened_no_count_array(self):
        pol = self.R["policy"]
        self.assertEqual((pol["frame_recovery_h5_files_opened"], pol["frame_recovery_matrix_members_extracted"]), (0, 0))
        self.assertIs(pol["rna_count_arrays_opened"], False)
        src = (HERE / "recover_frames_vm.py").read_text(encoding="utf-8")
        for bad in ("import h5py", "h5py.File", "read_feature_names", "filtered_feature_bc_matrix", ".h5\""):
            self.assertNotIn(bad, src)
        raw = jload(HERE / "gates_raw" / "raw_recover_brca.json.gz")
        self.assertFalse(any("h5" in k.lower() for k in raw))

    def test_recovery_documented_in_protocol(self):
        txt = (HERE / "PROTOCOL.md").read_text(encoding="utf-8")
        for needle in ("Recovery R1", "inv(A) @ (fullres_xy − t)", "NCC ≥ 0.90", "exactly 8 donors", "9 / 8 after the image gates"):
            self.assertIn(needle, txt)
        self.assertTrue((HERE / "gates_raw" / "b_v_alignment_diagnosis.md").exists())


class P0Corrections(unittest.TestCase):
    """Astra 6.3 section 7-10 findings, each as an executable assertion."""

    def test_lung_confirmatory_components_are_3_and_10(self):
        comps = COH[LUNG]["confirmatory_donor_slide_components"]
        self.assertEqual(sorted(len(c["donors"]) for c in comps), [3, 10])
        self.assertNotIn("9475", {d for c in comps for d in c["donors"]})
        self.assertEqual(sorted(len(c["donors"]) for c in COH[LUNG]["donor_slide_components"]), [4, 10])   # full deposit

    def test_cytassist_only_blocks_are_five(self):
        blocks = COH[BRCA]["conservative_blocks_cytassist_only"]
        self.assertEqual(len(blocks), 5)
        self.assertFalse(any(d.startswith("PC:") for b in blocks for d in b))
        self.assertEqual(len(COH[BRCA]["conservative_blocks_snrna_pooling"]), 6)
        self.assertEqual(sum(len(b) for b in blocks), COH[BRCA]["counts"]["breast_donors"])

    def test_no_test_section_is_held_out_from_both_molf_checkpoints(self):
        def ids(name):
            return ids_of(REF / f"data_Hest_Bench_hest_pathway_clean_split_{name}.csv")
        tot, both = 0, 0
        for a, b in ((0, 1), (1, 0)):
            te, tr, va = ids(f"{a}_test_split"), ids(f"{b}_train_split"), ids(f"{b}_val_split")
            tot += len(te)
            both += len(te - tr - va)
            self.assertEqual(len(te & tr) + len(te & va), len(te), f"split {a} test sections are all seen by checkpoint {b}")
        self.assertEqual((tot, both), (51, 0))
        self.assertEqual(PROV["overlap"]["molf_split_cross_contamination"]["total_held_out_from_both"], 0)
        self.assertEqual(PROV["overlap"]["molf_split_cross_contamination"]["total_test"], 51)

    def test_each_checkpoint_has_a_clean_own_holdout(self):
        for k in (0, 1):
            te, tr, va = (ids_of(REF / f"data_Hest_Bench_hest_pathway_clean_split_{k}_{x}_split.csv") for x in ("test", "train", "val"))
            self.assertEqual(te & tr, set())
            self.assertEqual(te & va, set())
            self.assertEqual(len(te), (23, 28)[k])

    def test_usage_terms_are_documented(self):
        t = COH[BRCA]["license"]["usage_terms"]
        for k in ("governing", "submitter", "controlled_access_twin", "our_use"):
            self.assertTrue(t[k])
        self.assertIn("EGAD00001016794", t["controlled_access_twin"])
        self.assertTrue("## 10. Data-use terms" in (HERE / "PROTOCOL.md").read_text(encoding="utf-8"))

    def test_m2_rule_is_frozen(self):
        txt = (HERE / "PROTOCOL.md").read_text(encoding="utf-8")
        self.assertTrue("standalone `M2/` section is the **primary**" in txt)
        self.assertTrue(any("M2 rule" in x for x in COH[LIVER]["caveats"]))

    def test_protocol_carries_every_p0_fix(self):
        txt = (HERE / "PROTOCOL.md").read_text(encoding="utf-8")
        for needle in ("physical_pitch_um / measured_pitch_px", "`100 / px`", "`8 / px`", "55 / spot_diameter_fullres", "A0 (constant predictor) is excluded",
                       "d_i = r_shuffle,i − 0.5 · r_correct,i", "Δ_id,res = r_res(P_g, Y_g) − E_π[r_res(P_π(g), Y_g)]", "48 µm square", "2,304 µm²",
                       "≥ 0.90",
                       "eroded interior", "joint", "origin at array index (0, 0)", "M6 crop → barcode mapping", "[0.70, 0.80)", "tie-breaker",
                       "metadata-only exception", "3 donors (slide 321) and 10 donors", "5 blocks for the CytAssist-only", "never the public-ridge",
                       "G-iv′ − G-iv", "leave_group_out_history", "calibration failure", "0 of the 51"):
            self.assertTrue(needle in txt, f"PROTOCOL.md lacks: {needle}")

    def test_no_skip_markers_in_mandatory_tests(self):
        bad = ["skip" + "Test", "Skip" + "Test", "unittest." + "skip", "skip" + "If", "skip" + "Unless", "expected" + "Failure"]
        for f in ("test_provenance.py", "test_p2_e2e.py"):
            txt = (HERE / f).read_text(encoding="utf-8")
            for b in bad:
                self.assertTrue(b not in txt, f"{f} contains a skip marker: {b}")


if __name__ == "__main__":
    suite = unittest.defaultTestLoader.loadTestsFromModule(sys.modules[__name__])
    res = unittest.TextTestRunner(verbosity=2).run(suite)
    sys.exit(0 if res.wasSuccessful() and not res.skipped and not getattr(res, "expected" + "Failures") else 1)
