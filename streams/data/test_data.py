"""Tests for the data stream. Run from the repository root: python -B -m unittest streams.data.test_data -v"""
import csv
import hashlib
import json
import unittest
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.sparse import load_npz

from tools.project import PLAN, ROOT, path_for

OUT = ROOT / "results" / "data"
LOCAL = ROOT / "local" / "data"


def read(name):
    with (OUT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


class CohortTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cohort = read("cohort.csv")
        cls.excl = read("exclusion_log.csv")
        cls.ess = read("ess_by_organ.csv")
        cls.source = read("source_map.csv")

    def test_one_row_per_candidate(self):
        from tools.project import rows
        cand = {r["id"] for r in rows()}
        ids = [r["slide_id"] for r in self.cohort]
        self.assertEqual(len(ids), 177)
        self.assertEqual(len(set(ids)), 177)
        self.assertEqual(set(ids), cand)
        self.assertEqual(Counter(r["organ"] for r in self.cohort), {"Bowel": 73, "Kidney": 62, "Brain": 42})

    def test_contract_fields_and_values(self):
        for r in self.cohort:
            self.assertIn(r["eligible"], {"0", "1"})
            self.assertEqual(r["role"], "development" if r["organ"] == "Bowel" else "replication")
            self.assertIn(r["identity_status"], {"source_patient_label", "unknown"})
            self.assertTrue(int(r["n_spots"]) > 0)

    def test_donors_namespaced_and_within_study(self):
        for r in self.cohort:
            if r["donor_id"]:
                self.assertTrue(r["donor_id"].startswith(r["study_id"] + ":"), r["slide_id"])
                self.assertEqual(r["identity_status"], "source_patient_label")
            else:
                self.assertEqual(r["identity_status"], "unknown")

    def test_study_does_not_straddle_organs(self):
        organ_of = defaultdict(set)
        for r in self.cohort:
            organ_of[r["study_id"]].add(r["organ"])
        self.assertTrue(all(len(v) == 1 for v in organ_of.values()))

    def test_known_exclusions(self):
        elig = {r["slide_id"]: r["eligible"] for r in self.cohort}
        for s in ["NCBI538", "NCBI539", "NCBI540", "MEND48", "MEND49", "MEND54", "NCBI599",
                  "TENX28", "TENX30", "TENX56", "TENX27"]:
            self.assertEqual(elig[s], "0", s)
        self.assertEqual(elig["TENX29"], "1")
        self.assertEqual(elig["MEND33"], "1")
        self.assertEqual(elig["MEND36"], "1")
        self.assertEqual(sum(int(v) for v in elig.values()), 166)

    def test_mend33_36_linked_and_one_donor(self):
        by = {r["slide_id"]: r for r in self.cohort}
        self.assertEqual(by["MEND33"]["study_id"], by["MEND36"]["study_id"])
        self.assertEqual(by["MEND33"]["donor_id"], by["MEND36"]["donor_id"])
        self.assertTrue(by["MEND33"]["donor_id"])

    def test_no_duplicate_slide_across_exclusion_actions_without_reason(self):
        for r in self.excl:
            if r["action"] == "excluded":
                self.assertTrue(r["detail"])

    def test_ess_monotone_and_minimum_groups(self):
        for organ in PLAN["organs"]:
            stages = [r for r in self.ess if r["organ"] == organ]
            a, b, c, d = (int(stages[i]["slides"]) for i in range(4))
            self.assertTrue(a >= b >= c >= d)
            self.assertEqual(stages[3]["stage"].split("_")[0], "D")
        bowel_d = [r for r in self.ess if r["organ"] == "Bowel" and r["stage"].startswith("D_")][0]
        self.assertGreaterEqual(int(bowel_d["studies"]), 3)
        kid_d = [r for r in self.ess if r["organ"] == "Kidney" and r["stage"].startswith("D_")][0]
        self.assertGreaterEqual(int(kid_d["studies_with_ge2_slides"]), 3)

    def test_source_map_has_provenance(self):
        for r in self.source:
            self.assertTrue(r["study_basis"])
            self.assertTrue(r["publication_or_source"])


class AdapterTests(unittest.TestCase):
    def test_outputs_contract_layout(self):
        from tools.project import verify_cache
        verify_cache()
        for sid in PLAN["pilot"] + [PLAN["extra"]]:
            folder = LOCAL / sid
            meta = json.loads((folder / "metadata.json").read_text(encoding="utf-8"))
            for name, expected in meta["output_sha256"].items():
                digest = hashlib.sha256((folder / name).read_bytes()).hexdigest()
                self.assertEqual(digest, expected, f"{sid}/{name}")
            ids = np.load(folder / "spot_ids.npy", allow_pickle=False)
            xy = np.load(folder / "xy_um.npy", allow_pickle=False)
            genes = np.load(folder / "genes.npy", allow_pickle=False)
            X = np.load(folder / "cells.npy", allow_pickle=False)
            C = load_npz(folder / "counts.npz")
            self.assertEqual(len(set(ids.tolist())), len(ids), sid)
            self.assertEqual(len(set(genes.tolist())), len(genes), sid)
            self.assertEqual(xy.shape, (len(ids), 2))
            self.assertEqual(C.shape, (len(ids), len(genes)))
            self.assertEqual(X.shape, (len(ids), 28))
            self.assertTrue(np.isfinite(xy).all() and np.isfinite(X).all())
            self.assertEqual(meta["n_spots"], len(ids))

    def test_xy_um_is_pixels_times_scale(self):
        import h5py
        import pandas as pd
        sid = "ZEN38"
        man = pd.read_csv(path_for("MORPH_HEST") / "HEST_v1_3_0.csv").set_index("id")
        px = float(man.at[sid, "pixel_size_um_estimated"])
        folder = LOCAL / sid
        ids = np.load(folder / "spot_ids.npy", allow_pickle=False)
        xy = np.load(folder / "xy_um.npy", allow_pickle=False)
        with h5py.File(path_for("MORPH_HEST") / "gatekeeper_option_a" / "st" / f"{sid}.h5ad") as h:
            obs = [x.decode() if isinstance(x, bytes) else str(x) for x in h["obs"]["_index"][:]]
            pos = {b: i for i, b in enumerate(obs)}
            spatial = h["obsm"]["spatial"][:]
        rows_ = np.array([pos[b] for b in ids])
        np.testing.assert_allclose(xy, spatial[rows_] * px, rtol=0, atol=1e-6)

    def test_counts_match_source_and_derived(self):
        import h5py
        from scipy.sparse import csr_matrix
        import pandas as pd
        sid = "MISC52"
        folder = LOCAL / sid
        ids = np.load(folder / "spot_ids.npy", allow_pickle=False)
        genes = np.load(folder / "genes.npy", allow_pickle=False)
        C = load_npz(folder / "counts.npz")
        cache = path_for("MORPH_HEST") / "gatekeeper_option_a"
        with h5py.File(cache / "patches" / f"{sid}.h5") as h:
            bars = [b[0].decode() for b in h["barcode"][:]]
        self.assertEqual(bars, ids.tolist())
        with h5py.File(cache / "st" / f"{sid}.h5ad") as h:
            obs = [x.decode() if isinstance(x, bytes) else str(x) for x in h["obs"]["_index"][:]]
            var = [x.decode() if isinstance(x, bytes) else str(x) for x in h["var"]["_index"][:]]
            g = h["X"]
            A = csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g.attrs["shape"]))
        r = [obs.index(b) for b in ids]
        c = [var.index(x) for x in genes]
        exact = A[r][:, c].toarray()
        np.testing.assert_array_equal(C.toarray(), exact)
        derived = np.load(path_for("MORPH_DERIVED") / f"{sid}.npz")
        np.testing.assert_allclose(exact.sum(1), derived["count"], atol=0.5)

    def test_cell_descriptors_reproduce_pilot_arrays(self):
        from streams.data.cellsdesc import descriptors
        import pandas as pd
        man = pd.read_csv(path_for("MORPH_HEST") / "HEST_v1_3_0.csv").set_index("id")
        for sid in ["ZEN38", "MISC52"]:
            derived = np.load(path_for("MORPH_DERIVED") / f"{sid}.npz")
            px = float(man.at[sid, "pixel_size_um_estimated"])
            X = descriptors(path_for("MORPH_HEST") / "gatekeeper_option_a" / "cellvit_seg" / f"{sid}_cellvit_seg.parquet",
                            derived["xy"], px)
            np.testing.assert_allclose(X, derived["X"], rtol=0, atol=1e-5, err_msg=sid)


class ProvenanceTests(unittest.TestCase):
    def test_hest_listing_and_citations_present(self):
        rows_ = read("hest_file_sizes.csv")
        self.assertTrue(any(r["folder"] == "st" for r in rows_))
        cites = read("citations.csv")
        self.assertGreaterEqual(len([c for c in cites if c["hits"] not in ("", "0")]), 9)


if __name__ == "__main__":
    unittest.main()
