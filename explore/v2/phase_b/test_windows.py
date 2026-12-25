import hashlib
import io
import itertools
import json
import tarfile
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from explore.v2.a2_physical_roi import selector as a2
from explore.v2.phase_b import windows as w


def tiles(width=4300, height=1700):
    tile_um = np.stack(np.meshgrid(np.arange(0, width, 56), np.arange(0, height, 56)), -1).reshape(-1, 2)
    tile_z = np.random.default_rng(21).normal(size=(len(tile_um), 6))
    return tile_um, tile_z


class WindowsTest(unittest.TestCase):
    def test_fixed_design_and_shared_target(self):
        tile_um, tile_z = tiles()
        plan = w.select_windows("NE08", tile_um, tile_z, len(tile_um))
        self.assertEqual(plan, w.select_windows("NE08", tile_um, tile_z, len(tile_um)))
        self.assertEqual(plan["axis"], 0)
        self.assertEqual(plan["cut_um"], np.median(tile_um[:, 0]))

        for half, direction in enumerate(plan["directions"]):
            with self.subTest(half=half):
                self.assertNotIn("blocker", direction)
                target = np.flatnonzero((tile_um[:, 0] - plan["cut_um"]) * (1 - 2 * half) > 100)
                self.assertEqual(direction["target_tile_rows"], target.tolist())
                mask = target.astype("<i8").tobytes() + tile_um[target].astype("<f8").tobytes()
                self.assertEqual(direction["target_mask_sha256"], hashlib.sha256(mask).hexdigest())
                self.assertAlmostEqual(direction["scale"], 0.1 / np.trace(np.cov(tile_z[target], rowvar=False, ddof=0)))
                self.assertGreater(direction["candidates_found"], 100)
                lo = np.asarray(direction["candidate_lo_um"])
                self.assertEqual(lo.shape, (100, 2))
                bounds = np.asarray(direction["acquisition_box_um"])
                self.assertTrue((lo >= bounds[0]).all())
                self.assertTrue((lo + 300 <= bounds[1]).all())
                self.assertEqual(bounds[1 - half, 0], plan["cut_um"] + (half - 0.5) * 200)
                self.assertTrue((np.asarray(direction["candidate_tissue"]) >= 0.5).all())
                self.assertEqual(len(direction["random"]), 20)
                self.assertEqual(len({tuple(seed) for seed in direction["random_seeds"]}), 20)
                self.assertGreater(len({tuple(sorted(draw)) for draw in direction["random"]}), 1)
                for design in [direction["vopt"], *direction["random"]]:
                    self.assertEqual(len(design), 4)
                    for i, j in itertools.combinations(design, 2):
                        self.assertTrue((np.abs(lo[i] - lo[j]) >= 300).any())

    def test_vopt_choices_against_direct_covariance(self):
        tile_um, tile_z = tiles(2420, 980)
        plan = w.select_windows("NE08", tile_um, tile_z, len(tile_um))
        for direction in plan["directions"]:
            corners = np.asarray(direction["candidate_lo_um"])
            members = [np.flatnonzero(((tile_um >= lo) & (tile_um < lo + 300)).all(axis=1)) for lo in corners]
            pool = a2.Pool(corners, 300, members, np.asarray(direction["candidate_tissue"]))
            cov = np.cov(tile_z[direction["target_tile_rows"]], rowvar=False, ddof=0)
            chosen = []
            for pick in direction["vopt"]:
                options = a2.allowed(pool, chosen, 4)
                errors = []
                for candidate in options:
                    rows = np.concatenate([members[j] for j in [*chosen, candidate]])
                    z = tile_z[rows] - tile_z[rows].mean(axis=0)
                    posterior = np.linalg.inv(np.eye(z.shape[1]) / direction["scale"] + 2.5 * (z.T @ z))
                    errors.append(np.trace(cov @ posterior))
                self.assertEqual(pick, options[np.argmin(errors)])
                chosen.append(pick)

    def test_tile_coverage_and_geometry_blockers(self):
        tile_um, tile_z = tiles(700, 700)
        with self.assertRaisesRegex(ValueError, "Full tissue tile coverage"):
            w.select_windows("NE08", tile_um, tile_z, len(tile_um) + 1)
        with self.assertRaisesRegex(ValueError, "one finite feature row"):
            w.select_windows("NE08", tile_um, tile_z[:-1], len(tile_um))
        with self.assertRaisesRegex(ValueError, "Duplicate tissue tile centres"):
            w.select_windows("NE08", tile_um[[1, *range(1, len(tile_um))]], tile_z, len(tile_um))
        plan = w.select_windows("NE08", tile_um, tile_z, len(tile_um))
        self.assertTrue(all("Candidate pool" in d["blocker"] for d in plan["directions"]))
        tile_um, tile_z = tiles(2420, 980)
        plan = w.select_windows("NE08", tile_um, np.ones_like(tile_z), len(tile_um))
        self.assertTrue(all("no feature variation" in d["blocker"] for d in plan["directions"]))
        self.assertTrue(all("random" not in d for d in plan["directions"]))

    def test_cell_boundary_and_window_order(self):
        direction = dict(candidate_lo_um=[[0, 0], [300, 0]], vopt=[1, 0], random=[[0, 1]])
        plan = dict(axis=0, cut_um=700, directions=[direction])
        cell_um = np.array([[0, 0], [299, 299], [300, 0], [600, 0], [800, 0], [801, 0]])
        rows = w.cell_rows(plan, 0, cell_um)
        self.assertEqual(rows["target"].tolist(), [5])
        self.assertEqual([row.tolist() for row in rows["vopt"]], [[2], [0, 1]])
        self.assertEqual([row.tolist() for row in rows["random"][0]], [[0, 1], [2]])


def _add_array(archive, name, data, **fields):
    buffer = io.BytesIO()
    if fields:
        np.savez(buffer, **fields)
    else:
        np.save(buffer, data)
    member = tarfile.TarInfo(name)
    member.size = buffer.tell()
    buffer.seek(0)
    archive.addfile(member, buffer)


class PreflightTest(unittest.TestCase):
    def setUp(self):
        temp = self.enterContext(tempfile.TemporaryDirectory())
        self.root = Path(temp)
        self.enterContext(patch.object(w, "FEATURE_DIM", 6))
        self.local = self.root / "local/explore"
        self.archive = self.local / "runs23dec/last_runs.tar"
        self.archive.parent.mkdir(parents=True)
        self.cells = self.local / "new/x"
        self.cells.mkdir(parents=True)
        frozen = self.local / "new/features/uni2h_56"
        frozen.mkdir(parents=True)
        manifest = self.root / "explore/v2/a1_data_audit/manifest.json"
        manifest.parent.mkdir(parents=True)
        self.tile_um, self.tile_z = tiles(2420, 980)
        self.stored = len(self.tile_um)
        rows = []
        for section_id, organ, eligible in [("NE08", "Skin", self.stored), ("NG01", "Head and neck", self.stored + 501)]:
            study = f"Historical {organ}"
            rows.append(dict(id=section_id, organ=organ, study=study, sets="external (gate keep)",
                             tiles_in_last_runs=True, px_um_per_px=0.25))
            info = dict(id=section_id, organ=organ, study=study, px=0.25, inside=eligible,
                        n_cells=eligible + 10, sampled=self.stored, genes=3)
            (self.cells / f"{section_id}.json").write_text(json.dumps(info), encoding="utf-8")
            np.savez(self.cells / f"{section_id}.cells.npz", um=self.tile_um)
            np.savez(self.cells / f"{section_id}.counts.npz", shape=[self.stored, 3], data=[1, 2])
            np.save(frozen / f"{section_id}.npy", self.tile_z)
        manifest.write_text(json.dumps(dict(retained_sections=rows)), encoding="utf-8")

    def write_archive(self, *, missing_tiles=0):
        with tarfile.open(self.archive, "w") as archive:
            for section_id in w.DEFAULT_SECTIONS:
                tile_um = self.tile_um if section_id == "NE08" else self.tile_um[missing_tiles:]
                _add_array(archive, f"data/tiles/{section_id}.npz", None, um=tile_um, tissue=self.stored)
                _add_array(archive, f"data/tilef/{section_id}.npy", self.tile_z[:len(tile_um)])
                _add_array(archive, f"data/gpu/lora/{section_id}.npy", self.tile_z)

    def test_full_tiles_with_thinned_cells_and_changed_rna(self):
        self.write_archive()
        report = w.preflight(root=self.root)
        skin, head_neck = report["sections"]
        self.assertFalse(report["complete"])
        self.assertTrue(skin["complete"])
        self.assertEqual(skin["cell_cache"]["eligible"], self.stored)
        self.assertTrue(head_neck["placement_ready"])
        self.assertFalse(head_neck["complete"])
        self.assertIn("Full eligible cell coverage", head_neck["blockers"][0])
        self.assertEqual(report["area_mm2"], 0.36)
        self.assertEqual(len(head_neck["cell_cache"]["yields"]), 2)

        np.savez(self.cells / "NE08.counts.npz", shape=[self.stored, 3], data=[99, 98, 97])
        rerun = w.preflight(root=self.root)
        for before, after in zip(report["sections"], rerun["sections"]):
            self.assertEqual(before["plan"], after["plan"])
            self.assertEqual(before["cell_cache"], after["cell_cache"])

    def test_missing_and_partial_tile_cache(self):
        missing = w.preflight(root=self.root)
        self.assertFalse(missing["complete"])
        self.assertTrue(all(not s["placement_ready"] for s in missing["sections"]))
        self.assertTrue(all("archive unavailable" in s["blockers"][0] for s in missing["sections"]))
        self.write_archive(missing_tiles=3)
        partial = w.preflight(root=self.root)["sections"][1]
        self.assertEqual(partial["tile_coverage"]["stored"], self.stored - 3)
        self.assertIn("Full tissue tile coverage", partial["blockers"][0])
        self.assertNotIn("plan", partial)

    def test_empty_cell_windows_keep_the_placements(self):
        self.write_archive()
        np.savez(self.cells / "NE08.cells.npz", um=self.tile_um + [10_000, 0])
        section = w.preflight(root=self.root)["sections"][0]
        self.assertTrue(section["placement_ready"])
        self.assertFalse(section["complete"])
        self.assertTrue(all("empty window" in blocker for blocker in section["blockers"]))
        self.assertTrue(all(len(d["random"]) == 20 for d in section["plan"]["directions"]))

    def test_pair_validation_precedes_opening_archive(self):
        with patch.object(w.tarfile, "open", side_effect=AssertionError("opened archive")):
            with self.assertRaisesRegex(ValueError, "retained historical"):
                w.preflight(("NE08", "NA01"), root=self.root)
            with self.assertRaisesRegex(ValueError, "different studies and organs"):
                w.preflight(("NE08", "NE08"), root=self.root)


if __name__ == "__main__":
    unittest.main()
