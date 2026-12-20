"""Offline tests for the blinded Swedish overlay set, using a synthetic JPEG and positions."""
import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from PIL import Image

from phase2.s05.sweden import overlays as ov

HALF = 120
DIAM = 30.0
NAMES = ["SYNTH-ALPHA-01", "SYNTH-BETA-02", "SYNTH-GAMMA-03"]


def make_section(root, ordinal, name, size=600, seed=0):
    """Smooth gradient JPEG plus an in-tissue grid of spot centres inside it."""
    yy, xx = np.mgrid[0:size, 0:size]
    rgb = np.stack([xx * 255 // size, yy * 255 // size, np.full_like(xx, 128)], axis=-1).astype(np.uint8)
    path = Path(root) / f"{ordinal:02}.jpg"
    Image.fromarray(rgb).save(path, quality=95)
    rng = np.random.default_rng(seed + ordinal)
    grid = np.arange(60, size - 60, 37.0)
    xy = np.array([[x, y] for x in grid for y in grid])
    xy = xy + rng.uniform(-3, 3, xy.shape)
    return dict(ordinal=ordinal, name=name, jpeg=path, xy=xy, diameter=DIAM, source=rgb)


def sections(root):
    return [make_section(root, i, n) for i, n in enumerate(NAMES)]


def strip_source(secs):
    return [{k: v for k, v in s.items() if k != "source"} for s in secs]


class OverlayTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.secs = sections(self.root)
        self.secs_in = strip_source(self.secs)

    def tearDown(self):
        self.tmp.cleanup()

    def build(self, name, seed=0):
        out = self.root / name
        summary = ov.build(self.secs_in, out, seed, half=HALF)
        return out, summary

    def test_codes_are_blinded(self):
        out, summary = self.build("a")
        pngs = sorted((out / "overlays").glob("*.png"))
        self.assertEqual(len(pngs), 3 * ov.GRID[0] * ov.GRID[1])
        self.assertEqual(summary["overlays"], len(pngs))
        csv_text = (out / "review.csv").read_text(encoding="utf-8")
        for name in NAMES:
            self.assertFalse(any(name in p.name for p in pngs))
            self.assertNotIn(name, csv_text)
        for p in pngs:
            self.assertRegex(p.stem, r"^[0-9a-f]{10}$")
        # The private key is the only file that names sections.
        self.assertTrue(all(n in (out / "overlay_key.json").read_text() for n in NAMES))
        self.assertEqual(csv_text.splitlines()[0], "code,usable(y/n),offset_note")

    def test_csv_rows_unmarked_and_match_pngs(self):
        out, _ = self.build("b")
        with (out / "review.csv").open(newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        codes = {r["code"] for r in rows}
        self.assertEqual(codes, {p.stem for p in (out / "overlays").glob("*.png")})
        self.assertTrue(all(r["usable(y/n)"] == "" and r["offset_note"] == "" for r in rows))

    def test_deterministic_for_seed(self):
        a, _ = self.build("d1", seed=7)
        b, _ = self.build("d2", seed=7)
        for rel in ["overlay_key.json", "review.csv"]:
            self.assertEqual((a / rel).read_bytes(), (b / rel).read_bytes())
        for p in sorted((a / "overlays").glob("*.png")):
            self.assertEqual(p.read_bytes(), (b / "overlays" / p.name).read_bytes())
        c, _ = self.build("d3", seed=8)
        self.assertNotEqual((a / "review.csv").read_bytes(), (c / "review.csv").read_bytes())

    def test_resume_skips_existing(self):
        out, _ = self.build("r")
        pngs = sorted((out / "overlays").glob("*.png"))
        pngs[0].write_bytes(b"sentinel")
        removed = pngs[1]
        removed.unlink()
        csv_before = (out / "review.csv").read_text(encoding="utf-8")
        summary = ov.build(self.secs_in, out, 0, half=HALF)
        self.assertEqual(pngs[0].read_bytes(), b"sentinel")
        self.assertTrue(removed.exists())
        self.assertEqual(summary["written"], 1)
        self.assertEqual(summary["kept"], len(pngs) - 1)
        self.assertEqual((out / "review.csv").read_text(encoding="utf-8"), csv_before)
        self.assertFalse(list((out / "overlays").glob("*.part")))

    def test_review_marks_survive_rerun(self):
        out, _ = self.build("m")
        text = (out / "review.csv").read_text(encoding="utf-8")
        first = text.splitlines()[1].split(",")[0]
        marked = text.replace(first + ",,", first + ",y,kept-by-test", 1)
        (out / "review.csv").write_text(marked, encoding="utf-8")
        ov.build(self.secs_in, out, 0, half=HALF)
        self.assertEqual((out / "review.csv").read_text(encoding="utf-8"), marked)

    def test_spot_pixels_land_at_expected_coordinates(self):
        img = Image.fromarray(self.secs[0]["source"])
        xy = np.array([[300.4, 250.6], [340.0, 260.0]])
        box = ov.crop_box(300.4, 250.6, img.width, img.height, HALF)
        crop = np.asarray(ov.render_crop(img, box, xy, DIAM)).copy()
        x0, y0 = box[0], box[1]
        colour = np.array(ov.COLOUR, dtype=np.uint8)
        for x, y in xy:
            lx, ly = int(round(x - x0)), int(round(y - y0))
            self.assertTrue(np.array_equal(crop[ly, lx], colour), (x, y))
            r = int(round(DIAM / 2))
            ring = [crop[ly + dy, lx + dx] for dx in (-r, r) for dy in (-1, 0, 1)
                    if 0 <= ly + dy < crop.shape[0] and 0 <= lx + dx < crop.shape[1]]
            self.assertTrue(any(np.array_equal(p, colour) for p in ring))
        # A point well away from every spot keeps the source pixel (crop offset is right).
        far_y, far_x = 5, 5
        src = self.secs[0]["source"][y0 + far_y, x0 + far_x].astype(int)
        self.assertLess(np.abs(crop[far_y, far_x].astype(int) - src).max(), 6)

    def test_built_pngs_carry_spots_at_key_boxes(self):
        out, _ = self.build("p")
        key = json.loads((out / "overlay_key.json").read_text())
        colour = np.array(ov.COLOUR, dtype=np.uint8)
        by_name = {s["name"]: s for s in self.secs}
        for code, e in key["entries"].items():
            crop = np.asarray(Image.open(out / "overlays" / f"{code}.png").convert("RGB"))
            self.assertEqual(crop.shape[:2], (2 * HALF, 2 * HALF))
            x0, y0 = e["box"][0], e["box"][1]
            spots = by_name[e["section"]]["xy"]
            inside = spots[(spots[:, 0] >= x0) & (spots[:, 0] < x0 + 2 * HALF) &
                           (spots[:, 1] >= y0) & (spots[:, 1] < y0 + 2 * HALF)]
            self.assertGreater(len(inside), 5)
            for x, y in inside:
                self.assertTrue(np.array_equal(crop[int(round(y - y0)), int(round(x - x0))], colour))

    def test_landmarks_spread_over_grid(self):
        xy = self.secs[0]["xy"]
        picks = ov.choose_landmarks(xy, 0, 0)
        self.assertEqual(len(set(picks)), ov.GRID[0] * ov.GRID[1])
        self.assertEqual(picks, ov.choose_landmarks(xy, 0, 0))
        lo, span = xy.min(axis=0), xy.max(axis=0) - xy.min(axis=0)
        cells = set()
        for i in picks:
            cx = min(int((xy[i, 0] - lo[0]) / span[0] * ov.GRID[0]), ov.GRID[0] - 1)
            cy = min(int((xy[i, 1] - lo[1]) / span[1] * ov.GRID[1]), ov.GRID[1] - 1)
            cells.add((cx, cy))
        self.assertEqual(len(cells), ov.GRID[0] * ov.GRID[1])

    def test_parse_positions_with_and_without_header(self):
        text = "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\nA,1,0,0,10,20\nB,0,0,1,30,40\n"
        xy, flag = ov.parse_positions(text)
        self.assertEqual(xy.tolist(), [[20.0, 10.0], [40.0, 30.0]])
        self.assertEqual(flag.tolist(), [True, False])
        xy2, _ = ov.parse_positions("A,1,0,0,10,20\n")
        self.assertEqual(xy2.tolist(), [[20.0, 10.0]])


if __name__ == "__main__":
    unittest.main()
