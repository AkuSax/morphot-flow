"""Synthetic tests for the single-sample reconstruction script. No network, tiny fixtures."""
import gzip
import io
import json
from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np

from phase2.feasibility.reconstruction import single_sample as ss


def tiff_bytes(rgb, endian=">", strips=1):
    """Minimal uncompressed chunky RGB TIFF with the IFD at offset 8, image after it."""
    h, w, _ = rgb.shape
    entries = 11
    ifd_size = 2 + 12 * entries + 4
    bits_off = 8 + ifd_size
    res_off = bits_off + 6
    data_off = res_off + 16
    rows = -(-h // strips)
    offs = [data_off + i * rows * w * 3 for i in range(strips)]
    cnts = [min(rows, h - i * rows) * w * 3 for i in range(strips)]
    if strips > 1:
        offs_off = data_off
        data_off += 8 * strips
        offs = [data_off + i * rows * w * 3 for i in range(strips)]
    tags = [(256, 4, 1, struct.pack(endian + "I", w)), (257, 4, 1, struct.pack(endian + "I", h)),
            (258, 3, 3, struct.pack(endian + "I", bits_off)), (259, 3, 1, struct.pack(endian + "HH", 1, 0)),
            (262, 3, 1, struct.pack(endian + "HH", 2, 0)),
            (273, 4, strips, struct.pack(endian + "I", offs[0] if strips == 1 else offs_off)),
            (277, 3, 1, struct.pack(endian + "HH", 3, 0)), (278, 4, 1, struct.pack(endian + "I", rows)),
            (279, 4, strips, struct.pack(endian + "I", cnts[0] if strips == 1 else offs_off + 4 * strips)),
            (282, 5, 1, struct.pack(endian + "I", res_off)), (283, 5, 1, struct.pack(endian + "I", res_off + 8))]
    out = (b"MM" if endian == ">" else b"II") + struct.pack(endian + "HI", 42, 8)
    out += struct.pack(endian + "H", entries)
    for tag, typ, count, val in tags:
        out += struct.pack(endian + "HHI", tag, typ, count) + val
    out += struct.pack(endian + "I", 0)
    out += struct.pack(endian + "HHH", 8, 8, 8) + struct.pack(endian + "IIII", 4705882, 1000000, 4705882, 1000000)
    if strips > 1:
        out += struct.pack(endian + "I" * strips, *offs) + struct.pack(endian + "I" * strips, *cnts)
    assert len(out) == data_off
    return out + rgb.astype(np.uint8).tobytes()


class TiffTests(unittest.TestCase):
    def test_parse_and_stream_both_byte_orders(self):
        rng = np.random.default_rng(0)
        img = rng.integers(0, 256, (37, 23, 3), dtype=np.uint8)
        for endian in (">", "<"):
            for strips in (1, 4):
                buf = tiff_bytes(img, endian, strips)
                hdr = ss.parse_tiff_header(buf[:4096])
                self.assertEqual((hdr["width"], hdr["height"]), (23, 37))
                self.assertAlmostEqual(1 / hdr["x_resolution"], 0.2125, places=6)
                bands = list(ss.iter_bands(io.BytesIO(buf), hdr, 8))
                self.assertEqual([b[0] for b in bands], [0, 8, 16, 24, 32])
                np.testing.assert_array_equal(np.concatenate([b[1] for b in bands]), img)

    def test_rejects_unsupported_and_truncated(self):
        img = np.zeros((4, 4, 3), np.uint8)
        buf = bytearray(tiff_bytes(img))
        with self.assertRaises(ValueError):
            ss.parse_tiff_header(b"GIF89a..")
        bad = bytearray(buf)
        i = bad.index(struct.pack(">HHI", 259, 3, 1))
        bad[i + 8:i + 10] = struct.pack(">H", 5)  # LZW
        with self.assertRaises(ValueError):
            ss.parse_tiff_header(bytes(bad))
        hdr = ss.parse_tiff_header(bytes(buf))
        with self.assertRaises(ValueError):
            list(ss.iter_bands(io.BytesIO(bytes(buf[:-5])), hdr, 2))


class ImageMathTests(unittest.TestCase):
    def test_haematoxylin_orders_stains_and_mask_skips_padding(self):
        px = np.array([[[255, 255, 255], [60, 40, 140], [230, 120, 180], [0, 0, 0]]], np.uint8)
        hem = ss.haematoxylin(px)[0]
        self.assertLess(abs(hem[0]), 0.05)            # white glass
        self.assertGreater(hem[1], hem[2])            # purple nucleus > pink stroma
        np.testing.assert_array_equal(ss.tissue_mask(px)[0], [False, True, True, False])

    def test_bins_and_tiles(self):
        np.testing.assert_array_equal(ss.bin_index(6, 1.0, 2.0), [0, 0, 1, 1, 2, 2])
        t = ss.full_tiles(10, 7, 3)
        self.assertEqual(t.tolist(), [[0, 0], [3, 0], [6, 0], [0, 3], [3, 3], [6, 3]])
        with self.assertRaises(ValueError):
            ss.full_tiles(2, 9, 3)

    def test_accumulator_matches_direct_computation(self):
        rng = np.random.default_rng(1)
        img = rng.integers(0, 256, (10, 9, 3), dtype=np.uint8)
        img[:3] = 0  # padding rows
        acc = ss.ImageAccumulator(9, 10, 1.0, 2.0, 4)
        for r0 in range(0, 10, 4):
            acc.add(r0, img[r0:r0 + 4])
        frac, feats = acc.tile_table()
        self.assertEqual(len(frac), 4)
        tile = img[4:8, 4:8].reshape(-1, 3).astype(float)
        np.testing.assert_allclose(feats[3], np.r_[tile.mean(0), tile.std(0)], atol=1e-9)
        self.assertAlmostEqual(frac[3], ss.tissue_mask(img[4:8, 4:8]).mean())
        hmap, valid = acc.h_mean()
        self.assertEqual(hmap.shape, (5, 5))
        self.assertFalse(valid[0].any())             # rows 0-1 are all padding
        hem = ss.haematoxylin(img[4:6, 2:4]).astype(float)
        self.assertAlmostEqual(hmap[2, 1], hem.mean(), places=5)
        self.assertEqual(acc.pad_px, 27)
        with self.assertRaises(ValueError):
            ss.ImageAccumulator(9, 10, 1.0, 2.0, 4).add(4, img[4:8])


class RegistrationTests(unittest.TestCase):
    def test_shift_correlation_recovers_known_offset(self):
        rng = np.random.default_rng(2)
        n, bin_um = 4000, 4.0
        true = np.array([6.0, -4.0])  # image content sits at point + true
        img_xy = rng.uniform(20, 180, (n, 2))
        hmap = np.zeros((50, 50))
        np.add.at(hmap, (np.floor(img_xy[:, 1] / bin_um).astype(int),
                         np.floor(img_xy[:, 0] / bin_um).astype(int)), 1.0)
        pts = img_xy - true
        shifts = ss.shift_grid(10, 2)
        corr = ss.shift_correlation(hmap, pts[:, 0], pts[:, 1], bin_um, shifts)
        dx, dy, r = ss.peak(corr, shifts)
        self.assertEqual((dx, dy), (6.0, -4.0))
        self.assertGreater(r, 0.9)
        valid = np.ones_like(hmap, bool)
        valid[:, :10] = False
        corr2 = ss.shift_correlation(hmap, pts[:, 0], pts[:, 1], bin_um, shifts, valid)
        self.assertEqual(ss.peak(corr2, shifts)[:2], (6.0, -4.0))
        with self.assertRaises(ValueError):
            ss.shift_correlation(hmap, pts[:, 0], pts[:, 1], bin_um, shifts, valid[:3])

    def test_parabolic_offset(self):
        f = lambda x: 1 - (x - 0.6) ** 2
        self.assertAlmostEqual(ss.parabolic_offset(f(-2), f(0), f(2), 2.0), 0.6)
        self.assertIsNone(ss.parabolic_offset(0, 0, 0, 2.0))

    def test_landmarks_and_nucleus_centroid(self):
        x = np.r_[np.full(25, 50.0), np.full(25, 52.0), np.full(25, 150.0), 10.0]
        y = np.r_[np.full(25, 50.0), np.full(25, 50.0), np.full(25, 150.0), 10.0]
        cell = np.array(["a"] * 25 + ["b"] * 25 + ["c"] * 25 + [None], object)
        nuc = np.ones(76, bool)
        pts = ss.landmark_candidates(x, y, cell, nuc, 20, 15.0, (300.0, 300.0), 20.0, 10)
        np.testing.assert_allclose(pts, [[150.0, 150.0]])  # a and b are too close
        crop = np.full((41, 41, 3), 240, np.uint8)
        rr, cc = np.mgrid[:41, :41]
        crop[(cc - 24) ** 2 + (rr - 18) ** 2 <= 16] = (60, 40, 140)
        cen = ss.nucleus_centroid(crop, (20, 20), 8)
        np.testing.assert_allclose(cen, (24, 18), atol=1e-6)
        self.assertIsNone(ss.nucleus_centroid(crop, (5, 35), 3))


class FileTests(unittest.TestCase):
    def test_sha256sums_and_controls(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "a.bin"
            p.write_bytes(b"abc")
            (Path(d) / "SUMS").write_text(f"{ss.sha256_file(p)} *a.bin\n", encoding="utf-8")
            self.assertEqual(ss.read_sha256sums(Path(d) / "SUMS")["a.bin"], ss.sha256_file(p))
        self.assertTrue(ss.is_control("NegControlProbe_X"))
        self.assertTrue(ss.is_control("UnassignedCodeword_1"))
        self.assertFalse(ss.is_control("ACTA2"))

    def test_end_to_end_and_reproducibility(self):
        rng = np.random.default_rng(3)
        genes = [f"G{i:03d}" for i in range(343)]
        h = w = 300
        img = np.full((h, w, 3), 245, np.uint8)
        img[:40] = 0                                          # warp padding
        img[40:300, 0:256] = (200, 150, 190)                  # tissue in tile (0, 0)
        cx, cy = rng.uniform(5, 50, 120), rng.uniform(15, 60, 120)
        rr, cc = np.mgrid[:h, :w]
        for x0, y0 in zip(cx, cy):                            # nuclei at transcript sites
            r0, c0 = int(y0 / 0.2125), int(x0 / 0.2125)
            img[max(r0 - 6, 40):r0 + 7, max(c0 - 6, 0):c0 + 7] = (70, 50, 150)
        rows, k = [], 0
        for i, (x0, y0) in enumerate(zip(cx, cy)):
            for _ in range(25):
                g = genes[k % 343]
                k += 1
                rows.append((k, f"c{i}", 1, g, x0 + rng.normal(0, 0.3), y0 + rng.normal(0, 0.3), 30.0))
        for g in genes:
            k += 1
            rows.append((k, "UNASSIGNED", 0, g, rng.uniform(0, 63), rng.uniform(0, 63), 30.0))
        rows += [(k + 1, "UNASSIGNED", 0, "NegControlProbe_1", 5.0, 5.0, 30.0),
                 (k + 2, "UNASSIGNED", 0, "G000", 5.0, 5.0, 10.0)]
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            tx = d / "t.csv.gz"
            with gzip.open(tx, "wt", encoding="utf-8") as f:
                f.write("transcript_id,cell_id,overlaps_nucleus,feature_name,x_location,y_location,qv\n")
                for r in rows:
                    f.write(",".join(str(v) for v in r) + "\n")
            he = d / "he.tiff.gz"
            with gzip.open(he, "wb") as f:
                f.write(tiff_bytes(img))
            (d / "SUMS").write_text("".join(f"{ss.sha256_file(p)} *{p.name}\n" for p in (tx, he)),
                                    encoding="utf-8")
            (d / "panel.json").write_text(json.dumps(genes), encoding="utf-8")
            (d / "donors.json").write_text(json.dumps({"SYN1": "DONOR_A"}), encoding="utf-8")
            args = [str(tx), str(he), str(d / "SUMS"), str(d / "panel.json"), str(d / "donors.json"), "SYN1"]
            r1 = ss.run(*args, d / "o1")
            ss.run(*args, d / "o2")
            crit = r1["criteria"]
            self.assertTrue(all(v["passed"] for v in crit.values()), crit)
            self.assertEqual(r1["steps"]["transcripts"]["n_kept"], len(rows) - 2)
            self.assertEqual(r1["steps"]["tiles"]["n_kept"], 1)
            self.assertEqual(crit["counts"]["patch_sum"] + crit["counts"]["unassigned"], len(rows) - 2)
            self.assertEqual((crit["registration_peak"]["dx_um"], crit["registration_peak"]["dy_um"]), (0.0, 0.0))
            self.assertTrue(ss.compare(d / "o1", d / "o2")["passed"])
            (d / "SUMS").write_text("0" * 64 + " *t.csv.gz\n", encoding="utf-8")
            with self.assertRaises(SystemExit):
                ss.run(*args, d / "o3")


if __name__ == "__main__":
    unittest.main()
