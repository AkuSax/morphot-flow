import io
import json
import struct
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
from PIL import Image

from streams.vision.orion import reader as rd


def big_tiff_jpeg(img, tile=256, quality=92):
    """BigTIFF, JPEG tiles, one complete JPEG per tile (as in the Orion files)."""
    h, w, _ = img.shape; nx, ny = -(-w // tile), -(-h // tile)
    pad = np.zeros((ny * tile, nx * tile, 3), np.uint8); pad[:h, :w] = img
    blobs = []
    for j in range(ny):
        for i in range(nx):
            b = io.BytesIO(); Image.fromarray(pad[j * tile:(j + 1) * tile, i * tile:(i + 1) * tile]).save(b, "JPEG", quality=quality)
            blobs.append(b.getvalue())
    off, at = [], 16
    for b in blobs:
        off.append(at); at += len(b)
    body = b"".join(blobs); o_tab = at; c_tab = at + 8 * len(off); ifd = c_tab + 8 * len(off)
    tags = [(256, 4, 1, w), (257, 4, 1, h), (258, 3, 1, 8), (259, 3, 1, 7), (262, 3, 1, 2), (277, 3, 1, 3),
            (284, 3, 1, 1), (322, 4, 1, tile), (323, 4, 1, tile), (324, 16, len(off), o_tab), (325, 16, len(off), c_tab)]
    return (struct.pack("<2sHHHQ", b"II", 43, 8, 0, ifd) + body + struct.pack(f"<{len(off)}Q", *off)
            + struct.pack(f"<{len(blobs)}Q", *[len(b) for b in blobs]) + struct.pack("<Q", len(tags))
            + b"".join(struct.pack("<HHQQ", *t) for t in tags) + bytes(8))


def classic_tiff_rows(img):
    h, w, _ = img.shape; off = [8 + 3 * w * j for j in range(h)]; at = 8 + 3 * w * h
    tags = [(256, 3, 1, w), (257, 3, 1, h), (259, 3, 1, 1), (273, 4, h, at), (277, 3, 1, 3), (278, 3, 1, 1), (284, 3, 1, 1)]
    return (struct.pack("<2sHI", b"II", 42, at + 4 * h) + img.tobytes() + struct.pack(f"<{h}I", *off)
            + struct.pack("<H", len(tags)) + b"".join(struct.pack("<HHII", *t) for t in tags) + bytes(12))


class ReaderTest(unittest.TestCase):
    def setUp(self):
        r = np.random.default_rng(0)
        self.img = np.clip(np.repeat(np.repeat(r.integers(40, 220, (24, 30, 3), dtype=np.int16), 32, 0), 32, 1), 0, 255).astype(np.uint8)

    def run_case(self, data, boxes):
        tmp = tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup); d = tmp.name
        with mock.patch.object(rd, "http_reader", lambda u, expect_bytes=None: (lambda a, n: data[a:a + n])):
            got = rd.fetch("http://x", boxes, d, expect_bytes=len(data))
        return rd.Local(d), got, json.loads((Path(d) / "index.json").read_text())

    def test_jpeg_tiles_round_trip_and_partial(self):
        data = big_tiff_jpeg(self.img)
        box = (300, 200, 256)
        loc, got, meta = self.run_case(data, [box])
        a = loc.region(*box)
        self.assertEqual(a.shape, (256, 256, 3))
        self.assertLess(float(np.abs(a.astype(int) - self.img[200:456, 300:556].astype(int)).mean()), 4.0)
        self.assertLess(got, len(data) * 0.6)                   # only part of the file was fetched
        self.assertEqual(meta["compr"], 7)

    def test_uncompressed_rows(self):
        data = classic_tiff_rows(self.img)
        loc, got, _ = self.run_case(data, [(64, 32, 128)])
        self.assertTrue(np.array_equal(loc.region(64, 32, 128), self.img[32:160, 64:192]))
        self.assertLess(got, len(data))

    def test_unfetched_block_is_refused(self):
        data = big_tiff_jpeg(self.img)
        loc, _, _ = self.run_case(data, [(0, 0, 128)])
        with self.assertRaises(rd.TiffError):
            loc.region(700, 600, 128)

    def test_box_outside_image_is_refused(self):
        data = big_tiff_jpeg(self.img)
        with self.assertRaises(rd.TiffError):
            self.run_case(data, [(self.img.shape[1] - 10, 0, 256)])

    def test_ranges_merge_and_cover(self):
        data = big_tiff_jpeg(self.img); ix = rd.read_index(lambda a, n: data[a:a + n])
        blocks = rd.blocks_for(ix, [(300, 200, 256)])
        self.assertEqual(blocks, sorted(set(blocks)))
        for b in blocks:
            a, n = int(ix["offsets"][b]), int(ix["counts"][b])
            self.assertTrue(any(lo <= a and a + n <= hi for lo, hi in rd.plan_ranges(ix, blocks)))


if __name__ == "__main__":
    unittest.main()
