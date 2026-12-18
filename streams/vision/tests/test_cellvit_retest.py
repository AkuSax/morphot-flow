import json
import struct
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

from streams.vision.cellvit import retest as rt, step0 as s0


def fake_tiff(img, tile=None):
    """Uncompressed RGB: big TIFF with tiles, or classic TIFF with one row per strip."""
    h, w, _ = img.shape
    if tile:
        nx, ny = -(-w // tile), -(-h // tile); pad = np.zeros((ny * tile, nx * tile, 3), np.uint8); pad[:h, :w] = img
        blocks = [pad[j * tile:(j + 1) * tile, i * tile:(i + 1) * tile].tobytes() for j in range(ny) for i in range(nx)]
        off = [16 + k * len(blocks[0]) for k in range(len(blocks))]; body = b"".join(blocks); at = 16 + len(body)
        tags = [(256, 3, 1, w), (257, 3, 1, h), (259, 3, 1, 1), (277, 3, 1, 3), (284, 3, 1, 1), (322, 3, 1, tile), (323, 3, 1, tile), (324, 16, len(off), at)]
        table = struct.pack(f"<{len(off)}Q", *off); ifd = at + len(table)
        return struct.pack("<2sHHHQ", b"II", 43, 8, 0, ifd) + body + table + struct.pack("<Q", len(tags)) + b"".join(
            struct.pack("<HHQQ", *t) for t in tags) + bytes(8)
    off = [8 + 3 * w * j for j in range(h)]; at = 8 + 3 * w * h; table = struct.pack(f"<{h}I", *off)
    tags = [(256, 3, 1, w), (257, 3, 1, h), (259, 3, 1, 1), (273, 4, h, at), (277, 3, 1, 3), (278, 3, 1, 1), (284, 3, 1, 1)]
    return struct.pack("<2sHI", b"II", 42, at + len(table)) + img.tobytes() + table + struct.pack("<H", len(tags)) + b"".join(
        struct.pack("<HHII", *t) for t in tags) + bytes(12)


class RetestTest(unittest.TestCase):
    def test_partial_fetch_returns_the_right_pixels(self):
        img = np.random.default_rng(0).integers(0, 256, (900, 1100, 3), dtype=np.uint8)
        for tile in (64, None):
            data = fake_tiff(img, tile)
            with tempfile.TemporaryDirectory() as d, mock.patch.object(rt, "LOCAL", Path(d)), \
                    mock.patch.object(rt, "http_reader", lambda s: lambda a, n: data[a:a + n]), \
                    mock.patch.dict(rt.SCANS, {"X": dict(url="", bytes=len(data), w=1100, h=900, step=11)}), \
                    mock.patch.object(rt, "needed_tiles", lambda s: [(1, 1), (2, 1)]), mock.patch("builtins.print"):
                rt.fetch("X"); S = rt.Scan("X")
                for c in (1, 2):
                    x, y, n = rt.source_box("X", c, 1)
                    self.assertTrue(np.array_equal(S.box(x, y, n), img[y:y + n, x:x + n]))
                self.assertLess(sum(b - a for a, b, _ in json.loads((Path(d) / "scan/X/index.json").read_text())["ranges"]), len(data))

    def test_tile_grid_is_hests(self):
        for s, v in rt.SCANS.items():
            x, _, n = rt.source_box(s, 5, 0); g = v["step"] / 32
            self.assertAlmostEqual(x, (960 * 5 - 32) * g); self.assertAlmostEqual(n, 1024 * g)

    def test_original_rules_unchanged(self):
        self.assertEqual(s0.GATE, {"f1": 0.85, "class_agreement": 0.90}); self.assertEqual(s0.MATCH_UM, 6.0)
        lock = json.loads((s0.ROOT / "config/lock-exp003-stage2a-step0-v1.json").read_text())
        self.assertEqual((lock["gate"]["f1_min"], lock["gate"]["class_agreement_min"]), (0.85, 0.90))

    def test_lanczos_resize_shape(self):
        self.assertEqual(rt.resize(np.zeros((352, 352, 3), np.uint8)).shape, (1024, 1024, 3))


if __name__ == "__main__":
    unittest.main()
