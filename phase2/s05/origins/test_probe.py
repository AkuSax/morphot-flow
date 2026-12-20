"""Offline tests for the TMA5 origin probe. They use synthetic bytes only."""
import io
import struct
import tarfile
import unittest
import zlib

from phase2.s05.origins import probe


def tiff_head(endian, width, height, desc=b""):
    e = "<" if endian == "II" else ">"
    entries = [(256, 3, width), (257, 3, height)]
    data_at = 8 + 2 + 12 * (len(entries) + (1 if desc else 0)) + 4
    if desc:
        entries.append((270, 2, len(desc), data_at))
    head = endian.encode() + struct.pack(e + "H", 42) + struct.pack(e + "I", 8)
    head += struct.pack(e + "H", len(entries))
    for entry in entries:
        if len(entry) == 3:
            tag, typ, val = entry
            head += struct.pack(e + "HHI", tag, typ, 1) + struct.pack(e + "HH", val, 0)
        else:
            tag, typ, n, off = entry
            head += struct.pack(e + "HHII", tag, typ, n, off)
    head += b"\0" * 4
    return head + desc


class ProbeTests(unittest.TestCase):
    def test_little_and_big_endian_dimensions(self):
        for endian in ("II", "MM"):
            info = probe.tiff_first_ifd(tiff_head(endian, 1234, 567))
            self.assertEqual((info["width"], info["height"]), (1234, 567), endian)
            self.assertEqual(info["mpp"], [])

    def test_mpp_from_description(self):
        info = probe.tiff_first_ifd(tiff_head("II", 10, 20, b"Aperture|MPP = 0.5029|x"))
        self.assertEqual(info["mpp"], ["0.5029"])
        self.assertTrue(info["has_description"])

    def test_rejects_non_tiff(self):
        with self.assertRaises(ValueError):
            probe.tiff_first_ifd(b"\x1f\x8b\x08\x00" + b"\0" * 20)

    def test_gzip_prefix_is_decompressed(self):
        raw = tiff_head("II", 3, 4)
        comp = zlib.compressobj(9, zlib.DEFLATED, 31)
        blob = comp.compress(raw) + comp.flush()
        self.assertEqual(probe.gunzip_prefix(blob), raw)
        self.assertEqual(probe.gunzip_prefix(blob[:40]), raw[:len(probe.gunzip_prefix(blob[:40]))])

    def test_tar_members_and_truncation(self):
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w") as tar:
            for name, body in (("a/one.geojson", b"{}"), ("a/two.geojson", b"x" * 1000)):
                info = tarfile.TarInfo(name)
                info.size = len(body)
                tar.addfile(info, io.BytesIO(body))
        data = buf.getvalue()
        members = list(probe.tar_members(data))
        self.assertEqual([m[0] for m in members], ["a/one.geojson", "a/two.geojson"])
        self.assertEqual([m[1] for m in members], [2, 1000])
        self.assertTrue(all(m[3] for m in members))
        cut = list(probe.tar_members(data[:1024 + 512 + 500]))
        self.assertEqual(len(cut), 2)
        self.assertFalse(cut[-1][3])

    def test_polygon_bbox(self):
        text = '{"geometry":{"coordinates":[[[1,2],[5,-3],[4,7.5]]]}}'
        box, n = probe.polygon_bbox(text)
        self.assertEqual(box, [1.0, -3.0, 5.0, 7.5])
        self.assertEqual(n, 3)
        self.assertIsNone(probe.polygon_bbox("{}"))


if __name__ == "__main__":
    unittest.main()
