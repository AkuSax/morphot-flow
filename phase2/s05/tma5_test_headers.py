"""Regression checks for the aggregate TMA5 header review (phase2/s05/TMA5.md)."""
import contextlib
import io
import unittest

from phase2.s05 import tma5_header_check as chk


class Tma5HeaderTests(unittest.TestCase):
    def run_check(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            chk.main()
        return out.getvalue()

    def test_gzip_name_parser(self):
        raw = b"\x1f\x8b\x08\x08\x00\x00\x00\x00\x00\x03" + b"abc.tif\0" + b"\x00"
        self.assertEqual(chk.gzip_member_name(raw), "abc.tif")
        self.assertIsNone(chk.gzip_member_name(b"not gzip"))

    def test_title_run_parser(self):
        self.assertEqual(chk.norm_title_run("X_More-affected_Y-Run1_3mm"), ("1", "3"))
        self.assertEqual(chk.norm_title_run("X_Control_Y-Run2_5mm"), ("2", "5"))

    def test_local_tma5_summary(self):
        text = self.run_check()
        for line in (
            "H&E head files by TMA: {'1': 1, '2': 3, '5': 14}",
            "registered H&E gzip names: 18 of 18",
            "TMA5 H&E first-IFD parsed: 14 of 14",
            "TMA5 H&E resolution (px/unit, unit): Counter({(4.7059, 1): 14}) Counter({'micron': 14})",
            "TMA5 tar head complete entries: 8 directories: 4 largest entry MB: 8.3",
            "TMA5 transcript heads: 17 sample column differs from old name: 14 rows checked: 8629",
            "series listed per sample: [('GSE250346', 'GSE276945')]",
            "IPF donors per TMA: {'1': 2, '2': 2, '3': 1, '4': 2, '5': 5} Control: {'1': 1, '2': 3, '3': 1, '4': 1, '5': 3}",
            "TMA5 samples with H&E head by diagnosis: {'CPFE': 1, 'CTD_ILD': 1, 'Control': 2, 'ILD': 3, 'IPF': 4, 'cHP': 3}",
        ):
            self.assertIn(line, text)
        self.assertIn("('5', True): 17", text)


if __name__ == "__main__":
    unittest.main()
