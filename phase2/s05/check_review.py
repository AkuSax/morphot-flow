"""Regression checks for the local s05 review."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from phase2.s05.review_metadata import audit, symbols


class ReviewTests(unittest.TestCase):
    def test_species(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "human.tsv"
            path.write_text("ENSMUSG00000051951\tXkr4\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                symbols(path)

    def test_local_evidence(self):
        output = StringIO()
        with redirect_stdout(output):
            audit()
        result = output.getvalue()
        for line in ("Consistent inferred links: 21", "Swedish alignment records: 25",
                     "Records with width and height: 0", "Tissue flags: 101907",
                     "Common Rutgers genes on primary panel: 321", "(327, 321): 12",
                     "(343, 336): 5"):
            self.assertIn(line, result)
        self.assertEqual(result.count("Atlas coverage: 341 335 ['SELENOS']"), 3)

class ExpansionTests(unittest.TestCase):
    def test_split_limits(self):
        from phase2.s05.splits import counts
        self.assertEqual(counts(7, 6), (3, 0, 0))
        self.assertEqual(counts(8, 8), (36, 1, 36))
        self.assertEqual(counts(9, 8), (60, 5, 180))
        self.assertEqual(counts(11, 8), (126, 35, 1260))

    def test_headers(self):
        from phase2.s05.sweden_bounds import audit as bounds, dimensions
        with self.assertRaises(ValueError):
            dimensions(b"bad header")
        self.assertEqual(bounds(), dict(images=25, spots=124800, tissue=101907,
                                        outside=0, clipped=0))

    def test_all_human_lists(self):
        from phase2.s05.atlas_lists import audit as coverage
        with redirect_stdout(StringIO()):
            self.assertEqual(coverage("GSE128033")[0], {335: 17, 336: 1})
            self.assertEqual(coverage("GSE132771")[0], {335: 16})
