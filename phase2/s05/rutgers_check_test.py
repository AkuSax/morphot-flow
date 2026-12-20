"""Regression checks for the Rutgers GSE248082 aggregate review (s05)."""
import unittest
from contextlib import redirect_stdout
from io import StringIO

from phase2.s05.rutgers_checks import main


class RutgersChecks(unittest.TestCase):
    def test_aggregate_findings(self):
        out = StringIO()
        with redirect_stdout(out):
            main()
        text = out.getvalue()
        for line in ("Records by diagnosis: {'IPF': 12, 'control': 5}",
                     "Spot diameter in full-res px (min/median/max): 16.0 34.2 183.9",
                     "Distinct spot diameter values: 9",
                     "Spots per array (distinct counts): [(4992, 17)]",
                     "Positions outside estimated full-res bounds (records): 2",
                     "Positions outside estimated full-res bounds (spots): 329",
                     "Byte-identical positions tables (groups of >1): 2",
                     "IPF records: 12 | distinct positions tables among IPF: 10",
                     "Control records: 5 | distinct positions tables among controls: 5"):
            self.assertIn(line, text)


if __name__ == "__main__":
    unittest.main()
