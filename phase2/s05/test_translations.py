"""Geometry diagnostics. No human verdicts or gene values."""
import csv
import json
import unittest
import numpy as np
from .translation import BASE, STEP, UM, correlate, high
from .whole_check import score


class GeometryChecks(unittest.TestCase):
    def test_known_shift(self):
        rng=np.random.default_rng(123)
        a=rng.poisson(0.5,(45,35)).astype("f")
        a[0,0]=a[-1,-1]=1
        y,x=np.nonzero(a)
        q=np.repeat(np.stack((x,y),1),a[y,x].astype(int),axis=0)
        image=np.pad(np.sqrt(a),((12,25),(20,15)))
        p=(q+[100.5,200.5])*UM*STEP
        fit=correlate(high(image),p)
        np.testing.assert_allclose(fit[:2],np.array([80,188])*UM*STEP)
        self.assertEqual(score(image,p-fit[:2])["residual_um"],[0.,0.])

    def test_data(self):
        records=json.loads((BASE/"candidate_translations.json").read_text())
        whole=json.loads((BASE/"whole_check.json").read_text())
        self.assertEqual(len({r["accession"] for r in records}),6)
        self.assertEqual(len(whole),6)
        for r,w in zip(records,whole):
            self.assertEqual({b["window"] for b in r["bands"]},{"mid","far"})
            for b in r["bands"]:
                self.assertLessEqual(b["max_axis_error_um"],4)
                self.assertEqual(b["inside"],1.)
            self.assertEqual(w["fraction_in_binned_image"],1.)
            self.assertLessEqual(max(map(abs,w["residual_um"])),4.)

    def test_package(self):
        folder=BASE.parent/"tma5_review"
        with (folder/"review.csv").open() as f:
            codes=[row["code"] for row in csv.DictReader(f)]
        self.assertEqual(len(set(codes)),72)
        self.assertEqual(set(codes),{p.stem for p in (folder/"overlays").glob("*.png")})
        key=json.loads((folder/"overlay_key.json").read_text())
        from collections import Counter
        self.assertEqual(sorted(Counter(key[c]["sample"] for c in codes).values()),[12]*6)
