import unittest
import numpy as np
from .dapi_check import pool, peak


class MorphologyTests(unittest.TestCase):
    def test_pool(self):
        x=np.arange(9*9).reshape(9,9)
        np.testing.assert_allclose(pool(x),[[15,19],[51,55]])

    def test_sign_and_units(self):
        a=np.random.default_rng(48).normal(size=(140,140))
        x,y,r,edge=peak(a,a[17:117,25:125])
        self.assertAlmostEqual(x,4.25,delta=.02)
        self.assertAlmostEqual(y,-2.55,delta=.02)
        self.assertGreater(r,.999)
        self.assertFalse(edge)
