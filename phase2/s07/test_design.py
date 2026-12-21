import unittest
import numpy as np
from .design_check import pairs, summarize
from .coverage import fractions


class DesignTests(unittest.TestCase):
    def test_grid_boundaries(self):
        self.assertEqual(fractions(456,456,{(0,0):5}), (1,0))
        self.assertEqual(fractions(1000,1000,{(0,0):9}), (0,0))
        self.assertEqual(fractions(728,728,{(0,0):6,(1,1):2}), (0.5,0.25))

    def test_equal_burden(self):
        d = pairs(np.ones((8,2)),np.repeat(["IPF","Control"],4))
        self.assertEqual(d.shape,(36,2))
        np.testing.assert_array_equal(d,0)

    def test_single_outlier(self):
        d = pairs(np.eye(8),np.repeat(["IPF","Control"],4))
        self.assertEqual(summarize(d[:,0])["max"],0.125)
        self.assertEqual(summarize(d[:,0])["min"],-0.125)
        np.testing.assert_allclose(d.mean(axis=0),0)
