import unittest
from .point_check import gaussian_grid,s,np
from .strata import coverage_bounds
from .pair_check import measure


class PointTests(unittest.TestCase):
    def test_kernel(self):
        args=[np.array(v) for v in ([0,1,1],[0,1,2],[2,3,3],[1,-2,1],[0,0],[300,300])]
        for a,b in zip(gaussian_grid(*args),s.s06_shape(*args)):
            np.testing.assert_allclose(a,b,atol=1e-10)

    def test_mask_bounds(self):
        f=np.array([[1.,0.],[.25,.75]])
        lo,hi=coverage_bounds(f,27.2,0.)
        self.assertEqual(lo[0],.5)
        self.assertEqual(hi[0],.5)
        self.assertTrue(np.all(lo<=hi))
        for x in coverage_bounds(f,0,0):
            np.testing.assert_allclose(x,f.ravel())

    def test_retained(self):
        self.assertEqual(measure(np.array([0,0,1,-1]),np.array([0,1,0,0]),np.array([True,False])),[2,3,1])
