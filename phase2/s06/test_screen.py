import unittest
import numpy as np
from .verify import estimate
from .specificity import compare
from .screen import stats


class ScreenTest(unittest.TestCase):
    def test_axes(self):
        y,x = np.mgrid[:120,:120]
        def circle(cx,cy,color):
            a = np.full((120,120,3),255,np.uint8)
            a[(x-cx)**2+(y-cy)**2 < 9**2] = color
            return a
        h = circle(45,70,[45,20,140])
        d = circle(65,58,0)
        dx,dy,q = estimate(h,d,.25)
        self.assertGreaterEqual(q,.2)
        self.assertAlmostEqual(dx,5,delta=.25)
        self.assertAlmostEqual(dy,-3,delta=.25)

    def test_empty(self):
        a = np.zeros((40,40,3),np.uint8)
        self.assertEqual(estimate(a,a,.25)[2],0)
        with self.assertRaises(ValueError):
            estimate(a,a,0)

    def test_threshold(self):
        s = stats([dict(quality=.2,distance=5),dict(quality=.199,distance=0),
                   dict(quality=.9,distance=5.001)])
        self.assertEqual((s["abstain"],s["within5"],s["frac5"]),(1,1,.5))

    def test_permutation(self):
        a = np.eye(4).reshape(4,2,2)
        m = np.ones((2,2),bool)
        self.assertEqual(compare(a,a,m)["wins"],12)
        self.assertEqual(compare(a,a[::-1],m)["wins"],0)

class AuditMathTest(unittest.TestCase):
    def test_seven(self):
        from .extension import plan
        from .sensitivity import miss, upper
        frame = [dict(sample=i//12,code=i) for i in range(360)]
        first = {i for i in range(360) if i%12<2}
        ext = plan(frame,first,20261222)
        self.assertEqual(len(set(ext)),150)
        self.assertFalse(first.intersection(ext))
        self.assertEqual(np.bincount(np.array(ext)//12).tolist(),[5]*30)
        self.assertLess(miss(3,7,1),.05)
        self.assertGreater(miss(3,6,1),.05)
        self.assertGreater(miss(3,7,.9),.05)
        self.assertEqual(upper(2,1),16)
        self.assertEqual(upper(2,.8),20)

    def test_sweden_history(self):
        from .sweden_review import replay
        import json
        rows = [json.dumps(dict(decision=x,queue="a")) for x in ["uncertain","consistent","undo"]]
        self.assertEqual(replay(rows,"a"),["uncertain"])
        with self.assertRaises(ValueError):
            replay(rows,"b")

class CoherenceTest(unittest.TestCase):
    def test_coherence(self):
        from .coherence import edges, coherent, largest
        e = edges([0,1,1,8,9],[0,0,1,1,1])
        d = np.array([[6,0],[6,1],[7,0],[-7,0],[7,0]])
        self.assertEqual(len(e),3)
        self.assertEqual(largest(e[coherent(e,d)]),3)
        self.assertEqual(largest(e[coherent(e,np.zeros_like(d))]),0)

class SwedishThresholds(unittest.TestCase):
    def test_relative_glass(self):
        from .visium.geometry import fiducial_centroids
        y,x=np.mgrid[:101,:101]
        for bg in [28.5,55.6]:
            image=bg+50*np.exp(-((x-50)**2+(y-50)**2)/18)
            a,old=fiducial_centroids(image,1,[[50,50]],20)
            v,new=fiducial_centroids(image,1,[[50,50]],20,glass=bg)
            self.assertFalse(old[0])
            self.assertTrue(new[0])
            self.assertLess(np.linalg.norm(v[0]),.2)
            _,empty=fiducial_centroids(np.full_like(image,bg),1,[[50,50]],20,glass=bg)
            self.assertFalse(empty[0])
