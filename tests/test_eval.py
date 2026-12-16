import unittest
import numpy as np
from core.eval import correlations, loso, paired, panel, predict, zscore


class EvaluationTests(unittest.TestCase):
    def test_group_integrity(self):
        g = {"a":"s1","b":"s1","c":"s2"}
        self.assertEqual(list(loso(g))[0], ("s1",["c"],["a","b"]))
        with self.assertRaises(ValueError):
            list(loso(g, {"a":"patient_x","c":"patient_x"}))

    def test_panel_does_not_use_test_variance(self):
        v = {"a":[1,4,1],"b":[3,6,3],"test":[1e10,0,1e20]}
        self.assertEqual(panel(["a","b"],v,2).tolist(),[1,0])

    def test_excludes_test_rna(self):
        x = {"a":np.arange(12).reshape(6,2),"b":np.arange(10).reshape(5,2)}
        with self.assertRaises(ValueError):
            predict(["a"],"b",x,x)
        p = predict(["a"],"b",x,{"a":x["a"]})
        self.assertEqual(p.shape,(5,2))
        np.testing.assert_allclose(p.mean(0),0,atol=1e-10)

    def test_degeneracy_and_offset(self):
        x = [[1,5],[2,5],[3,5]]
        r,k = correlations(x, np.array(x)+[43,69])
        np.testing.assert_allclose(r,[1,0])
        self.assertEqual(k,1)
        self.assertTrue(np.all(zscore(x)[:,1] == 0))

    def test_fail_closed(self):
        with self.assertRaises(ValueError):
            correlations([[1],[np.nan]],[[1],[3]])
        with self.assertRaises(ValueError):
            panel(["x"],{"x":[1]},2)
        with self.assertRaises(ValueError):
            paired({"x":"a"},{"x":1},{})

    def test_equal_study_weights(self):
        g = {"a":"s1","b":"s1","c":"s2"}
        ds, avg = paired(g,dict.fromkeys(g,0),{"a":1,"b":1,"c":-1})
        self.assertEqual(ds,{"s1":1,"s2":-1})
        self.assertEqual(avg,0)
