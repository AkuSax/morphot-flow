import unittest
from .expansion import plan


class ExpansionTest(unittest.TestCase):
    def test_sizes(self):
        for a, b, counts in [(7,6,(3,0,0)), (8,8,(36,1,36)), (9,8,(60,5,180)), (11,8,(126,35,1260))]:
            cases = [f"i{i}" for i in range(a)]
            controls = [f"c{i}" for i in range(b)]
            dev = cases[:2] + controls[:2]
            final = cases[2:4] + controls[2:4]
            p = plan(cases, controls, dev, final)
            self.assertEqual((p["four"], p["eight"], p["nested"]), counts)
            self.assertEqual(p["feasible"], bool(counts[1]))
            self.assertEqual(len(set(x for x,y in p["draws"])), 5 if counts[1] else 0)
            self.assertEqual(p, plan(cases[::-1], controls, dev, final))
            for x, y in p["draws"]:
                self.assertTrue(set(x) < set(y))
                self.assertEqual(len(set(y)), 8)
                self.assertFalse(set(y).intersection(dev + final))
                for ids in (x,y):
                    self.assertEqual(len(set(ids).intersection(cases)), len(ids)//2)
            for bad in (dev, final[:-1], final[:-1]+["unknown"]):
                with self.assertRaises(ValueError):
                    plan(cases, controls, dev, bad)
