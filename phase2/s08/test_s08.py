import unittest
from phase2.s08.report import windows, summary, inference, robustness, np, HERE, PLAN, run, json, csv
from phase2.s07.dapi_check import peak


class ConfirmationTests(unittest.TestCase):
    def test_protocol(self):
        self.assertEqual(run.sha256(HERE/"PROTOCOL.md"), PLAN)

    def test_weighting(self):
        x = inference([("a",1),("b",None),("a",0),("c",-1),("d",0)])
        self.assertEqual(x["donors"],3)
        self.assertEqual(x["samples"],4)
        self.assertAlmostEqual(x["mean"],-1/6)
        self.assertEqual(x["p"],1)
        self.assertEqual(x["zeros"],1)
        self.assertEqual(inference([("a",None)]),{"donors":0})
        self.assertEqual(inference([(i,.2) for i in range(5)])["p"],.0625)

    def test_threshold_and_edge(self):
        a=np.array([[3,4,.7,0],[6,0,.7,1],[-6,0,.7,0],[0,0,.1,0]])
        w=a.copy()
        w[:,2]=.1
        s=a.copy()
        s[:,0]-=4.25
        d=windows(dict(a=a,w=w,s=s,ref=np.array([[3,4],[6,0],[6,0],[0,0]])))
        full=summary(d,False)
        self.assertEqual(full["difference"],1)
        self.assertEqual(full["high_within45"],1)
        self.assertEqual(full["high_direction_n"],2)
        self.assertEqual(full["injection_max"],0)
        self.assertEqual(summary(d,True)["n"],2)
        self.assertIsNone(summary({k:v[:1] for k,v in d.items()},False)["difference"])

    def test_offset_sign(self):
        he=np.random.default_rng(1).normal(size=(140,145))
        target=he[16:116,27:127]
        a=peak(he[:,:140],target)
        b=peak(he[:,5:],target)
        np.testing.assert_allclose(a[:2],[5.95,-3.4],atol=.01)
        np.testing.assert_allclose(b[:2],[1.7,-3.4],atol=.01)

    def test_cache_when_present(self):
        from phase2.s08.compare import ROOT
        if not (ROOT/"B08.npz").exists():
            self.skipTest("local pilot absent")
        with np.load(ROOT/"B08.npz") as z:
            r=summary(windows(z),False)
            self.assertEqual((r["n"],r["high"],r["low"]),(221,43,178))
            self.assertEqual((r["high_above"],r["low_above"]),(37,12))
            self.assertGreater(r["r_median"],r["wrong_p95"])

    def test_bounds(self):
        single={k:dict(high=12,low=10,difference=.5) for k in "ab"}
        result=robustness(single,dict(a=1,b=2,c=1),"abc")
        self.assertEqual(result["missing_bounds"],[.125,.625])
        self.assertEqual(result["leave_one_donor_range"],[.5,.5])

    def test_published_counts(self):
        with (HERE/"samples.csv").open() as f:
            rows=list(csv.DictReader(f))
        report=json.loads((HERE/"results.json").read_text())
        receipt=json.loads((HERE/"receipt.json").read_text())
        self.assertEqual(len(receipt),24)
        self.assertEqual(sum(r["ok"] for r in receipt),22)
        self.assertEqual({r["code"] for r in receipt if not r["ok"]},{"B10","B12"})
        for analysis in ("all","restricted"):
            group=report["primary"][analysis]
            selected=[r for r in rows if r["group"]=="primary" and r["analysis"]==analysis]
            self.assertEqual(len(selected),13)
            self.assertTrue({"B08","B10","B21"}.isdisjoint(group["codes"]))
            for k in ("n","high","low","high_above","low_above","discordant","edge"):
                self.assertEqual(sum(int(r[k]) for r in selected),group["pooled"][k])
            self.assertEqual(group,report["without_pilot_donor"][analysis])
            self.assertEqual(group["contrast"]["donors"],11)
            self.assertEqual(group["contrast"]["positive"],10)
        self.assertEqual(report["primary"]["all"]["pooled"]["n"],9314)
