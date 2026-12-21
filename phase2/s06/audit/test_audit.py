"""Tests for the s06 audit design, queue builder and scorer. Synthetic data only.

    .\\run.ps1 python -B -m unittest phase2.s06.audit.test_audit -v
"""
from __future__ import annotations

import itertools
import json
import math
import subprocess
import unittest
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

from PIL import Image, PngImagePlugin

from phase2.s06.audit import bounds, build, frame as fr, score as sc


def hyper_none(N, D, n):
    return math.comb(N - D, n) / math.comb(N, n)


class BoundsTests(unittest.TestCase):
    def test_srs_definition(self):
        for n in (30, 60, 120):
            d = bounds.srs_upper(n)
            self.assertGreaterEqual(hyper_none(360, d, n), 0.05)
            self.assertLess(hyper_none(360, d + 1, n), 0.05)
        self.assertEqual(bounds.srs_upper(360), 0)

    def test_headline_values(self):
        self.assertEqual(bounds.srs_upper(60), 16)
        self.assertEqual(bounds.stratified_worst(bounds.allocation(60))["max_failures"], 16)
        self.assertEqual(bounds.gate_failing_samples(2)["max_undetected_samples"], 4)
        self.assertEqual(bounds.gate_failing_samples(1)["max_undetected_samples"], 10)
        self.assertEqual(bounds.min_d_detected(2), 9)
        self.assertEqual(bounds.min_d_detected(1), 12)
        self.assertAlmostEqual(bounds.p_none(12, 3, 2), 36 / 66)

    def test_finite_tighter_than_binomial(self):
        for n in bounds.SIZES[:-1]:
            self.assertLessEqual(bounds.srs_upper(n) / 360, bounds.binomial_upper(n))

    def test_stratified_dp_matches_brute_force(self):
        # 3 strata of 12, 2 sampled each: enumerate all placements.
        def brute(alpha):
            best = 0
            for ds in itertools.product(range(13), repeat=3):
                p = math.prod(float(bounds.p_none(12, d, 2)) for d in ds)
                if p >= alpha:
                    best = max(best, sum(ds))
            return best
        old = bounds.N_FRAME
        try:
            res = bounds.stratified_worst([2, 2, 2], alpha=Fraction(1, 20))
        finally:
            bounds.N_FRAME = old
        self.assertEqual(res["max_failures"], brute(0.05))

    def test_imperfect_reviewer_exact(self):
        self.assertEqual(bounds.p_no_flag(360, 5, 60, 1.0), hyper_none(360, 5, 60))
        self.assertEqual(bounds.srs_upper_se(60, 1.0), bounds.srs_upper(60))
        self.assertGreaterEqual(bounds.srs_upper_se(60, 0.8), bounds.srs_upper(60))
        # Independent check file written by the s06 coordinator (phase2/s06/sensitivity.py).
        ref = Path(__file__).parents[1] / "sensitivity.json"
        if ref.exists():
            data = json.loads(ref.read_text())
            for se, v in data.items():
                if 0 < float(se):
                    self.assertEqual(bounds.stratified_worst_se(bounds.allocation(60), float(se)),
                                     v["upper_errors"], se)
                    self.assertAlmostEqual(bounds.p_no_flag(12, 3, 2, float(se)), v["miss_one_bad_sample"])

    def test_bounds_file_current(self):
        stored = json.loads((Path(bounds.__file__).with_name("results") / "bounds.json").read_text())
        self.assertEqual(stored, json.loads(json.dumps(bounds.summary())))

    def test_allocation(self):
        self.assertEqual(sorted(set(bounds.allocation(45))), [1, 2])
        self.assertEqual(sum(bounds.allocation(45)), 45)


def synthetic(root: Path):
    src = root / "src"
    src.mkdir()
    frame = []
    for s in range(30):
        for k in range(12):
            code = f"{s:02d}{k:02d}abcd"
            png = src / f"{code}.png"
            info = PngImagePlugin.PngInfo()
            info.add_text("Comment", f"sample S{s:02d}")
            Image.new("RGB", (880, 440), (s, k, 0)).save(png, pnginfo=info)
            frame.append(dict(code=code, png=str(png), sample=f"S{s:02d}",
                              cohort="original" if s < 24 else "tma5", donor=f"D{s // 2}",
                              array=f"TMA{1 + s // 6}", diagnosis="IPF", primary=True,
                              landmark_row=k, centre_um=[1.0, 2.0]))
    sdir = root / "private" / "sentinels"
    sdir.mkdir(parents=True)
    sentinels = []
    for i, kind in enumerate(["displaced"] * 4 + ["mismatched"] * 4):
        Image.new("RGB", (880, 440), (200, i, 0)).save(sdir / f"s{i}.png")
        sentinels.append(dict(item=f"s{i}", source="x", truth=dict(kind=kind)))
    return frame, sentinels


def respond(root, mode, answer):
    """answer(key_entry) -> submit fields or None; writes events like the review app."""
    key = sc.load_key(root, mode)
    queue = json.loads((root / f"queue_{mode}.json").read_text())
    d = root / "responses" / mode
    d.mkdir(parents=True, exist_ok=True)
    with (d / "events.jsonl").open("a") as f:
        for t, it in enumerate(queue["items"]):
            a = answer(key[it["item"]])
            if a is not None:
                f.write(json.dumps(dict(type="submit", item=it["item"], mode=mode, t_submit=t, **a)) + "\n")


PASS = dict(judgment="usable", he_um=[14.0, 15.0], tx_um=[15.0, 16.5])
FAIL = dict(judgment="usable", he_um=[5.0, 15.0], tx_um=[15.0, 15.0])
UNUSABLE = dict(judgment="unusable", he_um=None, tx_um=None)
UNCERTAIN = dict(judgment="uncertain", he_um=None, tx_um=None)


def good_reviewer(fail_codes=(), uncertain_codes=()):
    def answer(k):
        if k["role"] == "sentinel":
            return FAIL if k["truth"]["kind"] == "displaced" else UNUSABLE
        if k["code"] in fail_codes:
            return FAIL
        if k["code"] in uncertain_codes:
            return UNCERTAIN
        return PASS
    return answer


class BuildScoreTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.frame, self.sent = synthetic(self.root)
        build.build_initial(self.root, self.frame, self.sent, seed=7)
        self.key = sc.load_key(self.root, "reduced")

    def tearDown(self):
        self.tmp.cleanup()

    def test_reduced_design(self):
        roles = [v["role"] for v in self.key.values()]
        self.assertEqual((roles.count("random"), roles.count("repeat"), roles.count("sentinel")), (60, 4, 4))
        per = {}
        for v in self.key.values():
            if v["role"] == "random":
                per[v["sample"]] = per.get(v["sample"], 0) + 1
        self.assertEqual(set(per.values()), {2})
        self.assertEqual(len(per), 30)
        order = [i["item"] for i in json.loads((self.root / "queue_reduced.json").read_text())["items"]]
        for item, v in self.key.items():
            if v["role"] == "repeat":
                first = next(i for i in order if self.key[i].get("code") == v["code"]
                             and self.key[i]["role"] == "random")
                self.assertTrue(v["code"] in {x["code"] for x in self.key.values() if x["role"] == "random"})
                self.assertGreaterEqual(order.index(item) - order.index(first), build.MIN_REPEAT_GAP)

    def test_full_design(self):
        key = sc.load_key(self.root, "full")
        codes = [v["code"] for v in key.values() if v["role"] == "census"]
        self.assertEqual((len(codes), len(set(codes))), (360, 360))
        self.assertEqual(sum(v["role"] == "sentinel" for v in key.values()), 4)
        red = {v["sentinel"] for v in self.key.values() if v["role"] == "sentinel"}
        self.assertFalse(red & {v["sentinel"] for v in key.values() if v["role"] == "sentinel"})

    def test_public_queue_blinded(self):
        text = (self.root / "queue_reduced.json").read_text()
        for r in self.frame:
            self.assertNotIn(r["code"], text)
            self.assertNotIn(r["sample"], text)
        self.assertNotIn("sentinel", text)
        self.assertNotIn("repeat", text)
        for png in (self.root / "overlays").glob("*.png"):
            with Image.open(png) as im:
                self.assertFalse(im.text)
                self.assertEqual(im.size, (880, 440))

    def test_receipt_covers_queues(self):
        r = json.loads((self.root / "build_receipt.json").read_text())
        self.assertEqual({q["mode"]: q["n_items"] for q in r["queues"]}, {"reduced": 68, "full": 364})
        for q in r["queues"]:
            self.assertEqual(q["queue_sha256"], build.sha(self.root / f"queue_{q['mode']}.json"))

    def test_followup_registered_in_receipt(self):
        code = next(v["code"] for v in self.key.values() if v["role"] == "random")
        respond(self.root, "reduced", good_reviewer(fail_codes={code}))
        build.build_escalation(self.root, self.frame)
        r = json.loads((self.root / "build_receipt.json").read_text())
        esc = next(q for q in r["queues"] if q["mode"] == "escalation")
        self.assertEqual(esc["queue_sha256"], build.sha(self.root / "queue_escalation.json"))
        # The review app accepts it (receipt, count and finished-reduced prerequisite).
        from phase2.s06.ui.session import load_queue
        self.assertEqual(len(load_queue(self.root, "escalation").items), 10)

    def test_repeat_bytes_differ(self):
        for item, v in self.key.items():
            if v["role"] == "repeat":
                first = next(i for i, x in self.key.items() if x.get("code") == v["code"] and x["role"] == "random")
                a, b = (self.root / "overlays" / f"{i}.png" for i in (item, first))
                self.assertNotEqual(a.read_bytes(), b.read_bytes())
                with Image.open(a) as ia, Image.open(b) as ib:
                    self.assertEqual(ia.tobytes(), ib.tobytes())

    def test_torn_final_line_ignored(self):
        respond(self.root, "reduced", good_reviewer())
        with (self.root / "responses" / "reduced" / "events.jsonl").open("a") as f:
            f.write('{"type": "retract", "it')
        self.assertTrue(sc.score(self.root, self.frame)["verdict"].startswith("REDUCED AUDIT CLEAN"))

    def test_frozen(self):
        with self.assertRaises(FileExistsError):
            build.build_initial(self.root, self.frame, self.sent, seed=8)

    def test_clean_audit(self):
        respond(self.root, "reduced", good_reviewer())
        r = sc.score(self.root, self.frame)
        self.assertTrue(r["verdict"].startswith("REDUCED AUDIT CLEAN"))
        self.assertEqual(r["random"]["upper_95_nonpass_overlays"]["max_failures"], 16)
        self.assertEqual({v["original_gate"] for v in r["per_sample"].values()}, {"NOT_EVALUATED"})

    def test_single_failure_escalates_sample(self):
        code = next(v["code"] for v in self.key.values() if v["role"] == "random")
        respond(self.root, "reduced", good_reviewer(fail_codes={code}))
        r = sc.score(self.root, self.frame)
        sample = next(f["sample"] for f in self.frame if f["code"] == code)
        self.assertEqual(r["escalation"]["pending_full"], [sample])
        self.assertTrue(r["verdict"].startswith("ESCALATE"))
        q = build.build_escalation(self.root, self.frame)
        ekey = sc.load_key(self.root, "escalation")
        self.assertEqual(q["n_items"], 10)
        reviewed = {v["code"] for v in self.key.values() if v["role"] == "random"}
        self.assertFalse(reviewed & {v["code"] for v in ekey.values()})
        self.assertEqual({v["sample"] for v in ekey.values()}, {sample})

    def test_gate_after_escalation(self):
        code = next(v["code"] for v in self.key.values() if v["role"] == "random")
        respond(self.root, "reduced", good_reviewer(fail_codes={code}))
        build.build_escalation(self.root, self.frame)
        sample = next(f["sample"] for f in self.frame if f["code"] == code)
        others = [f["code"] for f in self.frame if f["sample"] == sample and f["code"] != code]
        respond(self.root, "escalation", good_reviewer(fail_codes=set(others[:1])))
        r = sc.score(self.root, self.frame)
        self.assertEqual(r["per_sample"][sample]["reviewed"], 12)
        self.assertEqual(r["per_sample"][sample]["original_gate"], "PASS")   # 10 of 12

    def test_gate_fail(self):
        code = next(v["code"] for v in self.key.values() if v["role"] == "random")
        respond(self.root, "reduced", good_reviewer(fail_codes={code}))
        build.build_escalation(self.root, self.frame)
        sample = next(f["sample"] for f in self.frame if f["code"] == code)
        others = [f["code"] for f in self.frame if f["sample"] == sample and f["code"] != code]
        respond(self.root, "escalation", good_reviewer(fail_codes=set(others[:2])))
        self.assertEqual(sc.score(self.root, self.frame)["per_sample"][sample]["original_gate"], "FAIL")

    def test_cohort_escalation(self):
        rnd = [v for v in self.key.values() if v["role"] == "random" and v["cohort"] == "original"]
        a = rnd[0]
        b = next(v for v in rnd if v["sample"] != a["sample"])
        respond(self.root, "reduced", good_reviewer(fail_codes={a["code"], b["code"]}))
        r = sc.score(self.root, self.frame)
        self.assertEqual(r["escalation"]["cohorts_full"], ["original"])
        self.assertEqual(len(r["escalation"]["pending_full"]), 24)

    def test_uncertain_adds_two(self):
        code = next(v["code"] for v in self.key.values() if v["role"] == "random")
        respond(self.root, "reduced", good_reviewer(uncertain_codes={code}))
        r = sc.score(self.root, self.frame)
        self.assertEqual(len(r["escalation"]["pending_plus2"]), 1)
        self.assertEqual(build.build_escalation(self.root, self.frame)["n_items"], 2)
        sample = next(v["sample"] for v in self.key.values() if v.get("code") == code)
        # Two clean extras resolve the sample descriptively; the unresolved item goes to an expert.
        respond(self.root, "escalation", good_reviewer())
        r = sc.score(self.root, self.frame)
        self.assertEqual(r["per_sample"][sample]["escalation_stage"], "resolved")
        self.assertEqual(r["per_sample"][sample]["original_gate"], "NOT_EVALUATED")
        self.assertEqual(r["expert_items"], 1)
        self.assertTrue(r["verdict"].startswith("ESCALATION RESOLVED"))

    def test_plus2_failure_promotes_to_full(self):
        code = next(v["code"] for v in self.key.values() if v["role"] == "random")
        sample = next(v["sample"] for v in self.key.values() if v.get("code") == code)
        respond(self.root, "reduced", good_reviewer(uncertain_codes={code}))
        build.build_escalation(self.root, self.frame)
        respond(self.root, "escalation", lambda k: FAIL)
        r = sc.score(self.root, self.frame)
        self.assertEqual(r["escalation"]["pending_full"], [sample])
        q = build.build_escalation(self.root, self.frame)
        self.assertEqual((q["mode"], q["n_items"]), ("escalationb", 8))

    def test_flagged_pass_is_unresolved(self):
        flagged = dict(PASS, flag=True, flag_reason="ambiguous_nucleus")
        self.assertEqual(sc.outcome(flagged)["cls"], "unresolved")
        self.assertEqual(sc.outcome(dict(FAIL, flag=True))["cls"], "fail")
        self.assertEqual(sc.outcome(dict(judgment="usable", he_um=[1, 1], tx_um=None))["cls"], "unresolved")

    def test_missed_sentinels_inconclusive(self):
        respond(self.root, "reduced", lambda k: PASS)
        r = sc.score(self.root, self.frame)
        self.assertFalse(r["reliability"]["reviewer_reliable"])
        self.assertTrue(r["verdict"].startswith("INCONCLUSIVE"))

    def test_centre_anchoring_detected(self):
        anchored = dict(judgment="usable", he_um=[15.1, 14.9], tx_um=[15.0, 15.2])
        base = good_reviewer()
        respond(self.root, "reduced", lambda k: base(k) if k["role"] == "sentinel" else anchored)
        r = sc.score(self.root, self.frame)
        self.assertIn("clicks anchored on panel centres", r["reliability"]["reasons"])

    def test_retract_replay(self):
        respond(self.root, "reduced", good_reviewer())
        item = next(i for i, v in self.key.items() if v["role"] == "random")
        with (self.root / "responses" / "reduced" / "events.jsonl").open("a") as f:
            f.write(json.dumps(dict(type="retract", item=item)) + "\n")
        subs = sc.live_submissions(self.root, "reduced")
        self.assertNotIn(item, subs)
        self.assertTrue(sc.score(self.root, self.frame)["verdict"].startswith("INCOMPLETE"))
        with self.assertRaises(ValueError):
            build.build_escalation(self.root, self.frame)

    def test_targeted_separate(self):
        respond(self.root, "reduced", good_reviewer())
        done = {v["code"] for v in self.key.values() if v["role"] == "random"}
        todo = [f["code"] for f in self.frame if f["code"] not in done][:5]
        build.build_targeted(self.root, todo + [next(iter(done))], self.frame)
        tkey = sc.load_key(self.root, "targeted")
        self.assertEqual(sorted(v["code"] for v in tkey.values()), sorted(todo))
        respond(self.root, "targeted", lambda k: FAIL)
        r = sc.score(self.root, self.frame)
        self.assertEqual(r["random"]["fail"], 0)
        self.assertTrue(r["verdict"].startswith("CONFLICT"))
        self.assertEqual(r["strata"]["targeted"]["classes"]["fail"], 5)

    def test_nonzero_audit_has_no_bound(self):
        code = next(v["code"] for v in self.key.values() if v["role"] == "random")
        respond(self.root, "reduced", good_reviewer(fail_codes={code}))
        r = sc.score(self.root, self.frame)["random"]
        self.assertNotIn("upper_95_nonpass_overlays", r)
        self.assertFalse(any(k.startswith("upper") for k in r))
        self.assertEqual(r["fail"], 1)

    def test_full_only_never_reduced_clean(self):
        respond(self.root, "full", good_reviewer())
        r = sc.score(self.root, self.frame)
        self.assertTrue(r["verdict"].startswith("FULL REVIEW COMPLETE"))
        self.assertNotIn("REDUCED", r["verdict"])
        self.assertEqual(r["original_gate_counts"], {"PASS": 30})

    def test_followup_conflict_blocks_clean(self):
        respond(self.root, "reduced", good_reviewer())
        code = next(v["code"] for v in self.key.values() if v["role"] == "random")
        respond(self.root, "full", good_reviewer(fail_codes={code}))
        r = sc.score(self.root, self.frame)
        self.assertTrue(r["verdict"].startswith("CONFLICT"))
        self.assertEqual(r["conflicts"]["followup_disagree"], 1)

    def test_flagged_targeted_blocks_clean(self):
        respond(self.root, "reduced", good_reviewer())
        done = {v["code"] for v in self.key.values() if v["role"] == "random"}
        build.build_targeted(self.root, [next(f["code"] for f in self.frame if f["code"] not in done)], self.frame)
        respond(self.root, "targeted", lambda k: dict(PASS, flag=True))
        self.assertTrue(sc.score(self.root, self.frame)["verdict"].startswith("CONFLICT"))

    def test_nonfinite_and_out_of_window_never_pass(self):
        for he, tx in (([float("nan"), 15.0], [15.0, 15.0]), ([15.0, 15.0], [float("inf"), 1.0]),
                       ([31.0, 15.0], [15.0, 15.0]), ([-1.0, 2.0], [0.0, 2.0]), (["a", 1], [1, 1])):
            self.assertEqual(sc.outcome(dict(judgment="usable", he_um=he, tx_um=tx))["cls"], "unresolved")
        self.assertEqual(sc.outcome(dict(judgment="maybe", he_um=None, tx_um=None))["cls"], "unresolved")

    def test_changed_revision_blocks_clean(self):
        respond(self.root, "reduced", good_reviewer())
        item, v = next((i, v) for i, v in self.key.items() if v["role"] == "random")
        path = self.root / "responses" / "reduced" / "events.jsonl"
        lines = path.read_text().splitlines()
        # Same item first answered FAIL, then revised to PASS.
        lines.insert(0, json.dumps(dict(type="submit", item=item, mode="reduced", t_submit=-1, **FAIL)))
        path.write_text("\n".join(lines) + "\n")
        r = sc.score(self.root, self.frame)
        self.assertEqual(r["conflicts"]["revised_changed_class"], 1)
        self.assertTrue(r["verdict"].startswith("CONFLICT"))

    def test_same_class_revision_reported_not_blocking(self):
        respond(self.root, "reduced", good_reviewer())
        item = next(i for i, v in self.key.items() if v["role"] == "random")
        with (self.root / "responses" / "reduced" / "events.jsonl").open("a") as f:
            f.write(json.dumps(dict(type="submit", item=item, mode="reduced", t_submit=99, **PASS)) + "\n")
        r = sc.score(self.root, self.frame)
        self.assertEqual(r["conflicts"]["revised_items"], 1)
        self.assertTrue(r["verdict"].startswith("REDUCED AUDIT CLEAN"))

    def test_any_followup_failure_blocks_clean(self):
        respond(self.root, "reduced", good_reviewer())
        done = {v["code"] for v in self.key.values() if v["role"] == "random"}
        other = next(f["code"] for f in self.frame if f["code"] not in done)
        build.build_followup(self.root, "extension", [other], "extension", "test", self.frame)
        respond(self.root, "extension", lambda k: FAIL)
        r = sc.score(self.root, self.frame)
        self.assertEqual(r["conflicts"]["followup_not_clean"], 1)
        self.assertTrue(r["verdict"].startswith("CONFLICT"))

    def test_targeted_not_in_gate_count(self):
        respond(self.root, "reduced", good_reviewer())
        done = {v["code"] for v in self.key.values() if v["role"] == "random"}
        sample = next(v["sample"] for v in self.key.values() if v["role"] == "random")
        rest = [f["code"] for f in self.frame if f["sample"] == sample and f["code"] not in done]
        build.build_targeted(self.root, rest, self.frame)
        respond(self.root, "targeted", good_reviewer())
        st = sc.score(self.root, self.frame)["per_sample"][sample]
        self.assertEqual((st["reviewed"], st["original_gate"]), (2, "NOT_EVALUATED"))

    def test_reduced_after_census_blocks(self):
        respond(self.root, "full", good_reviewer())
        path = self.root / "responses" / "reduced"
        respond(self.root, "reduced", good_reviewer())
        # Shift reduced answer times after the census.
        lines = [json.loads(x) for x in (path / "events.jsonl").read_text().splitlines()]
        (path / "events.jsonl").write_text("".join(json.dumps(dict(e, t_submit=e["t_submit"] + 1000)) + "\n"
                                                    for e in lines))
        r = sc.score(self.root, self.frame)
        self.assertTrue(r["conflicts"]["reduced_after_census"])
        self.assertNotIn("CLEAN", r["verdict"])

    def test_aggregate_has_no_identifiers(self):
        respond(self.root, "reduced", good_reviewer())
        text = json.dumps(sc.aggregate(sc.score(self.root, self.frame)))
        for r in self.frame:
            self.assertNotIn(r["sample"], text)
            self.assertNotIn(r["code"], text)


class LocalTests(unittest.TestCase):
    def test_storage_ignored(self):
        out = subprocess.run(["git", "check-ignore", "-q", "local/phase2/s06/audit/private/key_reduced.json"])
        self.assertEqual(out.returncode, 0)

    @unittest.skipUnless(fr.ORIGINAL_KEY.exists() and fr.TMA5_KEY.exists(), "local frame absent")
    def test_real_frame(self):
        frame = fr.load_frame()
        self.assertEqual(len(frame), 360)
        self.assertEqual(sum(r["cohort"] == "tma5" for r in frame), 72)
        self.assertEqual(len({r["donor"] for r in frame if r["primary"]}), 19)


if __name__ == "__main__":
    unittest.main()
