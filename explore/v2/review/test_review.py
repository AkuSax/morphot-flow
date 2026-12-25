import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from . import harness as h
from .benchmark import build, score


class ReviewTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.out = Path(temp.name) / "review"

    def test_cases(self):
        build(self.out, 4)
        key = h.read(self.out / "key.json")
        for name in ("a", "b"):
            group = h.read(self.out / f"{name}.json")
            self.assertEqual(len({key[x["token"]]["id"] for x in group}), 6)
            self.assertTrue(all("altered" not in x for x in group))
        answers = {t: dict(error=k["altered"], source=k["source"], unsupported_edits=0,
                           regressions=0, author_minutes=1, cost=0) for t, k in key.items()}
        self.assertEqual(score(key, answers)["found"], 6)
        for answer in answers.values():
            answer.update(error=True, source="unsupported")
        result = score(key, answers)
        self.assertEqual((result["found"], result["false_alarms"], len(result["missed"])), (0, 6, 6))
        answers.popitem()
        with self.assertRaises(ValueError):
            score(key, answers)

    def test_version(self):
        version = h.snapshot(self.out)
        for role in h.ROLES:
            h.save(self.out / f"{role}.response.json", dict(role=role, version=version,
                   model="test", effort="high", date="2026-12-24", access="test", summary="test", concerns=[]))
        self.assertEqual(h.audit(self.out), {})
        with self.assertRaises(FileExistsError):
            h.snapshot(self.out)
        packet = self.out / "venue.json"
        packet.write_text(packet.read_text(encoding="utf8").replace("SlideCal", "Changed"), encoding="utf8")
        with self.assertRaises(ValueError):
            h.audit(self.out)

    def test_closure(self):
        issues = {"a": {"claim": "design"}}
        decision = dict(action="test", reason="risk", response="pending", verification="missing",
                        issues=["a"], immediate=True, closed=False)
        self.assertEqual(h.adjudicate(issues, [decision]), ["a"])
        for invalid in ([], [decision, decision], [dict(decision, closed=True, score=5)]):
            with self.assertRaises(ValueError):
                h.adjudicate(issues, invalid)
