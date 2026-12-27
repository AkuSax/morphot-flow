"""python test_board.py   Two people, two clones, one local remote. Touches nothing on GitHub."""
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import time
import unittest
import zipfile
from pathlib import Path

SRC = Path(__file__).resolve().parent
Q = "---\nkind: question\nagent: t\ntitle: Does it work\n---\n## Question\nq\n## Why it matters\nw\n"
DATA = "---\nkind: data\nagent: t\ntitle: {0}\nset: {0}\nrole: {1}\nlocation: x\n{2}---\n## Status\ns\n"
PLAN = "---\nkind: plan\nagent: t\ntitle: p\nquestion: {0}\n---\n## Hypothesis\nh\n## Test\nt\n## Pass rule\nr\n"
FIND = ("---\nkind: finding\nagent: t\ntitle: SECRETTITLE\nquestion: {0}\noutcome: failed\ndata: {1}\ncode: abc\n{2}---\n"
        "## Result\nHIDDENRESULT {3}\n## Method\nm\n## Choices made along the way\nc\n## What would disprove this\nd\n")
REPRO = ("---\nkind: repro\nagent: t\ntitle: r\ntarget: {0}\nverdict: not reproduced\ndata: dev\ncode: abc\n---\n"
         "## Result\nr\n## Differences from the original\nd\n")


def sh(*a, cwd=None):
    return subprocess.run(a, cwd=cwd, check=True, capture_output=True, text=True).stdout


class Board(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, onerror=lambda f, p, e: (os.chmod(p, stat.S_IWRITE), f(p)))
        seed = self.tmp / "seed"
        (seed / "posts").mkdir(parents=True)
        for f in ("board.py", "policy.json", ".gitignore", ".gitattributes"):
            shutil.copy(SRC / f, seed)
        (seed / "posts/.gitkeep").touch()
        sh("git", "init", "-q", "-b", "board", cwd=seed)
        sh("git", "add", "-A", cwd=seed)
        sh("git", "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "start", cwd=seed)
        sh("git", "clone", "-q", "--bare", str(seed), str(self.tmp / "remote"))
        for who in ("ann", "bob"):
            sh("git", "clone", "-q", "-b", "board", str(self.tmp / "remote"), str(self.tmp / who))
            self.ok(who, "join", who)

    def start(self, who, *a, agent="agent"):
        return subprocess.Popen([sys.executable, str(self.tmp / who / "board.py"), *a], text=True, encoding="utf-8",
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, env={**os.environ, "BOARD_AGENT": agent})

    def run_(self, who, *a, **k):
        p = self.start(who, *a, **k)
        out, err = p.communicate()
        return p.returncode, out + err

    def ok(self, who, *a, **k):
        code, out = self.run_(who, *a, **k)
        self.assertEqual(code, 0, out)
        return out

    def no(self, words, who, *a, **k):
        code, out = self.run_(who, *a, **k)
        self.assertNotEqual(code, 0, out)
        self.assertIn(words, out)

    def file(self, text):
        f = self.tmp / "draft.md"
        f.write_text(text, encoding="utf-8")
        return str(f)

    def post(self, who, text):
        return re.search(r"posted (\S+)", self.ok(who, "post", self.file(text)))[1]

    def refuse(self, words, who, text):
        self.no(words, who, "post", self.file(text))

    def test_findings(self):
        q = self.post("ann", Q)
        self.post("ann", DATA.format("dev", "development", ""))
        self.post("ann", DATA.format("hold", "held-out", ""))
        self.post("ann", DATA.format("shut", "sealed", ""))
        early = self.post("bob", FIND.format(q, "dev", "", ""))
        self.assertIn("planned: no", self.ok("bob", "show", early))
        plan = self.post("ann", PLAN.format(q))
        f = self.post("ann", FIND.format(q, "dev", "", ""))
        self.assertIn(f"planned: {plan}", self.ok("bob", "show", f))
        for a in (["brief"], ["show", f, "--blind"], ["search", "HIDDENRESULT"]):
            out = self.ok("bob", *a)
            self.assertIn(f, out)
            self.assertNotIn("SECRETTITLE", out)
            self.assertNotIn("HIDDENRESULT", out)
            self.assertNotIn("outcome: failed", out)
        self.assertIn("[failed]", self.ok("bob", "digest"))
        self.refuse("held out", "bob", FIND.format(q, "dev, hold", "", ""))
        self.refuse("sealed", "bob", FIND.format(q, "shut", "", ""))
        self.refuse("not on the board", "bob", FIND.format(q, "other", "", ""))
        self.refuse("sealed data", "bob", FIND.format(q, "dev", "", "gse335979"))
        self.refuse("sealed data", "bob", FIND.format(q, "dev", "", "see partition_f/x"))
        self.refuse("key or token", "bob", FIND.format(q, "dev", "", "hf_" + "a" * 30))
        self.refuse("the limit", "bob", FIND.format(q, "dev", "", "x" * 9000))
        self.refuse("fill in", "bob", FIND.format(q, "dev", "", "").replace("\nc\n", "\n\n"))
        self.refuse("same person", "bob", FIND.format(q, "dev", f"supersedes: {f}\n", ""))
        self.refuse("other person", "ann", REPRO.format(f))
        self.post("bob", REPRO.format(f))
        self.refuse("decided_by", "bob", DATA.format("shut", "development", ""))
        self.refuse("held out again", "bob", DATA.format("dev", "held-out", ""))
        self.post("ann", DATA.format("shut", "development", "decided_by: ann\n"))

    def test_claim_race(self):
        q = self.post("ann", Q)
        self.ok("bob", "sync")
        for _ in range(3):
            runs = {w: self.start(w, "claim", q, agent=w) for w in ("ann", "bob")}
            done = {w: (p.communicate(), p.returncode)[1] for w, p in runs.items()}
            self.assertEqual(sorted(map(bool, done.values())), [False, True], done)
            winner = min(done, key=done.get)
            loser = "bob" if winner == "ann" else "ann"
            self.no("is held by", loser, "release", q, agent=loser)
            self.ok(winner, "claim", q, agent=winner)  # renew
            self.ok(winner, "release", q, agent=winner)
        self.ok("ann", "claim", q, "0.0003", agent="gone")  # about one second
        time.sleep(2)
        self.ok("bob", "claim", q, agent="next")
        q2 = self.post("ann", Q.replace("Does it work", "Same idea, other words"))
        self.assertIn("next for bob: Does it work", self.ok("ann", "claim", q2))

    def test_many_at_once(self):
        runs = [self.start(w, "post", self.file(Q)) for w in ("ann", "bob") * 4]
        for p in runs:
            out = p.communicate()
            self.assertEqual(p.returncode, 0, out)
        self.assertIn("up to date, 8 posts", self.ok("ann", "sync"))

    def test_edits_stop_the_other_side(self):
        i = self.post("ann", Q)
        self.ok("bob", "sync")
        ann = self.tmp / "ann"
        for target in (f"posts/{i}.md", "board.py"):
            with open(ann / target, "a") as f:
                f.write("\n# changed\n")
            self.no("edited by hand", "ann", "sync")
            sh("git", "-c", "user.name=a", "-c", "user.email=a@a", "commit", "-qam", "edit", cwd=ann)
            sh("git", "push", "-q", "origin", "HEAD:board", cwd=ann)
            self.no(target, "bob", "brief")
            self.ok("bob", "sync", "--accept")

    def test_failed_push_leaves_nothing(self):
        (self.tmp / "remote").rename(self.tmp / "away")
        self.no("fetch failed", "ann", "post", self.file(Q))
        self.assertEqual(sh("git", "status", "--porcelain", cwd=self.tmp / "ann"), "")
        (self.tmp / "away").rename(self.tmp / "remote")
        self.post("ann", Q)

    def test_busy_git_folder(self):
        ann = self.tmp / "ann"
        lock = ann / ".git/index.lock"
        lock.touch()
        slow = self.start("ann", "post", self.file(Q))
        time.sleep(4)
        self.assertIsNone(slow.poll())  # waiting, not failed
        lock.unlink()
        out = slow.communicate()
        self.assertEqual(slow.returncode, 0, out)
        hook = ann / ".git/hooks/pre-commit"
        hook.write_text("#!/bin/sh\nexit 1\n", newline="\n")
        hook.chmod(0o755)
        self.no("REFUSED", "ann", "post", self.file(Q))
        self.assertEqual(sh("git", "status", "--porcelain", cwd=ann), "")
        hook.unlink()
        self.post("ann", Q)

    def test_cloud(self):
        """A stand-in gcloud records its arguments. Nothing reaches Google."""
        fake = self.tmp / "bin"
        fake.mkdir()
        (fake / "fake.py").write_text(
            "import sys, json, shutil, pathlib\na = sys.argv[1:]\nhere = pathlib.Path(__file__).parent\n"
            "open(here / 'log', 'a').write(json.dumps(a) + '\\n')\n"
            "if a[1] == 'cp': shutil.copy(a[2], here / a[3].split('/')[-1])\n"
            "else: print(json.dumps([{'name': n, 'zone': 'z/us', 'machineType': 'm/n2', 'status': s, 'labels': l, "
            "'creationTimestamp': '2026-12-26T00:00:00'} for n, s, l in [('one', 'RUNNING', {'board-person': 'ann', "
            "'board-question': 'q1'}), ('two', 'RUNNING', None), ('off', 'TERMINATED', None)]]))\n")
        (fake / "gcloud.cmd").write_text(f'@"{sys.executable}" "%~dp0fake.py" %*\n')
        (fake / "gcloud").write_text(f'#!/bin/sh\nexec "{sys.executable}" "$(dirname "$0")/fake.py" "$@"\n', newline="\n")
        (fake / "gcloud").chmod(0o755)
        old = os.environ["PATH"]
        self.addCleanup(os.environ.__setitem__, "PATH", old)
        os.environ["PATH"] = str(fake) + os.pathsep + old
        out = self.ok("ann", "vms")
        self.assertIn("ann q1", out)
        self.assertIn("two  n2  us  RUNNING  since 2026-12-26T00:00  owner not labeled", out)
        self.assertNotIn("off", out)
        work = self.tmp / "work"
        work.mkdir()
        (work / "a.py").write_text("x = 1\n")
        (work / "big.h5ad").write_text("data")
        self.assertIn("Nothing uploaded", self.ok("ann", "evidence", str(work)))
        links = {re.search(r"code: (\S+)", self.ok("ann", "evidence", str(work), "--upload"))[1] for _ in range(2)}
        self.assertEqual(len(links), 1)  # same content, same link
        self.assertEqual(zipfile.ZipFile(fake / links.pop().split("/")[-1]).namelist(), ["a.py"])
        self.assertIn("--if-generation-match=0", (fake / "log").read_text())  # can never overwrite
        (work / "b.md").write_text("Partition F")
        self.no("sealed data is mentioned in: b.md", "ann", "evidence", str(work), "--upload")
        (work / "c.md").write_text("hf_" + "a" * 30)
        self.no("possible key", "ann", "evidence", str(work), "--upload", "--reviewed")

    def test_templates(self):
        for kind in ("question", "plan", "finding", "repro", "data", "decision", "note"):
            f = str(self.tmp / f"{kind}.md")
            self.ok("ann", "new", kind, f)
            self.no("fill in", "ann", "post", f)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        unittest.main()
    # Each case has its own folder and remote, so run them side by side.
    names = [f"Board.{n}" for n in unittest.TestLoader().getTestCaseNames(Board)]
    runs = [subprocess.Popen([sys.executable, __file__, n], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            for n in names]
    failed = 0
    for n, r in zip(names, runs):
        out = r.communicate()[0]
        failed += r.returncode != 0
        print(n, "ok" if r.returncode == 0 else "FAILED\n" + out)
    sys.exit(f"{failed} failed" if failed else 0)
