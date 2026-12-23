"""The anonymous supplement. python pack.py OUT.zip WORD ...

WORD: names that must not occur (author, institution, cloud project, user name of the machine); the login name and the Git identity are added.
Copies a fixed list of files, runs make.py inside the copy, compares its numbers and tables with the paper, and zips with fixed dates.
"""
import getpass
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CARDS = [f"H{k}" for k in range(11, 25) if (ROOT / f"explore/cards/H{k}.json").exists()]
FILES = ["explore/__init__.py", "explore/swarm.py", "explore/method.py", "explore/results/paper/slide.npz", "explore/paper/make.py", "explore/paper/refs.bib", *(f"explore/cards/{i}.json" for i in CARDS)]
GLOBS = ["explore/results/paper/*.json", "explore/vm/*.py", "explore/vm/new_manifest.json"]
GENERATED = [f"{n}.tex" for n in "numbers tab_new tab_cards tab_sens tab_second tab_stronger tab_stronger_main tab_prior tab_regions tab_sibling tab_steps tab_scale tab_tuned".split()]


def git(key):
    return subprocess.run(["git", "config", key], capture_output=True, text=True, cwd=ROOT).stdout.strip()


def main(out, words):
    who = {w for w in (getpass.getuser(), git("user.name"), *git("user.email").replace("+", "@").split("@")[:2], *words) if len(w) > 3}
    bad = re.compile("|".join(map(re.escape, who)) + r"|[A-Za-z]:\\Users|/home/(?!user)|/Users/|\bhf_[A-Za-z0-9]{20}|BEGIN [A-Z ]*PRIVATE KEY", re.I)
    files = FILES + [f"explore/results/{i}.json" for i in CARDS if (ROOT / f"explore/results/{i}.json").exists()] + [p.relative_to(ROOT).as_posix() for g in GLOBS for p in sorted(ROOT.glob(g))]
    with tempfile.TemporaryDirectory() as t:
        t = Path(t) / "supplement"
        for f in files:
            (t / f).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / f, t / f)
        shutil.copyfile(ROOT / "explore/paper/PACKAGE.md", t / "README.md")
        shutil.copyfile(ROOT / "explore/paper/requirements.txt", t / "requirements.txt")
        hits = [(p.relative_to(t).as_posix(), m.group(0)) for p in t.rglob("*") if p.is_file() for m in bad.finditer(p.read_bytes().decode("utf-8", "ignore"))]
        if hits:
            raise SystemExit(f"not anonymous: {hits[:20]}")
        (t / "explore/paper/tex").mkdir()
        subprocess.run([sys.executable, "-B", "explore/paper/make.py"], cwd=t, check=True)
        for n in GENERATED:
            if (t / "explore/paper/tex" / n).read_bytes() != (ROOT / "explore/paper/tex" / n).read_bytes():
                raise SystemExit(f"{n} differs from the paper")
        shutil.rmtree(t / "explore/paper/tex")
        with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
            for p in sorted(t.rglob("*")):
                if p.is_file() and "__pycache__" not in p.parts:
                    i = zipfile.ZipInfo(p.relative_to(t.parent).as_posix(), (2027, 1, 1, 0, 0, 0))
                    i.compress_type = zipfile.ZIP_DEFLATED
                    z.writestr(i, p.read_bytes())
    print(out, len(files) + 2, "files", round(Path(out).stat().st_size / 1e6, 2), "MB")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
