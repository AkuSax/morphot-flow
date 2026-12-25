"""Sections already finished on an earlier (preempted) machine are marked done; their outputs stay in the bucket."""
import subprocess
from pathlib import Path

import common as C

r = subprocess.run(["gcloud", "storage", "ls", f"{C.GCS}/done/"], capture_output=True, text=True)
for line in r.stdout.split():
    sid = line.rsplit("/", 1)[-1].removesuffix(".json")
    d = Path("/ssd/work") / sid
    d.mkdir(parents=True, exist_ok=True)
    (d / "SCORE_DONE").touch()
    print("already done", sid)
for f in Path("/ssd/work").glob("*/FAILED"):
    f.unlink()
