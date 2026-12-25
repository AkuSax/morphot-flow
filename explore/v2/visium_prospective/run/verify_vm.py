"""On the VM, before any count array: frozen hashes, sanity checks, staged data and StarDist weights."""
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

import verify_freeze as V

sys.path.insert(0, str(V.P2))
import score_p2 as S  # noqa: E402

res, bad = V.verify()
assert S.sanity_checks()
man = json.loads((V.P2 / "frozen_gates/model_weights_manifest.json").read_text())["stardist_2D_versatile_he"]
checks = {}
checks["stardist_zip"] = (V.sha("/ssd/stardist/python_2D_versatile_he.zip"), man["zip_sha256"])
for f, v in man["files"].items():
    checks["stardist_" + f] = (V.sha("/ssd/stardist/2D_versatile_he/" + f), v["sha256"])
sm = V.REPO.parent / "work/staging_manifests"
lung = json.loads((sm / "gse273378.json").read_text())["files"]
checks["lung_tar"] = (V.sha("/ssd/raw/lung.tar"), lung["geo/GSE273378_RAW.tar"]["sha256"])
for k, v in lung.items():
    if k.endswith(".tif"):
        checks[k] = (V.sha("/ssd/raw/zen/" + k.rsplit("/", 1)[1]), v["sha256"])
brca = {x["relpath"]: x for x in json.loads((sm / "gse359140.json").read_text())["files"]}
checks["brca_tar"] = (V.sha("/ssd/raw/brca.tar"), brca["geo/GSE359140_RAW.tar"]["sha256"])
liv = json.loads((sm / "zenodo24721402.json").read_text())["files"]
checks["liver_zip"] = (V.sha("/ssd/raw/liver.zip"), liv["zenodo_24721402/VisiumHD.zip"]["sha256"])
bad_data = [k for k, (a, b) in checks.items() if a != b]
out = {"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "frozen_entries": len(res), "frozen_mismatches": bad,
       "sanity_checks": True, "data_and_stardist_checked": len(checks), "data_mismatches": bad_data,
       "data_sha256": {k: a for k, (a, b) in checks.items()}}
Path("/ssd/work/verify_vm.json").write_text(json.dumps(out, indent=1))
print("VERIFY", out["frozen_mismatches"], out["data_mismatches"], len(checks))
sys.exit(1 if bad or bad_data else 0)
