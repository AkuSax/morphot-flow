"""Download every source file of the new studies once (new_manifest.json, copied to /tmp/manifest.json). Needs aria2c. python fetch.py"""
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import peek

D = Path("/raw/src")


def name(u):
    """Local file name of a source: a URL, or ["zip", URL, member]."""
    s = json.dumps(u)
    return hashlib.md5(s.encode()).hexdigest()[:10] + "_" + re.sub(r"[^A-Za-z0-9.]+", "-", (u[2] if isinstance(u, list) else u).split("/")[-1])[-70:]


def get(u):
    p, err = D / name(u), None
    if p.exists():
        return p
    q = Path(str(p) + ".part")
    for _ in range(40):
        try:
            if isinstance(u, list):
                z = zipfile.ZipFile(io.BufferedReader(peek.R(u[1]), 8 << 20))
                n = [a for a in z.namelist() if a == u[2] or a.endswith("/" + u[2])]
                if len(n) != 1:
                    raise ValueError(n)
                with z.open(n[0]) as a, open(q, "wb") as b:
                    shutil.copyfileobj(a, b, 8 << 20)
            else:
                c = "12" if "ebi.ac.uk" in u else "4"
                subprocess.run(["aria2c", "-q", "-c", "--auto-file-renaming=false", "--allow-overwrite=true", "-x", c, "-s", c, "-k", "4M", "--file-allocation=none", "--max-tries=20",
                                "--retry-wait=5", "--lowest-speed-limit=10K", "-d", str(D), "-o", q.name, u], check=True)
            os.rename(q, p)
            print("ok", p.name, round(p.stat().st_size / 1e9, 2), flush=True)
            return p
        except Exception as e:
            err = repr(e)[-160:]
            time.sleep(5)
    print("FAILED", p.name, u, err, flush=True)


if __name__ == "__main__":
    D.mkdir(exist_ok=True)
    U = []
    for m in json.load(open("/tmp/manifest.json")):
        U += [m[k] for k in ("tx", "he", "align") if m[k] not in ("auto", "registered") and m[k] not in U]
    host = lambda u: (u[1] if isinstance(u, list) else u).split("/")[2]
    pools = {h: ThreadPoolExecutor(8 if "ebi" in h else 6 if "ncbi" in h else 3) for h in {host(u) for u in U}}
    [f.result() for f in [pools[host(u)].submit(get, u) for u in U]]
