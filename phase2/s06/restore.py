"""Restore missing public B1 supplements to a separate cache. Verify against the VM receipt."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.parse import urlparse

BASE = Path("local/phase2")
DEST = BASE/"downloads/gse250346"


def fetch(r):
    name = r["name"]
    url = r["url"]
    if Path(name).name != name or urlparse(url).hostname != "ftp.ncbi.nlm.nih.gov" or not url.startswith("https://"):
        raise ValueError("Unexpected public supplement")
    dest = DEST/name
    if dest.exists():
        return
    temp = dest.with_suffix(".s06-part")
    subprocess.run(["curl.exe","-fsSL","--retry","3","--connect-timeout","20","--max-time","1800",
                    "-o",str(temp),url],check=True)
    with temp.open("rb") as f:
        h = hashlib.sha256()
        for chunk in iter(lambda:f.read(2**20),b""):
            h.update(chunk)
    if h.hexdigest()!=r["local_sha256"]:
        raise ValueError("Public supplement differs from B1")
    temp.rename(dest)
    print(r["kind"],dest.stat().st_size,"verified",flush=True)


if __name__=="__main__":
    from .geometry.run import inventory
    needed = {(r["code"],k) for r in inventory() if r["cohort"]=="B1"
              for k,j in [("he","he"),("transcripts","coords")] if not r[j]["path"]}
    codes = json.loads((BASE/"b1-s01/evidence_codes_private.json").read_text())
    rows = [r for r in map(json.loads,(BASE/"b1-s01/vm/fetch.jsonl").read_text().splitlines())
            if (codes[r["sample"]],r["kind"]) in needed]
    assert len(rows)==len(needed)
    DEST.mkdir(parents=True,exist_ok=True)
    print(len(rows),sum(r["local_size"] for r in rows),flush=True)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(fetch,rows))
