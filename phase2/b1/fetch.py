"""B1 manifest and resumable downloads for GSE250346 (public, ungated). Private outputs only.

    python -m phase2.b1.fetch manifest OUT_DIR      # write manifest.json from feasibility scratch
    python -m phase2.b1.fetch get OUT_DIR [--jobs N] # download missing files, resume, verify size

Source checksums: GEO publishes none for supplementary files, so the manifest records the
HTTP Content-Length (source size) and a local SHA-256 computed after download. They are kept
apart: a matching size is not a checksum.
"""
import argparse
import concurrent.futures as cf
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import time

ROOT = Path(__file__).resolve().parents[2]
S01 = ROOT / "local/phase2/reconstruction-s01"
CACHE = [ROOT / "local/phase2/downloads/pilot", ROOT / "local/phase2/downloads/gse250346"]
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/samples/{stem}nnn/{gsm}/suppl/{name}"


def url_for(gsm, name):
    return BASE.format(stem=gsm[:-3], gsm=gsm, name=name)


def select_files(files):
    """Pick the transcripts table and the registered H&E from one sample's GEO file list."""
    tx = [f for f in files if f.endswith("_transcripts.csv.gz")]
    he = [f for f in files if "_registered_HE.tif" in f]
    if len(tx) != 1 or len(he) != 1:
        raise ValueError(f"expected one transcripts and one H&E file, got {len(tx)} and {len(he)}")
    return {"transcripts": tx[0], "he": he[0]}


def sha256_file(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def build_manifest(out):
    donors = json.loads((S01 / "documented_gsm_to_donor_lungmap.json").read_text(encoding="utf-8"))
    samples = {s["gsm"]: s for s in json.loads((S01 / "samples_parsed.json").read_text(encoding="utf-8"))}
    rows = {r[7]: r for r in json.loads((S01 / "lungmap_sample_rows.json").read_text(encoding="utf-8"))}
    entries = []
    for gsm in sorted(donors):
        ch = samples[gsm]["ch"]
        if rows[gsm][1] != donors[gsm]:
            raise ValueError("LungMAP row and donor map disagree")
        if ch["tma"] not in ("1", "2", "3", "4"):
            raise ValueError("B1 admits TMA1-4 only")
        files = select_files(samples[gsm]["files"])
        entries.append(dict(sample=gsm, donor=donors[gsm], tma=ch["tma"], diagnosis=rows[gsm][3],
                            files={k: dict(name=v, url=url_for(gsm, v)) for k, v in files.items()}))
    manifest = dict(version=1, link_status="documented", n_samples=len(entries),
                    n_donors=len({e["donor"] for e in entries}), samples=entries)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    return manifest


def parse_length(headers):
    """Content-Length of the final response in a redirect chain, or None."""
    blocks = [b for b in headers.replace("\r\n", "\n").split("\n\n") if b.strip()]
    if not blocks or " 200" not in blocks[-1].split("\n", 1)[0]:
        return None
    sizes = [int(l.split(":", 1)[1]) for l in blocks[-1].splitlines()
             if l.lower().startswith("content-length:")]
    return sizes[-1] if sizes else None


def head_size(url, attempts=8, delay=10):
    for attempt in range(attempts):
        r = subprocess.run(["curl", "-sSIL", "--retry", "5", "--retry-delay", "5", url],
                           capture_output=True, text=True, check=False)
        size = parse_length(r.stdout)
        if size is not None:
            return size
        time.sleep(delay * (attempt + 1))
    raise RuntimeError("no Content-Length after retries")


def fetch_one(sample, kind, spec, dest):
    target = dest / spec["name"]
    t0 = time.perf_counter()
    size = head_size(spec["url"])
    cached = next((c / sample / spec["name"] for c in CACHE if (c / sample / spec["name"]).exists()),
                  None) or next((c / spec["name"] for c in CACHE if (c / spec["name"]).exists()), None)
    source = "cache" if cached is not None and cached.stat().st_size == size else "download"
    if source == "cache":
        if not target.exists():
            try:
                target.hardlink_to(cached)
            except OSError:
                shutil.copy2(cached, target)
    else:
        for attempt in range(1, 6):
            subprocess.run(["curl", "-sS", "-L", "--retry", "8", "--retry-delay", "10",
                            "--retry-all-errors", "-C", "-", "-o", str(target), spec["url"]], check=False)
            if target.exists() and target.stat().st_size == size:
                break
            if target.exists() and target.stat().st_size > size:
                target.unlink()
        else:
            raise RuntimeError(f"download failed after retries: {spec['name']}")
    t1 = time.perf_counter()
    digest = sha256_file(target)
    return dict(sample=sample, kind=kind, name=spec["name"], url=spec["url"], source=source,
                source_size=size, local_size=target.stat().st_size, local_sha256=digest,
                source_checksum=None, fetch_s=round(t1 - t0, 2), hash_s=round(time.perf_counter() - t1, 2),
                attempts=attempt if source == "download" else 0)


def get(out, jobs):
    out = Path(out)
    manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    log = out / "fetch.jsonl"
    done = set()
    if log.exists():
        done = {(r["sample"], r["kind"]) for r in map(json.loads, log.read_text().splitlines())}
    tasks = []
    for e in manifest["samples"]:
        dest = out / "inputs" / e["sample"]
        dest.mkdir(parents=True, exist_ok=True)
        for kind, spec in e["files"].items():
            if (e["sample"], kind) not in done:
                tasks.append((e["sample"], kind, spec, dest))
    t0 = time.perf_counter()
    with cf.ThreadPoolExecutor(jobs) as pool, open(log, "a", encoding="utf-8") as fh:
        futures = {pool.submit(fetch_one, *t): t for t in tasks}
        failed = 0
        for fut in cf.as_completed(futures):
            try:
                rec = fut.result()
            except Exception as exc:  # recorded and retried on the next invocation
                failed += 1
                with open(out / "fetch_failures.jsonl", "a", encoding="utf-8") as ff:
                    ff.write(json.dumps(dict(sample=futures[fut][0], kind=futures[fut][1],
                                             error=f"{type(exc).__name__}: {exc}")) + "\n")
                continue
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            print(rec["sample"], rec["kind"], rec["source"], rec["local_size"], rec["fetch_s"], flush=True)
    for e in manifest["samples"]:
        dest = out / "inputs" / e["sample"]
        recs = [r for r in map(json.loads, log.read_text().splitlines()) if r["sample"] == e["sample"]]
        latest = {r["kind"]: r for r in recs}
        (dest / "SHA256SUMS").write_text("".join(f"{r['local_sha256']} *{r['name']}\n"
                                                 for r in latest.values()), encoding="utf-8")
    print(json.dumps(dict(tasks=len(tasks), failed=failed, wall_s=round(time.perf_counter() - t0, 1))))
    if failed:
        raise SystemExit(1)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("manifest", "get"))
    p.add_argument("out")
    p.add_argument("--jobs", type=int, default=3)
    a = p.parse_args(argv)
    if a.action == "manifest":
        m = build_manifest(a.out)
        print(json.dumps(dict(n_samples=m["n_samples"], n_donors=m["n_donors"])))
    else:
        get(a.out, a.jobs)


if __name__ == "__main__":
    main()
