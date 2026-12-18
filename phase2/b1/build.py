"""Run the preregistered single-sample protocol on every B1 sample, unchanged.

    python -m phase2.b1.build run OUT PASS [--budget-gb 10] [--max-jobs 3]
    python -m phase2.b1.build replay OUT          # compare run1 and run2 per sample
    python -m phase2.b1.build regress OUT         # compare run1 with the cached pilot outputs

Each sample runs in its own process via phase2.feasibility.reconstruction.single_sample with
the locked panel and the documented donor map. Failures are recorded, never dropped.
Scheduling is memory-capped from the measured pilot peaks; nested BLAS threads are set to 1.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
PANEL = ROOT / "local/phase2/reconstruction-s01/panel_T8_sorted.json"
DONORS = ROOT / "local/phase2/reconstruction-s01/documented_gsm_to_donor_lungmap.json"
DOWNLOADS = ROOT / "local/phase2/downloads"


def pilots():
    """Cached pilot outputs, located from private scratch (no identifiers in code)."""
    first = (DOWNLOADS / ".smallest_gsm").read_text(encoding="utf-8").strip()
    out = {first: ROOT / "local/phase2/reconstruction-s02/run1"}
    for s in json.loads((DOWNLOADS / ".pilot_gsms").read_text(encoding="utf-8")):
        out[s] = ROOT / "local/phase2/coordinator-pilot" / s
    return out


HEAVY_GB = 3.0
THREAD_VARS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS")


def predicted_peak_gb(transcripts_bytes):
    """Linear fit to the five measured pilot peaks (0.93-2.80 GB); conservative intercept."""
    return 0.6 + 3.8 * transcripts_bytes / 1e9


def admissible(gb, running, budget_gb, max_jobs, heavy_gb=HEAVY_GB):
    if not running:
        return True
    if gb > heavy_gb or any(g > heavy_gb for g in running):
        return False
    return len(running) < max_jobs and sum(running) + gb <= budget_gb


def ready(out):
    log = Path(out) / "fetch.jsonl"
    if not log.exists():
        return {}
    have = {}
    for r in map(json.loads, log.read_text().splitlines()):
        have.setdefault(r["sample"], {})[r["kind"]] = r
    done = {s: k for s, k in have.items() if set(k) == {"transcripts", "he"}}
    for s, k in done.items():
        sums = Path(out) / "inputs" / s / "SHA256SUMS"
        text = "".join(f"{k[kind]['local_sha256']} *{k[kind]['name']}\n" for kind in ("he", "transcripts"))
        if not sums.exists() or sums.read_text(encoding="utf-8") != text:
            sums.write_text(text, encoding="utf-8")
    return done


def command(out, sample, files, dest):
    inputs = Path(out) / "inputs" / sample
    return [sys.executable, "-B", "-m", "phase2.feasibility.reconstruction.single_sample", "run",
            "--transcripts", str(inputs / files["transcripts"]["name"]),
            "--he", str(inputs / files["he"]["name"]), "--sha256sums", str(inputs / "SHA256SUMS"),
            "--panel", str(PANEL), "--donor-map", str(DONORS), "--sample", sample, "--out", str(dest)]


def run(out, pass_name, budget_gb, max_jobs, heavy_gb=HEAVY_GB, poll=20):
    out = Path(out)
    manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    samples = [e["sample"] for e in manifest["samples"]]
    status_path = out / f"{pass_name}.jsonl"
    finished = set()
    if status_path.exists():
        finished = {r["sample"] for r in map(json.loads, status_path.read_text().splitlines())}
    env = dict(os.environ, **{v: "1" for v in THREAD_VARS})
    running = {}
    t0 = time.perf_counter()
    with open(status_path, "a", encoding="utf-8") as log:
        while len(finished) < len(samples):
            avail = ready(out)
            todo = sorted(((s, predicted_peak_gb(avail[s]["transcripts"]["local_size"]))
                           for s in samples if s in avail and s not in finished and s not in running),
                          key=lambda t: -t[1])
            for s, gb in todo:
                if admissible(gb, [r[1] for r in running.values()], budget_gb, max_jobs, heavy_gb):
                    dest = out / pass_name / s
                    (out / pass_name).mkdir(parents=True, exist_ok=True)
                    fh = open(out / pass_name / f"{s}.log", "w")
                    proc = subprocess.Popen(command(out, s, avail[s], dest), cwd=ROOT, env=env,
                                            stdout=fh, stderr=subprocess.STDOUT)
                    running[s] = (proc, gb, time.perf_counter(), fh)
            time.sleep(poll if running or len(avail) < len(samples) else 0)
            for s, (proc, gb, start, fh) in list(running.items()):
                if proc.poll() is None:
                    continue
                fh.close()
                res = out / pass_name / s / "result.json"
                rec = dict(sample=s, exit=proc.returncode, predicted_gb=round(gb, 2),
                           wall_s=round(time.perf_counter() - start, 1), result=res.exists(),
                           concurrent=len(running))
                log.write(json.dumps(rec) + "\n")
                log.flush()
                print(json.dumps(rec), flush=True)
                finished.add(s)
                del running[s]
    print(json.dumps(dict(pass_name=pass_name, wall_s=round(time.perf_counter() - t0, 1))))


def compare_dirs(a, b):
    ra, rb = (json.loads((Path(d) / "result.json").read_text(encoding="utf-8")) for d in (a, b))
    ha, hb = ra.get("hashes", {}), rb.get("hashes", {})
    keys = ("X", "Y", "row_id", "genes", "shape_X", "shape_Y")
    same = {k: ha.get(k) is not None and ha.get(k) == hb.get(k) for k in keys}
    return dict(identical=same, passed=all(same.values()))


def replay(out):
    out = Path(out)
    manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    result = {}
    for e in manifest["samples"]:
        s = e["sample"]
        try:
            result[s] = compare_dirs(out / "run1" / s, out / "run2" / s)
        except FileNotFoundError as exc:
            result[s] = dict(passed=False, error=f"missing {Path(exc.filename).parent.name}")
    (out / "replay.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    print(json.dumps(dict(n=len(result), passed=sum(r["passed"] for r in result.values()))))


def regress(out):
    out = Path(out)
    result = {s: compare_dirs(d, out / "run1" / s) for s, d in pilots().items()}
    (out / "regress.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    print(json.dumps(dict(n=len(result), passed=sum(r["passed"] for r in result.values()))))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("run", "replay", "regress"))
    p.add_argument("out")
    p.add_argument("pass_name", nargs="?", default="run1")
    p.add_argument("--budget-gb", type=float, default=10.0)
    p.add_argument("--max-jobs", type=int, default=3)
    p.add_argument("--heavy-gb", type=float, default=HEAVY_GB,
                   help="jobs predicted above this run alone (local default 3 GB)")
    a = p.parse_args(argv)
    if a.action == "run":
        run(a.out, a.pass_name, a.budget_gb, a.max_jobs, a.heavy_gb)
    else:
        dict(replay=replay, regress=regress)[a.action](a.out)


if __name__ == "__main__":
    main()
