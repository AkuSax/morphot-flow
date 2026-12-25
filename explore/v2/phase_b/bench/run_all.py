"""Many sections in parallel within a memory limit. Each section and predictor is one process with its own threads.

PB=/data/b python -m explore.v2.phase_b.bench.run_all --out DIR [--cores 64] [--memory-gb 200] [--threads 2] [--ids NE08 NG01]

Longest first. A process starts only if its estimated memory fits beside the estimates of the running ones. Finished files are skipped by run.py.
"""
import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path


def estimate(cells, genes, nonzero):
    """Peak GB of one process: counts (12 bytes per nonzero while loading), float16 features, about 100 matrices of 512 x genes, base."""
    return 1.0 + (28 * nonzero + 2 * 1024 * cells) / 1e9 + 100 * 512 * genes * 8 / 1e9


def size(root, i):
    import numpy as np
    meta = json.loads((root / f"meta/{i}.json").read_text(encoding="utf-8"))
    with np.load(root / f"counts/{i}.npz") as z:
        n, g = (int(x) for x in z["shape"])
        nonzero = int(z["indptr"][-1])
    return dict(id=i, study=meta["study"], cells=n, genes=g, nonzero=nonzero, gb=estimate(n, g, nonzero), work=g * (4e3 + n / 100))


def main():
    from .gate import expected
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--out", required=True)
    a.add_argument("--cores", type=int, default=os.cpu_count())
    a.add_argument("--memory-gb", type=float, default=200)
    a.add_argument("--threads", type=int, default=1)
    a.add_argument("--ids", nargs="+")
    a.add_argument("--predictors", nargs="+", default=["lora", "frozen"])
    a.add_argument("run_options", nargs="*", help="after --, passed to run.py")
    q = a.parse_args()
    root, out = Path(os.environ["PB"]), Path(q.out)
    (out / "log").mkdir(parents=True, exist_ok=True)
    jobs, missing = [], []
    for i in q.ids or expected():
        try:
            s = size(root, i)
        except (OSError, KeyError, ValueError) as error:
            missing.append(i)
            print("MISSING", i, type(error).__name__, flush=True)
            continue
        jobs += [dict(s, p=p) for p in q.predictors]
    jobs.sort(key=lambda j: -j["work"])
    env = dict(os.environ, **{k: str(q.threads) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")})
    live, failed = [], []
    while jobs or live:
        for j in [j for j in live if j["proc"].poll() is not None]:
            live.remove(j)
            j["log"].close()
            if j["proc"].returncode:
                failed.append(f"{j['id']}.{j['p']}")
            print("done" if not j["proc"].returncode else "FAILED", j["id"], j["p"], f"{time.time() - j['start']:.0f} s", flush=True)
        used = sum(j["gb"] for j in live)
        for j in list(jobs):
            if (len(live) + 1) * q.threads > q.cores and live:
                break
            if used + j["gb"] > q.memory_gb and live:
                continue
            jobs.remove(j)
            log = open(out / f"log/{j['id']}.{j['p']}.txt", "w")
            j.update(log=log, start=time.time(), proc=subprocess.Popen([sys.executable, "-B", "-m", __package__ + ".run", j["id"], "--out", str(out), "--predictors", j["p"], "--threads", str(q.threads), *q.run_options],
                                                                      stdout=log, stderr=subprocess.STDOUT, env=env))
            live.append(j)
            used += j["gb"]
        time.sleep(1)
    print(json.dumps(dict(missing=missing, failed=failed)))
    return 1 if missing or failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
