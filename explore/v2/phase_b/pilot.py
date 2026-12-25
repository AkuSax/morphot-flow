"""Local engineering run on complete NE08 only. No confirmation or gate decision."""
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from explore.v2.a3_calibration.run_benchmark import D, Public
from .compare import compare
from .windows import preflight


def run(out):
    start = perf_counter()
    pair = preflight(("NE08", "NG01"))
    section = pair["sections"][0]
    if section["id"] != "NE08" or not section["complete"]:
        raise ValueError(section["blockers"])
    with np.load(D.NEW / "x/NE08.cells.npz") as cells:
        locations = cells["um"]
    counts = sparse.load_npz(D.NEW / "x/NE08.counts.npz").tocsr()
    out.mkdir(parents=True, exist_ok=False)
    (out / "placement.json").write_text(json.dumps(pair, allow_nan=False))
    for backbone in ("lora", "frozen"):
        s = D.Section("NE08", backbone, rna=False)
        head = Public(s, backbone)
        z = s.full.astype(float)
        public = head(z)
        for half in range(2):
            result = compare(section["plan"], half, locations, counts, z, public, head.col, 20261224 + half)
            result.update(section="NE08", backbone=backbone, seed=20261224 + half,
                          elapsed_seconds=perf_counter() - start, panel=len(head.col))
            (out / f"{backbone}-{half}.json").write_text(json.dumps(result, allow_nan=False, indent=2))
            print(backbone, half, result["genes"], result["gain"],
                  sum(r["status"] == "failed" for r in result["records"]), flush=True)


if __name__ == "__main__":
    import sys
    with threadpool_limits(2):
        run(Path(sys.argv[1]))
