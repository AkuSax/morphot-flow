"""One tar with the code and the small files that the cloud machine needs. No credentials, no section data.

python -m explore.v2.phase_b.bench.pack OUT.tar        unpack at the repository root of the machine
"""
import hashlib
import io
import json
import sys
import tarfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[4]
B = "explore/v2/phase_b"
CODE = [f"{B}/bench/{f}.py" for f in ("data", "place", "fit", "run", "run_all", "gate", "pack", "test_bench", "check_ne08")] + [
    f"{B}/{f}" for f in ("windows.py", "acquired.py", "compare.py", "SPEC.md", "PLAN.md")] + [
    "explore/__init__.py", "explore/v2/a2_physical_roi/selector.py", "explore/v2/a3_calibration/calibrator.py", "explore/v2/a1_data_audit/manifest.json"]
OPTIONAL = [f"{B}/audit/links.csv", *(f"local/review/ne08-b1/{p}-{h}.json" for p in ("lora", "frozen") for h in (0, 1))]
HEADS = [f"{B}/bench/heads/{p}.npz" for p in ("frozen", "lora")]           # written here from cache/W_new.npz and data/gpu/head.npz: W and genes


def pack(out):
    from . import data
    files = {f: (ROOT / f).read_bytes() for f in CODE}
    files.update({f: (ROOT / f).read_bytes() for f in OPTIONAL if (ROOT / f).exists()})
    for f, p in zip(HEADS, ("frozen", "lora")):
        W, genes = data.head(p)
        b = io.BytesIO()
        np.savez(b, W=W, genes=genes)
        files[f] = b.getvalue()
    files[f"{B}/bench/PACK.json"] = json.dumps({f: hashlib.sha256(b).hexdigest() for f, b in files.items()}, indent=1).encode()
    with tarfile.open(out, "w") as t:
        for f, b in files.items():
            m = tarfile.TarInfo(f)
            m.size, m.mode = len(b), 0o644
            t.addfile(m, io.BytesIO(b))
    return {f: len(b) for f, b in files.items()}


if __name__ == "__main__":
    for f, n in pack(sys.argv[1]).items():
        print(f"{n / 2 ** 20:8.2f} MB  {f}")
