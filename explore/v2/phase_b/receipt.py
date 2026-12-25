"""Check the saved NE08 pilot and fingerprint the code used for local review."""
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def verify(folder):
    report = read(folder / "placement.json")
    first, second = report["sections"]
    if first["id"] != "NE08" or not first["complete"] or second["id"] != "NG01":
        raise ValueError("unexpected placement input")
    summary = {}
    for model in ("lora", "frozen"):
        diffs, raw, states = [], [], Counter()
        invalid_folds = 0
        for h in range(2):
            result = read(folder / f"{model}-{h}.json")
            v, *draws = result["records"]
            expected = first["cell_cache"]["yields"][h]
            if (result["half"], result["section"], result["backbone"]) != (h, "NE08", model):
                raise ValueError("wrong input")
            if v["arm"] != "vopt" or v["cells"] != expected["vopt"] or len(draws) != 20:
                raise ValueError("incomplete comparison")
            for i, r in enumerate(draws):
                if (r["arm"], r["draw"], r["cells"]) != ("random", i + 1, expected["random"][i]):
                    raise ValueError("draw mismatch")
            for r in result["records"]:
                states[r["status"]] += 1
                invalid_folds += len(r["failures"])
                if r["status"] == "failed" and r["corrected"] != result["public"]["corrected"]:
                    raise ValueError("fallback differs from public")
            diffs.append(v["corrected"] - mean(d["corrected"] for d in draws))
            raw.append(v["raw"] - mean(d["raw"] for d in draws))
            if not math.isclose(diffs[-1], result["gain"], abs_tol=1e-12, rel_tol=0):
                raise ValueError("saved gain mismatch")
        summary[model] = dict(corrected=mean(diffs), raw=mean(raw), directions=diffs,
                              states=states, failed_folds=invalid_folds)
    code = [*HERE.glob("*.py"), *HERE.glob("*.md"), *HERE.parent.glob("review/*.py"),
            *HERE.parent.glob("review/*.json"), HERE.parent / "a2_physical_roi/selector.py",
            *HERE.parent.glob("a3_calibration/*.py")]
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    return dict(scope="NE08 retrospective only", summary=summary, blockers=second["blockers"],
                code={str(p.relative_to(ROOT)): sha(p) for p in sorted(code)},
                artifacts={p.name: sha(p) for p in sorted(folder.glob("*.json")) if p.name != "receipt.json"})


if __name__ == "__main__":
    print(json.dumps(verify(Path(sys.argv[1])), indent=2, allow_nan=False))
