"""Section-level means of the region experiment (H22 and its follow-up), read from the stored run archives. Needed once.

.\\run.ps1 python explore/v2/a6_protocol/section_contrasts.py

Writes section_contrasts.json: for every external and HEST section the noise-corrected correlation of each arm, averaged over genes and
halves. Archives are read in memory and never unpacked to disk. The study means rebuilt from it must equal H22.json, or the script stops.
"""
import io
import json
import tarfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RUNS = ROOT / "local/explore/runs23dec"
ARMS = ("4x75|chosen", "4x75|identity", "4x75|random", "4x75|s2omics", "4x75|mix", "4x75|matched", "public", "within", "mix_target", "mix_target_apart", "chosen_apart", "s2omics_apart", "random_apart")
WANT = {"method_runs.tgz": {"w/r6": "hest", "w/r_new": "new"}, "last_runs.tar": {"w/rules_hest": "hest", "w/rules_new": "new"}}


def main():
    man = {m["id"]: m for m in json.loads((ROOT / "explore/vm/new_manifest.json").read_text())}
    rec = {}
    for name, folders in WANT.items():
        with tarfile.open(RUNS / name, "r|*") as tar:
            for m in tar:
                p = Path(m.name.lstrip("/"))
                kind = folders.get(p.parent.as_posix())
                if kind is None or p.suffix != ".npz" or ".tmp" in p.name:
                    continue
                assert "GSE250346" not in m.name
                with np.load(io.BytesIO(tar.extractfile(m).read())) as z:
                    r = rec.setdefault(p.stem, dict(kind=kind, unit=str(z["unit"]), patient=str(z["patient"]), arms={}))
                    for h in "01":
                        if f"{h}|genes" not in z:
                            continue
                        rel = np.sqrt(z[f"{h}|rel"])
                        for k in z.files:
                            a = k[4:]
                            if k.startswith(f"{h}|r|") and a in ARMS:
                                v = (z[k] / rel).mean(1)
                                for j, c in enumerate(("both", "ridge")[:len(v)]):
                                    r["arms"].setdefault(f"{a}|{c}", []).append(float(v[j]))
    for i, r in rec.items():
        r["halves"] = max(len(v) for v in r["arms"].values())
        r["arms"] = {a: float(np.mean(v)) for a, v in sorted(r["arms"].items())}
        if r["kind"] == "new":
            he = json.dumps(man[i]["he"]).split("/")[-1].strip('"]').split('"')[-1].strip()
            r["slide"] = he.split("_")[-1] if "SSc" in he else he
            r["donor_stated"] = man[i]["donor"] is not None
    # check against the frozen result: halves, sections, donors, studies
    ref, worst = json.loads((ROOT / "explore/results/H22.json").read_text())["metrics"]["by_study"], 0.
    for a in ("4x75|chosen|both", "4x75|random|both", "4x75|identity|ridge", "4x75|s2omics|both", "public|both", "within|both"):
        for u, v in ref[a].items():
            d = {}
            for r in rec.values():
                if r["unit"] == u:
                    d.setdefault(r["patient"], []).append(r["arms"][a])
            worst = max(worst, abs(np.mean([np.mean(x) for x in d.values()]) - v))
    if worst > 1e-9:
        raise SystemExit(f"study means differ from H22.json by {worst}")
    (HERE / "section_contrasts.json").write_text(json.dumps(dict(check_max_diff_to_H22=worst, sections=dict(sorted(rec.items()))), indent=1))
    print("sections", len(rec), "largest difference to H22", worst)


if __name__ == "__main__":
    main()
