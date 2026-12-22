"""H19: which new sections are scored. Blind to accuracy; every section gets a line with its numbers and reasons.

python gate.py MANIFEST NEW_RAW NEW_DATA QC.json OUT.json
NEW_RAW/ID/verify.json, align.json from newsec.py; NEW_DATA/ID.json, ID.cells.npz from prep.py; QC.json from qc_blocks.py NEW_DATA
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

RULES = dict(attempted=25, matched=.60, within_3um=.90, px=.55, offset=2.0, contrast=.20, block_median=2.0, spread=1000)


def judge(v, a, q, spread, segmented):
    """Reasons to exclude. A missing or non-finite number excludes."""
    if not segmented:
        return ["no published cell segmentation"]
    if v is None or a is None or q is None:
        return ["not processed"]
    bad, f = [], lambda x: x is not None and np.isfinite(x)
    if v["attempted"] < RULES["attempted"]:
        bad.append("fewer than 25 windows")
    if not f(v["within_3um"]) or v["matched"] < RULES["matched"] * v["attempted"] or v["within_3um"] < RULES["within_3um"]:
        bad.append("image and nuclei do not match")
    if not f(a["mpp"]) or a["mpp"] > RULES["px"]:
        bad.append("pixel over 0.55 um")
    if not f(q["offset"]) or q["offset"] > RULES["offset"] or not f(q["contrast"]) or q["contrast"] < RULES["contrast"]:
        bad.append("nuclei not centred in the crops")
    if not q["blocks"] or not f(q["block_median"]) or q["block_median"] > RULES["block_median"]:
        bad.append("tissue blocks shifted")
    if spread < RULES["spread"]:
        bad.append("fewer than 1,000 spread cells")
    return bad


def main(manifest, raw, data, qc, out):
    raw, data = Path(raw), Path(data)
    Q = {q["id"]: q for q in json.loads(Path(qc).read_text())}
    get = lambda p: json.loads(p.read_text()) if p.exists() else None
    lines = []
    for m in json.loads(Path(manifest).read_text()):
        i = m["id"]
        v, a, d = get(raw / i / "verify.json"), get(raw / i / "align.json"), get(data / f"{i}.json")
        spread = int((~np.load(data / f"{i}.cells.npz")["dense"]).sum()) if d else 0
        q = Q.get(i)
        seg = not i.startswith("NA")                    # S-BIAD1600 deposits transcripts and images, no cells
        bad = judge(v, a, q, spread, seg)
        lines.append(dict(id=i, study=m["study"], donor=m["donor"], organ=m["organ"], map=m["align"] if m["align"] == "auto" else "published", keep=not bad, reasons=bad,
                          spread=spread, genes=d and d["genes"], cells=d and d["n_cells"], mpp=a and a["mpp"], **{k: v and v[k] for k in ("attempted", "matched", "within_3um", "median_um")},
                          **{k: q and q[k] for k in ("offset", "contrast", "blocks", "block_median")}))
    keep = [x["id"] for x in lines if x["keep"]]
    Path(out).write_text(json.dumps(dict(rules=RULES, manifest=hashlib.sha256(Path(manifest).read_bytes()).hexdigest(), keep=keep, lines=lines), indent=1))
    for x in lines:
        print(x["id"], x["study"][:28], "KEEP" if x["keep"] else x["reasons"], {k: round(x[k], 2) for k in ("mpp", "matched", "within_3um", "offset", "contrast", "block_median") if x[k] is not None}, x["spread"])
    print(len(keep), "sections,", len({x["study"] for x in lines if x["keep"]}), "studies")


if __name__ == "__main__":
    main(*sys.argv[1:6])
