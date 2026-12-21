"""Recompute anonymous overlay diagnostics from the two immutable packages."""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from .verify import panels, estimate
from phase2.s05.review_status import PACKAGES, check, LOCAL

HERE = Path(__file__).parent


def read(path):
    return json.loads(path.read_text())


def stats(rows):
    good = [r for r in rows if r["quality"] >= .2]
    d = np.array([r["distance"] for r in good])
    return dict(n=len(rows), resolved=len(good), abstain=len(rows)-len(good),
                within5=int((d <= 5).sum()),
                **({k:round(float(v),4) for k,v in zip(
                    ["mean","median","p90","p95","max","frac2","frac4","frac5","frac10"],
                    [d.mean(),*np.percentile(d,[50,90,95,100]),*[(d<=i).mean() for i in (2,4,5,10)]])}
                   if len(d) else {}))


def main():
    codes = read(LOCAL/"b1-s01/evidence_codes_private.json")
    b = read(LOCAL/"adapters-s04/preflight_report.json")["b1"]
    primary = [s for s in b["samples"] if s["is_primary"]]
    meta = {s["code"]:s["group"] for s in b["samples"]}
    counts = Counter(dict((s["donor_code"],s["group"]) for s in primary).values())
    assert set(codes.values()) == set(meta) and len(codes)==24
    assert len(primary)==15 and sum(s["v2"]["n_rows"] for s in primary)==28517
    assert (b["spatial_panel_len"], b["shared_panel_len"]) == (343,336)
    with (LOCAL/"s05/tma5_release_map.csv").open() as f:
        more = [r for r in csv.DictReader(f) if r["image"] and r["diagnosis"] in ("IPF","Control")]
    assert len({r["donor"] for r in more}) == 6
    meta.update({f"extra{i}":r["diagnosis"] for i,r in enumerate(more)})
    data = defaultdict(list)
    provenance = {}
    for label, args in PACKAGES.items():
        _, key, n = args
        provenance[label] = check(*args)
        entries = read(key)
        files = sorted((key.parent/"overlays").glob("*.png"))
        assert len(files)==12*n
        for path in files:
            name = entries[path.stem]["sample"]
            code = codes[name] if label=="original" else name
            x,y,q = estimate(*panels(path))
            data[code].append(dict(dx=x,dy=y,distance=float(np.hypot(x,y)),quality=q,
                                  sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    assert set(data)==set(meta) and all(len(rr)==12 for rr in data.values())
    out = LOCAL/"s06/local_screen"
    out.mkdir(parents=True,exist_ok=True)
    (out/"machine.json").write_text(json.dumps(data,indent=2))
    groups = {g:stats([r for k in data if meta[k]==g for r in data[k]]) for g in sorted(set(meta.values()))}
    whole = read(LOCAL/"s05/coord_probe/whole_check.json")
    fits = read(LOCAL/"s05/coord_probe/candidate_translations.json")
    report = dict(primary_donors=counts, extra=Counter(r["diagnosis"] for r in more),
                  nuclear_points=sum(w["nuclear_points"] for w in whole),
                  band_max_um=[w["max_axis_error_um"] for f in fits for w in f["bands"]],
                  human=provenance, groups=groups, total=stats(sum(data.values(),[])),
                  manifest=hashlib.sha256("".join(sorted(r["sha256"] for rr in data.values() for r in rr)).encode()).hexdigest(),
                  samples={k:dict(status="unverified",**stats(data[k])) for k in sorted(data)})
    (HERE/"screen.json").write_text(json.dumps(report,indent=2)+"\n")
    del report["samples"]
    print(report)


if __name__ == "__main__":
    main()
