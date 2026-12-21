"""s07 I: geometry-only burden by alternative. Reads frozen s06 P2 vote fields and coded metadata.
No RNA, no model output, no human answers. Writes coded counts only (no donor IDs).

Run: .\\run.ps1 python -B -m phase2.s07.alternatives.burden
"""
import json, hashlib
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
GEO = ROOT/"local/phase2/s06/geometry/samples"
OUT = Path(__file__).with_name("burden.json")
TILE = 54.4          # 256 px x 0.2125 um (phase2/b1/REPORT.md)
CENSOR = 9.5         # vote search ceiling region (ADVERSARIAL_REVIEW G4)


def loss(dx, dy, L):
    """Expected fraction of uniformly placed cells that change tile under a rigid local shift."""
    return 1-np.maximum(0,1-np.abs(dx)/L)*np.maximum(0,1-np.abs(dy)/L)


def main():
    status = {r["code"]: r for r in json.load(open(ROOT/"phase2/s06/cohorts.json"))["samples"]}
    from phase2.s06.audit.frame import tma5_rows, ORIGINAL_MANIFEST
    codes = json.load(open(ORIGINAL_MANIFEST.parent/"evidence_codes_private.json"))
    # same code mapping as phase2/s07/design_check.py; real donor IDs stay in memory
    b1 = {codes[s["sample"]]: s for s in json.load(open(ORIGINAL_MANIFEST))["samples"]}
    b1.update({f"extra{i}": r for i, r in enumerate(tma5_rows())})
    rows, hashes = [], {}
    for code in sorted(status):
        p = GEO/(code+".tiles.npz")
        hashes[code] = hashlib.sha256(p.read_bytes()).hexdigest()[:12]
        d = np.load(p)
        dx, dy = d["vote_dx"], d["vote_dy"]
        mag = np.hypot(dx, dy)
        meta = json.load(open(GEO/(code+".json")))
        donor = b1[code]["donor"]
        rows.append(dict(code=code, group=status[code]["group"], diagnosis=meta["diagnosis"],
            donor=donor, field=status[code]["field_status"], n=int(len(dx)),
            frac_gt5=round(float((mag > 5).mean()), 3),
            frac_censored=round(float(((np.abs(dx) >= CENSOR) | (np.abs(dy) >= CENSOR)).mean()), 3),
            reassign_54=round(float(loss(dx, dy, TILE).mean()), 4),
            reassign_54_p95=round(float(np.percentile(loss(dx, dy, TILE), 95)), 4),
            reassign_109=round(float(loss(dx, dy, 2*TILE).mean()), 4),
            reassign_218=round(float(loss(dx, dy, 4*TILE).mean()), 4)))
    # sanity check against code: B1 manifest order must match cohort codes' diagnoses
    for r in rows:
        if r["group"] in ("primary", "TMA5"):
            assert b1[r["code"]]["diagnosis"] == r["diagnosis"], r["code"]
    # donor eligibility (primary IPF/control only) under alternative screens
    def donors(pred):
        out = {}
        for r in rows:
            if r["group"] in ("primary", "TMA5") and r["diagnosis"] in ("IPF", "Control") and pred(r):
                out.setdefault(r["diagnosis"], set()).add(r["donor"])
        return {k: len(v) for k, v in sorted(out.items())}
    elig = {
        "all_candidates": donors(lambda r: True),
        "B1_only_all": donors(lambda r: r["group"] == "primary"),
        "local_screen_pass": donors(lambda r: r["field"] == "pass"),
        "reassign54_mean_le_0.05": donors(lambda r: r["reassign_54"] <= 0.05),
        "reassign54_mean_le_0.10": donors(lambda r: r["reassign_54"] <= 0.10),
        "reassign109_mean_le_0.05": donors(lambda r: r["reassign_109"] <= 0.05),
    }
    for r in rows:
        r.pop("donor")
    out = dict(note="Geometry proxy only. P2 vote magnitudes are unvalidated (G1), censored near 10 um (G4), "
                    "and have no null (G3). Noise inflates loss. Not TRE. Not an eligibility decision.",
               tile_um=TILE, tiles_sha12=hashes, eligibility_donor_counts=elig, samples=rows)
    OUT.write_text(json.dumps(out, indent=1))
    for k, v in elig.items():
        print(k, v)
    for r in rows:
        print(r["code"], r["group"], r["diagnosis"], r["field"], r["frac_gt5"], r["frac_censored"],
              r["reassign_54"], r["reassign_109"], r["reassign_218"])


if __name__ == "__main__":
    main()
