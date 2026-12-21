"""The fixed 360-overlay audit frame (24 original + 6 TMA5 samples x 12). Private metadata only.

Reads the frozen s01/s05 overlay keys; never writes to them. Sample, donor, array and diagnosis
stay in memory or under local/phase2/s06/coordinator_keys/ and never reach a reviewer.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

ORIGINAL_KEY = Path("local/phase2/b1-s01/vm/overlay_key.json")
ORIGINAL_PNG = Path("local/phase2/b1-s01/vm/overlays")
ORIGINAL_MANIFEST = Path("local/phase2/b1-s01/manifest.json")
TMA5_KEY = Path("local/phase2/s05/tma5_review/overlay_key.json")
TMA5_PNG = Path("local/phase2/s05/tma5_review/overlays")
TMA5_MAP = Path("local/phase2/s05/tma5_release_map.csv")

AUDIT_ROOT = Path("local/phase2/s06/audit")
PRIVATE = AUDIT_ROOT.parent / "coordinator_keys"


def private_dir(root):
    return PRIVATE if Path(root).resolve()==AUDIT_ROOT.resolve() else Path(root)/"private"


def tma5_rows(path: Path = TMA5_MAP) -> list[dict]:
    """The six imaged IPF/control TMA5 rows, in prepare_tma5.py order (extra0..extra5)."""
    with path.open(encoding="utf-8") as f:
        rows = [r for r in csv.DictReader(f) if r["image"] and r["diagnosis"] in ("IPF", "Control")]
    if len(rows) != 6:
        raise ValueError("expected six TMA5 candidates")
    return rows


def load_frame() -> list[dict]:
    """One record per overlay: code, png, sample, cohort, donor, array, diagnosis, primary."""
    meta = {s["sample"]: s for s in json.loads(ORIGINAL_MANIFEST.read_text(encoding="utf-8"))["samples"]}
    extra = {f"extra{i}": r for i, r in enumerate(tma5_rows())}
    frame = []
    for key_path, png_dir, cohort in ((ORIGINAL_KEY, ORIGINAL_PNG, "original"),
                                      (TMA5_KEY, TMA5_PNG, "tma5")):
        key = json.loads(key_path.read_text(encoding="utf-8"))
        for code, v in sorted(key.items()):
            if "sample" not in v:
                continue
            if cohort == "original":
                m = meta[v["sample"]]
                sample, donor, array, dx = v["sample"], m["donor"], f"TMA{m['tma']}", m["diagnosis"]
            else:
                r = extra[v["sample"]]
                sample, donor, array, dx = r["accession"], r["donor"], "TMA5", r["diagnosis"]
            png = png_dir / f"{code}.png"
            if not png.exists():
                raise FileNotFoundError(png)
            frame.append(dict(code=code, png=str(png), sample=sample, cohort=cohort, donor=donor,
                              array=array, diagnosis=dx, primary=dx in ("IPF", "Control"),
                              landmark_row=v["landmark_row"], centre_um=list(v["centre_um"])))
    check_frame(frame)
    return frame


SOURCE_SAMPLE = re.compile(r"^GSM(7990|8505)\d{3}$")    # GSE250346 TMA1-5 only
FRAME_ARRAYS = {"TMA1", "TMA2", "TMA3", "TMA4", "TMA5"}


def check_frame(frame: list[dict]) -> None:
    """30 x 12 overlays from GSE250346 only. The Swedish cohort (S-BSST1410, Visium) can never
    enter: every sample must be a GSE250346 GSM accession on TMA1-5 and every donor must come
    from the B1 manifest or the TMA5 release map."""
    allowed = {s["donor"] for s in json.loads(ORIGINAL_MANIFEST.read_text(encoding="utf-8"))["samples"]} \
        | {r["donor"] for r in tma5_rows()} if ORIGINAL_MANIFEST.exists() else None
    for r in frame:
        if not SOURCE_SAMPLE.match(r["sample"]) or r["array"] not in FRAME_ARRAYS:
            raise ValueError(f"sample outside GSE250346 TMA1-5 in the audit frame: {r['sample']}")
        if allowed is not None and r["donor"] not in allowed:
            raise ValueError(f"donor not in the B1 manifest or TMA5 map: {r['donor']}")
    by_sample: dict[str, int] = {}
    for r in frame:
        by_sample[r["sample"]] = by_sample.get(r["sample"], 0) + 1
    if len(frame) != 360 or len(by_sample) != 30 or set(by_sample.values()) != {12}:
        raise ValueError(f"frame is not 30 x 12: {len(frame)} overlays, {len(by_sample)} samples")
    if len({r["code"] for r in frame}) != 360:
        raise ValueError("duplicate overlay codes")

