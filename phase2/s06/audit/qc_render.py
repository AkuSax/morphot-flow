"""Practice and sentinel overlays from TMA5 nuclei that are NOT in the 360-overlay frame.

    python -B -m phase2.s06.audit.qc_render            # render once (refuses to overwrite)
    python -B -m phase2.s06.audit.qc_render practice   # rewrite practice.json text only

Reproduces the s05 candidate list (prepare_tma5.py: same origin, filters and pick), checks that
the 12 chosen centres equal the frozen key, and uses only unchosen candidates whose 30 um window
does not overlap any evaluation window. Uses coordinates and H&E pixels only; no gene identity.

Constructed truth (known by construction, not a registration claim):
  aligned     H&E and transcript windows share a centre      -> same nucleus at both centres
  displaced   H&E window shifted by 8-12 um                  -> correspondence fails 5 um rule
  mismatched  transcript window taken from a distant nucleus -> no correspondence
Practice items carry feedback; sentinels are hidden QC items scored only by the coordinator.
"""
from __future__ import annotations

import json
import secrets
from pathlib import Path

import numpy as np

from phase2.b1 import overlays
from phase2.feasibility.reconstruction import single_sample as ss
from phase2.s06.audit.frame import AUDIT_ROOT, PRIVATE, TMA5_KEY, tma5_rows

PX = 0.2125
HALF = overlays.WINDOW_UM / 2
PROBE = Path("local/phase2/s05/coord_probe")
SOURCES = (0, 1)            # TMA5 candidate indices used for QC material
PRACTICE = dict(aligned=3, displaced=3, mismatched=2)
SENTINEL = dict(displaced=4, mismatched=4)
TARGET = ("Target: the isolated, dominant dot cluster in the transcript panel and the H&E nucleus "
          "that matches it, found by comparing the pattern of neighbouring nuclei and clusters.")
LESSON = {
    "aligned": "This pair was NOT altered. The expected positions assume the published alignment is "
               "correct here; that is an assumption, not a verified answer. " + TARGET,
    "displaced": "Known alteration: the H&E panel was shifted by {d:.0f} um on top of the published "
                 "alignment, so the matching H&E nucleus is not where the transcripts are and the pair "
                 "should fail the 5 um rule. Matching by the neighbour pattern, not by the panel centre, "
                 "finds it; if you cannot, Uncertain is a good answer. " + TARGET,
    "mismatched": "Known alteration: the two panels come from different places, so no neighbour pattern "
                  "matches. Correct answer: Unusable (or Uncertain). Clicking the two centres would be "
                  "wrong. " + TARGET,
}
BASIS = {"aligned": "assumed_native_alignment", "displaced": "known_injection", "mismatched": "known_injection"}


def candidates(i: int, fit: dict):
    """Candidate centres for TMA5 index i, exactly as prepare_tma5.prepare computed them."""
    with np.load(PROBE / f"{i}.nuclear.npz") as data:
        xy, ids = data["xy"].astype(float), data["groups"]
    xy = xy - np.asarray(fit["origin_um"])
    with __import__("gzip").open(PROBE / f"{i}.tif.gz", "rb") as f:
        hdr = ss.parse_tiff_header(f.read(65536))
    extent = np.array([hdr["width"], hdr["height"]]) * PX
    pts = ss.landmark_candidates(xy[:, 0], xy[:, 1], ids, ids >= 0, 20, 15., extent, 20., 60)
    return xy, pts, overlays.pick(pts, 12), extent


def verify_chosen(i: int, pts, chosen) -> None:
    key = json.loads(TMA5_KEY.read_text(encoding="utf-8"))
    frozen = sorted(tuple(np.round(v["centre_um"], 6)) for v in key.values()
                    if v.get("sample") == f"extra{i}")
    mine = sorted(tuple(np.round(pts[j], 6)) for j in chosen)
    if frozen != mine:
        raise ValueError(f"TMA5 {i}: candidate reconstruction differs from the frozen key")


def free_pool(pts, chosen, extent) -> list[int]:
    """Unchosen candidates whose window (plus a 12 um shift margin) misses every evaluation window."""
    ev = pts[chosen]
    keep = []
    for j in range(len(pts)):
        if j in set(chosen.tolist()):
            continue
        far = (np.abs(ev - pts[j]).max(axis=1) > 2 * HALF + 12).all()
        inside = ((pts[j] - HALF - 12 >= 0) & (pts[j] + HALF + 12 < extent)).all()
        if far and inside:
            keep.append(j)
    return keep


def he_reference(crop) -> list[float] | None:
    """Haematoxylin centroid near the window centre (um), used only for practice feedback."""
    c = ss.nucleus_centroid(crop, (crop.shape[1] / 2, crop.shape[0] / 2), 4.0 / PX)
    return None if c is None else [float(c[0] * PX), float(c[1] * PX)]


def plan(rng, pool, n_by_kind, pts):
    """Assign kinds and shifts to pool members; mismatched items also take a distant partner."""
    pool = list(rng.permutation(pool))
    items = []
    for kind, n in n_by_kind.items():
        for _ in range(n):
            j = int(pool.pop())
            shift = np.zeros(2)
            partner = None
            if kind == "displaced":
                ang, d = rng.uniform(0, 2 * np.pi), rng.uniform(8, 12)
                shift = np.array([np.cos(ang), np.sin(ang)]) * d
            if kind == "mismatched":
                partner = int(max(pool, key=lambda k: np.abs(pts[k] - pts[j]).max()))
                pool.remove(partner)
            items.append(dict(kind=kind, j=j, shift=shift, partner=partner))
    return items


def render_set(i, fit, n_by_kind, rng, out_dir: Path, tag: str) -> list[dict]:
    xy, pts, chosen, extent = candidates(i, fit)
    verify_chosen(i, pts, chosen)
    pool = free_pool(pts, chosen, extent)
    need = sum(n_by_kind.values()) + n_by_kind.get("mismatched", 0)
    if len(pool) < need + 4:
        raise ValueError(f"TMA5 {i}: only {len(pool)} free candidates")
    items = plan(rng, pool, n_by_kind, pts)
    boxes = {k: overlays.window_px(pts[it["j"]] + it["shift"], PX) for k, it in enumerate(items)}
    crops = overlays.crops_from_tiff(PROBE / f"{i}.tif.gz", boxes)
    out = []
    for k, it in enumerate(items):
        tx_centre = pts[it["partner"] if it["kind"] == "mismatched" else it["j"]]
        near = xy[(np.abs(xy - tx_centre) <= HALF).all(axis=1)]
        ref = he_reference(crops[k])
        code = f"{tag}{secrets.token_hex(4)}"
        overlays.render(out_dir / f"{code}.png", crops[k], near, tx_centre, PX)
        truth = dict(kind=it["kind"], tolerance_um=5.0, he_um=None, tx_um=None, shift_um=None)
        if it["kind"] != "mismatched":
            truth["tx_um"] = [HALF, HALF]
            # The nucleus at the transcript centre sits at (centre - shift) in the H&E panel.
            truth["he_um"] = [HALF - it["shift"][0], HALF - it["shift"][1]]
            truth["shift_um"] = [float(it["shift"][0]), float(it["shift"][1])]
        out.append(dict(item=code, source=f"extra{i}", candidate=it["j"], partner=it["partner"],
                        he_reference_um=ref, truth=truth))
    return out


def write_practice(practice: list[dict], order: list[str]) -> None:
    """Public tutorial file. Feedback basis distinguishes assumed native alignment from known
    injected alterations; aligned items never claim a verified answer."""
    by_item = {p["item"]: p for p in practice}
    items = []
    for code in order:
        p = by_item[code]
        t = p["truth"]
        lesson = LESSON[t["kind"]].format(d=float(np.hypot(*(t["shift_um"] or [0, 0]))))
        items.append(dict(item=code, png=f"practice/{code}.png", lesson=lesson,
                          truth=dict(kind="unusable" if t["kind"] == "mismatched" else "usable",
                                     construction=t["kind"], basis=BASIS[t["kind"]],
                                     he_um=t["he_um"], tx_um=t["tx_um"], tolerance_um=5.0,
                                     injected_shift_um=t["shift_um"] if t["kind"] == "displaced" else None)))
    (AUDIT_ROOT / "practice" / "practice.json").write_text(json.dumps(dict(
        schema="s06.practice.v1",
        note="Constructed from TMA5 nuclei outside the 360 evaluation overlays. Aligned items assume "
             "the published alignment; displaced and mismatched items are known alterations.",
        items=items), indent=1), encoding="utf-8")


def rewrite_practice() -> None:
    """Regenerate practice.json text from the private record without re-rendering pixels."""
    private = json.loads((PRIVATE / "sentinels.json").read_text(encoding="utf-8"))
    write_practice(private["practice"], teaching_order(private["practice"]))


def teaching_order(practice: list[dict]) -> list[str]:
    """Unaltered example first, then kinds interleaved (practice is not evaluation)."""
    queues = {k: [p["item"] for p in practice if p["truth"]["kind"] == k]
              for k in ("aligned", "displaced", "mismatched")}
    order = []
    while any(queues.values()):
        for k in ("aligned", "displaced", "mismatched"):
            if queues[k]:
                order.append(queues[k].pop(0))
    return order


def main(seed: int | None = None) -> None:
    seed = secrets.randbits(32) if seed is None else seed
    rng = np.random.default_rng(seed)
    fits = json.loads((PROBE / "candidate_translations.json").read_text(encoding="utf-8"))
    rows = tma5_rows()
    for i in SOURCES:
        if rows[i]["accession"] != fits[i]["accession"]:
            raise ValueError("TMA5 map and fits disagree")
    pdir, sdir = AUDIT_ROOT / "practice", PRIVATE / "sentinels"
    if (pdir / "practice.json").exists() or (PRIVATE / "sentinels.json").exists():
        raise FileExistsError("QC material exists; keep it (delete deliberately to rebuild)")
    pdir.mkdir(parents=True, exist_ok=True)
    sdir.mkdir(parents=True, exist_ok=True)
    practice = render_set(SOURCES[0], fits[SOURCES[0]], PRACTICE, rng, pdir, "p")
    sentinels = render_set(SOURCES[1], fits[SOURCES[1]], SENTINEL, rng, sdir, "s")
    write_practice(practice, teaching_order(practice))
    (PRIVATE / "sentinels.json").write_text(json.dumps(dict(
        schema="s06.sentinels.v1", seed=seed, sources=[f"extra{i}" for i in SOURCES],
        practice=practice, sentinels=sentinels), indent=1, default=float), encoding="utf-8")
    print(f"practice {len(practice)}, sentinels {len(sentinels)}, seed recorded privately")


if __name__ == "__main__":
    import sys
    rewrite_practice() if sys.argv[1:] == ["practice"] else main()
