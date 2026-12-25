"""Build the remote (claude.ai artifact) copy of the s06 overlay audit.

Writes ``local/phase2/s06/mobile/remote/`` (git-ignored):
  index.html     the phone page (phase2/s06/mobile/remote.html)
  manifest.json  queue items (item + png only), panel geometry, practice items, queue hashes
  overlays/*.png, practice/*.png   re-encoded copies (pixels asserted identical, no metadata)

Only what the reviewer already sees is copied: blinded item codes and pixels. Keys, seeds, sentinel
records and anything under private/ are never read. Answers come back through import_remote.py.

    .\\run.ps1 python -B -m phase2.s06.mobile.build_remote
"""
from __future__ import annotations

import hashlib
import json
import shutil
from collections import Counter
from pathlib import Path

from PIL import Image, ImageChops

from phase2.production.registration.gui import detect_panel_boxes
from phase2.s06.ui.session import ASSUMPTION_NOTE, DEFAULT_ROOT, guard_path, load_practice, load_queue

HERE = Path(__file__).resolve().parent
OUT = DEFAULT_ROOT.parent / "mobile" / "remote"
UI = "s06-artifact-0.1.0"


def reencode(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    with Image.open(src) as im:
        rgb = im.convert("RGB")
    rgb.save(dst, format="PNG", optimize=True)
    with Image.open(dst) as back:
        if ImageChops.difference(rgb, back.convert("RGB")).getbbox() is not None:
            raise RuntimeError(f"re-encoded pixels differ for {src.name}")


def geometry(path: Path) -> dict:
    g = detect_panel_boxes(path)
    return {"he": [g.he_panel.x0, g.he_panel.y0, g.he_panel.x1, g.he_panel.y1],
            "tx": [g.tx_panel.x0, g.tx_panel.y0, g.tx_panel.x1, g.tx_panel.y1]}


def main() -> int:
    root = DEFAULT_ROOT.resolve()
    if OUT.exists():
        shutil.rmtree(OUT)
    modes, geoms = {}, {}
    for mode in ("reduced", "full"):
        q = load_queue(root, mode, verify=False)
        path = guard_path(root, f"queue_{mode}.json")
        modes[mode] = {"sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "window_um": q.window_um,
                       "items": [{"item": it.item, "png": it.png} for it in q.items]}
        for it in q.items:
            src = guard_path(root, it.png)
            reencode(src, OUT / it.png)
            geoms[it.png] = geometry(src)
    practice = []
    for p in load_practice(root):
        src = guard_path(root, p.png)
        reencode(src, OUT / p.png)
        geoms[p.png] = geometry(src)
        t = p.truth
        practice.append({"item": p.item, "png": p.png, "lesson": p.lesson, "truth": {
            "kind": t.kind, "construction": t.construction, "basis": t.basis,
            "he_um": list(t.he_um) if t.he_um else None, "tx_um": list(t.tx_um) if t.tx_um else None,
            "tolerance_um": t.tolerance_um}})
    default = json.loads(Counter(json.dumps(g) for g in geoms.values()).most_common(1)[0][0])
    manifest = {"ui": UI, "window_um": 30.0, "geom": default,
                "geom_override": {k: v for k, v in geoms.items() if v != default},
                "modes": modes, "practice": practice, "assumption_note": ASSUMPTION_NOTE}
    (OUT / "manifest.json").write_text(json.dumps(manifest, separators=(",", ":")), encoding="utf-8")
    shutil.copy(HERE / "remote.html", OUT / "index.html")
    n = len(list(OUT.rglob("*.png")))
    size = sum(f.stat().st_size for f in OUT.rglob("*") if f.is_file())
    print(f"wrote {OUT} : {n} png, {size / 1e6:.1f} MB, {len(manifest['geom_override'])} non-default geometries")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
