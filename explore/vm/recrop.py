"""Cut the 56 um crops of prepared sections again, from the images alone: cells and their pixel positions are already stored in ID.cells.npz.

python recrop.py CELLS_DIR OUT ID        HEST: needs HF_TOKEN_FILE. New sections: /tmp/manifest.json, as in newsec.py

Writes OUT/ID.56.npy like prep.py and compares the mean haematoxylin image of all crops with the one stored by prep.py.
"""
import json
import os
import sys
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

SIDE, UM = 448, .25


def image(i):
    if i.startswith("N") and not i.startswith("NCBI"):
        import fetch
        import newsec
        sys.argv = ["", "", i]                                            # newsec.py names its temporary files after the third word
        fetch.D.mkdir(parents=True, exist_ok=True)
        fetch.get(newsec.M[i]["he"])
        return newsec.image(i)
    from huggingface_hub import hf_hub_download
    return hf_hub_download("MahmoodLab/hest", f"wsis/{i}.tif", repo_type="dataset", token=Path(os.environ["HF_TOKEN_FILE"]).read_text().strip(), local_dir="/raw/hest")


def main(cells, out, i):
    import openslide
    from PIL import Image
    p = Path(out) / f"{i}.56.npy"
    if p.exists():
        return
    z, px = np.load(Path(cells) / f"{i}.cells.npz"), json.loads((Path(cells) / f"{i}.json").read_text())["px"]
    he, wsi, w, local = z["he"], str(image(i)), SIDE * UM / px, threading.local()
    a = np.lib.format.open_memmap(Path(out) / f"{i}.tmp.npy", "w+", np.uint8, (len(he), 224, 224, 3))

    def crop(k):
        if not hasattr(local, "s"):
            local.s = openslide.OpenSlide(wsi)
        x, y = he[k]
        r = np.asarray(local.s.read_region((int(round(x - w / 2)), int(round(y - w / 2))), 0, (int(round(w)),) * 2).convert("RGB").resize((SIDE, SIDE), Image.BICUBIC))
        a[k] = r[112:336, 112:336]
        return -np.log((r.astype(np.float32) + 1) / 256) @ np.array([0.65, 0.70, 0.29], np.float32)
    mean = np.zeros((SIDE, SIDE))
    with ThreadPoolExecutor(6) as ex:
        for j in range(0, len(he), 500):
            for o in ex.map(crop, range(j, min(j + 500, len(he)))):
                mean += o
    a.flush()
    worst = float(np.abs(mean / len(he) - z["mean_h"]).max())
    if worst > 1e-4:
        raise SystemExit(f"{i}: other pixels than before, {worst:.1e}")
    (Path(out) / f"{i}.tmp.npy").rename(p)
    if wsi.startswith("/raw/hest"):
        os.unlink(wsi)
    print(i, len(he), f"mean haematoxylin differs by at most {worst:.1e}", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:4])
