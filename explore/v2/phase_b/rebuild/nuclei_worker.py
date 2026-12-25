"""Nuclei per tile from the H&E alone: StarDist 2D_versatile_he at 0.5 um per pixel, over every block that touches a tissue tile.

Blocks of 1,024 model pixels do not overlap; each is read with 64 pixels of context and keeps only the nuclei whose centre lies in its own core,
so a nucleus is counted once. It then goes to the 56 um tile that holds its centre. One intensity normalisation (1 and 99.8 percentile) per image.
No assay data are read.
"""
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import common as C
import queue_

MPP, CORE, PAD = .5, 1024, 64


def handle(model, job):
    import openslide
    from PIL import Image
    i, px = job["id"], job["px"]
    path = C.local(job["image"])
    s = openslide.OpenSlide(path)
    W, H = s.dimensions
    w, big, xs, ys = C.lattice(px, W, H)
    he = np.load(C.WORK / f"tiles/{i}.npz")["he"]
    ix, iy = np.rint((he[:, 0] - big) / w).astype(int), np.rint((he[:, 1] - big) / w).astype(int)
    f = MPP / px                                                       # image pixels per model pixel
    core, side = CORE * f, CORE + 2 * PAD
    blocks = set()
    for x, y in he:
        for bx in range(int((x - w / 2) // core), int((x + w / 2) // core) + 1):
            for by in range(int((y - w / 2) // core), int((y + w / 2) // core) + 1):
                blocks.add((by, bx))
    blocks = sorted(blocks)

    def read(b):
        by, bx = b
        x0, y0 = int(round(bx * core - PAD * f)), int(round(by * core - PAD * f))
        z = openslide.OpenSlide(path)
        a = np.asarray(z.read_region((x0, y0), 0, (int(round(side * f)),) * 2))
        a = np.where(a[..., 3:] > 0, a[..., :3], 255).astype(np.uint8)
        return x0, y0, np.asarray(Image.fromarray(a).resize((side, side), Image.BOX if f >= 1 else Image.BILINEAR))

    some = [blocks[k] for k in np.random.default_rng(0).permutation(len(blocks))[:100]]
    with ThreadPoolExecutor(10) as ex:
        sample = np.concatenate([a[::8, ::8].reshape(-1, 3) for _, _, a in ex.map(read, some)])
        lo, hi = np.percentile(sample, (1, 99.8))
        count, total, sizes = np.zeros((len(ys), len(xs)), np.int32), 0, []
        for a in range(0, len(blocks), 40):
            for x0, y0, img in ex.map(read, blocks[a:a + 40]):
                if img.min() > 235:                                    # blank glass
                    continue
                x = (img.astype(np.float32) - lo) / (hi - lo + 1e-20)
                _, d = model.predict_instances(x, n_tiles=(1, 1, 1), show_tile_progress=False)
                p = np.asarray(d["points"], float).reshape(-1, 2)
                p = p[(p >= PAD).all(1) & (p < PAD + CORE).all(1)]
                X, Y = x0 + (p[:, 1] + .5) * f, y0 + (p[:, 0] + .5) * f
                jx, jy = np.floor((X - big) / w + .5).astype(int), np.floor((Y - big) / w + .5).astype(int)
                ok = (jx >= 0) & (jy >= 0) & (jx < len(xs)) & (jy < len(ys))
                np.add.at(count, (jy[ok], jx[ok]), 1)
                total += len(p)
    n = count[iy, ix]
    C.savez(C.WORK / f"nuclei/{i}.npz", nuclei=n.astype(np.int32), detected=total, blocks=len(blocks), norm=np.array([lo, hi]))
    return dict(detected=int(total), in_tiles=int(n.sum()), blocks=len(blocks))


if __name__ == "__main__":
    import tensorflow as tf
    for g in tf.config.list_physical_devices("GPU"):
        tf.config.experimental.set_memory_growth(g, True)
    if not tf.config.list_physical_devices("GPU"):
        raise SystemExit("TensorFlow sees no GPU")
    from stardist.models import StarDist2D
    model = StarDist2D.from_pretrained("2D_versatile_he")
    queue_.serve({"nuclei"}, lambda job: handle(model, job))
