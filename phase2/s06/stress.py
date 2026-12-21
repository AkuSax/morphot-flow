"""Independent stress tests for local geometry. No image outcomes or model selection."""
import json
from pathlib import Path
import numpy as np
from .geometry.core import vote_field, confident, match, PARAMS


def run():
    rng = np.random.default_rng(62026)
    out = []
    for density in (20,50,100):
        side = 12
        tile = PARAMS["tile_um"]
        span = side*tile
        xy = rng.uniform(0,span,(density*side**2,2))
        matched = xy+rng.normal(0,1,xy.shape)
        random = rng.uniform(0,span,xy.shape)
        for dx in [0,3,5,6,8,10,15,20,None]:
            he = random if dx is None else matched+[dx,0]
            f = vote_field(xy,he,tile)
            use = confident(f)
            dist = np.linalg.norm(match(he,xy,10)[0],axis=1)
            n = int(use.sum())
            out.append(dict(density=density,shift=dx,n_all=side**2,
                            returned=len(use),confident=n,
                            confident_within5=int(np.count_nonzero(f["mag"][use]<=5)),
                            median_dx=float(np.median(f["dx"][use])) if n else None,
                            reciprocal_n=len(dist), reciprocal_within5=int(np.count_nonzero(dist<=5))))
    return out


if __name__=="__main__":
    res = run()
    Path(__file__).with_name("stress.json").write_text(json.dumps(res,indent=2)+"\n")
    for r in res:
        if r["density"]==50:
            print(r["shift"],r["confident"],r["confident_within5"],r["median_dx"],r["reciprocal_within5"],r["reciprocal_n"])
