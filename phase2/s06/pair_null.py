"""Post hoc P2 negative control on the retained reciprocal-pair point sets."""
from .geometry.core import confident,vote_field,PARAMS
from .screen import LOCAL,HERE,read
import numpy as np
import json


def run():
    out={}
    for p in sorted((LOCAL/"s06/geometry/samples").glob("*.pairs.npz")):
        with np.load(p) as a:
            x=a["xe"].astype(float)
            h=x+a["d"]
        rec=[]
        for shift in [(0,0),(30,0),(-30,0),(0,30),(0,-30)]:
            v=vote_field(x,h,PARAMS["tile_um"],shift=shift)
            keep=confident(v)
            m=v["mag"][keep]
            rec.append(dict(shift=shift,returned=len(keep),high=int(keep.sum()),
                            within5=int((m<=5).sum()),median=float(np.median(m)) if len(m) else None))
        out[p.name.split(".")[0]]=rec
    assert set(out)==set(read(HERE/"status.json"))
    for a in (0,1):
        rows=[r for v in out.values() for r in (v[1:] if a else v[:1])]
        print(a,[sum(r[k] for r in rows) for k in ("returned","high","within5")])
    (HERE/"pair_null.json").write_text(json.dumps(out,indent=1)+"\n")


if __name__=="__main__":
    run()
