"""Fixed-frame, within-sample specificity check. No peak search."""
import json
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter
from .screen import HERE, LOCAL, PACKAGES, read
from .verify import panels


def fields(path):
    left, right, _ = panels(path)
    def reduce(a):
        return np.asarray(Image.fromarray(a).resize((100,100),Image.Resampling.BOX),float)
    h = -np.log((reduce(left)[:,:,0]+1)/256)
    d = 1-reduce(right)[:,:,0]/255
    return gaussian_filter(h,3), gaussian_filter(d,3)


def compare(h,d,mask):
    def normalized(a):
        x = a[:,mask]
        x = x-x.mean(axis=1,keepdims=True)
        return x/np.maximum(1e-10,np.linalg.norm(x,axis=1,keepdims=True))
    scores = normalized(h) @ normalized(d).T
    native = scores.diagonal()
    other = scores[~np.eye(len(h),dtype=bool)].reshape(len(h),-1)
    return dict(native=round(float(native.mean()),5), mismatch=round(float(other.mean()),5),
                wins=int((native[:,None]>other).sum()), pairs=other.size)


def main():
    codes = read(LOCAL/"b1-s01/evidence_codes_private.json")
    y,x = np.mgrid[:100,:100]-49.5
    r = np.hypot(y,x)*.297
    results = {}
    for _,key,_ in PACKAGES.values():
        rec = read(key)
        for name in sorted({v["sample"] for v in rec.values() if "sample" in v}):
            paths = sorted(key.parent/"overlays"/(k+".png") for k,v in rec.items() if v.get("sample")==name)
            assert len(paths)==12
            h,d = map(np.stack,zip(*(fields(p) for p in paths)))
            results[codes.get(name,name)] = {k:compare(h,d,mask) for k,mask in
                                            [("all",r>=0),("outer",r>6)]}
    (HERE/"specificity.json").write_text(json.dumps(results,indent=2)+"\n")
    for field in ("all","outer"):
        rows = [v[field] for v in results.values()]
        print(field, sum(v["wins"] for v in rows),sum(v["pairs"] for v in rows),
              sum(v["native"]>v["mismatch"] for v in rows), np.mean([v["native"]-v["mismatch"] for v in rows]))


if __name__ == "__main__":
    main()
