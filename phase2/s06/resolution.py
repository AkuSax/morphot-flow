"""Post hoc resolution sensitivity. Keep the original verifier and scores frozen."""
from collections import Counter
import hashlib
import json
import numpy as np
from PIL import Image
from .screen import LOCAL,HERE,read,PACKAGES
from .verify import estimate
from .challenge.panels import split_overlay
from .challenge.score import decide


def main():
    base = LOCAL/"s06/challenge"
    m = read(base/"blinded/manifest.json")
    old = read(base/"predictions/verify.json")["preds"]
    new = {}
    for shard in m["shards"]:
        path = base/"blinded"/shard["file"]
        assert hashlib.sha256(path.read_bytes()).hexdigest()==shard["sha256"]
        with np.load(path) as z:
            for code,l,r in zip(z["codes"],z["left"],z["right"],strict=True):
                def resize(x):
                    return np.asarray(Image.fromarray(x).resize((300,300)))
                new[str(code)]=[*estimate(resize(l),resize(r),m["um_per_pixel"]*len(l)/300),None]
    assert set(old)==set(new) and len(new)==2460
    def native(p):
        l,r,u = split_overlay(p)
        n = min(l.shape[:2])
        return estimate(l[:n,:n],r[:n,:n],u)
    raw = [native(p) for _,k,_ in PACKAGES.values() for p in (k.parent/"overlays").glob("*.png")]
    assert len(raw)==360
    cases = read(base/"key_private.json")["cases"]
    groups = {r["code"]:r["kind"] for r in cases}
    def tab(d):
        return Counter(decide(p)[0] for p in d.values())
    out = dict(challenge_native=tab(old),challenge_resized=tab(new),
               changed=sum(decide(old[k])[0]!=decide(new[k])[0] for k in old),
               real_native=tab({i:[*v,None] for i,v in enumerate(raw)}),
               by_kind={kind:tab({k:v for k,v in new.items() if groups[k]==kind}) for kind in sorted(set(groups.values()))})
    (HERE/"resolution.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out)


if __name__=="__main__":
    main()

