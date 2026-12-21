"""Join coded sample diagnostics. No machine decision enters a human sheet."""
from hashlib import sha256
import json
import numpy as np
from .screen import HERE, LOCAL, read


def main():
    screen = read(HERE/"screen.json")["samples"]
    specificity = read(HERE/"specificity.json")
    codes = read(LOCAL/"b1-s01/evidence_codes_private.json")
    whole = read(LOCAL/"s05/coord_probe/whole_check.json")
    rows = {}
    for sample,code in codes.items():
        p = LOCAL/"b1-s01/vm/run1"/sample/"corr.npy"
        a = np.load(p,allow_pickle=False)
        assert a.shape == (41,41)
        y,x = np.unravel_index(np.nanargmax(a),a.shape)
        rows[code] = dict(source="B1 grid", he_minus_spatial_xy_um=[int(2*x-40),int(2*y-40)],
                          sha256=sha256(p.read_bytes()).hexdigest())
    for i,w in enumerate(whole):
        rows["extra"+str(i)] = dict(source="s05 fixed crop",he_minus_spatial_xy_um=w["residual_um"])
    assert set(rows)==set(screen)==set(specificity)
    for k,v in rows.items():
        s = specificity[k]["outer"]
        v.update(human_gate="pending", local_usable=screen[k]["resolved"],
                 local_within5=screen[k]["within5"], coarse_dependence=s["native"]>s["mismatch"])
    (HERE/"status.json").write_text(json.dumps(rows,sort_keys=True,indent=2)+"\n")
    print("Maximum absolute axis shift",max(abs(z) for r in rows.values() for z in r["he_minus_spatial_xy_um"]))
    print("B1 nonzero",[(k,v["he_minus_spatial_xy_um"]) for k,v in rows.items() if k.startswith("B") and any(v["he_minus_spatial_xy_um"])])


if __name__=="__main__":
    main()

