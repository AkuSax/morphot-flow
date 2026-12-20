"""Check two held-out coordinate windows without changing the fitted translation."""
import json
import numpy as np
if __package__:
    from .translation import BASE, stain, high, correlate, UM, STEP
else:
    from translation import BASE, stain, high, correlate, UM, STEP
if __package__:
    from .coordinate_probe import rows
else:
    from coordinate_probe import rows

def validate():
    results=[]
    for i,row in enumerate(rows):
        fit=json.loads((BASE/f"{i}.peaks.json").read_text())
        origin=np.array(fit[0][:2])
        img=high(stain(i))
        probes=[]
        with np.load(BASE/f"{i}.bands.npz") as bands:
            for tag in ("mid","far"):
                pts=bands[tag]
                nuc=pts[pts[:,2]==1]
                found=correlate(img,nuc)
                error=np.max(np.abs(origin-found[:2]))
                xy=(pts[:,:2]-origin)/(STEP*UM)
                inside=float(((xy>=0)&(xy<np.array(img.shape[::-1]))).all(1).mean())
                probes.append(dict(window=tag,peak=found,max_axis_error_um=float(round(error,3)),
                                   inside=inside,nuclear_points=len(nuc)))
        results.append(dict(accession=row["accession"],origin_um=origin.tolist(),bands=probes))
        print(i,[(x["peak"],x["max_axis_error_um"],x["inside"]) for x in probes],flush=True)
    (BASE/'candidate_translations.json').write_text(json.dumps(results,indent=2))
if __name__=="__main__":validate()
