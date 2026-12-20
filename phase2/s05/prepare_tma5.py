"""Build a separate blinded TMA5 review set. No gene-specific data are retained."""
import csv, gzip, json, secrets, sys
from pathlib import Path
from urllib.request import urlopen
import numpy as np
import pandas as pd
from phase2.b1 import overlays
from phase2.feasibility.reconstruction import single_sample as ss

BASE = Path("local/phase2/s05")
DATA = BASE/"coord_probe"
DEST = BASE/"tma5_review"
PX = 0.2125

def geometry(i,row):
    name=row['accession']
    path=DATA/f"{i}.nuclear.npz"
    if not path.exists():
        url=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8505nnn/{name}/suppl/{name}_{row['sample']}_transcripts.csv.gz"
        cols=["cell_id","x_location","y_location","overlaps_nucleus","qv","feature_name"]
        parts=[]
        with urlopen(url,timeout=180) as response, gzip.GzipFile(fileobj=response) as stream:
            with pd.read_csv(stream,usecols=cols,dtype={"cell_id":str},chunksize=200000) as reader:
                for block in reader:
                    mask=(block.overlaps_nucleus==1)&(block.qv>=ss.PROTOCOL["qv_min"])
                    # Discard the feature field immediately after technical-control filtering.
                    mask &= ~block.feature_name.map(ss.is_control)
                    parts.append(block.loc[mask,['cell_id','x_location','y_location']])
        frame=pd.concat(parts,ignore_index=True)
        ids,_=pd.factorize(frame.cell_id,sort=True)
        np.savez(path,xy=frame[['x_location','y_location']].to_numpy(),groups=ids)
    with np.load(path) as data:
        return data['xy'],data['groups']

def prepare(i,row,fit):
    if row["accession"]!=fit['accession']:raise ValueError("Mismatched map")
    xy,ids=geometry(i,row)
    xy-=fit["origin_um"]
    with gzip.open(DATA/f"{i}.tif.gz","rb") as f:
        hdr=ss.parse_tiff_header(f.read(65536))
    extent=np.array([hdr["width"],hdr["height"]])*PX
    inside=((xy>=0)&(xy<extent)).all(axis=1)
    pts=ss.landmark_candidates(xy[:,0],xy[:,1],ids,ids>=0,20,15.,extent,20.,60)
    if len(pts)<12:raise ValueError("Insufficient landmarks")
    chosen=overlays.pick(pts,12)
    boxes={j:overlays.window_px(pts[j],PX) for j in chosen}
    crops=overlays.crops_from_tiff(DATA/f"{i}.tif.gz",boxes)
    key={}
    for j in chosen:
        code=secrets.token_hex(4)
        p=pts[j]
        near=xy[(np.abs(xy-p)<=15).all(axis=1)]
        overlays.render(DEST/"overlays"/f"{code}.png",crops[j],near,p,PX)
        key[code]=dict(sample=f"extra{i}",landmark_row=int(j),centre_um=p.tolist())
    key[f"extra{i}"]=dict(status="prepared",n=12,n_candidates=len(pts))
    print(i,inside.mean(),len(pts),flush=True)
    (DEST/f"part{i}.json").write_text(json.dumps(key))
    return key

def main():
    if (DEST/"review.csv").exists() or (DEST/"overlay_key.json").exists():
        raise FileExistsError("Preserve the existing review package")
    (DEST/"overlays").mkdir(exist_ok=True,parents=True)
    fits=json.loads((DATA/"candidate_translations.json").read_text())
    with (BASE/"tma5_release_map.csv").open() as f:
        rows=[r for r in csv.DictReader(f) if r["image"] and r["diagnosis"] in ("IPF","Control")]
    if len(rows)!=6:raise ValueError("Unexpected cohort")
    key={}
    for i,row in enumerate(rows):
        part=DEST/f"part{i}.json"
        key.update(json.loads(part.read_text()) if part.exists() else prepare(i,row,fits[i]))
    codes=[k for k,v in key.items() if 'sample' in v]
    if len(codes)!=72:raise ValueError("Incomplete review")
    secrets.SystemRandom().shuffle(codes)
    (DEST/"overlay_key.json").write_text(json.dumps(key))
    with (DEST/"review.csv").open("x",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["code","he_x_um","he_y_um","tx_x_um","tx_y_um","usable(y/n)","note"])
        writer.writerows([c]+[""]*6 for c in codes)

if __name__=="__main__":main()
