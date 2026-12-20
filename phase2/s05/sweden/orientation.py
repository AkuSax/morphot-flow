"""Screen spot orientation by stain contrast. This does not measure landmark error."""
from pathlib import Path
from zipfile import ZipFile
import json
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.stats import rankdata

ROOT=Path("local/phase2/s05")
SW=ROOT/"sweden"


def auc(y, value):
    n=int(y.sum())
    return float((rankdata(value)[y].sum()-n*(n+1)/2)/(n*(len(y)-n)))


def main():
    keys=json.loads((SW/"private/ord_key.json").read_text())
    out=[]
    with ZipFile(ROOT/"cache/sweden_sbsst1410/hs_image_alignment_jsons.zip") as archive:
        for i,key in sorted(keys.items()):
            spots=json.loads(archive.read("image_alignment_jsons/"+key+".json"))["oligo"]
            jpg=SW/"he"/(i+".jpg")
            Image.MAX_IMAGE_PIXELS=155000000
            with Image.open(jpg) as img:
                w,h=img.size
                if max(w,h)>12000:raise ValueError("Unexpected JPEG")
                img.draft("RGB",(900,900))
                small=np.asarray(img,dtype="f")
            a=gaussian_filter(255-small[:,:,1],2)
            x=np.array([s["imageX"] for s in spots])*a.shape[1]/w
            y=np.array([s["imageY"] for s in spots])*a.shape[0]/h
            flags=np.array([bool(s.get("tissue")) for s in spots])
            scores=[auc(flags,map_coordinates(a,[v,u],order=1)) for u,v in
                    [(x,y),(a.shape[1]-1-x,y),(x,a.shape[0]-1-y),(a.shape[1]-1-x,a.shape[0]-1-y)]]
            out.append(scores)
    out=np.array(out)
    print("Minimum, median, maximum AUC",out[:,0].min(),np.median(out[:,0]),out[:,0].max())
    print("Native best",sum(out.argmax(axis=1)==0),"of",len(out))
    (SW/"orientation.json").write_text(json.dumps(out.tolist()))
if __name__=="__main__":main()
