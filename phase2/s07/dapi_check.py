"""Frozen single-image comparison. No biological measurements."""
from phase2.s06.geometry import core, run
from phase2.feasibility.reconstruction import single_sample as ss
from pathlib import Path
import gzip
import json
import urllib.request
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
CACHE = Path("local/phase2/s07/dapi.tiff")
URL = ("https://lungmap-data-submissions.s3.us-east-1.amazonaws.com/tmp/vitessce/"
       "processed_data/public/GSE250346/VUHD095/VUHD095.morphology_mip.pyramid.ome.tiff")
PLAN = "e9055fdde3bddff33839d8670a4503125cd56ca9bf90a73cba8225f5a5456581"


def pool(a):
    h,w = (i//4 for i in a.shape)
    return a[:4*h,:4*w].reshape(h,4,w,4).mean((1,3),dtype=np.float32)


def read_he(path):
    with gzip.open(path) as f:
        head = f.read(65536)
        hdr = ss.parse_tiff_header(head)
        off = hdr["strip_offset"]
        stream = run.PrefixStream(head[off:],f) if off<len(head) else f
        blocks = [pool(core.stain_band(rgb)[0]) for _,rgb in
                  ss.iter_bands(stream,hdr,128,consumed=min(off,len(head)))]
    return core.dog(np.concatenate(blocks)),(hdr["width"],hdr["height"])


def peak(he,dapi):
    p = core.surface_peak(core.window_xcorr(he,dapi,20),20)
    assert p is not None
    return [p["dx"]*.85,p["dy"]*.85,p["r"],p["edge"]]


def stats(v):
    return dict(zip(["min","median","p95","max"],np.percentile(v,[0,50,95,100]).tolist()))


def main():
    assert run.sha256(HERE/"DAPI_PROTOCOL.md")==PLAN
    if not CACHE.exists():
        CACHE.parent.mkdir(parents=True,exist_ok=True)
        urllib.request.urlretrieve(URL,CACHE)
    assert CACHE.stat().st_size==186916228
    row, = [r for r in run.inventory() if r["code"]=="B08"]
    he_path = row["he"]["path"]
    assert run.sha256(he_path)==row["he"]["sha256"]
    he,size = read_he(he_path)
    assert size==(14301,12477)
    Image.MAX_IMAGE_PIXELS = 180000000
    with Image.open(CACHE) as im:
        assert im.size==size and im.mode.startswith("I;16")
        dapi = core.dog(np.concatenate([pool(np.asarray(im.crop((0,y,size[0],min(y+128,size[1])))))
                                        for y in range(0,size[1],128)]))
    assert he.shape==dapi.shape
    src = run.OUT/"samples/B08.tiles.npz"
    with np.load(src) as z:
        vf = {k[5:]:z[k] for k in z.files if k.startswith("vote_")}
    keep = core.confident(vf)
    c = np.rint((np.stack([vf["tx"],vf["ty"]],1)[keep]+.5)*100/.85).astype(int)
    ok = (c[:,0]>=70)&(c[:,0]+75<=he.shape[1])&(c[:,1]>=70)&(c[:,1]+70<=he.shape[0])
    ref = np.stack([vf["dx"],vf["dy"]],1)[keep][ok]
    c = c[ok]
    native,wrong,shifted = [],[],[]
    for (x,y),(i,j) in zip(c,np.roll(c,len(c)//2,axis=0)):
        a,b = he[y-70:y+70,x-70:x+70],dapi[y-50:y+50,x-50:x+50]
        native.append(peak(a,b))
        wrong.append(peak(a,dapi[j-50:j+50,i-50:i+50]))
        shifted.append(peak(he[y-70:y+70,x-65:x+75],b))
    a,w,s = map(np.array,(native,wrong,shifted))
    norm = lambda x:np.linalg.norm(x,axis=1)
    high = norm(ref)>5
    good = a[:,2]>np.percentile(w[:,2],95)
    def summary(k):
        if not k.any():
            return {"n":0}
        return dict(n=int(k.sum()),edge=int(a[k,3].sum()),r=stats(a[k,2]),
                    displacement_um=stats(norm(a[k,:2])),p2_disagreement_um=stats(norm(a[k,:2]-ref[k])),
                    above5=int(sum(norm(a[k,:2])>5)),
                    injection_error_um=stats(norm(s[k,:2]-a[k,:2]+[4.25,0])))
    out = dict(protocol_sha256=PLAN,freeze="2026-12-21T10:38:21-05:00",date="2026-12-21",
               url=URL,bytes=CACHE.stat().st_size,dapi_sha256=run.sha256(CACHE),he_sha256=row["he"]["sha256"],
               field_sha256=run.sha256(src),dimensions=size,confident=int(sum(keep)),excluded=int(sum(~ok)),
               mismatch_r=stats(w[:,2]),all=summary(ok[ok]),high=summary(high),low=summary(~high),
               above_mismatch_p95=summary(good),high_above_mismatch_p95=summary(high&good))
    (HERE/"dapi_check.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out["all"],out["mismatch_r"])


if __name__=="__main__":
    main()
