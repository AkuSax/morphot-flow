"""Apply the frozen s07 estimator to fourfold DAPI levels."""
from phase2.s08.fetch import ROOT,HERE,primary,run
from phase2.s07.dapi_check import read_he,peak,core,Image,np,json
import time

PLAN="40096256e58f9bb462767d53524d19111abc4ed3f59f93260bd80377b4bacfea"

def measure(row):
    code=row["code"]
    r=json.loads((ROOT/(code+".json")).read_text())
    dest=ROOT/(code+".npz")
    if not r["ok"] or dest.exists():
        return
    start=time.time()
    path=ROOT/(code+".tif")
    assert run.sha256(path)==r["local_sha256"]
    assert run.sha256(row["he"]["path"])==row["he"]["sha256"]
    he,size=read_he(row["he"]["path"])
    assert size==(r["width"],r["height"])
    with Image.open(path) as im:
        dapi=core.dog(np.asarray(im,dtype=np.float32))
    assert he.shape==dapi.shape
    src=run.OUT/"samples"/(code+".tiles.npz")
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

    np.savez(dest,a=a,w=w,s=s,ref=ref,confident=keep.sum(),field=run.sha256(src),
             he=row["he"]["sha256"],dapi=r["local_sha256"],plan=PLAN)
    print(code,len(a),round(time.time()-start,1),flush=True)

if __name__=="__main__":
    assert run.sha256(HERE/"PROTOCOL.md")==PLAN
    for row in sorted(run.inventory(),key=lambda r:(r["code"]!="B08",r["code"] not in primary,r["code"])):
        if row["cohort"]=="B1":
            measure(row)
