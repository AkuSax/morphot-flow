"""Fetch only public viewer metadata and the fourfold DAPI TIFF level."""
from pathlib import Path
import concurrent.futures,hashlib,io,json,re,struct,time,urllib.request
from datetime import datetime,timezone
from PIL import Image
from phase2.s06.geometry import run

HERE=Path(__file__).resolve().parent
ROOT=Path("local/phase2/s08")
BASE="https://lungmap-data-submissions.s3.us-east-1.amazonaws.com/tmp/vitessce/"
sha=lambda b:hashlib.sha256(b).hexdigest()
primary={r["code"] for r in json.loads((HERE.parent/"s06/cohorts.json").read_text())["samples"] if r["group"]=="primary"}


def get(url,span=None):
    for i in range(3):
        try:
            req=urllib.request.Request(url,headers={"Range":"bytes="+span} if span else {})
            with urllib.request.urlopen(req,timeout=60) as r:
                if span and r.status!=206:
                    raise ValueError("No partial response")
                b=r.read(120_000_001 if span else 1_000_001)
                if len(b)>120_000_000 or len(b)!=int(r.headers.get("Content-Length",len(b))):
                    raise ValueError("Invalid length")
                return b,r.headers.get("Content-Range",""),r.headers.get("ETag")
        except Exception:
            if i==2: raise
            time.sleep(1+i)


def tags(b,offset):
    n=struct.unpack_from("<H",b,offset)[0]
    assert n<100
    return {k:(t,c,v,pos+8) for pos in range(offset+2,offset+2+12*n,12)
            for k,t,c,v in [struct.unpack_from("<HHII",b,pos)]}


def relocate(b,start):
    # Rewrite pointers only. Preserve all compressed strips or tiles.
    data=bytearray(b"II*\x00\x08\x00\x00\x00"+b)
    entries=tags(data,8)
    for k,(t,n,v,pos) in entries.items():
        if n*{1:1,2:1,3:2,4:4,5:8}[t]>4:
            q=v-start+8
            assert 8<=q<len(data)
            struct.pack_into("<I",data,pos,q)
    offsets=entries[324]
    assert offsets[0]==4 and offsets[1]>1
    for j in range(offsets[1]):
        p=offsets[2]-start+8+4*j
        q=struct.unpack_from("<I",data,p)[0]-start+8
        assert 8<=q<len(data)
        struct.pack_into("<I",data,p,q)
    struct.pack_into("<I",data,10+12*len(entries),0)
    return data


def fetch(row):
    code=row["code"]
    dest=ROOT/(code+".json")
    if dest.exists() and json.loads(dest.read_text()).get("ok"):return
    alias=Path(row["he"]["path"]).name.split("_")[1]
    config=BASE+"configs/GSE250346/"+alias+".json"
    rec=dict(code=code,config=config,utc=datetime.now(timezone.utc).isoformat(),ok=False)
    try:
        cfg=get(config)[0]
        rec.update(config_sha256=sha(cfg),config_bytes=len(cfg))
        urls=set(re.findall(r'https[^" ]+?ome.tiff',cfg.decode()))
        if code=="B21" and alias=="TILD117MA":
            # Supplemental only. The named config uses a suffix on both images.
            rec["alias_exception"]=True
            alias+="1"
        url,=[u for u in urls if u.endswith("/"+alias+".morphology_mip.pyramid.ome.tiff")]
        assert url.startswith(BASE+"processed_data/public/GSE250346/")
        assert url.replace("morphology_mip","registered_HE") in urls
        rec.update(url=url)
        head,_,etag=get(url,"0-4095")
        tail,cr,tag=get(url,"-65536")
        size=int(cr.split("/")[-1])
        assert head[:4]==b"II*\x00" and tag==etag and b'Name="DAPI"' in tail
        for axis in (b"X",b"Y"):
            assert abs(float(re.search(b'PhysicalSize'+axis+b'="([^"]+)"',tail)[1])-.2125)<1e-6
        d=tags(head,8)
        meta=json.loads((run.OUT/"samples"/(code+".json")).read_text())["image"]
        w,h=d[256][2],d[257][2]
        rec.update(width=w,height=h,bytes=size,etag=etag,head_sha256=sha(head),tail_sha256=sha(tail))
        assert (w,h)==(meta["width_px"],meta["height_px"]),"dimension mismatch"
        t,n,ptr,_=d[330]
        assert n>=3
        levels=struct.unpack_from("<"+"I"*n,tail,ptr-size+len(tail))
        a,z=levels[1:3]
        assert 0<a<z<size and z-a<120000000
        span=f"{a}-{z-1}"
        rec.update(span=span)
        raw,cr,tag=get(url,span)
        assert cr==f"bytes {span}/{size}" and tag==etag
        data=relocate(raw,a)
        with Image.open(io.BytesIO(data)) as im:
            assert im.size==(w//4,h//4) and im.mode.startswith("I;16"),str(im.size)
        (ROOT/(code+".tif")).write_bytes(data)
        rec.update(ok=True,level_sha256=sha(raw),level_bytes=len(raw),local_sha256=sha(data))
    except Exception as e:
        rec.update(error=str(e)[:140],error_type=type(e).__name__)
    dest.write_text(json.dumps(rec,indent=2))
    print(code,rec.get("ok"),rec.get("error",""),flush=True)


if __name__=="__main__":
    ROOT.mkdir(parents=True,exist_ok=True)
    rows=sorted([r for r in run.inventory() if r["cohort"]=="B1"],key=lambda r:(r["code"]!="B08",r["code"] not in primary,r["code"]))
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        list(pool.map(fetch,rows))
