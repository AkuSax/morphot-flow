"""Estimate translation on masked H&E using nuclear coordinates only."""
import numpy as np
from scipy import ndimage as ndi, signal
import gzip,json,sys
from pathlib import Path
if __package__:
    from .tma5_header_check import first_ifd
else:
    from tma5_header_check import first_ifd
BASE=Path("local/phase2/s05/coord_probe")
UM=0.2125
STEP=8

def stain(i):
    path=BASE/f"{i}.stain.npy"
    if path.exists():return np.load(path)
    with gzip.open(BASE/f"{i}.tif.gz","rb") as f:
        head=f.read(230)
        tags=first_ifd(head)
        w,h=tags[256],tags[257]
        if tags[273]!=230 or tags[259]!=1 or tags[279]!=3*w*h:raise ValueError("Unsupported TIFF")
        out=np.empty((h//STEP,w//STEP),dtype=np.float32)
        for a in range(0,h//STEP,32):
            n=min(32,h//STEP-a)
            v=np.frombuffer(f.read(n*STEP*w*3),dtype=np.uint8).reshape(n*STEP,w,3)[:,:w//STEP*STEP]
            red=v[:,:,0].astype('f')
            blue=v[:,:,2].astype('f')
            score=np.clip((blue-red)*1.25+(220-red)*0.5,0,180)
            score[blue<12]=0
            out[a:a+n]=score.reshape(n,STEP,w//STEP,STEP).mean(axis=(1,3))
        f.read()
    np.save(path,out)
    return out

def high(a):
    return ndi.gaussian_filter(a,1.0)-ndi.gaussian_filter(a,4.0)

def correlate(img,p):
    scale=STEP*UM
    xy=p[:,:2]/scale
    base=np.floor(xy.min(0)).astype(int)
    q=np.floor(xy-base).astype(int)
    counts=np.zeros(tuple(q.max(0)[::-1]+1),dtype='f')
    np.add.at(counts,(q[:,1],q[:,0]),1)
    tpl=high(np.sqrt(counts))
    c=signal.fftconvolve(img,tpl[::-1,::-1],mode='valid')
    y,x=np.unravel_index(c.argmax(),c.shape)
    patch=img[y:y+tpl.shape[0],x:x+tpl.shape[1]]
    r=float(np.corrcoef(patch.ravel(),tpl.ravel())[0,1])
    peak=float(c[y,x])
    c[max(0,y-10):y+11,max(0,x-10):x+11]=-np.inf
    return [*np.round((base-[x,y])*scale,3).tolist(),round(r,4),round(peak/float(c.max()),2)]

def check(i):
    img=high(stain(i))
    p=np.load(BASE/f"{i}.npy")
    p=p[p[:,2]==1]
    print(i,img.shape,len(p),flush=True)
    a,b=np.array_split(p[p[:,1].argsort()],2)
    result=[correlate(img,q) for q in (p,a,b)]
    print(i,result,flush=True)
    (BASE/f"{i}.peaks.json").write_text(json.dumps(result))
if __name__=="__main__":
    for arg in sys.argv[1:]:check(int(arg))
