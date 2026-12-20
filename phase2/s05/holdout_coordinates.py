"""Stream gzip prefixes. Retain only x, y and nuclear overlap in two unseen bands."""
if __package__:
    from .coordinate_probe import rows,OUT,BASE
else:
    from coordinate_probe import rows,OUT,BASE
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen,Request
import numpy as np
import zlib
sizes={r[1]:int(r[3]) for line in (BASE.parent/"reconstruction-s01/filelist.txt").read_text().splitlines()
       if (r:=line.split("\t"))[0]=="File"}

def collect(i):
    row=rows[i]
    gsm=row['accession']
    fn=gsm+'_'+row['sample']+'_transcripts.csv.gz'
    size=sizes[fn]
    path=OUT/f"{i}.bands.npz"
    if path.exists():return
    url=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8505nnn/{gsm}/suppl/{fn}"
    marks=[int(size*x) for x in (.4,.8)]
    width=4194304
    if marks[0]<=8388608 or marks[1]+width>=size:raise ValueError("Overlap")
    req=Request(url,headers={'Range':f'bytes=0-{marks[1]+width-1}'})
    dec=zlib.decompressobj(31)
    with urlopen(req,timeout=180) as r:
        if r.status!=206 or not r.headers['Content-Range'].startswith('bytes 0-'):raise ValueError("Range")
        pos=0
        parts=[]
        for start in marks:
            while pos<start:
                b=r.read(min(524288,start-pos))
                if not b:raise EOFError
                d=dec.decompress(b)
                if pos==0:
                    keys=d.split(b'\n',1)[0].decode().replace('"','').split(',')
                    j,k,l=[keys.index(x) for x in ['x_location','y_location','overlaps_nucleus']]
                pos+=len(b)
            d=dec.decompress(r.read(width))
            pos+=width
            parts.append(np.array([(float(v[j]),float(v[k]),int(v[l])) for v in
                                  (line.split(b',') for line in d.splitlines()[1:-1])],dtype='f4'))
    np.savez(path,mid=parts[0],far=parts[1])
    print(i,[len(v) for v in parts],flush=True)
if __name__=="__main__":
    with ThreadPoolExecutor(3) as pool:
        for job in [pool.submit(collect,i) for i in range(6)]:job.result()
