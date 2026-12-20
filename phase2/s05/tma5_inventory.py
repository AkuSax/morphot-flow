"""Inventory a bounded prefix of the TMA5 archive without extracting files."""
import tarfile, gzip, json
from pathlib import Path
from urllib.request import Request,urlopen
URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/GSE250346_IPFTMA5.tar.gz"
def inventory():
    dest=Path('local/phase2/s05/coord_probe/archive.json')
    members=[]
    with urlopen(Request(URL,headers={'Range':'bytes=0-134217727'}),timeout=100) as r:
        if r.status!=206:raise ValueError("Range required")
        try:
            with gzip.GzipFile(fileobj=r) as f, tarfile.open(fileobj=f,mode='r|',bufsize=1024*1024) as t:
                for item in t:
                    members.append((item.name,item.size))
                    if item.name.endswith("morphology_fov_locations.json") and item.size<1000000:
                        dest.with_name("fov.json").write_bytes(t.extractfile(item).read())
                    if item.name.endswith("experiment.xenium") and item.size<1000000:
                        dest.with_suffix('.experiment').write_bytes(t.extractfile(item).read())
        except (EOFError,tarfile.ReadError):pass
    dest.write_text(json.dumps(members))
    print(len(members),members[-1][1])
if __name__=='__main__':inventory()

