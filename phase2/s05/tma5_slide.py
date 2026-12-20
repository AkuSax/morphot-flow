"""Read the TMA5 first image directory. Discard compressed image data."""
import gzip
import re
import struct
from urllib.request import Request, urlopen

URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/GSE250346_IPFTMA5.svs.tiff.gz"


def probe():
    with urlopen(Request(URL, headers={"Range": "bytes=0-249999999"}), timeout=90) as raw:
        if raw.status != 206:
            raise ValueError("Server did not honor range")
        print(raw.headers["Content-Range"], flush=True)
        with gzip.GzipFile(fileobj=raw) as f:
            if f.read(4) != b"II*\x00":
                raise ValueError("Unexpected TIFF format")
            offset = struct.unpack("<I", f.read(4))[0]
            if offset > 240000000:
                raise ValueError("Directory outside budget")
            f.seek(offset)
            count = struct.unpack("<H", f.read(2))[0]
            entries = list(struct.iter_unpack("<HHII", f.read(12 * count)))
            for tag, typ, size, val in entries:
                if tag in (256, 257, 296):
                    print(tag, val)
                if tag == 270 and 0 < val - f.tell() < 1000000:
                    f.seek(val)
                    desc = f.read(min(size, 8192)).decode("latin1")
                    print("MPP", re.findall(r"MPP\s*=\s*([0-9.]+)", desc))


if __name__ == "__main__":
    probe()
