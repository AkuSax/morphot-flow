"""Fetch 64 KiB per Swedish JPEG. Use the cached ZIP directory from the s05 review."""
import struct
import zlib
from urllib.request import Request, urlopen
from zipfile import ZipFile

from .sweden_bounds import ROOT, dimensions


def fetch():
    url = "https://ftp.ebi.ac.uk/biostudies/fire/S-BSST/410/S-BSST1410/Files/hs_he_fullrers_images.zip"
    tail = ROOT / "hs_he_fullrers_images.zip.tail"
    folder = ROOT / "headers"
    folder.mkdir(exist_ok=True)
    with ZipFile(tail) as archive:
        files = [f for f in archive.infolist()
                 if f.filename.endswith(".jpg") and not f.filename.startswith("__MACOSX/")]
    for i, f in enumerate(files):
        start = f.header_offset + 757472562 - tail.stat().st_size
        req = Request(url, headers={"Range": f"bytes={start}-{start+65535}"})
        with urlopen(req, timeout=45) as r:
            if r.status != 206 or r.headers["Content-Range"] != f"bytes {start}-{start+65535}/757472562":
                raise ValueError("Unexpected ZIP range")
            data = r.read(65536)
        n, m = struct.unpack_from("<HH", data, 26)
        if data[:4] != b"PK\x03\x04" or data[30:30+n].decode() != f.filename:
            raise ValueError("ZIP member changed")
        header = data[30+n+m:]
        if f.compress_type == 8:
            header = zlib.decompressobj(-15).decompress(header, 131072)
        dimensions(header)
        (folder / f"{i:02}.jpg.head").write_bytes(header)


if __name__ == "__main__":
    fetch()
