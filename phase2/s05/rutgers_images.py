"""Compare public H&E files for records with duplicate position tables."""
import gzip
import hashlib
from collections import defaultdict
from urllib.request import urlopen

from .rutgers_checks import GEO, RUT, ord_index, sha


def compare():
    groups = defaultdict(list)
    index = ord_index()
    for i in index:
        groups[sha(RUT / f"ord{i:02}_positions.csv")].append(i)
    soft = gzip.decompress(GEO.read_bytes()).decode()
    for group in groups.values():
        if len(group) < 2:
            continue
        digests = set()
        for i in group:
            block = soft.split("^SAMPLE = " + index[i])[1].split("^SAMPLE")[0]
            url, = [x.split(" = ")[1] for x in block.splitlines()
                    if x.startswith("!Sample_supplementary") and x.endswith("tissue_hires_image.png.gz")]
            if not url.startswith("ftp://ftp.ncbi.nlm.nih.gov/geo/samples/"):
                raise ValueError("Unexpected file host")
            with urlopen(url.replace("ftp:", "https:"), timeout=45) as response:
                img = gzip.decompress(response.read(20000000))
            if not img.startswith(b"\x89PNG"):
                raise ValueError("Expected a PNG")
            digests.add(hashlib.sha256(img).digest())
        print("Group size", len(group), "distinct PNG files", len(digests))


if __name__ == "__main__":
    compare()
