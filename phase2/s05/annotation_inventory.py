"""Count public archive members. Do not extract or read annotation contents."""
from collections import Counter
from pathlib import PurePosixPath
import tarfile
from urllib.request import urlopen


def inventory():
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/GSE250346_HE_annotations.tar.gz"
    types = Counter()
    folders = set()
    with urlopen(url, timeout=40) as response, tarfile.open(fileobj=response, mode="r|gz") as tar:
        for item in tar:
            path = PurePosixPath(item.name)
            if item.isfile() and not path.name.startswith(".") and "__MACOSX" not in path.parts:
                types[path.suffix] += 1
                if path.suffix == ".geojson":
                    folders.add(path.parent)
    print(types, "GeoJSON parent folders", len(folders))


if __name__ == "__main__":
    inventory()
