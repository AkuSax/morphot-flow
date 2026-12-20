"""Link public annotation folders to the current release without unpacking cells."""
from pathlib import PurePosixPath
from urllib.request import urlopen
import tarfile
from .release_map import parse


def check():
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/GSE250346_HE_annotations.tar.gz"
    with urlopen(url, timeout=60) as response, tarfile.open(fileobj=response, mode="r|gz") as tar:
        folders = {PurePosixPath(m.name).parent.name for m in tar
                   if m.name.endswith(".geojson") and not m.name.startswith("__MACOSX")}
    rows = parse()
    for subset in (rows, [r for r in rows if r["array"]=="5"],
                   [r for r in rows if r["array"]=="5" and r["image"] and r["diagnosis"] in ("IPF","Control")]):
        print("Exact folder keys",sum(r["sample"] in folders for r in subset),"of",len(subset))


if __name__ == "__main__":
    check()
