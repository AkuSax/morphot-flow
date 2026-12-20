"""Check every human gene list. Use --fetch to retrieve only missing TSV files."""
import csv
import gzip
import re
import sys
from collections import Counter
from urllib.request import urlopen

if __package__:
    from .review_metadata import CACHE, LOCAL, BASE, symbols, read
else:
    from review_metadata import CACHE, LOCAL, BASE, symbols, read


def audit(series, fetch=False):
    soft = gzip.decompress((CACHE / "geo" / f"{series}_family.soft.gz").read_bytes()).decode()
    human = [row for row in soft.split("^SAMPLE = ")[1:]
             if "!Sample_organism_ch1 = Homo sapiens" in row]
    panel = set(read(BASE / "panel_T8_sorted.json"))
    shared = panel & symbols(LOCAL / "reference-s01/GSE136831_AllCells.GeneIDs.txt.gz")
    def gene_pairs(path):
        with gzip.open(path, "rt", encoding="utf8") as handle:
            return [(r[0], r[1]) for r in csv.reader(handle, delimiter="\t")]

    reference = {k: v for k, v in gene_pairs(LOCAL / "reference-s01/GSE136831_AllCells.GeneIDs.txt.gz") if v in shared}
    if len(reference) != 336 or set(reference.values()) != shared:
        raise ValueError("Ambiguous reference IDs")
    common = shared.copy()
    counts = Counter()
    for i, record in enumerate(human):
        urls = re.findall(r"ftp://ftp\.ncbi\.nlm\.nih\.gov/geo/samples/[^\s]+_(?:genes|features)\.tsv\.gz", record)
        if len(urls) != 1:
            raise ValueError("Expected one gene list per library")
        dest = CACHE / "alt_atlases" / f"{series}_{i:02}.tsv.gz"
        if fetch and not dest.exists():
            with urlopen(urls[0].replace("ftp:", "https:"), timeout=25) as response:
                data = response.read(2000000)
            gzip.decompress(data)
            dest.write_bytes(data)
        genes = symbols(dest)
        pairs = [(k, v) for k, v in gene_pairs(dest) if k in reference]
        if len(pairs) != 336 or set(dict(pairs)) != set(reference):
            raise ValueError("Missing or repeated gene IDs")
        if any(reference[k] != v and (reference[k], v) != ("SELENOS", "VIMP") for k, v in pairs):
            raise ValueError("Unexpected gene symbol change")
        counts[len(shared & genes)] += 1
        common &= genes
    if not counts or len(shared) != 336:
        raise ValueError("Check library and gene metadata")
    print(series, len(human), dict(counts), len(common), sorted(shared - common))
    return counts, common


if __name__ == "__main__":
    for accession in ("GSE128033", "GSE132771"):
        audit(accession, "--fetch" in sys.argv)
