"""Optional bounded metadata checks. Emit only public facts and status codes."""

import json
import re
import zlib

import requests


REVISION = "5cfbe431d628efa1086b680627bea5b9913530c8"
REPO = "theislab/CAMEO-Lung"
HUB = "https://huggingface.co"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136831&targ=self&form=text&view=brief"
SUPPL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/"
METADATA = "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz"
FILES = [METADATA, "GSE136831_AllCells.GeneIDs.txt.gz",
         "GSE136831_AllCells.cellBarcodes.txt.gz", "GSE136831_RawCounts_Sparse.mtx.gz"]


def _read(url, limit=512_000, *, headers=None, expected=200):
    with requests.get(url, timeout=15, stream=True, headers=headers, allow_redirects=False) as r:
        if r.status_code != expected:
            raise ValueError("Unexpected status")
        data = bytearray()
        for chunk in r.iter_content(min(limit, 16384)):
            if len(data) + len(chunk) > limit:
                raise ValueError("Oversized metadata")
            data.extend(chunk)
        if not data:
            raise ValueError("Missing metadata")
        return bytes(data)


def _manifest():
    info = json.loads(_read(f"{HUB}/api/datasets/{REPO}/revision/{REVISION}"))
    if info["sha"] != REVISION or info["id"] != REPO:
        raise ValueError("Wrong release")
    paths = [f["rfilename"] for f in info["siblings"]]
    return dict(revision=REVISION, gated=bool(info["gated"]),
                arrow_files=sum(path.endswith(".arrow") for path in paths),
                schema_listed="dataset_info.json" in paths, state_listed="state.json" in paths)


def _card():
    page = _read(f"{HUB}/datasets/{REPO}/blob/{REVISION}/README.md").decode()
    columns = {}
    for row in re.findall(r"<tr\b[^>]*>(.*?)</tr>", page, re.S):
        cells = [re.sub("<[^>]+>", "", s).strip()
                 for s in re.findall(r"<td\b[^>]*>(.*?)</td>", row, re.S)]
        if cells:
            columns[cells[0]] = " ".join(cells[1:])
    return dict(uni_1024="(1024,)" in columns["img_embed"] and
                bool(re.search(r"\bUNI\b", columns["img_embed"])),
                counts_1x343="(1, 343)" in columns["spot_gexp"],
                sample_field="name" in columns,
                patient_field=bool({"patient", "patient_id", "donor", "donor_id"} & columns.keys()),
                row_id_field="row_id" in columns, gene_names_field="gene_names" in columns)


def _schema_status():
    from huggingface_hub import constants, get_token

    token = None if constants.HF_HUB_DISABLE_IMPLICIT_TOKEN else get_token()
    headers = {"Authorization": f"Bearer {token}"} if token else {}
    url = f"{HUB}/datasets/{REPO}/resolve/{REVISION}/dataset_info.json"
    return requests.head(url, timeout=15, headers=headers, allow_redirects=False).status_code


def _series():
    series = _read(GEO).decode()
    date = re.search(r"!Series_last_update_date = ([A-Za-z]{3} \d{2} \d{4})", series)
    return dict(updated=date[1] if date else None,
                listed=[name for name in FILES if name in series])


def _header():
    # Stop decompression at the header. Never parse a cell record.
    compressed = _read(SUPPL + METADATA, 1024, headers={"Range": "bytes=0-1023"}, expected=206)
    decoder = zlib.decompressobj(31)
    header = bytearray()
    for i in range(512):
        char = decoder.decompress(decoder.unconsumed_tail if i else compressed, 1)
        if char == b"\n":
            columns = header.decode().strip().replace('"', "").split("\t")
            return {key: key in columns for key in ("Subject_Identity", "Disease_Identity",
                                                    "CellBarcode_Identity", "Library_Identity")}
        header.extend(char)
    raise ValueError("Incomplete header")


def probe():
    checks = dict(manifest=_manifest, card=_card, schema_http=_schema_status,
                  series=_series, metadata_header=_header)
    report = {}
    for name, check in checks.items():
        try:
            report[name] = check()
        except (requests.RequestException, OSError, ValueError, KeyError, ImportError, zlib.error):
            report[name] = "unavailable"
    return report


if __name__ == "__main__":
    print(json.dumps(probe(), indent=2))
