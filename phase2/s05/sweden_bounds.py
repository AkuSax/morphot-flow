"""Read only JPEG frame headers and spot metadata. Run from repository root."""
import json
import struct
from pathlib import Path
from zipfile import ZipFile

ROOT = Path("local/phase2/donor-review")


def dimensions(data):
    if data[:2] != b"\xff\xd8":
        raise ValueError("Missing JPEG signature")
    pos = 2
    while pos + 9 < len(data) and data[pos] == 255:
        marker = data[pos + 1]
        length = int.from_bytes(data[pos + 2:pos + 4], "big")
        if length < 2 or marker == 218:
            break
        if marker in (192, 193, 194):
            height, width = struct.unpack_from(">HH", data, pos + 5)
            return width, height
        pos += 2 + length
    raise ValueError("No JPEG frame dimensions")


def audit():
    with ZipFile(ROOT / "hs_he_fullrers_images.zip.tail") as z:
        keys = [Path(x).stem for x in z.namelist()
                if x.endswith(".jpg") and not x.startswith("__MACOSX/")]
    if len(keys) != 25 or len(set(keys)) != 25:
        raise ValueError("Check archive version")
    counts = dict(images=0, spots=0, tissue=0, outside=0, clipped=0)
    with ZipFile(ROOT.parent / "s05/cache/sweden_sbsst1410/hs_image_alignment_jsons.zip") as z:
        for i, key in enumerate(keys):
            w, h = dimensions((ROOT / "headers" / f"{i:02}.jpg.head").read_bytes())
            spots = json.loads(z.read(f"image_alignment_jsons/{key}.json"))["oligo"]
            if len(spots) != 4992:
                raise ValueError("Unexpected array size")
            counts["images"] += 1
            for spot in spots:
                x, y, r = spot["imageX"], spot["imageY"], spot["dia"] / 2
                counts["spots"] += 1
                counts["tissue"] += bool(spot.get("tissue"))
                counts["outside"] += not (0 <= x < w and 0 <= y < h)
                counts["clipped"] += not (r <= x < w-r and r <= y < h-r)
    return counts


if __name__ == "__main__":
    print(audit())
