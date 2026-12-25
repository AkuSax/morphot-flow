"""Pack the pinned HEST V1 bank. V2 uses the surviving 381 archives from this bank."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import tempfile
import zipfile

import numpy as np

PREFIX = "gs://agrosbio-morphot-data/features/hest_visium_389/"
MANIFEST = "b3d4059f51ee4ca95187fb9df4e0a76775e7cfd9f5751fc6c0010118ae034f79"
INPUTS = "29dc5efd1e47f7a89e761120cb66e9080916870d6b1d0a2a5709044f2df6ded2"


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()).hexdigest()


def guard(name):
    p = Path(name).absolute()
    if (".." in Path(name).parts or "://" in str(name) or
            re.search(r"partition[_ -]?f|staging[_ -]?f|gse\d+|gsm\d+|[\\/]F[12]([\\/]|$)|features", str(p), re.I)):
        raise ValueError("Forbidden HEST path")
    for part in [*reversed(p.parents), p]:
        if part.is_symlink() or getattr(part, "is_junction", lambda: False)() or (
                part.exists() and (part.resolve() != part or (part.is_file() and part.stat().st_nlink != 1))):
            raise ValueError("Linked HEST path")
    return p


def verify_archive(file, hashes):
    with zipfile.ZipFile(guard(file)) as z:
        if len(set(hashes)) != 4 or sorted(z.namelist()) != sorted(h + ".npy" for h in hashes):
            raise ValueError("Invalid or duplicate ZIP entries")
        for h in hashes:
            with z.open(h + ".npy") as f:
                a = np.lib.format.read_array(f, allow_pickle=False)
                if (a.dtype != np.uint8 or a.ndim != 1 or f.read(1)
                        or hashlib.sha256(a).hexdigest() != h):
                    raise ValueError("Archive digest mismatch")


def pack_bank(cfg, inputs, output, fetch):
    out = guard(output)
    if out.name != "hest_bank" or cfg["cache"] != PREFIX:
        raise ValueError("Require separate hest_bank and exact HEST prefix")
    sections = {}
    for row in cfg["rows"]:
        sid = row["id"]
        if not re.fullmatch("[A-Z]+[0-9]+", sid) or sid in sections or sid.startswith(("GSM", "GSE")):
            raise ValueError("Invalid HEST ID")
        sections[sid] = [PREFIX + "sections/" + sid + "/" + name
                         for name in ("meta.json", "features.npz", "units.npz", sid + ".h5ad")]
    if not sections or set(inputs) != {k for group in sections.values() for k in group} or not all(
            re.fullmatch("[0-9a-f]{64}", h) for h in inputs.values()):
        raise ValueError("Invalid HEST inventory")
    out.mkdir(parents=True, exist_ok=True)
    for row in cfg["rows"]:
        sid = row["id"]
        dest = guard(out / (sid + ".npz"))
        marker = json.loads(fetch(PREFIX + "done/" + sid + ".json"))
        if digest(marker) != row["metadata_sha256"]:
            raise ValueError("Completion marker mismatch " + sid)
        hashes = [inputs[key] for key in sections[sid]]
        if dest.exists():
            verify_archive(dest, hashes)
            continue
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            archive = Path(tmp) / (sid + ".npz")
            with zipfile.ZipFile(archive, "x", allowZip64=True) as z:
                for key, h in zip(sections[sid], hashes):
                    raw = fetch(key)
                    if hashlib.sha256(raw).hexdigest() != h:
                        raise ValueError("Original digest mismatch " + key)
                    with z.open(h + ".npy", "w", force_zip64=True) as f:
                        np.lib.format.write_array(f, np.frombuffer(raw, np.uint8), allow_pickle=False)
                    del raw
            verify_archive(archive, hashes)
            archive.replace(dest)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)
    source, out = guard(args.source), guard(args.output)
    if out == source or out in source.parents or source in out.parents or out.name != "hest_bank":
        parser.error("Require separate hest_bank")
    cfg = json.loads(guard(source / "MANIFEST_V1.json").read_bytes())
    inputs = json.loads(guard(source / "inputs.json").read_bytes())
    if cfg.pop("sha256") != MANIFEST or digest(cfg) != MANIFEST or digest(inputs) != INPUTS:
        raise ValueError("Unpinned Phase 3 source")
    import gcsfs
    pack_bank(cfg, inputs, out, gcsfs.GCSFileSystem().cat_file)


if __name__ == "__main__":
    main()
