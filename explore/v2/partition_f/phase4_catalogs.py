"""Offline, count-free gene catalog reader and cohort panel builder for Phase 4.

HARD SEAL. The only function that opens a source catalog is read_catalogs, and it first requires
amendment V1.1 or V2 signed by the coordinator. Both committed drafts are unsigned and grant nothing.
There is no network client. A custodian places independent copies of the 39 authorized objects in
one folder that holds nothing else. Matrices, barcodes, HDF5 and GSE250346 are refused by name.

Custodian, with catalog access and no staged access:
    python -B phase4_catalogs.py read --source DIR --release ROOT --amendment SIGNED.json \
        --public-key KEY.pem --log NEW_LOG.jsonl
Panel builder, which sees only the normalized catalogs in the release. "union" prints the ordered
union of both panels, which phase4_predict.py requires as the STPath vocabulary:
    python -B phase4_catalogs.py union --release ROOT --public-key KEY.pem
    python -B phase4_catalogs.py panel --release ROOT --public-key KEY.pem --vocabularies V.json

V.json is {"molf": {"vocabulary": [...], "vocabulary_file_sha256": "..."}, "stpath": {...}}, with
genes named as in the Phase 3 panel. Matching, validation and reconstruction live in
phase4_eval.py, so this builder and the freeze verifier share one implementation.

The signed amendment selects the rules. V1.1 rejects every duplicate symbol and non-ENSG row. V2 accepts
and logs duplicate symbols off the Phase 3 panel, and HPV rows from the declared F2 reference.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import zlib
from datetime import datetime, timezone
from pathlib import Path

import phase4_eval as ev

HERE = Path(__file__).resolve().parent
DRAFT = "catalog_amendment_v1_1_draft.json"
DRAFT_TEXT = "CATALOG_AMENDMENT_V1_1_DRAFT.md"
UNSIGNED = "DRAFT \u2014 UNSIGNED \u2014 GRANTS NO READ ACCESS"
MAX_BYTES = 16 << 20  # Decompressed limit. A whole-genome catalog is about 2 MB.
MAX_ROWS = 100_000
DENIED = ("matrix", "barcodes", ".h5", ".hdf5", ".mtx", ".loom", "gse250346", "staging_f", "gs:")


class CatalogError(ev.FreezeError):
    """A catalog was refused. The message names the rule and never quotes the content."""


def _require(ok, message):
    if not ok:
        raise CatalogError(message)


# ---------------------------------------------------------------- 1. amendment


def draft_amendment(text_sha256):
    """The machine-readable draft. Every approval field is empty or false."""
    return dict(
        status=UNSIGNED, signed=False, authorized=False, catalog_access_authorized=False,
        **ev.catalog_amendment_design(), custodian=None, signer=None, utc_ts=None,
        text_sha256=text_sha256, provenance_evidence=None, signature=None,
    )


def draft_amendment_v2():
    """The V2 draft from phase4_protocol_v2.json, with the V2 digests that a signature must cover."""
    return dict(ev.PROTOCOL_V2["catalog_amendment"], **ev.catalog_amendment_design_v2())


# ---------------------------------------------------------------- 2. strict parser


def _inflate(raw):
    """Decompress exactly one complete gzip member with a bounded output size."""
    stream = zlib.decompressobj(wbits=31)  # gzip only. zlib checks the CRC and the length.
    try:
        data = stream.decompress(raw, MAX_BYTES + 1)
    except zlib.error:
        raise CatalogError("Invalid gzip stream") from None
    _require(len(data) <= MAX_BYTES, "Oversize decompressed stream")
    _require(stream.eof, "Truncated gzip stream")
    _require(not stream.unused_data, "Extra gzip member or trailing payload")
    return data


def _check_rows(ids, names, cohort, version):
    """Return the rows that V2 discloses, or None under the V1.1 rules."""
    if version == "2.0":
        return ev.check_catalog_rows_v2(ids, names, cohort)
    _require(version == "1.1", "Unknown amendment version")
    return ev.check_catalog_rows(ids, names)


def parse_catalog_gzip_bytes(raw, entry, version="1.1"):
    """Return (gene_ids, symbols) of one allowlisted catalog.

    version is the amendment version whose row rules apply.

    entry must equal an allowlist record exactly: accession, GSM, filename, URL, size and digest.
    Two F2 sections share their bytes with excluded sections, so a digest alone is not an identity.
    """
    allowed = {gsm: (e, cohort) for cohort, v in ev.catalog_allowlist().items() for gsm, e in v.items()}
    known, cohort = allowed.get(entry.get("gsm") if isinstance(entry, dict) else None, (None, None))
    _require(known is not None and known == entry, "The catalog is not on the allowlist")
    _require(isinstance(raw, bytes) and len(raw) == entry["size_bytes"], "Compressed size mismatch")
    _require(hashlib.sha256(raw).hexdigest() == entry["sha256"], "Compressed digest mismatch")
    try:
        text = _inflate(raw).decode("utf-8")
    except UnicodeDecodeError:
        raise CatalogError("The catalog is not UTF-8") from None
    lines = text.split("\n")
    if lines[-1] == "":
        lines.pop()
    _require(0 < len(lines) <= MAX_ROWS, "Invalid number of catalog rows")
    ids, names = [], []
    for row, line in enumerate(lines, 1):
        fields = line.split("\t")
        _require(len(fields) == 3 and all(f and f == f.strip() and f.isprintable() for f in fields),
                 f"Catalog row {row}: need exactly three nonempty fields")
        _require(fields[2] == ev.FEATURE_TYPE, f"Catalog row {row}: unexpected feature type")
        ids.append(fields[0])
        names.append(fields[1])
    _check_rows(ids, names, cohort, version)
    return ids, names


# ---------------------------------------------------------------- 3. authorized read


def _now():
    return datetime.now(timezone.utc).isoformat(timespec="microseconds")


def _apart(a, b):
    return a != b and a not in b.parents and b not in a.parents


def _check_source(source, allowed):
    """List the custodian folder by name only. It must hold exactly the authorized objects."""
    source = Path(source)
    _require(not any(d in str(Path(os.path.abspath(source))).lower() for d in DENIED),
             "The source folder has a denied name")
    root = ev._release_root(source)  # Rejects links in the path and "..".
    names = set(os.listdir(root))
    _require(not any(d in n.lower() for n in names for d in DENIED),
             "The source folder holds a denied object")
    wanted = {e["filename"] for e in allowed}
    _require(names == wanted, "The source folder must hold exactly the authorized catalogs")
    return root


def _read_source(root, entry):
    """Read one plain file whose name and size already match."""
    full = root / entry["filename"]
    before = os.lstat(full)
    _require(not ev._is_link(before), "Source catalog is a link")
    ev._check_file(before, entry["filename"])
    _require(before.st_size == entry["size_bytes"], "Compressed size mismatch")
    with open(full, "rb") as f:
        _require(os.path.samestat(before, os.fstat(f.fileno())), "Source catalog was replaced")
        return f.read(entry["size_bytes"] + 1)


def read_catalogs(source, amendment, trusted_public_key_pem, log_path, release_root=None):
    """Read all 39 authorized catalogs and return {cohort: {"catalogs", "log"}}.

    The signature is checked before any path is touched. log_path must be a new file outside the
    source and the release. It records every attempt before the object is opened. The first
    anomaly stops the run: keep that log, quarantine the object and review the exposure.
    """
    sha = ev.check_catalog_amendment(amendment, trusted_public_key_pem)
    version = ev.amendment_version(amendment)
    allowed = ev.catalog_allowlist()
    root = _check_source(source, [e for c in allowed.values() for e in c.values()])
    log_path = Path(os.path.abspath(log_path))
    _require(_apart(root, log_path), "Keep the access log outside the source folder")
    if release_root is not None:
        release = Path(os.path.abspath(release_root))
        _require(_apart(root, release) and _apart(release, log_path),
                 "Keep the source, the access log and the release apart")
    code = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    out = {}
    with open(log_path, "xb") as f:

        def log(cohort, entry, outcome):
            item = dict(utc_ts=_now(), operator=amendment["custodian"], code_sha256=code,
                        amendment_sha256=sha, **entry, outcome=outcome)
            f.write((json.dumps(item) + "\n").encode())
            f.flush()
            os.fsync(f.fileno())
            out[cohort]["log"].append(item)

        for cohort, entries in allowed.items():
            out[cohort] = dict(catalogs={}, log=[])
            for gsm, entry in entries.items():
                log(cohort, entry, "ATTEMPT")
                try:
                    ids, names = parse_catalog_gzip_bytes(_read_source(root, entry), entry, version)
                except BaseException:
                    log(cohort, entry, "REJECTED")
                    raise
                log(cohort, entry, "ACCEPTED")
                catalog = dict(cohort=cohort, source=entry, feature_type=ev.FEATURE_TYPE,
                               n_rows=len(ids), gene_ids=ids, symbols=names)
                catalog["rows_sha256"] = ev.catalog_rows_digest(catalog)
                if version == "2.0":
                    catalog["reference_rows"] = _check_rows(ids, names, cohort, version)
                out[cohort]["catalogs"][gsm] = catalog
    return out


# ---------------------------------------------------------------- 4. release files


def _open_release(root):
    root = ev._release_root(root)
    _require(not any((root / n).exists() for n in ev.CONTROL), "Frozen release")
    return root


def _write_new(root, name, obj):
    """Write one new JSON file under a compliant path. Never replaces a file. Returns its digest."""
    path = root / ev._check_path(name)
    raw = (json.dumps(obj, separators=(",", ":"), allow_nan=False) + "\n").encode()
    path.parent.mkdir(parents=True, exist_ok=True)
    ev._release_root(path.parent)
    with open(path, "xb") as f:
        f.write(raw)
        f.flush()
        os.fsync(f.fileno())
    return hashlib.sha256(raw).hexdigest()


def _reader(root, name):
    """Return read(member) for one inventory. Each member must match its listed digest."""
    inventory = ev._object(ev._read(root, name), name)
    members = {k: v[0] for k, v in ev._members(inventory, name).items()}

    def read(path):
        if path == name:
            return inventory
        _require(path in members, f"{path} is not listed in {name}")
        raw = ev._read(root, path)
        _require(hashlib.sha256(raw).hexdigest() == members[path], f"Digest mismatch: {path}")
        return ev._object(raw, path)

    return read


def write_assays(release_root, result, amendment, trusted_public_key_pem):
    """Write catalogs/<cohort>/<GSM>.json, the signed amendment and both assay inventories.

    Only normalized metadata enters the release. Source digests are recorded as text. The record
    states how many catalogs were opened and does not claim that no opaque object was opened.
    """
    root = _open_release(release_root)
    sha = ev.check_catalog_amendment(amendment, trusted_public_key_pem)
    amendment_path = ev.AMENDMENT_V2 if ev.amendment_version(amendment) == "2.0" else ev.AMENDMENT
    amendment_file = _write_new(root, amendment_path, amendment)
    out = {}
    for cohort, part in result.items():
        members = [dict(path=amendment_path, sha256=amendment_file, shared=True)]
        for gsm, catalog in part["catalogs"].items():
            path = ev.catalog_path(cohort, gsm)
            members.append(dict(path=path, sha256=_write_new(root, path, catalog)))
        out[cohort] = dict(
            members=members, cohort=cohort, accession=ev.PROTOCOL["cohorts"][cohort]["accession"],
            sections=sorted(part["catalogs"]), amendment_sha256=sha,
            catalog_access_log=part["log"], catalog_objects_opened=len(part["catalogs"]),
            count_matrices_opened=[], barcodes_opened=[], zero_rna_count_access=True,
            reader_sha256=part["log"][0]["code_sha256"])
        name = f"assay_{cohort}.json"
        _write_new(root, name, out[cohort])
        ev.check_assay(_reader(root, name), cohort, trusted_public_key_pem)
    return out


def load_phase3_manifest():
    folder = HERE / "phase3_shootout"
    if not folder.is_dir():
        folder = HERE.parent / "phase3_shootout"
    raw = (folder / "MANIFEST_V1.json").read_bytes()
    _require(hashlib.sha256(raw).hexdigest() ==
             ev.PROTOCOL["phase3_static_sha256"]["MANIFEST_V1.json"], "Manifest pin")
    return ev._object(raw, "MANIFEST_V1.json")


def build_cohort_panel(cohort, catalogs, coverage):
    """Return (panel, column_map) and require both models to cover the full intersection.

    Catalogs with "reference_rows", as read_catalogs returns under V2, follow the V2 rules.
    """
    panel, column_map = ev.reconstruct_cohort_panel(cohort, catalogs, load_phase3_manifest())
    ev.check_model_coverage(panel["symbols"], coverage)
    return panel, column_map


reconstruct_cohort_panel = ev.reconstruct_cohort_panel


def panel_union(release_root, trusted_public_key_pem):
    """Ordered union of both panels, from the authenticated assay members. Writes nothing."""
    root, manifest, found = ev._release_root(release_root), load_phase3_manifest(), set()
    for cohort in ev.PROTOCOL["cohort_order"]:
        _, catalogs = ev.check_assay(_reader(root, f"assay_{cohort}.json"), cohort,
                                     trusted_public_key_pem)
        found |= set(ev.reconstruct_cohort_panel(cohort, catalogs, manifest)[0]["symbols"])
    return [g for g in manifest["panel"] if g in found]


def write_panels(release_root, trusted_public_key_pem, coverage):
    """Build both panels from the authenticated assay members, then write and re-verify them."""
    root, built = _open_release(release_root), {}
    for cohort in ev.PROTOCOL["cohort_order"]:
        _, catalogs = ev.check_assay(_reader(root, f"assay_{cohort}.json"), cohort,
                                     trusted_public_key_pem)
        built[cohort] = catalogs, *build_cohort_panel(cohort, catalogs, coverage)
    out = {}
    for cohort, (catalogs, panel, column_map) in built.items():
        members = [dict(path=p, sha256=_write_new(root, p, obj))
                   for p, obj in zip(ev.panel_paths(cohort), (column_map, coverage))]
        name = f"panel_{cohort}.json"
        out[cohort] = dict(members=members, **panel, zero_rna_count_access=True)
        _write_new(root, name, out[cohort])
        ev.check_panel(_reader(root, name), cohort, catalogs, load_phase3_manifest())
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    read, union, panel = (commands.add_parser(name) for name in ("read", "union", "panel"))
    for p in (read, union, panel):
        p.add_argument("--release", required=True, type=Path)
        p.add_argument("--public-key", required=True, type=Path, help="Coordinator key, from outside the release")
    for name in ("--source", "--amendment", "--log"):
        read.add_argument(name, required=True, type=Path)
    panel.add_argument("--vocabularies", required=True, type=Path)
    args = parser.parse_args(argv)
    key = args.public_key.read_bytes()
    if args.command == "read":
        amendment = ev._object(args.amendment.read_bytes(), "amendment")
        ev.check_catalog_amendment(amendment, key)
        _open_release(args.release)
        result = read_catalogs(args.source, amendment, key, args.log, args.release)
        write_assays(args.release, result, amendment, key)
    elif args.command == "union":
        print(json.dumps(panel_union(args.release, key)))
    else:
        write_panels(args.release, key, ev._object(args.vocabularies.read_bytes(), "vocabularies"))


if __name__ == "__main__":
    main()
