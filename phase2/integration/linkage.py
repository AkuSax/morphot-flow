"""Check private metadata exports offline. Never print names or row values."""
import json

from .records import LOCAL, digest, encode


def donor_ids(items):
    ids = unique_ids(items)
    unknown = {"unknown", "na", "n/a", "nan", "none", "null", "missing", "unk", "?"}
    if any(value.casefold() in unknown for value in ids):
        raise ValueError("unknown donor")
    return ids


def unique_ids(items):
    if (not isinstance(items, list) or not items
            or any(not isinstance(s, str) or not s.strip() or s != s.strip() for s in items)
            or len(items) != len(set(items))):
        raise ValueError("expected unique nonempty identifiers")
    return items


def cohort(meta):
    samples = unique_ids(meta["samples"])
    genes = unique_ids(meta["genes"])
    mapping = meta["sample_to_donor"]
    if not isinstance(mapping, dict) or set(mapping) != set(samples):
        raise ValueError("incomplete sample mapping")
    donors = set(donor_ids(list(dict.fromkeys(mapping.values()))))
    if not isinstance(meta["revision"], str) or not meta["revision"].strip():
        raise ValueError("missing revision")
    return genes, donors


def audit(meta):
    """Require harmonized gene IDs. Keep the spatial assay order."""
    panel, cases = cohort(meta["spatial"])
    genes, references = cohort(meta["atlas"])
    lookup = set(genes)
    shared = [gene for gene in panel if gene in lookup]
    report = dict(spatial_genes=len(panel), atlas_genes=len(genes), shared_genes=len(shared),
                  panel_sha256=digest(encode(shared)), spatial_donors=len(cases),
                  atlas_donors=len(references), overlapping_donors=None,
                  metadata_sha256=digest(encode(meta)))
    link = meta.get("linkage")
    if link is not None:
        if not isinstance(link["evidence"], str) or not link["evidence"].strip():
            raise ValueError("missing linkage evidence")
        for key, expected in (("spatial", cases), ("atlas", references)):
            if not isinstance(link[key], dict) or set(link[key]) != expected:
                raise ValueError("incomplete crosswalk")
            donor_ids(list(link[key].values()))
        report["overlapping_donors"] = len(set(link["spatial"].values()) & set(link["atlas"].values()))
    return report


def read_object(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate metadata key")
    return obj


def main():
    path = LOCAL / "metadata.json"
    try:
        meta = json.loads(path.read_bytes(), object_pairs_hook=read_object)
        report = audit(meta)
    except (OSError, KeyError, ValueError, TypeError):
        raise SystemExit("Missing or invalid private metadata. Check the documented schema.") from None
    print(json.dumps(report, sort_keys=True))
    if not report["shared_genes"] or report["overlapping_donors"] != 0:
        raise SystemExit("Unresolved donor linkage, donor overlap or empty gene panel.")


if __name__ == "__main__":
    main()
