"""Build a niche batch from aligned patch rows."""

from collections.abc import Mapping, Sequence

import numpy as np

__all__ = ["make_batch"]


def _text(value, field):
    if (not isinstance(value, str) or not value or value != value.strip()
            or "\x00" in value):
        raise ValueError(f"Expected a nonempty {field} without surrounding whitespace")
    return value


def _vector(value, field, width):
    array = np.asarray(value)
    counts = field == "spot_gexp"
    if counts and array.shape == (1, width):
        array = array[0]
    if (array.ndim != 1 or not array.size
            or (width is not None and array.size != width)):
        raise ValueError(f"Invalid {field} shape")
    if array.dtype.kind not in "iuf" or not np.isfinite(array).all():
        raise ValueError(f"Expected finite real values in {field}")
    if counts and (np.any(array < 0) or np.any(array != np.floor(array))):
        raise ValueError("Expected nonnegative integer counts")
    with np.errstate(over="ignore", invalid="ignore"):
        result = array.astype(np.float32, copy=False)
        if not np.isfinite(result).all():
            raise ValueError(f"{field} exceeds float32 range")
        if counts and not np.array_equal(result.astype(array.dtype), array):
            raise ValueError("Cannot preserve exact counts in float32")
    return result


def make_batch(rows, donors, genes):
    """Preserve row order and the caller's verified panel order. Use only img_embed for X."""
    if not isinstance(rows, list) or not rows or not isinstance(donors, Mapping):
        raise ValueError("Supply a nonempty row list and a sample-to-patient mapping")
    if (isinstance(genes, (str, bytes)) or not isinstance(genes, (Sequence, np.ndarray))
            or (isinstance(genes, np.ndarray) and genes.ndim != 1)):
        raise ValueError("Supply an ordered sequence of gene names")
    panel = [_text(gene, "gene") for gene in genes]
    if not panel or len(set(panel)) != len(panel):
        raise ValueError("Supply a nonempty panel of unique genes")

    keys, samples, patients = [], [], []
    seen = set()
    X = None
    Y = np.empty((len(rows), len(panel)), dtype=np.float32)
    for i, row in enumerate(rows):
        if not isinstance(row, Mapping) or not {"name", "row_id", "img_embed", "spot_gexp"} <= row.keys():
            raise ValueError("Missing required patch fields")
        key = _text(row["row_id"], "row_id")
        if key in seen:
            raise ValueError("Duplicate row_id")
        seen.add(key)
        sample = _text(row["name"], "sample")
        patient = _text(donors.get(sample), "patient ID")
        if patient.casefold() in {"unknown", "na", "n/a", "nan", "none", "null", "missing", "unk", "?"}:
            raise ValueError("Unknown patient ID")
        keys.append(key)
        samples.append(sample)
        patients.append(patient)

        embedding = _vector(row["img_embed"], "img_embed", None if X is None else X.shape[1])
        if X is None:
            X = np.empty((len(rows), embedding.size), dtype=np.float32)
        X[i] = embedding
        Y[i] = _vector(row["spot_gexp"], "spot_gexp", len(panel))
    return dict(row_id=np.asarray(keys), sample=np.asarray(samples),
                patient=np.asarray(patients), genes=np.asarray(panel), X=X, Y=Y)
