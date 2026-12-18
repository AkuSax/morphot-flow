"""Per-cell source counts from a Xenium ``transcripts.csv(.gz)`` under named definitions.

Count definitions (recovery-s02 brief):

- ``D1``: whole cell (any transcript assigned to a cell), qv >= 20, controls removed.
- ``D2``: nucleus overlap, no qv filter, controls removed (source study code).
- ``D3``: nucleus overlap, qv >= 20, controls removed.

The file is streamed in chunks. Cell identifiers stay in memory and are never
written or printed by this module. ``transcripts.csv.gz`` carries no cell
centroid, so ``centroid`` is a proxy: the mean location of every transcript
assigned to the cell (any qv, controls included). It is not the segmentation
centroid that a release stores.
"""
import numpy as np

__all__ = ["DEFINITIONS", "CONTROL_PREFIXES", "is_control", "read_transcripts"]

DEFINITIONS = {
    "D1": {"nucleus": False, "min_qv": 20.0},
    "D2": {"nucleus": True, "min_qv": None},
    "D3": {"nucleus": True, "min_qv": 20.0},
}
# GEO README: NegControlProbe, NegControlCodeword, UnassignedCodeword. BLANK is the
# name later Xenium versions use for unassigned codewords.
CONTROL_PREFIXES = ("NegControlProbe", "NegControlCodeword", "UnassignedCodeword", "BLANK")
UNASSIGNED = "UNASSIGNED"
COLUMNS = ("cell_id", "overlaps_nucleus", "feature_name", "x_location", "y_location", "qv")


def is_control(name):
    return name.upper().startswith(tuple(p.upper() for p in CONTROL_PREFIXES))


def _index(values, table):
    """Map an array of hashable values to stable integer codes, extending ``table``."""
    import pandas as pd
    codes, uniques = pd.factorize(values)
    lookup = np.empty(len(uniques), dtype=np.int64)
    for k, value in enumerate(uniques):
        lookup[k] = table.setdefault(value, len(table))
    return lookup[codes]


def read_transcripts(path, chunksize=1_000_000):
    """Stream a transcripts table and return per-cell counts for D1, D2 and D3.

    Returns a dict:

    - ``cells``: list of cell ids in first-seen order (real identifiers: keep private)
    - ``features``: sorted panel feature names (controls removed)
    - ``counts``: {definition: int32 array [cells, features]}
    - ``centroid``: float64 [cells, 2] mean x, y of all assigned transcripts (proxy)
    - ``stats``: aggregate counts (rows, unassigned, low-qv, nucleus, control rows per definition)
    """
    import pandas as pd

    cell_table, feat_table = {}, {}
    pieces = {name: [] for name in DEFINITIONS}
    xy_sum, xy_n = [], []
    stats = {"rows": 0, "unassigned_rows": 0, "low_qv_rows": 0, "nucleus_rows": 0}
    reader = pd.read_csv(path, usecols=list(COLUMNS), chunksize=chunksize,
                         dtype={"cell_id": str, "feature_name": str, "overlaps_nucleus": "int8",
                                "x_location": "float64", "y_location": "float64",
                                "qv": "float64"})
    for chunk in reader:
        if chunk[list(COLUMNS)].isna().any().any():
            raise ValueError("transcripts contain missing values")
        stats["rows"] += len(chunk)
        stats["low_qv_rows"] += int((chunk["qv"] < 20).sum())
        stats["nucleus_rows"] += int((chunk["overlaps_nucleus"] == 1).sum())
        assigned = chunk["cell_id"].to_numpy() != UNASSIGNED
        stats["unassigned_rows"] += int((~assigned).sum())
        chunk = chunk[assigned]
        cell = _index(chunk["cell_id"].to_numpy(), cell_table)
        xy_sum.append(np.stack([np.bincount(cell, chunk["x_location"].to_numpy()),
                                np.bincount(cell, chunk["y_location"].to_numpy())], 1))
        xy_n.append(np.bincount(cell))
        feature = _index(chunk["feature_name"].to_numpy(), feat_table)
        nucleus = chunk["overlaps_nucleus"].to_numpy() == 1
        good_qv = chunk["qv"].to_numpy() >= 20
        for name, rule in DEFINITIONS.items():
            keep = np.ones(len(chunk), bool)
            if rule["nucleus"]:
                keep &= nucleus
            if rule["min_qv"] is not None:
                keep &= good_qv
            pieces[name].append((cell[keep], feature[keep]))

    n_cells, n_feat = len(cell_table), len(feat_table)
    names = [None] * n_feat
    for value, code in feat_table.items():
        names[code] = value
    panel = sorted(n for n in names if not is_control(n))
    column = np.full(n_feat, -1, dtype=np.int64)
    for j, name in enumerate(panel):
        column[feat_table[name]] = j
    stats["features_total"] = n_feat
    stats["control_features"] = n_feat - len(panel)

    counts = {}
    for name, parts in pieces.items():
        matrix = np.zeros((n_cells, len(panel)), dtype=np.int32)
        control_rows = 0
        for cell, feature in parts:
            col = column[feature]
            ok = col >= 0
            control_rows += int((~ok).sum())
            np.add.at(matrix, (cell[ok], col[ok]), 1)
        counts[name] = matrix
        stats[f"control_rows_{name}"] = control_rows
    total = np.zeros((n_cells, 2))
    total_n = np.zeros(n_cells)
    for s, n in zip(xy_sum, xy_n):
        total[:len(s)] += s
        total_n[:len(n)] += n
    cells = [None] * n_cells
    for value, code in cell_table.items():
        cells[code] = value
    return {"cells": cells, "features": panel, "counts": counts,
            "centroid": total / np.maximum(total_n, 1)[:, None], "stats": stats}
