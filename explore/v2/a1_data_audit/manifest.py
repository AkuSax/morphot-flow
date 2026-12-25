"""A1: local asset and provenance audit. Read-only over local/ and explore/vm/new_manifest.json.

python -I explore/v2/a1_data_audit/manifest.py      (from repo root, via .\\run.ps1 python ...)

Writes explore/v2/a1_data_audit/manifest.json and gene_overlap.json. Never loads GSE250346 (sealed).
Tar archives are read as member listings only (tarfile), never extracted. Memory stays small:
NPZ members are read one key at a time.
"""
import collections
import hashlib
import io
import json
import re
import tarfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent
H11 = ROOT / "local/explore/h11/features"
NEW = ROOT / "local/explore/new"
RUNS = ROOT / "local/explore/runs23dec"
SEALED = re.compile(r"GSE250346|distal lung remodeling", re.I)
MISSING = {"", "none", "nan", "?", "unknown", "null"}


def sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while b := f.read(chunk):
            h.update(b)
    return h.hexdigest()


def cell_record(folder, i):
    meta = json.loads((folder / f"{i}.json").read_text())
    with np.load(folder / f"{i}.cells.npz") as z:
        genes = [str(g) for g in z["genes"]]
        dense = z["dense"]
        n_stored = int(z["um"].shape[0])
    with np.load(folder / f"{i}.counts.npz") as z:
        cshape = [int(v) for v in z["shape"]]
    assert cshape[1] == len(genes), (i, cshape, len(genes))
    assert SEALED.search(str(meta.get("study", ""))) is None, f"sealed study in {i}"
    patient = meta.get("patient")
    donor_missing = patient is None or str(patient).strip().lower() in MISSING
    return dict(
        id=i,
        study=meta["study"],
        organ=meta["organ"],
        disease=meta["disease"],
        donor=None if donor_missing else str(patient),
        donor_missing=donor_missing,
        px_um_per_px=round(float(meta["px"]), 5),
        panel=meta.get("panel") or None,
        genes_detected=len(genes),
        genes_list=genes,
        n_cells_raw=int(meta["n_cells"]),
        n_cells_eligible=int(meta["inside"]),
        n_cells_stored=int(meta["sampled"]),
        n_cells_stored_array=n_stored,
        n_dense_core=int(dense.sum()),
        n_spread=int((~dense).sum()),
        full_eligible_cached=int(meta["sampled"]) == int(meta["inside"]),
        eligible_cached_fraction=round(int(meta["sampled"]) / max(1, int(meta["inside"])), 4),
        median_counts=meta.get("median_counts"),
        counts_shape=cshape,
    )


def tar_members(path):
    t = tarfile.open(path, "r:*")
    return [(m.name, m.size) for m in t if m.isfile()]


def npy_header_shape(tar, name):
    buf = tar.extractfile(name)
    ver = np.lib.format.read_magic(buf)
    shape, _, _ = (np.lib.format.read_array_header_1_0 if ver == (1, 0) else np.lib.format.read_array_header_2_0)(buf)
    return list(shape)


def main():
    # ---- 60 HEST sections: local encoder folders
    hest_ids = sorted(p.stem for p in (H11 / "x").glob("*.json"))
    assert len(hest_ids) == 60, len(hest_ids)
    enc_dirs = sorted(p.name for p in H11.iterdir() if p.is_dir() and p.name != "x")
    hest_enc = {e: {p.stem for p in (H11 / e).glob("*.npy")} for e in enc_dirs}

    hest = [cell_record(H11 / "x", i) for i in hest_ids]
    for r in hest:
        r["sets"] = "HEST (h11/features/x)"
        r["encoders"] = [e for e in enc_dirs if r["id"] in hest_enc[e]]
        r["tiles_in_last_runs"] = False
        r["glass_slide_key"] = None  # H&E file identity not stored locally for HEST sections
        r["same_slide_group"] = None

    # ---- external sections: gate keep list + manifest + new feature folder
    gate = json.loads((NEW / "gate.json").read_text())
    keep = [l["id"] for l in gate["lines"] if l["keep"]]
    assert len(keep) == 39 and set(keep) == set(gate["keep"]), len(keep)
    man_path = ROOT / "explore/vm/new_manifest.json"
    manifest_sha = sha256(man_path)
    man = {m["id"]: m for m in json.loads(man_path.read_text())}
    ext = [cell_record(NEW / "x", i) for i in keep]
    new_feat = {p.stem for p in (NEW / "features/uni2h_56").glob("*.npy")}

    def slide_key(m):
        he = m["he"]
        if isinstance(he, list):  # zipped deposit: ["zip", zip URL, inner file]
            return f"{he[1]}::{he[2]}"
        name = he.rsplit("/", 1)[-1]
        return name.split("_")[-1] if "SSc" in name else name

    for r in ext:
        m = man[r["id"]]
        r["sets"] = "external (gate keep)"
        r["encoders"] = ["uni2h_56"] if r["id"] in new_feat else []
        r["glass_slide_key"] = slide_key(m)
        r["he_file"] = m["he"][2] if isinstance(m["he"], list) else m["he"].rsplit("/", 1)[-1]
        r["donor_manifest"] = m["donor"]
        r["study_manifest"] = m["study"]
        r["disease_manifest"] = m["disease"]
        r["note"] = m.get("note", "")
        if r["donor_missing"] and m["donor"] and m["donor"] not in MISSING:
            r["donor"], r["donor_missing"] = m["donor"], False

    # shared H&E files among external sections
    key_count = collections.Counter(r["glass_slide_key"] for r in ext)
    for r in ext:
        r["same_slide_group"] = key_count[r["glass_slide_key"]] > 1
        r["shared_he_file"] = r["same_slide_group"]

    # ---- tar archives (listing only) and tile information
    archives = {}
    lr = RUNS / "last_runs.tar"
    members = tar_members(lr)
    tile_rows = {}
    tar = tarfile.open(lr, "r:")
    for name, size in members:
        if name.startswith("data/tiles/") and name.endswith(".npz"):
            sid = Path(name).stem
            z = np.load(io.BytesIO(tar.extractfile(name).read()))
            tile_rows[sid] = dict(stored=int(z["um"].shape[0]), grid=int(z["grid"]), tissue=int(z["tissue"]))
    tilef = [Path(n).stem for n, _ in members if n.startswith("data/tilef/")]
    tilef_shape = {Path(n).stem: npy_header_shape(tar, n) for n, _ in members if n.startswith("data/tilef/")}
    tar.close()
    archives["last_runs.tar"] = dict(members=len(members), groups={}, sha256=sha256(lr))
    cnt = collections.Counter("/".join(n.split("/")[:2]) for n, _ in members)
    archives["last_runs.tar"]["groups"] = dict(sorted(cnt.items()))
    for r in ext:
        t = tile_rows.get(r["id"])
        if t:
            r["tiles_in_last_runs"] = True
            r["tiles_stored"] = t["stored"]
            r["tiles_grid_candidates"] = t["grid"]
            r["tiles_tissue"] = t["tissue"]
            r["tissue_fraction_of_grid"] = round(t["tissue"] / max(1, t["grid"]), 4)
            r["tile_coverage_of_tissue"] = round(t["stored"] / max(1, t["tissue"]), 4)
        r["tile_features_in_last_runs"] = r["id"] in tilef
        r["tile_feature_shape_in_last_runs"] = tilef_shape.get(r["id"])

    for name, path in [("method_runs.tgz", RUNS / "method_runs.tgz"), ("scales_runs.tgz", RUNS / "scales_runs.tgz")]:
        mem = tar_members(path)
        cnt = collections.Counter("/".join(n.lstrip("/").split("/")[:2]) for n, _ in mem)
        archives[name] = dict(members=len(mem), groups=dict(sorted(cnt.items())), sha256=sha256(path))

    # ---- which external sections have same-slide pairs (followup pair files in last_runs.tar)
    tar = tarfile.open(lr, "r:")
    pair_same = {}
    for name, _ in members:
        if name.startswith("w/pairs/") and name.endswith(".npz"):
            z = np.load(io.BytesIO(tar.extractfile(name).read()))
            pair_same[Path(name).stem] = bool(z["same"])
    tar.close()
    archives["last_runs.tar"]["pair_files"] = len(pair_same)
    archives["last_runs.tar"]["pairs_same_slide"] = sum(pair_same.values())
    for r in ext:
        mine = [(k, v) for k, v in pair_same.items() if k.split("_")[0] == r["id"]]
        r["same_slide_pairs_in_w_pairs"] = sum(v for _, v in mine)
        r["pairs_in_w_pairs"] = len(mine)

    # ---- gene overlap
    def overlap(recs, label):
        sets = [set(r["genes_list"]) for r in recs]
        inter = set.intersection(*sets)
        union = set.union(*sets)
        per_gene = collections.Counter(g for s in sets for g in s)
        studies = collections.defaultdict(set)
        for r in recs:
            for g in r["genes_list"]:
                studies[g].add(r["study"])
        return dict(
            label=label,
            sections=len(recs),
            genes_in_all=len(inter),
            genes_union=len(union),
            genes_per_section_min=min(len(s) for s in sets),
            genes_per_section_max=max(len(s) for s in sets),
            per_gene_section_count_hist=dict(sorted(collections.Counter(per_gene.values()).items())),
            per_gene_study_count_hist=dict(sorted(collections.Counter(len(v) for v in studies.values()).items())),
            per_gene=sorted(
                ({"gene": g, "sections": per_gene[g], "studies": len(studies[g])} for g in union),
                key=lambda d: (-d["sections"], d["gene"]),
            ),
            shared_all_genes=sorted(inter),
        )

    ov_hest = overlap(hest, "HEST-60")
    ov_ext = overlap(ext, "external-39")
    ov_all = overlap(hest + ext, "all-99")
    (OUT / "gene_overlap.json").write_text(json.dumps(dict(HEST=ov_hest, external=ov_ext, all=ov_all), indent=1))

    def strip(ov):
        return {k: v for k, v in ov.items() if k not in ("per_gene", "shared_all_genes")} | {
            "shared_genes_example": ov["shared_all_genes"][:25]}

    for r in hest + ext:
        r.pop("genes_list")

    # ---- merged unit: same rule as explore/vm/stats.py units() (10x datasets of one organ = one unit)
    def merged_units(recs):
        unit = {}
        for r in recs:
            key = f"10x|{r['organ']}" if r["id"].startswith("TENX") else r["study"]
            unit.setdefault(key, set()).add(r["study"])
        groups = []
        for g in unit.values():
            hit = [x for x in groups if x & g]
            groups = [x for x in groups if not x & g] + [set().union(g, *hit)]
        return {r["id"]: min(next(g for g in groups if r["study"] in g)) for r in recs}

    u = merged_units(hest + ext)
    for r in hest + ext:
        r["merged_unit"] = u[r["id"]]

    # ---- provenance checks
    hashes = {
        "explore/vm/new_manifest.json_sha256": manifest_sha,
        "gate.manifest_field": gate["manifest"],
        "gate_manifest_matches": manifest_sha == gate["manifest"],
        "local/explore/new/manifest.json_sha256": sha256(NEW / "manifest.json"),
    }
    out = dict(
        asof="2026-12-23",
        description="A1 local asset and provenance manifest (read-only audit).",
        sealed_check="GSE250346 and distal-lung-remodeling excluded: no sealed study among 99 retained sections.",
        provenance=hashes,
        counts=dict(hest_sections=len(hest), external_retained=len(ext), external_excluded=len(gate["lines"]) - len(ext)),
        excluded_external=[dict(id=l["id"], study=l["study"], donor=l["donor"], reasons=l["reasons"]) for l in gate["lines"] if not l["keep"]],
        retained_sections=hest + ext,
        archives=archives,
        gene_overlap_summary={"HEST-60": strip(ov_hest), "external-39": strip(ov_ext), "all-99": strip(ov_all)},
        full_density_sections=[r["id"] for r in hest + ext if r["full_eligible_cached"]],
        donors_missing=[r["id"] for r in hest + ext if r["donor_missing"]],
    )
    (OUT / "manifest.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(dict(hest=len(hest), ext=len(ext), full=out["full_density_sections"], donors_missing=out["donors_missing"]), indent=1))


if __name__ == "__main__":
    main()
