"""Rebuild the metadata lock without section counts."""

import csv
import hashlib
import json
from pathlib import Path

import learning_curves as lc

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
LOCK = HERE / "MANIFEST_V1.json"
PROGRAMS = {
    "collagen": "COL4A1 COL4A2 COL5A1 COL5A2",
    "epithelium": "KRT14 KRT16 KRT6B EPCAM",
    "B_cell": "CD79A CD79B MS4A1",
    "replication": "MCM3 MCM5 MCM6 MCM7 MKI67 TOP2A",
    "contractile": "ACTA2 TAGLN",
    "vascular": "VWF CD34",
    "interferon": "CXCL9 CXCL10 CXCL11",
    "cadherin": "CDH1 CDH3 CDH11 CDH13",
    "cyclin": "CCNA2 CCND1 CCND2 CCND3",
}
# Study-local patient labels remain local unless a section override is curated.
LINKS = {"donor": {}, "study_link": {}, "title_merge": "COLON MAP:"}
GRID = [0.0, 0.125, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0]
RULE = dict(
    G=0.001,
    panel=0.005,
    program_tolerance=0.0,
    alpha=0.05,
    adjustment="Bonferroni across G, panel and each program",
    tie="lexical arm",
    missing="abort",
    comparison="last two folds only",
    baseline="Rule A",
    fallback="Rule A",
    program_loss="absolute covariance and contrast errors",
)
ROLES = dict.fromkeys("tissue hematoxylin total separable".split(), "control")
ROLES.update(
    {
        f"ridge_{k}_{e}": "candidate"
        for k in ("raw", "centered", "cp", "clr", "pearson")
        for e in ([0.1, 0.5, 1.0] if k == "clr" else [0.5])
    }
)
ROLES.update(
    dict.fromkeys(
        "raw cp mult equal nb shared separate detached source_subtracted cosine bleep".split(),
        "candidate",
    )
)
ROLES.update(
    poisson="sanity_duplicate", normalized="sanity_duplicate", subtracted="transductive"
)
for orth in (False, True):
    for contrast in (None, "positive", "random", "matched", "pathway"):
        if orth or contrast:
            ROLES[f"challenge_{orth}_{contrast}"] = "candidate"


def digest(obj):
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()
    ).hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def validate(cfg):
    panel = cfg["panel"]
    n = len(panel)
    if n < 2 or len(set(panel)) != n or not all(panel):
        raise ValueError("Panel")
    pairs = cfg["pairs"]
    if (
        not pairs
        or any(len(a) != 2 for a in pairs)
        or len({tuple(sorted(a)) for a in pairs}) != len(pairs)
    ):
        raise ValueError("Pairs")
    if not cfg["programs"] or "near_identical" in cfg["programs"]:
        raise ValueError("Programs")
    for group in [*pairs, *cfg["programs"].values()]:
        if (
            len(group) < 2
            or len(set(group)) != len(group)
            or any(type(i) is not int or not 0 <= i < n for i in group)
        ):
            raise ValueError("Invalid gene indices")
    if (
        cfg["simple"] != dict(kind="mult", mode="separate")
        or cfg["arms"] != ROLES
        or cfg["grid"] != GRID
        or cfg["rule"] != RULE
        or cfg["steps"] <= 0
        or not cfg["seeds"]
        or len(set(cfg["seeds"])) != len(cfg["seeds"])
    ):
        raise ValueError("Model lock")
    if cfg["ridge_grid"] != [1, 100, 10000] or any(
        type(s) is not int or s < 0 for s in cfg["seeds"]
    ):
        raise ValueError("Invalid ridge options or seeds")
    rows = cfg["rows"]
    if len({r["id"] for r in rows}) != len(rows):
        raise ValueError("Repeated section")
    if not cfg["holdout"] or not set(cfg["holdout"]) < set(range(cfg["folds"])):
        raise ValueError("Independent evaluation folds required")
    for train, test in lc.folds(rows, cfg["folds"]):
        train = [i for i in train if rows[i]["fold"] not in cfg["holdout"]]
        if len({rows[i]["component_id"] for i in train}) < 3:
            raise ValueError("Insufficient components for nested calibration")


def build():
    summary = read(ROOT / "hest_cache/run_summary.json")
    genes = read(ROOT / "visium_prospective/gene_strata.json")["strata"]
    mapping = read(ROOT / "phase1_ledger/ref/stpath/utils_data_symbol2ensembl.json")
    mapping_up = {k.upper(): v for k, v in mapping.items()}
    cov = read(HERE / "assay_panel_coverage.json")
    with (ROOT / "visium_prospective/ref/data_Hest_Bench_HEST_v1_1_0.csv").open(
        encoding="utf8"
    ) as f:
        species = {r["id"]: r["species"] for r in csv.DictReader(f)}
    source = {r["id"]: r for r in lc.ledger()}
    ids = sorted(source)
    if (
        len(ids) != 389
        or ids != sorted(summary["section_ids"])
        or summary["n_integer_counts_true"] != 389
    ):
        raise ValueError("Ledger mismatch")
    rows = []
    for sid in ids:
        r = source[sid]
        meta = read(ROOT / f"hest_cache/done_meta/{sid}.json")
        if (
            species[sid] != "Homo sapiens"
            or meta["id"] != sid
            or not meta["is_integer_counts"]
            or meta["ledger_meta"]["st_technology"] != "Visium"
        ):
            raise ValueError(sid)
        rows.append(
            dict(
                id=sid,
                study=r["study"],
                donor=LINKS["donor"].get(sid, r["donor"]),
                study_link=LINKS["study_link"].get(sid),
                organ=r["organ"],
                preservation=r["preservation_method"],
                species=species[sid],
                assay="Visium",
                metadata_sha256=digest(meta),
                gene_order=meta["var_names_sha256"],
                n=meta["n_aligned"],
            )
        )
    for r, label in zip(rows, lc.component_ids(rows)):
        r["component_id"] = str(label)
    for fold, (_, test) in enumerate(lc.folds(rows, 5)):
        for i in test:
            rows[i]["fold"] = fold
    panel = sorted(cov["exact_common_389_genes"])
    prog_genes = sorted(set(" ".join(PROGRAMS.values()).split()))
    if not set(prog_genes) <= set(panel):
        raise ValueError("Program genes missing from common 389-section panel")
    ensembl_map = {g: mapping.get(g) or mapping_up.get(g.upper()) for g in panel}
    if (
        not set(panel) <= genes.keys()
        or any(v is None for v in ensembl_map.values())
        or len(set(ensembl_map.values())) != len(panel)
    ):
        raise ValueError("Panel metadata")

    def indices(names):
        return [panel.index(g) for g in names.split()]

    cfg = dict(
        version=1,
        rows=rows,
        sections=ids,
        exclusions=[],
        links=LINKS,
        cache=summary["gcs_prefix"],
        cache_version=digest(summary),
        encoder="uni2h",
        panel=panel,
        ensembl=ensembl_map,
        programs={k: indices(v) for k, v in PROGRAMS.items()},
        pairs=[indices(x) for x in ("COL4A1 COL4A2", "CD79A CD79B", "MCM5 MCM6")],
        arms=ROLES,
        simple=dict(kind="mult", mode="separate"),
        steps=2000,
        seeds=[0, 1, 2],
        folds=5,
        holdout=[3, 4],
        split_seed=0,
        grid=GRID,
        temperature_tie="lowest",
        temperature_weight="equal component",
        ridge_grid=[1, 100, 10000],
        rule=RULE,
        floor=0.001,
        curves=dict(
            cap=64,
            repeats=10,
            donors=[4, 8],
            studies=[2, 3],
            fixed_donors=3,
            coverage=[1, 2],
        ),
    )
    validate(cfg)
    return dict(cfg, sha256=digest(cfg))


def load(path=LOCK):
    cfg = read(path)
    expected = cfg.pop("sha256")
    if digest(cfg) != expected or expected != PIN:
        raise ValueError("Manifest hash mismatch")
    validate(cfg)
    return dict(cfg, sha256=expected)


PIN = "b3d4059f51ee4ca95187fb9df4e0a76775e7cfd9f5751fc6c0010118ae034f79"
if __name__ == "__main__":
    cfg = build()
    LOCK.write_text(json.dumps(cfg, indent=2, sort_keys=True) + "\n", encoding="utf8")
    print(cfg["sha256"])
