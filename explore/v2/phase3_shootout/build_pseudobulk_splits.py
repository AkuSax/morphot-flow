"""Rebuild only the Phase 3B metadata lock. Run from this directory or by path."""

import argparse
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np

import learning_curves as lc
import manifest
import metrics
import run

HERE = Path(__file__).resolve().parent
LEDGER = HERE.parent / "phase1_ledger" / "hest_clean_ledger.json"
OUTPUT = HERE / "pseudobulk_splits.json"
LEDGER_HASH = "7c3ea88da948b2232253bda0361a9bca94f5bbb0ac554e3408c36a3d7e23c3b9"
MANIFEST_HASH = "b3d4059f51ee4ca95187fb9df4e0a76775e7cfd9f5751fc6c0010118ae034f79"
CODE_HASH = "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd"
DEV = (0, 1, 2)
ROLES = ("base_spatial_train", "pseudobulk_bags", "query_eval")
ARMS = ("base", "true", "within_tissue", "within_site", "spatial")
TARGETS = {
    "Bowel": ("ZEN36", "MEND33"),
    "Kidney": ("INT1", "NCBI692"),
}


def joined_rows(cfg):
    ledger = manifest.read(LEDGER)
    exclusions = ledger["exclusions"]
    if exclusions["p1_p2_identifier_overlap_hits"] or manifest.digest(ledger) != LEDGER_HASH:
        raise ValueError("Unverified ledger or identifier overlap")
    if cfg["sha256"] != MANIFEST_HASH or run.code_hash() != CODE_HASH:
        raise ValueError("Phase 3 lock changed")
    source = lc.ledger(LEDGER)
    by_id = {r["id"]: r for r in source}
    ids = [r["id"] for r in cfg["rows"]]
    if (len(source) != 389 or sorted(by_id) != ids or ids != cfg["sections"]
            or set(ids).intersection(exclusions["sealed_gse250346_ids"])):
        raise ValueError("Invalid Visium section set")
    rows = []
    for row in cfg["rows"]:
        meta = by_id[row["id"]]
        if (any(row[k] != meta[k] for k in ("study", "donor", "organ"))
                or row["preservation"] != meta["preservation_method"]
                or row["assay"] != "Visium" or row["species"] != "Homo sapiens"
                or row["n"] <= 0):
            raise ValueError(row["id"])
        rows.append(dict(row, study_key=meta["study_key"], chemistry=None,
                         spots_under_tissue=meta["spots_under_tissue"],
                         nb_genes=meta["nb_genes"], disease_state=meta["disease_state"]))
    for fold, (_, indices) in enumerate(lc.folds(rows, cfg["folds"], cfg["split_seed"])):
        if any(rows[i]["fold"] != fold for i in indices):
            raise ValueError("Inconsistent component folds")
    return rows


def summary(rows):
    known = [r for r in rows if r["donor"]]
    return dict(
        sections=len(rows),
        folds=dict(Counter(str(r["fold"]) for r in rows)),
        components=len({r["component_id"] for r in rows}),
        donor_labeled_components=len({r["component_id"] for r in known}),
        studies=len({r["study"] for r in rows}),
        raw_study_keys=len({r["study_key"] for r in rows}),
        known_donors=len({r["donor"] for r in known}),
        missing_donor_sections=len(rows) - len(known),
        preservation=dict(Counter(r["preservation"] for r in rows)),
        unknown_chemistry_sections=sum(r["chemistry"] is None for r in rows),
        aligned_spots=sum(r["n"] for r in rows),
        spots_under_tissue=sum(r["spots_under_tissue"] for r in rows),
    )


def audit(rows):
    return dict(all=summary(rows),
                development=summary([r for r in rows if r["fold"] in DEV]),
                holdout=summary([r for r in rows if r["fold"] not in DEV]))


def check_roles(roles):
    groups = [roles[name] for name in ROLES]
    if any(not group for group in groups):
        raise ValueError("Empty role")
    for group in groups:
        if any(not r["donor"] or r["fold"] not in DEV for r in group):
            raise ValueError("Unknown donor or protected fold")
        if len({r["id"] for r in group}) != len(group):
            raise ValueError("Repeated section")
    for a, b in combinations(groups, 2):
        for key in ("id", "donor", "study", "study_key", "component_id"):
            if {r[key] for r in a} & {r[key] for r in b}:
                raise ValueError("Overlapping " + key)
    bags = groups[1]
    if len({r["donor"] for r in bags}) != len(bags):
        raise ValueError("Repeated bag donor")


def shuffle_maps(bags, seed):
    # As in lc.gate, cycle a random ordering within each stratum.
    # A second draw must change every assigned source relative to the first.
    rng = np.random.default_rng(seed)
    maps = {}
    for name, keys in (("within_tissue", ("organ",)),
                       ("within_site", ("organ", "component_id"))):
        strata = defaultdict(list)
        for r in bags:
            strata[tuple(r[k] for k in keys)].append(r["id"])
        mapping = {}
        for ids in strata.values():
            if len(ids) < 2:
                raise ValueError("Singleton shuffle stratum")
            for _ in range(1000):
                rng.shuffle(ids)
                cycle = dict(zip(ids, ids[1:] + ids[:1]))
                if all(maps.get("within_tissue", {}).get(i) != j for i, j in cycle.items()):
                    mapping.update(cycle)
                    break
            else:
                raise ValueError("No second distinct shuffle")
        maps[name] = mapping
    return maps


def build():
    cfg = manifest.load()
    rows = joined_rows(cfg)
    eligible = {r["id"]: r for r in rows if r["fold"] in DEV and r["donor"]}
    base = [r for r in eligible.values() if r["organ"] in ("Bladder", "Skin")]
    splits = {}
    for organ, (bag_id, query_id) in TARGETS.items():
        bag_component = eligible[bag_id]["component_id"]
        query_component = eligible[query_id]["component_id"]
        target = [r for r in eligible.values() if r["organ"] == organ]
        candidates = [r for r in target if r["component_id"] == bag_component]
        # Use one whole section per donor, with maximum aligned support.
        best = {}
        for row in sorted(candidates, key=lambda r: (-r["n"], r["id"])):
            best.setdefault(row["donor"], row)
        bags = sorted(best.values(), key=lambda r: r["id"])
        query = [r for r in target if r["component_id"] == query_component]
        roles = dict(zip(ROLES, (base, bags, query)))
        check_roles(roles)
        splits[organ] = dict(
            **roles,
            summaries={k: summary(v) for k, v in roles.items()},
            unused_bag_siblings=[r["id"] for r in candidates if r not in bags],
            shuffles={str(s): shuffle_maps(bags, s) for s in cfg["seeds"]},
        )
    return dict(
        version=1, ledger_sha256=LEDGER_HASH, manifest_sha256=MANIFEST_HASH,
        code_hash=CODE_HASH, development_folds=list(DEV), holdout=cfg["holdout"],
        seeds=cfg["seeds"], steps=cfg["steps"], encoder=cfg["encoder"],
        panel_sha256=manifest.digest(cfg["panel"]), programs=cfg["programs"],
        pairs=cfg["pairs"], thresholds={k: cfg["rule"][k] for k in
                                      ("G", "panel", "program_tolerance")},
        totals=audit(rows),
        organs={o: audit([r for r in rows if r["organ"] == o])
                for o in sorted({r["organ"] for r in rows})},
        splits=splits,
    )


def passes_gate(records, protocol):
    """Check complete section scores after the data and training audits pass.

    Records are (organ, seed, arm, section_id, scores) tuples. Use the
    metrics.section_scores fields G, panel, delta_G_spatial and programs.
    Reject malformed records. Return False for a complete negative screen.
    """
    names = sorted(protocol["programs"]) + ["near_identical"]
    rule = protocol["thresholds"]
    scores = {}
    for organ, seed, arm, sid, result in records:
        key = organ, seed, arm, sid
        if type(seed) is not int or key in scores or set(result["programs"]) != set(names):
            raise ValueError("Invalid pairing or program set")
        values = [result["G"], result["panel"], result["delta_G_spatial"]]
        for name in names:
            p = result["programs"][name]
            values.append(sum(abs(p["pred"][k] - p["obs"][k]) for k in ("cov", "contrast")))
        vector = np.asarray(values, dtype=float)
        if vector.shape != (3 + len(names),) or not np.isfinite(vector).all():
            raise ValueError("Invalid section scores")
        scores[key] = vector
    expected = {
        (o, seed, arm, r["id"])
        for o, split in protocol["splits"].items()
        for seed in protocol["seeds"] for arm in ARMS for r in split["query_eval"]
    }
    if scores.keys() != expected:
        raise ValueError("Incomplete or extra records")
    for organ, split in protocol["splits"].items():
        for seed in protocol["seeds"]:
            means = []
            for arm in ARMS:
                components = metrics.aggregate(
                    (r["component_id"], r["donor"], scores[organ, seed, arm, r["id"]])
                    for r in split["query_eval"]
                )
                means.append(np.mean(list(components.values()), axis=0))
            base, true, tissue, site, spatial = means
            if not (np.isfinite(means).all()
                    and true[0] - base[0] >= rule["G"]
                    and true[1] - base[1] >= rule["panel"]
                    and (true[:2] > tissue[:2]).all()
                    and (true[:2] > site[:2]).all()
                    and (spatial[:2] > base[:2]).all()
                    and true[2] > 0 and spatial[2] > 0
                    and (true[3:] - base[3:] <= rule["program_tolerance"]).all()):
                return False
    return True


def render():
    return json.dumps(build(), sort_keys=True, indent=2, allow_nan=False) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compare without writing")
    args = parser.parse_args()
    data = render().encode("utf8")
    if args.check:
        if OUTPUT.read_bytes() != data:
            raise SystemExit("Pseudo-bulk lock mismatch")
    else:
        OUTPUT.write_bytes(data)
    print("Verified" if args.check else "Wrote", OUTPUT)
