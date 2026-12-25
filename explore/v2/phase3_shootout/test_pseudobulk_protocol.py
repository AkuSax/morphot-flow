"""Offline checks. Use only local metadata and synthetic scores."""

import hashlib
import itertools
import json
import re
from copy import deepcopy

import pytest

import build_pseudobulk_splits as pb
import learning_curves as lc
import manifest
import run


@pytest.fixture(scope="module")
def lock():
    return json.loads(pb.OUTPUT.read_bytes())


def test_phase3_hash_and_manifest():
    assert run.code_hash() == "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd"
    cfg = manifest.load()
    assert cfg["sha256"] == "b3d4059f51ee4ca95187fb9df4e0a76775e7cfd9f5751fc6c0010118ae034f79"
    assert len(cfg["panel"]) == 1321 and len(cfg["programs"]) == 9 and len(cfg["pairs"]) == 3


def test_exact_rebuild():
    raw = pb.OUTPUT.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == "f232bb62ae4cdb2e2c3171ecef7fd2c4be830375ab385e42b3e8e334d614979a"
    assert raw == pb.render().encode("utf8")


def test_clean_allowlist_and_exclusions(lock):
    cfg = manifest.load()
    ledger = manifest.read(pb.LEDGER)
    ex = ledger["exclusions"]
    assert ex["p1_p2_identifier_overlap_hits"] == []
    assert len(set(ex["sealed_gse250346_ids"])) == ex["n_sealed_gse250346_excluded"] == 20
    allowed = {r["id"] for r in lc.ledger(pb.LEDGER)}
    assert len(allowed) == 389 and sorted(allowed) == cfg["sections"]
    assert allowed.isdisjoint(ex["sealed_gse250346_ids"])
    assert all(re.fullmatch(r"(INT|NCBI|MEND|ZEN|MISC)[0-9]+", sid) for sid in allowed)
    # Partition F has no separate roster here. Enforce the exact HEST allowlist.
    assert not re.search(r"GSE250346|partition[ _-]*F\b|\bP[12]\b", json.dumps(lock), re.I)
    for split in lock["splits"].values():
        used = {r["id"] for role in pb.ROLES for r in split[role]}
        assert used <= allowed
        assert not used.intersection(split["unused_bag_siblings"])
        for maps in split["shuffles"].values():
            for mapping in maps.values():
                assert set(mapping) | set(mapping.values()) <= used


def test_full_audit(lock):
    rows = manifest.load()["rows"]
    assert set(lock["organs"]) == {r["organ"] for r in rows}
    assert len(lock["organs"]) == 15
    for part, n, c, donors, spots, tissue in (
        ("all", 389, 31, 80, 813026, 855446),
        ("development", 302, 19, 59, 606335, 627597),
        ("holdout", 87, 12, 21, 206691, 227849),
    ):
        z = lock["totals"][part]
        assert (z["sections"], z["components"], z["studies"], z["known_donors"],
                z["aligned_spots"], z["spots_under_tissue"]) == (n, c, c, donors, spots, tissue)
        assert z["unknown_chemistry_sections"] == n
        assert sum(o[part]["sections"] for o in lock["organs"].values()) == n
    assert {o for o, info in lock["organs"].items()
            if info["development"]["donor_labeled_components"] >= 2} == {"Kidney", "Bowel"}
    assert set(lock["splits"]) == {"Kidney", "Bowel"}
    assert lock["splits"]["Bowel"]["base_spatial_train"] == lock["splits"]["Kidney"]["base_spatial_train"]


@pytest.mark.parametrize("organ,counts", [
    ("Bowel", [(8, 5, 14342), (7, 7, 11974), (4, 1, 11825)]),
    ("Kidney", [(8, 5, 14342), (24, 24, 73813), (23, 22, 25796)]),
])
def test_roles_and_exact_metadata(lock, organ, counts):
    rows = {r["id"]: r for r in manifest.load()["rows"]}
    source = {r["id"]: r for r in lc.ledger(pb.LEDGER)}
    groups = [lock["splits"][organ][key] for key in pb.ROLES]
    for group, expected in zip(groups, counts, strict=True):
        assert (len(group), len({r["donor"] for r in group}), sum(r["n"] for r in group)) == expected
        for r in group:
            original = rows[r["id"]]
            assert {k: r[k] for k in original} == original
            assert r["fold"] in (0, 1, 2) and r["donor"]
            assert r["chemistry"] is None and r["assay"] == "Visium"
            meta = source[r["id"]]
            assert r["preservation"] == meta["preservation_method"]
            for key in ("study_key", "donor", "spots_under_tissue", "nb_genes", "disease_state"):
                assert r[key] == meta[key]
    for a, b in itertools.combinations(groups, 2):
        for k in ("id", "study", "study_key", "component_id", "donor"):
            assert {r[k] for r in a}.isdisjoint(r[k] for r in b)
    assert {r["organ"] for r in groups[0]} == {"Bladder", "Skin"}
    for group in groups[1:]:
        assert {r["organ"] for r in group} == {organ}
        assert len({r["component_id"] for r in group}) == 1


@pytest.mark.parametrize("field", ["id", "donor", "study", "study_key", "component_id"])
def test_reject_leakage(lock, field):
    split = deepcopy(lock["splits"]["Kidney"])
    split["query_eval"][0][field] = split["pseudobulk_bags"][0][field]
    with pytest.raises(ValueError, match="Overlapping"):
        pb.check_roles(split)


@pytest.mark.parametrize("organ", ["Bowel", "Kidney"])
def test_shuffle_strata(lock, organ):
    split = lock["splits"][organ]
    bags = {r["id"]: r for r in split["pseudobulk_bags"]}
    assert set(split["shuffles"]) == {"0", "1", "2"}
    for maps in split["shuffles"].values():
        assert set(maps) == {"within_tissue", "within_site"}
        for mapping in maps.values():
            assert set(mapping) == set(mapping.values()) == set(bags)
            for i, j in mapping.items():
                assert bags[i]["donor"] != bags[j]["donor"]
                assert bags[i]["component_id"] == bags[j]["component_id"]
                assert maps["within_tissue"][i] != maps["within_site"][i]


def synthetic(lock):
    for organ, split in lock["splits"].items():
        for seed, arm, row in itertools.product(range(3), pb.ARMS, split["query_eval"]):
            programs = {k: dict(pred=dict(cov=0., contrast=0.), obs=dict(cov=0., contrast=0.))
                        for k in [*lock["programs"], "near_identical"]}
            value = {"base": 0., "true": 1., "spatial": 2.}.get(arm, 0.5)
            yield organ, seed, arm, row["id"], dict(
                G=0.002 * value, panel=0.01 * value, delta_G_spatial=0.01, programs=programs)


def test_positive_gate(lock):
    assert lock["seeds"] == [0, 1, 2]
    assert lock["thresholds"] == dict(G=0.001, panel=0.005, program_tolerance=0.)
    assert pb.passes_gate(synthetic(lock), lock)


@pytest.mark.parametrize("arm,key,value", [
    ("true", "G", 0.00099), ("true", "panel", 0.00499),
    ("within_tissue", "G", 0.002), ("within_site", "panel", 0.01),
    ("spatial", "G", 0.), ("spatial", "panel", 0.),
    ("spatial", "delta_G_spatial", 0.), ("true", "delta_G_spatial", 0.),
    ("true", "near_identical", 1e-8), ("true", "collagen", 1e-8),
])
def test_one_failing_cell_stops_gate(lock, arm, key, value):
    records = list(synthetic(lock))
    for o, s, a, _, result in records:
        if (o, s, a) == ("Bowel", 2, arm):
            if key in result["programs"]:
                result["programs"][key]["pred"]["contrast"] = value
            else:
                result[key] = value
    assert not pb.passes_gate(records, lock)


def test_invalid_screen_aborts(lock):
    data = list(synthetic(lock))
    for invalid in (data[:-1], data + [data[0]]):
        with pytest.raises(ValueError):
            pb.passes_gate(invalid, lock)
    data[-1][-1]["G"] = float("nan")
    with pytest.raises(ValueError):
        pb.passes_gate(data, lock)
