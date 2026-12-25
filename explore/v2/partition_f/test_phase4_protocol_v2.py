"""Offline checks of the V2 registration. Nothing here opens a catalog, a count file or staging."""

import copy
import hashlib
import json
from itertools import combinations
from pathlib import Path

import pytest

import phase4_eval as ev

HERE = Path(__file__).resolve().parent
P3 = HERE / "phase3_shootout"
if not P3.is_dir():
    P3 = HERE.parent / "phase3_shootout"
# The archived selection and inputs: in a bound release, beside code/ on the VM, or in the workspace.
RUN = next(f for f in (HERE, HERE.parent.parent / "source",
                       *(p / "work/phase3_shootout_run" for p in HERE.parents)) if (f / "selection.json").is_file())
A, C = "ridge_centered_0.5", "challenge_False_positive"
SLOTS = ["rule_A_winner", "rule_B_winner", "composition_comparator", "separable", "hematoxylin",
         "tissue", "molf", "stpath"]
DROPPED = ["NCBI599", "NCBI534", "NCBI535", "NCBI536", "NCBI537", "NCBI538", "NCBI539", "NCBI540"]
RETAINED = ["NCBI714", "MEND47", "MEND41", "MEND45", "MEND51", "MEND54", "MEND48", "MEND49"]


def read(path):
    return json.loads(path.read_bytes())


def digest(obj):
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(raw.encode()).hexdigest()


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture(scope="module")
def lock():
    return read(HERE / "phase4_protocol_v2.json")


@pytest.fixture(scope="module")
def selection():
    return read(RUN / "selection.json")


def test_design_and_text_are_locked(lock, tmp_path):
    assert digest(lock) == ev.DESIGN_V2 and file_hash(HERE / "PHASE4_PROTOCOL_V2.md") == ev.TEXT_V2
    assert ev.load_protocol_v2() == lock and lock["version"] == 2
    text = (HERE / "PHASE4_PROTOCOL_V2.md").read_text(encoding="utf8")
    assert ev.DESIGN_V2 in text and "UNSIGNED" in text
    for change in (dict(composition_comparator="separate"), dict(comparators=SLOTS[:-1]), dict(note=1),
                   dict(winners=dict(lock["winners"], rule_B_winner=C)), dict(catalog_access_authorized=True)):
        (tmp_path / "x.json").write_text(json.dumps(dict(lock, **change)))
        with pytest.raises(ValueError, match="V2 design"):
            ev.load_protocol_v2(tmp_path / "x.json")


def test_v1_is_pinned_and_unchanged(lock):
    v1 = dict(lock["pins"]["v1"])
    protocol = read(HERE / "phase4_protocol.json")
    if set(protocol["winners"].values()) != {None}:  # A release copy binds only the two winners.
        assert protocol["winners"] == lock["winners"]
        unbound = dict(protocol, winners=dict.fromkeys(protocol["winners"]))
        assert digest(unbound) == lock["pins"]["v1_design"]
        v1.pop("phase4_protocol.json")
    for name, sha in v1.items():
        assert file_hash(HERE / name) == sha, name
    assert lock["pins"]["v1_design"] == ev.DESIGN
    assert lock["pins"]["v1"]["phase4_protocol.json"] == ev.UNBOUND_PROTOCOL
    text = (HERE / "PHASE4_PROTOCOL_V2.md").read_text(encoding="utf8")
    assert all(sha in text for sha in lock["pins"]["v1"].values())


def test_phase3_pins(lock, selection):
    pins = lock["pins"]["phase3"]
    assert pins["selection.json"] == dict(
        canonical="85fa984697dec468b51171657281fee1eaba41367cd8faecf7e42b1d4233d7fc",
        bytes="e8940549c041f28a94f1afb0e808bfb9c412121db6a9c1973d0036e11ab94623")
    assert digest(selection) == pins["selection.json"]["canonical"]
    assert digest(read(RUN / "inputs.json")) == pins["inputs.json"]["canonical"]
    if RUN != HERE:  # A release rewrites both files, so only their content is fixed there.
        for name in ("selection.json", "inputs.json"):
            assert file_hash(RUN / name) == pins[name]["bytes"]
    manifest = read(P3 / "MANIFEST_V1.json")
    assert file_hash(P3 / "MANIFEST_V1.json") == pins["MANIFEST_V1.json"]["bytes"]
    assert manifest.pop("sha256") == digest(manifest) == pins["MANIFEST_V1.json"]["canonical"]
    names = ("manifest.py", "run.py", "metrics.py", "models.py", "learning_curves.py")
    code = digest({n: (P3 / n).read_text(encoding="utf8") for n in names})
    assert code == pins["code_sha256"] == "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd"


def test_v1_outcome_is_recorded(lock, selection):
    out = lock["v1_outcome"]
    assert (out["rule_A_winner"], out["rule_B_winner"], out["advance"]) == (A, A, False)
    assert (selection["rule_A"], selection["rule_B"], selection["advance"]) == (A, A, False)
    assert lock["winners"] == dict(rule_A_winner=A, rule_B_winner=A)


def test_slots(lock):
    assert lock["comparators"] == SLOTS and lock["composition_comparator"] == C
    assert lock["distinct_slots"] == 7 and lock["predictions"]["logical_keys"] == 49 * 8 * 3 == 1176
    assert ev.WINNERS_V2 == dict(zip(SLOTS, (A, A, C)))
    cross = ("rule_A_winner", "composition_comparator", "molf", "stpath")
    assert list(map(tuple, lock["swap_pairs"])) == list(combinations(cross, 2))


def test_comparator_formula(lock, selection):
    vectors, rule = selection["selection_only"], lock["comparator_rule"]
    base = vectors[A]
    kept = {k for k, v in vectors.items() if v[1] >= base[1] + 0.001 and v[2] >= base[2] + 0.005}
    assert kept == set(rule["retained"]) == {C, "ridge_cp_0.5"}
    assert max(sorted(kept), key=lambda k: vectors[k][1]) == rule["expected"] == C
    assert ev.resolve_composition_comparator(selection) == C
    for k, v in rule["retained"].items():
        assert [v[c] for c in rule["columns"]] == vectors[k][:3]


@pytest.mark.parametrize("change, message", [
    (lambda s: s.update(rule_B=C), "V1 outcome"),
    (lambda s: s.update(advance=True), "V1 outcome"),
    (lambda s: s["selection_only"][C].__setitem__(1, 0.1), "registered composition_comparator"),
    (lambda s: s["selection_only"].pop(C), "registered composition_comparator"),
    (lambda s: s["selection_only"]["ridge_cp_0.5"].__setitem__(1, 0.9), "registered composition_comparator"),
    (lambda s: s["selection_only"][A].__setitem__(1, 5.0), "No arm meets"),
    (lambda s: s["selection_only"][A].__setitem__(1, float("nan")), "invalid development"),
    (lambda s: s["selection_only"][C].__setitem__(0, 0.5), "archived Phase 3 selection"),
])
def test_tampered_selection_fails(selection, change, message):
    bad = copy.deepcopy(selection)
    change(bad)
    with pytest.raises(ValueError, match=message):
        ev.resolve_composition_comparator(bad)


def test_comparator_ties_are_lexical(selection):
    tied = copy.deepcopy(selection)
    tied["selection_only"]["bleep"] = list(tied["selection_only"][C])  # Sorts before C.
    with pytest.raises(ValueError, match="registered composition_comparator"):
        ev.resolve_composition_comparator(tied)
    tied = copy.deepcopy(selection)
    tied["selection_only"]["zzz"] = list(tied["selection_only"][C])  # C still wins. The archive pin stops it.
    with pytest.raises(ValueError, match="archived Phase 3 selection"):
        ev.resolve_composition_comparator(tied)


def test_source_correction(lock):
    plan, manifest = lock["source_correction"], read(P3 / "MANIFEST_V1.json")
    inputs = read(RUN / "inputs.json")
    assert lock["drop_ids"] == DROPPED
    assert [(p["dropped"], p["retained"]) for p in plan["pairs"]] == list(zip(DROPPED, RETAINED))
    by_digest = {}
    for name, sha in inputs.items():
        if name.endswith(".h5ad"):
            by_digest.setdefault(sha, set()).add(name.rsplit("/", 1)[1][:-5])
    duplicates = {frozenset(v) for v in by_digest.values() if len(v) > 1}
    assert duplicates == {frozenset(p) for p in zip(DROPPED, RETAINED)} and len(by_digest) == 381
    corrected, subset, correction = ev.corrected_source(manifest, inputs)
    old = {r["id"]: r for r in manifest["rows"]}
    assert all(old[r["id"]] == r for r in corrected["rows"])  # Folds and components survive.
    assert len(corrected["rows"]) == plan["sections"] == 381 and len(subset) == 4 * 381
    assert len({r["component_id"] for r in corrected["rows"]}) == plan["components"] == 30
    assert correction["retained_ids"] == [r["id"] for r in corrected["rows"]]
    folds = [r["fold"] for r in corrected["rows"]]
    assert plan["sections_by_fold"] == {str(f): folds.count(f) for f in range(5)}
    for sid in ("NCBI599", "NCBI714"):
        bad = dict(inputs, **{f"{manifest['cache']}sections/{sid}/{sid}.h5ad": "0" * 64})
        with pytest.raises(ValueError, match="does not duplicate"):
            ev.corrected_source(manifest, bad)
    # Any other change breaks the pinned digest.
    bad = dict(inputs, **{f"{manifest['cache']}sections/INT1/meta.json": "0" * 64})
    with pytest.raises(ValueError, match="its pin"):
        ev.corrected_source(manifest, bad)


def test_prediction_code_shares_the_contract(lock, selection):
    import phase4_predict as predict

    manifest, inputs = read(P3 / "MANIFEST_V1.json"), read(RUN / "inputs.json")
    cfg = dict(manifest, inputs=digest(inputs))
    assert predict.resolve_v2_comparator(selection) == C
    found = predict.build_v2_source_manifest(cfg, inputs, v2_protocol=lock)
    assert list(map(digest, found)) == list(map(digest, ev.corrected_source(manifest, inputs)))


def test_four_stage_family(lock):
    plan = lock["inference"]
    assert plan["alpha"] == 0.05 and plan["stop_on_failure"] and not plan["pool_cohorts"]
    assert [(s["stage"], s["cohort"], s["accession"], s["provenance"], s["endpoint"]) for s in plan["stages"]] == [
        (1, "F1", "GSE335979", "PROVEN_DISJOINT", "G_s"),
        (2, "F1", "GSE335979", "PROVEN_DISJOINT", "panel_r"),
        (3, "F2", "GSE268014", "NO_MATCHING_IDENTIFIER_FOUND", "G_s"),
        (4, "F2", "GSE268014", "NO_MATCHING_IDENTIFIER_FOUND", "panel_r")]
    assert all(s["contrast"] == "C-A" for s in plan["stages"])
    assert len(plan["secondary"]["family"]) == 6 and not plan["secondary"]["confirmatory"]
    assert lock["programs"]["veto"] is False and len(lock["programs"]["sets"]) == 10


def test_draft_amendment_grants_nothing(lock):
    draft = lock["catalog_amendment"]
    for item in (lock, draft):
        for key in ("catalog_access_authorized", "count_release_authorized", "unseal_authorized"):
            assert item[key] is False
    assert draft["signed"] is False and draft["authorized"] is False
    assert all(draft[k] is None for k in ("signature", "signer", "custodian", "utc_ts",
                                          "provenance_evidence", "prior_access_record"))
    expected = [dict(cohort=c, **e) for c, v in ev.catalog_allowlist().items() for e in v.values()]
    assert draft["allowlist"] == expected and len(expected) == 39
    rules = draft["parser"]
    assert rules["human_id_pattern"] == ev.GENE_ID.pattern
    assert rules["symbol_pattern"] == ev.GENE_NAME_V2.pattern
    assert rules["viral_id_pattern"] == dict(F1=None, F2=ev.VIRAL_ID.pattern)
    assert rules["viral_symbol_pattern"] == ev.VIRAL_NAME.pattern


def test_geo_provenance(lock):
    geo = lock["catalog_amendment"]["geo_provenance"]
    assert geo["F1"]["reference"] == "GRCh38-2020-A" and geo["F1"]["accession"] == "GSE335979"
    assert "HPV16, 18, 31, 33 and 35" in geo["F2"]["reference"] and geo["F2"]["accession"] == "GSE268014"
    # The public series records are metadata. A release root cannot hold them, only their digests.
    folder = HERE / "geo_metadata"
    if folder.is_dir():
        for item in geo.values():
            assert file_hash(folder / item["record"]) == item["sha256"]


def test_freeze_lists(lock):
    fixed, inventories = lock["freeze"]["fixed"], lock["freeze"]["inventories"]
    assert len(set(fixed + inventories)) == len(fixed + inventories)
    assert set(ev.FREEZE["fixed"]) < set(fixed)
    assert set(ev.FREEZE["inventories"]) - set(inventories) == {"hest_fits.json"}
    assert ev.V2_ONLY <= set(fixed + inventories)
    assert not ev.V2_ONLY & {*ev.FREEZE["fixed"], *ev.FREEZE["inventories"], *ev.CODE}
