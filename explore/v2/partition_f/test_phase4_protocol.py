"""Offline design checks. Never import training code or follow staging URIs."""

import ast
import hashlib
import json
from itertools import combinations, product
from pathlib import Path

import pytest


HERE = Path(__file__).resolve().parent
# A release bundle puts the frozen snapshot below its root.
P3 = HERE / "phase3_shootout"
if not P3.is_dir():
    P3 = HERE.parent / "phase3_shootout"
CODE = ("manifest.py", "run.py", "metrics.py", "models.py", "learning_curves.py")
DESIGN = "38f7696f0ca7e44a97c8c62c5d20ce5d89a100c648acbf48db2e8182568e8231"
TEXT = "5c5732f8ce6e8b9cf8b2cd4e61926c36324183cb7c85dea8c60e7c5d22734a9f"
EMPTY = {"rule_A_winner": None, "rule_B_winner": None}


def read(path):
    return json.loads(path.read_bytes())


def digest(obj):
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(raw.encode()).hexdigest()


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture(scope="module")
def lock():
    data = read(HERE / "phase4_protocol.json")
    # Check the immutable design before resolving any paths from it.
    assert digest(dict(data, winners=EMPTY)) == DESIGN
    assert set(data["winners"]) == set(EMPTY)
    return data


def test_protocol_text_and_design(lock):
    assert file_hash(HERE / "PHASE4_PROTOCOL.md") == TEXT
    assert lock["version"] == 1
    assert lock["cohort_order"] == ["F1", "F2"]
    assert lock["pool_cohorts"] is False


def test_eligibility_chain(lock):
    hashes = lock["source_sha256"]
    for name, expected in hashes.items():
        assert file_hash(HERE / name) == expected, name
    reg = read(HERE / "eligibility_amendment_v2.json")
    review = read(HERE / "f2_quarantine_review.json")
    assert reg["review"] == "f2_quarantine_review.json"
    assert reg["version"] == 2
    assert reg["source_sha256"] == review["gate_sha256"] == hashes["gates_f_results.json"]
    assert reg["previous_sha256"] == review["v1_sha256"] == hashes["eligibility_amendment.json"]
    assert review["manifest_sha256"] == hashes["manifests/gse268014.json"]
    for name in ("eligibility_amendment_v2.json", "f2_quarantine_review.json"):
        assert hashes[name] in (HERE / "PHASE4_PROTOCOL.md").read_text(encoding="utf8")


def test_seal_and_source_records(lock):
    assert lock["unseal_authorized"] is False
    assert all(lock["seal"][k] is False for k in (
        "fit_on_F", "tune_on_F", "calibrate_on_F", "expression_gene_filter", "impute_missing_probes"
    ))
    assert lock["prediction"]["save_predictions_before_rna"] is True
    for item in (lock, read(HERE / "f2_quarantine_review.json")):
        assert item["zero_rna_count_access"] is True
        assert item["rna_files_touched"] == []
    for name in ("gates_f_results.json", "manifests/gse335979.json", "manifests/gse268014.json"):
        item = read(HERE / name)
        assert item["zero_rna_count_access"] is True
        assert item["rna_count_files_opened"] == item["h5_dataset_paths_accessed"] == []


def test_phase3_static_snapshot_and_live_code_hash(lock):
    # Runtime heartbeat, exit status and new run outputs are not source files.
    pins = lock["phase3_static_sha256"]
    for name, expected in pins.items():
        assert file_hash(P3 / name) == expected, name
    assert set(pins) == {*CODE, "MANIFEST_V1.json", "gpu_pilot_report.json"}
    tree = ast.parse((P3 / "run.py").read_text(encoding="utf8"))
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "code_hash")
    names = {n.value for n in ast.walk(fn) if isinstance(n, ast.Constant)
             and isinstance(n.value, str) and n.value.endswith(".py") and "*" not in n.value}
    assert names == set(CODE)
    assert all("phase3_shootout/" + name in lock["freeze"]["fixed"] for name in pins)
    # Reproduce run.code_hash() without importing run.py or creating bytecode.
    actual = digest({name: (P3 / name).read_text(encoding="utf8") for name in CODE})
    pilot = read(P3 / "gpu_pilot_report.json")
    assert actual == lock["phase3"]["code_sha256"] == pilot["code_sha256"]


def test_phase3_manifest_and_panel(lock):
    m = read(P3 / "MANIFEST_V1.json")
    p = lock["phase3"]
    assert m.pop("sha256") == digest(m) == p["manifest_sha256"]
    assert len(set(m["sections"])) == len(m["rows"]) == p["sections"] == 389
    assert len(m["arms"]) * m["folds"] == 170
    assert len(m["arms"]) * len(m["rows"]) * len(m["seeds"]) == 39678
    assert len(m["panel"]) == len(set(m["panel"])) == p["panel_size"] == 1321
    assert set(m["ensembl"]) == set(m["panel"])
    assert len(set(m["ensembl"].values())) == 1321
    for key in ("encoder", "seeds", "steps", "floor", "grid", "temperature_weight",
                "temperature_tie", "ridge_grid", "programs", "pairs", "rule"):
        assert p[key] == m[key]
    assert len(p["programs"]) == 9 and len(p["pairs"]) == 3
    assert lock["panel"]["require_all_program_and_pair_genes"]
    h = lock["hypotheses"]["H-F1"]
    assert h["max_error_increase"] == p["rule"]["program_tolerance"] == 0
    assert h["practical_gains"] == {"G_s": p["rule"]["G"], "panel_r": p["rule"]["panel"]}


def check_binding(winners, selection, arms):
    for key in ("rule_A", "rule_B"):
        value = winners[key + "_winner"]
        assert value == selection[key]
        assert arms.get(value) == "candidate"


def test_winner_slots_and_roster(lock):
    assert lock["selection_keys"] == {"rule_A_winner": "rule_A", "rule_B_winner": "rule_B"}
    assert lock["comparators"] == [*EMPTY, "separable", "hematoxylin", "tissue", "molf", "stpath"]
    pairs = lock["hypotheses"]["H-F3"]["swap_pairs"]
    assert len(pairs) == 6
    assert set(map(tuple, pairs)) == set(combinations([*EMPTY, "molf", "stpath"], 2))
    if P3.parent == HERE or lock["winners"] != EMPTY or (HERE / "selection.json").exists():
        check_binding(lock["winners"], read(HERE / "selection.json"),
                      read(P3 / "MANIFEST_V1.json")["arms"])


def test_binding_allows_agreement_but_rejects_replacement_and_controls():
    arms = read(P3 / "MANIFEST_V1.json")["arms"]
    both = dict.fromkeys(EMPTY, "raw")
    check_binding(both, {"rule_A": "raw", "rule_B": "raw"}, arms)
    with pytest.raises(AssertionError):
        check_binding(both, {"rule_A": "raw", "rule_B": "cp"}, arms)
    with pytest.raises(AssertionError):
        check_binding(dict.fromkeys(EMPTY, "tissue"), {"rule_A": "tissue", "rule_B": "tissue"}, arms)


def exact_p(values):
    cutoff = abs(sum(values)) - 1e-13 * sum(map(abs, values))
    signs = product((-1, 1), repeat=len(values))
    hits = sum(abs(sum(a * b for a, b in zip(s, values))) >= cutoff for s in signs)
    return hits / 2 ** len(values)


@pytest.mark.parametrize("key,analysis,donors,slides,minimum", [
    ("F1", "primary", 10, ["HD2", "HD3", "HD4", "HD6", "HD7", "HD8"], 0.03125),
    ("F1", "all_16", 16, [f"HD{i}" for i in range(1, 9)], 0.0078125),
    ("F2", "primary", 23, [f"Visium{i}" for i in range(2, 9)], 0.015625),
    ("F2", "without_GSM8283912", 22, [f"Visium{i}" for i in range(2, 9)], 0.015625),
])
def test_nested_register(lock, key, analysis, donors, slides, minimum):
    cohort = lock["cohorts"][key]
    arm = cohort["primary"] if analysis == "primary" else cohort["sensitivity"][analysis]
    source = read(HERE / "eligibility_amendment_v2.json")["cohorts"][key]
    stage = read(HERE / "manifests" / (cohort["accession"].lower() + ".json"))
    assert cohort["accession"] == source["accession"] == stage["accession"]
    assert cohort["provenance"] == source["provenance"] == stage["provenance_status"]
    assert lock["image"]["required"] == source["required"]
    assert cohort["scale"] == source["scale"]
    groups = {}
    rows = []
    for gsm, row in source["sections"].items():
        if row["status"] == "sensitivity_only" and analysis != "all_16":
            continue
        if row["status"] == "excluded" or gsm in arm["exclude"]:
            continue
        rows.append(gsm)
        groups.setdefault(row["slide"], []).append(row["donor"])
    assert len(rows) == arm["sections"] == donors
    assert len({d for group in groups.values() for d in group}) == arm["donors"] == donors
    assert sorted(groups) == arm["slides"] == slides
    n = len(slides)
    assert n == arm["slide_count"]
    assert exact_p([1] * n) == 2 / 2**n == arm["p_min"] == minimum
    if analysis == "primary":
        assert minimum == source["slide_p_min"]
    if key == "F2":
        stats = read(HERE / "f2_quarantine_review.json")[analysis]
        assert stats == source[analysis]
        assert stats["donors_by_slide"] == groups
        assert stats["slide_p_min"] == minimum


def test_geometry_and_exceptions(lock):
    reg = read(HERE / "eligibility_amendment_v2.json")
    a, b = (lock["cohorts"][k] for k in ("F1", "F2"))
    f1, f2 = (reg["cohorts"][k] for k in ("F1", "F2"))
    assert a["primary"]["grid_bins"] == f1["complete_units"] == [6, 6]
    assert a["ctr_max_px"] == f1["ctr_max_px"] == 2
    assert all(x["transform"] == "identity" for x in f1["sections"].values())
    for arm, k in ((a["primary"], 6), (a["sensitivity"]["small"], 3)):
        assert arm["grid_bins"] == [k, k]
        assert arm["unit_um"] == a["bin_um"] * k
        assert arm["min_in_tissue"] == (3 * k * k + 3) // 4
    for cohort in (a, b):
        assert cohort["primary"]["tf_min"] == reg["tf_min"] == 0.50
        assert cohort["sensitivity"]["dense"] == dict(cohort["primary"], tf_min=0.95)
    rows = f2["sections"]
    assert b["excluded"] == [s for s, r in rows.items() if r["status"] == "excluded"]
    assert b["transpose_once"] == [s for s, r in rows.items() if r["transform"] == "transpose_once"]
    assert b["sensitivity"]["without_GSM8283912"]["exclude"] == f2["mandatory_sensitivity_exclude"]
    assert rows[b["shrink_exception"]]["status"] == "eligible"
    assert rows[b["mask_exception"]]["donor"] == "P5659"
    lo, hi = b["mpp_range_rounded"]
    for gsm, row in rows.items():
        if gsm not in b["excluded"]:
            assert lo <= round(row["mpp_pitch"], 4) <= hi
            assert row["transform"] == ("transpose_once" if gsm in b["transpose_once"] else "identity")
    review = read(HERE / "f2_quarantine_review.json")["sections"]
    assert set(review) == {*b["transpose_once"], b["mask_exception"]}
    for gsm, item in review.items():
        assert rows[gsm]["review_verdict"] == item["verdict"]
        assert rows[gsm]["transform"] == item["transform"]


def test_six_slide_resolution():
    assert 2 * exact_p([1] * 6) == 0.0625 > 0.05
    assert exact_p([1] * 5 + [0]) == exact_p([1] * 5 + [-0.5]) == 0.0625
    assert exact_p([1] * 6 + [-0.5]) == 0.03125
    assert exact_p([0] * 6) == 1


@pytest.mark.parametrize("n", [6, 7])
def test_fixed_sequence_and_secondary_holm(lock, n):
    inference = lock["inference"]
    primary = inference["confirmatory"]
    alpha = inference["alpha"]
    assert alpha == 0.05 and inference["scope"] == "per cohort"
    assert primary["method"] == "fixed sequence" and primary["stop_on_failure"]
    assert primary["families"] == [["G_s"], ["panel_r"]]
    assert primary["adjustment"] == "Holm-Bonferroni within stage"
    assert primary["adjusted_p"] == "running maximum"
    assert lock["hypotheses"]["H-F1"]["order"] == [s[0] for s in primary["families"]]
    assert lock["hypotheses"]["H-F1"]["require_positive"]
    assert inference["bootstrap"]["draws"] == 10000 and inference["bootstrap"]["unit"] == "slide"
    p = exact_p([1] * n)
    assert all(len(stage) * p <= alpha for stage in primary["families"])
    # Enumerate the full null sign orbit with distinct subset sums.
    orbit = [list(v) for v in product(*[(-2**i, 2**i) for i in range(n)])]
    rejecting = [v for v in orbit if exact_p(v) <= alpha]
    assert 0 < len(rejecting) / len(orbit) <= alpha
    assert max(exact_p([0] * n), p) > alpha
    secondary = inference["secondary"]
    assert not secondary["confirmatory"] and len(secondary["family"]) == 6
    assert secondary["method"] == "Holm-Bonferroni" and 6 * p > alpha


def test_freeze_requires_inputs_and_signature(lock):
    gate = lock["freeze"]
    assert gate["file"] == "FREEZE.sha256"
    assert all(gate[k] is True for k in (
        "require_signature", "require_utc", "require_all_hashes", "require_zero_skips",
        "hash_each_inventory_member", "hash_checkout_and_execution_bytes", "fail_closed"
    ))
    assert gate["hash_sealed_rna"] is False
    paths = gate["fixed"] + gate["inventories"]
    assert len(paths) == len(set(paths))
    assert set(lock["source_sha256"]) <= set(paths)
    assert {"selection.json", "phase4_protocol.json", "phase4_eval.py", "PHASE4_PROTOCOL.md",
            "test_phase4_protocol.py", "inputs.json", "phase3_shootout/MANIFEST_V1.json",
            "hest_oof.json", "hest_fits.json", "external_models.json", "code_inventory.json",
            "environment.lock", "preflight.json", "execution.json"} <= set(paths)
    for cohort in ("F1", "F2"):
        for name in ("assay", "panel", "units", "predictions"):
            assert f"{name}_{cohort}.json" in gate["inventories"]
