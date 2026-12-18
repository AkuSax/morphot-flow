"""Leave-one-study-out runner for composition comparators (EXP-001, stream baseline).

Usage (repository root): .\run.ps1 python -m streams.baseline.run
Writes compact tables to results/baseline and per-gene predictions to local/baseline/runs.
"""
import csv
import json
import subprocess
import time
from collections import OrderedDict
from pathlib import Path

import numpy as np

from .analysis import group_table, min_detectable, paired
from .config import (COMPARATORS, EXTRA_SLIDE, LOCAL_OUT, PILOT_ALPHA, PILOT_SLIDES, PLAN,
                     RESULTS, ROOT, SEED, SMALL_SLIDES, HEALTHY_STUDIES, PANEL_SIZE)
from .data import development_slides, file_sha256, load_genes, sha256_lines
from .model import Fitter, groups_of, nested_choice, tune
from .pilot_check import pilot_reference, run_pilot
from .store import build_store

RUN_ID = "P0_seed48317"
NAMES = list(COMPARATORS)
ORGAN = "Bowel"


def run_loso(store, slides, names, weighting="pooled", tuned=True, fixed_alpha=PILOT_ALPHA):
    """Outer leave-one-study-out over the universe. Returns scores, settings and per-fold data."""
    fitter = Fitter(store, weighting)
    groups = groups_of(store, slides)
    scores = {n: OrderedDict() for n in names}
    slide_scores = {n: {} for n in names}
    settings = []
    for g, members in groups.items():
        train = [s for s in slides if s not in members]
        for name in names:
            if tuned:
                st, _ = tune(fitter, train, name)
                key, alpha = st["key"], st["alpha"]
            else:
                key = f"{name}|l3" if COMPARATORS[name][1] else name
                alpha = fixed_alpha
                st = {"key": key, "alpha": alpha, "inner_score": None}
            W, P = fitter.fit(train, key, alpha)
            vals = []
            for s in members:
                pcc, nd = fitter.slide_pcc(s, key, W, P)
                slide_scores[name][s] = (pcc, nd)
                vals.append(pcc)
            scores[name][g] = float(np.mean(vals))
            settings.append({"study": g, "method": name, "key": key, "alpha": alpha,
                             "inner_score": st.get("inner_score"), "weighting": weighting})
    return scores, slide_scores, settings


def main():
    t0 = time.time()
    refs = development_slides()
    store = build_store(refs)
    slides = [r.slide_id for r in refs]
    study = {r.slide_id: r.study_id for r in refs}
    genes = load_genes()
    run_dir = LOCAL_OUT / "runs" / RUN_ID
    (run_dir / "folds").mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    fitter = Fitter(store, "pooled")

    # Pilot regression values (also tested separately in tests/test_baseline_pilot.py).
    pilot = run_pilot(store)
    ref = pilot_reference()
    pilot_rows = [[k, round(pilot["per_slide"][k], 8), round(ref[k], 8),
                   abs(pilot["per_slide"][k] - ref[k])] for k in ref]

    # Main outer LOSO with inner tuning, plus honest nested comparator selection.
    groups = groups_of(store, slides)
    main_rows, fold_rows, primary_rows = [], [], []
    per_group = {n: OrderedDict() for n in NAMES + ["fractions_alpha100_fixed", "nested_selected"]}
    nested_pick = OrderedDict()
    for g, members in groups.items():
        train = [s for s in slides if s not in members]
        train_panel = fitter.panel(train)
        panel_genes = genes[train_panel].tolist()
        panel_sha = sha256_lines(panel_genes)
        preds = {}
        method_out = {}
        for name in NAMES:
            st, table = tune(fitter, train, name)
            W, P = fitter.fit(train, st["key"], st["alpha"])
            method_out[name] = (st, W, P)
            fold_rows.append({"study": g, "method": name, "key": st["key"], "alpha": st["alpha"],
                              "inner_score": round(st["inner_score"], 8), "panel_sha256": panel_sha,
                              "n_train_slides": len(train)})
        W, P = fitter.fit(train, "fractions", PILOT_ALPHA)
        method_out["fractions_alpha100_fixed"] = ({"key": "fractions", "alpha": PILOT_ALPHA}, W, P)
        chosen, inner = nested_choice(fitter, train, NAMES)
        nested_pick[g] = {"chosen": chosen, "inner": {k: round(v, 8) for k, v in inner.items()}}
        st, _ = tune(fitter, train, chosen)
        W, P = fitter.fit(train, st["key"], st["alpha"])
        method_out["nested_selected"] = (st, W, P)
        for method, (st, W, P) in method_out.items():
            vals = []
            for s in members:
                r, nd, pred = fitter.score(s, st["key"], W, P)
                preds[f"{method}__{s}"] = pred.astype(np.float32)
                vals.append(float(r.mean()))
                main_rows.append({"organ": ORGAN, "study_id": study[s], "slide_id": s,
                                  "panel_sha256": panel_sha, "rows_sha256": str(store[s]["row_sha"]),
                                  "method": method, "pcc": round(float(r.mean()), 10),
                                  "n_spots": int(store[s]["n"]), "n_genes": PANEL_SIZE,
                                  "n_degenerate": nd, "seed": SEED})
            per_group[method][g] = float(np.mean(vals))
        np.savez(run_dir / "folds" / f"{g}.npz".replace("|", "_"),
                 gene_ids=np.array(panel_genes), panel_index=P,
                 train_ids=np.array(train), test_ids=np.array(members), **preds)
    print("main loso done", round(time.time() - t0, 1), "s")

    with (RESULTS / "scores.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(main_rows[0].keys()))
        wr.writeheader()
        wr.writerows(main_rows)
    with (RESULTS / "fold_settings.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(fold_rows[0].keys()))
        wr.writeheader()
        wr.writerows(fold_rows)
    with (RESULTS / "nested_selection.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(["outer_study", "chosen", "inner_" + "_".join(NAMES)])
        for g, v in nested_pick.items():
            wr.writerow([g, v["chosen"]] + [v["inner"][n] for n in NAMES])

    # Group-level table and the primary choice.
    for method in per_group:
        per_group[method] = OrderedDict(sorted(per_group[method].items()))
    mean_by = {m: float(np.mean(list(per_group[m].values()))) for m in per_group}
    primary = max(NAMES, key=lambda n: mean_by[n])
    with (RESULTS / "group_scores.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        studies = list(per_group[NAMES[0]].keys())
        wr.writerow(["study_id", "healthy", "stratum_tumour_or_healthy"] + list(per_group.keys()))
        for g in studies:
            healthy = g in HEALTHY_STUDIES
            wr.writerow([g, int(healthy), "healthy" if healthy else "tumour"] +
                        [round(per_group[m][g], 8) for m in per_group])
        wr.writerow(["MEAN_EQUAL_GROUPS", "", ""] + [round(mean_by[m], 8) for m in per_group])
    nested_mean = float(np.mean(list(per_group["nested_selected"].values())))

    studies, mat = group_table({m: per_group[m] for m in per_group})
    pair_list = [(c, "fractions") for c in NAMES if c != "fractions"] + [
        ("rff_combined", "combined"), ("rff_fracdens", "fractions"), (primary, "fractions"),
        ("nested_selected", "fractions")]
    seen, deltas_out = set(), []
    for a, b in pair_list:
        if (a, b) in seen or a == b:
            continue
        seen.add((a, b))
        d = paired(mat, a, b)
        deltas_out.append([a, b, round(d["mean"], 6), round(d["sd"], 6), d["n_positive"], d["n_groups"],
                           round(d["ci95_group_bootstrap_lo"], 6), round(d["ci95_group_bootstrap_hi"], 6),
                           round(d["loo_min"], 6), round(d["loo_max"], 6)])
    with (RESULTS / "paired_deltas.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(["candidate", "baseline", "mean", "sd_across_groups", "n_positive", "n_groups",
                     "boot95_lo", "boot95_hi", "leave_one_group_out_min", "leave_one_group_out_max"])
        wr.writerows(deltas_out)

    # Power: between-comparator SD as a proxy for the embedding delta SD.
    power_rows = []
    sds = {}
    for a, b in dict.fromkeys([(primary, "fractions"), ("combined", "fractions"), ("rff_combined", "combined"),
                               ("smooth", "fractions"), ("all28", "fractions")]):
        sd = paired(mat, a, b)["sd"]
        sds[(a, b)] = sd
        for n in (3, 4, 6, 8, 12):
            mde = min_detectable(sd, n)
            power_rows.append([a, b, round(sd, 6), n, round(mde, 6), round(mde - 0.01, 6), round(mde - 0.03, 6)])
    with (RESULTS / "power.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(["candidate", "baseline", "sd_proxy", "n_groups", "min_detectable_mean_80pct",
                     "minus_0.01", "minus_0.03"])
        wr.writerows(power_rows)

    # Sensitivities: drop each group, exclude small slides, healthy and tumour, equal slide weight.
    sens_rows = []
    variants = []
    for g in groups:
        variants.append((f"drop_{g}", [s for s in slides if s not in groups[g]], "pooled", True))
    variants.append(("exclude_small_slides", [s for s in slides if s not in SMALL_SLIDES], "pooled", True))
    variants.append(("healthy_only_fixed_settings", [s for s in slides if study[s] in HEALTHY_STUDIES],
                     "pooled", False))
    variants.append(("tumour_only", [s for s in slides if study[s] not in HEALTHY_STUDIES], "pooled", True))
    variants.append(("equal_slide_weight", slides, "slide", True))
    for label, subset, weighting, tuned in variants:
        sc, _, _ = run_loso(store, subset, NAMES, weighting, tuned=tuned)
        for m in NAMES:
            vals = list(sc[m].values())
            sens_rows.append([label, weighting, len(sc[m]), m, round(float(np.mean(vals)), 8),
                              ";".join(f"{k}={round(v, 6)}" for k, v in sc[m].items())])
        print("variant", label, round(time.time() - t0, 1), "s")
    with (RESULTS / "sensitivity.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(["variant", "weighting", "n_groups", "method", "mean_equal_groups", "per_group"])
        wr.writerows(sens_rows)

    with (RESULTS / "pilot_regression.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(["slide_id", "replicated", "pilot_reference", "abs_diff"])
        wr.writerows(pilot_rows)

    manifest = {
        "run_id": RUN_ID, "seed": SEED, "panel_size": PANEL_SIZE,
        "primary_comparator_dev_selected": primary, "primary_note": "argmax of 8-fold mean, optimistic",
        "nested_selection_mean": nested_mean, "means_by_method": mean_by,
        "pilot_seven_group_mean": pilot["seven_group_mean"], "pilot_extra": pilot["extra"],
        "inputs": {"cohort_sha256": file_sha256(ROOT / "results/data/cohort.csv"),
                   "plan_sha256": file_sha256(ROOT / "config/plan.json"),
                   "genes_sha256": file_sha256(ROOT / "local/data/MEND33/genes.npy")},
        "git_head": subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True,
                                   text=True).stdout.strip(),
        "runtime_s": round(time.time() - t0, 1), "slides": slides,
        "groups": {g: list(m) for g, m in groups.items()},
    }
    (RESULTS / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("primary", primary, "mean", round(mean_by[primary], 5), "nested mean", round(nested_mean, 5))
    print({m: round(v, 5) for m, v in mean_by.items()})


if __name__ == "__main__":
    main()
