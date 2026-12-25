"""Writes REPORT.md from results.json. python report.py"""
import json

from core import HERE

o = json.loads((HERE / "results.json").read_text())
Q = ("10%", "20%", "30%", "50%", "75%", "100%")
raw, cor, lora, lcor = (o["selective"][k] for k in ("raw", "corrected", "lora_raw", "lora_corrected"))
f = lambda x, n=3: f"{x:.{n}f}"
row = lambda *c: "| " + " | ".join(str(x) for x in c) + " |"
head = lambda *c: row(*c) + "\n" + row(*["---"] * len(c))
diff = lambda c: f"{c['gain']:+.4f} ({c['low']:+.4f} to {c['high']:+.4f}) | {c['wins']}/{c['studies']} | {c['p']:.4f}"
METHODS = ("random", "coverage only (units)", "historical mean only", "gene-level model (no slide)", "ensemble agreement only", "predicted SD only", "combined", "combined, trees", "combined, wrong slide", "oracle")


def curves(v):
    return "\n".join([head("Method", *Q, "AUAC", "AURC", "Spearman", "Share of oracle gain")] + [
        row(n, *(f(v["methods"][n]["curve"][q]) for q in Q), f(v["methods"][n]["auac"]), f(v["methods"][n]["aurc"]), f(v["methods"][n]["spearman"], 2), f"{v['methods'][n]['share_of_oracle']:.0%}") for n in METHODS])


def compared(v):
    return "\n".join([head("Comparison (AUAC)", "Gain (95% interval)", "Studies up", "p")] + [row(n, *diff(c).split(" | ")) for n, c in v["comparisons"].items() if "matched" not in n])


def studies():
    out = [head("Study (blocks)", "All maps", "Coverage", "History", "Agreement", "Combined", "Oracle", "Combined, top 10%", "Top 10% with raw r ≥ 0.15", "Spearman, history → combined", "AUROC r ≥ 0.15")]
    s = lambda n, u: raw["methods"][n]["by_study"][u]
    for u, k in o["counts"]["blocks_by_study"].items():
        out.append(row(f"{u} ({k})", *(f(s(n, u)["auac"]) for n in ("random", "coverage only (units)", "historical mean only", "ensemble agreement only", "combined", "oracle")), f(s("combined", u)["curve"]["10%"]),
                       f"{o['share_reliable_by_study']['raw r >= 0.15'][u]['10%']:.0%}", f"{s('historical mean only', u)['spearman']:.2f} → {s('combined', u)['spearman']:.2f}", f(o["classification"]["raw r >= 0.15"]["combined"]["auroc_by_study"][u], 2)))
    return "\n".join(out)


def study_corrected():
    out = [head("Study", *Q, "AUAC: history", "AUAC: combined", "Top 10% with corrected r ≥ 0.30")]
    for u in o["counts"]["blocks_by_study"]:
        c = cor["methods"]["combined"]["by_study"][u]
        out.append(row(u, *(f(c["curve"][q]) for q in Q), f(cor["methods"]["historical mean only"]["by_study"][u]["auac"]), f(c["auac"]), f"{o['share_reliable_by_study']['corrected r >= 0.30'][u]['10%']:.0%}"))
    return "\n".join(out)


def ablation():
    return "\n".join([head("Features", "Raw AUAC", "Raw Spearman", "Raw top 20%", "Corrected AUAC", "Raw gain over no slide", "Studies up", "p")] + [
        row(n, f(a["raw"]["auac"]), f(a["raw"]["spearman"], 2), f(a["raw"]["top20"]), f(a["corrected"]["auac"]), f"{a['raw']['vs_no_slide']['gain']:+.4f}", f"{a['raw']['vs_no_slide']['wins']}/8", f(a["raw"]["vs_no_slide"]["p"])) if n != "coverage + stability (no slide)"
        else row(n, f(a["raw"]["auac"]), f(a["raw"]["spearman"], 2), f(a["raw"]["top20"]), f(a["corrected"]["auac"]), "reference", "", "") for n, a in o["ablation"].items()])


def classes():
    out = [head("Label", "Base rate", *(f"{n}: AUROC / AUPRC" for n in ("Coverage", "History", "Agreement", "Predicted SD", "Combined")))]
    for l, v in o["classification"].items():
        out.append(row(l, f"{v['combined']['prevalence']:.0%}", *(f"{v[n]['auroc']:.2f} / {v[n]['auprc']:.2f}" for n in ("coverage only (units)", "historical mean only", "ensemble agreement only", "predicted SD only", "combined"))))
    return "\n".join(out)


def benefit(k):
    v = o["measurement_benefit"][k]
    return "\n".join([head("Ranking", "Top 10%", "Top 20%", "Top 50%", "All", "AUAC", "Spearman", "AUROC, high gap", "AUROC, fixable among failing")] + [
        row(n, *(f(t["curve"][q]) for q in ("10%", "20%", "50%", "100%")), f(t["auac"]), f(t["spearman"], 2), f(v["high_gap"][n]["auroc"], 2), f(v["fixable_among_failing"][n]["auroc"], 2)) for n, t in v["methods"].items()])


def posthoc():
    out = [head("Slide features come from", "Raw AUAC", "The slide itself (same studies)", "Gain of the slide itself", "Studies up", "p")]
    for n, k in (("mean over one slide of each of the 7 other studies", "mean of other studies' slides"), ("another donor/glass-slide block of the same study", "sibling slide of the same study")):
        x = o["post_hoc"]["raw"][k]
        out.append(row(n, f(x["auac"]), f(x.get("combined_same_studies", raw["methods"]["combined"]["auac"])), *diff(x["combined_gains"]).split(" | ")))
    return "\n".join(out)


c, H, C, S, P = o["counts"], raw["methods"]["historical mean only"], raw["methods"]["combined"], o["share_reliable_among_kept"], o["post_hoc"]["raw"]
Hc, Cc = cor["methods"]["historical mean only"], cor["methods"]["combined"]
cal, cg = o["calibration"]["combined"], o["calibration"]["gene-level model (no slide)"]
sib = P["sibling slide of the same study"]
at = lambda n: cal["by_study"][n]["precision"]
text = f"""# Trust gate: which predicted gene maps to keep before any RNA is measured | 24 December 2026

**Verdict: a pre-RNA score ranks gene maps well enough to make a shortlist, not well enough to certify a map. Slide-specific H&E signal beats the historical gene ranking in {raw['comparisons']['combined vs historical mean only']['wins']} of 8 studies, but by a small margin.**

- **Shortlist: yes.** Keeping the top 10% of maps raises mean raw r from {f(C['curve']['100%'])} to {f(C['curve']['10%'])}, and corrected r from {f(Cc['curve']['100%'])} to {f(Cc['curve']['10%'])}.
- **Most of that needs no slide.** The mean HEST r of each gene already gives {f(H['curve']['10%'])} (corrected {f(Hc['curve']['10%'])}). It captures {H['share_of_oracle']:.0%} of the gain a perfect ranking would give; the combined score captures {C['share_of_oracle']:.0%}.
- **Certification: no.** Of the maps with predicted raw r of 0.15 or more, only {cal['precision']:.0%} reach 0.15 (bone marrow {at('GSE335962 bone marrow'):.0%}, kidney {at('Zenodo 15789780 kidney'):.0%}).
- **Which genes need local RNA: weak.** H&E adds nothing there over the historical gap of each gene.

Exploratory, not a confirmation: average scores of these 8 studies were known from H19 to H24. [PLAN.md](PLAN.md) fixed the features, the primary metric and the three primary tests before any score was computed here. It was not registered elsewhere. The gap models, calibration and LoRA tables are secondary.

## Setup

- **Training:** HEST only, 60 sections, 15 merged units, {c['hest_maps']:,} maps. Histories, distances and ensembles leave the target's unit out (two units out for the history).
- **Test:** {c['sections']} external sections, 8 studies, {c['blocks']} donor/glass-slide blocks, {c['maps']:,} maps. {c['maps_corrected']:,} have reliability of 0.10 or more in a half and enter the corrected score.
- **Maps:** the frozen public ridge on UNI2-h. Genes that HEST never measured cannot be predicted and are left out.
- **Averages:** genes ranked inside a section, then sections, blocks, studies with equal weight.
- **Model choice, HEST only:** ridge ({o['hest_choice']['leave_one_unit_out_auac']['ridge 0.01']:.4f}) over boosted trees ({o['hest_choice']['leave_one_unit_out_auac']['trees']:.4f}). This is a tie in practice, and the external results are nearly the same.
- **AUAC** is mean accuracy over coverage 5% to 100%. AURC = 1 - AUAC. **Oracle** ranks by the true r. **p** is an exact one-sided sign flip over 8 studies; its lowest possible value is 0.0039, and it is not corrected for the many secondary comparisons.

## Accuracy against coverage, raw r

{curves(raw)}

{compared(raw)}

The three planned comparisons (coverage, history, no slide) all pass. Holm-corrected p is 0.012 for each.

## Accuracy against coverage, corrected r

{curves(cor)}

{compared(cor)}

## By study

Raw r. Columns "All maps" to "Oracle" are AUAC.

{studies()}

Corrected r, combined score at each coverage:

{study_corrected()}

The combined score beats random in every study, but the same 10% cut means different things. In diabetic skin nearly every kept map passes; in bone marrow few do, on either score.

## Does the slide matter, or only the gene?

The plan required p < 0.05 and 7 of 8 studies against the same model without slide features, and a loss with a wrong slide. **Both hold.** The wrong slide drops AUAC to {f(raw['methods']['combined, wrong slide']['auac'])}, below history.

That control uses other tissues, so two harder ones were added after the first reading (post hoc):

{posthoc()}

- With a sibling slide the score no longer beats history ({sib['vs_history']['wins']} of {sib['vs_history']['studies']} studies, {sib['vs_history']['gain']:+.4f}). The gain needs the slide itself, not only its tissue. Six studies have more than one block.
- The effect is small: {raw['comparisons']['combined vs historical mean only']['gain']:+.4f} AUAC over history, about {raw['comparisons']['combined vs historical mean only']['gain'] / H['auac']:.0%}. At 10% coverage the share of maps with corrected r of 0.30 or more goes from {S['corrected r >= 0.30']['historical mean only']['10%']:.0%} to {S['corrected r >= 0.30']['combined']['10%']:.0%}.

## Ablation

{ablation()}

- **The ensemble family drives the lift.** Alone it equals the full model. Its strongest member is the spatial spread (SD) of the public model's own prediction on the slide: alone it has raw AUAC {f(raw['methods']['predicted SD only']['auac'])}, against {f(C['auac'])} for all features ({P['combined vs predicted SD only']['wins']} of 8 studies favor all).
- **Agreement between single-unit models** is only slightly better than history on raw r ({raw['comparisons']['ensemble agreement only vs historical mean only']['wins']} of 8, {raw['comparisons']['ensemble agreement only vs historical mean only']['gain']:+.4f}), and not reliably so on corrected r (p = {cor['comparisons']['ensemble agreement only vs historical mean only']['p']:.2f}).
- **Distance to the HEST slides is useless** for ranking genes inside a slide. Weighting history by that distance does not help either.
- **Coverage is a poor guide:** most genes come from the same 5K panel and tie.
- Adding coverage and the other stability numbers to the historical mean does not improve it.

## Classification and calibration

{classes()}

- Predicted against observed raw r: bias {cal['bias']:+.3f}, mean error {f(cal['abs_error'])}, slope {cal['slope']:.2f}. Without slide features the bias is {cg['bias']:+.3f} and the error {f(cg['abs_error'])}.
- Rule "keep if predicted r is at least 0.15": keeps {cal['kept']:.0%} of maps, precision {cal['precision']:.0%} (base rate {cal['base_rate']:.0%}); without slide features {cg['precision']:.0%}. By study {min(v['precision'] for v in cal['by_study'].values()):.0%} to {max(v['precision'] for v in cal['by_study'].values()):.0%}.
- A boosted-tree probability of raw r ≥ 0.15 has calibration error {f(o['probability']['ece'])} and Brier score {f(o['probability']['brier'])} (constant HEST rate: {f(o['probability']['constant_hest_rate']['ece'])} and {f(o['probability']['constant_hest_rate']['brier'])}).

## LoRA predictions

Per-gene LoRA scores existed only for reliable genes, so all genes were rescored from the cached LoRA features and head. The gate was not refitted.

| | All maps | History, top 10% | Combined, top 10% | Gain in AUAC over history | Studies up | p |
|---|---|---|---|---|---|---|
| Raw r | {f(lora['methods']['combined']['curve']['100%'])} | {f(lora['methods']['historical mean only']['curve']['10%'])} | {f(lora['methods']['combined']['curve']['10%'])} | {diff(lora['comparisons']['combined vs historical mean only'])} |
| Corrected r | {f(lcor['methods']['combined']['curve']['100%'])} | {f(lcor['methods']['historical mean only']['curve']['10%'])} | {f(lcor['methods']['combined']['curve']['10%'])} | {diff(lcor['comparisons']['combined vs historical mean only'])} |

The ranking carries over to a second model, but the two share their encoder family and training data.

## Which genes need local measurement?

Gain in raw r of the in-section model over the public one, for the genes ranked first:

{benefit('gap')}

Gain in raw r from 300 local cells:

{benefit('gap300')}

- The rankings beat chance, but AUROC for a high gap (corrected gap of 0.10 or more) is at most {max(v['auroc'] for v in o['measurement_benefit']['gap']['high_gap'].values()):.2f}.
- "Fixable among failing" separates maps with corrected public r below 0.30 whose in-section model reaches 0.30 from those that fail either way. The best ranking is the simple historical gap.
- A low trust score does **not** mean "measure this gene". It is worse than chance at finding fixable genes: many low-trust genes fail with local RNA too.

## Leakage checks

- Counts, totals and nuclear counts of three external slides were replaced by noise on disk. Features, scores and rankings are bit-identical. On the slide where this was measured (NI03), the same noise takes accuracy to about 0.
- The feature code also runs with the count file absent, and no count file is opened.
- The history of a HEST unit is always empty for that unit. One nested history was refitted directly and agrees.
- Outcomes repeat the frozen H19 rows (public, in-section, 300 cells) in all 39 sections, and the cached LoRA scores gene by gene.

## Limits

- **Eight studies, 26 blocks.** Kidney and diabetic skin are one block each. Donor IDs are missing for 12 sections, so blocks there rest on the glass slide.
- **"Before RNA" is emulated.** Cell positions come from Xenium segmentation and include only cells with transcripts. A real H&E-only user needs an H&E nucleus detector; this was not tested.
- **Genes on the panel only.** Panels are chosen by experts and measure expressed genes. For other genes the gate is untested.
- **Corrected r uses target RNA to choose genes** (reliability of 0.10 or more). It describes maps that could be checked, not a rule a user could apply. Raw r punishes weakly expressed genes, so part of the ranking is a ranking of expression level.
- **Corrected public mean is {f(o['check_paper_means']['public'])}, not the 0.1905 of the paper.** Same scores, other averages: see the note below.
- The feature basis (512 components) was fitted on all HEST slides, images only. The HEST choice of penalty and model is slightly optimistic, because histories of training units contain the held-out unit. Neither touches the external studies.
- One platform (Xenium), one encoder family, single-cell targets.

NOTE_AVERAGE

## Files

- [core.py](core.py) features, [build.py](build.py) caches, [evaluate.py](evaluate.py) models and tables, [report.py](report.py) this file, [run.sh](run.sh) everything in order
- [test_trust_gate.py](test_trust_gate.py) tests, [results.json](results.json) all numbers by study
- `cache/` can be rebuilt (0.5 GB) and is ignored by Git. Every step of `run.sh` was run, but separately, not as one script
"""
note = "**Average.** The paper averages the reliable genes of each half and weighs donors equally. Here a gene is one map, averaged over the halves where it is reliable, and donors on one glass slide form one block. With the paper's averages the stored scores give 0.1905."
(HERE / "REPORT.md").write_text(text.replace("NOTE_AVERAGE", note), encoding="utf-8", newline="\n")
