"""Structured adversarial scientific challenge register for run challenge-s02.

Offline, stdlib-only module. Uses coded IDs (B01-B24) and pseudonyms (D00-D18) only.
Never contains real donor or sample identifiers.
"""
from __future__ import annotations

from collections import Counter
from typing import Any

RUN_ID = "challenge-s02"

SEVERITY_TIERS = (
    "Fatal to the current scientific question",
    "Blocking before outcome modelling",
    "Required sensitivity analysis",
    "Limitation on interpretation",
    "Optional improvement",
)

EVIDENCE_CLASSES = (
    "measured",
    "documented",
    "inferred",
    "assumption",
    "proposed",
)

CHALLENGE_REGISTER: tuple[dict[str, Any], ...] = (
    {
        "id": "C01",
        "number": 1,
        "concern": "Whether 7 IPF and 6 control donors support the proposed claims.",
        "tier": "Limitation on interpretation",
        "targets_challenged": ["design-s01", "design-s02", "EXPERIMENT.md", "DECISION.md"],
        "evidence_class": "inferred",
        "current_status": "open",
        "rationale": (
            "Thirteen primary donors (11 in Option A CV) can support only exploratory feasibility "
            "claims for large, consistent directional differences at k=4. They cannot support "
            "generalizable superiority, disease-subgroup claims, or precise 4-vs-8 label-savings "
            "estimates."
        ),
        "falsification_or_reversal_criterion": (
            "Escalate to 'Fatal to the current scientific question' if the target claim is "
            "expanded beyond exploratory feasibility to population-level superiority or subgroup "
            "effects, OR if the realized paired-donor SD yields a minimum detectable difference "
            "exceeding a meaningful PCC gain (e.g., delta_PCC > 0.10 at 80% power, n=11-13)."
        ),
    },
    {
        "id": "C02",
        "number": 2,
        "concern": "Whether disease, donor, TMA, tissue area, and sample count are confounded.",
        "tier": "Required sensitivity analysis",
        "targets_challenged": ["design-s01", "design-s02", "alignment-s01"],
        "evidence_class": "measured",
        "current_status": "open",
        "rationale": (
            "Every primary donor resides on a single TMA. Tile counts are imbalanced (21,928 IPF "
            "vs 6,589 Control; B14 on TMA3 holds 8,005 tiles = 28.1%), and two donors (D07, D17) "
            "contribute two samples each while 11 contribute one. Slide-by-diagnosis Cramer's "
            "V is ~0.25 at donor level. Hierarchical equal_group_donor_sample weighting removes "
            "tile-count dominance but cannot separate TMA from tissue area or disease."
        ),
        "falsification_or_reversal_criterion": (
            "Escalate to 'Blocking before outcome modelling' if sensitivity comparisons "
            "(equal_group_donor_sample vs equal_tile vs feasible leave-one-TMA-out on TMA1/3/4 "
            "vs single-sample-per-donor deduplication) reverse the sign of atlas-minus-paired "
            "delta_PCC, or if TMA/area covariates explain more prediction-residual variance than "
            "disease or RNA signal."
        ),
    },
    {
        "id": "C03",
        "number": 3,
        "concern": "Whether the absence of cross-slide donors limits identification of slide effects.",
        "tier": "Limitation on interpretation",
        "targets_challenged": ["alignment-s01", "design-s01", "design-s02"],
        "evidence_class": "measured",
        "current_status": "open",
        "rationale": (
            "With 0 cross-slide donors across TMA1-4, slide effects and donor effects are "
            "structurally non-identifiable. Leave-one-slide-out cannot separate new-slide failure "
            "from new-donor failure, and TMA2 LOSO is infeasible for balanced 4-vs-8 draws "
            "(only 3 Control donors remain)."
        ),
        "falsification_or_reversal_criterion": (
            "Slide-effect identifiability is restored only by adding >=2-3 technical-replicate "
            "donors sectioned across multiple slides. Escalate to 'Fatal to the current "
            "scientific question' if the intended claim requires isolating pure slide/scanner "
            "batch variance from biological donor variance within B1 alone."
        ),
    },
    {
        "id": "C04",
        "number": 4,
        "concern": "Whether a slide classifier alone establishes harmful confounding.",
        "tier": "Limitation on interpretation",
        "targets_challenged": ["alignment-s01", "DECISION.md"],
        "evidence_class": "inferred",
        "current_status": "open",
        "rationale": (
            "DECISION.md lists 'severe slide confounding' from slide probes as a replacement "
            "trigger without requiring downstream RNA-error evidence. A frozen pathology encoder "
            "can predict slide identity from benign staining hue or illumination differences "
            "without biasing within-sample gene PCC."
        ),
        "falsification_or_reversal_criterion": (
            "A slide classifier alone never falsifies B1. Harmful confounding is established only "
            "if (a) within-sample gene PCC residuals or atlas-minus-paired delta_PCC differ "
            "systematically across slides beyond donor-level permutation nulls, AND (b) removing "
            "slide-predictable embedding directions or applying stain normalization eliminates "
            "the apparent RNA prediction advantage."
        ),
    },
    {
        "id": "C05",
        "number": 5,
        "concern": (
            "Whether evaluation within slides can distinguish morphology-dependent RNA prediction "
            "from disease or composition shortcuts."
        ),
        "tier": "Blocking before outcome modelling",
        "targets_challenged": ["PLAN.md", "EXPERIMENT.md", "design-s02", "alignment-s01"],
        "evidence_class": "inferred",
        "current_status": "open",
        "rationale": (
            "Neither s01 nor s02 tests whether within-sample per-gene PCC reflects specific "
            "molecular morphology rather than coarse tissue-composition proxies (airspace/lumen "
            "fraction, overall cellularity, RGB/stain density, or library-size proxies). "
            "Although computing per-gene PCC across tiles inside each sample strips constant "
            "sample-mean offsets, tile-level density/composition shortcuts remain unchallenged."
        ),
        "falsification_or_reversal_criterion": (
            "Before claiming morphology-dependent RNA prediction, run an image-only low-level "
            "composition/density baseline (RGB mean/std, tissue-area fraction, nuclear density) "
            "and a within-sample tile-shuffle negative control. The morphology claim is falsified "
            "if the frozen encoder fails to beat the low-level density/color baseline on "
            "within-sample per-gene PCC."
        ),
    },
    {
        "id": "C06",
        "number": 6,
        "concern": (
            "Whether atlas supervision can exploit donor overlap, gene frequencies, lineage "
            "proportions, or disease composition."
        ),
        "tier": "Blocking before outcome modelling",
        "targets_challenged": ["provenance-s01", "leakage-s02", "EXPERIMENT.md"],
        "evidence_class": "measured",
        "current_status": "open",
        "rationale": (
            "GSE136831 vs GSE250346 donor independence remains 'unknown'. Random 100-cell atlas "
            "mixtures are 68.5% IPF / 77.3% Control myeloid vs worker-inferred 20% / 26% in "
            "spatial B1, and 54/336 genes are <1% in both groups. leakage-s02 showed production "
            "code lacks 10k normalization, atlas mixture sampling, rank-16 atlas PCA, and "
            "gene-permutation controls, and linkage.audit uses exact string matching only."
        ),
        "falsification_or_reversal_criterion": (
            "Atlas supervision fails validity if (a) atlas-minus-paired delta_PCC does not "
            "exceed both the full-336 shuffled-gene control and the 54-fixed/282-permuted "
            "control, (b) donor overlap is discovered (overlap_observed), or (c) gains vanish "
            "under lineage-stratified mixtures (with donor cell-reuse disclosed)."
        ),
    },
    {
        "id": "C07",
        "number": 7,
        "concern": (
            "Whether the 336-gene shared panel introduces normalization or target-selection bias."
        ),
        "tier": "Required sensitivity analysis",
        "targets_challenged": ["panel-s01", "provenance-s01", "panel-s02"],
        "evidence_class": "measured",
        "current_status": "open",
        "rationale": (
            "Projecting the 343-gene Xenium panel to 336 exact GSE136831 symbols drops 7 genes "
            "(6 absent plus alias candidate CCN2/CTGF), including CD68, PDGFRA, MS4A7, FKBP11, "
            "SAA2, and SOX2. Normalizing to 10,000 counts on 336 genes shifts denominators "
            "wherever dropped genes carry high counts. VPREB3 stays in the 336 exact set despite "
            "0 post-QV counts in B19 and 2-75 across passing samples. panel-s02 report/findings "
            "were not finalized at challenge review time."
        ),
        "falsification_or_reversal_criterion": (
            "Escalate to 'Blocking before outcome modelling' if comparing 343-gene vs 336-gene "
            "normalization denominators, or toggling CCN2/CTGF and VPREB3 inclusion, reverses "
            "the sign of atlas-minus-paired delta_PCC or materially alters per-sample gene PCC "
            "rankings."
        ),
    },
    {
        "id": "C08",
        "number": 8,
        "concern": "Whether 54.4 um image patches provide sufficient morphological context.",
        "tier": "Required sensitivity analysis",
        "targets_challenged": ["encoder-s01", "EXPERIMENT.md"],
        "evidence_class": "inferred",
        "current_status": "open",
        "rationale": (
            "encoder-s01 verified that resizing 256 px tiles (0.2125 um/px, 54.4 um FOV) to "
            "224 px (0.2429 um/px) matches Midnight-12k's 0.25 um/px pre-training scale, but did "
            "not test biological context sufficiency. A 54.4 um square spans only ~3-5 cell "
            "diameters, smaller than alveoli, airways, vessels, or fibroblastic foci."
        ),
        "falsification_or_reversal_criterion": (
            "Evaluate wider context windows (e.g., 54.4 um vs 108.8 um vs 217.6 um centered on "
            "the identical 54.4 um RNA target) on development folds. Confirm context insufficiency "
            "if wider FOV improves within-sample gene PCC by delta_PCC > 0.05 across a majority "
            "of development donors."
        ),
    },
    {
        "id": "C09",
        "number": 9,
        "concern": (
            "Whether the proposed manual registration criterion (>= 10 landmarks within 5 um) "
            "adequately addresses spatial misalignment."
        ),
        "tier": "Blocking before outcome modelling",
        "targets_challenged": ["alignment-s01", "alignment-s02", "DECISION.md"],
        "evidence_class": "measured",
        "current_status": "open",
        "rationale": (
            "alignment-s02 fixed two scoring defects in alignment-s01 and verified the 0.4062 um "
            "framing bound, but the scientific criterion remains unexecuted (0/288 overlays "
            "scored) and coarse: 10 landmarks cannot bound local non-rigid warp, 5 um is ~9% of "
            "the 54.4 um tile width, and TMA1 holds all 3 nonzero automated peaks (B06 at (2, 4) "
            "um; B05 correlation margin 0.0047)."
        ),
        "falsification_or_reversal_criterion": (
            "Block outcome modelling if any primary sample fails < 10/12 usable landmarks within "
            "5 um without recoverable rigid correction, OR if the real-data +/-2 um / +/-4 um "
            "transcript-shift sweep reverses atlas-minus-paired delta_PCC or degrades baseline "
            "gene PCC by > 10%."
        ),
    },
    {
        "id": "C10",
        "number": 10,
        "concern": (
            "Whether the planned statistical uncertainty procedure supports the intended claims."
        ),
        "tier": "Required sensitivity analysis",
        "targets_challenged": ["PLAN.md", "design-s01", "design-s02"],
        "evidence_class": "measured",
        "current_status": "open",
        "rationale": (
            "The conditional 10,000-resample paired donor bootstrap (seed 0) ignores variance "
            "from overlapping CV training folds, draw selection, and repeated-donor weighting "
            "(D01 tested 2x in Option A cyclic; D00 tested 2x in Option B cyclic). Additionally, "
            "design-s02 proved raw seeds 0..4 repeat 8-donor sets in Option A (only 3/5 unique "
            "set8 in all 6/6 folds)."
        ),
        "falsification_or_reversal_criterion": (
            "Downgrade interval-coverage claims if comparing the conditional bootstrap CI "
            "against (a) exact donor-level sign-flip permutation, (b) leave-one-donor-out "
            "jackknife variance, and (c) all-pairs CV (30/42 folds) shows sign disagreement or "
            "interval width expansion > 1.5x."
        ),
    },
    {
        "id": "C11",
        "number": 11,
        "concern": (
            "Whether Option A provides meaningful independent confirmation with only two sealed "
            "donors."
        ),
        "tier": "Fatal to the current scientific question",
        "targets_challenged": ["design-s01", "design-s02", "EXPERIMENT_AMENDMENT_PROPOSAL.md"],
        "evidence_class": "measured",
        "current_status": "open",
        "rationale": (
            "A sealed pair of 1 IPF + 1 Control donor (n=2) cannot provide meaningful "
            "independent confirmation. As design-s02 proved, n=2 admits only 3 distinct "
            "bootstrap means, omits any 95% CI, and has a minimum possible two-sided sign-test "
            "p-value of 0.50 even under unanimous directional agreement. Option A Stage 4 works "
            "only as an anti-overfitting sanity check, not confirmatory validation."
        ),
        "falsification_or_reversal_criterion": (
            "Downgrade to 'Limitation on interpretation' only if EXPERIMENT.md explicitly "
            "relabels Option A Stage 4 from confirmatory validation to descriptive sanity check, "
            "OR replace with a genuinely independent external cohort having >= 6-8 donors per "
            "group for true confirmatory testing."
        ),
    },
    {
        "id": "C12",
        "number": 12,
        "concern": (
            "Whether any additional negative controls are essential before outcome modelling."
        ),
        "tier": "Blocking before outcome modelling",
        "targets_challenged": ["EXPERIMENT.md", "provenance-s01", "leakage-s02"],
        "evidence_class": "proposed",
        "current_status": "open",
        "rationale": (
            "EXPERIMENT.md includes only one single gene-permutation control, and provenance-s01 "
            "adds one 54-fixed/282-permuted variant. Three essential controls remain absent: "
            "(1) within-sample tile-shuffled image-RNA pairing control, (2) low-level image-only "
            "density/color baseline, and (3) random-subspace regularization control in the PCA "
            "arm. Production code currently implements none of these controls (leakage-s02)."
        ),
        "falsification_or_reversal_criterion": (
            "Outcome modelling remains blocked until the production pipeline implements and "
            "passes tests for all controls. Any atlas-assisted gain that fails to beat the "
            "random-subspace, tile-shuffled, or gene-permuted controls falsifies the biological "
            "supervision hypothesis."
        ),
    },
)


def validate_register(register: tuple[dict[str, Any], ...] | list[dict[str, Any]] = CHALLENGE_REGISTER) -> dict[str, Any]:
    """Validate structure, exact 12-concern coverage, tiers, and reversal criteria."""
    if len(register) != 12:
        raise ValueError(f"expected exactly 12 concerns, got {len(register)}")
    seen_ids: set[str] = set()
    seen_nums: set[int] = set()
    required_keys = (
        "id",
        "number",
        "concern",
        "tier",
        "targets_challenged",
        "evidence_class",
        "current_status",
        "rationale",
        "falsification_or_reversal_criterion",
    )
    for entry in register:
        if not isinstance(entry, dict):
            raise ValueError("each challenge entry must be a dict")
        for key in required_keys:
            if key not in entry:
                raise ValueError(f"missing key '{key}' in {entry.get('id', '?')}")
        cid = entry["id"]
        num = entry["number"]
        if not isinstance(cid, str) or not cid.strip() or cid in seen_ids:
            raise ValueError(f"bad or duplicate id: {cid!r}")
        if not isinstance(num, int) or num not in range(1, 13) or num in seen_nums:
            raise ValueError(f"bad or duplicate concern number: {num!r}")
        seen_ids.add(cid)
        seen_nums.add(num)
        if entry["tier"] not in SEVERITY_TIERS:
            raise ValueError(f"invalid severity tier for {cid}: {entry['tier']!r}")
        if entry["evidence_class"] not in EVIDENCE_CLASSES:
            raise ValueError(f"invalid evidence class for {cid}: {entry['evidence_class']!r}")
        if not isinstance(entry["targets_challenged"], list) or not entry["targets_challenged"]:
            raise ValueError(f"targets_challenged must be non-empty list for {cid}")
        for text_key in ("concern", "current_status", "rationale", "falsification_or_reversal_criterion"):
            val = entry[text_key]
            if not isinstance(val, str) or not val.strip():
                raise ValueError(f"{text_key} must be non-empty text for {cid}")
    return {
        "valid": True,
        "count": len(register),
        "tier_counts": tier_counts(register),
    }


def tier_counts(register: tuple[dict[str, Any], ...] | list[dict[str, Any]] = CHALLENGE_REGISTER) -> dict[str, int]:
    """Return counts for all five required severity tiers."""
    counts = Counter(entry["tier"] for entry in register)
    return {tier: counts.get(tier, 0) for tier in SEVERITY_TIERS}


def get_concern(concern_id_or_num: str | int, register: tuple[dict[str, Any], ...] | list[dict[str, Any]] = CHALLENGE_REGISTER) -> dict[str, Any]:
    """Look up a single concern by ID ('C01') or concern number (1..12)."""
    for entry in register:
        if entry["id"] == concern_id_or_num or entry["number"] == concern_id_or_num:
            return dict(entry)
    raise KeyError(f"unknown concern: {concern_id_or_num!r}")


def blocking_or_fatal(register: tuple[dict[str, Any], ...] | list[dict[str, Any]] = CHALLENGE_REGISTER) -> list[dict[str, Any]]:
    """Return concerns classified as Fatal or Blocking before outcome modelling."""
    critical = {SEVERITY_TIERS[0], SEVERITY_TIERS[1]}
    return [dict(entry) for entry in register if entry["tier"] in critical]
