"""Provenance audit helpers for provenance-s01. Pure stdlib, offline, no real IDs."""
import hashlib
import random

INDEPENDENCE_STATES = (
    "overlap_observed",
    "no_observed_overlap",
    "independence_documented",
    "unknown",
)
MAPPING_STATES = ("documented", "verified", "inferred", "unresolved")


def panel_digest(genes, trailing_newline=False):
    """Return SHA-256 of unique sorted gene symbols joined by LF."""
    if not genes or not all(isinstance(g, str) and g.strip() for g in genes):
        raise ValueError("genes must be a non-empty sequence of non-empty strings")
    cleaned = [g.strip() for g in genes]
    if len(cleaned) != len(set(cleaned)):
        raise ValueError("genes must be unique")
    payload = "\n".join(sorted(cleaned)) + ("\n" if trailing_newline else "")
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def classify_overlap(panel_genes, reference_symbols, aliases=None):
    """Partition panel genes into exact, alias_candidate, and missing."""
    if not panel_genes:
        raise ValueError("panel_genes must not be empty")
    ref = {s.strip() for s in reference_symbols if isinstance(s, str) and s.strip()}
    alias_map = dict(aliases or {})
    exact, alias_hits, missing = [], [], []
    seen = set()
    for gene in panel_genes:
        if not isinstance(gene, str) or not gene.strip():
            raise ValueError("panel gene must be a non-empty string")
        g = gene.strip()
        if g in seen:
            raise ValueError(f"duplicate panel gene: {g}")
        seen.add(g)
        if g in ref:
            exact.append(g)
        elif g in alias_map and alias_map[g] in ref:
            alias_hits.append((g, alias_map[g]))
        else:
            missing.append(g)
    return {
        "exact": sorted(exact),
        "alias_candidate": sorted(alias_hits),
        "missing": sorted(missing),
    }


def low_detection_both(genes, det_a, det_b, threshold=0.01):
    """Return sorted genes strictly below threshold in both groups."""
    if not (len(genes) == len(det_a) == len(det_b)) or not genes:
        raise ValueError("genes, det_a, and det_b must have equal non-zero length")
    if not (0.0 <= threshold <= 1.0):
        raise ValueError("threshold must be within [0, 1]")
    out = []
    for g, a, b in zip(genes, det_a, det_b):
        if not (0.0 <= a <= 1.0 and 0.0 <= b <= 1.0):
            raise ValueError("detection fractions must be within [0, 1]")
        if a < threshold and b < threshold:
            out.append(g)
    return sorted(out)


def evaluate_independence(crosswalk_status, institutions_differ=False, identical_labels=0):
    """Return conservative independence status; never infer independence from sites or zero label hits."""
    if crosswalk_status not in INDEPENDENCE_STATES:
        raise ValueError(f"invalid independence status: {crosswalk_status}")
    if identical_labels < 0:
        raise ValueError("identical_labels must be non-negative")
    if crosswalk_status == "overlap_observed" or identical_labels > 0:
        return "overlap_observed" if crosswalk_status == "overlap_observed" else "unknown"
    # Even if institutions differ and identical_labels == 0, never upgrade to independence_documented.
    return crosswalk_status


def permissible_claims(independence_status):
    """Separate permissible claims by independence status, keeping paired feasibility independent."""
    if independence_status not in INDEPENDENCE_STATES:
        raise ValueError(f"invalid independence status: {independence_status}")
    base = {
        "paired_only_feasibility": True,
        "atlas_panel_descriptives": True,
        "exploratory_atlas_comparison_labeled": True,
        "independent_external_reference_claim": independence_status == "independence_documented",
        "confirmatory_donor_disjoint_atlas_claim": independence_status == "independence_documented",
    }
    return base


def shuffled_gene_permutation(genes, fixed_genes=(), seed=0):
    """Return deterministic gene permutation keeping fixed_genes at their original indices."""
    if not genes or len(genes) != len(set(genes)):
        raise ValueError("genes must be non-empty and unique")
    fixed = set(fixed_genes)
    unknown = fixed - set(genes)
    if unknown:
        raise ValueError(f"fixed_genes not in genes: {sorted(unknown)}")
    movable_idx = [i for i, g in enumerate(genes) if g not in fixed]
    movable_vals = [genes[i] for i in movable_idx]
    rng = random.Random(seed)
    rng.shuffle(movable_vals)
    result = list(genes)
    for i, val in zip(movable_idx, movable_vals):
        result[i] = val
    return result
