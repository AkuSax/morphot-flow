"""Validate results/biology/programs.json before any replication outcome is viewed.

Usage: python -m streams.biology.validate_programs [PATH]
Exit status 0 when valid, 1 otherwise. Uses only the standard library.
"""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT = ROOT / "results" / "biology" / "programs.json"

ORGANS = {"Kidney", "Brain", "Bowel"}
REPLICATION = ("Kidney", "Brain")
ROLES = {"primary", "negative_control", "development_exercise"}
STATUS_BY_ROLE = {
    "primary": {"candidate", "no_defensible_endpoint"},
    "negative_control": {"procedural"},
    "development_exercise": {"pipeline_exercise"},
}
SYMBOL = re.compile(r"^[A-Z0-9][A-Z0-9.-]*$")
BASE_KEYS = {"id", "organ", "role", "status", "gene_symbols", "source"}
SCORED_KEYS = {"n_genes", "directions", "coverage_threshold", "missing_gene_rule", "scoring", "decision"}


def _need(cond, errors, msg):
    if not cond:
        errors.append(msg)


def _check_symbols(prog, errors):
    pid = prog["id"]
    genes = prog["gene_symbols"]
    _need(isinstance(genes, list) and all(isinstance(g, str) for g in genes), errors, f"{pid}: gene_symbols must be strings")
    if not isinstance(genes, list):
        return
    _need(len(set(genes)) == len(genes), errors, f"{pid}: duplicate gene symbols")
    bad = [g for g in genes if not SYMBOL.match(g)]
    _need(not bad, errors, f"{pid}: malformed symbols {bad[:5]}")
    _need(prog["n_genes"] == len(genes), errors, f"{pid}: n_genes {prog['n_genes']} != {len(genes)}")
    dirs = prog["directions"]
    _need(isinstance(dirs, dict), errors, f"{pid}: directions must be a mapping")
    if isinstance(dirs, dict):
        _need(set(dirs) == set(genes), errors, f"{pid}: directions keys must equal gene_symbols")
        _need(all(v in (1, -1) for v in dirs.values()), errors, f"{pid}: directions must be +1 or -1")


def _check_common(prog, errors):
    pid = prog["id"]
    ct = prog["coverage_threshold"]
    _need(isinstance(ct, dict), errors, f"{pid}: coverage_threshold must be a mapping")
    if isinstance(ct, dict):
        mf = ct.get("min_fraction")
        mg = ct.get("min_genes")
        _need(isinstance(mf, (int, float)) and 0 < mf <= 1, errors, f"{pid}: min_fraction must be in (0,1]")
        _need(isinstance(mg, int) and mg >= 1, errors, f"{pid}: min_genes must be a positive integer")
    for key in ("missing_gene_rule", "scoring", "decision"):
        _need(isinstance(prog.get(key), str) and prog[key].strip(), errors, f"{pid}: {key} missing")


def validate(doc):
    """Return a list of error strings; an empty list means valid."""
    errors = []
    if not isinstance(doc, dict):
        return ["top level must be an object"]
    _need(doc.get("schema_version") == 1, errors, "schema_version must be 1")
    _need(isinstance(doc.get("locked"), bool), errors, "locked must be a boolean")
    programs = doc.get("programs")
    if not isinstance(programs, list) or not programs:
        return errors + ["programs must be a non-empty list"]

    ids = []
    for prog in programs:
        if not isinstance(prog, dict):
            errors.append("each program must be an object")
            continue
        pid = prog.get("id", "<no id>")
        ids.append(pid)
        missing = BASE_KEYS - set(prog)
        if prog.get("status") != "no_defensible_endpoint":
            missing |= SCORED_KEYS - set(prog)
        if missing:
            errors.append(f"{pid}: missing keys {sorted(missing)}")
            continue
        _need(prog["organ"] in ORGANS, errors, f"{pid}: unknown organ {prog['organ']}")
        _need(prog["role"] in ROLES, errors, f"{pid}: unknown role {prog['role']}")
        allowed = STATUS_BY_ROLE.get(prog["role"], set())
        _need(prog["status"] in allowed, errors, f"{pid}: status {prog['status']} not allowed for role {prog['role']}")
        src = prog["source"]
        _need(isinstance(src, dict) and "name" in src, errors, f"{pid}: source.name missing")
        if prog["status"] in {"candidate", "pipeline_exercise"}:
            _need(isinstance(src, dict) and str(src.get("url", "")).startswith("https://"), errors, f"{pid}: source.url must be https")
            _check_symbols(prog, errors)
            _check_common(prog, errors)
            _need(prog["gene_symbols"], errors, f"{pid}: gene list is empty")
        elif prog["status"] == "procedural":
            _need(prog["gene_symbols"] == [], errors, f"{pid}: procedural control must not ship symbols before lock")
            _need(isinstance(prog.get("n_genes"), int) and prog["n_genes"] > 0, errors, f"{pid}: n_genes must be positive")
            _need(isinstance(prog.get("selection"), str) and "48317" in prog["selection"], errors, f"{pid}: selection must cite seed 48317")
            _check_common(prog, errors)
        elif prog["status"] == "no_defensible_endpoint":
            _need(prog["gene_symbols"] == [], errors, f"{pid}: no-endpoint program must have no genes")
            _need(isinstance(prog.get("reason"), str) and len(prog["reason"]) > 40, errors, f"{pid}: a substantive reason is required")

    _need(len(ids) == len(set(ids)), errors, "program ids must be unique")

    by_organ = {}
    for prog in programs:
        if isinstance(prog, dict) and "organ" in prog:
            by_organ.setdefault(prog["organ"], []).append(prog)
    for organ in REPLICATION + ("Bowel",):
        group = by_organ.get(organ, [])
        roles = [p["role"] for p in group]
        if organ in REPLICATION:
            _need(roles.count("primary") == 1, errors, f"{organ}: exactly one primary entry required")
        _need(roles.count("negative_control") == 1, errors, f"{organ}: exactly one negative control required")
        if organ == "Bowel":
            _need(roles.count("development_exercise") == 1, errors, "Bowel: one development exercise program required")
        prim = [set(p.get("gene_symbols", [])) for p in group if p.get("role") in {"primary", "development_exercise"}]
        ctrl = [set(p.get("gene_symbols", [])) for p in group if p.get("role") == "negative_control"]
        for a in prim:
            for b in ctrl:
                overlap = a & b
                _need(not overlap, errors, f"{organ}: primary and negative control overlap on {sorted(overlap)[:5]}")
    return errors


def main(argv):
    path = Path(argv[1]) if len(argv) > 1 else DEFAULT
    try:
        doc = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        print("FAIL cannot read", path, exc)
        return 1
    errors = validate(doc)
    if errors:
        for e in errors:
            print("FAIL", e)
        return 1
    n = len(doc["programs"])
    print("OK", path.name, n, "programs; sizes", {p["id"]: p.get("n_genes") for p in doc["programs"]})
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
