"""Score human audit responses against the private key; apply the pre-registered escalation rules.

    python -B -m phase2.s06.audit.score        # prints aggregates; writes private/score.json

Run only after the reviewer has finished a mode. Reads responses; never writes them. The random
stratum, repeats, sentinels, census, escalation and targeted items are reported separately.
The original 10-of-12 gate is evaluated only for samples with all 12 overlays reviewed.

Item classes: pass (usable, distance <= 5 um, not flagged), fail (usable, > 5 um), unusable,
unresolved (judgment uncertain, or a usable answer the reviewer flagged as ambiguous).
Unresolved is never a pass and never a confirmed failure; it goes to expert adjudication.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

from phase2.s06.audit import bounds
from phase2.s06.audit import frame as fr

TOL_UM = 5.0
CENTRE = (15.0, 15.0)
ANCHOR_UM = 0.5
# Pre-registered reliability and escalation thresholds (HUMAN_AUDIT_DESIGN.md section 6).
MIN_SENTINELS_CAUGHT = 3        # of 4 per mode
MAX_REPEAT_DISAGREE = 1         # of 4 repeats
MAX_UNRESOLVED_RATE = 0.20
MAX_ANCHORED_RATE = 0.50
COHORT_FULL_SAMPLES = 2         # >= 2 samples with a confirmed failure in one cohort -> full cohort
COHORT_FULL_ITEMS = 3           # or >= 3 non-pass random items in one cohort
ESCALATION_MODES = ("escalation", "escalationb", "escalationc", "escalationd")
NONPASS = ("fail", "unusable")


def mode_rank(mode: str) -> int:
    order = ("reduced",) + ESCALATION_MODES + ("targeted", "full")
    return order.index(mode) if mode in order else len(order)


def load_key(root: Path, mode: str) -> dict:
    return json.loads((fr.private_dir(root) / f"key_{mode}.json").read_text(encoding="utf-8"))["items"]


def modes_built(root: Path) -> list[str]:
    return sorted((p.stem[4:] for p in (fr.private_dir(root)).glob("key_*.json")
                   if re.fullmatch(r"[a-z]+", p.stem[4:])), key=mode_rank)


def live_submissions(root: Path, mode: str) -> dict[str, dict]:
    """Replay append-only events: submit sets the item's answer, retract removes it."""
    return replay_history(root, mode)[0]


def replay_history(root: Path, mode: str) -> tuple[dict[str, dict], dict[str, list[dict]]]:
    """(live answers, full per-item history of submit and retract events)."""
    path = root / "responses" / mode / "events.jsonl"
    state: dict[str, dict] = {}
    history: dict[str, list[dict]] = {}
    if not path.exists():
        return state, history
    raw = path.read_text(encoding="utf-8")
    lines = raw.split("\n")
    for idx, line in enumerate(lines):
        if not line.strip():
            continue
        try:
            e = json.loads(line)
        except json.JSONDecodeError:
            if idx == len(lines) - 1 and not raw.endswith("\n"):
                break  # torn final write, never acknowledged by the app
            raise
        if e.get("type") == "submit":
            state[e["item"]] = e
            history.setdefault(e["item"], []).append(e)
        elif e.get("type") == "retract":
            state.pop(e["item"], None)
            history.setdefault(e["item"], []).append(e)
    return state, history


def valid_point(p) -> bool:
    """Two finite coordinates inside the 30 um window."""
    try:
        return len(p) == 2 and all(math.isfinite(float(v)) and 0.0 <= float(v) <= 30.0 for v in p)
    except (TypeError, ValueError):
        return False


def outcome(sub: dict) -> dict:
    he, tx = sub.get("he_um"), sub.get("tx_um")
    he = [float(v) for v in he] if valid_point(he) else None
    tx = [float(v) for v in tx] if valid_point(tx) else None
    d = math.dist(he, tx) if he and tx else None
    anchored = bool(he and tx and math.dist(he, CENTRE) <= ANCHOR_UM and math.dist(tx, CENTRE) <= ANCHOR_UM)
    j, flag = sub["judgment"], bool(sub.get("flag"))
    if j == "usable":
        if d is None or not math.isfinite(d):
            cls = "unresolved"          # missing, non-finite or out-of-window clicks never pass
        elif not d <= TOL_UM:
            cls = "fail"
        else:
            cls = "unresolved" if flag else "pass"
    elif j == "unusable":
        cls = "unusable"
    else:
        cls = "unresolved"              # uncertain, or any unknown judgment
    return dict(cls=cls, judgment=j, displacement_um=d, anchored=anchored, flag=flag)


def sentinel_caught(o: dict) -> bool:
    return o["cls"] != "pass"


def collect(root: Path):
    per_code: dict[str, list[dict]] = {}
    strata: dict[str, list[dict]] = {}
    repeats: list[dict] = []
    completeness = {}
    for mode in modes_built(root):
        key = load_key(root, mode)
        subs, history = replay_history(root, mode)
        completeness[mode] = dict(items=len(key), answered=sum(i in subs for i in key))
        for item, k in key.items():
            if item not in subs:
                continue
            past = [outcome(e)["cls"] for e in history.get(item, []) if e.get("type") == "submit"]
            o = dict(outcome(subs[item]), mode=mode, role=k["role"], t=subs[item].get("t_submit"),
                     events=len(history.get(item, [])), revised=len(history.get(item, [])) > 1,
                     revised_changed=len(set(past)) > 1)
            if k["role"] == "sentinel":
                o["truth"] = k["truth"]["kind"]
            else:
                o.update(code=k["code"], sample=k["sample"], cohort=k["cohort"])
            strata.setdefault(k["role"], []).append(o)
            if k["role"] == "repeat":
                repeats.append(o)
            elif k["role"] != "sentinel":
                per_code.setdefault(k["code"], []).append(o)
    for v in per_code.values():
        # The earliest stage's answer is primary; later answers to the same overlay add nothing.
        v.sort(key=lambda o: (mode_rank(o["mode"]), str(o["t"])))
    return per_code, strata, repeats, completeness


def reliability(strata, repeats, per_code) -> dict:
    sent = strata.get("sentinel", [])
    rep_rows = []
    for o in repeats:
        first = next((p for p in per_code.get(o["code"], []) if p["mode"] == o["mode"]), None)
        if first:
            delta = None if None in (first["displacement_um"], o["displacement_um"]) \
                else abs(first["displacement_um"] - o["displacement_um"])
            rep_rows.append(dict(agree=first["cls"] == o["cls"], delta_um=delta))
    evals = [o for v in per_code.values() for o in v]
    usable = [o for o in evals if o["displacement_um"] is not None]
    out = dict(
        sentinels=dict(n=len(sent), caught=sum(sentinel_caught(o) for o in sent),
                       by_kind={k: [sum(sentinel_caught(o) for o in sent if o["truth"] == k),
                                    sum(o["truth"] == k for o in sent)] for k in ("displaced", "mismatched")}),
        repeats=dict(n=len(rep_rows), disagree=sum(not r["agree"] for r in rep_rows),
                     max_delta_um=max([r["delta_um"] for r in rep_rows if r["delta_um"] is not None], default=None)),
        unresolved_rate=(sum(o["cls"] == "unresolved" for o in evals) / len(evals)) if evals else None,
        flagged=sum(o["flag"] for o in evals),
        anchored_rate=(sum(o["anchored"] for o in usable) / len(usable)) if usable else None,
    )
    reasons = []
    for mode in sorted({o["mode"] for o in sent}):
        n_s = sum(o["mode"] == mode for o in sent)
        c_s = sum(sentinel_caught(o) for o in sent if o["mode"] == mode)
        if c_s < MIN_SENTINELS_CAUGHT * n_s / 4:
            reasons.append(f"{mode}: hidden checks caught {c_s}/{n_s}")
    if out["repeats"]["disagree"] > MAX_REPEAT_DISAGREE:
        reasons.append("repeat disagreement")
    if (out["unresolved_rate"] or 0) > MAX_UNRESOLVED_RATE:
        reasons.append("unresolved rate above 20%")
    if (out["anchored_rate"] or 0) > MAX_ANCHORED_RATE:
        reasons.append("clicks anchored on panel centres")
    out["reviewer_reliable"] = not reasons
    out["reasons"] = reasons
    return out


def random_summary(rnd: list[dict]) -> dict:
    c = {k: sum(o["cls"] == k for o in rnd) for k in ("pass", "fail", "unusable", "unresolved")}
    out = dict(n=len(rnd), **c)
    if len(rnd) == 60 and c["pass"] == 60:
        alloc = bounds.allocation(60)
        out["upper_95_nonpass_overlays"] = bounds.stratified_worst(alloc)
        out["upper_95_imperfect_reviewer"] = {str(se): bounds.stratified_worst_se(alloc, se)
                                              for se in bounds.SENSITIVITIES}
    elif rnd:
        out["note"] = ("no bound: the stratified audit is incomplete or not all-pass; report counts "
                       "and follow the escalation rules")
    return out


FOLLOWUP_EXEMPT = ("random", "repeat", "sentinel", "escalation")   # handled by reliability / R1-R3


def _num(t):
    try:
        return (0, float(t))
    except (TypeError, ValueError):
        return (1, str(t))


def order_violation(strata: dict) -> bool:
    """True if any reduced-stage answer was submitted after the census (full) began: those
    reduced answers are then not first looks."""
    full = [o["t"] for o in strata.get("census", []) + [o for o in strata.get("sentinel", [])
                                                         if o["mode"] == "full"]]
    red = [o["t"] for k in ("random", "repeat") for o in strata.get(k, [])] + \
          [o["t"] for o in strata.get("sentinel", []) if o["mode"] == "reduced"]
    return bool(full and red) and max(map(_num, red)) > min(map(_num, full))


def conflicts(per_code: dict, repeats: list[dict], strata: dict) -> dict:
    """Anything that blocks a clean verdict until adjudicated: follow-up answers that disagree
    with the primary answer, disagreeing repeats, non-clean answers in any other follow-up role
    (targeted, census, extension, ...), answers whose class changed on revision, and reduced
    answers given after the census began."""
    disagree = [c for c, v in per_code.items() if len({o["cls"] for o in v}) > 1]
    rep = [o["code"] for o in repeats if per_code.get(o["code"]) and per_code[o["code"]][0]["cls"] != o["cls"]]
    followup = [o["code"] for role, v in strata.items() if role not in FOLLOWUP_EXEMPT
                for o in v if o["cls"] != "pass"]
    changed = [o.get("code", o["mode"] + ":sentinel") for v in strata.values() for o in v if o["revised_changed"]]
    revised = sum(o["revised"] for v in strata.values() for o in v)
    late = order_violation(strata)
    codes = sorted(set(disagree) | set(rep) | set(followup) | set(changed))
    return dict(n=len(codes) + int(late), followup_disagree=len(disagree), repeat_disagree=len(rep),
                followup_not_clean=len(followup), revised_items=revised,
                revised_changed_class=len(changed), reduced_after_census=late, codes=codes)


def sample_status(s: str, codes: list[str], per_code: dict, escalate_full: set[str]) -> dict:
    # Targeted answers are analysed apart and never enter the per-sample gate count.
    gate_answers = {c: [o for o in per_code.get(c, []) if o["role"] != "targeted"] for c in codes}
    first = {c: v[0] for c, v in gate_answers.items() if v}
    cls = [o["cls"] for o in first.values()]
    n_pass, n_bad, n_unres = cls.count("pass"), sum(cls.count(k) for k in NONPASS), cls.count("unresolved")
    by_role = lambda role: [o for o in first.values() if o["role"] == role]
    rnd, esc = by_role("random"), by_role("escalation")
    # Original protocol: >= 10 of 12 within 5 um. Unresolved is never a pass.
    if n_bad >= 3:
        gate = "FAIL"
    elif len(first) == 12:
        gate = "PASS" if n_pass >= 10 else "INDETERMINATE"
    else:
        gate = "NOT_EVALUATED"
    rnd_bad = sum(o["cls"] in NONPASS for o in rnd)
    rnd_unres = sum(o["cls"] == "unresolved" for o in rnd)
    if s in escalate_full or rnd_bad or any(o["cls"] in NONPASS for o in esc):
        need = "full"
        stage = "resolved" if len(first) == 12 or gate == "FAIL" else "pending"
    elif rnd_unres:
        need = "plus2"
        stage = "resolved" if len(esc) >= 2 else "pending"
    else:
        need, stage = "none", "resolved"
    return dict(reviewed=len(first), passes=n_pass, fails=cls.count("fail"), unusable=cls.count("unusable"),
                unresolved=n_unres, random_nonpass=rnd_bad, random_unresolved=rnd_unres,
                random_fail=sum(o["cls"] == "fail" for o in rnd),
                escalation=need, escalation_stage=stage, original_gate=gate,
                expert_items=sorted(c for c, o in first.items() if o["cls"] == "unresolved"))


def score(root: Path = fr.AUDIT_ROOT, frame: list[dict] | None = None) -> dict:
    frame = fr.load_frame() if frame is None else frame
    samples = sorted({r["sample"] for r in frame})
    meta = {r["sample"]: dict(cohort=r["cohort"], donor=r["donor"], primary=r["primary"]) for r in frame}
    codes = {s: [r["code"] for r in frame if r["sample"] == s] for s in samples}
    per_code, strata, repeats, completeness = collect(root)
    rel = reliability(strata, repeats, per_code)
    rnd = strata.get("random", [])

    # Cohort rule from the random stratum (R2).
    escalate_full, cohorts_full = set(), []
    for cohort in ("original", "tma5"):
        ss = [s for s in samples if meta[s]["cohort"] == cohort]
        fail_samples = {o["sample"] for o in rnd if o["cls"] == "fail" and o["sample"] in ss}
        nonpass = sum(o["cls"] in NONPASS for o in rnd if o["sample"] in ss)
        if len(fail_samples) >= COHORT_FULL_SAMPLES or nonpass >= COHORT_FULL_ITEMS:
            cohorts_full.append(cohort)
            escalate_full |= set(ss)
    per_sample = {s: dict(meta[s], **sample_status(s, codes[s], per_code, escalate_full)) for s in samples}
    pending = [s for s, v in per_sample.items() if v["escalation_stage"] == "pending"]
    gates: dict[str, int] = {}
    for v in per_sample.values():
        gates[v["original_gate"]] = gates.get(v["original_gate"], 0) + 1
    n_expert = sum(len(v["expert_items"]) for v in per_sample.values())
    red, full = completeness.get("reduced", {}), completeness.get("full", {})
    red_done = bool(red) and red["answered"] == red["items"]
    full_done = bool(full) and full["answered"] == full["items"]
    conf = conflicts(per_code, repeats, strata)
    if not rel["reviewer_reliable"]:
        verdict = "INCONCLUSIVE: reviewer reliability checks failed; a trained second reviewer is required"
    elif full_done and not red_done:
        # Census path: the original gate applies to every sample; no reduced-audit claim exists.
        verdict = (f"FULL REVIEW COMPLETE: original gates {gates}; {n_expert} unresolved items and "
                   f"{conf['n']} conflicting overlays need expert adjudication")
    elif not red_done:
        verdict = "INCOMPLETE: reduced audit not finished"
    elif conf["n"]:
        verdict = (f"CONFLICT: {conf['n']} overlays have conflicting or non-clean follow-up answers; "
                   "expert adjudication required before any claim")
    elif pending:
        verdict = f"ESCALATE: {len(pending)} samples pending; build and review the escalation queue"
    elif any(v["escalation"] != "none" for v in per_sample.values()):
        verdict = (f"ESCALATION RESOLVED: gates {gates}; {n_expert} unresolved items need expert "
                   "adjudication; claims limited per HUMAN_AUDIT_DESIGN.md section 7")
    else:
        verdict = "REDUCED AUDIT CLEAN: limited claims only (HUMAN_AUDIT_DESIGN.md section 7)"
    return dict(
        schema="s06.audit_score.v2", completeness=completeness, verdict=verdict,
        reliability=rel, random=random_summary(rnd),
        strata={k: dict(n=len(v), classes={c: sum(o["cls"] == c for o in v)
                                           for c in ("pass", "fail", "unusable", "unresolved")})
                for k, v in strata.items()},
        escalation=dict(
            cohorts_full=cohorts_full,
            pending_full=sorted(s for s in pending if per_sample[s]["escalation"] == "full"),
            pending_plus2=sorted(s for s in pending if per_sample[s]["escalation"] == "plus2")),
        original_gate_counts=gates, expert_items=n_expert, conflicts=conf, per_sample=per_sample,
    )


def aggregate(result: dict) -> dict:
    """The shareable part: no sample, donor or item identifiers."""
    keep = ("verdict", "completeness", "reliability", "random", "strata", "original_gate_counts", "expert_items")
    return {k: result[k] for k in keep} | dict(
        conflicts={k: v for k, v in result["conflicts"].items() if k != "codes"},
        cohorts_full=result["escalation"]["cohorts_full"],
        pending_full=len(result["escalation"]["pending_full"]),
        pending_plus2=len(result["escalation"]["pending_plus2"]))


def main() -> None:
    result = score()
    (fr.PRIVATE / "score.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    print(json.dumps(aggregate(result), indent=1))


if __name__ == "__main__":
    main()

