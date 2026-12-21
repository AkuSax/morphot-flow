"""s07 H: reassess the completed s06 reduced human audit. Read-only on every s06 input.

    python -B -m phase2.s07.human.reassess

Reads: the saved reduced-audit events, the private key, the frame, and s06 per-sample fields
(geometry, machine screen, vision pilot, status). Calls the s06 scorer in memory only; never its
main(), so the s06 score.json is not rewritten.

Writes:
  phase2/s07/human/results/aggregate.json   shareable: no item, sample, donor or file identifiers
  phase2/s07/human/results/receipt.json     input hashes, code hash, environment
  phase2/s07/human/results/run_log.txt      aggregate-only log of this run
  local/phase2/s07/human/items.json         PRIVATE: per-item judgments linked to s06 fields
  local/phase2/s07/human/samples.json       PRIVATE: per-sample table
  local/phase2/s07/human/run.log            PRIVATE: detailed log

Everything after the scorer's classes is post hoc. Nothing here is a pre-registered result.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import platform
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from phase2.s06.audit import build as s06_build
from phase2.s06.audit import frame as fr
from phase2.s06.audit import score as s06_score
from phase2.s07.human import stats as S

HERE = Path(__file__).parent
RESULTS = HERE / "results"
PRIVATE = Path("local/phase2/s07/human")
L06 = Path("local/phase2/s06")
GEOM = L06 / "geometry" / "samples"
EVENTS = fr.AUDIT_ROOT / "responses" / "reduced" / "events.jsonl"
KEY = fr.PRIVATE / "key_reduced.json"
SEED = fr.PRIVATE / "seed_reduced.txt"
QUEUE = fr.AUDIT_ROOT / "queue_reduced.json"
RECEIPT06 = Path("phase2/s06/audit/results/build_receipt.json")
B1_CODES = Path("local/phase2/b1-s01/evidence_codes_private.json")
TMA5_PROV = Path("local/phase2/s05/coord_probe/provenance.json")
MACHINE = L06 / "local_screen" / "machine.json"
VISION1_KEY = L06 / "vision" / "pilot_key.json"
VISION1_RAW = Path("phase2/s06/machine_judgments/pilot")
STATUS06 = Path("phase2/s06/status.json")
CLASSES = ("pass", "fail", "unusable", "unresolved")
N_FRAME, N_PER_SAMPLE = 360, 12
TILE_UM = 100.0
DENSITY_R_UM = (25.0, 50.0)
INPUTS = [EVENTS, KEY, SEED, QUEUE, RECEIPT06, fr.ORIGINAL_KEY, fr.TMA5_KEY, B1_CODES, TMA5_PROV,
          MACHINE, VISION1_KEY, STATUS06, Path("phase2/s06/audit/score.py"),
          Path("phase2/s06/audit/build.py"), Path("phase2/s06/audit/frame.py")]


def sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def rjson(p: Path):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def dx_group(dx: str) -> str:
    return dx if dx in ("IPF", "Control") else "other ILD"


# ----------------------------------------------------------------------------- selection integrity
def reproduce_draw(frame: list[dict], seed: int) -> list[str]:
    """Replay the s06 build RNG up to select_reduced and return the chosen overlay codes."""
    rng = np.random.default_rng(seed)
    pool = s06_build.sentinel_pool(fr.AUDIT_ROOT)
    for kind in ("displaced", "mismatched"):
        rng.permutation(sum(s["truth"]["kind"] == kind for s in pool))
    return [r["code"] for r in s06_build.select_reduced(frame, rng)]


def selection_checks(frame, key, events_items) -> dict:
    seed = int(SEED.read_text(encoding="utf-8").strip())
    drawn = reproduce_draw(frame, seed)
    rnd = [v["code"] for v in key.values() if v["role"] == "random"]
    per_sample = Counter(v["sample"] for v in key.values() if v["role"] == "random")
    queue = rjson(QUEUE)
    q_items = [q["item"] for q in (queue["items"] if isinstance(queue, dict) else queue)]
    receipt = rjson(RECEIPT06)
    q_hash_ok = sha(QUEUE) in json.dumps(receipt)
    return dict(
        seed_hash_matches_receipt=hashlib.sha256(str(seed).encode()).hexdigest() in json.dumps(receipt),
        draw_reproduced=sorted(drawn) == sorted(rnd),
        two_per_sample=set(per_sample.values()) == {2} and len(per_sample) == 30,
        queue_hash_in_receipt=q_hash_ok,
        queue_items_equal_key=sorted(q_items) == sorted(key),
        answered_items_equal_key=sorted(events_items) == sorted(key))


# ----------------------------------------------------------------------------- s06 field linkage
def geometry_code(sample: str, b1: dict, tma5: dict) -> str:
    return b1.get(sample) or tma5[sample]["code"]


def load_geometry(code: str) -> dict:
    meta = rjson(GEOM / f"{code}.json")
    from phase2.s06.geometry.core import confident
    with np.load(GEOM / f"{code}.tiles.npz") as raw:
        keep = confident({"contrast": raw["vote_contrast"]})
        assert int(keep.sum()) == meta["P2"]["confident_tiles"]
        tiles = {k: raw[k][keep] for k in raw.files if k.startswith("vote_")}
    pairs = np.load(GEOM / f"{code}.pairs.npz")
    vt = np.stack([(tiles["vote_tx"] + 0.5) * TILE_UM, (tiles["vote_ty"] + 0.5) * TILE_UM], 1)
    vmag = tiles["vote_mag"].astype(float)
    return dict(
        status=meta["flags"]["status"], reasons=meta["flags"]["reasons"],
        p2_median=meta["P2"]["magnitude"]["median"], p2_frac_le5=meta["P2"]["magnitude"]["frac_le_5"],
        p3_median=meta["P3"]["magnitude"]["median"],
        frac_tiles_gt5=float((vmag > 5).mean()) if len(vmag) else None,
        tile_centres=vt, tile_ix=np.stack([tiles["vote_tx"], tiles["vote_ty"]], 1),
        tile_d=np.stack([tiles["vote_dx"], tiles["vote_dy"]], 1).astype(float), tile_mag=vmag,
        tile_n=tiles["vote_n"].astype(float), tile_n_median=float(np.median(tiles["vote_n"])) if len(vmag) else None,
        pair_xe=pairs["xe"].astype(float), pair_d=pairs["d"].astype(float))


def local_fields(g: dict, centre_abs: np.ndarray) -> dict:
    """Field values nearest to one landmark: own 100 µm vote tile if confident, else nearest tile."""
    out: dict = {}
    own = np.floor(centre_abs / TILE_UM).astype(int)
    hit = np.where((g["tile_ix"] == own).all(1))[0]
    dist = np.hypot(*(g["tile_centres"] - centre_abs).T) if len(g["tile_mag"]) else np.array([])
    if len(hit):
        i, out["field_source"] = int(hit[0]), "own_tile"
    elif len(dist):
        i, out["field_source"] = int(np.argmin(dist)), "nearest_tile"
    else:
        i, out["field_source"] = None, "none"
    if i is not None:
        out.update(field_tile_dist_um=float(dist[i]), field_d_um=g["tile_d"][i].tolist(),
                   field_mag_um=float(g["tile_mag"][i]), field_tile_pairs=float(g["tile_n"][i]))
    pd = np.hypot(*(g["pair_xe"] - centre_abs).T)
    for r in DENSITY_R_UM:
        out[f"pairs_within_{int(r)}um"] = int((pd <= r).sum())
    near = pd <= DENSITY_R_UM[1]
    out["pair_absd_median_50um"] = float(np.median(np.hypot(*g["pair_d"][near].T))) if near.any() else None
    return out


def vision1_links() -> dict[str, list[dict]]:
    key = rjson(VISION1_KEY)
    by_item = {r["item"]: r for r in key["items"]}
    verdict: dict[tuple[str, str], str] = {}
    for reviewer, rows in key["renders"].items():
        raw = {r["file"]: r for r in map(json.loads, (VISION1_RAW / reviewer / "raw.jsonl")
                                         .read_text(encoding="utf-8").splitlines())}
        for row in rows:
            verdict[(row["item"], reviewer)] = raw[row["file"]]["correspondence"]
    out: dict[str, list[dict]] = defaultdict(list)
    for item, r in by_item.items():
        out[r["he_src"]].append(dict(condition=r["condition"], expected=r["expected"],
                                     verdicts={rv: verdict.get((item, rv)) for rv in key["renders"]}))
    return out


def link_items(frame, key, collect_rows) -> list[dict]:
    b1 = rjson(B1_CODES)
    tma5 = {e["accession"]: e for e in rjson(TMA5_PROV)["entries"]}
    machine = rjson(MACHINE)
    status06 = rjson(STATUS06)
    vis = vision1_links()
    fby = {r["code"]: r for r in frame}
    geo_cache: dict[str, dict] = {}
    rows = []
    for item, o in collect_rows.items():
        k = key[item]
        row = dict(item=item, role=k["role"], cls=o["cls"], judgment=o["judgment"], flag=o["flag"],
                   flag_reason=o.get("flag_reason"), displacement_um=o["displacement_um"],
                   he_um=o.get("he_um"), tx_um=o.get("tx_um"), active_seconds=o.get("active_seconds"),
                   position=o["position"], t_submit=o.get("t"), revised=o["revised"],
                   revised_changed=o["revised_changed"])
        if k["role"] == "sentinel":
            row.update(truth=k["truth"]["kind"], truth_shift_um=k["truth"].get("shift_um"))
            rows.append(row)
            continue
        f = fby[k["code"]]
        gcode = geometry_code(f["sample"], b1, tma5)
        origin = np.array(tma5[f["sample"]]["origin_um"], float) if f["cohort"] == "tma5" else np.zeros(2)
        centre_abs = np.array(f["centre_um"], float) + origin
        if gcode not in geo_cache:
            geo_cache[gcode] = load_geometry(gcode)
        g = geo_cache[gcode]
        png_sha = sha(Path(f["png"]))
        m = next((x for x in machine.get(gcode, []) if x["sha256"] == png_sha), None)
        row.update(code=k["code"], sample=f["sample"], geometry_code=gcode, donor=f["donor"],
                   cohort=f["cohort"], array=f["array"], diagnosis=f["diagnosis"],
                   dx_group=dx_group(f["diagnosis"]), primary=f["primary"],
                   landmark_row=f["landmark_row"], centre_abs_um=centre_abs.tolist(),
                   sample_geometry_status=g["status"], sample_geometry_reasons=g["reasons"],
                   sample_p2_median_um=g["p2_median"], sample_p3_median_um=g["p3_median"],
                   sample_frac_tiles_gt5=g["frac_tiles_gt5"], sample_tile_pairs_median=g["tile_n_median"],
                   s06_status=status06.get(gcode),
                   machine=None if m is None else dict(distance_um=m["distance"], quality=m["quality"],
                                                       abstain=m["quality"] < 0.2,
                                                       d_um=[m["dx"], m["dy"]]),
                   vision_v1=vis.get(k["code"], []), **local_fields(g, centre_abs))
        if row["he_um"] and row["tx_um"] and row.get("field_d_um"):
            h = np.subtract(row["he_um"], row["tx_um"])
            fd = np.array(row["field_d_um"])
            row["human_d_um"] = h.tolist()
            row["human_minus_field_um"] = float(np.hypot(*(h - fd)))
            nh, nf = np.hypot(*h), np.hypot(*fd)
            row["cos_human_field"] = float(h @ fd / (nh * nf)) if nh > 0 and nf > 0 else None
        rows.append(row)
    return rows, geo_cache


def collect_items() -> tuple[dict, dict]:
    """Per-item live answer + scorer class, in queue answer order. Reuses s06 scorer logic."""
    subs, hist = s06_score.replay_history(fr.AUDIT_ROOT, "reduced")
    order = sorted(subs, key=lambda i: subs[i]["t_submit"])
    out = {}
    for pos, item in enumerate(order):
        e = subs[item]
        o = s06_score.outcome(e)
        past = [s06_score.outcome(x)["cls"] for x in hist.get(item, []) if x.get("type") == "submit"]
        out[item] = dict(o, flag_reason=e.get("flag_reason"), he_um=e.get("he_um"), tx_um=e.get("tx_um"),
                         active_seconds=e.get("active_seconds"), t=e.get("t_submit"), position=pos,
                         revised=len(hist.get(item, [])) > 1, revised_changed=len(set(past)) > 1)
    return out, subs


# ----------------------------------------------------------------------------- aggregates
def counts(rows) -> dict:
    c = Counter(r["cls"] for r in rows)
    return {k: c.get(k, 0) for k in CLASSES} | {"n": len(rows)}


def rate_block(rnd: list[dict], positive: set[str], unknown: set[str] = frozenset()) -> dict:
    n = len(rnd)
    x = sum(r["cls"] in positive for r in rnd)
    by_sample: dict[str, list[float]] = defaultdict(list)
    for r in rnd:
        by_sample[r["sample"]].append(float(r["cls"] in positive))
    y = np.array([float(r["cls"] in positive) for r in rnd])
    out = dict(x=x, n=n, rate=x / n, wilson=S.wilson(x, n), clopper_pearson=S.clopper_pearson(x, n),
               stratified_design=S.stratified_mean(list(by_sample.values()), N_PER_SAMPLE),
               donor_bootstrap=S.cluster_bootstrap(y, np.array([r["donor"] for r in rnd])),
               sample_bootstrap=S.cluster_bootstrap(y, np.array([r["sample"] for r in rnd]), seed=1),
               frame_total_srs_exact=S.hypergeom_total(x, n, N_FRAME))
    if unknown:
        out["with_unknowns"] = S.unknown_bounds(x, sum(r["cls"] in unknown for r in rnd), n)
    return out


def crosstab(rows, keyf) -> dict:
    t: dict[str, Counter] = defaultdict(Counter)
    for r in rows:
        t[str(keyf(r))][r["cls"]] += 1
    return {k: {c: v.get(c, 0) for c in CLASSES} | {"n": sum(v.values())} for k, v in sorted(t.items())}


def bin_mag(v) -> str:
    if v is None:
        return "no field"
    return "<=2um" if v <= 2 else ("2-5um" if v <= 5 else ">5um")


def tercile_bins(values) -> tuple[float, float]:
    v = np.array([x for x in values if x is not None], float)
    return tuple(np.percentile(v, [100 / 3, 200 / 3]).tolist())


def q(v, cuts):
    return "low" if v <= cuts[0] else ("mid" if v <= cuts[1] else "high")


def summary(vals) -> dict | None:
    v = np.array([x for x in vals if x is not None and not (isinstance(x, float) and math.isnan(x))], float)
    if not len(v):
        return None
    return dict(n=len(v), min=float(v.min()), median=float(np.median(v)), max=float(v.max()))


def field_gt5_block(rnd: list[dict]) -> dict:
    """Post hoc concordance of the human class with the nearest s06 P2 field magnitude (> 5 um)."""
    hi = lambda r: (r.get("field_mag_um") or 0.0) > 5
    n = lambda cls, h: sum(r["cls"] in cls and hi(r) == h for r in rnd)
    tp, fp, fn, tn = n({"fail"}, True), n({"pass"}, True), n({"fail"}, False), n({"pass"}, False)
    u_hi, u_lo = n({"unusable"}, True), n({"unusable"}, False)
    agree = [r for r in rnd if r["cls"] == "pass" and hi(r)]
    return dict(
        fail_pass_table=dict(fail_field_gt5=tp, pass_field_gt5=fp, fail_field_le5=fn, pass_field_le5=tn),
        fisher_fail_vs_pass=S.fisher_2x2(tp, fp, fn, tn),
        human_fail_with_field_gt5=dict(x=tp, n=tp + fn, cp=S.clopper_pearson(tp, tp + fn)),
        human_pass_given_field_le5=dict(x=tn, n=tn + fn, cp=S.clopper_pearson(tn, tn + fn)),
        unusable_table=dict(unusable_field_gt5=u_hi, unusable_field_le5=u_lo,
                            n_field_gt5=sum(hi(r) for r in rnd), n_field_le5=sum(not hi(r) for r in rnd)),
        fisher_unusable_vs_rest=S.fisher_2x2(u_hi, sum(hi(r) for r in rnd) - u_hi,
                                             u_lo, sum(not hi(r) for r in rnd) - u_lo),
        fisher_nonpass_vs_pass=S.fisher_2x2(tp + u_hi, fp, fn + u_lo, tn),
        pass_with_field_gt5_human_minus_field_um=summary([r.get("human_minus_field_um") for r in agree]),
        pass_with_field_gt5_human_um=summary([r["displacement_um"] for r in agree]),
        caveat="field computed by s06 before the review; field magnitudes are not validated TRE (no P2 null)")


def aggregate(items, geo, sel, s06_agg) -> dict:
    rnd = [r for r in items if r["role"] == "random"]
    rep = [r for r in items if r["role"] == "repeat"]
    sen = [r for r in items if r["role"] == "sentinel"]
    meas = [r for r in rnd if r["displacement_um"] is not None]
    fails = [r for r in rnd if r["cls"] == "fail"]

    # Uncertainty.
    unc = dict(
        fail=rate_block(rnd, {"fail"}, {"unresolved"}),
        nonpass=rate_block(rnd, {"fail", "unusable"}, {"unresolved"}),
        unusable=rate_block(rnd, {"unusable"}, {"unresolved"}),
        unresolved=rate_block(rnd, {"unresolved"}),
        pass_=rate_block(rnd, {"pass"}, {"unresolved"}),
        fail_among_measured=dict(x=len(fails), n=len(meas),
                                 clopper_pearson=S.clopper_pearson(len(fails), len(meas)),
                                 wilson=S.wilson(len(fails), len(meas))))
    per_sample = defaultdict(list)
    for r in rnd:
        per_sample[r["sample"]].append(r["cls"])
    donors = defaultdict(set)
    for r in rnd:
        donors[r["donor"]].add(r["sample"])
    clustering = dict(
        samples_with_fail=sum("fail" in v for v in per_sample.values()),
        samples_with_nonpass=sum(any(c in ("fail", "unusable") for c in v) for v in per_sample.values()),
        samples_two_fail=sum(v.count("fail") == 2 for v in per_sample.values()),
        samples_two_nonpass=sum(sum(c in ("fail", "unusable") for c in v) == 2 for v in per_sample.values()),
        samples_all_pass=sum(v.count("pass") == 2 for v in per_sample.values()),
        samples_no_measurement=sum(all(c in ("unusable", "unresolved") for c in v) for v in per_sample.values()),
        donors_with_fail=len({r["donor"] for r in fails}), donors=len(donors))

    # Selection (where landmarks sit vs the tissue the field covers).
    dens_all_tiles = [float(np.median(g["tile_n"])) for g in geo.values() if len(g["tile_n"])]
    selection = dict(
        integrity=sel,
        rule=("isolated transcript nuclei (>=20 nuclear transcripts, nearest other centroid >=15 um, "
              ">=20 um inside the extent), ordered by cell id, 12 evenly spaced per sample; "
              "the audit draws 2 of these 12 at random"),
        field_source=Counter(r["field_source"] for r in rnd),
        landmark_tile_pairs=summary([r.get("field_tile_pairs") for r in rnd if r["field_source"] == "own_tile"]),
        sample_median_tile_pairs=summary(dens_all_tiles),
        pairs_within_50um=summary([r["pairs_within_50um"] for r in rnd]),
        field_tile_dist_um=summary([r.get("field_tile_dist_um") for r in rnd]))

    # Centring.
    he_c = [math.dist(r["he_um"], (15, 15)) for r in meas]
    tx_c = [math.dist(r["tx_um"], (15, 15)) for r in meas]
    centring = dict(
        n_measured=len(meas), anchored_rate=s06_agg["reliability"]["anchored_rate"],
        tx_click_from_centre_um=summary(tx_c), he_click_from_centre_um=summary(he_c),
        tx_within_2um=sum(d <= 2 for d in tx_c), he_within_2um=sum(d <= 2 for d in he_c),
        fail_he_from_centre_um=summary([math.dist(r["he_um"], (15, 15)) for r in fails]),
        fail_tx_from_centre_um=summary([math.dist(r["tx_um"], (15, 15)) for r in fails]),
        displacement_measured_um=summary([r["displacement_um"] for r in meas]),
        displacement_fail_um=summary([r["displacement_um"] for r in fails]),
        displacement_pass_um=summary([r["displacement_um"] for r in meas if r["cls"] == "pass"]))

    # Reliability controls.
    rep_by_code = {r["code"]: r for r in rnd}
    rep_pairs = Counter(f"{rep_by_code[r['code']]['cls']}->{r['cls']}" for r in rep)
    secs = [r["active_seconds"] for r in rnd + rep + sen if r["active_seconds"] is not None]
    order = sorted(rnd, key=lambda r: r["position"])
    thirds = [order[i * 20:(i + 1) * 20] for i in range(3)]
    ts = sorted(datetime.fromisoformat(r["t_submit"]) for r in items)
    gaps = [(b - a).total_seconds() for a, b in zip(ts, ts[1:])]
    reliability = dict(
        s06_reliability=s06_agg["reliability"], s06_conflicts=s06_agg["conflicts"],
        sentinel_classes=crosstab(sen, lambda r: r["truth"]),
        sentinel_caught_by_measurement=sum(r["cls"] == "fail" for r in sen),
        repeat_transitions=dict(rep_pairs),
        active_seconds=summary(secs),
        active_seconds_by_third=[summary([r["active_seconds"] for r in t]) for t in thirds],
        classes_by_third=[counts(t) for t in thirds],
        session_span_hours=(ts[-1] - ts[0]).total_seconds() / 3600,
        breaks_over_30min=sum(g > 1800 for g in gaps),
        flag_reasons=dict(Counter(r["flag_reason"] for r in items if r["flag"])),
        revised_items=sum(r["revised"] for r in items))

    # Measurability.
    measurability = dict(
        measured=len(meas), n=len(rnd), clopper_pearson=S.clopper_pearson(len(meas), len(rnd)),
        by_cohort=crosstab(rnd, lambda r: r["cohort"]),
        measured_by_density_tercile=None)
    cuts = tercile_bins([r["pairs_within_50um"] for r in rnd])
    measurability["density_tercile_cuts_pairs_50um"] = cuts
    measurability["measured_by_density_tercile"] = {
        b: dict(measured=sum(r["displacement_um"] is not None for r in rnd if q(r["pairs_within_50um"], cuts) == b),
                n=sum(q(r["pairs_within_50um"], cuts) == b for r in rnd)) for b in ("low", "mid", "high")}

    # Post hoc links (random stratum only).
    pred = [min(1.0, max(0.0, geo[r["geometry_code"]]["frac_tiles_gt5"] or 0.0)) for r in rnd]
    exp_fail = float(sum(pred))
    links = dict(
        note="post hoc, exploratory; random stratum only; small cells; no multiplicity control",
        by_cohort=crosstab(rnd, lambda r: r["cohort"]),
        by_array=crosstab(rnd, lambda r: r["array"]),
        by_disease=crosstab(rnd, lambda r: r["dx_group"]),
        by_primary=crosstab(rnd, lambda r: "primary" if r["primary"] else "non-primary"),
        by_sample_geometry_flag=crosstab(rnd, lambda r: r["sample_geometry_status"]),
        by_local_field_mag=crosstab(rnd, lambda r: bin_mag(r.get("field_mag_um"))),
        by_field_source=crosstab(rnd, lambda r: r["field_source"]),
        by_density_tercile=crosstab(rnd, lambda r: q(r["pairs_within_50um"], cuts)),
        by_machine_screen=crosstab(rnd, lambda r: "missing" if r["machine"] is None else (
            "abstain" if r["machine"]["abstain"] else ("<=5um" if r["machine"]["distance_um"] <= 5 else ">5um"))),
        vision_v1_overlap=dict(items=sum(bool(r["vision_v1"]) for r in rnd),
                               by_class=crosstab([r for r in rnd if r["vision_v1"]], lambda r: "linked"),
                               conditions=dict(Counter(v["condition"] for r in rnd for v in r["vision_v1"]))),
        fail_vs_pass=dict(
            local_field_mag_um=dict(fail=summary([r.get("field_mag_um") for r in fails]),
                                    passed=summary([r.get("field_mag_um") for r in rnd if r["cls"] == "pass"]),
                                    mannwhitney_p=S.mannwhitney([r.get("field_mag_um") for r in fails],
                                                                [r.get("field_mag_um") for r in rnd if r["cls"] == "pass"])),
            sample_p2_median_um=dict(fail=summary([r["sample_p2_median_um"] for r in fails]),
                                     passed=summary([r["sample_p2_median_um"] for r in rnd if r["cls"] == "pass"])),
            pairs_within_50um=dict(fail=summary([r["pairs_within_50um"] for r in fails]),
                                   passed=summary([r["pairs_within_50um"] for r in rnd if r["cls"] == "pass"])),
            fisher_fail_vs_geometry_flag=S.fisher_2x2(
                sum(r["cls"] == "fail" and r["sample_geometry_status"] == "fail" for r in meas),
                sum(r["cls"] == "pass" and r["sample_geometry_status"] == "fail" for r in meas),
                sum(r["cls"] == "fail" and r["sample_geometry_status"] != "fail" for r in meas),
                sum(r["cls"] == "pass" and r["sample_geometry_status"] != "fail" for r in meas))),
        fail_human_vs_field=dict(
            human_minus_field_um=summary([r.get("human_minus_field_um") for r in fails]),
            cos=summary([r.get("cos_human_field") for r in fails]),
            measured_pass_human_minus_field_um=summary([r.get("human_minus_field_um") for r in meas if r["cls"] == "pass"])),
        local_field_gt5=field_gt5_block(rnd),
        own_only={group: {cls: sum(r["cls"] == cls for r in rnd if
                      ("unknown" if r["field_source"] != "own_tile" else
                       "above" if r["field_mag_um"] > 5 else "within") == group)
                      for cls in CLASSES} for group in ("above", "within", "unknown")},
        unresolved_with_clicks=dict(
            n=sum(r["cls"] == "unresolved" and r["displacement_um"] is not None for r in rnd),
            displacement_um=summary([r["displacement_um"] for r in rnd if r["cls"] == "unresolved"]),
            gt5=sum(r["cls"] == "unresolved" and (r["displacement_um"] or 0) > 5 for r in rnd),
            local_field_gt5=sum(r["cls"] == "unresolved" and (r.get("field_mag_um") or 0) > 5 for r in rnd)),
        donor_samples_with_fail=dict(Counter(
            len({x["sample"] for x in fails if x["donor"] == d}) for d in {x["donor"] for x in fails})),
        g2_prediction=dict(
            method="per-sample fraction of confident P2 tiles >5 um as P(landmark >5 um), summed over the 60 draws",
            expected_gt5=exp_fail, observed_fail=len(fails), observed_fail_plus_unusable=sum(
                r["cls"] in ("fail", "unusable") for r in rnd),
            observed_upper_with_unresolved=sum(r["cls"] != "pass" for r in rnd),
            p_at_most_observed_fail=1 - S.poisson_binomial_tail(pred, len(fails) + 1),
            caveat="P2 has no null (s06 G3); landmark selection is not uniform over tiles (s06 G1)"))
    return dict(schema="s07.human_reassessment.v1", s06_verdict=s06_agg["verdict"],
                completeness=s06_agg["completeness"], classes=dict(random=counts(rnd), repeat=counts(rep),
                                                                    sentinel=counts(sen)),
                uncertainty=unc, clustering=clustering, selection=selection, centring=centring,
                reliability=reliability, measurability=measurability, links=links,
                s06_escalation=dict(cohorts_full=s06_agg["cohorts_full"], pending_full=s06_agg["pending_full"],
                                    pending_plus2=s06_agg["pending_plus2"],
                                    original_gate_counts=s06_agg["original_gate_counts"],
                                    expert_items=s06_agg["expert_items"]))


# ----------------------------------------------------------------------------- privacy + main
def identifiers(items, frame) -> set[str]:
    ids = set()
    for r in frame:
        ids |= {r["code"], r["sample"], r["donor"]}
    for r in items:
        ids |= {r["item"], r.get("geometry_code") or ""}
    return {i for i in ids if i}


def leaks(text: str, ids: set[str]) -> list[str]:
    import re
    found = [i for i in ids if len(i) >= 4 and i in text]
    found += re.findall(r"GSM\d{7}", text)
    return sorted(set(found))


def default(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, tuple):
        return list(o)
    raise TypeError(type(o))


def main() -> None:
    t0 = datetime.now(timezone.utc)
    frame = fr.load_frame()
    key = s06_score.load_key(fr.AUDIT_ROOT, "reduced")
    s06_agg = s06_score.aggregate(s06_score.score())        # in memory; s06 score.json untouched
    answers, subs = collect_items()
    sel = selection_checks(frame, key, list(subs))
    items, geo = link_items(frame, key, answers)
    agg = aggregate(items, geo, sel, s06_agg)
    # Cross-check: our classes equal the s06 scorer strata.
    for role in ("random", "repeat", "sentinel"):
        mine = agg["classes"][role]
        theirs = s06_agg["strata"][role]
        assert mine["n"] == theirs["n"] and all(mine[c] == theirs["classes"][c] for c in CLASSES), role
    text = json.dumps(agg, indent=1, default=default, sort_keys=True)
    bad = leaks(text, identifiers(items, frame))
    if bad:
        raise SystemExit(f"aggregate would leak identifiers: {len(bad)}")
    RESULTS.mkdir(parents=True, exist_ok=True)
    PRIVATE.mkdir(parents=True, exist_ok=True)
    (RESULTS / "aggregate.json").write_text(text + "\n", encoding="utf-8")
    samples = defaultdict(list)
    for r in items:
        if r["role"] == "random":
            samples[r["sample"]].append({k: r[k] for k in ("item", "code", "cls", "displacement_um",
                                                           "field_mag_um", "pairs_within_50um")
                                         if k in r})
    (PRIVATE / "items.json").write_text(json.dumps(items, indent=1, default=default), encoding="utf-8")
    sample_rows = {s: dict(geometry_code=v[0] and next(r["geometry_code"] for r in items if r.get("sample") == s),
                           items=v, **{k: next(r[k] for r in items if r.get("sample") == s)
                                       for k in ("donor", "cohort", "array", "diagnosis",
                                                 "sample_geometry_status", "sample_p2_median_um",
                                                 "sample_frac_tiles_gt5")})
                   for s, v in sorted(samples.items())}
    (PRIVATE / "samples.json").write_text(json.dumps(sample_rows, indent=1, default=default), encoding="utf-8")
    receipt = dict(schema="s07.human_receipt.v1", run_utc=t0.isoformat(),
                   inputs={p.as_posix(): sha(p) for p in INPUTS},
                   code={p.name: sha(p) for p in sorted(HERE.glob("*.py"))},
                   outputs={"results/aggregate.json": sha(RESULTS / "aggregate.json")},
                   private_outputs_sha256={n: sha(PRIVATE / n) for n in ("items.json", "samples.json")},
                   python=sys.version.split()[0], numpy=np.__version__, platform=platform.platform(),
                   s06_score_json_untouched_by_design=True, bootstrap_reps=4000, bootstrap_seeds=[0, 1])
    (RESULTS / "receipt.json").write_text(json.dumps(receipt, indent=1) + "\n", encoding="utf-8")
    u = agg["uncertainty"]
    log = [f"s07 human reassessment run {t0.isoformat()}",
           f"s06 verdict: {agg['s06_verdict']}",
           f"selection integrity: {sel}",
           f"random classes: {agg['classes']['random']}",
           f"fail {u['fail']['x']}/60 CP {u['fail']['clopper_pearson']} with unresolved {u['fail']['with_unknowns']}",
           f"nonpass {u['nonpass']['x']}/60 CP {u['nonpass']['clopper_pearson']} with unresolved {u['nonpass']['with_unknowns']}",
           f"G2 expected >5um {agg['links']['g2_prediction']['expected_gt5']:.1f} vs observed fail {len([r for r in items if r['role']=='random' and r['cls']=='fail'])}",
           f"aggregate sha256 {receipt['outputs']['results/aggregate.json']}",
           f"identifier leak check: 0 of {len(identifiers(items, frame))} identifiers found"]
    (RESULTS / "run_log.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    (PRIVATE / "run.log").write_text("\n".join(log) + "\n" + json.dumps(sample_rows, default=default) + "\n",
                                     encoding="utf-8")
    print("\n".join(log))


if __name__ == "__main__":
    main()
