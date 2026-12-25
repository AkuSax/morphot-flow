"""Offline Phase 4 replay, HEST calibration, refit and blinded inference.

Call replay_phase3_and_bind(source, release), load_hest(replay, cache),
calibrate_winners_oof(replay, data, device), then refit_hest_and_predict.
The release must already contain the locked panels, image grids and external
model inventory. External adapters supply verified log1p predictions only.
No network client, RNA staging reader or release signing code is used here.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import importlib.util
import io
import sys
import zipfile
from dataclasses import dataclass
from pathlib import Path
from types import FunctionType, SimpleNamespace

import numpy as np
import torch
from torch.nn import functional as F

import phase4_eval as ev
import phase4_extract_images as images

HERE = Path(__file__).resolve().parent
P3 = HERE / "phase3_shootout"
if not P3.is_dir():
    P3 = HERE.parent / "phase3_shootout"
DESIGN = ev.PROTOCOL
LOCK = DESIGN["phase3"]
SEEDS = LOCK["seeds"]
RULES = tuple(DESIGN["selection_keys"])


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def path(root, name):
    """Guard both the relative member and the complete local path before I/O."""
    p = Path(root) / ev._check_path(name)
    images.assert_unsealed(p)
    ev._check_path("/".join(p.absolute().parts[1:]))
    images.guard(p, staged=False)
    return p


def read(root, name):
    return ev._object(images.read_bytes(path(root, name)), name)


def _phase3():
    # Phase 3 uses top-level imports. Never write bytecode into its checkout.
    previous = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    names = ("run", "models", "metrics", "learning_curves", "manifest")
    saved = {name: sys.modules.pop(name) for name in names if name in sys.modules}
    sys.path.insert(0, str(P3))
    try:
        for name, sha in DESIGN["phase3_static_sha256"].items():
            require(images.sha256(path(P3, name)) == sha, f"Phase 3 drift: {name}")
        import run
        for module in (run, run.net, run.lock, run.m, run.lc):
            require(Path(module.__file__).resolve().parent == P3, "Wrong Phase 3 import")
        return run
    finally:
        for name in names:
            sys.modules.pop(name, None)
        sys.modules.update(saved)
        sys.path.pop(0)
        sys.dont_write_bytecode = previous


run = _phase3()
net = run.net
digest = run.lock.digest


def inventory(root, name, members, **metadata):
    obj = dict(members=[dict(path=k, sha256=v) for k, v in sorted(members.items())],
               **metadata, **images.seal_record())
    ev._members(obj, name)
    images.write_json(path(root, name), obj)
    return obj


PILOT_INPUTS = "29dc5efd1e47f7a89e761120cb66e9080916870d6b1d0a2a5709044f2df6ded2"


def separate_roots(*roots):
    paths = []
    for root in roots:
        if root is None:
            continue
        require(".." not in Path(root).parts, "Root traversal")
        images.assert_unsealed(root)
        p = images.check_plain(root, directory=True)
        require(all(p != q and p not in q.parents and q not in p.parents for q in paths),
                "Separate non-overlapping roots required")
        paths.append(p)


def writable(root):
    root = images.check_plain(root, directory=True)
    require(not any((root / n).exists() or (root / n).is_symlink() for n in ev.CONTROL),
            "Frozen release")


def opaque_digests():
    sealed = set()
    for name in ("manifests/gse335979.json", "manifests/gse268014.json"):
        raw = images.read_bytes(path(HERE, name))
        require(hashlib.sha256(raw).hexdigest() == DESIGN["source_sha256"][name], "Staging pin")
        sealed.update(x["sha256"] for x in ev._object(raw, name)["files"] if x["opaque_rna_file"])
    return sealed


def safe_members(obj, name):
    members = ev._members(obj, name)
    sealed = opaque_digests()
    require(all(sha not in sealed for sha, _ in members.values()), "Opaque inventory member")
    return members


def checked_inventory(root, name, *, expected=None):
    obj = read(root, name)
    members = safe_members(obj, name)
    require(expected is None or set(members) == expected, f"Unexpected members: {name}")
    for member, (sha, _) in members.items():
        require(images.sha256(path(root, member)) == sha, f"Digest mismatch: {member}")
    return obj


@dataclass
class Replay:
    root: Path
    cfg: dict
    inputs: dict
    winners: dict
    outer: dict
    oof: dict | None = None
    bank_sha256: str | None = None
    source: Path | None = None
    cache: Path | None = None
    synthetic: bool = False
    v2: bool = False
    selection_sha256: str | None = None


def _bank_hash(data):
    """Bind the decoded bank to its order, shapes, dtypes and values."""
    h = hashlib.sha256()
    for section in data:
        for a in section:
            h.update(repr((a.shape, a.dtype.str)).encode())
            h.update(np.ascontiguousarray(a))
    return h.hexdigest()


def _input_keys(cfg, row):
    sid = row["id"]
    prefix = cfg["cache"] + "sections/" + sid + "/"
    return {key: prefix + key for key in ("meta.json", "features.npz", "units.npz", sid + ".h5ad")}


V2_A = "ridge_centered_0.5"
V2_C = "challenge_False_positive"
V2_SLOTS = ["rule_A_winner", "rule_B_winner", "composition_comparator", "separable",
            "hematoxylin", "tissue", "molf", "stpath"]
V2_WINNERS = dict(zip(V2_SLOTS[:3], (V2_A, V2_A, V2_C)))
V2_PAIRS = dict(NCBI599="NCBI714", NCBI534="MEND47", NCBI535="MEND41", NCBI536="MEND45",
                NCBI537="MEND51", NCBI538="MEND54", NCBI539="MEND48", NCBI540="MEND49")


def load_v2_protocol(v2_protocol=None):
    if v2_protocol is None:
        return dict(comparators=list(V2_SLOTS), winners=dict(V2_WINNERS), drop_ids=list(V2_PAIRS))
    if not isinstance(v2_protocol, dict):
        file = Path(v2_protocol)
        v2_protocol = read(file.parent, file.name)
    obj = v2_protocol
    if "pins" in obj:
        ev._check_design_v2(obj)
    require(obj.get("comparators", obj.get("slots")) == V2_SLOTS, "V2 slots")
    for key, value in obj.get("winners", {}).items():
        require(key in V2_WINNERS and value in (None, V2_WINNERS[key]), "V2 winner mismatch")
    require(obj.get("composition_comparator", V2_C) == V2_C
            and sorted(obj.get("drop_ids", V2_PAIRS)) == sorted(V2_PAIRS), "V2 source or C mismatch")
    return obj


def resolve_v2_comparator(selection):
    vectors = selection["selection_only"]
    require(all(len(v) >= 3 and np.isfinite(v[:3]).all() for v in vectors.values()), "Selection vectors")
    a = vectors[selection["rule_A"]]
    eligible = [k for k, v in vectors.items() if v[1] >= a[1] + .001 and v[2] >= a[2] + .005]
    require(eligible, "No eligible composition comparator")
    return min(eligible, key=lambda k: (-vectors[k][1], k))


def _v2_selection(selection):
    require(selection["rule_A"] == selection["rule_B"] == V2_A
            and resolve_v2_comparator(selection) == V2_C, "V2 selection mismatch")


def build_v2_source_manifest(cfg, inputs, root=None, *, v2_protocol=None):
    protocol = load_v2_protocol(v2_protocol)
    rows = cfg["rows"]
    keys = {r["id"]: _input_keys(cfg, r) for r in rows}
    require(len(keys) == len(rows) == 389 and set(inputs) == {k for d in keys.values() for k in d.values()}
            and all(ev._is_digest(h) for h in inputs.values()), "V1 inventory")
    hashes = {sid: inputs[d[sid + ".h5ad"]] for sid, d in keys.items()}
    pairs = []
    for drop, keep in V2_PAIRS.items():
        require(drop in hashes and hashes[drop] == hashes.get(keep), "Duplicate pair mismatch")
        pairs.append(dict(dropped=drop, retained=keep, h5ad_sha256=hashes[drop]))
    kept = [r for r in rows if r["id"] not in V2_PAIRS]
    require(len({hashes[r["id"]] for r in kept}) == len(kept) == 381
            and len({r["component_id"] for r in kept}) == 30
            and len({(r["component_id"], r["fold"]) for r in kept}) == 30
            and {r["fold"] for r in kept} == set(range(5))
            and cfg["holdout"] == [3, 4], "Invalid V2 components or duplicate H5AD")
    subset = {k: inputs[k] for r in kept for k in keys[r["id"]].values()}
    require(len(subset) == 1524, "V2 inventory size")
    # The protocol retains the original cache allowlist in sections. Only rows define fit membership.
    corrected = dict(cfg, rows=kept, inputs=digest(subset), source_version=2)
    corrected.pop("sha256")
    corrected["sha256"] = digest(corrected)
    correction = dict(pairs=pairs, retained_ids=[r["id"] for r in kept], n_components=30,
                      original_manifest_sha256=cfg["sha256"], original_inputs_sha256=digest(inputs),
                      manifest_sha256=corrected["sha256"], inputs_sha256=corrected["inputs"])
    if "source_correction" in protocol:
        spec = protocol["source_correction"]
        require(spec["MANIFEST_V2_sha256"] == corrected["sha256"]
                and spec["inputs_v2_sha256"] == corrected["inputs"]
                and all(all(record[k] == v for k, v in pair.items())
                        for record, pair in zip(spec["pairs"], pairs, strict=True)), "Source correction mismatch")
    if root is not None:
        writable(root)
        for name, obj in (("MANIFEST_V2.json", corrected), ("inputs_v2.json", subset),
                          ("source_correction.json", correction)):
            images.write_json(path(root, name), obj)
    return corrected, subset, correction


def prepare_v2(replay, data, v2_protocol=None):
    root = replay.root
    selected = read(root, "selection.json")
    _v2_selection(selected)
    require(not replay.v2 and replay.cfg == dict(run.lock.load(), inputs=digest(replay.inputs))
            and read(root, "inputs.json") == replay.inputs and len(data) == 389
            and replay.bank_sha256 == _bank_hash(data)
            and (replay.synthetic or (replay.cfg["inputs"] == PILOT_INPUTS
                 and selected == read(replay.source, "selection.json")
                 and checked_inventory(root, "hest_oof.json") == replay.oof
                 and {V2_A, V2_C} == set(replay.oof["winners"]))), "V1 replay required")
    cfg, inputs, _ = build_v2_source_manifest(replay.cfg, replay.inputs, root, v2_protocol=v2_protocol)
    bank = [d for r, d in zip(replay.cfg["rows"], data) if r["id"] not in V2_PAIRS]
    return Replay(root, cfg, inputs, dict(V2_WINNERS), {}, bank_sha256=_bank_hash(bank),
                  source=replay.source, cache=replay.cache, synthetic=replay.synthetic,
                  v2=True, selection_sha256=digest(selected)), bank


def _verify_v2(replay):
    root = replay.root
    selected = read(root, "selection.json")
    _v2_selection(selected)
    inputs = read(root, "inputs.json")
    cfg, subset, correction = build_v2_source_manifest(run.lock.load(), inputs)
    require(replay.winners == V2_WINNERS and digest(selected) == replay.selection_sha256
            and (replay.synthetic or digest(inputs) == PILOT_INPUTS)
            and replay.cfg == cfg == read(root, "MANIFEST_V2.json")
            and replay.inputs == subset == read(root, "inputs_v2.json")
            and correction == read(root, "source_correction.json"), "V2 binding mismatch")


def v2_splits(cfg):
    # Phase 3 permutes the full component roster. Removing a singleton changes that permutation.
    for fold in range(5):
        train = [i for i, r in enumerate(cfg["rows"]) if r["fold"] not in (3, 4, fold)]
        held = [i for i, r in enumerate(cfg["rows"]) if r["fold"] == fold]
        yield fold, train, held, None


def _audit(cfg, split, arm, obj):
    fold, train, val, inner = split
    rows = cfg["rows"]
    seeds = cfg["seeds"]
    audits = obj["audit"]
    require(len(audits) == (len(inner) + 1) * len(seeds), "Audit length")
    expected = {(rows[i]["id"], s) for i in val for s in seeds}
    records = obj["records"]
    t = run.m.pick_temperature(obj["curve"], cfg["grid"])
    require(len(obj["curve"]) == len(cfg["grid"]) and len(records) == len(expected)
            and {(r["section"], r["seed"]) for r in records} == expected
            and all(r["arm"] == arm and r["fold"] == fold and r["T"] == t for r in records),
            "Checkpoint pairing or temperature")
    for j, (source, held) in enumerate([*inner, (train, val)]):
        labels = sorted({rows[i]["component_id"] for i in source})
        targets = sorted({rows[i]["component_id"] for i in held})
        batch = audits[j * len(seeds):(j + 1) * len(seeds)]
        for seed, a in zip(seeds, batch):
            ref = np.asarray(a["p_ref"], float)
            require(a["seed"] == seed and a["train"] == labels and a["held"] == targets
                    and ev._is_digest(a["prediction_sha256"])
                    and ref.shape == (len(cfg["panel"]),) and (ref > 0).all()
                    and abs(ref.sum() - 1) <= 1e-12 and a["p_ref"] == batch[0]["p_ref"]
                    and (a.get("share_penalty") == (100 if j == len(inner) else None)),
                    "Invalid checkpoint audit")
            if arm.startswith("ridge_"):
                groups = [v.tolist() for v in np.array_split(np.arange(len(labels)), min(3, len(labels)))]
                require(a["penalty"] in cfg["ridge_grid"] and a["inner"] == groups, "Ridge audit")
            else:
                penalty = 100 if arm in ("separable", "total") else None
                require(a["penalty"] == penalty and a["inner"] == [], "Penalty audit")
            if run.deterministic(cfg, arm):
                require(dict(a, seed=seeds[0]) == batch[0], "Deterministic audit mismatch")
    return batch


def replay_phase3_and_bind(source, release, *, synthetic=False, include_c=False):
    source, root = Path(source).absolute(), Path(release).absolute()
    separate_roots(source, root, HERE)
    if P3.parent != HERE:
        separate_roots(source, root, P3)
    writable(root)
    require(not any((root / name).exists() for name in ("done", "phase3_checkpoints.json")),
            "Use a fresh replay directory")
    version = run.code_hash()
    require(version == LOCK["code_sha256"], "Phase 3 code hash")
    cfg = read(source, "MANIFEST_V1.json")
    pin = cfg.pop("sha256")
    require(digest(cfg) == pin == LOCK["manifest_sha256"], "Manifest pin")
    cfg["sha256"] = pin
    run.lock.validate(cfg)
    inputs = read(source, "inputs.json")
    keys = {k for row in cfg["rows"] for k in _input_keys(cfg, row).values()}
    require(inputs.keys() == keys and all(ev._is_digest(h) for h in inputs.values()), "Inputs inventory")
    cfg["inputs"] = digest(inputs)
    require(synthetic or cfg["inputs"] == PILOT_INPUTS, "HEST pilot digest mismatch")
    splits = list(run.splits(cfg))
    names = {f"{s[0]}_{a}.json" for s in splits for a in cfg["arms"]}
    images.check_plain(source / "done", directory=True)
    require({p.name for p in (source / "done").glob("*.json")} == names, "Checkpoint set")
    members, outer = {}, {}
    count = 0

    def records():
        nonlocal count
        for split in splits:
            for arm in cfg["arms"]:
                name = f"done/{split[0]}_{arm}.json"
                raw = images.read_bytes(path(source, name))
                obj = ev._object(raw, name)
                require(obj.pop("checksum") == digest(obj) and obj["code"] == version
                        and obj["manifest"] == cfg["sha256"] and obj["inputs"] == cfg["inputs"],
                        f"Invalid checkpoint {name}")
                outer[split[0], arm] = _audit(cfg, split, arm, obj)
                members[name] = images._write_atomic(path(root, name), lambda f: f.write(raw))
                count += len(obj["records"])
                yield from obj["records"]

    selected = run.select_winners(cfg, records())
    require(digest(selected) == digest(read(source, "selection.json")), "Selection mismatch")
    components = len(selected["independent_components"])
    require((len(members), count, components) == (170, 39678, 12), "Comparison size")
    winners = {slot: selected[key] for slot, key in DESIGN["selection_keys"].items()}
    if include_c:
        _v2_selection(selected)
    for name, obj in (("selection.json", selected), ("inputs.json", inputs),
                      ("phase4_protocol.json", dict(DESIGN, winners=winners))):
        images.write_json(path(root, name), obj)
    inventory(root, "phase3_checkpoints.json", members, n_checkpoints=len(members),
              n_paired_records=count, n_independent_components=components,
              synthetic=synthetic, inputs_sha256=cfg["inputs"], advance=selected["advance"])
    if include_c:
        winners["composition_comparator"] = V2_C
    return Replay(root, cfg, inputs, winners, {k: v for k, v in outer.items() if k[1] in winners.values()},
                  source=source, synthetic=synthetic)


def load_hest(replay, cache):
    """Read local HEST blobs stored by digest inside a .npz per section.

    Each archive is named <section>.npz. Its four arrays are uint8 byte
    vectors keyed by digest. Verify every payload before Phase 3 parses it.
    """
    separate_roots(replay.root, replay.source, cache, HERE)
    if P3.parent != HERE:
        separate_roots(cache, P3)
    replay.cache = Path(cache).absolute()
    replay.bank_sha256 = None
    data = []
    cfg = replay.cfg
    require(digest(replay.inputs) == cfg["inputs"], "Changed HEST inventory")
    require(replay.synthetic or cfg["inputs"] == PILOT_INPUTS, "HEST pilot digest mismatch")
    for row in cfg["rows"]:
        keys = _input_keys(cfg, row)
        with images.open_checked(path(cache, row["id"] + ".npz")) as stream, zipfile.ZipFile(stream) as archive:
            expected = {replay.inputs[k] + ".npy" for k in keys.values()}
            require(sorted(archive.namelist()) == sorted(expected), "Invalid HEST archive members")

            def fetch(name):
                sha = replay.inputs[keys[name]]
                with archive.open(sha + ".npy") as member:
                    a = np.lib.format.read_array(member, allow_pickle=False)
                    require(not member.read(1), "Trailing HEST blob data")
                require(a.dtype == np.uint8 and a.ndim == 1 and hashlib.sha256(a).hexdigest() == sha,
                        "HEST blob mismatch")
                return a.tobytes()
            data.append(run.read_section(fetch, row, cfg))
    replay.bank_sha256 = _bank_hash(data)
    return data


def _seeds(cfg, arm):
    return [SEEDS] if run.deterministic(cfg, arm) else [[s] for s in SEEDS]


def calibrate_winners_oof(replay, data, device="cuda", *, synthetic=False):
    cfg, root = replay.cfg, replay.root
    require(not any((root / n).exists() for n in ev.CONTROL), "Frozen release")
    require(replay.synthetic is synthetic, "Replay mode mismatch")
    folder = "hest_oof_v2" if replay.v2 else "hest_oof"
    if replay.v2:
        _verify_v2(replay)
    require(synthetic or not any((root / n).exists() for n in (folder, folder + ".json")),
            "Use a fresh calibration directory")
    require(len(data) == len(cfg["rows"]), "Incomplete HEST bank")
    bank_hash = _bank_hash(data)
    require(synthetic or bank_hash == replay.bank_sha256, "Use load_hest to verify the HEST bank")
    replay.oof = None
    curves = {a: [] for a in sorted(set(replay.winners.values()))}
    members = {}
    for split in (v2_splits(cfg) if replay.v2 else run.splits(cfg)):
        fold, train, val, _ = split
        tensors = run.FoldTensors(data, train, val, device)
        view = tensors.view(cfg, train, val)
        scorer = run.m.Scorer(view.ref, cfg, device) if run.use_torch_scoring(device) else None

        def section_scores(rates, arm):
            scores = []
            for i, sl in run.slices(data, val):
                component = cfg["rows"][i]["component_id"]
                if scorer is None:
                    item = component, data[i][1], run.rates64(rates[sl].numpy(), arm), view.ref
                    scores.append(run.m._oof_section_curve(item, cfg["grid"]))
                else:
                    scores.append(scorer.curve(component, tensors.query[1][sl],
                                               run.device_rates(rates[sl], arm)))
            return scores

        for arm in curves:
            evidence = []
            for covered in _seeds(cfg, arm):
                (_, rates, penalty, inner), = run.predict(cfg, view, [arm], covered[0])
                sha = run.prediction_hash(rates.cpu().numpy(), arm)
                scores = section_scores(rates, arm)
                del rates
                if replay.v2:
                    # Independently retrain on this split. Never compare corrected hashes to V1.
                    (_, check, alpha, groups), = run.predict(cfg, view, [arm], covered[0])
                    require(run.prediction_hash(check.cpu().numpy(), arm) == sha
                            and alpha == penalty and groups == inner
                            and digest(section_scores(check, arm)) == digest(scores), "V2 replay mismatch")
                    del check
                for seed in ([] if replay.v2 else covered):
                    a = replay.outer[fold, arm][seed]
                    require(a["prediction_sha256"] == sha and a["penalty"] == penalty
                            and a["inner"] == inner and a["p_ref"] == view.p_ref,
                            f"OOF audit mismatch {fold}/{arm}/{seed}")
                curves[arm].extend(scores * len(covered))
                evidence.append(dict(seeds=covered, prediction_sha256=sha, penalty=penalty, inner=inner, scores=scores))
            name = f"{folder}/{arm}_{fold}.json"
            members[name] = images.write_json(path(root, name), dict(
                train=list(map(int, train)), held=val, p_ref=view.p_ref, fits=evidence, **images.seal_record()))
        del view, tensors, scorer
    winners = {}
    for arm, scores in curves.items():
        t, curve = run.m.select_temperature(scores, cfg["grid"])
        if replay.v2:
            require(len(scores) == 381 * len(SEEDS) and len({k for k, _ in scores}) == 30,
                    "V2 validation coverage")
        winners[arm] = dict(T=t, curve=curve, prediction_sha256_verified=True)
    replay.oof = inventory(root, folder + ".json", members, winners=winners,
                           grid=cfg["grid"], temperature_weight="equal component",
                           bank_sha256=bank_hash, synthetic=synthetic)
    return replay.oof


def verify_gpu_parity(cfg, device):
    """Compare independent Phase 3 fits on held synthetic queries after a weights-only reload."""
    fixture, data = run.synthetic()
    # Keep program indices in the synthetic panel. Retain the requested trainer settings and seeds.
    cfg = dict(cfg, programs=fixture["programs"], panel=fixture["panel"])
    _, train, val, _ = next(run.splits(fixture))
    view = run.FoldTensors(data, train, val, device).view(fixture, train, val)
    rng = np.random.default_rng(407)
    view.q = torch.as_tensor(rng.normal(size=(net.CHUNK + 1, view.x.shape[1])),
                             dtype=view.x.dtype, device=device)
    arms = sorted(a for a, role in run.lock.ROLES.items() if role == "candidate")
    require(len(arms) == 27 and cfg["arms"] == run.lock.ROLES and cfg["seeds"], "Candidate set")
    report = dict(torch=str(torch.__version__), cuda=torch.version.cuda, device=str(view.x.device),
                  gpu=torch.cuda.get_device_name(device) if view.x.is_cuda else None,
                  precision=str(view.q.dtype), matmul=torch.get_float32_matmul_precision(),
                  tf32=torch.backends.cuda.matmul.allow_tf32, cudnn_tf32=torch.backends.cudnn.allow_tf32,
                  deterministic=torch.are_deterministic_algorithms_enabled(),
                  cudnn_deterministic=torch.backends.cudnn.deterministic,
                  steps=cfg["steps"], seeds=cfg["seeds"], queries=len(view.q), predictions={})
    for arm in arms:
        hashes = report["predictions"][arm] = []
        for seed in cfg["seeds"]:
            (_, expected, alpha, inner), = run.predict(cfg, view, [arm], seed)
            state = capture_fit(cfg, view, arm, seed)
            stream = io.BytesIO()
            torch.save(state, stream)
            stream.seek(0)
            loaded = torch.load(stream, weights_only=True, map_location=device)
            require(loaded.get("alpha") == alpha and loaded.get("inner", []) == inner, "Solver drift")
            actual = predict_fit(loaded, view.q)
            torch.testing.assert_close(actual, expected, atol=0, rtol=0)
            hashes.append(run.prediction_hash(actual.cpu().numpy(), arm))
    return report


def _local(fn, **bindings):
    """Bind constructors in a private namespace. Never patch a live Phase 3 module."""
    return FunctionType(fn.__code__, dict(fn.__globals__, **bindings), fn.__name__, fn.__defaults__)


def _ridge(x, y, alpha):
    xm, ym, gram, cross = net.ridge_fit(x, y)
    gram.diagonal().add_(alpha)
    return dict(xm=xm, ym=ym, weight=torch.linalg.solve(gram, cross), alpha=alpha)


def _linear(state, query):
    rows = torch.arange(len(query), device=query.device)
    return torch.cat([(query[ix] - state["xm"]) @ state["weight"] + state["ym"]
                      for ix in rows.split(net.CHUNK)])


def capture_fit(cfg, view, arm, seed, *, live_heads=None):
    """Run the locked trainer once. Capture final modules, solver and decoder statistics."""
    x, c = view.x, view.c
    modules = []
    state = dict(arm=arm, seed=seed, d=x.shape[1], genes=c.shape[1])

    def capture(cls):
        def construct(*args, **kw):
            module = cls(*args, **kw)
            modules.append(module)
            return module
        return construct

    def ridge(x, y, query, alpha):
        state.update(_ridge(x, y, alpha))
        return _linear(state, query)

    estimators = SimpleNamespace(
        fit=_local(net.fit, Head=capture(net.Head)),
        retrieve=_local(net.retrieve, ProjectionHead=capture(net.ProjectionHead)),
        ridge_cv=_local(net.ridge_cv, ridge=ridge), posthoc=net.posthoc)
    predict = _local(run.predict, net=estimators)
    (_, expected, _, inner), = predict(cfg, view, [arm], seed)
    if arm in ("bleep", "cosine"):
        project = modules[0] if modules else F.normalize
        if modules:
            state.update(image=modules[0].state_dict(), rna=modules[1].state_dict())
        with torch.no_grad():
            bank = x.new_empty(len(x), 256 if modules else x.shape[1])
            for dst, src in zip(bank.split(net.CHUNK), x.split(net.CHUNK)):
                dst.copy_(project(src))
        state.update(bank=bank, values=c)
    else:
        if arm.startswith("ridge_"):
            _, kind, eps = arm.split("_")
            state.update(inner=inner, eps=float(eps))
        else:
            head, = modules
            if live_heads is not None:
                live_heads.append(head)
            state.update(mode=head.mode, head=head.state_dict())
            kind = "raw" if arm in run.RAW_ARMS else arm
        state.update(kind=kind, mass=c.sum(1).mean())
        if kind == "centered" or arm == "source_subtracted":
            state["offset"] = c.log1p().mean(0)
        if kind == "pearson":
            state["p"], state["phi"] = net.stats(c)
    torch.testing.assert_close(predict_fit(state, view.q), expected, atol=1e-12, rtol=0)
    return state


def _retrieve(state, query):
    bank = state["bank"]
    project = F.normalize
    if "image" in state:
        project = net.ProjectionHead(state["d"]).to(query).eval()
        project.load_state_dict(state["image"])
    result = []
    for batch in query.split(256):
        q = project(batch)
        scores = q.new_empty(len(q), 0)
        indices = scores.long()
        for start in range(0, len(bank), 32768):
            sim = q @ bank[start:start + 32768].T
            vals, idx = sim.topk(min(10, sim.shape[1]))
            scores, order = torch.cat((scores, vals), 1).topk(min(10, start + sim.shape[1]))
            indices = torch.cat((indices, idx + start), 1).gather(1, order)
        result.append(state["values"][indices].mean(1))
    return torch.cat(result).clamp_min(0.001)


@torch.no_grad()
def predict_fit(state, query):
    """Apply a weights_only torch.load state on the query device."""
    if "bank" in state:
        return _retrieve(state, query)
    if state["arm"] == "separable":
        total = _linear(state, query).clamp(max=20).expm1().clamp_min(0.001)
        return total.double() * state["p_ref"]
    kind, mass = state["kind"], state["mass"]
    if "head" in state:
        head = net.Head(state["d"], state["genes"], state["mode"]).to(query)
        head.load_state_dict(state["head"])
        z, predicted_mass = head(query)
        if kind not in ("raw", "cp"):
            return z.softmax(1).mul_(mass.clamp_min(1) if predicted_mass is None else predicted_mass)
    else:
        z = _linear(state, query)
    if kind == "centered":
        z = z + state["offset"]
    if kind == "pearson":
        mu = mass * state["p"]
        return (mu + z * (mu + state["phi"] * mu.square()).sqrt()).clamp_min(0.001)
    if kind == "clr":
        eps = state["eps"]
        return ((mass + eps * state["genes"]) * z.softmax(1) - eps).clamp_min(0.001)
    r = z.clamp(max=20).expm1_().clamp_min_(0.001)
    if state["arm"] == "source_subtracted":
        return net.posthoc(r, state["offset"])[1]
    return mass * F.normalize(r, p=1) if kind == "cp" else r


def _panel_indices(vocabulary, symbols):
    columns = {g: i for i, g in enumerate(vocabulary)}
    require(len(columns) == len(vocabulary) and len(symbols) >= 2 and len(set(symbols)) == len(symbols)
            and all(isinstance(g, str) and g for g in vocabulary)
            and set(symbols) <= columns.keys(), "Missing or ambiguous panel genes")
    return [columns[g] for g in symbols]


def convert_external_log1p(z, vocabulary, symbols):
    indices = _panel_indices(vocabulary, symbols)
    z = np.asarray(z, dtype=np.float64)
    require(z.ndim == 2 and len(z) and z.shape[1] == len(vocabulary)
            and np.isfinite(z).all(), "Invalid external log1p")
    raw = np.expm1(np.minimum(z[:, indices], 50.0))
    return np.maximum(raw, 0.001), dict(floor_fraction=float((raw < 0.001).mean()),
                                        upper_clip_fraction=float((z[:, indices] > 50).mean()),
                                        imputed_genes=0, panel_coverage=len(indices))


def scale_centers(centers):
    xy = np.asarray(centers, dtype=np.float64)
    require(xy.ndim == 2 and xy.shape[1] == 2 and len(xy) and np.isfinite(xy).all(),
            "Invalid centers")
    span = np.ptp(xy, axis=0)
    require(np.isfinite(span).all() and (span > 0).all(), "Zero or invalid coordinate span")
    return (xy - xy.min(0)) / span * 100


def _external_output(adapter, keys, **kwargs):
    """Adapters return log1p, vocabulary and unit_keys in the actual output order."""
    result = adapter(unit_keys=keys.copy(), **kwargs)
    require(np.array_equal(result["unit_keys"], keys), "External unit order")
    z = result["log1p"]
    if isinstance(z, torch.Tensor):
        z = z.detach().double().cpu().numpy()
    z = np.asarray(z, dtype=np.float64)
    vocab = list(result["vocabulary"])
    require(z.shape == (len(keys), len(vocab)) and np.isfinite(z).all(), "External output shape")
    return z, vocab


def predict_molf(adapter, cohort, keys, uni2h, symbols):
    spec = DESIGN["prediction"]["molf"]
    average = None
    for split in spec["splits"]:
        subtotal = None
        for seed in spec["draw_seeds"]:
            torch.manual_seed(seed)
            z, vocab = _external_output(adapter, keys, uni2h=uni2h, split=split, seed=seed,
                                        solver=spec["solver"], steps=spec["steps"],
                                        guidance=spec["guidance"], oncotree=spec["oncotree"][cohort])
            panel = z[:, _panel_indices(vocab, symbols)]
            subtotal = panel if subtotal is None else subtotal + panel
        subtotal /= len(spec["draw_seeds"])
        average = subtotal if average is None else average + subtotal
    return convert_external_log1p(average / len(spec["splits"]), symbols, symbols)


def predict_stpath(adapter, cohort, keys, gigapath, centers, symbols):
    tissue, assay = DESIGN["prediction"]["stpath"][cohort]
    z, vocab = _external_output(adapter, keys, gigapath=gigapath, centers_px=scale_centers(centers),
                                tissue=tissue, assay=assay, rna_context=None)
    return convert_external_log1p(z, vocab, symbols)


def _grid(root, folder, dim):
    with images.open_checked(path(root, folder + "/units.npz")) as f, np.load(f) as u:
        keys, xy = u["unit_keys"], u["centers_px"]
        controls = dict(hematoxylin=u["macenko_h_od"], tissue=u["tissue_fraction"])
    require(keys.ndim == 1 and keys.dtype.kind in "US" and len(keys)
            and np.all(keys[1:] > keys[:-1]) and all(keys), "Ascending unique unit keys required")
    require(xy.shape == (len(keys), 2) and np.isfinite(xy).all()
            and all(v.shape == keys.shape and np.isfinite(v).all() for v in controls.values()),
            "Unit alignment")
    with images.open_checked(path(root, folder + "/embeddings.npz")) as f, np.load(f) as z:
        enc = {k: z[k] for k in images.ENCODERS}
    require(all(a.shape == (len(keys), dim) and a.dtype == np.float16 and np.isfinite(a).all()
                for a in enc.values()), "Invalid embeddings")
    return keys, xy, controls, enc


def verify_restart(root, inputs, completed):
    """Use caller-pinned file digests. Never trust a replacement inventory on restart."""
    writable(root)
    require(inputs and completed and not inputs.keys() & completed.keys(), "Restart requires pinned files")
    sealed = opaque_digests()
    files = {**inputs, **completed}
    require(all(ev._is_digest(h) and h not in sealed for h in files.values()), "Invalid restart digest")
    for name, sha in files.items():
        file = path(root, name)
        require(file.is_file() and images.sha256(file) == sha, f"Missing or changed restart file: {name}")
    for name in files:
        if name in ev.FREEZE["inventories"] or name in ("hest_oof_v2.json", "hest_fits_v2.json"):
            checked_inventory(root, name)
    return True


def _authenticated_panel(root, cohort, cfg, trusted_public_key_pem):
    """Verify the signed amendment, exact roster, catalog receipts and reconstructed columns."""
    require(trusted_public_key_pem is not None, "Need trusted catalog public key")
    assay_name, panel_name = f"assay_{cohort}.json", f"panel_{cohort}.json"
    inventories = {n: read(root, n) for n in (assay_name, panel_name)}
    files = {}
    for name, obj in inventories.items():
        members = safe_members(obj, name)
        require(files.keys().isdisjoint(members), "Overlapping assay and panel members")
        files.update(members)

    def verified_json(name):
        if name in inventories:
            return inventories[name]
        require(name in files, "Unlisted assay or panel member")
        raw = images.read_bytes(path(root, name))
        require(hashlib.sha256(raw).hexdigest() == files[name][0], f"Digest mismatch: {name}")
        return ev._object(raw, name)

    if cfg.get("source_version") == 2:
        require(ev.AMENDMENT_V2 in files, "V2 catalog amendment required")
    assay, catalogs = ev.check_assay(verified_json, cohort, trusted_public_key_pem)
    require(assay["reader_sha256"] == images.sha256(path(root, "phase4_catalogs.py"))
            == images.sha256(path(HERE, "phase4_catalogs.py")), "Catalog reader drift")
    panel = ev.check_panel(verified_json, cohort, catalogs, cfg)
    coverage = verified_json(ev.panel_paths(cohort)[1])
    return panel, coverage


def _cohort(root, cohort, cfg, specs, synthetic, trusted_public_key_pem=None):
    if synthetic:
        assay = checked_inventory(root, f"assay_{cohort}.json")
        panel = checked_inventory(root, f"panel_{cohort}.json")
        require(assay.get("synthetic") is True and assay.get("cohort") == cohort
                and assay.get("sections") == sorted(specs)
                and panel.get("assay_sha256") == digest(assay)
                and assay.get("symbols") == panel["symbols"], "Synthetic assay mismatch")
        coverage = None
    else:
        panel, coverage = _authenticated_panel(root, cohort, cfg, trusted_public_key_pem)
    symbols = panel["symbols"]
    indices = _panel_indices(cfg["panel"], symbols)
    require(digest(panel["programs"]) == digest(ev.remap_programs(indices)), "Panel programs")
    units = read(root, f"units_{cohort}.json")
    require(all(units.get(k) == v for k, v in images.seal_record().items()), "Image seal")
    members = safe_members(units, cohort)
    folders = []
    for spec in specs.values():
        for k in images.grids(spec):
            folder = images.grid_path(spec, k)
            path(root, folder + "/meta.json")
            meta = images.verified_meta(root, spec, k, units["encoder_weights_sha256"], synthetic)
            require(meta is not None, "Incomplete grid")
            for file, sha in {**meta["output_sha256"],
                              "meta.json": images.sha256(path(root, folder + "/meta.json"))}.items():
                require(members[folder + "/" + file][0] == sha, "Grid digest")
            folders.append(folder)
    require({p for p in members if p.endswith("/units.npz")} ==
            {p + "/units.npz" for p in folders}, "Grid set")
    return dict(symbols=symbols, indices=indices, folders=folders, coverage=coverage,
                encoder_weights=units["encoder_weights_sha256"])


def _save_prediction(root, folder, slot, seeds, rates, t, keys, symbols, members, records, **audit):
    cohort, grid = folder.split("/")
    rates = np.ascontiguousarray(rates, dtype=np.float64)
    require(rates.shape == (len(keys), len(symbols)) and np.isfinite(rates).all()
            and (rates > 0).all() and t in LOCK["grid"], "Invalid prediction")
    name = f"preds_{cohort}/{grid}/{slot}_seed{seeds[0]}.npz"
    attrs = dict(T=float(t), prediction_sha256=ev._array_hash(rates),
                 unit_keys_sha256=digest(keys.astype(str).tolist()), panel_sha256=digest(symbols))
    members[name] = images.write_npz(path(root, name), dict(rates=rates, seeds=seeds, **attrs))
    records.append(dict(path=name, grid=folder, arm=slot, seeds=seeds, **attrs, **audit))


def _save_fit(root, name, state, members, query):
    file = path(root, name)
    members[name] = images._write_atomic(file, lambda f: torch.save(state, f))
    expected = predict_fit(state, query)
    with images.open_checked(file) as f:
        restored = torch.load(f, map_location=query.device, weights_only=True)
    torch.testing.assert_close(predict_fit(restored, query), expected, atol=1e-12, rtol=0)
    return restored


def _check_specs(root, members, revisions, runtime, encoder_weights):
    require(set(revisions) == ev.EXTERNAL_FILES
            and set(members) == {f"external_specs/{key}.json" for key in revisions}, "External spec set")
    ev._reject_synthetic(runtime, "external runtime")
    require(runtime and runtime.get("revisions") == revisions
            and runtime.get("settings") == DESIGN["prediction"]
            and runtime.get("encoder_weights_sha256") == encoder_weights
            and not runtime.get("synthetic") and all(ev._is_digest(v) for v in revisions.values())
            and all(runtime.get(k) for k in ("repositories", "adapter_sha256", "predictor_sha256", "device",
                                             "tokens", "chunk_policy", "unit_evidence", "attention_errors"))
            and digest(runtime["unit_evidence"]) == runtime.get("unit_evidence_sha256"), "Runtime binding")
    for key, sha in revisions.items():
        record = read(root, f"external_specs/{key}.json")
        require(record["key"] == key and record["sha256"] == sha and record["runtime"] == runtime
                and record.get("offline_verified") is True and record.get("size_bytes", 0) > 0
                and (not key.endswith("_vocab") or record.get("genes") == runtime["tokens"][key[:-6]]),
                "External spec mismatch")


def write_external_models(root, members, encoder_weights, revisions, checks, *, runtime=None, synthetic=False):
    """Record caller-verified local model files, vocabulary files and adapter checks."""
    writable(root)
    required = ev.EXTERNAL_FILES
    require(required == revisions.keys() and all(isinstance(revisions[k], str) and revisions[k]
                                               for k in required), "Missing external revisions")
    require(isinstance(checks, dict) and set(checks) == ev.EXTERNAL_CHECKS
            and all(v is True for v in checks.values()), "Unverified adapters")
    require(not set(members.values()).intersection(opaque_digests()), "Opaque external member")
    if not synthetic:
        _check_specs(root, members, revisions, runtime, encoder_weights)
        require(checks == runtime["checks"], "External check mismatch")
    for name, sha in members.items():
        require(images.sha256(path(root, name)) == sha, "External model digest")
    return inventory(root, "external_models.json", members, runtime=runtime, synthetic=synthetic,
                     revisions=revisions, checks=checks,
                     encoder_weights_sha256=images.check_weights(encoder_weights),
                     settings=DESIGN["prediction"])


def _check_coverage(folders, records, slots=None):
    actual = [(r["grid"], r["arm"], s) for r in records for s in r["seeds"]]
    expected = {(g, a, s) for g in folders for a in (slots or DESIGN["comparators"]) for s in SEEDS}
    require(len(actual) == len(expected) and set(actual) == expected, "Incomplete prediction coverage")


def refit_hest_and_predict(replay, data, molf, stpath, device="cuda", *, synthetic=False,
                           trusted_public_key_pem=None):
    """Fit each distinct winner once per required seed. Stream one grid at a time."""
    root, cfg = replay.root, replay.cfg
    writable(root)
    separate_roots(root, replay.source, replay.cache, HERE)
    fit_dir = "hest_fits_v2" if replay.v2 else "hest_fits"
    oof_dir = "hest_oof_v2" if replay.v2 else "hest_oof"
    slots = V2_SLOTS if replay.v2 else DESIGN["comparators"]
    if replay.v2:
        _verify_v2(replay)
        require(synthetic or replay.oof["bank_sha256"] != read(root, "hest_oof.json")["bank_sha256"],
                "Uncorrected V2 bank")
    require(not any((root / n).exists() for n in (fit_dir, fit_dir + ".json", "preds_F1", "preds_F2",
                                                 "predictions_F1.json", "predictions_F2.json")),
            "Use a fresh prediction directory")
    require(ev._check_design(read(root, "phase4_protocol.json"))["winners"] == {k: replay.winners[k] for k in RULES},
            "Changed winner binding")
    expected_oof = {f"{oof_dir}/{a}_{f}.json" for a in replay.winners.values() for f in range(cfg["folds"])}
    require(replay.oof and checked_inventory(root, oof_dir + ".json", expected=expected_oof) == replay.oof,
            "OOF drift")
    require(len(data) == len(cfg["rows"]) and cfg["seeds"] == [0, 1, 2]
            and replay.oof["synthetic"] is synthetic
            and replay.oof["bank_sha256"] == _bank_hash(data), "Changed HEST bank")
    manifest = run.lock.load()
    require(replay.synthetic is synthetic and (replay.v2 or (
            cfg == dict(manifest, inputs=digest(replay.inputs)) and read(root, "inputs.json") == replay.inputs))
            and run.code_hash() == LOCK["code_sha256"],
            "Changed replay configuration")
    if not synthetic:
        done = {f"done/{f}_{a}.json" for f in range(cfg["folds"]) for a in cfg["arms"]}
        checkpoints = checked_inventory(root, "phase3_checkpoints.json", expected=done)
        require(checkpoints.get("synthetic") is False and checkpoints["inputs_sha256"] == PILOT_INPUTS
                and replay.source and replay.cache and read(replay.source, "selection.json") == read(root, "selection.json"),
                "Replay evidence mismatch")
    selected = read(root, "selection.json")
    require(replay.winners == (V2_WINNERS if replay.v2 else {slot: selected[k] for slot, k in DESIGN["selection_keys"].items()})
            and set(replay.oof["winners"]) == set(replay.winners.values()), "Changed selection")
    require(synthetic or ((replay.v2 or cfg["inputs"] == PILOT_INPUTS) and replay.bank_sha256 == replay.oof["bank_sha256"]),
            "Unverified pilot bank")
    register = images.load_register()
    specs = None if synthetic else {f"external_specs/{key}.json" for key in ev.EXTERNAL_FILES}
    external = checked_inventory(root, "external_models.json", expected=specs)
    require(external["settings"] == DESIGN["prediction"] and all(
        external["checks"].get(k) is True for k in
        ("token_roundtrip", "coordinates", "preprocessing", "log1p", "zero_rna_context")),
        "Unverified external settings")
    panels = {c: _cohort(root, c, cfg, register[c], synthetic, trusted_public_key_pem)
              for c in DESIGN["cohort_order"]}
    require(all(p["encoder_weights"] == external["encoder_weights_sha256"] for p in panels.values()),
            "Encoder mismatch")
    require(external.get("synthetic") is synthetic, "External synthetic mode")
    parity = None
    if not synthetic:
        import phase4_external_models as adapters
        union = {g for panel in panels.values() for g in panel["symbols"]}
        symbols = [g for g in cfg["panel"] if g in union]
        runtime = adapters.verified_runtime(molf, stpath, external["encoder_weights_sha256"],
                                            (root, replay.source, replay.cache), symbols, device)
        require(runtime == external["runtime"] and external["checks"] == runtime["checks"],
                "External runtime mismatch")
        _check_specs(root, ev._members(external, "external_models.json"), external["revisions"],
                     runtime, external["encoder_weights_sha256"])
        for panel in panels.values():
            for key, item in panel["coverage"].items():
                require(item["vocabulary_file_sha256"] == runtime["revisions"][key + "_vocab"]
                        and item["vocabulary"] == runtime["tokens"][key], "Panel vocabulary mismatch")
        limits = runtime["chunk_policy"]
        capacity = min(*limits["capacities"].values(), limits["molf_limit"])
        for panel in panels.values():
            for folder in panel["folders"]:
                with images.open_checked(path(root, folder + "/units.npz")) as f, np.load(f) as units:
                    n = len(units["unit_keys"])
                    require(n <= capacity and n <= (limits["stpath_limit"] or n), "Oversize grid")
                    scale_centers(units["centers_px"])
        parity = verify_gpu_parity(cfg, device)
    x, c, aux, sections = run.join(data, range(len(data)), device, True)
    require(x.shape[1] == images.DIM and c.shape[1] == len(cfg["panel"]), "HEST dimensions")
    labels, codes = np.unique([row["component_id"] for row in cfg["rows"]], return_inverse=True)
    view = SimpleNamespace(x=x, c=c, sections=sections, labels=labels, comp=codes[sections],
                           q=x[:32], device=x.device)
    pooled = sum(chunk.sum(0, dtype=torch.float64) for chunk in c.split(65536)) + 0.5
    fits, refs, info = {}, {}, []
    outputs = {cohort: ({}, []) for cohort in panels}

    def save(folder, slot, seeds, rates, t, keys, **audit):
        cohort = folder.split("/")[0]
        _save_prediction(root, folder, slot, seeds, rates, t, keys, panels[cohort]["symbols"],
                         *outputs[cohort], **audit)

    for arm, calibration in replay.oof["winners"].items():
        for seeds in _seeds(cfg, arm):
            name = f"{fit_dir}/{arm}_seed{seeds[0]}.pt"
            heads = []
            captured = capture_fit(cfg, view, arm, seeds[0], live_heads=heads if replay.v2 and arm == V2_C else None)
            state = _save_fit(root, name, captured, fits, view.q)
            del captured
            info.append(dict(path=name, arm=arm, seeds=seeds, alpha=state.get("alpha"),
                             inner=state.get("inner"), parity_verified=True))
            for panel in panels.values():
                for folder in panel["folders"]:
                    keys, _, _, enc = _grid(root, folder, x.shape[1])
                    q = torch.as_tensor(enc["uni2h"], device=device, dtype=x.dtype)
                    rates = predict_fit(state, q)[:, panel["indices"]].cpu().numpy()
                    rates = run.rates64(rates, arm)
                    for slot, winner in replay.winners.items():
                        if winner == arm:
                            save(folder, slot, seeds, rates, calibration["T"], keys)
                            if replay.v2:
                                record = outputs[folder.split("/")[0]][1][-1]
                                direct = rates
                                if arm == V2_C:
                                    # Use the original training module, independent of the serialized decoder.
                                    with torch.no_grad():
                                        logits, mass = heads[0](q)
                                        direct = logits.softmax(1).mul_(mass)[:, panel["indices"]]
                                        direct = run.rates64(direct.cpu().numpy(), arm)
                                        del logits, mass
                                with images.open_checked(path(root, record["path"])) as stream, np.load(stream) as z:
                                    require(np.array_equal(z["rates"], direct) and z["T"] == calibration["T"]
                                            and z["seeds"].tolist() == seeds, "Saved prediction mismatch")
            del state, heads

    for cohort, panel in panels.items():
        indices, symbols = panel["indices"], panel["symbols"]
        ref = pooled[indices].cpu().numpy()
        ref /= ref.sum()
        refs[cohort] = dict(p_ref=ref.tolist(), panel_sha256=digest(symbols))
        y = torch.cat([b[:, indices].sum(1, True) for b in c.split(net.CHUNK)]).log1p()
        state = dict(_ridge(x, y, 100.0), arm="separable", p_ref=torch.as_tensor(ref, device=device))
        name = f"{fit_dir}/separable_{cohort}.pt"
        state = _save_fit(root, name, state, fits, view.q)
        info.append(dict(path=name, arm="separable", cohort=cohort, alpha=100.0, seeds=SEEDS))
        for folder in panel["folders"]:
            keys, centers, controls, enc = _grid(root, folder, x.shape[1])
            q = torch.as_tensor(enc["uni2h"], device=device, dtype=x.dtype)
            save(folder, "separable", SEEDS, predict_fit(state, q).cpu().numpy(), 1., keys)
            for slot, values in controls.items():
                r = np.maximum(values.astype(float), 0.001)
                save(folder, slot, SEEDS, np.broadcast_to(r[:, None], (len(keys), len(symbols))), 1., keys)
        del state, y

    del x, c, aux, view, q, pooled
    torch.cuda.empty_cache()
    for cohort, panel in panels.items():
        symbols = panel["symbols"]
        for folder in panel["folders"]:
            keys, centers, _, enc = _grid(root, folder, images.DIM)
            with torch.inference_mode():
                r, audit = predict_molf(molf, cohort, keys, enc["uni2h"], symbols)
                save(folder, "molf", SEEDS, r, 1., keys, **audit)
                r, audit = predict_stpath(stpath, cohort, keys, enc["gigapath"], centers, symbols)
                save(folder, "stpath", SEEDS, r, 1., keys, **audit)
        _check_coverage(panel["folders"], outputs[cohort][1], slots)

    inventory(root, fit_dir + ".json", fits, fits=info, references=refs, parity=parity,
              n_sections=len(data), inputs_sha256=cfg["inputs"], synthetic=synthetic)
    return {cohort: inventory(root, f"predictions_{cohort}.json", members, records=records,
                              arms=slots, seeds=SEEDS, synthetic=synthetic,
                              provenance=DESIGN["cohorts"][cohort]["provenance"])
            for cohort, (members, records) in outputs.items()}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path, help="Local Phase 3 run with manifest")
    parser.add_argument("--release", required=True, type=Path)
    parser.add_argument("--cache", required=True, type=Path, help=load_hest.__doc__)
    parser.add_argument("--adapters", required=True, choices=["phase4_external_models"], help="Installed offline module exposing molf and stpath")
    parser.add_argument("--trusted-public-key", required=True, type=Path,
                        help="Independent coordinator Ed25519 PEM for the catalog amendment")
    parser.add_argument("--v2", action="store_true")
    parser.add_argument("--v2-protocol", type=Path)
    parser.add_argument("--device", default="cuda")
    args = parser.parse_args(argv)
    separate_roots(args.source, args.cache, args.release, HERE)
    writable(args.release)
    pem = images.read_bytes(args.trusted_public_key)
    ev._public_key(pem)
    if args.v2:
        protocol = read(args.release, "phase4_protocol_v2.json")
        ev._check_design_v2(protocol)
        require(not args.v2_protocol or load_v2_protocol(args.v2_protocol) == protocol, "V2 protocol drift")
        args.v2_protocol = protocol
    spec = importlib.util.find_spec(args.adapters)
    require(spec and Path(spec.origin).resolve() == HERE / "phase4_external_models.py", "Adapter origin")
    adapters = importlib.import_module(args.adapters)
    active = adapters._get_adapters(roots=(args.release, args.source, args.cache))
    replay = replay_phase3_and_bind(args.source, args.release, include_c=args.v2)
    data = load_hest(replay, args.cache)
    calibrate_winners_oof(replay, data, args.device)
    if args.v2:
        replay, data = prepare_v2(replay, data, args.v2_protocol)
        calibrate_winners_oof(replay, data, args.device)
    refit_hest_and_predict(replay, data, active["molf"], active["stpath"], args.device, trusted_public_key_pem=pem)


if __name__ == "__main__":
    main()

