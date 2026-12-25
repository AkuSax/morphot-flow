"""Phase 3B bag-supervision gate for the frozen protocol in pseudobulk_splits.json.

Five arms share the base data, initialization, minibatches and bag images of each
(group, seed). Only the extra loss differs. The Phase 3 modules are imported unchanged.
See PSEUDOBULK_PROTOCOL.md for the design and the decision rule.
"""

import argparse
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

import build_pseudobulk_splits as pb
import manifest as lock
import metrics as m
import run as phase3

# lock.digest of the parsed pseudobulk_splits.json, so line endings do not matter.
PROTOCOL_DIGEST = "3ab4443324d2cf92a974b238c68d3d34d99aa25f5f0bfc6adad83b289bd16d01"
BASE, BAGS, QUERY = pb.ROLES
SHUFFLES = ("within_tissue", "within_site")
SCORES = ("G", "panel", "delta_G_spatial")
CRITERIA = (
    "1_true_minus_base_reaches_G_and_panel_thresholds",
    "2_true_exceeds_each_shuffle_on_G_and_panel",
    "3_spatial_exceeds_base_on_G_and_panel",
    "4_true_and_spatial_have_positive_delta_G_spatial",
    "5_true_program_errors_within_tolerance",
)


# Lock


def check_shuffle(mapping, bags):
    """The map must be a bijection on the bags without fixed points or fixed donors."""
    donor = {r["id"]: r["donor"] for r in bags}
    if set(mapping) != set(donor) or sorted(mapping.values()) != sorted(donor):
        raise ValueError("Shuffle is not a bijection")
    if any(i == j or donor[i] == donor[j] for i, j in mapping.items()):
        raise ValueError("Shuffle has a fixed point")


def verify(cfg, protocol):
    """Check that the protocol, manifest and live code agree. Read no section data."""
    if protocol["manifest_sha256"] != cfg["sha256"]:
        raise ValueError("Manifest mismatch")
    if protocol["code_hash"] != phase3.code_hash():
        raise ValueError("Phase 3 code changed")
    if protocol["panel_sha256"] != lock.digest(cfg["panel"]):
        raise ValueError("Panel mismatch")
    for key in ("programs", "pairs", "seeds", "steps", "holdout"):
        if protocol[key] != cfg[key]:
            raise ValueError("Manifest mismatch: " + key)
    by_id = {r["id"]: r for r in cfg["rows"]}
    for split in protocol["splits"].values():
        pb.check_roles(split)
        for r in (r for role in pb.ROLES for r in split[role]):
            if r["fold"] in cfg["holdout"]:
                raise ValueError("Protected fold " + r["id"])
            if any(r[k] != v for k, v in by_id[r["id"]].items()):
                raise ValueError("Section metadata mismatch " + r["id"])
        for seed in protocol["seeds"]:
            maps = split["shuffles"][str(seed)]
            if set(maps) != set(SHUFFLES):
                raise ValueError("Need exactly two shuffles")
            for mapping in maps.values():
                check_shuffle(mapping, split[BAGS])


def load_locked():
    cfg, protocol = lock.load(), lock.read(pb.OUTPUT)
    if lock.digest(protocol) != PROTOCOL_DIGEST or cfg["sha256"] != pb.MANIFEST_HASH:
        raise ValueError("Pseudo-bulk lock changed")
    verify(cfg, protocol)
    return cfg, protocol


def ordered(rows):
    """Manifest order, which is ascending section ID."""
    return sorted(rows, key=lambda r: r["id"])


def required_rows(cfg, protocol):
    """Manifest rows of the sections that the protocol uses, each one once."""
    ids = {
        r["id"] for s in protocol["splits"].values() for role in pb.ROLES for r in s[role]
    }
    rows = ordered(r for r in cfg["rows"] if r["id"] in ids)
    if len(rows) != len(ids) or any(r["fold"] in cfg["holdout"] for r in rows):
        raise ValueError("Unknown or protected section")
    return rows


def version(protocol):
    """Checkpoint version: Phase 3 code, protocol, gate code and this file."""
    own = [Path(p).read_text(encoding="utf8") for p in (__file__, pb.__file__)]
    return lock.digest([phase3.code_hash(), protocol, own])


# Data


def download(cfg, protocol):
    """Fetch only the required sections. run.download checks markers and contents."""
    rows = required_rows(cfg, protocol)
    sections, hashes = phase3.download(dict(cfg, rows=rows))
    if {path.split("/")[-2] for path in hashes} != {r["id"] for r in rows}:
        raise ValueError("Unexpected downloads")
    return {r["id"]: s[:2] for r, s in zip(rows, sections, strict=True)}, hashes


def bag_target(c):
    """Total counts per gene over total counts. Integer sums are exact in float64."""
    total = np.asarray(c, float).sum(0)
    if not np.isfinite(total).all() or total.sum() <= 0:
        raise ValueError("Empty bag")
    return total / total.sum()


class Group:
    """Tensors of one target organ. Query counts never enter this object."""

    def __init__(self, split, data, device):
        def put(a):
            return torch.as_tensor(np.asarray(a), device=device, dtype=torch.float32)

        def stack(k):
            return np.concatenate([data[r["id"]][k] for r in ordered(split[BASE])])

        for r in (r for role in pb.ROLES for r in split[role]):
            x, c = data[r["id"]]
            if len(x) != r["n"] or len(c) != r["n"]:
                raise ValueError("Row count mismatch " + r["id"])
            if not np.isfinite(c).all() or (c < 0).any() or (c != np.floor(c)).any():
                raise ValueError("Need integer counts " + r["id"])
        self.x, counts = put(stack(0)), stack(1)
        self.c = put(counts)
        self.p = m.reference(counts, alpha=0.5)
        self.ids = [r["id"] for r in ordered(split[BAGS])]
        self.bags = [put(data[i][0]) for i in self.ids]
        self.bag_counts = [put(data[i][1]) for i in self.ids]
        self.targets = [put(bag_target(data[i][1])) for i in self.ids]
        self.query = {r["id"]: put(data[r["id"]][0]) for r in ordered(split[QUERY])}

    def supervision(self, arm, maps):
        """What the arm may see per bag: nothing, one target vector or all spot counts."""
        if arm == "base":
            return None
        if arm == "spatial":
            return self.bag_counts
        if arm == "true":
            return self.targets
        if arm not in SHUFFLES:
            raise ValueError(arm)
        position = {i: k for k, i in enumerate(self.ids)}
        return [self.targets[position[maps[arm][i]]] for i in self.ids]


# Training


def initialize(d, g, seed, device):
    torch.manual_seed(seed)
    body = nn.Sequential(nn.Linear(d, 128), nn.GELU())
    return nn.ModuleList([body, nn.Linear(128, g), nn.Linear(128, g)]).to(device)


def draw_batches(n, steps, seed, device):
    """All minibatch indices, drawn step by step from a fresh generator."""
    gen = torch.Generator(device=device).manual_seed(seed)
    return torch.stack(
        [torch.randint(n, (256,), generator=gen, device=device) for _ in range(steps)]
    )


def tensor_hash(tensors):
    sha = hashlib.sha256()
    for t in tensors:
        sha.update(t.detach().cpu().numpy().tobytes())
    return sha.hexdigest()


def cross_entropy(z, y):
    return -(z.log_softmax(-1) * y).sum(-1).mean()


def train(x, c, bags, extra, arm, steps, seed):
    """Fit one arm. extra is the result of Group.supervision."""
    if steps < len(bags):
        raise ValueError("Too few steps to use every bag")
    model = initialize(x.shape[1], c.shape[1], seed, x.device)
    body, spatial, readout = model
    batches = draw_batches(len(x), steps, seed, x.device)
    audit = dict(init_sha256=tensor_hash(model.parameters()), batches_sha256=tensor_hash([batches]))
    opt = torch.optim.AdamW(
        model.parameters(), lr=0.002, betas=(0.9, 0.999), eps=1e-8, weight_decay=0.01
    )
    for step, i in enumerate(batches):
        # Rows without counts have zero targets. They stay in the mean.
        loss = cross_entropy(spatial(body(x[i])), F.normalize(c[i], p=1))
        j = step % len(bags)
        h = body(bags[j])
        if arm == "spatial":
            loss = loss + cross_entropy(spatial(h), F.normalize(extra[j], p=1))
        elif arm != "base":
            loss = loss + cross_entropy(readout(h.mean(0)), extra[j])
        opt.zero_grad()
        loss.backward()
        opt.step()
    audit["final_loss"] = loss.item()
    return body, spatial, audit


def predict(body, spatial, query):
    """Spatial head probabilities per query section, at temperature 1."""
    body.eval()
    spatial.eval()
    with torch.no_grad():
        return {i: spatial(body(q)).softmax(1).cpu().numpy() for i, q in query.items()}


def store_predictions(path, predictions):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    with tmp.open("wb") as f:
        np.savez(f, **predictions)
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(path)


# Scoring


def score_section(c, prob, p, cfg, seed):
    c, prob = np.asarray(c, float), np.asarray(prob, float)
    if c.shape != prob.shape or not np.isfinite(prob).all():
        raise ValueError("Invalid prediction")
    keep = c.sum(1) > 0
    if keep.sum() < 2:
        raise ValueError("Need two query rows with panel counts")
    c, prob = c[keep], prob[keep]
    # Only nonpositive entries get the floor. Small positive ones stay.
    q = m.fractions(np.where(prob > 0, prob, m.FLOOR))
    x, y = [np.log1p(1e4 * a) for a in (q, m.fractions(c))]
    G = m.gain(c, q, p)[0]
    # The order depends only on the seed and the row count, so all arms share it.
    permuted = np.random.default_rng(seed).permutation(q)
    programs = m.covariance(x, y, cfg["programs"], cfg["pairs"])
    return dict(
        G=float(G),
        panel=float(m.pearson(x, y)),
        delta_G_spatial=float(G - m.gain(c, permuted, p)[0]),
        programs={
            name: {side: {k: float(v) for k, v in s.items()} for side, s in sides.items()}
            for name, sides in programs.items()
        },
    )


def decide(records, protocol):
    """Locked decision, with all arm means and each criterion per (group, seed)."""
    records = list(records)
    passed = pb.passes_gate(records, protocol)  # Also rejects malformed records.
    names = sorted(protocol["programs"]) + ["near_identical"]
    rule = protocol["thresholds"]

    def vector(s):
        errors = [
            sum(abs(s["programs"][n]["pred"][k] - s["programs"][n]["obs"][k])
                for k in ("cov", "contrast"))
            for n in names
        ]  # fmt: skip
        return np.array([s[k] for k in SCORES] + errors)

    def named(v):
        return dict(
            zip(SCORES, v[:3].tolist()), program_error=dict(zip(names, v[3:].tolist()))
        )

    scores = {(o, s, a, i): vector(r) for o, s, a, i, r in records}
    table, checks = [], []
    for group, split in protocol["splits"].items():
        for seed in protocol["seeds"]:
            mean = {}
            for arm in pb.ARMS:
                components = m.aggregate(
                    (r["component_id"], r["donor"], scores[group, seed, arm, r["id"]])
                    for r in split[QUERY]
                )
                mean[arm] = np.mean(list(components.values()), axis=0)
                table.append(dict(group=group, seed=seed, arm=arm, **named(mean[arm])))
            base, true, tissue, site, spatial = [mean[a] for a in pb.ARMS]
            tests = (
                true[0] - base[0] >= rule["G"] and true[1] - base[1] >= rule["panel"],
                (true[:2] > tissue[:2]).all() and (true[:2] > site[:2]).all(),
                (spatial[:2] > base[:2]).all(),
                true[2] > 0 and spatial[2] > 0,
                (true[3:] - base[3:] <= rule["program_tolerance"]).all(),
            )
            differences = {
                "true_minus_base": true - base,
                "true_minus_within_tissue": true - tissue,
                "true_minus_within_site": true - site,
                "spatial_minus_base": spatial - base,
            }
            checks.append(
                dict(
                    group=group,
                    seed=seed,
                    criteria={k: bool(v) for k, v in zip(CRITERIA, tests, strict=True)},
                    spatial_delta_positive=bool(spatial[2] > 0),
                    passed=bool(all(tests)),
                    differences={k: named(v) for k, v in differences.items()},
                )
            )
    if all(c["passed"] for c in checks) != passed:
        raise ValueError("Breakdown disagrees with the locked gate")
    return dict(
        passed=bool(passed),
        spatial_control_sensitive=all(
            c["criteria"][CRITERIA[2]] and c["spatial_delta_positive"] for c in checks
        ),
        failed=[
            dict(group=c["group"], seed=c["seed"], criterion=k)
            for c in checks
            for k, ok in c["criteria"].items()
            if not ok
        ],
        summary=table,
        checks=checks,
        n_records=len(records),
    )


def render(report):
    lines = [f"{'group':8} seed {'arm':14} {'G':>10} {'panel':>10} {'dG_spatial':>10}"]
    for r in report["summary"]:
        values = " ".join(f"{r[k]:10.6f}" for k in SCORES)
        lines.append(f"{r['group']:8} {r['seed']:4} {r['arm']:14} {values}")
    lines.append(f"\n{'group':8} seed " + " ".join(f"C{k[0]:4}" for k in CRITERIA))
    for c in report["checks"]:
        marks = " ".join("pass " if v else "FAIL " for v in c["criteria"].values())
        lines.append(f"{c['group']:8} {c['seed']:4} {marks}")
    lines.append("\nGate " + ("passed" if report["passed"] else "failed"))
    return "\n".join(lines)


# Runner


def cells(protocol):
    for group in protocol["splits"]:
        for seed in protocol["seeds"]:
            for arm in pb.ARMS:
                yield group, seed, arm


def cell_path(out, folder, cell, suffix):
    return out / folder / ("_".join(map(str, cell)) + suffix)


def pending(out, protocol):
    return [
        c for c in cells(protocol) if not cell_path(out, "done", c, ".json").exists()
    ]


def read_cell(out, cfg, protocol, code, cell):
    group, seed, arm = cell
    obj = phase3.read_checkpoint(cell_path(out, "done", cell, ".json"), cfg, code)
    expected = [r["id"] for r in ordered(protocol["splits"][group][QUERY])]
    if (obj["group"], obj["seed"], obj["arm"]) != cell or list(obj["scores"]) != expected:
        raise ValueError(f"Incomplete checkpoint {cell}")
    return obj


def execute(cfg, protocol, out, data=None, device="cpu"):
    """Fit the missing cells, then decide from the checkpoints alone.

    data maps a section ID to (features, counts). It may be None if nothing is missing.
    """
    verify(cfg, protocol)
    code, todo = version(protocol), pending(out, protocol)
    if todo and data is None:
        raise ValueError(f"Missing {len(todo)} checkpoints")
    for name, split in protocol["splits"].items():
        work = [c for c in todo if c[0] == name]
        if not work:
            continue
        group = Group(split, data, device)
        for cell in work:
            _, seed, arm = cell
            start = time.time()
            maps = split["shuffles"][str(seed)]
            body, spatial, audit = train(
                group.x, group.c, group.bags, group.supervision(arm, maps),
                arm, protocol["steps"], seed,
            )  # fmt: skip
            predictions = predict(body, spatial, group.query)
            path = cell_path(out, "predictions", cell, ".npz")
            store_predictions(path, predictions)
            # Query counts are first read here.
            scores = {
                i: score_section(data[i][1], prob, group.p, cfg, seed)
                for i, prob in predictions.items()
            }
            hashes = {
                i: hashlib.sha256(a.tobytes()).hexdigest() for i, a in predictions.items()
            }
            obj = dict(
                group=name, seed=seed, arm=arm, scores=scores, prediction_sha256=hashes,
                shuffle=maps.get(arm), device=str(device), torch=torch.__version__, **audit,
            )  # fmt: skip
            target = cell_path(out, "done", cell, ".json")
            phase3.write_checkpoint(target, obj, cfg, code)
            sec = round(time.time() - start, 2)
            print(json.dumps(dict(checkpoint=str(target), seconds=sec)), flush=True)
        del group
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

    done = {cell: read_cell(out, cfg, protocol, code, cell) for cell in cells(protocol)}
    # Arms are comparable only with the same start and the same minibatches.
    replay = {}
    for (group, seed, _), obj in done.items():
        found = obj["init_sha256"], obj["batches_sha256"]
        if replay.setdefault((group, seed), found) != found:
            raise ValueError(f"Arms differ in initialization or batches: {group} {seed}")
    report = decide(
        ((*cell, i, s) for cell, obj in done.items() for i, s in obj["scores"].items()),
        protocol,
    )
    report.update(
        protocol_sha256=lock.digest(protocol),
        manifest_sha256=cfg["sha256"],
        phase3_code=protocol["code_hash"],
        code=code,
        inputs=cfg.get("inputs"),
        thresholds=protocol["thresholds"],
        seeds=protocol["seeds"],
        steps=protocol["steps"],
    )
    phase3.atomic(out / "pseudobulk_report.json", report)
    return report


def synthetic(steps=12):
    """Two small groups with the locked structure: five arms, three seeds."""
    rng = np.random.default_rng(7)
    genes = 12
    weights = rng.normal(size=(8, genes))
    rows, splits, data = [], {}, {}

    def section(sid, organ, study, donor, fold, n):
        x = rng.normal(size=(n, 8)).astype(np.float16)
        rate = np.exp(0.5 * x.astype(float) @ weights)
        c = rng.poisson(40 * rate / rate.sum(1, keepdims=True)).astype("f")
        c[0] = 0  # A row without panel counts.
        data[sid] = x, c
        row = dict(id=sid, organ=organ, study=study, study_key=study, component_id=study,
                   donor=f"{study}|{donor}", fold=fold, n=n)  # fmt: skip
        rows.append(row)
        return row

    base = [section(f"BASE{i}", "Skin", "base", i, 0, 30) for i in range(3)]
    seeds = [0, 1, 2]
    for organ in ("Bowel", "Kidney"):
        bags = [
            section(f"{organ}_BAG{i}", organ, organ + "-bags", i, 1, 14 + i)
            for i in range(4)
        ]
        # The first donor has two sections.
        query = [
            section(f"{organ}_Q{i}", organ, organ + "-query", max(0, i - 1), 2, 15)
            for i in range(3)
        ]
        splits[organ] = {
            **dict(zip(pb.ROLES, (base, bags, query))),
            "shuffles": {str(s): pb.shuffle_maps(bags, s) for s in seeds},
        }
    cfg = dict(
        rows=ordered(rows),
        panel=[f"G{i}" for i in range(genes)],
        programs={"A": [0, 1, 2], "B": [5, 6]},
        pairs=[[3, 4]],
        holdout=[3, 4],
        seeds=seeds,
        steps=steps,
    )
    cfg["sha256"] = lock.digest(cfg)
    protocol = dict(
        {k: cfg[k] for k in ("programs", "pairs", "holdout", "seeds", "steps")},
        manifest_sha256=cfg["sha256"],
        code_hash=phase3.code_hash(),
        panel_sha256=lock.digest(cfg["panel"]),
        thresholds={k: lock.RULE[k] for k in ("G", "panel", "program_tolerance")},
        splits=splits,
    )
    cfg["inputs"] = lock.digest(
        {i: [hashlib.sha256(a.tobytes()).hexdigest() for a in d] for i, d in data.items()}
    )
    return cfg, protocol, data


def pilot(out):
    """Synthetic CPU run, then a restart without data and a check of stored predictions."""
    cfg, protocol, data = synthetic()
    report = execute(cfg, protocol, out, data)
    if execute(cfg, protocol, out) != report:
        raise ValueError("Resume changed the report")
    code = version(protocol)
    for cell in cells(protocol):
        base = ordered(protocol["splits"][cell[0]][BASE])
        p = m.reference(np.concatenate([data[r["id"]][1] for r in base]))
        scores = read_cell(out, cfg, protocol, code, cell)["scores"]
        with np.load(cell_path(out, "predictions", cell, ".npz")) as f:
            for i in f.files:
                if score_section(data[i][1], f[i], p, cfg, cell[1]) != scores[i]:
                    raise ValueError(f"Stored predictions do not reproduce {cell}")
    return report


def run_locked(out, device):
    cfg, protocol = load_locked()
    path, data = out / "inputs.json", None
    if pending(out, protocol):
        if torch.device(device).type == "cuda" and not torch.cuda.is_available():
            raise SystemExit("CUDA is not available")
        data, hashes = download(cfg, protocol)
        if path.exists() and lock.read(path) != hashes:
            raise ValueError("Cache changed since the first run")
        phase3.atomic(path, hashes)
    cfg["inputs"] = lock.digest(lock.read(path))
    return execute(cfg, protocol, out, data, device)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mode", required=True, choices=["pilot", "run"])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--device", default="cuda", help="run mode only; pilot uses the CPU")
    args = parser.parse_args(argv)
    if args.mode == "pilot":
        torch.set_num_threads(1)
        report = pilot(args.out)
    else:
        report = run_locked(args.out, args.device)
    print(render(report), flush=True)


if __name__ == "__main__":
    main()
