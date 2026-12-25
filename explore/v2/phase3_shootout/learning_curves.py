"""Study-level splits and controlled source interventions."""

import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F


def ledger(
    path=Path(__file__).resolve().parents[1] / "phase1_ledger/hest_clean_ledger.json",
):
    rows = json.loads(Path(path).read_text(encoding="utf8"))["sections"]
    result = []
    for r in rows:
        if r["st_technology"] != "Visium" or r["is_10x_demo"]:
            continue
        if "GSE250346" in str(r).upper():
            raise ValueError("Excluded accession")
        key = r["study_key"]
        if "colon map:" in r["dataset_title"].lower():
            key = "COLON MAP"
        patient = (r["patient"] or "").strip()
        result.append(
            dict(r, study=key, donor=key + "|" + patient if patient else None)
        )
    return result


def component_ids(rows):
    # Join studies transitively when a curated global donor ID is available.
    groups = {}
    for r in rows:
        keys = [("study", r["study"])]
        if r.get("study_link"):
            keys.append(("link", r["study_link"]))
        if r["donor"]:
            keys.append(("donor", r["donor"]))
        merged = set(keys).union(*(groups.get(a, set()) for a in keys))
        for a in merged:
            groups[a] = merged
    labels = np.array(
        [min(v for t, v in groups["study", r["study"]] if t == "study") for r in rows]
    )
    if any(r.get("component_id", label) != label for r, label in zip(rows, labels)):
        raise ValueError("Stale component assignment")
    return labels


def folds(rows, k, seed=0):
    labels = component_ids(rows)
    unique = np.unique(labels)
    if len(unique) < 4:
        raise ValueError("Need four independent components")
    if not 2 <= k <= len(unique):
        raise ValueError("Infeasible fold count")
    for block in np.array_split(np.random.default_rng(seed).permutation(unique), k):
        val = np.isin(labels, block)
        yield np.flatnonzero(~val), np.flatnonzero(val)


def draws(studies, donors, sizes, cap, fixed_donors=None, repeats=10, seed=0):
    """Pass source spot IDs only. Each yielded index addresses a source spot."""
    pools = defaultdict(lambda: defaultdict(list))
    owners = {}
    for i, (s, d) in enumerate(zip(studies, donors, strict=True)):
        if d is not None and d != "":
            if owners.setdefault(d, s) != s:
                raise ValueError("Merge linked studies first")
            pools[s][d].append(i)
    rng = np.random.default_rng(seed)
    if cap < 1 or not pools:
        raise ValueError("Need labeled donors and a positive cap")
    for rep in range(repeats):
        order = list(pools)
        rng.shuffle(order)
        banks = {}
        for s in order:
            bank = [
                rng.permutation(v)[:cap]
                for v in pools[s].values()
                if fixed_donors is None or len(v) >= cap
            ]
            rng.shuffle(bank)
            banks[s] = bank
        order = [s for s in order if banks[s]]
        if (
            fixed_donors
            and sum(len(banks[s]) for s in order[: min(sizes)]) < fixed_donors
        ):
            order.sort(key=lambda s: -len(banks[s]))
        for size in sizes:
            chosen = order if fixed_donors is None else order[:size]
            n = size if fixed_donors is None else fixed_donors
            if size > len(order) and fixed_donors is not None:
                raise ValueError("Too few studies")
            if (
                (fixed_donors and n < len(chosen))
                or not chosen
                or any(not banks[s] for s in chosen)
            ):
                raise ValueError("Cannot cover studies")
            spots = [banks[s][j] for j in range(n) for s in chosen if j < len(banks[s])]
            if len(spots) < n:
                raise ValueError("Too few donors")
            yield rep, size, np.concatenate(spots[:n])


def coverage(c, studies, n, seed=0):
    """Rotate a randomized study order across randomly ordered genes."""
    ids, ix = np.unique(studies, return_inverse=True)
    m, g = len(ids), c.shape[1]
    if not 1 <= n <= m:
        raise ValueError("Invalid coverage")
    rng = np.random.default_rng(seed)
    mask = (rng.permutation(m)[:, None] - rng.permutation(g)) % m < n
    if mask.sum(1).min() < 2:
        raise ValueError("Need two visible genes per study")
    visible = mask[ix]
    labels = np.where(visible, c, 0)
    return labels, visible, labels.sum(1)


def interaction(base_raw, extra_raw, base_comp, extra_comp):
    return (extra_comp - base_comp) - (extra_raw - base_raw)


def disjoint(*groups):
    seen_studies, seen_donors = set(), set()
    for studies, donors in groups:
        if (
            not len(studies)
            or len(studies) != len(donors)
            or any(s is None or s == "" for s in studies)
        ):
            raise ValueError("Missing group metadata")
        known = {d for d in donors if d is not None and d != ""}
        if seen_studies.intersection(studies) or seen_donors & known:
            raise ValueError("Overlapping donors or study components")
        seen_studies.update(studies)
        seen_donors.update(known)


def co_observation(mask):
    from scipy.sparse.csgraph import connected_components

    patterns = np.unique(mask, axis=0)
    n, labels = connected_components(patterns.T @ patterns, directed=False)
    return dict(identifiable=n == 1, gene_components=labels.tolist())


def addition(
    x,
    c,
    query,
    base,
    same,
    other,
    steps,
    seed=0,
    *,
    studies,
    donors,
    chemistry,
    tissue,
    query_group,
    exposure,
):
    from models import fit

    if len(same) != len(other) or not len(same):
        raise ValueError("Match added spot budgets")
    if len(set(base) | set(same) | set(other)) != len(base) + 2 * len(same):
        raise ValueError("Overlapping source spots")
    from collections import Counter

    if not all(len(v) == len(x) for v in (studies, donors, chemistry, tissue, c)):
        raise ValueError("Metadata length")
    studies, donors, chemistry, tissue = map(
        np.asarray, (studies, donors, chemistry, tissue)
    )
    parts = (base, same, other)
    for ix in parts:
        if (
            min(ix) < 0
            or max(ix) >= len(x)
            or not all(donors[ix])
            or not all(chemistry[ix])
        ):
            raise ValueError("Invalid source")
    disjoint(*[(studies[ix], donors[ix]) for ix in parts], query_group)
    if (
        set(tissue[base]) != set(tissue[same])
        or set(tissue[base]) & set(tissue[other])
        or Counter(chemistry[same]) != Counter(chemistry[other])
        or len(set(donors[same])) != len(set(donors[other]))
    ):
        raise ValueError("Unmatched additions")
    rng = np.random.default_rng(seed)
    repeat = np.array([rng.choice(base[chemistry[base] == k]) for k in chemistry[same]])
    for arm, ix in zip(
        ("base", "repeat", "same", "other"), (base, repeat, same, other)
    ):
        exposure[arm] = dict(
            spots=len(ix),
            unique_spots=len(set(ix)),
            donors=len(set(donors[ix])),
            chemistry=dict(Counter(chemistry[ix].tolist())),
        )
    return {
        (arm, kind): fit(x[idx], c[idx], query, kind, steps, seed)
        for arm, extra in zip(("repeat", "same", "other"), (repeat, same, other))
        for idx in [np.r_[base, extra]]
        for kind in ("raw", "mult")
    }


def bulk(c):
    mass = c.sum(1)
    if mass.sum() <= 0:
        raise ValueError("Empty bag")
    return (F.normalize(c, p=1) * mass[:, None]).sum(0) / mass.sum()


def gate(
    x,
    c,
    bags,
    strata,
    query,
    steps,
    seed=0,
    *,
    base_group,
    bag_group,
    query_group,
    audit,
):
    """Base x,c and extra donor bags (x_i,c_i) must be disjoint from query."""
    disjoint(base_group, bag_group, query_group)
    donors = bag_group[1]
    if (
        len(donors) != len(bags)
        or not all(donors)
        or len(set(donors)) != len(bags)
        or steps < len(bags)
        or len(bags) != len(strata)
        or not bags
    ):
        raise ValueError("Supply a tissue/site stratum per donor")
    rng = np.random.default_rng(seed)
    groups = defaultdict(list)
    for i, key in enumerate(strata):
        groups[key].append(i)
    shuffle = {}
    for ids in groups.values():
        if len(ids) < 2:
            raise ValueError("Cannot shuffle singleton stratum")
        rng.shuffle(ids)
        shuffle.update(zip(ids, ids[1:] + ids[:1]))
    for i, j in shuffle.items():
        if donors[i] == donors[j] or strata[i] != strata[j]:
            raise ValueError("Invalid shuffle")
        audit[donors[i]] = donors[j]
    targets = [bulk(y) for _, y in bags]
    predictions = {}
    for arm in ("base", "true", "shuffled", "spatial"):
        torch.manual_seed(seed)
        body = nn.Sequential(nn.Linear(x.shape[1], 128), nn.GELU()).to(x)
        spatial, readout = [nn.Linear(128, c.shape[1]).to(x) for _ in range(2)]
        opt = torch.optim.AdamW(
            nn.ModuleList([body, spatial, readout]).parameters(), lr=0.002
        )

        def loss(z, y):
            return -(z.log_softmax(-1) * y).sum(-1).mean()

        for step in range(steps):
            i = torch.randint(len(x), (256,), device=x.device)
            obj = loss(spatial(body(x[i])), F.normalize(c[i], p=1))
            j = step % len(bags)
            a, b = bags[j]
            h = body(a)
            if arm == "spatial":
                obj = obj + loss(spatial(h), F.normalize(b, p=1))
            elif arm != "base":
                label = targets[shuffle[j] if arm == "shuffled" else j]
                obj = obj + loss(readout(h.mean(0)), label)
            opt.zero_grad()
            obj.backward()
            opt.step()
        predictions[arm] = spatial(body(query)).softmax(1).detach()
    return predictions


def passes_gate(results, threshold, *, organs):
    """Supply component means for base, true, shuffled and spatial in that order."""
    if (
        len(set(organs)) != 2
        or set(results) != set(organs)
        or not np.isfinite(threshold)
        or threshold <= 0
    ):
        return False
    seeds = None
    for rows in results.values():
        if any(type(r.get("seed")) is not int for r in rows):
            return False
        ids = {r["seed"] for r in rows}
        if (
            len(ids) < 3
            or len(ids) != len(rows)
            or (seeds is not None and seeds != ids)
        ):
            return False
        seeds = ids
        for r in rows:
            if r.get("program_ok") is not True:
                return False
            for key, minimum in (("G", threshold), ("panel", 0.005)):
                a = np.asarray(r.get(key, []))
                if a.shape != (4,) or not np.isfinite(a).all():
                    return False
                b, t, s, f = a
                if t - b < minimum or t <= s or f <= b:
                    return False
    return True


def experiment(
    x,
    c,
    studies,
    donors,
    query,
    truth,
    p,
    design,
    sizes,
    cap,
    steps,
    repeats=10,
    fixed_donors=None,
    seed=0,
    *,
    query_studies,
    query_donors,
):
    """One fixed development section. Supply a locked independent reference."""
    from metrics import fractions, gain, pearson, positive
    from models import fit

    disjoint((studies, donors), (query_studies, query_donors))
    if len(studies) != len(x) or len(c) != len(x):
        raise ValueError("Source metadata length")
    if design not in ("studies", "donors", "coverage"):
        raise ValueError(design)
    if design == "studies" and fixed_donors is None:
        raise ValueError("Declare fixed donor count")
    if design == "coverage":
        it = ((rep, n, np.arange(len(c))) for rep in range(repeats) for n in sizes)
    else:
        it = draws(
            studies,
            donors,
            sizes,
            cap,
            fixed_donors if design == "studies" else None,
            repeats,
            seed,
        )
    studies, donors = np.asarray(studies), np.asarray(donors, dtype=object)
    for rep, n, idx in it:
        source = x if design == "coverage" else x[idx]
        y = c if design == "coverage" else c[idx]
        mask = np.ones(tuple(y.shape), bool)
        if design == "coverage":
            labels, mask, _ = coverage(y.cpu().numpy(), studies[idx], n, seed + rep)
            y = torch.as_tensor(labels, device=c.device)
        visible = torch.as_tensor(mask, device=c.device)
        pred = (
            fit(source, y, query, "mult", steps, seed + rep, visible=visible)
            .cpu()
            .numpy()
        )
        pred = positive(pred)
        keep = truth.sum(1) > 0
        score, equal = gain(truth, pred, p)
        graph = co_observation(mask) if design == "coverage" else {}
        yield dict(
            **graph,
            design=design,
            replicate=rep,
            size=n,
            G=score,
            equal=equal,
            panel=pearson(
                np.log1p(1e4 * fractions(pred[keep])),
                np.log1p(1e4 * fractions(truth[keep])),
            ),
            spots=mask.sum(0).tolist(),
            studies=[len(set(studies[idx[col]])) for col in mask.T],
            donors=[len({d for d in donors[idx[col]] if d}) for col in mask.T],
        )
