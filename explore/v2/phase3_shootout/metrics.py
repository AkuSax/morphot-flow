"""Section scores and paired independent-component inference.

NumPy float64 is the reference. The torch float64 versions (Scorer) must match it to 1e-12
and hand every input outside their safe range back to the reference.
"""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import torch

FLOOR = 1e-3


def reference(c, alpha=0.5):
    x = np.asarray(c, float).sum(0) + alpha
    return x / x.sum()


def fractions(x):
    x = np.asarray(x, float)
    return x / x.sum(1, keepdims=True)


def _validate_gain_inputs(c, rates, p):
    c, rates, p = [np.asarray(a, float) for a in (c, rates, p)]
    if (
        rates.shape != c.shape
        or p.shape != (c.shape[1],)
        or not all(np.isfinite(a).all() for a in (c, rates, p))
        or (c < 0).any()
        or (rates < 0).any()
        or (p <= 0).any()
        or not np.isclose(p.sum(), 1)
    ):
        raise ValueError("Invalid counts, rates or reference")
    keep = c.sum(1) > 0
    if not keep.any():
        raise ValueError("No panel molecules")
    return c, rates, p, keep


def gain(c, rates, p):
    c, rates, p, keep = _validate_gain_inputs(c, rates, p)
    c = c[keep]
    q = fractions(np.where(rates[keep] > 0, rates[keep], FLOOR))
    log_ratio = np.log(q / p)
    log_ratio[np.abs(log_ratio) < 5e-16] = 0
    s = (c * log_ratio).sum(1)
    return s.sum() / c.sum(), (s / c.sum(1)).mean()


def standard(x):
    x = np.asarray(x, float) - np.mean(x, axis=0, dtype=float)
    n = np.linalg.norm(x, axis=0)
    return x / np.where(n > 1e-9 * np.sqrt(len(x)), n, np.inf)


def pearson(x, y):
    return (standard(x) * standard(y)).sum(0).mean()


def identity(x, y, groups, basis=None):
    u, v = standard(x), standard(y)
    if basis is not None:
        u, v = [a - basis @ (basis.T @ a) for a in (u, v)]
    correct = wrong = n = 0
    for idx in groups:
        if len(idx) < 2:
            raise ValueError("Singleton group")
        a, b = u[:, idx], v[:, idx]
        diag = (a * b).sum()
        correct += diag
        wrong += (a.sum(1) @ b.sum(1) - diag) / (len(idx) - 1)
        n += len(idx)
    return dict(correct=correct / n, wrong=wrong / n, D=(correct - wrong) / n)


def covariance(x, y, programs, pairs):
    def stats(a, indices):
        i, j = np.array(indices).T
        z = a - a.mean(0)
        return dict(
            cov=(z[:, i] * z[:, j]).mean(), contrast=((z[:, i] - z[:, j]) ** 2).mean()
        )

    from itertools import combinations

    sets = {k: list(combinations(g, 2)) for k, g in programs.items()}
    sets["near_identical"] = pairs
    return {k: dict(pred=stats(x, ids), obs=stats(y, ids)) for k, ids in sets.items()}


def linear_basis(z):
    z = np.asarray(z).reshape(len(z), -1)
    u, s, _ = np.linalg.svd(z - z.mean(0), full_matrices=False)
    return u[:, s > 1e-9]


def evaluate(c, rates, p, groups, basis=None, full=None, seed=0):
    c, rates = np.asarray(c, float), np.asarray(rates, float)
    g, equal = gain(c, rates, p)
    keep = c.sum(1) > 0
    c, rates = c[keep], rates[keep]
    rates = np.where(rates > 0, rates, FLOOR)
    if basis is not None:
        basis = linear_basis(np.asarray(basis)[keep])
    x, y = np.log1p(rates), np.log1p(c)
    result = identity(x, y, groups, basis)
    result.update(
        G=g,
        equal=equal,
        spots=len(c),
        raw=pearson(x, y),
        panel=pearson(np.log1p(1e4 * fractions(rates)), np.log1p(1e4 * fractions(c))),
        constant=gain(c, np.broadcast_to(p, c.shape), p),
        shuffle=gain(c, np.random.default_rng(seed).permutation(rates), p),
    )
    if full is not None:
        pred, obs = [np.asarray(a)[keep, None] for a in full]
        if (pred <= 0).any() or (obs < c.sum(1, keepdims=True)).any():
            raise ValueError("Invalid full-assay totals")
        result["full"] = pearson(np.log1p(1e4 * rates / pred), np.log1p(1e4 * c / obs))
    return result


def simple95(b, s, f):
    return (s - b) - 0.95 * (f - b)


def aggregate(rows):
    donors, components = defaultdict(list), defaultdict(list)
    for component, donor, value in rows:
        donors[component, donor].append(value)
    for (component, donor), values in donors.items():
        components[component].append(np.mean(values, axis=0))
    return {k: np.mean(v, axis=0) for k, v in components.items()}


def inference(deltas, seed=0, draws=10000):
    # Meet in the middle for the exact two-sided sign test.
    x = np.asarray(deltas, float)
    if x.ndim != 1 or not 0 < len(x) <= 40 or not np.isfinite(x).all():
        raise ValueError("Need 1 to 40 finite component differences")

    def sums(a):
        z = np.zeros(1)
        for v in a:
            z = np.r_[z + v, z - v]
        return z

    a, b = map(sums, np.array_split(x, 2))
    cutoff = abs(x.sum()) - 1e-13 * abs(x).sum()
    hits = len(b) - np.searchsorted(np.sort(b), cutoff - a)
    p = min(1.0, 2 * hits.sum() / 2 ** len(x))
    boot = np.random.default_rng(seed).choice(x, (draws, len(x))).mean(1)
    return x.mean(), p, np.quantile(boot, [0.025, 0.975])


def positive(r):
    r = np.asarray(r, float)
    if not np.isfinite(r).all():
        raise ValueError("Nonfinite prediction")
    return np.maximum(r, FLOOR)


def temper(r, t):
    z = t * np.log(r)
    return fractions(np.exp(z - z.max(1, keepdims=True))) * r.sum(1, keepdims=True)


def _oof_section_curve(item, grid):
    component, counts, rates, ref = item
    c, r, p, keep = _validate_gain_inputs(counts, rates, ref)
    c = c[keep]
    r = np.where(r[keep] > 0, r[keep], FLOOR)
    c_row = c.sum(1)
    c_tot = float(c_row.sum())
    log_r = np.log(r)
    c_dot_logr = float((c * log_r).sum())
    c_dot_logp = float((c @ np.log(p)).sum())
    scores = []
    for t in grid:
        if t == 0.0:
            # Uniform q = 1 / G
            lse = np.log(r.shape[1])
            s = -c_tot * lse - c_dot_logp
            scores.append(s / c_tot)
        else:
            z = t * log_r
            zm = z.max(axis=1, keepdims=True)
            exp_z = np.exp(z - zm)
            if (exp_z == 0).any():
                scores.append(gain(c, temper(r, t), p)[0])
            else:
                lse = zm[:, 0] + np.log(exp_z.sum(axis=1))
                scores.append((t * c_dot_logr - float((c_row * lse).sum()) - c_dot_logp) / c_tot)
    return component, scores


def parallel(fn, items):
    items = list(items)
    if len(items) <= 4:
        return [fn(it) for it in items]
    with ThreadPoolExecutor(max_workers=min(8, len(items))) as ex:
        return list(ex.map(fn, items))


def oof_curves(oof, grid):
    # Each item contains a complete held section for one seed.
    return parallel(lambda it: _oof_section_curve(it, grid), oof)


def pick_temperature(curve, grid):
    # The lowest exponent wins ties.
    curve = np.asarray(curve, float)
    if not np.isfinite(curve).all():
        raise ValueError("Nonfinite calibration curve")
    return grid[int(np.flatnonzero(curve >= curve.max() - 1e-12)[0])]


def select_temperature(curves, grid):
    values = defaultdict(list)
    for component, scores in curves:
        values[component].append(scores)
    if len(values) < 3:
        raise ValueError("Insufficient OOF components")
    curve = np.mean([np.mean(v, 0) for v in values.values()], 0)
    return pick_temperature(curve, grid), curve.tolist()


def fit_oof_temperature(oof, grid):
    return select_temperature(oof_curves(oof, grid), grid)


def expression_bins(p):
    return np.array_split(np.argsort(p, kind="stable"), max(1, len(p) // 8))


def section_scores(c, r, p, units, share, cfg, seed, t):
    keep = c.sum(1) > 0
    c, r, units, share = c[keep], r[keep], units[keep], share[keep]
    groups = expression_bins(p)
    calibrated = temper(r, t)
    full = calibrated.sum(1) / share, units[:, 2]
    s = evaluate(c, calibrated, p, groups, units[:, :2], full, seed)
    s["D_source_binned_linear"] = s.pop("D")
    s["full_CP_panel_share_ridge"] = s.pop("full")
    s["G_T1"], s["equal_T1"] = gain(c, r, p)
    s["raw_r"] = pearson(np.log1p(r), np.log1p(c))
    s["floor_fraction"] = float((r == FLOOR).mean())
    s["delta_G_spatial"] = s["G"] - s["shuffle"][0]
    const = np.broadcast_to(fractions(calibrated).mean(0), c.shape)
    s["G_const"] = gain(c, const, p)[0]
    s["delta_G_vs_const"] = s["G"] - s["G_const"]
    maps = [np.log1p(1e4 * fractions(a)) for a in (calibrated, c)]
    s["programs"] = covariance(*maps, cfg["programs"], cfg["pairs"])
    return s


# exp() stays normal above -708. Below this the reference handles underflow to zero.
MIN_EXPONENT = -700.0


# Mean ratio of size to spread per gene. Standardizing amplifies the last-bit differences
# between math libraries by this factor, so above the limit only the reference is exact.
# The separable control reaches it: its composition is constant up to float32 rounding.
MAX_CONDITION = 200.0


class Scorer:
    """Torch float64 scoring of one section at a time against one source reference.

    Counts and predictions are device tensors. Peak scratch is about 12 float64 copies of
    one section (4,981 spots x 1,321 genes: 0.6 GB). Each call syncs a few times only.
    """

    fallbacks = 0  # Sections handed to NumPy, over all instances. Slow when large.

    def __init__(self, p, cfg, device):
        from itertools import combinations

        self.p, self.cfg = np.asarray(p, float), cfg
        self.valid = bool(
            np.isfinite(self.p).all()
            and (self.p > 0).all()
            and np.isclose(self.p.sum(), 1)
        )

        def put(a, dtype=torch.float64):
            return torch.as_tensor(np.asarray(a), device=device, dtype=dtype)

        self.put = put
        self.P = put(self.p)
        groups = expression_bins(self.p)
        self.sizes = put([len(g) for g in groups])
        self.valid &= min(len(g) for g in groups) > 1
        member = np.zeros((len(self.p), len(groups)))
        for k, g in enumerate(groups):
            member[g, k] = 1
        self.member = put(member)
        pairs = {k: list(combinations(g, 2)) for k, g in cfg["programs"].items()}
        pairs["near_identical"] = cfg["pairs"]
        self.pairs = {k: put(np.array(v).T, torch.long) for k, v in pairs.items()}

    def _safe(self, c, r, t):
        """Whether the inputs are valid and no tempered rate can underflow."""
        if not self.valid or c.shape != r.shape or c.shape[1:] != self.P.shape:
            return False
        if not c.numel():
            return False
        c_lo, c_hi, r_lo, r_hi = torch.stack(
            [a.double() for x in (c, r) for a in x.aminmax()]
        ).tolist()
        # NaN fails every comparison.
        return (
            0 <= c_lo <= c_hi < np.inf
            and c_hi > 0
            and 0 < r_lo <= r_hi < np.inf
            and -t * (np.log(r_hi) - np.log(r_lo)) > MIN_EXPONENT
        )

    def curve(self, component, c, r):
        """_oof_section_curve on the device. Zero-count rows have zero weight."""
        grid = self.cfg["grid"]
        if not self._safe(c, r, max(grid)):
            Scorer.fallbacks += 1
            item = component, c.cpu().numpy(), r.cpu().numpy(), self.p
            return _oof_section_curve(item, grid)
        c = c.double()
        log_r = r.double().log()
        rows = c.sum(1)
        total = rows.sum()
        dot_r = (c * log_r).sum()
        dot_p = c.sum(0) @ self.P.log()
        top = log_r.amax(1, True)
        scores = []
        for t in grid:
            if t == 0:
                scores.append((-total * np.log(c.shape[1]) - dot_p) / total)
                continue
            peak = t * top
            lse = peak[:, 0] + (t * log_r).sub_(peak).exp_().sum(1).log_()
            scores.append((t * dot_r - rows @ lse - dot_p) / total)
        return component, torch.stack(scores).tolist()

    def section_scores(self, c, log_c, r, units, share, seeds, t, basis=None):
        """section_scores for several seeds that share one prediction.

        log_c is NumPy's float32 log1p of c, since raw_r uses it and libraries differ by an ulp.
        basis is linear_basis of the tissue covariates on the rows with counts.
        """

        def fallback(c=c, r=r):  # Bound before zero-count rows are dropped.
            Scorer.fallbacks += 1
            a, b = c.cpu().numpy(), r.cpu().numpy()
            return [
                section_scores(a, b, self.p, units, share, self.cfg, s, t)
                for s in seeds
            ]

        if not self._safe(c, r, t):
            return fallback()
        keep = c.sum(1) > 0
        kept = keep.cpu().numpy()
        if basis is None:
            basis = linear_basis(units[kept, :2])
        obs_full = units[kept, 2]
        if not kept.all():
            c, log_c, r = c[keep], log_c[keep], r[keep]
        n, genes = c.shape
        C, R = c.double(), r.double()
        mass = C.sum(1, True)
        total = mass.sum()

        def ratio(rates):
            z = (rates / rates.sum(1, True)).div_(self.P).log_()
            return z.masked_fill_(z.abs() < 5e-16, 0)

        def gain(z):
            s = (C * z).sum(1)
            return [s.sum() / total, (s / mass[:, 0]).mean()]

        z = R.log().mul_(t)
        z = z.sub_(z.amax(1, True)).exp_()
        cal = z.div_(z.sum(1, True)).mul_(R.sum(1, True))
        del z
        row_sum = cal.sum(1, True)
        pred_full = row_sum / self.put(share[kept])[:, None]
        obs_full = self.put(obs_full)[:, None]
        invalid = (pred_full <= 0).any() | (obs_full < mass).any() | (cal <= 0).any()
        if invalid.item():
            return fallback()

        condition = []

        def standard(x):
            size = x.abs().amax(0)
            x = x - x.mean(0)
            norm = x.norm(dim=0)
            spread = norm / n**0.5
            # Constant genes score zero on both paths. Between rounding noise and the
            # 1e-9 cutoff either path may land on either side.
            constant = spread <= 1e-13 * size.clamp_min(1e-3)
            ratio = torch.where(constant, 0, size / spread)
            condition.append(ratio.mean())
            return x.div_(torch.where(spread > 1e-9, norm, torch.inf))

        out = {}
        u, v = standard(cal.log1p()), standard(C.log1p())
        out["raw"] = (u * v).sum(0).mean()
        B = self.put(basis)
        u, v = u - B @ (B.T @ u), v - B @ (B.T @ v)
        diag = (u * v).sum(0) @ self.member
        cross = ((u @ self.member) * (v @ self.member)).sum(0)
        out["correct"] = diag.sum() / genes
        out["wrong"] = ((cross - diag) / (self.sizes - 1)).sum() / genes
        del u, v
        q = cal / row_sum
        maps = [(1e4 * q).log1p_(), (1e4 * (C / mass)).log1p_()]
        out["panel"] = (standard(maps[0]) * standard(maps[1])).sum(0).mean()
        for side, a in zip(("pred", "obs"), maps):
            a = a - a.mean(0)
            for name, (i, j) in self.pairs.items():
                x, y = a[:, i], a[:, j]
                out[name, side, "cov"] = (x * y).mean()
                out[name, side, "contrast"] = (x - y).square_().mean()
        del maps, a
        full = [
            standard((1e4 * a).div_(b).log1p_())
            for a, b in ((cal, pred_full), (C, obs_full))
        ]
        out["full"] = (full[0] * full[1]).sum(0).mean()
        del full
        out["raw_r"] = (standard(R.log1p()) * standard(log_c.double())).sum(0).mean()
        out["floor"] = (R == FLOOR).double().mean()
        out["const"] = gain(ratio(q.mean(0, True)))[0]
        out["ref"], out["ref_equal"] = gain(ratio(self.P[None]))
        out["G_T1"], out["equal_T1"] = gain(ratio(R))
        z = ratio(cal)
        out["G"], out["equal"] = gain(z)
        for s in seeds:
            # A two-dimensional array takes the same path as permuting the rates.
            order = np.random.default_rng(s).permutation(np.arange(n)[:, None])[:, 0]
            # Rows are normalized separately, so permute the log ratios.
            shuffled = z[self.put(order, torch.long)]
            out["shuffle", s], out["shuffle_equal", s] = gain(shuffled)
        out["condition"] = torch.stack(condition).max()
        a = dict(zip(out, torch.stack(list(out.values())).tolist()))
        if not a["condition"] <= MAX_CONDITION:
            return fallback()
        return [
            dict(
                correct=a["correct"],
                wrong=a["wrong"],
                G=a["G"],
                equal=a["equal"],
                spots=n,
                raw=a["raw"],
                panel=a["panel"],
                constant=(a["ref"], a["ref_equal"]),
                shuffle=(a["shuffle", s], a["shuffle_equal", s]),
                D_source_binned_linear=a["correct"] - a["wrong"],
                full_CP_panel_share_ridge=a["full"],
                G_T1=a["G_T1"],
                equal_T1=a["equal_T1"],
                raw_r=a["raw_r"],
                floor_fraction=a["floor"],
                delta_G_spatial=a["G"] - a["shuffle", s],
                G_const=a["const"],
                delta_G_vs_const=a["G"] - a["const"],
                programs={
                    name: {
                        side: {k: a[name, side, k] for k in ("cov", "contrast")}
                        for side in ("pred", "obs")
                    }
                    for name in self.pairs
                },
            )
            for s in seeds
        ]
