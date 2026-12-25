"""Frozen-feature estimators. Inputs are floating torch matrices."""

import torch
from torch import nn
from torch.nn import functional as F


def stats(c):
    p = c.sum(0) + 0.5
    p = p / p.sum()
    mu = c.sum(1, True) * p
    # In-place on own temporaries: two count-sized buffers at peak, same bits.
    excess = (c - mu).square_().sub_(mu).sum(0)
    phi = (excess / mu.square_().sum(0).clamp_min(1)).clamp_min(0)
    return p, (0.8 * phi + 0.2 * phi.mean()).clamp_min(1e-5)


def target(c, kind, sections, params, eps=0.5):
    p, phi = params
    t = c.sum(1, True)
    if kind == "raw":
        return c.log1p()
    if kind == "centered":
        z = c.log1p()
        _, ids, counts = torch.unique(sections, return_inverse=True, return_counts=True)
        sums = z.new_zeros(len(counts), z.shape[1]).index_add_(0, ids, z)
        return z.sub_((sums / counts[:, None])[ids])
    if kind == "cp":
        return (1e4 * c).div_(t.clamp_min(1)).log1p_()
    if kind == "clr":
        z = (c + eps).log_()
        return z.sub_(z.mean(1, True))
    if kind == "pearson":
        mu = t * p
        sd = mu.square().mul_(phi).add_(mu).clamp_min_(1e-6).sqrt_()
        return torch.sub(c, mu, out=mu).div_(sd)
    raise ValueError(kind)


def decode(z, kind, c, eps=0.5):
    mass = c.sum(1).mean()
    if kind == "centered":
        z = z + c.log1p().mean(0)
    if kind == "pearson":
        p, phi = stats(c)
        mu = mass * p
        return (mu + z * (mu + phi * mu.square()).sqrt()).clamp_min(0.001)
    if kind == "clr":
        return ((mass + eps * c.shape[1]) * z.softmax(1) - eps).clamp_min(0.001)
    r = z.clamp(max=20).expm1_().clamp_min_(0.001)
    return mass * F.normalize(r, p=1) if kind == "cp" else r


CHUNK = 4096


def ridge_fit(x, y, rows=None):
    # y is already restricted to rows. Only gather one feature block at a time.
    if rows is None:
        rows = torch.arange(len(x), device=x.device)
    d = x.shape[1]
    gram, cross = x.new_zeros(d, d), x.new_zeros(d, y.shape[1])
    xm, ym = x.new_zeros(d), y.mean(0)
    for ix in rows.split(CHUNK):
        xm += x[ix].sum(0) / len(rows)
    for ix, b in zip(rows.split(CHUNK), y.split(CHUNK), strict=True):
        a = x[ix] - xm
        gram.addmm_(a.T, a)
        cross.addmm_(a.T, b - ym)
    return xm, ym, gram, cross


def ridge_predict(params, query, alpha, rows=None):
    xm, ym, gram, cross = params
    system = gram.clone()
    system.diagonal().add_(alpha)
    weights = torch.linalg.solve(system, cross)
    if rows is None:
        rows = torch.arange(len(query), device=query.device)
    return torch.cat([(query[ix] - xm) @ weights + ym for ix in rows.split(CHUNK)])


def ridge(x, y, query, alpha):
    return ridge_predict(ridge_fit(x, y), query, alpha)


def ridge_cv(
    x,
    c,
    query,
    component,
    section,
    kind,
    eps=0.5,
    grid=(1.0, 100.0, 10000.0),
    audit=None,
):
    ids = component.unique()
    if len(ids) < 2:
        raise ValueError("Need two source components")
    scores = []
    for held in torch.tensor_split(ids, min(3, len(ids))):
        mask = torch.isin(component, held)
        tr, val = [a.nonzero().flatten() for a in (~mask, mask)]
        source = c[tr]
        params = stats(source)
        y = target(source, kind, section[tr], params, eps)
        del source
        truth = target(c[val], kind, section[val], params, eps)
        fit_stats = ridge_fit(x, y, tr)
        scores.append(
            torch.stack(
                [
                    (ridge_predict(fit_stats, x, a, val) - truth).square().mean()
                    for a in grid
                ]
            )
        )
        # Otherwise these overlap the next split's copies.
        del y, truth, fit_stats
        if audit is not None:
            audit.append(held.tolist())
    alpha = grid[int(torch.stack(scores).mean(0).argmin())]
    z = ridge(x, target(c, kind, section, stats(c), eps), query, alpha)
    return z, decode(z, kind, c, eps), alpha


def controls(x, c, query, tissue, h):
    p, _ = stats(c)
    total = (
        ridge(x, c.sum(1, True).log1p(), query, 100.0)
        .clamp(max=20)
        .expm1()
        .clamp_min(0.001)
    )

    def repeat(a):
        return a.reshape(-1, 1).clamp_min(0.001).expand(-1, len(p))

    return dict(
        tissue=repeat(tissue),
        hematoxylin=repeat(h),
        total=repeat(total),
        separable=total * p,
    )


def posthoc(r, offset=None):
    log = r.log1p()
    common = (log - (log.mean(0) if offset is None else offset)).mean(1, True)
    rates = (log - common).clamp_(max=20).expm1_().clamp_min_(0.001)
    return F.normalize(r, p=1), rates


def count_loss(logits, c, kind, phi=None):
    t = c.sum(1)
    logq = logits.log_softmax(1)
    conditional = -(c * logq).sum(1)
    if kind == "mult":
        return conditional.mean()
    if kind == "equal":
        return (conditional / t.clamp_min(1)).sum() / (t > 0).sum().clamp_min(1)
    logmu = t.clamp_min(1).log()[:, None] + logq
    if kind == "poisson":
        loss = logmu.exp() - c * logmu
    elif kind == "nb":
        k = 1 / phi
        loss = (c + k) * F.softplus(logmu - k.log()) - c * logmu
    else:
        raise ValueError(kind)
    return (loss.sum(1) * (t > 0)).mean()


class Head(nn.Module):
    def __init__(self, d, g, mode="none", width=256):
        super().__init__()
        self.mode = mode
        self.body = nn.Sequential(nn.Linear(d, width), nn.GELU())
        self.genes = nn.Linear(width, g)
        if mode == "separate":
            self.mass = nn.Sequential(
                nn.Linear(d, width), nn.GELU(), nn.Linear(width, 1)
            )
        elif mode in ("shared", "detached"):
            self.mass = nn.Linear(width, 1)
        elif mode != "none":
            raise ValueError(mode)

    def forward(self, x):
        h = self.body(x)
        z = self.genes(h)
        if self.mode == "none":
            return z, None
        a = (
            x
            if self.mode == "separate"
            else h.detach()
            if self.mode == "detached"
            else h
        )
        return z, self.mass(a).clamp(-15, 15).exp()


def negative_mask(c, kind, pathway=None):
    g = c.shape[1]
    mask = torch.ones(g, g, dtype=torch.bool, device=c.device)
    if kind == "matched":
        rank = c.mean(0).argsort().argsort()
        mask = (rank[:, None] - rank).abs() <= max(1, g // 10)
    elif kind == "pathway":
        mask = ~pathway.bool()
    elif kind == "random":
        mask = torch.rand(g, g, device=c.device) < min(
            1.0, 2 * max(1, g // 10) / (g - 1)
        )
    elif kind != "positive":
        raise ValueError(kind)
    return mask.fill_diagonal_(True)


def auxiliary(q, c, mask, positive, orth):
    def unit(a):
        return F.normalize(a - a.mean(0), dim=0)

    u, v = unit((1e4 * q).log1p()), unit((1e4 * F.normalize(c, p=1)).log1p())
    penalty = q.new_zeros(())
    if orth:
        common = unit(c.sum(1, True).log1p()).detach()
        penalty = (common.T @ u).square().mean()
    if mask is None:
        return penalty
    if positive:
        return penalty + 1 - (u * v).sum(0).mean()
    logits = (v.T @ u / 0.1).masked_fill(~mask, -torch.inf)
    return penalty + F.cross_entropy(logits, torch.arange(len(mask), device=q.device))


def fit(
    x,
    c,
    query,
    kind,
    steps,
    seed=0,
    mode="none",
    contrast=None,
    orth=False,
    pathway=None,
    batch=512,
    visible=None,
):
    torch.manual_seed(seed)
    if visible is not None:
        if kind not in ("mult", "equal") or contrast or orth or mode != "none":
            raise ValueError("Masked training requires conditional composition only")
        c = c.masked_fill(~visible, 0)
    net = Head(x.shape[1], c.shape[1], mode).to(x)
    opt = torch.optim.AdamW(net.parameters(), lr=0.002)
    phi = stats(c)[1] if kind == "nb" else None
    mask = negative_mask(c, contrast, pathway) if contrast else None
    rng = torch.Generator(device=x.device).manual_seed(seed)
    scale = c.sum(1).mean().clamp_min(1)
    for _ in range(steps):
        i = torch.randint(len(x), (batch,), generator=rng, device=x.device)
        z, mass = net(x[i])
        y = c[i]
        if visible is not None:
            z = z.masked_fill(~visible[i], -1e9)
        if kind in ("raw", "cp"):
            loss = F.mse_loss(z, target(y, kind, None, (None, None)))
        else:
            loss = count_loss(z, y, kind, phi) / (1 if kind == "equal" else scale)
            if mass is not None:
                loss = loss + (mass - y.sum(1, True) * mass.log()).mean() / scale
            if orth or contrast:
                loss = loss + 0.1 * auxiliary(
                    z.softmax(1), y, mask, contrast == "positive", orth
                )
        opt.zero_grad()
        loss.backward()
        opt.step()
    with torch.no_grad():
        z, mass = net(query)
        if kind in ("raw", "cp"):
            return decode(z, kind, c)
        return z.softmax(1).mul_(scale if mass is None else mass)


class ProjectionHead(nn.Module):
    def __init__(self, d):
        super().__init__()
        self.proj = nn.Linear(d, 256)
        self.block = nn.Sequential(nn.GELU(), nn.Linear(256, 256), nn.Dropout(0.1))
        self.norm = nn.LayerNorm(256)

    def forward(self, x):
        h = self.proj(x)
        return F.normalize(self.norm(h + self.block(h)))


def bleep_loss(a, b, temperature=0.1):
    logits = (a @ b.T) / temperature
    targets = ((a @ a.T + b @ b.T) / (2 * temperature)).softmax(1).detach()
    return (F.cross_entropy(logits, targets) + F.cross_entropy(logits.T, targets.T)) / 2


def retrieve(x, c, donors, allowed, query, steps=0, k=10, seed=0, batch=256):
    keep = torch.as_tensor([d in allowed for d in donors], device=x.device)
    if not keep.all():
        x, c = x[keep], c[keep]
    if not len(x):
        raise ValueError("Empty source bank")
    torch.manual_seed(seed)
    if steps:
        image, rna = ProjectionHead(x.shape[1]).to(x), ProjectionHead(c.shape[1]).to(x)
        opt = torch.optim.AdamW([*image.parameters(), *rna.parameters()], lr=0.001)
        for _ in range(steps):
            i = torch.randint(len(x), (batch,), device=x.device)
            loss = bleep_loss(image(x[i]), rna(c[i].log1p()))
            opt.zero_grad()
            loss.backward()
            opt.step()
        image.eval()
    with torch.no_grad():
        project = image if steps else F.normalize
        bank = x.new_empty(len(x), 256 if steps else x.shape[1])
        for dst, src in zip(bank.split(CHUNK), x.split(CHUNK)):
            dst.copy_(project(src))
        out = []
        for a in query.split(256):
            q = project(a)
            scores = q.new_empty(len(q), 0)
            indices = scores.long()
            for start in range(0, len(x), 32768):
                sim = q @ bank[start : start + 32768].T
                vals, idx = sim.topk(min(k, sim.shape[1]))
                scores, order = torch.cat((scores, vals), 1).topk(
                    min(k, start + sim.shape[1])
                )
                indices = torch.cat((indices, idx + start), 1).gather(1, order)
            out.append(c[indices].mean(1))
        return torch.cat(out).clamp_min(0.001)
