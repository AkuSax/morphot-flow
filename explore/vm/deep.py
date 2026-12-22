"""H18: stronger public models. Both networks start at the ridge solution and train on all genes at once, missing genes masked.

python deep.py mlp  X FEATURES BASIS OUT              five folds: tune inside the training part, then train and predict
python deep.py lora X FEATURES BASIS OUT FOLD         the same for low-rank adapters on every block of UNI2-h
python deep.py test                                   loss, score and ridge optimum against plain NumPy

Nothing from a held-out fold is used: the ridge penalty, the width, dropout, learning rate and length are chosen on studies inside the
training part of the same fold. Zero training steps is always a candidate, so a network can never be forced to be worse than ridge.
FEATURES are the raw 3,072 numbers of embed.py or their 512 components from export.py; BASIS is features/uni2h_56/basis.npz (images only), so inputs equal the ones ridge sees.
Targets are standardized inside a section and predictions are centred inside a section, as in ladder.py. Each gene has one weight, its mean
split-half reliability over the training sections, so the ridge solution is the optimum of the linear part.
"""
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
import torch
from scipy import sparse

DEV = "cuda" if torch.cuda.is_available() else "cpu"
N_FOLD, ALPHAS = 5, 10.0 ** np.arange(1, 9)
GRID = [dict(width=w, drop=d, lr=lr, wd=.05, epochs=e) for w in (256, 1024) for d in (.2, .5) for lr in (3e-4, 1e-3) for e in (3, 10, 25)]
LORA_LR, LORA_EPOCHS, TUNE_EPOCHS = (3e-5, 1e-4, 3e-4), 2.0, .5
F = torch.float32


def scale(Y):
    return np.log1p(100 * Y / np.maximum(Y.sum(1, keepdims=True), 1)).astype(np.float32)


def info(X):
    return {p.stem: json.loads((Path(X) / f"{p.stem}.json").read_text()) for p in sorted(Path(X).glob("*.done"))
            if p.stem.startswith(("TENX", "NCBI"))}


def units(I):
    """Groups of studies that may share donors: 10x datasets of one organ count as one."""
    unit = {}
    for i, d in I.items():
        unit.setdefault(f"10x|{d['organ']}" if i.startswith("TENX") else d["study"], set()).add(d["study"])
    groups = []
    for g in unit.values():
        hit = [x for x in groups if x & g]
        groups = [x for x in groups if not x & g] + [set().union(g, *hit)]
    return sorted(groups, key=lambda g: sorted(g)[0])


def folds(I, n=N_FOLD, seed=0):
    """{study: fold}. Units stay whole; the biggest go first, each to the emptiest fold."""
    groups, size, out = units(I), [0] * n, {}
    for k in sorted(np.random.default_rng(seed).permutation(len(groups)), key=lambda k: -len(groups[k])):
        f = int(np.argmin(size))
        size[f] += len(groups[k])
        out.update({u: f for u in groups[k]})
    return out


def corr(P, T):
    P, T = P - P.mean(0), T - T.mean(0)
    d = (P.pow(2).sum(0) * T.pow(2).sum(0)).sqrt()
    return torch.where(d > 1e-9, (P * T).sum(0) / d.clamp_min(1e-9), torch.zeros_like(d))


def section(X, i, k):
    """Standardized targets, split halves and gene weights (split-half reliability) of the spread cells."""
    z = np.load(Path(X) / f"{i}.cells.npz")
    keep = np.flatnonzero(~z["dense"])
    Y = sparse.load_npz(Path(X) / f"{i}.counts.npz")[keep].toarray()
    B = np.random.default_rng(k).binomial(Y, 0.5)       # same split as home.section
    y, b, c = (torch.tensor(scale(v), device=DEV) for v in (Y, B, Y - B))
    rel = corr(b, c)
    y = y - y.mean(0)
    y = y / y.pow(2).mean(0).sqrt().clamp_min(1e-6)
    return dict(id=i, keep=keep, um=z["um"][keep], genes=[str(g) for g in z["genes"]], y=y.half(), B=b.half(), C=c.half(), rel=rel)


def attach(S, names):
    at = {g: j for j, g in enumerate(names)}
    for s in S:
        have = [j for j, g in enumerate(s["genes"]) if g in at]
        s["mine"], s["col"] = torch.tensor(have, device=DEV), torch.tensor([at[s["genes"][j]] for j in have], device=DEV)


def gene_weights(S, names):
    """One weight per gene, and the constant that turns the summed loss into a mean."""
    w, n = torch.zeros(len(names), device=DEV), torch.zeros(len(names), device=DEV)
    for s in S:
        w[s["col"]] += s["rel"][s["mine"]].float().clamp(0, 1)
        n[s["col"]] += 1
    return w / n.clamp_min(1), float((w / len(S)).sum())


def loss_of(P, s, rows, w):
    """Weighted squared error of one section's cells, both sides centred on these cells (hence n / (n - 1))."""
    p, t = P[:, s["col"]], s["y"][rows][:, s["mine"]].float()
    e = (p - p.mean(0)) - (t - t.mean(0))
    return (w[s["col"]] * e.pow(2)).sum() * len(rows) / (len(rows) - 1)


def ridge(S, Z, names, alpha):
    """Ridge weights per gene on the sections that measured it: components x genes."""
    D = Z[S[0]["id"]].shape[1]
    W, groups = torch.zeros(D, len(names), device=DEV), {}
    for j, g in enumerate(names):
        groups.setdefault(tuple(k for k, s in enumerate(S) if g in s["set"]), []).append(j)
    stats = []
    for s in S:
        z = Z[s["id"]].double()
        z = z - z.mean(0)
        c = torch.zeros(D, len(names), device=DEV, dtype=torch.float64)
        c[:, s["col"]] = z.T @ s["y"][:, s["mine"]].double()
        stats.append((z.T @ z, c))
    for who, js in groups.items():
        if who:
            A = sum(stats[k][0] for k in who) + alpha * torch.eye(D, device=DEV, dtype=torch.float64)
            W[:, js] = torch.linalg.solve(A, sum(stats[k][1][:, js] for k in who)).float()
    return W


def score(P, s, min_rel=.10):
    """Noise-corrected r over whole sections, mean over reliable genes. Used only for choices inside the training part."""
    rel = s["rel"][s["mine"]]
    ok = rel >= min_rel
    if ok.sum() < 15:
        return None
    p = P[:, s["col"][ok]].float()
    r = (corr(p, s["B"][:, s["mine"][ok]].float()) + corr(p, s["C"][:, s["mine"][ok]].float())) / 2 / rel[ok].sqrt()
    return float(r.mean())


def study_mean(v, I):
    t = {}
    for i, x in v.items():
        if x is not None:
            t.setdefault(I[i]["study"], []).append(x)
    return float(np.mean([np.mean(x) for x in t.values()]))


def split(I, fold, inner):
    """Training and test sections. inner: whole units from inside the training part, at least four units and five studies, instead of the fold."""
    f = folds(I)
    test, train = [i for i in I if f[I[i]["study"]] == fold], [i for i in I if f[I[i]["study"]] != fold]
    if inner:
        groups, pick = [g for g in units({i: I[i] for i in train}) if len(g) <= 3], []
        for k in np.random.default_rng(100 + fold).permutation(len(groups)):
            if len(pick) < 4 or sum(len(g) for g in pick) < 5:
                pick.append(groups[k])
        out = set().union(*pick)
        test, train = [i for i in train if I[i]["study"] in out], [i for i in train if I[i]["study"] not in out]
    return train, test


def prepare(X, feats, basis, train, test):
    b = np.load(basis)
    m, sd, V = (torch.tensor(b[k], device=DEV, dtype=F) for k in ("mean", "sd", "V"))
    ids = sorted(p.stem for p in Path(X).glob("*.done") if p.stem.startswith(("TENX", "NCBI")))
    S = {i: section(X, i, ids.index(i)) for i in train + test}
    names = sorted({g for i in train for g in S[i]["genes"]})
    attach(S.values(), names)
    for s in S.values():
        s["set"] = set(s["genes"])
    raw = lambda i: torch.tensor(np.load(Path(feats) / f"{i}.npy")[S[i]["keep"]].astype(np.float32), device=DEV)
    Z = {i: z if z.shape[1] == V.shape[1] else (z - m) / sd @ V for i, z in ((i, raw(i)) for i in train + test)}
    return S, Z, names, (m, sd, V)


# ---------- small network on frozen features ----------
class Net(torch.nn.Module):
    def __init__(self, W, width, drop):
        super().__init__()
        self.skip = torch.nn.Parameter(W.clone())
        self.scale = torch.nn.Parameter(torch.ones(1), requires_grad=False)
        D, G = W.shape
        self.body = torch.nn.Sequential(torch.nn.Linear(D, width), torch.nn.GELU(), torch.nn.Dropout(drop), torch.nn.Linear(width, width), torch.nn.GELU(),
                                        torch.nn.Dropout(drop), torch.nn.Linear(width, G, bias=False))
        torch.nn.init.zeros_(self.body[-1].weight)

    def forward(self, z):
        return z @ self.skip + self.body(z / self.scale)


def fit_mlp(S, Z, names, train, cfg, W0, alpha):
    torch.manual_seed(0)
    rng, T = np.random.default_rng(0), [S[i] for i in train]
    net = Net(W0, cfg["width"], cfg["drop"]).to(DEV)
    net.scale.data = torch.cat([Z[i][::50] for i in train]).std(0).clamp_min(1e-3).mean().view(1)
    N, (gw, c) = sum(len(s["y"]) for s in T), gene_weights(T, names)
    opt = torch.optim.AdamW([dict(params=[net.skip], weight_decay=0), dict(params=net.body.parameters(), weight_decay=cfg["wd"])], lr=cfg["lr"])
    m, per = 64, 8
    steps = cfg["epochs"] * (sum(len(s["y"]) // m for s in T) // per)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, [cfg["lr"] * .1, cfg["lr"]], total_steps=steps, pct_start=.1)
    for _ in range(cfg["epochs"]):
        net.train()
        todo = [(j, r) for j, s in enumerate(T) for r in torch.tensor(rng.permutation(len(s["y"])), device=DEV).split(m) if len(r) == m]
        order = rng.permutation(len(todo))
        for a in range(0, len(order) - per + 1, per):
            part = [todo[q] for q in order[a:a + per]]
            P = net(torch.cat([Z[T[j]["id"]][r] for j, r in part])).split(m)
            loss = sum(loss_of(p, T[j], r, gw) for p, (j, r) in zip(P, part)) / (m * per * c) + alpha / N * (gw * net.skip.pow(2).sum(0)).sum() / c
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0)
            opt.step(), sch.step()
    return net.eval()


@torch.no_grad()
def predict(net, z):
    net.eval()
    return torch.cat([net(x) for x in z.split(2000)])


def choose_alpha(S, Z, names, train, val, I):
    """The ridge penalty with the best validation score."""
    r = [study_mean({i: score(Z[i] @ W, S[i]) for i in val}, I) for W in (ridge([S[j] for j in train], Z, names, a) for a in ALPHAS)]
    return float(ALPHAS[int(np.argmax(r))]), r


def save(out, S, test, P, **more):
    """Predictions for the spread cells, in the order of cells.npz, for the genes the section shares with training."""
    out.mkdir(parents=True, exist_ok=True)
    for i in test:
        s = S[i]
        np.savez(out / f"{i}.npz", P=P[i][:, s["col"]].half().cpu().numpy(), genes=np.array([s["genes"][j] for j in s["mine"].tolist()]), **more)


def mlp(X, feats, basis, out):
    I, out = info(X), Path(out)
    for f in range(N_FOLD):
        if (out / f"mlp_fold{f}.json").exists():         # finished before a spot machine was lost
            continue
        train, val = split(I, f, True)
        S, Z, names, _ = prepare(X, feats, basis, train, val)
        alpha, path = choose_alpha(S, Z, names, train, val, I)
        W0, log = ridge([S[j] for j in train], Z, names, alpha), [dict(epochs=0, r=max(path))]
        for cfg in GRID:
            net = fit_mlp(S, Z, names, train, cfg, W0, alpha)
            log.append(dict(cfg, r=study_mean({i: score(predict(net, Z[i]), S[i]) for i in val}, I)))
        best = max(log, key=lambda d: d["r"])
        print("fold", f, "tuned on", len(train), "sections, validated on", len(val), "alpha", alpha, "ridge", round(log[0]["r"], 4), "best", best, flush=True)
        train, test = split(I, f, False)
        S, Z, names, _ = prepare(X, feats, basis, train, test)
        W0 = ridge([S[j] for j in train], Z, names, alpha)
        net = fit_mlp(S, Z, names, train, best, W0, alpha) if best["epochs"] else None
        save(out / "ridge", S, test, {i: Z[i] @ W0 for i in test}, fold=f, alpha=alpha)
        save(out / "mlp", S, test, {i: predict(net, Z[i]) if net else Z[i] @ W0 for i in test}, fold=f, alpha=alpha)
        (out / f"mlp_fold{f}.json").write_text(json.dumps(dict(fold=f, alpha=alpha, ridge_path=path, best=best, log=log, val=val, train=train, test=test)))
        del S, Z, net, W0
        torch.cuda.empty_cache()


# ---------- low-rank adapters ----------
class LoRA(torch.nn.Module):
    def __init__(self, base, r=16):
        super().__init__()
        self.base = base
        self.a = torch.nn.Parameter(torch.randn(base.in_features, r) / math.sqrt(base.in_features))
        self.b = torch.nn.Parameter(torch.zeros(r, base.out_features))

    def forward(self, x):
        return self.base(x) + x @ self.a @ self.b


HED = torch.tensor([[.65, .70, .29], [.07, .99, .11], [.27, .57, .78]])


def augment(x, sigma=.06):
    """x: cells of one section, N x H x W x 3 uint8. One flip or turn and one small stain change for the group."""
    k = int(torch.randint(8, (1,)))
    if k & 1:
        x = x.flip(1)
    if k & 2:
        x = x.flip(2)
    if k & 4:
        x = x.transpose(1, 2)
    M = HED.to(x.device)
    od = -torch.log((x.float() + 1) / 256) @ torch.linalg.inv(M)
    od = od * (1 + sigma * torch.randn(3, device=x.device)) + sigma / 2 * torch.randn(3, device=x.device)
    return (256 * torch.exp(-od @ M) - 1).clamp(0, 255)


class Reader:
    """Batches of `per` groups of m cells of one section. One worker thread, so the order is fixed."""

    def __init__(self, T, crops, m, per, seed=0, skip=0):
        from concurrent.futures import ThreadPoolExecutor
        self.T, self.crops, self.m, self.per, self.rng, self.todo = T, crops, m, per, np.random.default_rng(seed), []
        for _ in range(skip):                           # batches a lost machine already used
            self.draw()
        self.ex, self.io = ThreadPoolExecutor(1), ThreadPoolExecutor(8)
        self.ahead = [self.ex.submit(self.make) for _ in range(6)]

    def draw(self):
        if len(self.todo) < self.per:
            m = self.m
            self.todo = [(j, np.sort(r)) for j, s in enumerate(self.T) for r in np.split(self.rng.permutation(len(s["keep"]))[: len(s["keep"]) // m * m], len(s["keep"]) // m)]
            self.rng.shuffle(self.todo)
        return [self.todo.pop() for _ in range(self.per)]

    def make(self):
        part = self.draw()
        read = lambda v: np.stack([self.crops[self.T[v[0]]["id"]][q] for q in self.T[v[0]]["keep"][v[1]]])
        return [(j, r, torch.from_numpy(x)) for (j, r), x in zip(part, self.io.map(read, part))]

    def next(self):
        self.ahead.append(self.ex.submit(self.make))
        return self.ahead.pop(0).result()

    def close(self):
        self.ex.shutdown(cancel_futures=True), self.io.shutdown()


class Tuner:
    """UNI2-h with adapters on every block and a linear head on the 512 HEST components."""

    def __init__(self, X, feats, basis, train, test, alpha=None, I=None, m=16, per=8):
        from embed import setup
        torch.manual_seed(0)
        torch.backends.cuda.matmul.allow_tf32 = True
        self.S, Z, self.names, (self.mean, self.sd, self.V) = prepare(X, feats, basis, train, test)
        self.T, self.test, self.m, self.per, self.I = [self.S[i] for i in train], test, m, per, I
        self.alpha, self.path = (alpha, None) if alpha else choose_alpha(self.S, Z, self.names, train, test, I)
        self.W0 = ridge(self.T, Z, self.names, self.alpha)
        self.N, (self.gw, self.c) = sum(len(s["y"]) for s in self.T), gene_weights(self.T, self.names)
        self.crops = {i: np.load(Path(X) / f"{i}.56.npy", mmap_mode="r") for i in train + test}
        self.net, self.run = setup("uni2h")
        for p in self.net.parameters():
            p.requires_grad_(False)
        for b in self.net.blocks:
            b.attn.qkv, b.attn.proj = LoRA(b.attn.qkv), LoRA(b.attn.proj)
            b.mlp.fc1, b.mlp.fc2 = LoRA(b.mlp.fc1), LoRA(b.mlp.fc2)
        self.net.cuda()
        self.ad = [p for p in self.net.parameters() if p.requires_grad]
        self.reset()

    def reset(self):
        torch.manual_seed(0)
        for q in self.net.modules():
            if isinstance(q, LoRA):
                q.a.data.normal_(0, 1 / math.sqrt(q.base.in_features)), q.b.data.zero_()
        self.head = torch.nn.Parameter(self.W0.clone())

    def features(self, x):
        with torch.autocast("cuda", torch.bfloat16):
            h = self.run(x)
        return (h.float() - self.mean) / self.sd @ self.V

    @torch.no_grad()
    def embed(self, i, rows):
        a = self.crops[i]
        return torch.cat([self.features(torch.from_numpy(np.stack([a[k] for k in r])).to(DEV)) for r in np.array_split(rows, max(1, math.ceil(len(rows) / 256)))])

    def check(self, n=1500):
        v = {}
        for i in self.test:
            s, k = self.S[i], np.sort(np.random.default_rng(5).permutation(len(self.S[i]["keep"]))[:n])
            t = torch.tensor(k, device=DEV)
            v[i] = score(self.embed(i, s["keep"][k]) @ self.head, dict(s, B=s["B"][t], C=s["C"][t]))
        return study_mean(v, self.I)

    def train(self, lr, epochs, plan=None, watch=0, keep=None, micro=None):
        """plan: epochs of the whole schedule; training stops after `epochs`, so short trials use the start of the real schedule.
        keep: path stem of two alternating checkpoints. micro: groups per backward pass; gradients add up to those of the whole batch."""
        self.reset()
        opt = torch.optim.AdamW([dict(params=self.ad, lr=lr, weight_decay=.01), dict(params=[self.head], lr=lr * .03, weight_decay=0)])
        size = self.m * self.per
        micro = micro or (4 if torch.cuda.get_device_properties(0).total_memory > 3e10 else 2)
        total, stop = int((plan or epochs) * self.N // size), int(epochs * self.N // size)
        sch = torch.optim.lr_scheduler.OneCycleLR(opt, [lr, lr * .03], total_steps=total, pct_start=.05)
        done = 0
        for f in sorted(keep.parent.glob(keep.name + ".*.pt"), key=lambda f: -f.stat().st_mtime) if keep else []:
            try:
                c = torch.load(f, map_location="cpu")
            except Exception:                           # cut off when the machine vanished
                continue
            if c["lr"] == lr and c["k"] > done:
                for p, v in zip(self.ad + [self.head], c["p"]):
                    p.data.copy_(v)
                opt.load_state_dict(c["opt"]), sch.load_state_dict(c["sch"])
                torch.set_rng_state(c["rng"]), torch.cuda.set_rng_state(c["cuda"])
                done = c["k"]
        print("start at step", done, "of", stop, flush=True)
        read = Reader(self.T, self.crops, self.m, self.per, skip=done)
        t0, log = time.time(), []
        for k in range(done + 1, stop + 1):
            part, loss = read.next(), 0.
            opt.zero_grad(set_to_none=True)
            for a in range(0, self.per, micro):
                some = part[a:a + micro]
                x = torch.cat([augment(b.to(DEV, non_blocking=True)) for _, _, b in some])
                P = (self.features(x) @ self.head).split(self.m)
                part_loss = sum(loss_of(p, self.T[j], torch.tensor(r, device=DEV), self.gw) for p, (j, r, _) in zip(P, some)) / (size * self.c)
                part_loss.backward()
                loss += part_loss.detach()
            (self.alpha / self.N * (self.gw * self.head.pow(2).sum(0)).sum() / self.c).backward()
            torch.nn.utils.clip_grad_norm_(self.ad, 1.0)
            opt.step(), sch.step()
            if k == 1 and not all(p.grad is not None for p in self.ad):
                raise ValueError("an adapter gets no gradient")
            if k % 200 == 0:
                print("lr", lr, "step", k, "of", stop, "loss", round(float(loss.detach()), 4), "crops/s", round((k - done) * size / (time.time() - t0)), "GB", round(torch.cuda.max_memory_allocated() / 1e9, 1), flush=True)
            if keep and k % 400 == 0:
                f = keep.parent / f"{keep.name}.{k // 400 % 2}.pt"
                torch.save(dict(lr=lr, k=k, p=[p.detach().cpu() for p in self.ad + [self.head]], opt=opt.state_dict(), sch=sch.state_dict(),
                                rng=torch.get_rng_state(), cuda=torch.cuda.get_rng_state()), f"{f}.tmp")
                os.replace(f"{f}.tmp", f)
            if watch and k % max(stop // watch, 1) == 0:
                log.append(dict(lr=lr, epochs=round(k * size / self.N, 2), r=self.check()))
                print(log[-1], flush=True)
        read.close()
        return log


def lora(X, feats, basis, out, fold):
    I, d, t0 = info(X), Path(out) / "lora", time.time()
    d.mkdir(parents=True, exist_ok=True)
    note = d / f"fold{fold}.json"                        # filled step by step, so a lost spot machine repeats little
    c = json.loads(note.read_text()) if note.exists() else dict(fold=fold, log=[])
    if "best" not in c:
        train, val = split(I, fold, True)
        q = Tuner(X, feats, basis, train, val, None, I)
        if not c["log"]:
            c.update(alpha=q.alpha, val=val, train=train, log=[dict(lr=0, epochs=0, r=q.check())])
            note.write_text(json.dumps(c))
            print("frozen encoder", c["log"], "alpha", q.alpha, flush=True)
        for lr in LORA_LR:
            if lr not in [v["lr"] for v in c["log"]]:
                c["log"] += q.train(lr, TUNE_EPOCHS, LORA_EPOCHS, watch=1, keep=d / f"tune{fold}_{lr}")
                note.write_text(json.dumps(c))
        c["best"] = max(c["log"], key=lambda v: v["r"])
        note.write_text(json.dumps(c))
        del q
        torch.cuda.empty_cache()
    train, test = split(I, fold, False)
    q = Tuner(X, feats, basis, train, test, c["alpha"], I)
    if c["best"]["epochs"]:
        q.train(c["best"]["lr"], LORA_EPOCHS, keep=d / f"last{fold}")
    np.savez(d / f"head{fold}.npz", W=q.head.detach().cpu().numpy(), genes=np.array(q.names))
    torch.save({n: p.detach().cpu() for n, p in q.net.named_parameters() if p.requires_grad}, d / f"adapters{fold}.pt")
    (d / "Z").mkdir(exist_ok=True)
    P = {}
    for i in test:                                      # all cells, the patch too, in the 512 components the head reads
        z = q.embed(i, np.arange(len(q.crops[i])))
        np.save(d / "Z" / f"{i}.npy", z.half().cpu().numpy())
        P[i] = z[torch.tensor(q.S[i]["keep"], device=DEV)] @ q.head.detach()
    save(d, q.S, test, P, fold=fold, alpha=c["alpha"])
    (d / f"DONE{fold}").write_text(str(round(time.time() - t0)))
    print("DONE fold", fold, round(time.time() - t0), "s", flush=True)


def test():
    global DEV
    DEV, rng = "cpu", np.random.default_rng(0)
    P, Y, w = rng.normal(size=(40, 6)), rng.normal(size=(40, 6)), rng.uniform(size=6)
    s = dict(col=torch.arange(6), mine=torch.arange(6), y=torch.tensor(Y))
    e = (P - P.mean(0)) - (Y - Y.mean(0))
    assert abs(float(loss_of(torch.tensor(P), s, torch.arange(40), torch.tensor(w))) - (w * e ** 2).sum() * 40 / 39) < 1e-4
    B, C = Y + rng.normal(size=Y.shape) * .3, Y + rng.normal(size=Y.shape) * .3
    P, B3, C3 = np.hstack([P + Y] * 3), np.hstack([B] * 3), np.hstack([C] * 3)
    rel = np.tile([np.corrcoef(B[:, g], C[:, g])[0, 1] for g in range(6)], 3)
    s = dict(rel=torch.tensor(rel), mine=torch.arange(18), col=torch.arange(18), B=torch.tensor(B3), C=torch.tensor(C3))
    c = lambda a, b: np.corrcoef(a, b)[0, 1]
    plain = np.mean([(c(P[:, g], B3[:, g]) + c(P[:, g], C3[:, g])) / 2 / np.sqrt(rel[g]) for g in range(18)])
    assert abs(score(torch.tensor(P), s) - plain) < 1e-6
    # two sections, one gene missing from the second, different reliabilities: full-data gradient at ridge must be zero
    Z, S = {i: torch.tensor(rng.normal(size=(300, 5)), dtype=F) for i in "ab"}, []
    for i, genes, rel in (("a", ["g0", "g1", "g2"], [.9, .5, .2]), ("b", ["g0", "g2"], [.1, .6])):
        Z[i] = Z[i] - Z[i].mean(0)
        y = Z[i] @ torch.tensor(rng.normal(size=(5, len(genes))), dtype=F) + torch.randn(300, len(genes))
        S.append(dict(id=i, y=(y - y.mean(0)) / y.std(0, correction=0), set=set(genes), genes=genes, rel=torch.tensor(rel)))
    names = ["g0", "g1", "g2"]
    attach(S, names)
    W = ridge(S, Z, names, 30.).clone().requires_grad_(True)
    gw, k = gene_weights(S, names)
    # no n / (n - 1) here: whole sections are centred already
    data = sum(loss_of(Z[s["id"]] @ W, s, torch.arange(300), gw) * 299 / 300 for s in S)
    (data / (600 * k) + 30. / 600 * (gw * W.pow(2).sum(0)).sum() / k).backward()
    assert W.grad.abs().max() < 1e-6, W.grad.abs().max()
    print("loss, score and ridge optimum agree with NumPy")


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "test":
        test()
    elif a[1] == "mlp":
        mlp(*a[2:6])
    else:
        lora(*a[2:6], int(a[6]))
