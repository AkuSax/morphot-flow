"""Deterministic software checks only. Never load a patient dataset here."""
import numpy as np

from phase2 import data, design, models
from .records import digest, encode

BUDGETS = (0, 1, 2, 4, 8, "all")
METHODS = {
    "mean": {"statistic": "training gene mean"},
    "ridge": {"alpha": 1.0, "fit_intercept": True, "solver": "cholesky"},
    "mlp": {"hidden_layer_sizes": [16], "activation": "tanh", "solver": "lbfgs",
            "alpha": 0.0001, "max_iter": 500, "tol": 0.0001},
}
FIXTURE_SEED = 173


def fixture():
    rng = np.random.default_rng(FIXTURE_SEED)
    rows, donors, strata = [], {}, {}
    genes = ["G2", "G1", "G3"]
    for i in range(18):
        patient = f"P{i:02}"
        strata[patient] = ("healthy", "fibrotic")[i % 2]
        for j in range(2 if i in (0, 14) else 1):
            name = f"S{i:02}-{j}"
            donors[name] = patient
            for patch in range(8):
                x = rng.integers(0, 2, size=4).astype(np.float32)
                y = (1 + 6 * x[:3]).astype(np.int32)
                rows.append(dict(name=name, row_id=f"{name}-{patch}",
                                 img_embed=x, spot_gexp=y))
    return data.make_batch(rows, donors, genes), strata


def schedule(strata, seed, draws):
    """Choose distinct nested fixture draws using strata alone."""
    patients = sorted(strata)
    validation, test = patients[12:14], patients[14:]
    held = validation + test
    available = set(patients) - set(held)
    orders = []
    seen = {k: set() for k in (1, 2, 4, 8)}
    for candidate in range(seed, seed + 1000):
        subsets = {k: design.draw(patients, strata, held, k, candidate) for k in BUDGETS}
        if any(subsets[k] in seen[k] for k in seen):
            continue
        previous = set()
        for k, ids in subsets.items():
            size = len(available) if k == "all" else k
            if not (previous <= set(ids) <= available and len(set(ids)) == len(ids) == size):
                raise ValueError("invalid nested draw")
            previous = set(ids)
            if k in seen:
                seen[k].add(ids)
        orders.append(dict(draw=len(orders), seed=candidate,
                           training={str(k): v for k, v in subsets.items()}))
        if len(orders) == draws:
            return dict(validation=validation, test=test, orders=orders, strata=strata)
    raise ValueError("could not find distinct draws")


def predict(batch, training, test, method, seed, shuffle=False):
    """Only the training mask can select RNA for fitting."""
    if not training or set(training).intersection(test):
        raise ValueError("empty or overlapping training group")
    train = np.isin(batch["patient"], training)
    query = np.isin(batch["patient"], test)
    labels = np.log1p(batch["Y"][train])
    if shuffle:
        labels = np.random.default_rng(seed).permutation(labels)
    return models.fit_predict(method, batch["X"][train], labels, batch["X"][query], seed)


def evaluate(path, seed, draws):
    batch, strata = fixture()
    splits = schedule(strata, seed, draws)
    query = np.isin(batch["patient"], splits["test"])
    params = {**METHODS, "ridge_shuffled": dict(METHODS["ridge"], shuffle="training rows")}
    config = dict(dataset={"revision": "niche-binary-v1", "seed": FIXTURE_SEED,
                           "arrays": {k: digest(encode(v.tolist())) for k, v in batch.items()}},
                  encoder="synthetic-binary-4", preprocessing="log1p Y, train-only StandardScaler X for ridge/MLP",
                  panel_sha256=digest(encode(batch["genes"].tolist())),
                  split_sha256=digest(encode(splits)), parameters=params,
                  model_seed=seed, shuffle_seed=seed, budgets=list(BUDGETS),
                  exclusions=["k=0 requires a method without paired labels",
                              "evaluate identical all-patient fit once"])
    files = {"panel.json": batch["genes"].tolist(), "splits.json": splits,
             "config.json": config, "query_rows.json": batch["row_id"][query].tolist()}
    for name, value in files.items():
        (path / name).write_bytes(encode(value))

    metrics, scores = [], {}
    for order in splits["orders"]:
        draw = order["draw"]
        for k in BUDGETS:
            if k == 0 or (draw and k == "all"):
                continue
            training = order["training"][str(k)]
            for method in params:
                pred = predict(batch, training, splits["test"], method.removesuffix("_shuffled"),
                               seed, shuffle=method == "ridge_shuffled")
                name = f"d{draw}-k{k}-{method}.npy"
                np.save(path / name, pred, allow_pickle=False)
                values = design.score(batch["patient"][query], batch["sample"][query],
                                      np.log1p(batch["Y"][query]), pred)
                scores[name] = values
                defined = [r["pcc"] for r in values.values() if r["pcc"] is not None]
                metrics.append(dict(k=k, draw=draw, method=method, predictions=name,
                                    training_group=strata[training[0]] if k == 1 else None,
                                    n_patients=len(values), n_pcc=len(defined),
                                    pcc=float(np.mean(defined)) if defined else None,
                                    mse=float(np.mean([r["mse"] for r in values.values()])),
                                    n_degenerate=sum(r["n_degenerate"] for r in values.values())))
    (path / "scores.json").write_bytes(encode(scores))
    return dict(**config, config_sha256=digest(encode(config)), metrics=metrics)
