"""Recompute pilot predictions from cached morphology and original sparse counts."""
import csv
import h5py
import numpy as np
from scipy.sparse import csr_matrix

from core.eval import correlations, loso, panel, predict
from tools.project import PLAN, ROOT, path_for, rows, verify_cache


def targets(sid, genes, reference):
    cache = path_for("MORPH_HEST") / "gatekeeper_option_a"
    with h5py.File(cache/"patches"/f"{sid}.h5") as h:
        bars = h["barcode"][:].ravel().astype(str)
    with h5py.File(cache/"st"/f"{sid}.h5ad") as h:
        obs = h["obs"]["_index"][:].astype(str)
        var = h["var"]["_index"][:].astype(str)
        if any(len(set(x)) != len(x) for x in (bars, obs, var)):
            raise ValueError(f"duplicate keys on {sid}")
        ix = {key:j for j,key in enumerate(obs)}
        gx = {key:j for j,key in enumerate(var)}
        row = [ix[b] for b in bars]
        col = [gx[g] for g in genes]
        np.testing.assert_allclose(h["obsm"]["spatial"][:][row], reference["xy"], atol=1e-5, rtol=0)
        a = h["X"]
        counts = csr_matrix((a["data"][:],a["indices"][:],a["indptr"][:]), shape=a.attrs["shape"])
        shared = counts[row][:,col].astype("f")
    total = np.asarray(shared.sum(axis=1)).ravel()
    np.testing.assert_allclose(total, reference["count"], atol=0.1, rtol=1e-6)
    return shared, np.maximum(1, total[:,None])


def expected(name):
    with (ROOT/"pilot"/name).open(encoding="utf-8-sig") as f:
        return {r["slide_ids"]:float(r["fractions_z"]) for r in csv.DictReader(f)}


def replay():
    folder = verify_cache()
    ids = PLAN["pilot"]
    extra = PLAN["extra"]
    groups = {r["id"]:r["dataset_title"] for r in rows() if r["id"] in ids}
    if set(groups) != set(ids):
        raise ValueError("missing pilot slide")
    genes = np.load(folder/"genes.npy")
    features, variances = {}, {}
    for sid in ids+[extra]:
        with np.load(folder/f"{sid}.npz") as data:
            features[sid] = data["X"][:,[5,6,7,8,9,19,20,21,22,23]]
            if sid in ids:
                variances[sid] = data["v"]
    folds = list(loso(groups))+[("extra",ids,[extra])]
    panels = {g:panel(tr,variances,PLAN["panel_size"]) for g,tr,_ in folds}
    selected = np.unique(np.concatenate(list(panels.values())))
    matrices = {}
    for sid in ids+[extra]:
        with np.load(folder/f"{sid}.npz") as data:
            counts, total = targets(sid,genes,data)
        matrices[sid] = np.log1p(counts[:,selected].toarray()/total*1e4)
        del counts
    truth = expected("training_panel_by_slide.csv") | expected("extra_slide.csv")
    macro = []
    for group, train, test in folds:
        idx = np.searchsorted(selected,panels[group])
        scores = []
        for sid in test:
            pred = predict(train,sid,features,{i:matrices[i][:,idx] for i in train},PLAN["alpha"])
            r, _ = correlations(matrices[sid][:,idx],pred)
            scores.append(float(r.mean()))
            np.testing.assert_allclose(scores[-1],truth[sid],atol=2e-5,rtol=0,err_msg=sid)
        if group != "extra":
            macro.append(np.mean(scores))
    print(f"Verified {len(truth)} slides. Fractions PCC, seven-group mean {np.mean(macro):.5f}, extra {scores[0]:.5f}")
