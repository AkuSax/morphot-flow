"""Frozen historical gene strata for the expression-matched shuffle (H3).  Uses ONLY HEST-derived tables
(explore/v2/trust_gate/cache/hest.npz: mean expression and prevalence over 60 HEST Xenium sections) and the MoLF gene list.
No data of the three prospective cohorts.  Output: gene_strata.json (stratum = 3 expression terciles x 3 prevalence terciles,
or 'NA' for MoLF genes absent from the table)."""
import hashlib
import json
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
V2 = HERE.parent


def build():
    z = np.load(V2 / "trust_gate" / "cache" / "hest.npz", allow_pickle=True)
    genes = [str(g).upper() for g in z["genes"]]
    me, pr = np.nanmean(z["s_mean_expr"], 0), np.nanmean(z["s_prevalence"], 0)
    molf = [str(g).strip().upper() for g in yaml.safe_load(open(V2 / "molf_audit" / "molf_genes.yaml"))["genes"]]
    idx = {g: i for i, g in enumerate(genes)}
    have = [g for g in molf if g in idx and np.isfinite(me[idx[g]]) and np.isfinite(pr[idx[g]])]
    m = np.array([me[idx[g]] for g in have])
    p = np.array([pr[idx[g]] for g in have])
    qm, qp = np.quantile(m, [1 / 3, 2 / 3]), np.quantile(p, [1 / 3, 2 / 3])
    strata = {}
    for g in molf:
        if g in have:
            i = idx[g]
            strata[g] = f"E{int(np.searchsorted(qm, me[i], side='right'))}P{int(np.searchsorted(qp, pr[i], side='right'))}"
        else:
            strata[g] = "NA"
    return {"source": "explore/v2/trust_gate/cache/hest.npz (60 HEST sections), s_mean_expr / s_prevalence, nanmean over sections",
            "terciles_of": "MoLF genes present in the table", "expression_cuts": qm.tolist(), "prevalence_cuts": qp.tolist(),
            "n_molf": len(molf), "n_with_history": len(have), "n_NA": len(molf) - len(have), "strata": strata}


if __name__ == "__main__":
    d = build()
    txt = json.dumps(d, indent=1, sort_keys=True)
    (HERE / "gene_strata.json").write_text(txt, encoding="utf-8")
    print(len(d["strata"]), d["n_with_history"], d["n_NA"], hashlib.sha256(txt.encode()).hexdigest())
    from collections import Counter
    print(sorted(Counter(d["strata"].values()).items()))
