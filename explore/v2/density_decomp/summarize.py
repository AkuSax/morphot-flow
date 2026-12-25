"""Aggregate half means. Each level gives its children equal weight."""
import gzip
import json
from pathlib import Path
import numpy as np
import decomp as D

HERE = Path(__file__).resolve().parent
ARMS = ("baseline","t90","t95","grid4","grid8","abundant")
MODELS = ("molf_5draws","molf","molf_composition","public","fixed","within",
          "hne_density","tissue","cell_count","hne_count","rna_minus_gene")


def summarize(data):
    sec = data["sections"]
    meta = data["metadata"]
    block = D.blocks([meta[i] for i in sec])
    study = {i:meta[i]["study"] for i in sec}
    out = dict(eligible=sum(s["eligible"] for s in sec.values()), nested=data["nested"],
               inspection={i:s["inspection"] for i,s in sec.items() if "inspection" in s}, arms={})
    for arm in ARMS:
        halves = {(i,h):v for i,s in sec.items() for h,v in s["arms"].get(arm,{}).items()}
        ids = {i for i,h in halves}
        studies = sorted({study[i] for i in ids})
        armout = out["arms"][arm] = dict(spots=sum(v["n"] for v in halves.values()), halves=len(halves),
            sections=len(ids), blocks=len({block[i] for i in ids}), studies=studies,
            smallest=min(v["n"] for v in halves.values()))
        weights = np.array([[D.by_study({k:float(k==j) for k in halves},block,study)[st]
                             for j in halves] for st in studies])
        def stat(v):
            return dict(mean=float(v.mean()), studies=dict(zip(studies,v.tolist())),
                        ci95=D.boot(v), p=D.signflip(v), positive=int((v>0).sum()))
        for t in ("raw","cp"):
            keys = list(next(iter(halves.values()))[t]["public"])
            scores = armout[t] = {}
            values = {}
            for a in MODELS:
                V = weights @ np.array([[h[t][a][q] for q in keys] for h in halves.values()])
                values[a] = dict(zip(keys,V.T))
                scores[a] = {q:stat(v) for q,v in values[a].items()}
            for a,b in [("public","molf_5draws"),("public","molf"),("hne_density","molf_5draws"),
                        ("cell_count","molf_5draws"),("within","public")]:
                scores[a+"-"+b] = {q:stat(values[a][q]-values[b][q]) for q in keys}
    return out


def tables(out):
    lines = ["# Native 112 µm results", "", "Each arm uses the original spatial split. All predictors use the same rows in each arm.",
             "", "| Arm | Spots | Halves | Smallest half | Sections | Blocks | Studies |","|---|---:|---:|---:|---:|---:|---:|"]
    for arm,v in out["arms"].items():
        lines.append(f"| {arm} | {v['spots']} | {v['halves']} | {v['smallest']} | {v['sections']} | {v['blocks']} | {len(v['studies'])} |")
    for arm,v in out["arms"].items():
        for t in ("raw","cp"):
            lines += ["",f"## {arm} · {t}",""]
            scores = v[t]
            def table(title,keys,names):
                lines.extend([title,"","| Predictor | "+" | ".join(names)+" |","|---|"+"---:|"*len(keys)])
                for a,s in scores.items():
                    lines.append("| "+a+" | "+" | ".join(f"{s[k]['mean']:.5f}" for k in keys)+" |")
                lines.append("")
            table("Linear adjustment. Joint uses tissue fraction and H&E nuclear fraction.",
                  ["r"]+[c+"_"+q for c in ("hne","cells","joint") for q in ("shared","residual","partial")],
                  ["r"]+[c+" "+q for c in ("H&E","Cells","Joint") for q in ("shared","residual","partial")])
            for g,label in [("all","Unrestricted"),("prevalence","Expression and prevalence"),("spatial","Expression and spatial variability")]:
                table(label+". Each lift equals the correct score minus the shuffled score. Both residual measures use H&E adjustment.",
                      [q+x+g for q in ("r","hne_residual","hne_partial") for x in ("_","_delta_")],
                      ["Shuffled r","Lift","Shuffled residual","Residual lift","Shuffled partial","Partial lift"])
            lines += ["| Predictor or contrast | Metric | Mean | Study bootstrap 95% interval | Positive studies | Exact p |",
                      "|---|---|---:|---:|---:|---:|"]
            for a,s in scores.items():
                if "-" in a or a in ("public","molf_5draws","molf","molf_composition"):
                    for q in ("r","cells_shared","cells_residual","cells_partial","hne_residual","hne_partial",
                              "hne_residual_delta_prevalence","hne_partial_delta_prevalence","hne_residual_delta_spatial","hne_partial_delta_spatial"):
                        z = s[q]
                        lo,hi = z["ci95"]
                        lines.append(f"| {a} | {q} | {z['mean']:.5f} | [{lo:.5f}, {hi:.5f}] | {z['positive']} | {z['p']:.6f} |")
            lines += ["","| Study | "+" | ".join(MODELS)+" |","|---|"+"---:|"*len(MODELS)]
            for st in v["studies"]:
                lines.append("| "+st+" | "+" | ".join(f"{scores[a]['r']['studies'][st]:.4f}" for a in MODELS)+" |")
    return "\n".join(lines)+"\n"


if __name__=="__main__":
    with gzip.open(HERE/"halves.json.gz") as f:
        result = summarize(json.load(f))
    (HERE/"results.json").write_text(json.dumps(result,indent=1,allow_nan=False))
    (HERE/"tables.md").write_text(tables(result),encoding="utf8")
