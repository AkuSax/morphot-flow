"""Summarize coded technical windows. Never export the donor map."""
from phase2.s08.compare import PLAN, ROOT, HERE, run, primary, np, json
from scipy.stats import binomtest
import csv


def inference(pairs):
    by = {}
    for donor, difference in pairs:
        if difference is not None:
            by.setdefault(donor, []).append(difference)
    x = np.array([np.mean(v) for v in by.values()])
    if not len(x):
        return dict(donors=0)
    draws = np.random.default_rng(20261221).choice(x, (2000,len(x))).mean(1)
    pos, neg = int(sum(x>0)), int(sum(x<0))
    return dict(donors=len(x), samples=sum(map(len,by.values())), mean=float(x.mean()),
                ci95=np.percentile(draws,[2.5,97.5]).tolist(), positive=pos, negative=neg,
                zeros=len(x)-pos-neg,
                p=binomtest(pos,pos+neg).pvalue if pos+neg else None)


def windows(z):
    a,w,s,ref = [z[k] for k in ("a","w","s","ref")]
    norm = lambda v:np.linalg.norm(v,axis=1)
    u = a[:,:2]
    m = norm(u)
    v = norm(ref)
    cos = np.divide((u*ref).sum(1),m*v,out=np.full(len(m),np.nan),where=m*v>0)
    return dict(r=a[:,2],wrong=w[:,2],edge=a[:,3].astype(bool),
                retain=(a[:,2]>np.percentile(w[:,2],95)) & (a[:,3]==0),
                vote=v,dapi=m,error=norm(u-ref),cos=cos,
                injection=norm(s[:,:2]-u+[4.25,0]))


def robustness(single,donors,eligible):
    """Exploratory bounds. Impute a missing sample contrast at either extreme."""
    pairs=[(donors[c],single.get(c,{}).get("difference")) for c in sorted(eligible)]
    full=[inference([(d,x if x is not None else limit) for d,x in pairs])["mean"]
          for limit in (-1.,1.)]
    omitted=[inference([(d,x) for d,x in pairs if d!=key])["mean"]
             for key in sorted({d for d,x in pairs if x is not None})]
    stable=[(donors[c],single[c]["difference"]) for c in sorted(eligible) if c in single
            and min(single[c]["high"],single[c]["low"])>=10]
    return dict(missing_bounds=full,leave_one_donor_range=[min(omitted),max(omitted)],
                both_groups_at_least_ten=inference(stable))


def summary(data,restrict):
    keep = data["retain"] if restrict else np.ones(len(data["r"]),bool)
    d = {k:v[keep] for k,v in data.items()}
    high,flag = d["vote"]>5,d["dapi"]>5
    result = dict(n=len(high),edge=int(d["edge"].sum()),
                  injection_over_bin=int(sum(d["injection"]>.85)),
                  injection_over5=int(sum(d["injection"]>5)),
                  vector_over5=int(sum(d["error"]>5)),
                  discordant=int(sum(high!=flag)),above=int(sum(flag)))
    for name,idx in (("high",high),("low",~high)):
        result[name]=int(sum(idx))
        result[name+"_above"]=int(sum(flag[idx]))
        result[name+"_fraction"]=float(flag[idx].mean()) if idx.any() else None
        if idx.any():
            result[name+"_median_um"]=float(np.median(d["dapi"][idx]))
            result[name+"_error_um"]=float(np.median(d["error"][idx]))
    result["difference"]=result["high_fraction"]-result["low_fraction"] if high.any() and (~high).any() else None
    direction = d["cos"][high & np.isfinite(d["cos"])]
    result.update(high_direction_n=len(direction),high_within45=int(sum(direction>=np.sqrt(.5))))
    if len(high):
        for name in ("r","wrong","dapi","error","injection"):
            for label,value in zip(("median","p95","max"),np.percentile(d[name],[50,95,100])):
                result[name+"_"+label]=float(value)
    return result


def main():
    assert run.sha256(HERE/"PROTOCOL.md")==PLAN
    codes=json.loads((run.B1/"evidence_codes_private.json").read_text())
    meta=json.loads((run.B1/"manifest.json").read_text())["samples"]
    donors={codes[r["sample"]]:r["donor"] for r in meta}
    rows={r["code"]:r for r in run.inventory() if r["cohort"]=="B1"}
    assert len(primary)==15 and len(rows)==24
    samples, provenance, groups, results = {},[],{},{}
    for code,row in sorted(rows.items()):
        rec=json.loads((ROOT/(code+".json")).read_text())
        # Keep URLs and identity keys in the ignored private receipts.
        receipt={k:v for k,v in rec.items() if k not in ("url","config")}
        provenance.append(receipt)
        if not rec["ok"]:
            continue
        with np.load(ROOT/(code+".npz")) as z:
            assert z["plan"]==PLAN and z["dapi"]==rec["local_sha256"]
            assert z["he"]==row["he"]["sha256"]
            assert z["field"]==run.sha256(run.OUT/"samples"/(code+".tiles.npz"))
            receipt.update(he_sha256=str(z["he"]),field_sha256=str(z["field"]))
            d=windows(z)
            assert all(np.isfinite(v).all() for k,v in d.items() if k!="cos")
            samples[code]=d
            receipt.update(confident=int(z["confident"]),excluded=int(z["confident"])-len(d["r"]))
        if code=="B08":
            names=["pilot"]
        elif rec.get("alias_exception"):
            names=["alias_only"]
        elif code not in primary:
            names=["other_ILD"]
        else:
            names=["primary",row["slide"],row["diagnosis"]]
            if donors[code]!=donors["B08"]:
                names.append("without_pilot_donor")
        for name in names:
            groups.setdefault(name,[]).append(code)
    table=[]
    for restrict in (False,True):
        label="restricted" if restrict else "all"
        single={c:summary(d,restrict) for c,d in samples.items()}
        results.setdefault("exploratory",{})[label]=robustness(single,donors,primary-{"B08"})
        stable={}
        for c in groups["primary"]:
            d=samples[c]
            stable[c]=summary({k:v[d["injection"]<=.85] for k,v in d.items()},restrict)
        results["exploratory"][label]["stable_search"]=inference(
            [(donors[c],x["difference"]) for c,x in stable.items()])
        for c,sub in single.items():
            table.append(dict(code=c,slide=rows[c]["slide"],group=next(g for g in
                         ["primary","pilot","other_ILD","alias_only"] if c in groups.get(g,[])),analysis=label,**sub))
        for name,keys in groups.items():
            data={k:np.concatenate([samples[c][k] for c in keys]) for k in samples[keys[0]]}
            results.setdefault(name,{})[label]=dict(codes=keys,pooled=summary(data,restrict),
                represented_donors=len(set(donors[c] for c in keys)),
                contrast=inference([(donors[c],single[c]["difference"]) for c in keys]))
    for name,obj in (("results",results),("receipt",provenance)):
        (HERE/(name+".json")).write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
    with (HERE/"samples.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in table for k in r)),lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)
    print(results["primary"]["all"]["contrast"])


if __name__=="__main__":
    main()
