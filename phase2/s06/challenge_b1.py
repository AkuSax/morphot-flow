"""Score B1 separately. The original pooled summary includes TMA5 outside P6."""
import json
from .screen import HERE,LOCAL,read
from .challenge.score import score, stats, table


def main():
    base=LOCAL/"s06/challenge"
    key=read(base/"key_private.json")
    b1={"cases":[v for v in key["cases"] if v["slide"]!="TMA5"]}
    extra={"cases":[v for v in key["cases"] if v["slide"]=="TMA5"]}
    assert len(b1["cases"])==1968 and len(extra["cases"])==492
    result={}
    for method in ("verify","center","accept_all","abstain_all","centroid_leak","nearest_blob_leak"):
        p=read(base/"predictions"/(method+".json"))["preds"]
        assert set(p)=={r["code"] for r in key["cases"]}
        a=score(method,b1,p)
        result[method]={k:a[k] for k in ("verdict","failed","gates","stats","ci95")}
        result[method]["TMA5_descriptive"]=stats(table(extra["cases"],p))
        print(method,a["failed"],a["stats"]["p1_coverage"],a["stats"]["abstain_acceptable"],flush=True)
    (HERE/"challenge_b1.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
