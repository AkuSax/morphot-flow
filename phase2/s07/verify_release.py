"""Verify public s07 aggregates without reading private inputs or outcomes."""
import csv
import hashlib
import json
from pathlib import Path
from collections import Counter
from math import isclose
P=Path(__file__).resolve().parent


def check():
    load=lambda f:json.loads((P/f).read_text(encoding="utf-8"))
    sha=lambda f:hashlib.sha256((P/f).read_bytes()).hexdigest()
    assert sha("GEOMETRIC_SENSITIVITY_PROTOCOL.md")==load("geometry/FREEZE.json")["sha256"]
    assert sha("DAPI_PROTOCOL.md")==load("dapi_check.json")["protocol_sha256"]
    a=load("design_check.json")["audit"]
    assert [a["random"][x] for x in ("pass","fail","unusable","unresolved")]==[33,6,8,13]
    assert a["original_gate_counts"]=={"NOT_EVALUATED":30}
    assert load("coverage.json")["all"]["tiles"]==28517
    with (P/"point_samples.csv").open() as file:
        points=list(csv.DictReader(file))
    n=Counter((r["code"],r["points"]) for r in points)
    assert len(n)==36 and set(n.values())=={308}
    for r in points:
        a,b,i=[int(r[x]) for x in ("original","after","intersection")]
        assert 0<=i<=min(a,b)
        assert isclose(float(r["retention"]),i/a)
        assert isclose(float(r["jaccard"]),i/(a+b-i))
        if r["m"]=="0":
            assert a==i==b
        if r["variant"].startswith("fulltile"):
            assert not i
    papers=[json.loads(line) for line in (P/"comparable/studies.jsonl").read_text(encoding="utf-8").splitlines()]
    assert len(set(p["title"] for p in papers))==38
    assert len(set(p["id"] for p in papers))==38
    print("OK. 38 studies, 30 audit samples, 28,517 primary tiles and",len(points),"point scenarios. Protocol hashes match.")


if __name__=="__main__":
    check()
