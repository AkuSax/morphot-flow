"""Independent image receipt and response checks. Do not write to human queues."""
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

HERE = Path("phase2/s06")
ROOT = Path("local/phase2/s06")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    seen = set()
    output = {}
    for stage,folder in [("pilot","vision"),("v2","vision2")]:
        base = HERE/"machine_judgments"/stage
        freeze = json.loads((base/"FREEZE.json").read_text())
        for path,h in freeze["files"].items():
            assert sha(path)==h, path
        key = ROOT/folder/(stage+"_key.json")
        assert sha(key)==freeze["private_key_sha256"]
        data = json.loads(key.read_text())
        packets = ROOT/folder/"pilot" if stage=="pilot" else ROOT/folder
        by = {r["item"]:r for r in data["items"]}
        used = {r[k] for r in by.values() for k in ("he_src","tx_src")}
        assert not seen.intersection(used)
        seen.update(used)
        conflicts = set(by)
        for reviewer, rows in data["renders"].items():
            packet = packets/reviewer
            assert sha(packet/"manifest.csv")==freeze["packet_manifest_sha256"][reviewer]
            with (packet/"manifest.csv").open() as file:
                hashes = {r["file"]:r["sha256"] for r in csv.DictReader(file)}
            raw = base/reviewer/"raw.jsonl"
            assert sha(raw)==raw.with_suffix(".sha256").read_text().split()[0].lower()
            lines = raw.read_text(encoding="utf8").splitlines()
            records = {r["file"]:r for r in map(json.loads,lines)}
            assert len(records)==len(lines)==len(rows)==len(by)==freeze["n_items"]
            counts = Counter()
            for r in rows:
                name = r["file"]
                assert sha(packet/name)==hashes[name]==r["sha256"]
                answer = records[name]
                assert answer["receipt"]==r["token"]
                verdict = answer["correspondence"]
                assert verdict in ("match","no_match","uncertain")
                item = by[r["item"]]
                group = item["condition"]
                if stage=="v2" and group=="D":
                    group += str(int(item["level_um"]))
                counts[group+"_"+verdict]+=1
                if item["condition"]!="S" or verdict!="no_match":
                    conflicts.discard(r["item"])
            output[stage+"_"+reviewer]=dict(counts)
        if stage=="v2":
            assert len(conflicts)==3
            targets = {by[k]["he_src"] for k in conflicts}
            local = json.loads((ROOT/"local_screen/machine.json").read_text())
            high = {v["sha256"] for rows in local.values() for v in rows if v["distance"]>5}
            for item in by.values():
                c = item["he_src"]
                if sha(ROOT.parent/"b1-s01/vm/overlays"/(c+".png")) in high:
                    targets.add(c)
            from .audit import frame, score
            source = json.loads(frame.ORIGINAL_KEY.read_text())
            codes = json.loads((ROOT.parent/"b1-s01/evidence_codes_private.json").read_text())
            targets.update(k for k,r in source.items() if codes.get(r.get("sample"))=="B15")
            targets -= {v["code"] for v in score.load_key(frame.AUDIT_ROOT,"reduced").values() if "code" in v}
            (ROOT/"targeted_codes.json").write_text(json.dumps(sorted(targets)))
            print("Extra targeted items before escalation",len(targets))
    print(output)
    (HERE/"vision_counts.json").write_text(json.dumps(output,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()

