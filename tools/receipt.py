"""Create one compact, atomic receipt for this worker's evidence."""
import argparse
import json
import os
from tools.project import ROOT, PLAN, digest, validate


def main():
    p = argparse.ArgumentParser()
    p.add_argument("stream", choices=PLAN["streams"])
    p.add_argument("status", choices=["complete","partial","blocked"])
    for key in ["finding","command","limitation","next"]:
        p.add_argument("--"+key,required=True)
    record = vars(p.parse_args())
    if any(not v.strip() for v in record.values()):
        p.error("all fields are required")
    folder = ROOT/"results"/record["stream"]
    if not (folder/"summary.md").is_file():
        p.error("write summary.md first")
    record["input_revision"] = digest(ROOT/"config/plan.json")
    record["artifacts"] = {}
    for path in sorted(folder.rglob("*")):
        if not path.is_file() or path.name in {"receipt.json",".receipt.tmp"}:
            continue
        if not path.resolve().is_relative_to(folder.resolve()) or path.stat().st_size > 2_000_000:
            p.error("use local/<stream> for large or linked evidence")
        record["artifacts"][path.relative_to(folder).as_posix()] = digest(path)
    tmp = folder/".receipt.tmp"
    tmp.write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")
    os.replace(tmp, folder/"receipt.json")
    print(record["stream"], validate(record["stream"])["status"], len(record["artifacts"]), "verified files")


if __name__ == "__main__":
    main()
