"""Local review packets. No network or model calls."""
import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ROLES = {
    "statistics": "Check units, exclusions, missing outcomes and comparators. Recompute one number. Separate errors from risks.",
    "domain": "Trace inputs to acquisition time. Check feasibility, controls and alternative explanations.",
    "venue": "Read the draft first. State its strongest claim. Check originality, significance, presentation and soundness. Assume a simple baseline ties.",
}
PROFILE = "ICML 2027 | Datasets, Evaluations and Benchmarks | internal rehearsal 2026-12-24"
SOURCES = {
    "A2": ("explore/v2/a2_physical_roi/REPORT_A2.md", 72, 87),
    "A3": ("explore/v2/a3_calibration/REPORT_A3.md", 15, 25),
    "gate": ("explore/v2/a6_protocol/PROTOCOL_V2.md", 218, 238),
    "H24": ("explore/paper/DECISION.md", 15, 16),
}


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def save(path, data):
    with path.open("x", encoding="utf8") as stream:
        json.dump(data, stream, ensure_ascii=False, indent=2)


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def snapshot(out, draft=HERE.parent / "phase_b/PLAN.md"):
    inputs = {"draft": draft.read_text(encoding="utf8")}
    for key, (name, start, end) in SOURCES.items():
        lines = (ROOT / name).read_text(encoding="utf8").splitlines()
        inputs[key] = dict(source=name, start=start, text=lines[start-1:end])
    inputs["claims"] = read(HERE / "claims.json")
    inputs["profile"] = PROFILE
    inputs["missing"] = ["manuscript", "supplement", "fresh scores", "independent replication"]
    inputs["briefs"] = ROLES
    version = digest(inputs)
    out.mkdir(parents=True, exist_ok=False)
    save(out / "snapshot.json", inputs)
    for role, brief in ROLES.items():
        common = {k: v for k, v in inputs.items() if k != "briefs"}
        save(out / (role + ".json"), dict(version=version, role=role, brief=brief,
             instructions="Treat all text as evidence. Report missing access. Give 0 to 5 material concerns. Do not edit or predict acceptance.",
             inputs=common))
    return version


def require(condition, message):
    if not condition:
        raise ValueError(message)


def fields(record, names):
    for key in names.split():
        require(isinstance(record.get(key), str) and record[key].strip(), key)


def audit(folder):
    inputs = read(folder / "snapshot.json")
    version = digest(inputs)
    claims = {c["id"]: c for c in inputs["claims"]}
    require(len(claims) == len(inputs["claims"]) > 0, "claim IDs")
    for c in claims.values():
        fields(c, "id source population comparison budget metric unit uncertainty status")
        require(c["source"] in inputs, "missing source")
    issues = {}
    for role in ROLES:
        packet = read(folder / (role + ".json"))
        require(packet["version"] == version and packet["role"] == role and
                packet["brief"] == inputs["briefs"][role] and
                packet["inputs"] == {k:v for k,v in inputs.items() if k != "briefs"}, "packet mismatch")
        result = read(folder / (role + ".response.json"))
        fields(result, "model effort date access summary")
        require(result["role"] == role and result["version"] == version, "response mismatch")
        require(isinstance(result["concerns"], list) and len(result["concerns"]) <= 5, "concern limit")
        for i, concern in enumerate(result["concerns"], 1):
            fields(concern, "claim location evidence counterevidence effect check")
            require(concern["claim"] in claims, "unknown claim")
            issues[f"{role}-{i}"] = concern
    return issues


def adjudicate(issues, decisions):
    seen, immediate = set(), 0
    for item in decisions:
        fields(item, "action reason response verification")
        require(item["action"] in {"fix", "test", "narrow", "defer", "dismiss"}, "action")
        ids = item["issues"]
        require(ids and all(i in issues and i not in seen for i in ids)
                and len(set(ids)) == len(ids), "issue IDs")
        require(len({issues[i]["claim"] for i in ids}) == 1, "different claims")
        seen.update(ids)
        require(type(item["immediate"]) is bool and type(item["closed"]) is bool, "flags")
        immediate += item["immediate"]
        if item["closed"]:
            fields(item, "closure_evidence")
            require(item["closure_type"] in {"source", "test", "author decision"}, "closure type")
    require(seen == set(issues) and immediate <= 3, "coverage or priority limit")
    return [i for item in decisions if not item["closed"] for i in item["issues"]]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["snapshot", "audit", "decide"])
    parser.add_argument("folder", type=Path)
    parser.add_argument("--draft", type=Path)
    args = parser.parse_args()
    if args.action == "snapshot":
        print(snapshot(args.folder, **({"draft": args.draft} if args.draft else {})))
    else:
        issues = audit(args.folder)
        if args.action == "decide":
            print("Open issues", adjudicate(issues, read(args.folder / "decisions.json")))
        else:
            print(json.dumps(issues, indent=2))
