"""Run from the repository root with python -m tools.project COMMAND."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PLAN = json.loads((ROOT / "config/plan.json").read_text())
LOCAL = ROOT / "local"


def path_for(key):
    cfg = LOCAL / "paths.json"
    paths = json.loads(cfg.read_text(encoding="utf-8-sig")) if cfg.exists() else {}
    value = os.environ.get(key) or paths.get(key)
    if not value or not Path(value).is_dir():
        raise ValueError(f"Set {key} in environment or local/paths.json")
    return Path(value)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows():
    manifest = path_for("MORPH_HEST") / "HEST_v1_3_0.csv"
    if digest(manifest) != PLAN["manifest_sha256"]:
        raise ValueError("metadata checksum mismatch")
    with manifest.open(encoding="utf-8-sig", newline="") as f:
        return [r for r in csv.DictReader(f) if r["species"] == "Homo sapiens"
                and r["st_technology"] == PLAN["technology"] and r["organ"] in PLAN["organs"]]


def doctor():
    import sys
    from importlib.metadata import version
    print("Python", sys.version.split()[0], " ".join(k+"="+version(k) for k in
          ("numpy","scipy","pandas","h5py","pyarrow","scikit-learn")))
    selected = rows()
    if len({r["id"] for r in selected}) != len(selected):
        raise ValueError("duplicate slide ID")
    print("Manifest SHA256 OK. Titles are provisional groups.")
    for organ in PLAN["organs"]:
        sub = [r for r in selected if r["organ"] == organ]
        print(organ, len(sub), "slides", len({r["dataset_title"] for r in sub}), "titles",
              sum(int(r["spots_under_tissue"]) for r in sub), "nominal spots",
              sum(not r["patient"].strip() for r in sub), "blank patient labels")
    cache = path_for("MORPH_HEST") / "gatekeeper_option_a"
    missing = [p.name for i in PLAN["pilot"]+[PLAN["extra"]] for p in
               (cache/"st"/f"{i}.h5ad", cache/"patches"/f"{i}.h5",
                cache/"cellvit_seg"/f"{i}_cellvit_seg.parquet") if not p.is_file()]
    if missing:
        raise ValueError(f"missing {len(missing)} pilot inputs, first three {missing[:3]}")
    verify_cache()
    print("12 pilot input triplets present. Derived pilot checksums OK.")


def verify_cache():
    folder = path_for("MORPH_DERIVED")
    for line in (ROOT/"pilot/cache.sha256").read_text().splitlines():
        expected, name = line.split()
        if digest(folder/name) != expected:
            raise ValueError("stale derived cache "+name)
    return folder


def status():
    print(PLAN["revision"], "plan", digest(ROOT/"config/plan.json")[:12])
    for key in PLAN["streams"]:
        receipt = ROOT/"results"/key/"receipt.json"
        if not receipt.exists():
            print(key, "pending")
            continue
        data = validate(key)
        print(key, data["status"], data["finding"][:140])


def validate(key):
    base = ROOT/"results"/key
    data = json.loads((base/"receipt.json").read_text(encoding="utf-8-sig"))
    if data.get("stream") != key or data.get("status") not in {"complete","partial","blocked"}:
        raise ValueError("bad stream or status for "+key)
    for field in ("finding","command","limitation","next","input_revision"):
        if not isinstance(data.get(field),str) or not data[field].strip():
            raise ValueError("missing "+field)
    if data["input_revision"] != digest(ROOT/"config/plan.json"):
        raise ValueError("stale plan for "+key)
    paths = data.get("artifacts")
    if not isinstance(paths,dict) or "summary.md" not in paths:
        raise ValueError("missing summary hash")
    for rel, sha in paths.items():
        path = (base/rel).resolve()
        if not path.is_relative_to(base.resolve()) or path.name == "receipt.json" or digest(path) != sha:
            raise ValueError("invalid artifact "+rel)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["status","doctor","replay","check"])
    parser.add_argument("stream", nargs="?", choices=PLAN["streams"])
    args = parser.parse_args()
    if args.action == "replay":
        from tools.replay import replay
        replay()
    elif args.action == "check":
        if not args.stream:
            parser.error("specify one stream")
        print(args.stream, validate(args.stream)["status"], "receipt verified")
    elif args.action == "doctor":
        doctor()
    else:
        status()
