"""Check and seal feasibility worker reports. Offline. Never prints identifiers."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
ROLES = ("recovery", "reconstruction", "reference")
STATES = ("complete", "partial", "blocked")
CLASSES = ("measured", "documented", "inferred", "assumption", "proposed")
OWNERS = ("authors", "user", "coordinator", "worker")
SUFFIXES = {".py", ".md", ".json", ".csv", ".txt"}
REQUIRED = ("SUMMARY.md", "REPORT.md", "findings.json", "__init__.py")
SECTIONS = ("Question", "Evidence inventory", "Assessment", "Utilities and tests",
            "Unresolved dependencies", "Recommendation")
MAX_BYTES = 250_000
MIN_ID = 5


def role_of(run):
    match = re.fullmatch(r"(recovery|reconstruction|reference)-s[0-9]{2}", run)
    if not match:
        raise ValueError("use <role>-sNN")
    return match.group(1)


def files(base):
    result = {}
    for p in sorted(base.rglob("*")):
        if "__pycache__" in p.parts or p.is_dir() or p.name == "receipt.json":
            continue
        if p.is_symlink() or p.suffix not in SUFFIXES or p.stat().st_size > MAX_BYTES:
            raise ValueError(f"disallowed file {p.relative_to(base).as_posix()}")
        result[p.relative_to(base).as_posix()] = hashlib.sha256(
            p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    return result


def private_ids(local):
    """Collect real identifiers kept in ignored scratch, for leak scanning only."""
    ids = set()
    candidate = local / "metadata-review-s01" / "paper-lung-candidate.json"
    if candidate.is_file():
        data = json.loads(candidate.read_text(encoding="utf-8"))
        ids.update(data.get("samples", []))
        ids.update(data.get("sample_to_donor", {}).values())
    for path in sorted(local.glob("*-s[0-9][0-9]/identifiers.json")):
        values = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(values, list):
            raise ValueError("identifiers.json must be a list of strings")
        ids.update(values)
    # Real sample and donor IDs contain digits. Plain words such as "Total" would
    # only produce false alarms, so they are not scanned.
    return {v for v in ids if isinstance(v, str) and len(v.strip()) >= MIN_ID
            and re.search(r"[0-9]", v)}


def leaks(base, ids):
    """Return the number of files containing a private identifier as a token."""
    if not ids:
        return 0
    pattern = re.compile(r"(?<![A-Za-z0-9])(" + "|".join(
        sorted((re.escape(i) for i in ids), key=len, reverse=True)) + r")(?![A-Za-z0-9])",
        re.IGNORECASE)
    return sum(bool(pattern.search((base / name).read_text(encoding="utf-8", errors="replace")))
               for name in files(base))


def _text(value, field):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"missing {field}")


def validate_findings(obj, run):
    if not isinstance(obj, dict) or obj.get("version") != 1 or obj.get("run") != run:
        raise ValueError("wrong version or run")
    if obj.get("status") not in STATES:
        raise ValueError("bad status")
    for key in ("question", "recommendation", "next"):
        _text(obj.get(key), key)
    findings = obj.get("findings")
    if not isinstance(findings, list) or not findings:
        raise ValueError("no findings")
    seen = set()
    for f in findings:
        if not isinstance(f, dict) or f.get("id") in seen:
            raise ValueError("bad or duplicate finding id")
        seen.add(f.get("id"))
        _text(f.get("id"), "finding id")
        _text(f.get("claim"), "claim")
        if f.get("class") not in CLASSES or f.get("confidence") not in ("high", "medium", "low"):
            raise ValueError("bad class or confidence")
        sources = f.get("sources")
        if not isinstance(sources, list) or not all(isinstance(s, str) for s in sources):
            raise ValueError("bad sources")
        if f["class"] == "documented" and not any(s.startswith(("https://", "http://"))
                                                  for s in sources):
            raise ValueError("documented finding needs a link")
    unresolved = obj.get("unresolved")
    if not isinstance(unresolved, list):
        raise ValueError("bad unresolved list")
    for u in unresolved:
        if (not isinstance(u, dict) or u.get("owner") not in OWNERS
                or not isinstance(u.get("blocking"), bool)):
            raise ValueError("bad unresolved item")
        _text(u.get("id"), "unresolved id")
        _text(u.get("dependency"), "dependency")
    tests = obj.get("tests")
    if (not isinstance(tests, dict) or not isinstance(tests.get("count"), int)
            or not isinstance(tests.get("failures"), int) or tests["count"] < 0
            or tests["failures"] < 0):
        raise ValueError("bad tests record")
    _text(tests.get("command"), "test command")
    return obj


def check(run, root=ROOT):
    role = role_of(run)
    base = root / "phase2" / "feasibility" / role
    inventory = files(base)
    missing = [name for name in REQUIRED if name not in inventory]
    if missing:
        raise ValueError("missing " + ", ".join(missing))
    if len((base / "SUMMARY.md").read_text(encoding="utf-8").split()) > 200:
        raise ValueError("SUMMARY.md exceeds 200 words")
    report = (base / "REPORT.md").read_text(encoding="utf-8")
    headings = [h.strip() for h in re.findall(r"^#{2}\s+(.+)$", report, re.M)]
    positions = []
    for section in SECTIONS:
        hits = [i for i, h in enumerate(headings) if h.lower().startswith(section.lower())]
        if not hits:
            raise ValueError(f"REPORT.md lacks section {section}")
        positions.append(hits[0])
    if positions != sorted(positions):
        raise ValueError("REPORT.md sections out of order")
    obj = validate_findings(json.loads((base / "findings.json").read_text(encoding="utf-8")), run)
    if not any(name.startswith("test_") and name.endswith(".py") for name in inventory):
        raise ValueError("no tests")
    count = leaks(base, private_ids(root / "local" / "phase2"))
    if count:
        raise ValueError(f"{count} file(s) contain real identifiers")
    return dict(run=run, status=obj["status"], files=len(inventory),
                findings=len(obj["findings"]), unresolved=len(obj["unresolved"]))


def receipt_path(run, root=ROOT):
    role_of(run)
    return root / "phase2" / "feasibility" / "receipts" / f"{run}.json"


def seal(run, root=ROOT):
    summary = check(run, root)
    base = root / "phase2" / "feasibility" / role_of(run)
    target = receipt_path(run, root)
    target.parent.mkdir(exist_ok=True)
    record = dict(version=1, run=run, status=summary["status"],
                  utc=datetime.now(timezone.utc).isoformat(), python=platform.python_version(),
                  base_commit=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root,
                                                      text=True).strip(),
                  contract=hashlib.sha256((root / "phase2/feasibility/CONTRACT.md").read_bytes()
                                          .replace(b"\r\n", b"\n")).hexdigest(),
                  files=files(base))
    with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as tmp:
        tmp.write((json.dumps(record, indent=2) + "\n").encode())
    try:
        os.link(tmp.name, target)  # Fails if a receipt already exists.
    finally:
        Path(tmp.name).unlink()
    return verify(run, root)


def verify(run, root=ROOT):
    base = root / "phase2" / "feasibility" / role_of(run)
    record = json.loads(receipt_path(run, root).read_text(encoding="utf-8"))
    if record.get("run") != run or record.get("files") != files(base):
        raise ValueError(f"receipt does not match current files for {run}")
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("check", "seal", "verify"))
    parser.add_argument("run")
    args = parser.parse_args()
    try:
        result = dict(check=check, seal=seal, verify=verify)[args.action](args.run)
    except (OSError, ValueError, json.JSONDecodeError) as error:
        raise SystemExit(f"{args.run}: {error}") from None
    if args.action != "check":
        result = dict(run=result["run"], status=result["status"], files=len(result["files"]))
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
