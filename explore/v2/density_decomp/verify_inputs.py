"""Verify frozen CPU inputs before a repeat fit. Exclude generated strict maps."""
import gzip
import json
from pathlib import Path
from vm_eval import O, GENES, digest

if __name__ == "__main__":
    with gzip.open("reference.json.gz") as f:
        ref = json.load(f)
    if digest(GENES) != ref["vocabulary"] or digest(Path("vm_build.py")) != ref["build"]:
        raise ValueError("vocabulary or mask code changed")
    if json.loads((O/"sections.json").read_text()) != ref["metadata"]:
        raise ValueError("section metadata changed")
    for i,s in ref["sections"].items():
        for name, expected in s["hashes"].items():
            if not name.startswith("strict/") and digest(O/name) != expected:
                raise ValueError(f"changed input {name}")
    print("Verified frozen inputs for",len(ref["sections"]),"sections")
