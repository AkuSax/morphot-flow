"""Write the local batch table and a counts-only summary. No transcript rows are read."""
import csv
import json
from pathlib import Path

from phase2.s05.batch.rules import group, summarize
from phase2.s05.release_map import parse

OUT = Path("local/phase2/s05/batch")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    grouped = group(parse())
    with (OUT / "batch_table.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(grouped[0].keys()))
        writer.writeheader()
        writer.writerows(grouped)
    summary = summarize(grouped)
    (OUT / "batch_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
