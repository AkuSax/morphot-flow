"""One table over every result file. python summary.py [DIR]   (default: the copy at home)"""
import json
import sys
from pathlib import Path

D = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "local/explore/h11/runs"
print(f"{'H11':20}{'section':>9}{'public':>8}{'ratio':>7}{'organ':>7}{'+300':>7}{'+1000':>7}")
for f in sorted(D.glob("H11*.json")):
    if "rows" not in f.name:
        d = json.loads(f.read_text())
        t, m = d["table"], d["metrics"]
        print(f"{f.stem[4:] or 'uni2h_56':20}{t['all_public']['within']:9.3f}{t['all_public']['arm']:8.3f}{m['within_over_all_public']:7.2f}"
              f"{m['within_over_organ']:7.2f}{t['adapted_300']['arm']:7.3f}{t['adapted_1000']['arm']:7.3f}")
for f in sorted(D.glob("H1[2-9]*.json")):
    if "rows" not in f.name:
        m = json.loads(f.read_text())["metrics"]
        print(f.stem, {k: round(v, 3) if isinstance(v, float) else v for k, v in m.items() if k not in ("r", "closes", "type_r")})
