"""Verify every hash in FREEZE.sha256 against disk and run score_p2.sanity_checks(). Writes run_record.json["freeze_verification"].
No cohort data is read.  Model-weight entries (hf:/stardist:) are checked against model_weights_manifest.json here and against the
downloaded bytes on the VM."""
import hashlib
import json
import re
import sys
import time
from pathlib import Path

RUN = Path(__file__).resolve().parent
P2 = RUN.parent
REPO = P2.parents[2]                      # morphot_flow/


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def entries():
    for line in (P2 / "FREEZE.sha256").read_text(encoding="utf-8").splitlines():
        m = re.match(r"^([0-9a-f]+)\s+(\S+)$", line.strip())
        if m:
            yield m.group(1), m.group(2)


def manifest_hashes():
    m = json.loads((P2 / "frozen_gates/model_weights_manifest.json").read_text())
    out = {f"hf:HuSusu/MoLF/{k}": v["sha256"] for k, v in m["molf_checkpoints"].items()}
    u = m["uni2h_weights"]
    out[f"hf:{u['repo_id']}@{u['revision']}/pytorch_model.bin"] = u["pytorch_model.bin"]["sha256"]
    s = m["stardist_2D_versatile_he"]
    out["stardist:2D_versatile_he/python_2D_versatile_he.zip"] = s["zip_sha256"]
    for f in ("weights_best.h5", "thresholds.json"):
        out[f"stardist:2D_versatile_he/{f}"] = s["files"][f]["sha256"]
    return out


def verify():
    man = manifest_hashes()
    res, bad = [], []
    for h, name in entries():
        if name.startswith(("hf:", "stardist:")):
            got, how = man.get(name), "manifest"
        else:
            p = REPO / name
            got, how = (sha(p) if p.exists() else None), "file"
        ok = got == h
        res.append({"name": name, "frozen": h, "actual": got, "len": len(h), "ok": ok, "checked": how})
        if not ok:
            bad.append(name)
    return res, bad


if __name__ == "__main__":
    sys.path.insert(0, str(P2))
    sys.dont_write_bytecode = True
    import score_p2 as S
    res, bad = verify()
    sane = bool(S.sanity_checks())
    rec_p = RUN / "run_record.json"
    rec = json.loads(rec_p.read_text()) if rec_p.exists() else {}
    rec["freeze_verification"] = {"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "n_entries": len(res),
                                  "n_ok": sum(r["ok"] for r in res), "mismatches": bad, "sanity_checks": sane, "entries": res}
    rec_p.write_text(json.dumps(rec, indent=1))
    for r in res:
        print("OK " if r["ok"] else "BAD", r["len"], r["name"], r["checked"])
    print("sanity", sane, "mismatches", bad)
    sys.exit(1 if bad or not sane else 0)
