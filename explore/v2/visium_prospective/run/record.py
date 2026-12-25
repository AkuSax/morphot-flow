"""Assemble run_record.json from the verification logs and the VM operation log (times as reported by Compute Engine)."""
import datetime as dt
import json
from pathlib import Path

RUN = Path(__file__).resolve().parent
rec = json.loads((RUN / "run_record.json").read_text())
vms = [("2026-12-24T17:35:48Z", "2026-12-24T18:33:46Z", "preempted"), ("2026-12-24T18:34:47Z", "2026-12-24T19:34:17Z", "preempted"),
       ("2026-12-24T19:37:48Z", "2026-12-24T20:04:26Z", "preempted"), ("2026-12-24T20:08:15Z", "2026-12-24T20:39:59Z", "deleted after completion")]
t = lambda s: dt.datetime.fromisoformat(s.replace("Z", "+00:00"))
hours = [(t(b) - t(a)).total_seconds() / 3600 for a, b, _ in vms]
rec["vm"] = {"name": "morphot-p2run-gpu", "zone": "us-central1-c", "machine": "a2-highgpu-1g SPOT", "created_utc": vms[0][0],
             "instances": [{"created": a, "ended": b, "end": e, "hours": round(h, 2)} for (a, b, e), h in zip(vms, hours)],
             "total_hours": round(sum(hours), 2),
             "cost_estimate_usd": {"range": [round(sum(hours) * 1.1 + 0.3), round(sum(hours) * 2.0 + 0.7)],
                                   "note": "rough: assumed USD 1.1-2.0 per Spot A100 hour plus disks; not read from billing"}}
rec["vm_verification"] = json.loads((RUN / "logs/verify_vm.json").read_text())
rec["weights_verified"] = json.loads((RUN / "logs/weights_verified.json").read_text())
rec["cleanup"] = {"verified_utc": "2026-12-24T20:41:00Z", "command": "instances delete --delete-disks=all",
                  "morphot_p2run_vms_remaining": 0, "morphot_p2run_disks_remaining": 0}
rec["choices_fixed_before_any_count_was_opened"] = [l.strip(" *") for l in (RUN / "common.py").read_text().split('"""')[1].splitlines()[2:] if l.strip()]
rec["events"] = [
    "test_p2_e2e.py errored (2 tests) under run.ps1 because that environment lacks cv2; both frozen suites passed (37 + 52, 0 skips) under the system interpreter before any count was opened",
    "VM1: StarDist venv failed to build (no ensurepip, then no pkg_resources); rebuilt with virtualenv and setuptools<70 while the other stages ran; no result affected",
    "VM1, VM2, VM3 preempted (Spot); finished sections were reused from the bucket, unfinished ones recomputed from scratch",
    "scoring worker count changed 2 -> 6 and stage-wise uploads added between instances (scheduling only; scoring code unchanged)",
    "one visual StarDist overlay (GSM8427437) inspected while scoring was running, before any hypothesis result was seen",
    "analyze.py was run once on the 22 finished sections (all L, part of B-V) to check the code path; no analysis code or choice changed afterwards",
    "after unsealing: analyze.py gained descriptive summaries only (A1' minus A3, shuffled/correct r, H4 on matched genes); no confirmatory quantity changed",
    "after unsealing: test_common_mask_is_shared_by_all_arms first failed because it did not allow the frozen veto rule (PROTOCOL 2.3); it now requires every mask difference to be explained by that rule"]
rec["gcs"] = "gs://agrosbio-morphot-data/experiments/visium_prospective/run/"
(RUN / "run_record.json").write_text(json.dumps(rec, indent=1))
print(rec["freeze_verification"]["utc"], rec["vm"]["total_hours"], rec["vm"]["cost_estimate_usd"]["range"])
print(rec["choices_fixed_before_any_count_was_opened"])
