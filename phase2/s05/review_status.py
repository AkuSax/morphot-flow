"""Coordinator-only aggregate registration status. Never unlocks outcomes."""
from pathlib import Path
import json
from phase2.production.registration.blinded_review import read_review_csv, score_review_marks

LOCAL = Path("local/phase2")
PACKAGES = {
    "original": (LOCAL/"registration-s03/blinded_review_sheet.csv", LOCAL/"b1-s01/vm/overlay_key.json",24),
    "expansion": (LOCAL/"s05/tma5_review/review.csv",LOCAL/"s05/tma5_review/overlay_key.json",6),
}


def check(sheet, key, n):
    result = score_review_marks(read_review_csv(sheet),json.loads(key.read_text(encoding="utf8")),
                                expected_total_overlays=n*12,strict=True)
    cohort = result["cohort"]
    if len(result["per_sample"]) != n or any(r["n_expected"] != 12 for r in result["per_sample"].values()):
        raise ValueError("Unexpected landmark allocation")
    return dict(samples=n,expected=n*12,blank=cohort["total_blank"],
                complete=cohort["review_complete"],
                passed=cohort["review_complete"] and cohort["threshold_attained"])


if __name__=="__main__":
    print(json.dumps({name:check(*args) for name,args in PACKAGES.items()},indent=2))
