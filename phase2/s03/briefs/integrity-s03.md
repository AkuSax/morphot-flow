# Worker Brief: `integrity-s03` — Unified Receipt Integrity and Reporting Accuracy

- **Run ID:** `integrity-s03` (Priority: P1, Wave 2)
- **Read first:** `AGENTS.md`, `phase2/s03/CONTRACT_S03.md`, `phase2/s03/handoff_s03.py`, `phase2/validity/provenance/provenance-s02/verifier.py`, `phase2/validity/provenance/provenance-s02/PROVENANCE_ATTESTATION.json`, `phase2/b1/receipt_audit.py`, `phase2/feasibility/handoff.py`, `phase2/validity/handoff.py`, `phase2/validity/handoff_s02.py`.
- **Write boundaries (ONLY):**
  - Production code & tests: `phase2/production/integrity/` (`__init__.py`, `unified_verifier.py`, `reconstruction_addendum.py`, `test_integrity_s03.py`)
  - `s03` report, findings & additive correction: `phase2/s03/reports/integrity-s03/` (`__init__.py`, `SUMMARY.md`, `REPORT.md`, `findings.json`, `RECONSTRUCTION_REPORTING_ADDENDUM.md`)
  - Scratch: `local/phase2/integrity-s03/`
- **Preserve untouched:** Every historical receipt, report, attestation, and audit directory!

## Part A — Unified Historical and Current Receipt Verification Command

Implement a single documented production verification CLI and API:
`.\run.ps1 python -m phase2.production.integrity.unified_verifier [--json-out PATH] [--strict-provenance]`

Covering all four receipt generations:
1. **Six feasibility receipts** (`phase2/feasibility/receipts/{recovery,reconstruction,reference}-{s01,s02}.json`).
2. **Six original `s01` validity receipts** (`phase2/validity/receipts/*-s01.json`).
3. **Six corrective `s02` validity receipts** (`phase2/validity/receipts/*-s02.json`).
4. **All newly sealed `s03` receipts** (`phase2/s03/receipts/*-s03.json`, gracefully handling `0` or `N` present `s03` receipts before/after final coordinator sealing, and supporting `--require-s03-count 10` when requested).

Resolve all five gaps flagged by the independent review:
1. **Automatic historical seal-commit resolution for superseded shared-directory receipts:** For `recovery-s01`, `reconstruction-s01`, and `reference-s01` (whose `phase2/feasibility/<role>/` directories were later overwritten by `*-s02`), automatically resolve the commit that first introduced/sealed `phase2/feasibility/receipts/<run>.json` via Git history (`git log --diff-filter=A` / commit tree lookup, e.g. `ec5bcec`) and verify the immutable receipt's file hashes and contract hash against **that historical Git tree**, while also reporting `live_tree_superseded=True` so 18/18 historical receipts are verified accurately without false `9/12` live-tree failures!
2. **Full deep validation (unlike `handoff_s02.verify`'s shallow check):** For every receipt across all four generations (`feasibility`, `validity-s01`, `validity-s02`, `s03`), validate JSON schema + duplicate-key rejection, run identity, contract SHA-256 against the appropriate contract file (at seal commit for historical or live tree for current), status agreement with `findings.json`, and complete bidirectional file inventory + CRLF-normalized SHA-256 hashes (detecting missing, extra, or modified files).
3. **Artifact integrity vs Git provenance separation + `panel-s01` attestation:** Explicitly separate `artifact_integrity_pass` from `git_provenance_pass`, identify unreachable `base_commit`s (`0dbd8ae` in `panel-s01`), verify and preserve `phase2/validity/provenance/provenance-s02/PROVENANCE_ATTESTATION.json` (`artifact_intact_provenance_gap`), and detect any unattested subsequent receipt modifications (`git log` on receipt file > 1 commit) or live working-tree receipt tampering!
4. **Clean-clone compatibility:** Must succeed cleanly in `git clone --no-local` where `0dbd8ae` is absent from `.git/objects`.
5. **Machine-readable consolidated verification report:** Return and optionally write a complete deterministic JSON report summarizing counts by generation (`feasibility_6`, `validity_s01_6`, `validity_s02_6`, `s03_N`), per-receipt integrity/provenance classifications, and overall status.

Test historical supersession, missing/unreachable commits (including a real temporary `git clone --no-local` or isolated temp Git repo test!), receipt tampering, artifact tampering, extra files, contract changes, malformed JSON/duplicate keys, and `s03` dual-directory (`production/<role>` + `s03/reports/<run>`) receipts.

## Part B — Independent Verification of the Reconstruction Reporting Discrepancy

Inspect `local/phase2/panel-s02/` (`existing_s01_verification.json`, `comparisons.json`, `all24_summary.json`) if present locally (and test `reconstruction_addendum.py` on deterministic synthetic summary fixtures so unit tests run anywhere without `local/`!):
- Independently measure across the 20 locally reconstructed samples:
  - Exact array equality (`np.array_equal` / bitwise SHA-256): RNA count matrices `Y` (`19/20` exact `v1` + `1/20` `B19` exact `v1 + zero VPREB3` = `20/20`), image features `X` (`20/20`), `row_id` & `tile_coords` (`20/20`), discrete registration grid peak coordinates `(dx_um, dy_um)` (`20/20`).
  - Floating-point registration correlation diagnostics (`r_peak`, `r_zero`, etc.): check `reg_bitwise_exact` (`0/20` or exact measured count) vs `reg_max_abs_diff` (`~3.391e-9`, well within `1e-6` numerical tolerance).
- Write an **additive** reporting correction in `phase2/s03/reports/integrity-s03/RECONSTRUCTION_REPORTING_ADDENDUM.md` (without touching `panel-s02/REPORT.md` or `REPORT_S02.md`) and implement `classify_array_comparison(a, b, *, atol=1e-6)` in `reconstruction_addendum.py` strictly distinguishing `bitwise_identical`, `exact_value_equal`, `within_float_tolerance`, and `exceeds_tolerance`.

Validate before returning:
`.\run.ps1 python -W error -m unittest discover -s phase2/production/integrity -p "test_*.py" -v`
`.\run.ps1 python -m phase2.s03.handoff_s03 check integrity-s03`
