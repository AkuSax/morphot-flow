# Execution and verification • 2026-12-21

Baseline 047831a. The executive used GPT 6.3 Astra. The catalog provided Claude Opus 5.5 high and Haiku 5.5 medium. Independent microscopy review used GPT 6 Luna high after a declined assignment. The original Claude provider reached its quota on F, C and G. Antigravity offered Opus 5.5 high and Sonnet 5.5. Its third-party quota blocked all three renewed assignments. GPT 6.2 Sol medium completed the remaining review work from the shared evidence. No quota wait occurred.

## Checks

The first focused regression ran 288 tests in 417.258 s. It passed with one expected failure from the existing synthetic center-bias test. The later s07 suite passed 44 tests in 42.416 s. These runs overlap. The final human-only rerun passed 17 tests after removal of absolute code paths from the receipt. The final aggregate SHA-256 was 64d6653c555e4fcbdce124f1987028a2e47899f09ffed32100aa951faaa17748. The leak check found zero of 513 identifiers. The following commands reproduce the checks from the root.

    .\run.ps1 python -W error -m unittest phase2.s07.test_design phase2.s07.alternatives.test_burden phase2.s07.standards.test_geometry_budget phase2.s06.test_screen phase2.s06.audit.test_audit phase2.s06.ui.test_ui phase2.s06.challenge.test_challenge phase2.s06.adversary.test_adversary phase2.s06.geometry.test_detect phase2.s06.geometry.test_fields phase2.s06.visium.test_geometry phase2.s06.visium.test_fiducials_overlays phase2.production.registration.test_registration_s03 phase2.production.registration.test_review_ui_s04
    .\run.ps1 python -m unittest phase2.s07.test_points phase2.s07.test_design phase2.s07.test_dapi phase2.s07.human.test_reassess phase2.s07.standards.test_geometry_budget phase2.s07.alternatives.test_burden phase2.s07.geometry.test_geometry
    .\run.ps1 python -m phase2.s07.verify_release

The last check verified 38 unique studies, 30 unqualified audit samples, 28,517 original tiles, 11,088 point-scenario records and two protocol hashes. Identity retention was 1. Full-tile retention was 0. The earlier s04 provenance problem remains outside the focused tests. We did not rerun the entire historical suite.

## Scope and exceptions

Use [point replication](POINT_RESULTS.md) for all 21 samples. Use [image pilot](geometry/results/RUN_RECEIPT.md) only for B01. Early runs used different quadrature. The executive observed a preliminary 734.5 s B01 result before the later pilot replaced it. Use the archived receipts for the retained runs. The original frozen design was more extensive than the completed image analysis. The point replication and mask bounds do not replace full cohort image warps.

The Chrome connection failed twice. The shared browser showed NYU full access for ST-Net. We also inspected HisToGene, XFuse, DeepSpot and DeepSpot2Cell. The consolidated study table supersedes initial access failures. The reconstruction corrections supersede the preliminary series-only GEO interpretation. Public search gaps remain. We did not infer an absent file from an inaccessible service.

Raw literature, image caches, response links and donor mappings remain local. Commit only this directory and the appended state entry. No production changes.
