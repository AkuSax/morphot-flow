# Biology stream summary (P0, updated for measurement error)

**Status:** P0 deliverables and the measurement-error assignment are written. Scientific sufficiency is for the coordinator to judge.

**Literature.** Six sources were opened for P0: CGL-Linear (arXiv:2609.32857), STP-BENCH (arXiv:2609.05956), sCellST (Nat Commun, DOI 10.1038/s41467-025-67965-1), Tsang et al. (arXiv:2611.13649), BCARP (arXiv:2610.35167) and HEST-1k (arXiv:2406.16192). STORM (arXiv:2604.03630) was opened later. None has a composition-only control. CGL, sCellST and BCARP use public HEST cohorts, so replication independence is unverified. No evidence of benefit from OT, GNN or flow over ridge under composition control was found.

**Programs.** Kidney candidate primary: Hallmark HYPOXIA (200 genes, organ-agnostic). Brain: no defensible primary endpoint. Bowel exercise: Hallmark WNT (42 genes). Seeded-random negative controls are materialized at lock. Gene lists were transcribed by a summarizing fetch.

**Measurement error.** Own result: noisy composition at reliability 0.92, 0.74 and 0.50 reproduces gains of 0.003, 0.015 and 0.034, so the observed +0.0045 lies inside the artefact range. Errors-in-variables and sensitivity methods are textbook. The possibly new part is correlated errors from one image, a tipping point, and reanalysis of published gains. Novelty is not established. H&Enium (bioRxiv 10.1101/2025.07.22.665986) was not opened, because bioRxiv returned rate limits, Europe PMC 503, and no published version was found. The STORM baselines contain no composition. CellViT per-class F1 on PanNuke (not colon) is 0.36 to 0.73; this does not convert to reliability. Independent truth options: pathologist-labelled colon nuclei (cheapest), protein imaging on serial sections (best, no public paired colon set found), and HEST TENX89 to 92 and Oliveira Xenium records (same-section status unverified; Xenium labels are RNA-derived). A 4-to-5-donor design is outlined.

**Validator and tests.** `streams/biology/validate_programs.py` and 11 tests pass under the project Python.

**Caveats.** Thresholds are provisional. No kidney or brain expression was opened, and no datasets or cloud resources were used. Download and GCP requests in the coordinator notes were not acted on.

**Next dependency.** Coordinator lock. Retry H&Enium once the rate limit resets, and check Nature Genetics or the 10x methods for section identity.
