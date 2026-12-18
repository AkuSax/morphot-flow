# Evaluation worker

Implement draw and score. Use a seeded stratified ordering so increasing k gives nested subsets. Include both disease groups at k >= 2 when available. Reject invalid k, missing strata, duplicate IDs and unknown heldout IDs. Test k=0, 1, 2, 4, 8 and all. Keep all samples from each patient together. Use identical draws for all methods. Plan at least five distinct draws where possible. Report healthy and fibrotic k=1 results separately. Repeated draws do not increase patient count.

Compute Pearson correlation for each gene within each sample. Exclude constant truth from PCC and count it. Score constant predictions as zero for variable truth. Count all degenerate gene/sample pairs once. Average genes within sample and samples within patient. Compute MSE across all entries per sample then average samples within patient. Test unequal sample sizes, exact predictions, permutations, constant targets and missing observations. Include a test where between-sample offsets would inflate pooled correlation.

Propose how to handle validation labels within the k-patient budget. Define one primary comparison before opening real outcomes. Include patient-level paired uncertainty and a separate cross-cohort test. Keep test labels out of model selection.
