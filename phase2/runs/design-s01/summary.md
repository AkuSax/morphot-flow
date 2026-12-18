# Design checks

Python 3.12.15 and NumPy 2.5.4 passed all 14 synthetic tests.
Inputs included disease groups, patient and sample labels, held-out sets, truth and predictions.
The tests checked nested draws at 0, 1, 2, 4, 8 and all eligible patients.
They checked equal sample weights, row permutations, exact predictions, missing values and degeneracy counts.
A reversal within samples gave PCC −1 despite a pooled PCC above 0.99.

The tests establish no biological effect.
The proposal in `phase2/design/PLAN.md` compares paired patient PCCs at four training patients.
It includes validation costs, paired uncertainty and a separate external cohort.
Next, integrate both functions into the synthetic benchmark.
Freeze the comparison before access to real outcomes.
