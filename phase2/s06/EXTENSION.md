# Optional cohort screen under a new protocol

This option cannot unlock the current protocol. Use it only with a calibrated reviewer and a prospective amendment. Fix the entire cohort before sampling. Do not select passing samples after inspection.

Suppose one sample has exactly three true failures among its 12 landmarks. With a perfect reviewer the probability of seeing no failure in seven random draws is C(9,7)/C(12,7) = 36/792 = 4.55%. Six draws give 9.09%. More failures reduce the miss probability. Seven is the smallest equal allocation with a miss probability below 5% for the all-clean decision.

For a single joint claim that every sample meets the rule, any bad sample must escape detection for the cohort to pass. The joint error probability cannot exceed that for one bad sample. This argument needs no independence across samples. It gives neither simultaneous sample intervals nor permission to remove failed samples and repeat. The guarantee applies to a fixed first-stage plus second-stage design before observing either stage.

Start with the 60 random items. If all pass and reliability checks pass, draw five more per sample from the ten remaining items. This gives 210 unique items. Any failure, ambiguity, flag or failed reliability check blocks the shortcut. Use full review and independent adjudication. Keep difficult cases separate. Do not count practice items, repeats or controls. Do not reinterpret a clean 60 as completion.

Reviewer error matters. The table in extension.json assumes independent misses on sampled bad landmarks. At 80% sensitivity the seven-draw guarantee fails. Correlated misses can invalidate even that model. A novice has unknown sensitivity. Four controls do not calibrate it. Use the 60-item descriptive audit for triage only. The current protocol still requires all 12 reviews per sample.

At 95% sensitivity the miss probability rises to 6.26%. At 90% it reaches 8.22%. These figures assume independent misses. No current reviewer has demonstrated the required sensitivity. We disabled the operational extension after adversarial review. The analytical routine only calculates probabilities and tests the proposed sample allocation. It cannot write queues or authorize extraction.
