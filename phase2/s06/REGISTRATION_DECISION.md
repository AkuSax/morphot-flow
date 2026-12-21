# Registration decisions

These decisions apply before any expression outcome analysis. GO for a diagnostic permits only that diagnostic. The manual protocol remains in force. The proposed reduced audit has no authority to open outcomes.

| Question | Verdict | Evidence and uncertainty | Next action | User role |
|---|---|---|---|---|
| A. Original 13 donors | CONDITIONAL GO for image quality work. NO-GO for release. | All 24 coarse peaks lie within 4 µm per axis. Only 3 of 15 primary samples meet the local screen. All 288 original marks remain blank. | Check conflicts and resolve each sample under the existing gate or a signed replacement. | Independent reviewer needed. |
| B. Six TMA5 candidates | CONDITIONAL GO for image checks. NO-GO for inclusion. | Five of six pass the local screen. One control fails at 6.25 µm holdout p95. No source crop transform confirms these fits. | Retain the fixed origins. Adjudicate local discrepancies. Verify all six before rebuilding v2 tiles. | Reviewer needed. |
| C. Expanded 19 donors | NO-GO | Both new controls matter. One unresolved control prevents the proposed balanced eight-donor training pool after two four-donor evaluation groups. | Freeze eligible donors, split and training draws after registration. Reassess the tentative 13-donor plan if expansion fails. | Approve the final protocol. |
| D. Independent computation | GO for diagnostics. NO-GO for replacement. | Local vectors and whole-image peaks answer different questions. The overlay detector abstains on 235/360. Unrelated points can match. | Use spatial disagreement maps to guide adjudication. Require independent reference marks before calibration. | No action for computation. |
| E. AI visual assessment | NO-GO for acceptance decisions | Absolute accuracy is inconclusive. No independent reference validates the unchanged pairs. | Keep raw judgments separate. Do not scale this pilot. | None. |
| F. Review reduction | CONDITIONAL GO for triage | A random subset can estimate the failure burden in this frame. It cannot certify a sample. | Run the reduced queue first. Stop for adjudication if reliability fails. | One independent reader. |
| G. Minimum audit | GO for a descriptive first stage only | Two draws per sample give 60 unique overlays. Zero failures permit up to 16/360 at one-sided 95% confidence under perfect detection. | Use 68 presentations plus practice. Preserve the original census requirement. Obtain a second reader for publication. | A trained reader can substitute for the user. |
| H. Sweden | NO-GO for external scoring. | 25/25 grids pass the corrected scale check. Only 9 meet the local fiducial limit. No section passes every check. | Review 25 overviews and 84 crops. Resolve flags. Freeze Visium preprocessing, scoring and donor aggregation. | Separate reviewer needed later. |
| I. Full frozen extraction | NO-GO | The encoder pilot does not validate registration. | Keep extraction closed until eligibility and review approval. Then verify the frozen encoder and feature manifest. | Approve any amended gate. |
| J. Biological comparison | NO-GO | Registration, a final split, feature verification and atlas overlap controls remain open. | Lock the four-with-atlas, four-without-atlas and eight-without-atlas comparison. Keep test donors disjoint. Freeze exclusions, seeds, margin and uncertainty analysis. Require explicit outcome authorization. | Protocol and outcome authorization required. |

## Scope of the audit

For image-only engineering, no human work is necessary. For the first descriptive claim, the target is a one-sided upper bound below 5% for the 360 selected overlays if no failures occur. Sixty is the smallest tested equal allocation meeting that target. This choice does not optimize a biological outcome. A 30-item audit permits 34 failures. A two-item sample misses all three bad landmarks with probability 36/66. The risk is larger if the reader misses errors. The guarantee cannot cover unselected tissue.

For publication, preserve the original 288 plus 72 judgments unless a new protocol wins approval. An independent second reader should judge the same random subset without results. Report agreement and panel-specific click differences. Refer unresolved cases to an experienced microscopy reviewer. Obtain pathological review for tissue interpretation. The reviewer can be someone other than the project owner. The independent audit remains incomplete. No automated or human mark by itself proves tissue identity.

For a failed sample, inspect the same region in the source image and nuclear geometry. Check orientation, crop and scale before considering local warp. Keep the original evidence. Version any correction. Use fresh spatially separate checkpoints after refitting. Do not tune a warp to the audit landmarks. Defer the sample if the discrepancy persists.

