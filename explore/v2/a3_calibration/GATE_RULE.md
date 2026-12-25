# Gate A2 rule, written 2026-12-23 13:45 after HEST and before any external row was computed

Seen so far: HEST only (cache/hest.json). The 39 external sections were used in earlier work, so this is a fixed rule on exploratory data, not a confirmation.

- Primary design: 300 cells in four chosen regions, one region per fold. Spread cells are secondary.
- Clean default: Gamma = I. Selection rule for the comparison: leave-one-region-out CV argmin for every arm (GCV mis-tunes Sigma on HEST). Ridge is also compared at its best rule.
- A Sigma variant (cap or signal) becomes the default only if its mean gain over ridge under the same rule is positive in all four primary cells (frozen and LoRA, small and wide panels)
  and the pooled gain over the 8 studies is positive with one-sided sign-flip p < .05 on both backbones. The public MLP is reported and must not reverse the sign.
- Otherwise the default is ridge. Its selection rule is the one with the best HEST mean over both designs unless it fails to beat the public model externally.
- signal is preferred to cap only if it is at least as good: cap has a constant (400) that was picked on the external sections.
- Neighbourhood features: bandwidth from HEST. Real lift means a positive gain on HEST and on both external backbones.
