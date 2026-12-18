# Model worker

Implement fit_predict and tests for a training mean, ridge and small deterministic CPU MLP. Use NumPy and scikit-learn. Fit preprocessing on training rows only. Use fixed hyperparameters for the smoke test. Reject empty training data for these methods. At k=0 these baselines are unavailable. Test shape, seed reproducibility, singleton gene output, malformed input and query-batch invariance. Avoid BLAS oversubscription.

In the summary, specify the next experiment with a shared image encoder and an RNA encoder. Compare paired training, composition-based atlas retrieval and a VOICE-inspired retrieval plus regression model. Keep paired reference images separate from the independent RNA-only atlas. Specify the conversion from single-cell reference profiles to niche targets. Include assay scale and panel alignment.

Defer transport, flow matching, downloads and real training. Read [VOICE](https://arxiv.org/abs/2608.08366) only if needed. A simplified retrieval baseline must carry its own name.
