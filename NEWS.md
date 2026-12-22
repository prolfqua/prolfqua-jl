# prolfqua-jl

## Prolfqua.jl 0.1.0

- First Julia implementation of prolfqua: `AnalysisConfiguration`, `LFQData`, `transform_lfqdata` (`robscale`, `log2`, `none`), `aggregate_lfqdata` (medpolish), and `build_contrast_analysis` with the `lm` method (weighted or unweighted, limma-moderated Wald contrasts)
- `squeeze_var` ports limma's `squeezeVar`, including the `fitFDistUnequalDF1` estimator that limma ≥ 3.62 uses for unequal residual df
- `Prolfqua.Limma` ports limma 3.68.5: `lm_fit`, `make_contrasts`, `contrasts_fit`, `ebayes` (with `trend`, `robust` and `legacy`), `treat`, `top_table`, `top_treat`, `decide_tests` (`separate`, `global`), `voom`, `vooma`, `remove_batch_effect`, `squeeze_var` (with covariate and `robust`) and `p_adjust`
- `Prolfqua.Limma` matches R limma 3.68.5 to a relative 1e-8 (most values to 1e-12) on complete data, missing values, observation and array weights, a design with intercept, a rank-deficient design, and counts (voom)
- Not ported from limma: blocks and `duplicateCorrelation`, `arrayWeights`, `voomaLmFit`, robust `lmFit`, `decideTests` methods `hierarchical` and `nestedF`, gene-set tests, plots
- Results match R prolfqua 1.34.0 on three simulated datasets (protein, peptide with aggregation, two-factor with interaction)
