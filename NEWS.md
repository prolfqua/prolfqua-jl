# prolfqua-jl

## Prolfqua.jl 0.1.0

- First Julia implementation of prolfqua: `AnalysisConfiguration`, `LFQData`, `transform_lfqdata` (`robscale`, `log2`, `none`), `aggregate_lfqdata` (medpolish), and `build_contrast_analysis` with the `lm` method (weighted or unweighted, limma-moderated Wald contrasts)
- `squeeze_var` ports limma's `squeezeVar`, including the `fitFDistUnequalDF1` estimator that limma ≥ 3.62 uses for unequal residual df
- Results match R prolfqua 1.34.0 on three simulated datasets (protein, peptide with aggregation, two-factor with interaction)
