# prolfqua-jl

## Prolfqua.jl 0.1.0

- First Julia implementation of prolfqua: `AnalysisConfiguration`, `LFQData`, `transform_lfqdata` (`robscale`, `log2`, `none`), `aggregate_lfqdata` (medpolish), and `build_contrast_analysis` with the `lm` method (weighted or unweighted, limma-moderated Wald contrasts)
- `build_contrast_analysis` methods `limma` (parameters `weights`, `trend`, `robust`), `limma_voom` (also `span`), `limpa` and `limpa_nested` (`span`, `trend`, `robust`), with the results of R prolfqua 1.35.1; `limpa_nested` takes peptides and quantifies the proteins itself
- Methods for proteins that miss a whole group, as in R prolfqua 1.35.1: `lm_impute` (parameters `weights`, `lod`, `lod_weight`, `borrow_method`, `df_method`), `limma_impute` and `limma_voom_impute` (those of `limma` and `limma_voom`, `lod`, `df_method`). They enter missing values at the limit of detection; `lm_impute` with `lod_weight` `detection`, `detection_p0_sample`, `tobit` or `posterior` weighs them by a detection curve. Contrasts of such proteins have `estimate_type` `lod_imputed`
- `aggregate_lfqdata(method = "limpa")` quantifies proteins with limpa, with standard errors in `limpa_se` (configuration field `opt_se`), which the method `limpa` uses; `impute_only = true` fills in missing peptide values instead
- `get_missing()` lists the features and contrasts an analysis could not estimate
- Differences to R prolfqua: `limma` and `limma_voom` take any weight column per observation (R uses the first value of each sample when the column is not a configured one); the limpa aggregation also takes proteins with one peptide each (R stops); `lm_impute` with `borrow_method = "vcov"` borrows sigma for a protein with a coefficient none of the lending proteins has (R leaves out the variance of that coefficient, so the standard error is too small); no parameters `plot` and `prefix`
- `squeeze_var` ports limma's `squeezeVar`, including the `fitFDistUnequalDF1` estimator that limma ≥ 3.62 uses for unequal residual df
- `Prolfqua.Limma` ports limma 3.68.5: `lm_fit`, `make_contrasts`, `contrasts_fit`, `ebayes` (with `trend`, `robust` and `legacy`), `treat`, `top_table`, `top_treat`, `decide_tests` (`separate`, `global`), `voom`, `vooma`, `remove_batch_effect`, `squeeze_var` (with covariate and `robust`) and `p_adjust`
- `Prolfqua.Limma` matches R limma 3.68.5 to a relative 1e-8 (most values to 1e-12) on complete data, missing values, observation and array weights, a design with intercept, a rank-deficient design, and counts (voom)
- `Prolfqua.Limma` fits correlated samples (`lm_fit` with `block`, `duplicate_correlation`) and estimates the reliability of samples (`array_weights`)
- `Prolfqua.Limpa` ports limpa 1.4.2 completely: detection probability curves (`dpc`), protein quantification with standard errors (`dpc_quant`), differential expression (`dpc_de`), imputation, filters, simulation, and readers for DIA-NN, Spectronaut, FragPipe and MaxQuant; differences to limpa are listed in its help
- limpa's plots need Makie.jl (e.g. `using CairoMakie`), reading `.parquet` files needs DuckDB.jl (`using DuckDB`)
- Protein values of `dpc_quant` agree with R to 1e-6 for most proteins and to about 1e-3 for the rest, because R's optimiser stops early
- Not ported from limma: `arrayWeights` with `method = "reml"`, duplicate spots, `voomaLmFit`, robust `lmFit`, `decideTests` methods `hierarchical` and `nestedF`, gene-set tests, plots
- Model formulas follow R: `+`, `-`, `*`, `:`, parentheses, `0 +` or `- 1` for no intercept, column names with dots; the string is parsed, never run as code
- Input that R prolfqua rejects raises an `ArgumentError` instead of returning numbers: duplicate keys, missing keys, Inf or NaN responses, a response not on the log scale, peptide-level data in a protein-level method, two files with the same sample name, unknown, empty or cancelling contrast groups, collinear designs, and data in which no feature can be fitted
- `transform_lfqdata(method = "log2")` warns and leaves data unchanged that are already transformed
- A missing weight leaves out that observation; a negative weight fails only that feature, with a warning
- `LFQData` copies its data and configuration, `data_long()` returns a copy, and `adjust_p_values()` returns a new table (argument `group_by_col`, as in R)
- `aggregate_lfqdata()` leaves out samples without observations
- `top_table()` keeps coefficients named like a result column (`F` and `F.1`)
- Works on Julia 1.12 and 1.13
- Results match R prolfqua on simulated data (protein, peptide with aggregation, two-factor with interaction, and edge cases of weights, formulas and missing groups); the R versions are in `Prolfqua/test/reference/fixtures/sessionInfo.txt`
