# prolfqua-jl

## prolfquapb 0.1.0

- The web app now discovers report inputs, compatible models, default choices and typed settings from the server. Use `lookup_facade` and `facade_schema` to inspect a registered model in Julia.

- The web app discovers normalization choices from the loaded Prolfqua methods and displays labels from the normalization catalogue.

- The web app now offers TIC, median scaling, PQN, RLR, RlrMA and LoessF for normalization previews and differential expression. VSN remains the default.

- The `prolfquapb-jl` image serves the shared interface, including its logos and workspace links, independently at `/prolfqua/julia` behind the portal.

- Compare log₂ fold changes and FDRs side by side for matched proteins or peptides in one contrast. Choose a pair when comparing three or more analyses.
- Select a volcano point to locate its row or select a row to highlight its point. Table filters update the volcano.
- The normalization heatmap shows up to 500 features ranked by raw CV. It clusters the normalized rows and samples, with a sample dendrogram and group colors above the matrix.
- The bundled web app keeps displaying plots and result tables in open tabs after a server update replaces the previous web files.
- `binomial_nested` and `binomial_firth_nested` test every protein whose samples have the same number of detected peptides within each group, as in R prolfqua 1.35.3. A protein with every peptide detected in every sample has p-value 1. A constant difference between the groups gets its p-value and enters the combined test of `hurdle_nested`.
- `hurdle_nested` keeps proteins without an intensity estimate, as in R. Their result has the detection test only and no fold change.
- Stabilize confidence intervals and p-values for nested mixed models when the residual variance is close to zero.
- Run the Julia server and shared TypeScript client in a Linux container on ARM64 or AMD64. Local Julia sessions still listen on loopback by default.
- Run differential expression in the shared prolfquapb-web client. Name, reopen, compare and delete analyses, inspect volcano plots and tables, and download contrast Parquet files, workbooks, exploreDE H5AD files and analysis settings.
- Upload APB ZIPs, restore saved analyses from R or Julia, and download the updated APB. Sample annotations now accept XLSX alongside CSV and TSV.
- Preview all four normalizations for the included samples. Inspect the intensity distributions, variability, mean–SD trends, heatmap, PCA and variance explained by group. The optional null-split check runs limma on the same sampled features in each comparison.
- `make web` serves the existing TypeScript app from Julia. Open one of the 12 staged benchmarks, edit or reset the sample table, inspect QC and group missingness, and reopen or delete the private workspace.
- `LFQData_from_apb` reads a level of an APB Parquet result into `Prolfqua.LFQData`. Choose measurements, sample factors and feature annotations by catalog key or literal name. The reader also accepts a parsed result and supports Prozor assignments.

## Prolfqua.jl 0.1.0

- Loading the standalone ProlfquaNormalization package adds six methods to `transform_lfqdata` and `list_normalization_methods()`. TIC, median and PQN take raw intensities. RLR, RlrMA and LoessF work on log2 intensities.

- Added twelve methods for peptide counts, detection, robust and rank regression, peptide contrasts and mixed effects. All 20 R model names are available. The [comparison notes](web/README.md#comparing-results) describe numerical differences.

- `transform_lfqdata` now supports `vsn` on raw intensities and `robscale_lowcv` using the least variable half of complete features.
- `AnalysisConfiguration` can name an identification q-value column. `settings(lfq)` returns the input calls and their arguments, including the APB read when present.
- First Julia implementation of prolfqua: `AnalysisConfiguration`, `LFQData`, `transform_lfqdata` (`robscale`, `log2`, `none`), `aggregate_lfqdata` (medpolish), and `build_contrast_analysis` with the `lm` method (weighted or unweighted, limma-moderated Wald contrasts)
- `build_contrast_analysis` methods `limma` (parameters `weights`, `trend`, `robust`), `limma_voom` (also `span`), `limpa` and `limpa_nested` (`span`, `trend`, `robust`), with the results of R prolfqua 1.35.2; `limpa_nested` takes peptides and quantifies the proteins itself
- Methods for proteins that miss a whole group, as in R prolfqua 1.35.2: `lm_impute` (parameters `weights`, `lod`, `lod_weight`, `borrow_method`, `df_method`), `limma_impute` and `limma_voom_impute` (those of `limma` and `limma_voom`, `lod`, `df_method`). They enter missing values at the limit of detection; `lm_impute` with `lod_weight` `detection`, `detection_p0_sample`, `tobit` or `posterior` weighs them by a detection curve. Contrasts of such proteins have `estimate_type` `lod_imputed`
- `aggregate_lfqdata(method = "limpa")` quantifies proteins with limpa, with standard errors in `limpa_se` (configuration field `opt_se`), which the method `limpa` uses; `impute_only = true` fills in missing peptide values instead
- `get_missing()` lists the features and contrasts an analysis could not estimate, also those of an imputing method that no observed value enters
- `register_facade` adds a method; a package calls it in its `__init__` function
- Differences to R prolfqua: a missing value in a column the model names is an error (R's `lm` leaves out those samples, its matrix methods stop); no parameters `plot` and `prefix`
- `squeeze_var` ports limma's `squeezeVar`, including the `fitFDistUnequalDF1` estimator that limma ≥ 3.62 uses for unequal residual df
- `Prolfqua.Limma` ports limma 3.68.5: `lm_fit`, `make_contrasts`, `contrasts_fit`, `ebayes` (with `trend`, `robust` and `legacy`), `treat`, `top_table`, `top_treat`, `decide_tests` (`separate`, `global`), `voom`, `vooma`, `remove_batch_effect`, `squeeze_var` (with covariate and `robust`) and `p_adjust`
- `Prolfqua.Limma` matches R limma 3.68.5 to a relative 1e-8 (most values to 1e-12) on complete data, missing values, observation and array weights, a design with intercept, a rank-deficient design, and counts (voom)
- `Prolfqua.Limma` fits correlated samples (`lm_fit` with `block`, `duplicate_correlation`) and estimates the reliability of samples (`array_weights`)
- `Prolfqua.Limpa` ports limpa 1.4.2 completely: detection probability curves (`dpc`), protein quantification with standard errors (`dpc_quant`), differential expression (`dpc_de`), imputation, filters, simulation, and readers for DIA-NN, Spectronaut, FragPipe and MaxQuant; differences to limpa are listed in its help
- limpa's plots need Makie.jl (e.g. `using CairoMakie`), reading `.parquet` files needs DuckDB.jl (`using DuckDB`)
- Protein values of `dpc_quant` agree with R to 1e-6 for most proteins and to about 1e-3 for the rest, because R's optimiser stops early
- Not ported from limma: `arrayWeights` with `method = "reml"`, duplicate spots, `voomaLmFit`, robust `lmFit`, `decideTests` methods `hierarchical` and `nestedF`, gene-set tests, plots
- Model formulas follow R: `+`, `-`, `*`, `:`, parentheses, `0 +` or `- 1` for no intercept, column names with dots; the string is parsed, never run as code
- Input that R prolfqua rejects raises an `ArgumentError` instead of returning numbers: duplicate keys, missing keys, Inf or NaN responses, a response not on the log scale, peptide-level data in a protein-level method, two files with the same sample name (also before an aggregation), unknown, empty or cancelling contrast groups, contrasts with the same name or named `avg_` followed by the name of another contrast, collinear designs, and data in which no feature can be fitted
- `transform_lfqdata(method = "log2")` warns and leaves data unchanged that are already transformed
- A missing weight leaves out that observation; a negative weight fails only that feature, with a warning
- `LFQData` copies its data and configuration, `data_long()` returns a copy, and `adjust_p_values()` returns a new table (argument `group_by_col`, as in R)
- `aggregate_lfqdata()` leaves out samples without observations
- `top_table()` keeps coefficients named like a result column (`F` and `F.1`)
- Works on Julia 1.12 and 1.13
- Results match R prolfqua on simulated data (protein, peptide with aggregation, two-factor with interaction, and edge cases of weights, formulas and missing groups); the R versions are in `Prolfqua/test/reference/fixtures/sessionInfo.txt`
