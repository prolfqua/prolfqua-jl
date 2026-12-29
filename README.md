# prolfqua-jl

Julia port of the R packages [prolfqua](https://github.com/fgcz/prolfqua) and [prolfquapb](https://github.com/prolfqua/prolfquapb).

Packages in this repository:

- `Prolfqua/`: Prolfqua.jl, the core (data model, transforms, aggregation, models, contrasts)
- [prolfquapb](prolfquapb/): read AnnData Proteomics Bridge results into Prolfqua with [ApbCatalog.jl](https://github.com/anndata-omics-bridge/ApbCatalog.jl)

The [native Julia web server](web/) opens staged benchmarks and APB ZIPs in the shared [prolfquapb-web](https://github.com/prolfqua/prolfquapb-web) TypeScript app. Build the client once, run `make web` and open [the local app](http://127.0.0.1:8772/prolfqua) to edit samples, inspect quality plots, compare normalizations and fit differential expression models. See the [web instructions](web/README.md) for exports and numerical comparisons against R.

## Status

The Julia tests compare these features against [R reference outputs](Prolfqua/test/reference/fixtures/sessionInfo.txt). See the [numerical differences](web/README.md#comparing-results) for the benchmark fits.

- `AnalysisConfiguration`, `LFQData`
- `transform_lfqdata`: `vsn` (the default single-stratum affine fit of R vsn 3.80.0, with [optimizer differences on diaPASEF](web/README.md#try-a-benchmark)), `robscale`, `robscale_lowcv`, `log2`, `none`
- `aggregate_lfqdata`: medpolish, limpa
- `build_contrast_analysis`: formulas in R's syntax, invalid input rejected as in R
  - `lm`: weighted least squares per feature, moderated Wald contrasts
  - `limma`, `limma_voom`: linear models of all features, with precision weights in `limma_voom`
  - `lm_impute`, `limma_impute`, `limma_voom_impute`: contrasts for proteins that miss a whole group, with missing values entered at the limit of detection
  - `limpa`, `limpa_nested`: limpa's linear model, from protein values or from peptides
  - `deqms` and `deqms_voom` moderate variance by peptide count
  - `rlm` uses Huber weights. `rfit` and `rfit_impute` use Wilcoxon rank scores
  - `firth`, `binomial_nested` and `binomial_firth_nested` model detection. `hurdle_nested` combines detection and intensity evidence
  - `ropeca_nested` and `ropecaV2_nested` summarize peptide contrasts. `lmer_nested` fits crossed peptide and sample random intercepts with Satterthwaite tests
- `get_contrasts`, `get_missing`
- `Prolfqua.Limma`: port of limma 3.68.5 with limma's function names in snake_case
  - `lm_fit`, `make_contrasts`, `contrasts_fit`, `ebayes` (trend, robust), `treat`
  - `top_table`, `top_treat`, `decide_tests`
  - `voom`, `vooma`, `remove_batch_effect`, `squeeze_var`, `p_adjust`
  - `duplicate_correlation`, `array_weights`
- `Prolfqua.Limpa`: port of limpa 1.4.2, all functions, names in snake_case
  - `read_diann`, `read_spectronaut`, `read_fragpipe`, `read_maxquant`
  - `dpc`, `dpc_quant`, `dpc_de`
  - plots with Makie.jl loaded, `.parquet` files with DuckDB.jl loaded

For fully detected proteins, the bounded binomial models can return a p-value of one where the R wrapper returns a missing value. Julia uses the fitted covariance at unit dispersion even when the residual variance is exactly zero. This can change the number of tests in the FDR adjustment. For partially detected proteins with exactly zero dispersion, the detection test stays undefined so the hurdle test uses intensity alone. The tests keep the original R results and compare the bounded estimates with a [separate R calculation](Prolfqua/test/reference/generate_r_fixtures.R) using `vcov(fit, dispersion = 1)`.

## Example

```julia
using Prolfqua, CSV, DataFrames

config = AnalysisConfiguration(file_name = "sample", sample_name = "sampleName", factors = ["group_"],
                               hierarchy = ["protein_Id", "peptide_Id"], work_intensity = "abundance",
                               nr_children = "nr_children", is_response_transformed = true)
lfq = LFQData(CSV.read("peptides.csv", DataFrame), config)
proteins = aggregate_lfqdata(transform_lfqdata(lfq; method = "robscale"))
analysis = build_contrast_analysis(proteins, "~ group_", ["A_vs_Ctrl" => "group_A - group_Ctrl"])
get_contrasts(analysis)
```

Other methods, with parameters and from peptides:

```julia
contrasts = ["A_vs_Ctrl" => "group_A - group_Ctrl"]
build_contrast_analysis(proteins, "~ group_", contrasts; method = (name = "limma", trend = true, robust = true))
build_contrast_analysis(proteins, "~ group_", contrasts; method = (name = "lm_impute", lod_weight = "detection"))
build_contrast_analysis(transform_lfqdata(lfq), "~ group_", contrasts; method = "limpa_nested")
list_facades()
```

Limma on a features × samples matrix:

```julia
using Prolfqua.Limma

fit = lm_fit(y, design; coef_names = ["groupA", "groupB"], genes = protein_ids)
cm = make_contrasts(["BvsA" => "groupB - groupA"], fit.coef_names)
eb = ebayes(contrasts_fit(fit, cm); robust = true)
top_table(eb; coef = "BvsA", number = Inf)
```

Limpa from a DIA-NN report:

```julia
using Prolfqua.Limma, Prolfqua.Limpa, DuckDB, CairoMakie

peptides = filter_non_proteotypic_peptides(filter_compound_proteins(read_diann("report.parquet")))
curve = dpc(peptides)
proteins = dpc_quant(peptides; dpc = curve)
fit = ebayes(dpc_de(proteins, design; coef_names = ["Intercept", "treated"]))
top_table(fit; coef = "treated")
plot_dpc(curve)
```

## Optional normalization

Install [ProlfquaNormalization.jl](https://github.com/prolfqua/ProlfquaNormalization.jl) in the same Julia environment as Prolfqua. It only depends on Statistics. Each column is a sample. Use `NaN` or `missing` for absent observations.

```julia
using Pkg
Pkg.add(url = "https://github.com/prolfqua/ProlfquaNormalization.jl.git")
using ProlfquaNormalization
raw = [1 2 1; 2 4 2; 3 6 15]
normalization_factors(raw, "pqn")
normalize_pqn(raw)

using Prolfqua
list_normalization_methods()
normalized = transform_lfqdata(lfq; method = "pqn")
```

The standalone `normalize_tic`, `normalize_median` and `normalize_pqn` use raw intensities. The standalone `normalize_rlr`, `normalize_rlrma` and `normalize_loessf` use log2 intensities. Each returns the input scale. The LFQData interface treats raw zeros as non-detections and returns a log2 response for all six methods.

## Read an APB result

From this repository, run `julia --project=prolfquapb -e 'using Pkg; Pkg.instantiate()'`, then start `julia --project=prolfquapb`. The project uses the local Prolfqua package and a pinned revision of ApbCatalog.jl.

For an annotated DIA-NN result with precursor intensities and q-values, pass an APB Parquet directory or the result of `ApbCatalog.read_parsed_levels`.

```julia
using prolfquapb, Prolfqua

lfq = LFQData_from_apb("result.parquet";
    level = "peptidoform_ion",
    hierarchy = ["protein_Id" => "protein_assignment", "peptide_Id" => "peptide",
                 "precursor_Id" => "peptidoform_ion"],
    response = "intensity", factors = ["group." => "group"], ident_q_value = "q_value")
data_long(lfq)
settings(lfq)
```

Give mappings as ordered pairs of output names and catalog keys. Use `factors = []` for an unannotated result. Set `response = "X"` to read the primary layer under its stored name, or use the `v:` prefix for a literal field. Supply `nr_children` for a count field and `columns` for additional feature annotations. With `"protein_Id" => "inferred_protein_assignment"`, the reader drops features with missing or empty assignments.

The table contains one row per run and feature, with runs varying fastest. `settings(lfq)` reports the input calls and arguments. Filtering by q-value and downstream differential expression are separate steps.

## Tests

- `make test` runs the package tests against R reference outputs and runs Aqua.
- `make test-normalization` checks the LFQData extension in both load orders against a pinned commit of [ProlfquaNormalization.jl](https://github.com/prolfqua/ProlfquaNormalization.jl). The standalone matrix tests and R reference fixtures live in that repository.
- `make test-apb` runs only the APB reader tests. `make fixtures-apb` regenerates their reference data with the installed R packages prolfquapb, apbCatalogR and prolfqua.
- `make jet` checks both packages with JET.
- `make test-extensions`: plots and parquet files
- `make fixtures`: regenerates the reference outputs from the installed R prolfqua, limma and limpa

## Licence

GPL-3: the limma and limpa ports follow their GPL code.
