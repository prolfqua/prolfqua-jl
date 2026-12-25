# prolfqua-jl

Julia port of the R packages [prolfqua](https://github.com/fgcz/prolfqua) and prolfquapp. Plan: [TODO/prolfqua-jl/PLAN_prolfqua_jl.md](../TODO/prolfqua-jl/PLAN_prolfqua_jl.md).

Packages in this repository:

- `Prolfqua/`: Prolfqua.jl, the core (data model, transforms, aggregation, models, contrasts)
- `ProlfquaApp/`: not started

## Status

Implemented, with results matching R prolfqua (versions in [sessionInfo.txt](Prolfqua/test/reference/fixtures/sessionInfo.txt)):

- `AnalysisConfiguration`, `LFQData`
- `transform_lfqdata`: `robscale`, `log2`, `none`
- `aggregate_lfqdata`: medpolish, limpa
- `build_contrast_analysis`: formulas in R's syntax, invalid input rejected as in R
  - `lm`: weighted least squares per feature, moderated Wald contrasts
  - `limma`, `limma_voom`: linear models of all features, with precision weights in `limma_voom`
  - `lm_impute`, `limma_impute`, `limma_voom_impute`: contrasts for proteins that miss a whole group, with missing values entered at the limit of detection
  - `limpa`, `limpa_nested`: limpa's linear model, from protein values or from peptides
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

## Tests

- `make test`: R-parity tests against the reference outputs in `Prolfqua/test/reference/fixtures`
- `make test-extensions`: plots and parquet files
- `make fixtures`: regenerates the reference outputs from the installed R prolfqua, limma and limpa

## Licence

GPL-3: the limma and limpa ports follow their GPL code.
