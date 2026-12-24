# prolfqua-jl

Julia port of the R packages [prolfqua](https://github.com/fgcz/prolfqua) and prolfquapp. Plan: [TODO/prolfqua-jl/PLAN_prolfqua_jl.md](../TODO/prolfqua-jl/PLAN_prolfqua_jl.md).

Packages in this repository:

- `Prolfqua/`: Prolfqua.jl, the core (data model, transforms, aggregation, models, contrasts)
- `ProlfquaApp/`: not started

## Status

Implemented, with results matching R prolfqua (versions in [sessionInfo.txt](Prolfqua/test/reference/fixtures/sessionInfo.txt)):

- `AnalysisConfiguration`, `LFQData`
- `transform_lfqdata`: `robscale`, `log2`, `none`
- `aggregate_lfqdata`: medpolish
- `build_contrast_analysis` with method `lm`: per-feature weighted least squares, limma-moderated Wald contrasts; formulas in R's syntax, invalid input rejected as in R
- `Prolfqua.Limma`: port of limma 3.68.5 with limma's function names in snake_case
  - `lm_fit`, `make_contrasts`, `contrasts_fit`, `ebayes` (trend, robust), `treat`
  - `top_table`, `top_treat`, `decide_tests`
  - `voom`, `vooma`, `remove_batch_effect`, `squeeze_var`, `p_adjust`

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

Limma on a features × samples matrix:

```julia
using Prolfqua.Limma

fit = lm_fit(y, design; coef_names = ["groupA", "groupB"], genes = protein_ids)
cm = make_contrasts(["BvsA" => "groupB - groupA"], fit.coef_names)
eb = ebayes(contrasts_fit(fit, cm); robust = true)
top_table(eb; coef = "BvsA", number = Inf)
```

## Tests

`make test` runs the R-parity tests against the reference outputs in `Prolfqua/test/reference/fixtures`; `make fixtures` regenerates them from the installed R prolfqua and limma.

## Licence

GPL-3: the limma and limpa ports follow their GPL code.
