# prolfqua-jl

Julia port of the R packages [prolfqua](https://github.com/fgcz/prolfqua) and prolfquapp. Plan: [TODO/prolfqua-jl/PLAN_prolfqua_jl.md](../TODO/prolfqua-jl/PLAN_prolfqua_jl.md).

Packages in this repository:

- `Prolfqua/`: Prolfqua.jl, the core (data model, transforms, aggregation, models, contrasts)
- `ProlfquaApp/`: not started

## Status

Implemented, with results matching R prolfqua 1.34.0:

- `AnalysisConfiguration`, `LFQData`
- `transform_lfqdata`: `robscale`, `log2`, `none`
- `aggregate_lfqdata`: medpolish
- `build_contrast_analysis` with method `lm`: per-feature weighted least squares, limma-moderated Wald contrasts
- `squeeze_var`: limma's `squeezeVar` (no covariate, not robust)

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

## Tests

`make test` runs the R-parity tests against the reference outputs in `Prolfqua/test/reference/fixtures`; `make fixtures` regenerates them from the installed R prolfqua.

## Licence

GPL-3: the limma and limpa ports follow their GPL code.
