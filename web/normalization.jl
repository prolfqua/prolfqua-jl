include("diagnostics.jl")
include("normalization_checks.jl")

function normalization_preview(root::AbstractString, request)
    design = prolfquapb.sample_design(request.samples)
    result = read_parsed_levels(joinpath(root, "result.parquet"))
    input = prolfquapb.dea_input(result, request.values, design)
    norm = transform_lfqdata(input; method = request.normalization)
    grid = Prolfqua.CellGrid(norm, ["G_"]; keys = hierarchy_keys(norm))
    ids = replace.(Prolfqua.unite_keys(grid.keys, hierarchy_keys(norm)), "\r" => "~lfq~")
    columns = Int.(indexin(design.names, grid.annotation.sampleName))
    raw = Prolfqua.cells(grid, response(input))[:, columns]
    matrix = Prolfqua.cells(grid, response(norm))
    check = normalization_checks(norm, grid, matrix, request.calibration)
    x = matrix[:, columns]
    logged = log2.(raw)
    stats = row_stats(x)
    before, after = mean_sd(row_stats(logged)), mean_sd(stats)
    curves(m) = [density_curve(filter(isfinite, col)) for col in eachcol(m)]
    (; features = length(ids), before = curves(logged), after = curves(x),
       spread = spread_summary(raw, logged, x, design.groups), meanBefore = before, meanAfter = after,
       trendBefore = smooth_sd(before), trendAfter = smooth_sd(after), views = sample_views(x, raw, stats.sd, ids), check)
end
