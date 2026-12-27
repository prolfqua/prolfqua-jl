function overview_level(result)
    if haskey(result.levels, "peptidoform_ion") && haskey(result.levels["peptidoform_ion"].varm, "fasta_inference")
        return "peptidoform_ion"
    end
    for name in ("peptide", "protein", "peptidoform_ion")
        haskey(result.levels, name) || continue
        (!isempty(result.levels[name].apb["parse"]) || prolfquapb.derived_axis(result, name, name * "_Id")) &&
            return name
    end
    throw(ArgumentError("No peptide, protein or precursor measurements."))
end

function annotation_template(result)
    files = first(values(result.levels)).obs_names
    columns = Dict(key => fill("", length(files)) for key in ("group", "subject"))
    if "obs_annotation_alpha" in answering_sets(result)
        obs = first(values(DataCatalog(result, "obs_annotation_alpha").levels)).obs
        for key in intersect(keys(columns), keys(obs))
            fields = get_all(obs, key)
            ncol(fields) == 1 && (columns[key] = string.(coalesce.(fields[!, 1], "")))
        end
    end
    [(; file, name = file, group = columns["group"][i], subject = columns["subject"][i], CONTROL = "")
        for (i, file) in enumerate(files)]
end

function binary_tree(patterns)
    n = length(patterns)
    d = zeros(n, n)
    for j in 2:n, i in 1:j-1
        a, b = patterns[i], patterns[j]
        total = count(a .| b)
        d[i, j] = d[j, i] = total == 0 ? 0.0 : count(a .⊻ b) / total
    end
    Clustering.hclust(d; linkage = :complete, branchorder = :r)
end

function missing_heatmap(x, labels)
    ids = findall(col -> any(!isfinite, col), eachcol(x))
    isempty(ids) && return (; rows = String[])
    if length(ids) > 10000
        ids = ids[round.(Int, range(1, length(ids); length = 10000))]
    end
    mask = .!isfinite.(x[:, ids])
    runs = collect(axes(x, 1))
    tree = nothing
    if length(runs) > 1
        fit = binary_tree(collect(eachrow(mask)))
        runs = fit.order
        tree = (; merge = collect.(eachrow(fit.merges)), height = fit.heights)
    end
    patterns = [BitVector(col) for col in eachcol(mask)]
    distinct = unique(patterns)
    order = collect(eachindex(ids))
    if length(distinct) > 1
        sorted = distinct[binary_tree(distinct).order]
        order = sortperm(Int.(indexin(patterns, sorted)))
    end
    (; runs, tree, rows = [join(Int.(patterns[i])) for i in order], labels = labels[ids[order]])
end

function inspect_upload(root, result, label = "Uploaded result"; samples = annotation_template(result))
    level = overview_level(result)
    raw = result.levels[level]
    lfq = prolfquapb.read_measurements(result, level)
    fields = prolfquapb.apb_catalog(result).levels[level]
    matrix = if prolfquapb.derived_axis(result, level, level * "_Id")
        raw.X
    else
        fields.layers["intensity" in keys(fields.layers) ? "intensity" : "intensity_norm_settings"]
    end
    files = [s.file for s in samples]
    x = map(v -> ismissing(v) || v <= 0 ? NaN : log2(Float64(v)), matrix[Int.(indexin(files, raw.obs_names)), :])
    observed = vec(sum(isfinite, x; dims = 1))
    data = lfq.data[coalesce.(lfq.data[!, response(lfq)] .> 0, false), :]
    by_file = groupby(data, "raw.file")
    counts = [Dict{String,Int}() for _ in files]
    for key in hierarchy_keys(lfq)
        column = replace(key, r"_Id$" => "")
        totals = Dict(first(g[!, "raw.file"]) => length(unique(g[!, key])) for g in by_file)
        for (row, file) in zip(counts, files)
            row[column] = get(totals, file, 0)
        end
    end
    n = length(files)
    correlation = [map(eachrow(x)) do b
        keep = isfinite.(a) .& isfinite.(b)
        count(keep) > 1 ? round(cor(a[keep], b[keep]); digits = 4) : NaN
    end for a in eachrow(x)]
    quantiles = [quantile(filter(isfinite, row), 0:0.01:1) for row in eachrow(x)]
    qc = (; level, counts, features = size(x, 2), complete = count(==(n), observed), unmeasured = count(iszero, observed),
          heatmap = missing_heatmap(x, raw.var_names), pca = sample_pca(permutedims(x)), quantiles,
          missing = [round(100 * count(!isfinite, row) / length(row); digits = 2) for row in eachrow(x)], correlation)
    levels = Dict(k => length(v.var_names) for (k, v) in result.levels)
    inference = ApbCatalog.nested(raw.apb, "fasta", "result", "protein_inference")
    write_state(root, "info.json", (; label, levels, runs = n, inference))
    write_state(root, "annotation.json", samples)
    write_state(root, "original.json", samples)
    write_state(root, "sample-qc.json", qc)
end
