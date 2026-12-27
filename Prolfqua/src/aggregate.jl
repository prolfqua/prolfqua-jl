# aggregate_lfqdata: Tukey's median polish -----

"""
    medpolish(z; maxiter = 10, eps = 0.01)

R's `stats::medpolish(z, na.rm = TRUE)` on a matrix with NaN for missing values. Returns the overall effect, the
column effects and whether it converged.
"""
function medpolish(z::Matrix{Float64}; maxiter::Int = 10, eps::Float64 = 0.01)
    z = copy(z)
    nr, nc = size(z)
    t = 0.0
    r = zeros(nr)
    c = zeros(nc)
    oldsum = 0.0
    converged = false
    for _ in 1:maxiter
        rdelta = [nanmedian(view(z, i, :)) for i in 1:nr]
        z .-= rdelta
        r .+= rdelta
        delta = nanmedian(c)
        c .-= delta
        t += delta
        cdelta = [nanmedian(view(z, :, j)) for j in 1:nc]
        z .-= cdelta'
        c .+= cdelta
        delta = nanmedian(r)
        r .-= delta
        t += delta
        newsum = sum(abs, filter(!isnan, z); init = 0.0)
        converged = newsum == 0 || abs(newsum - oldsum) < eps * newsum
        converged && break
        oldsum = newsum
    end
    (overall = t, col = c, converged = converged)
end

"Children observed in one sample only, of a parent observed in more than one, are set missing (R prolfqua)."
function na_single_sample_children!(data::DataFrame, resp::String, parent::Vector{String}, child::Vector{String},
                                    sname::String)
    observed = .!ismissing.(data[!, resp])
    function n_samples(keys)
        id = unite_keys(data, keys)
        seen = Dict{String,Set{String}}()
        for k in findall(observed)
            push!(get!(seen, id[k], Set{String}()), string(data[k, sname]))
        end
        [length(get(seen, i, Set{String}())) for i in id]
    end
    single = observed .& (n_samples(vcat(parent, child)) .== 1) .& (n_samples(parent) .> 1)
    data[!, resp] = allowmissing(data[!, resp])
    data[single, resp] .= missing
    data
end

"""
    aggregate_lfqdata(lfq; method = "medpolish", kwargs...)

Aggregate the children of each feature (e.g. peptides of a protein) to one value per sample. The result has the number
of observed children per sample in `nr_children_<feature>`.

- `"medpolish"` (`maxiter = 10`, `eps = 0.01`): Tukey's median polish, as R prolfqua's `AggregateMedpolish`; response
  `medpolish`, every feature in every sample that has observations
- `"limpa"` (`impute_only = false`): limpa's quantification with the detection probability curve of the data, as R
  prolfqua's `AggregateLimpa`; response `limpa` without missing values, standard errors in `limpa_se`. With
  `impute_only = true` the children stay and only their missing values are filled in
"""
function aggregate_lfqdata(lfq::LFQData; method::String = "medpolish", kwargs...)
    method == "medpolish" && return aggregate_medpolish(lfq; kwargs...)
    method == "limpa" && return aggregate_limpa(lfq; kwargs...)
    throw(ArgumentError("aggregate_lfqdata: method must be \"medpolish\" or \"limpa\", not \"$method\""))
end

function aggregate_medpolish(lfq::LFQData; maxiter::Int = 10, eps::Float64 = 0.01)
    keys = relevant_hierarchy_keys(lfq)
    assert_aggregatable(lfq)
    assert_model_input(lfq)
    assert_one_file_per_sample(lfq)
    is_transformed(lfq) || @warn "medpolish works best with transformed intensities; use transform_lfqdata()."
    resp, sname, fname = response(lfq), sample_name(lfq), file_name(lfq)
    child = setdiff(hierarchy_keys(lfq), keys)
    data = na_single_sample_children!(copy(lfq.data), resp, keys, child, sname)

    estimates = DataFrame()
    for g in groupby(data, keys; sort = false)
        features = unite_keys(g, child)
        feature_levels = unique(features)
        sample_levels = unique(string.(g[!, sname]))
        mat = fill(NaN, length(feature_levels), length(sample_levels))
        fi = Dict(f => i for (i, f) in enumerate(feature_levels))
        si = Dict(s => j for (j, s) in enumerate(sample_levels))
        for (k, row) in enumerate(eachrow(g))
            mat[fi[features[k]], si[string(row[sname])]] = to_nan(row[resp])
        end
        fit = medpolish(mat; maxiter = maxiter, eps = eps)
        fit.converged || @warn "medpolish did not converge in $maxiter iterations for $(join(collect(g[1, keys]), "~"))"
        part = DataFrame(g[ones(Int, length(sample_levels)), keys])
        part[!, sname] = sample_levels
        part[!, "medpolish"] = to_missing.(fit.col .+ fit.overall)
        append!(estimates, part; promote = true)
    end

    annotation = unique(data[!, unique(vcat(sname, lfq.config.factors, fname))])
    annotation[!, sname] = string.(annotation[!, sname])
    result = innerjoin(estimates, annotation; on = sname)
    nr_col = "nr_children_" * join(keys, "_")
    observed = dropmissing(data[!, unique(vcat(keys, fname, resp, nr_children_col(lfq)))], resp)
    counts = combine(groupby(observed, vcat(keys, fname)), nr_children_col(lfq) => (x -> sum(skipmissing(x))) => nr_col)
    result = innerjoin(result, counts; on = vcat(keys, fname))
    result = complete_cases(result, keys, unique(result[!, names(annotation)]))
    select!(result, unique(vcat(fname, sname, lfq.config.factors, keys, "medpolish", nr_col)))

    config = copy(lfq.config)
    config.hierarchy = keys
    config.work_intensity = "medpolish"
    config.nr_children = nr_col
    config.opt_se = nothing
    config.ident_q_value = nothing
    LFQData(result, config; record = lfq.record)
end

function aggregate_limpa(lfq::LFQData; impute_only::Bool = false)
    impute_only || assert_aggregatable(lfq)
    assert_model_input(lfq)
    assert_one_file_per_sample(lfq)
    sname, fname = sample_name(lfq), file_name(lfq)
    children = CellGrid(lfq, String[]; keys = hierarchy_keys(lfq))
    keys = impute_only ? hierarchy_keys(lfq) : relevant_hierarchy_keys(lfq)
    ids = unite_keys(children.keys, keys)
    y = Limma.EList(E = cells(children, response(lfq)), genes = ids)
    curve = Limpa.dpc(y)
    values = impute_only ? Limpa.dpc_quant_by_row(y; dpc = curve) : Limpa.dpc_quant(y, ids; dpc = curve)

    features = unique(children.keys[!, keys])[indexin(something(values.genes), unique(ids)), :]
    samples = unique(lfq.data[!, unique(vcat(fname, sname, lfq.config.factors))])
    samples[!, sname] = string.(samples[!, sname])
    sort!(samples, sname)
    n, m = size(values.E)
    result = hcat(repeat(samples; inner = n), repeat(features, m))
    nr_col = "nr_children_" * join(keys, "_")
    result[!, "limpa"] = vec(values.E)
    result[!, "limpa_se"] = vec(values.other["standard_error"])
    result[!, nr_col] = vec(values.other["n_observations"])

    config = copy(lfq.config)
    config.hierarchy = keys
    config.work_intensity = "limpa"
    config.nr_children = nr_col
    config.opt_se = "limpa_se"
    config.ident_q_value = nothing
    LFQData(result, config; record = lfq.record)
end

"Every feature in every sample: rows absent from `data` are added with missing values."
function complete_cases(data::DataFrame, keys::Vector{String}, annotation::DataFrame)
    features = unique(data[!, keys])
    grid = crossjoin(features, annotation)
    sort!(leftjoin(grid, data; on = names(grid)), vcat(names(annotation)[1], keys))
end
