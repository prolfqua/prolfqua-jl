# Per-feature weighted least squares, as R prolfqua's matrix fit of `lm` (ModelMatrixLM) -----

"Least-squares fit of one feature in the form Wald contrasts need, with the null space of a rank-deficient design."
struct FeatureFit
    coefficients::Vector{Float64}   # 0 for left-out columns
    cov_unscaled::Matrix{Float64}   # 0 rows and columns for left-out columns
    null_space::Matrix{Float64}     # p × (p - rank)
    sigma::Float64
    scale::Float64
    df_residual::Int
    rank::Int
end

"Fit one feature with `Limma.ls_fit`; observations with weight 0 are left out and do not count as df."
function feature_fit(X::Matrix{Float64}, y::Vector{Float64}, w::Vector{Float64})
    used = w .!= 0
    Xu, wu = X[used, :], w[used]
    fit = ls_fit(Xu, y[used], wu)
    kept, dropped = fit.kept, fit.pivot[(fit.rank+1):end]
    p = size(X, 2)
    coefficients = zeros(p)
    coefficients[kept] = fit.coefficients[kept]
    cov_unscaled = zeros(p, p)
    cov_unscaled[kept, kept] = fit.cov_unscaled
    null_space = zeros(p, length(dropped))
    if !isempty(dropped)
        null_space[dropped, :] = Matrix(I, length(dropped), length(dropped))
        null_space[kept, :] = -ls_fit(Xu[:, kept], Xu[:, dropped], wu).coefficients
    end
    df = count(used) - fit.rank
    scale = sum(abs2, fit.effects[(fit.rank+1):end]) / df
    FeatureFit(coefficients, cov_unscaled, null_space, sqrt(scale), scale, df, fit.rank)
end

"R's `.estimable_linfct`: rows of `linfct` orthogonal to the null space of the design."
function estimable(linfct::Matrix{Float64}, fit::FeatureFit; tol::Float64 = 1e-7)
    size(fit.null_space, 2) == 0 && return trues(size(linfct, 1))
    vec(sum(abs.(linfct * fit.null_space); dims = 2) .<= tol .* max.(1, vec(sum(abs.(linfct); dims = 2))))
end

"One row per sample of `lfq` with its predictor levels as strings."
function sample_annotation(lfq::LFQData, preds::Vector{String})
    annotation = unique(string.(lfq.data[!, vcat(sample_name(lfq), preds)]))
    allunique(annotation[!, sample_name(lfq)]) ||
        throw(ArgumentError("each sample must have one value of each predictor"))
    annotation
end

"""
    fit_features(lfq, formula, annotation, weights) -> (keys, fits, designs, predictors)

One least-squares fit per feature of `lfq` on the samples it is observed in; a missing weight leaves the observation
out. Features observed in one level of a predictor and features with a negative weight cannot be fitted and get
`nothing`, as R's lm fails on them.
"""
function fit_features(lfq::LFQData, formula::ModelFormula, annotation::DataFrame, weights::Union{Nothing,String})
    preds = predictors(formula)
    keys = relevant_hierarchy_keys(lfq)
    sname = sample_name(lfq)
    data = lfq.data
    sample_index = Dict(s => i for (i, s) in enumerate(annotation[!, sname]))

    feature_ids = unite_keys(data, keys)
    feature_levels = unique(feature_ids)
    feature_index = Dict(f => i for (i, f) in enumerate(feature_levels))
    first_row = Dict{String,Int}()
    for (k, f) in enumerate(feature_ids)
        haskey(first_row, f) || (first_row[f] = k)
    end
    feature_keys = DataFrame(data[[first_row[f] for f in feature_levels], keys])
    Y = fill(NaN, length(feature_levels), nrow(annotation))
    W = ones(length(feature_levels), nrow(annotation))
    resp = to_nan.(data[!, response(lfq)])
    wcol = weights === nothing ? nothing : to_nan.(data[!, weights])
    for k in 1:nrow(data)
        i, j = feature_index[feature_ids[k]], sample_index[string(data[k, sname])]
        Y[i, j] = resp[k]
        wcol === nothing || (W[i, j] = wcol[k])
    end

    designs = Dict{String,Any}()
    fits = Vector{Union{Nothing,Tuple{FeatureFit,String}}}(nothing, length(feature_levels))
    negative = Int[]
    for i in eachindex(feature_levels)
        observed = .!isnan.(Y[i, :]) .& .!isnan.(W[i, :])
        any(observed) || continue
        any(<(0), W[i, observed]) && (push!(negative, i); continue)
        seen = Dict(p => Set(annotation[observed, p]) for p in preds)
        key = join([join(sort(collect(seen[p])), "\r") for p in preds], "|")
        design = get!(designs, key) do
            within = [all(annotation[s, p] in seen[p] for p in preds) for s in 1:nrow(annotation)]
            d = level_design(formula, annotation[within, :])
            d === nothing ? nothing : (design = d, X = model_matrix(d, annotation[within, :]), samples = findall(within))
        end
        design === nothing && continue
        rows = findall(observed[design.samples])
        columns = design.samples[rows]
        fits[i] = (feature_fit(design.X[rows, :], Y[i, columns], W[i, columns]), key)
    end
    isempty(negative) || @warn "$(length(negative)) features with a negative weight cannot be fitted, e.g. " *
                               examples(replace.(feature_levels[negative], "\r" => "~"))
    (keys = feature_keys, fits = fits, designs = designs, predictors = preds)
end
