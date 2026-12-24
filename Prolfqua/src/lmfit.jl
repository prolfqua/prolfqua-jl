# Per-feature weighted least squares, as R prolfqua's matrix fit of `lm` (ModelMatrixLM) -----

"""
Least-squares fit of one feature with R's rank detection (LINPACK dqrdc2, tolerance 1e-7): a column is left out
when it adds less than `tol` of its own norm to the columns before it.
"""
struct FeatureFit
    coefficients::Vector{Float64}   # 0 for left-out columns
    cov_unscaled::Matrix{Float64}   # 0 rows and columns for left-out columns
    null_space::Matrix{Float64}     # p × (p - rank)
    sigma::Float64
    scale::Float64
    df_residual::Int
    rank::Int
end

function wls_fit(X::Matrix{Float64}, y::Vector{Float64}, w::Vector{Float64}; tol::Float64 = 1e-7)
    used = w .!= 0
    sw = sqrt.(w[used])
    Xw = X[used, :] .* sw
    yw = y[used] .* sw
    n, p = size(Xw)
    kept = Int[]
    for j in 1:p
        column = Xw[:, j]
        column_norm = norm(column)
        residual = isempty(kept) ? column : column - Xw[:, kept] * (Xw[:, kept] \ column)
        norm(residual) >= tol * (column_norm == 0 ? 1.0 : column_norm) && column_norm > 0 && push!(kept, j)
    end
    rank = length(kept)
    F = qr(Xw[:, kept])
    R = UpperTriangular(F.R)
    b = R \ (Matrix(F.Q)' * yw)[1:rank]
    coefficients = zeros(p)
    coefficients[kept] = b
    cov_unscaled = zeros(p, p)
    Rinv = inv(R)
    cov_unscaled[kept, kept] = Rinv * Rinv'
    dropped = setdiff(1:p, kept)
    null_space = zeros(p, length(dropped))
    for (k, j) in enumerate(dropped)
        null_space[j, k] = 1
        null_space[kept, k] = -(R \ (Matrix(F.Q)' * Xw[:, j])[1:rank])
    end
    residuals = yw - Xw[:, kept] * b
    df = n - rank
    rss = sum(abs2, residuals)
    FeatureFit(coefficients, cov_unscaled, null_space, sqrt(rss / df), rss / df, df, rank)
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
        fits[i] = (wls_fit(design.X[rows, :], Y[i, columns], W[i, columns]), key)
    end
    isempty(negative) || @warn "$(length(negative)) features with a negative weight cannot be fitted, e.g. " *
                               examples(replace.(feature_levels[negative], "\r" => "~"))
    (keys = feature_keys, fits = fits, designs = designs, predictors = preds)
end
