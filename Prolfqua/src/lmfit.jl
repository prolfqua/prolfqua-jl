# Per-feature weighted least squares, as R prolfqua's matrix fit of `lm` (ModelMatrixLM) -----

"""
Least-squares fit of one feature in the form Wald contrasts need, with the null space of a rank-deficient design. The
covariance of the coefficients is `scale * cov_unscaled`. The keyword fields describe a fit with missing values entered
or with a borrowed variance (`lm_impute`).
"""
Base.@kwdef struct FeatureFit
    coefficients::Vector{Float64}   # 0 for left-out columns
    cov_unscaled::Matrix{Float64}   # 0 rows and columns for left-out columns
    null_space::Matrix{Float64}     # p × (p - rank)
    sigma::Float64
    scale::Float64
    df_residual::Float64
    rank::Int
    sigma_borrowed::Bool = false
    lod_covariance::Union{Nothing,Matrix{Float64}} = nothing   # part of the covariance from the unknown level of the LOD
    sensitivity::Union{Nothing,Matrix{Float64}} = nothing      # change of the coefficients per observed value
    lod_imputed::Bool = false
    lod_weight_sum::Float64 = 0.0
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
    df_residual = count(used) - fit.rank
    scale = sum(abs2, fit.effects[(fit.rank+1):end]) / df_residual
    FeatureFit(; coefficients, cov_unscaled, null_space, sigma = sqrt(scale), scale, df_residual, fit.rank)
end

"R's `.estimable_linfct`: rows of `linfct` orthogonal to the null space of the design."
function estimable(linfct::Matrix{Float64}, fit::FeatureFit; tol::Float64 = 1e-7)
    size(fit.null_space, 2) == 0 && return trues(size(linfct, 1))
    vec(sum(abs.(linfct * fit.null_space); dims = 2) .<= tol .* max.(1, vec(sum(abs.(linfct); dims = 2))))
end

"Design of the features observed in one set of factor levels: `X` has one row for each of the `samples` with these levels."
struct SampleDesign
    design::LevelDesign
    X::Matrix{Float64}
    samples::Vector{Int}
end

ncoefficients(design::SampleDesign) = size(design.X, 2)

"The fit and the design of every feature, `nothing` for features that cannot be fitted."
struct FittedFeatures
    keys::DataFrame
    predictors::Vector{String}
    fits::Vector{Union{Nothing,FeatureFit}}
    designs::Vector{Union{Nothing,SampleDesign}}
end

"""
    fit_features(grid, formula, y, w) -> FittedFeatures

One least-squares fit per feature on the samples it is observed in, with the features × samples matrices `y` and `w` of
values and weights; a missing weight leaves the observation out. Features observed in one level of a predictor and
features with a negative weight cannot be fitted, as R's lm fails on them.
"""
function fit_features(grid::CellGrid, formula::ModelFormula, y::Matrix{Float64}, w::Matrix{Float64})
    preds = predictors(formula)
    annotation = grid.annotation
    known = Dict{String,Union{Nothing,SampleDesign}}()
    fits = Vector{Union{Nothing,FeatureFit}}(nothing, size(y, 1))
    designs = Vector{Union{Nothing,SampleDesign}}(nothing, size(y, 1))
    for i in axes(y, 1)
        observed = .!isnan.(y[i, :]) .& .!isnan.(w[i, :])
        (any(observed) && !any(<(0), w[i, observed])) || continue
        seen = Dict(p => Set(annotation[observed, p]) for p in preds)
        key = join([join(sort(collect(seen[p])), "\r") for p in preds], "|")
        design = get!(known, key) do
            within = [all(annotation[s, p] in seen[p] for p in preds) for s in 1:nrow(annotation)]
            d = level_design(formula, annotation[within, :])
            d === nothing ? nothing : SampleDesign(d, model_matrix(d, annotation[within, :]), findall(within))
        end
        design === nothing && continue
        rows = findall(observed[design.samples])
        columns = design.samples[rows]
        fits[i] = feature_fit(design.X[rows, :], y[i, columns], w[i, columns])
        designs[i] = design
    end
    FittedFeatures(grid.keys, preds, fits, designs)
end

"One warning for the features whose observed values have a negative weight."
function warn_negative_weights(grid::CellGrid, y::Matrix{Float64}, w::Matrix{Float64})
    negative = [any(j -> !isnan(y[i, j]) && w[i, j] < 0, axes(y, 2)) for i in axes(y, 1)]
    any(negative) && @warn "$(count(negative)) features with a negative weight cannot be fitted, e.g. " *
                           examples(key_ids(grid.keys[negative, :], names(grid.keys)))
end
