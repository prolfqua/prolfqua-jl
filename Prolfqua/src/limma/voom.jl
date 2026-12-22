# Precision weights from the mean-variance trend: limma's voom (counts) and vooma (log-expression), and
# removeBatchEffect.

"""
    voom(counts, design = nothing; lib_size = nothing, weights = nothing, span = 0.5, adaptive_span = true,
         genes = nothing, coef_names = nothing) -> EList

limma's `voom`: log2 counts per million and observation weights from the lowess trend of the square-root residual
standard deviation against the log count. Not ported: normalization between arrays, blocks, offsets.
"""
function voom(counts::AbstractMatrix{<:Real}, design = nothing; lib_size = nothing, weights = nothing,
              span::Real = 0.5, adaptive_span::Bool = true, genes = nothing, coef_names = nothing)
    counts = Matrix{Float64}(counts)
    ngenes, nsamples = size(counts)
    ngenes < 2 && throw(ArgumentError("Need at least two genes to fit a mean-variance trend"))
    m = minimum(counts)
    isnan(m) && throw(ArgumentError("NA counts not allowed"))
    m < 0 && throw(ArgumentError("Negative counts not allowed"))
    X, names = design === nothing ? (ones(nsamples, 1), ["GrandMean"]) : design_matrix(design, coef_names)
    lib = lib_size === nothing ? vec(sum(counts; dims = 1)) : Float64.(collect(lib_size))
    adaptive_span && (span = choose_lowess_span(ngenes; small_n = 50, min_span = 0.3, power = 1 / 3))

    y = log2.((counts .+ 0.5) ./ (lib' .+ 1) .* 1e6)
    fit = lm_fit(y, X; weights, genes, coef_names = names)
    if count(>(0), fit.df_residual) < 2
        @warn "The experimental design has no replication, or only one gene with replication. Setting weights to 1."
        return EList(E = y, weights = ones(size(y)), design = X, design_names = names, genes = fit.genes,
                     lib_size = lib)
    end
    sx = fit.Amean .+ r_mean(log2.(lib .+ 1)) .- log2(1e6)
    sy = sqrt.(fit.sigma)
    allzero = vec(sum(counts; dims = 2)) .== 0
    l = lowess(sx[.!allzero], sy[.!allzero]; f = span)

    j = something(fit.pivot)[1:fit.rank]
    fitted_values = fit.coefficients[:, j] * X[:, j]'
    fitted_logcount = log2.(1e-6 .* 2 .^ fitted_values .* (lib' .+ 1))
    w = 1 ./ approx_rule2(l.x, l.y, fitted_logcount; ordered = true) .^ 4
    EList(E = y, weights = w, design = X, design_names = names, genes = fit.genes, lib_size = lib,
          span = adaptive_span ? Float64(span) : nothing)
end

"""
    vooma(y, design = nothing; predictor = nothing, span = nothing, legacy_span = false, genes = nothing,
          coef_names = nothing) -> EList

limma's `vooma`: observation weights for log-expression values (no missing values) from the lowess trend of the
square-root residual standard deviation against the average log-expression, optionally combined with a precision
`predictor` (one value per feature or per observation). Not ported: blocks.
"""
function vooma(y, design = nothing; predictor = nothing, span = nothing, legacy_span::Bool = false, genes = nothing,
               coef_names = nothing)
    el = y isa EList ? y : EList(E = nan_matrix(y), genes = genes === nothing ? nothing : String.(genes))
    E = el.E
    ngenes, narrays = size(E)
    A = row_means(E)
    any(isnan, A) && throw(ArgumentError("y contains entirely NA rows"))
    any(isnan, E) && throw(ArgumentError("vooma needs y without missing values"))
    X, names = design !== nothing ? design_matrix(design, coef_names) :
               el.design !== nothing ? (el.design, el.design_names) : (ones(narrays, 1), ["GrandMean"])

    kept = qr_rank_columns(X)
    rank = length(kept)
    F = qr(X[:, kept])
    effects = F.Q' * Matrix(E')
    mu = (X[:, kept] * (UpperTriangular(F.R) \ effects[1:rank, :]))'
    s2 = [r_sum(view(effects, (rank+1):narrays, g) .^ 2) / (narrays - rank) for g in 1:ngenes]
    sx = A
    sy = sqrt.(sqrt.(s2))
    if predictor !== nothing
        P = predictor isa AbstractVector ? repeat(Float64.(predictor), 1, narrays) : Matrix{Float64}(predictor)
        size(P) == (ngenes, narrays) || throw(ArgumentError("predictor is of wrong dimension"))
        trend = ls_fit(hcat(ones(ngenes), sx, row_means(P)), sy)
        beta = trend.coefficients
        sx = trend.fitted
        mu = beta[1] .+ beta[2] .* mu .+ beta[3] .* P
    end
    if span === nothing
        span = legacy_span ? choose_lowess_span(ngenes; small_n = 10, min_span = 0.3, power = 0.5) :
               choose_lowess_span(ngenes; small_n = 50, min_span = 0.3, power = 1 / 3)
    end
    l = lowess(sx, sy; f = span)
    w = 1 ./ approx_rule2(l.x, l.y, mu; ordered = true) .^ 4
    EList(E = E, weights = w, design = X, design_names = names, genes = el.genes, lib_size = el.lib_size,
          span = Float64(span))
end

"Sum-to-zero coding of a factor without its first column (R's `model.matrix(~ f)` with `contr.sum`, minus intercept)."
function sum_coding(f::AbstractVector)
    levels = sort(unique(f))
    k = length(levels)
    k < 2 && return zeros(length(f), 0)
    [v == levels[j] ? 1.0 : v == levels[k] ? -1.0 : 0.0 for v in f, j in 1:(k-1)]
end

"""
    remove_batch_effect(x; batch = nothing, batch2 = nothing, covariates = nothing, design = nothing, group = nothing)

limma's `removeBatchEffect`: `x` (features × samples) minus the batch and covariate effects estimated by a linear
model that also contains `design` (or the treatment coding of `group`).
"""
function remove_batch_effect(x::AbstractMatrix; batch = nothing, batch2 = nothing, covariates = nothing,
                             design = nothing, group = nothing)
    Y = nan_matrix(x)
    batch === nothing && batch2 === nothing && covariates === nothing && return Y
    n = size(Y, 2)
    Xb = zeros(n, 0)
    batch === nothing || (Xb = hcat(Xb, sum_coding(batch)))
    batch2 === nothing || (Xb = hcat(Xb, sum_coding(batch2)))
    if covariates !== nothing
        C = covariates isa AbstractVector ? reshape(Float64.(covariates), :, 1) : Matrix{Float64}(covariates)
        Xb = hcat(Xb, C .- sum(C; dims = 1) ./ n)
    end
    if group !== nothing
        levels = sort(unique(group))
        design = hcat(ones(n), [g == l ? 1.0 : 0.0 for g in group, l in levels[2:end]])
    end
    if design === nothing
        @info "design matrix of interest not specified. Assuming a one-group experiment."
        design = ones(n, 1)
    end
    D, _ = design_matrix(design, nothing)
    fit = lm_fit(Y, hcat(D, Xb))
    beta = fit.coefficients[:, (size(D, 2)+1):end]
    beta[isnan.(beta)] .= 0
    Y .- beta * Xb'
end
