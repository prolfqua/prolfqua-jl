# Correlated samples and sample weights: limma's gls.series, duplicateCorrelation and arrayWeights, with statmod's
# mixedModel2Fit and glmgam.fit

"Leverages of the rows of a weighted least-squares fit."
leverages(X::Matrix{Float64}, w::Vector{Float64}, fit::LSFit) =
    [w[i] * dot(view(X, i, fit.kept), fit.cov_unscaled, view(X, i, fit.kept)) for i in axes(X, 1)]

"Correlation matrix of samples: `correlation` within a block, 0 between blocks."
block_correlation(block::AbstractVector, correlation::Float64) =
    [i == j ? 1.0 : block[i] == block[j] ? correlation : 0.0 for i in eachindex(block), j in eachindex(block)]

"""
limma's `gls.series` for blocks of samples: a generalised least-squares fit per row, `correlation` between two samples
of one block.
"""
function gls_series(M::Matrix{Float64}, X::Matrix{Float64}, W::Union{Nothing,Matrix{Float64}}, arrayweights::Bool,
                    block::AbstractVector, correlation::Float64)
    ngenes, narrays = size(M)
    nbeta = size(X, 2)
    length(block) == narrays || throw(ArgumentError("Length of block does not match number of arrays"))
    abs(correlation) >= 1 && throw(ArgumentError("correlation is 1 or -1, so the model is degenerate"))
    M = copy(M)
    W === nothing || (M[.!(W .>= 1e-15)] .= NaN)
    C = block_correlation(block, correlation)
    # rows and design in coordinates in which the samples are independent
    whitened(obs, w) = cholesky(Symmetric(w === nothing ? C[obs, obs] : C[obs, obs] ./ sqrt.(w * w'))).L
    stdev_unscaled = fill(NaN, ngenes, nbeta)
    all_samples = collect(1:narrays)

    if all(isfinite, M) && (W === nothing || arrayweights)
        L = whitened(all_samples, W === nothing ? nothing : W[1, :])
        fit = ls_fit(L \ X, L \ permutedims(M))
        df = narrays - fit.rank
        stdev_unscaled[:, fit.kept] .= sqrt.(diag(fit.cov_unscaled))'
        sigma = [df > 0 ? sqrt(r_mean(view(fit.effects, (fit.rank+1):narrays, g) .^ 2)) : NaN for g in 1:ngenes]
        return (coefficients = permutedims(fit.coefficients), stdev_unscaled = stdev_unscaled, sigma = sigma,
                df_residual = fill(Float64(df), ngenes), cov_coefficients = fit.cov_unscaled, pivot = fit.pivot,
                rank = fit.rank)
    end

    coefficients = fill(NaN, ngenes, nbeta)
    sigmas = fill(NaN, ngenes)
    df_residual = zeros(ngenes)
    for i in 1:ngenes
        obs = findall(isfinite, view(M, i, :))
        isempty(obs) && continue
        Li = whitened(obs, W === nothing ? nothing : W[i, obs])
        row_fit = ls_fit(Li \ X[obs, :], Li \ M[i, obs])
        coefficients[i, :] = row_fit.coefficients
        stdev_unscaled[i, row_fit.kept] = sqrt.(diag(row_fit.cov_unscaled))
        df_residual[i] = length(obs) - row_fit.rank
        df_residual[i] > 0 && (sigmas[i] = sqrt(r_mean(row_fit.effects[(row_fit.rank+1):end] .^ 2)))
    end
    design_fit = ls_fit(whitened(all_samples, nothing) \ X, zeros(narrays))
    (coefficients = coefficients, stdev_unscaled = stdev_unscaled, sigma = sigmas, df_residual = df_residual,
     cov_coefficients = design_fit.cov_unscaled, pivot = design_fit.pivot, rank = design_fit.rank)
end

"Deviance of a gamma generalised linear model; Inf for a negative mean."
function gamma_deviance(y::Vector{Float64}, mu::Vector{Float64})
    any(<(0), mu) && return Inf
    deviance = 0.0
    for (v, m) in zip(y, mu)
        v < 1e-15 && m < 1e-15 && continue
        deviance += (v - m) / m - log(v / m)
    end
    2 * deviance
end

"""
statmod's `glmgam.fit` from starting values: gamma generalised linear model with identity link by Fisher scoring with
Levenberg damping. Returns the coefficients.
"""
function glmgam_fit(X::Matrix{Float64}, y::Vector{Float64}, start::Vector{Float64}; tol::Float64 = 1e-6,
                    maxit::Int = 50)
    any(<(0), y) && throw(ArgumentError("y must be non-negative"))
    maximum(y) == 0 && return zeros(size(X, 2))
    beta = start
    mu = X * beta
    any(<(0), mu) && throw(ArgumentError("Starting values give negative fitted values"))
    deviance = gamma_deviance(y, mu)
    lambda = 0.0
    iter = 0
    while true
        iter += 1
        v = mu .^ 2
        v = max.(v, maximum(v) / 1000)
        information = X' * (X ./ v)
        maxinfo = maximum(diag(information))
        iter == 1 && (lambda = abs(r_mean(diag(information))) / size(X, 2))
        score = X' * ((y .- mu) ./ v)
        previous, previous_deviance = beta, deviance
        step = zero(beta)
        undamped = true
        while true
            step = cholesky(Symmetric(information + lambda * I)) \ score
            beta = previous .+ step
            mu = X * beta
            deviance = gamma_deviance(y, mu)
            (deviance <= previous_deviance || deviance / maximum(mu) < 1e-15) && break
            lambda / maxinfo > 1e15 && return previous
            lambda *= 2
            undamped = false
        end
        undamped && (lambda /= 10)
        (dot(score, step) < tol || deviance / maximum(mu) < 1e-15 || iter > maxit) && return beta
    end
end

"""
statmod's `mixedModel2Fit(y, X, Z, w, only.varcomp = TRUE)`: REML variance components (residual, block) of a linear
mixed model with one random effect, `Z` its indicator matrix.
"""
function mixed_model2_varcomp(y::Vector{Float64}, X::Matrix{Float64}, Z::Matrix{Float64},
                              w::Union{Nothing,Vector{Float64}} = nothing; tol::Float64 = 1e-6, maxit::Int = 50)
    if w !== nothing
        y = sqrt.(w) .* y
        X = sqrt.(w) .* X
    end
    fit = ls_fit(X, hcat(Z, y))
    residual = fit.effects[(fit.rank+1):end, :]
    mq = size(residual, 1)
    mq == 0 && return [NaN, NaN]
    S = svd(residual[:, 1:(end-1)]; full = true)
    d = zeros(mq)
    d[1:length(S.S)] = S.S .^ 2
    dx = hcat(ones(mq), d)
    dy = vec(S.U' * residual[:, end]) .^ 2
    linear = ls_fit(dx, dy)
    dbar = r_mean(d)
    if mq > 2 && count(>(1e-15), abs.(d)) > 1 && r_sum((d .- dbar) .^ 2) / (mq - 1) > 1e-15
        start = all(>=(0), linear.fitted) ? linear.coefficients : [r_mean(dy), 0.0]
        return glmgam_fit(dx, dy, start; tol, maxit)
    end
    linear.coefficients
end

"""
    duplicate_correlation(y, design = nothing; block, trim = 0.15, weights = nothing)

limma's `duplicateCorrelation` for blocks: the consensus correlation between samples of one block, and the correlation
of each row on the atanh scale (NaN where it cannot be estimated). Not ported: duplicate spots.
"""
function duplicate_correlation(y::AbstractMatrix, design = nothing; block::AbstractVector, trim::Real = 0.15,
                               weights = nothing)
    M = nan_matrix(y)
    ngenes, narrays = size(M)
    X = design === nothing ? ones(narrays, 1) : design_matrix(design, nothing)[1]
    size(X, 1) == narrays ||
        throw(ArgumentError("Number of rows of design matrix does not match number of arrays"))
    length(block) == narrays || throw(ArgumentError("Length of block does not match number of arrays"))
    blocks = sort(unique(block))
    indicator = Float64[b == level for b in block, level in blocks]
    max_block_size = Int(maximum(sum(indicator; dims = 1)))
    none = (consensus_correlation = 0.0, atanh_correlations = zeros(ngenes))
    if max_block_size == 1
        @warn "Blocks all of size 1: setting intrablock correlation to zero."
        return none
    end
    QtBlock = ls_fit(X, indicator[:, 2:end])
    if maximum(abs, view(QtBlock.effects, (QtBlock.rank+1):narrays, :); init = 0.0) < 1e-8
        @warn "Block factor already encoded in the design matrix: setting intrablock correlation to zero."
        return none
    end
    W = weights === nothing ? nothing : as_matrix_weights(weights, ngenes, narrays)[1]
    W === nothing || (M[.!(isfinite.(W) .& (W .> 0))] .= NaN)
    rho = fill(NaN, ngenes)
    for i in 1:ngenes
        obs = findall(isfinite, view(M, i, :))
        Z = indicator[obs, :]
        Z = Z[:, vec(sum(Z; dims = 1)).>0]
        length(obs) > size(X, 2) + 2 && 1 < size(Z, 2) < length(obs) - 1 || continue
        s = mixed_model2_varcomp(M[i, obs], X[obs, :], Z, W === nothing ? nothing : W[i, obs]; maxit = 20)
        rho[i] = s[2] / (s[1] + s[2])
    end
    atanh_rho = atanh.(clamp.(rho, 1 / (1 - max_block_size) + 0.01, 0.99))
    (consensus_correlation = tanh(mean_trim(filter(!isnan, atanh_rho), trim)), atanh_correlations = atanh_rho)
end

"""
    array_weights(y, design = nothing; weights = nothing, var_design = nothing, var_group = nothing, prior_n = 10)

limma's `arrayWeights` with `method = "genebygene"`: the relative reliability of each sample from the residuals of all
rows, or of each group of samples (`var_group`). Not ported: `method = "reml"`, limma's choice for complete data without
weights.
"""
function array_weights(y::AbstractMatrix, design = nothing; weights = nothing, var_design = nothing,
                       var_group = nothing, prior_n::Real = 10)
    E = nan_matrix(y)
    ngenes, narrays = size(E)
    aw = ones(narrays)
    ngenes < 2 && return aw
    X = design === nothing ? ones(narrays, 1) : design_matrix(design, nothing)[1]
    X = X[:, qr_rank_columns(X)]
    narrays - size(X, 2) < 2 && return aw
    W = weights === nothing ? nothing : Matrix{Float64}(weights)
    if W !== nothing
        size(W) == size(E) || throw(ArgumentError("dimensions of weights should match those of expression object"))
        all(w -> isfinite(w) && w >= 0, W) || throw(ArgumentError("weights must be finite and not negative"))
        E[W.==0] .= NaN
        W[W.==0] .= 1
    end
    E[isinf.(E)] .= NaN
    Z2 = variance_design(var_design, var_group, narrays)
    Z = hcat(ones(narrays), Z2)
    gam = zeros(size(Z2, 2))
    info2 = prior_n * (Z2' * Z2)
    for i in 1:ngenes
        obs = findall(isfinite, view(E, i, :))
        complete = length(obs) == narrays
        complete || length(obs) > 2 || continue
        w = W === nothing ? aw[obs] : aw[obs] .* W[i, obs]
        fit = ls_fit(X[obs, :], E[i, obs], w)
        complete || length(obs) - fit.rank >= 2 || continue
        s2 = r_mean(fit.effects[(fit.rank+1):end] .^ 2)
        s2 < 1e-15 && continue
        h1 = zeros(narrays)
        d = zeros(narrays)
        h1[obs] = 1 .- leverages(X[obs, :], w, fit)
        d[obs] = w .* (E[i, obs] .- fit.fitted) .^ 2
        info = Z' * (h1 .* Z)
        info2 = info2 .+ info[2:end, 2:end] .- (info[2:end, 1] ./ info[1, 1]) * info[1, 2:end]'
        gam = gam .+ info2 \ (Z2' * (d ./ s2 .- h1))
        aw = exp.(-(Z2 * gam))
    end
    aw
end

"The design of the log-variances of the samples: one parameter per sample, per variance group, or a given design."
function variance_design(var_design, var_group, narrays::Int)
    if var_group !== nothing
        length(var_group) == narrays || throw(ArgumentError("var_group has wrong length"))
        length(unique(var_group)) < 2 && throw(ArgumentError("Need at least two variance groups"))
        var_design = sum_coding(var_group)
    end
    var_design === nothing && return sum_coding(1:narrays)
    Z2 = Matrix{Float64}(var_design)
    Z2 = Z2 .- sum(Z2; dims = 1) ./ narrays
    Z2[:, qr_rank_columns(Z2)]
end
