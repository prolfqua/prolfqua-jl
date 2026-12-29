# M-estimation with the Huber score and the unweighted design covariance of MASS::summary.rlm.
struct RLMFacade <: AbstractFacade end

function huber_fit(X, y, initial)
    n, p = size(X)
    n == p && return initial
    zero_variance(initial.sigma, mean(y)) && return initial
    residuals = y .- X * initial.coefficients
    coefficients, scale, weights = initial.coefficients, 0.0, ones(n)
    for _ in 1:20
        scale = median(abs.(residuals)) / 0.6745
        iszero(scale) && break
        weights = min.(1.0, 1.345 .* scale ./ abs.(residuals))
        coefficients = ls_fit(X, y, weights).coefficients
        previous = residuals
        residuals = y .- X * coefficients
        sum(abs2, residuals .- previous) <= 1e-8 * max(1e-20, sum(abs2, previous)) && break
    end
    df = sum(weights) - p
    df > 0 || return nothing
    psi = clamp.(residuals, -1.345 * scale, 1.345 * scale)
    m = count(x -> abs(x) <= 1.345 * scale, residuals) / n
    kappa = 1 + p * (1 - m) / ((n - 1) * m)
    variance = sum(abs2, psi) / (n - p) * (kappa / m)^2
    FeatureFit(; coefficients, initial.cov_unscaled, initial.null_space,
               sigma = sqrt(sum(weights .* residuals .^ 2) / df), scale = variance,
               df_residual = df, rank = p)
end

# Singular fits with estimable contrasts are retained by the R strategy interface.
function strategy_fits(grid, formula, y, refit = nothing)
    fitted = fit_features(grid, formula, y, ones(size(y)))
    for i in eachindex(fitted.fits)
        initial = fitted.fits[i]
        isnothing(initial) && continue
        design = something(fitted.designs[i])
        if !isnothing(refit) && initial.rank < ncoefficients(design)
            fitted.fits[i] = nothing
        elseif !isnothing(refit)
            values = y[i, design.samples]
            observed = .!isnan.(values)
            fitted.fits[i] = refit(design.X[observed, :], values[observed], initial)
        end
        isnothing(fitted.fits[i]) && (fitted.designs[i] = nothing)
    end
    assert_estimable_fit(fitted.fits)
    fitted
end

function fit_contrasts(::RLMFacade, lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}})
    formula, grid = model_input(lfq, modelstr, contrasts)
    fitted = strategy_fits(grid, formula, cells(grid, response(lfq)), huber_fit)
    select!(moderated_wald_contrasts(fitted, contrasts, modelstr), Not("lod_weight_sum"))
end

register_facade("rlm", lfq -> RLMFacade();
                label = "Robust linear model",
                description = "Reduce the influence of outlying observations in each linear fit.")
