# Linear models with precision weights from the variance trend, corrected for groups with imputed values only

"""
    dpc_de(y, design = nothing; coef_names = nothing, kwargs...) -> MArrayLM

Linear models for the protein values of `dpc_quant`, weighted by a variance trend that takes the standard errors of
the values into account. Values without any observed peptide count as imputed: a group of samples that has only such
values adds no residual degrees of freedom. Continue with `ebayes` and `top_table`; for the other arguments see
`vooma_lm_fit_with_imputation`.
"""
function dpc_de(y::EList, design = nothing; kwargs...)
    haskey(y.other, "standard_error") ||
        throw(ArgumentError("standard errors not found. y should be an EList produced by dpc_quant()."))
    vooma_lm_fit_with_imputation(y, design; imputed = y.other["n_observations"] .== 0,
                                 predictor = log.(y.other["standard_error"] .+ 1e-6), kwargs...)
end

"""
    vooma_lm_fit_with_imputation(y, design = nothing; prior_weights = nothing, imputed = nothing, block = nothing,
                                 sample_weights = false, var_design = nothing, var_group = nothing, prior_n = 10,
                                 predictor = nothing, span = nothing, legacy_span = false, coef_names = nothing)
        -> MArrayLM

limpa's `voomaLmFitWithImputation`: `vooma` weights and the linear models of `lm_fit` in one step.

- `imputed`: matrix of the size of `y`, true for imputed values; fitted values that rest on them alone cost
  residual degrees of freedom
- `predictor`: one value per row or per cell, combined with the average log-expression to predict the variance
- `block`: samples of one block are correlated (`duplicate_correlation`); `correlation` of the result
- `sample_weights`, `var_design`, `var_group`, `prior_n`: estimate the reliability of the samples (`array_weights`)

`plot_variance_trend` draws the trend of the result.
"""
function vooma_lm_fit_with_imputation(y::EList, design = nothing; prior_weights = nothing, imputed = nothing,
                                      block = nothing, sample_weights::Bool = false, var_design = nothing,
                                      var_group = nothing, prior_n::Real = 10, predictor = nothing, span = nothing,
                                      legacy_span::Bool = false, coef_names = nothing)
    with_samples = sample_weights || var_design !== nothing || var_group !== nothing
    prior_weights !== nothing && with_samples &&
        throw(ArgumentError("Can't specify prior_weights and estimate sample weights"))
    E = y.E
    ngenes, narrays = size(E)
    narrays < 2 && throw(ArgumentError("Too few samples"))
    ngenes < 2 && throw(ArgumentError("Need multiple rows"))
    A = row_means(E)
    any(isnan, A) && throw(ArgumentError("y contains entirely NA rows"))
    X, names = design !== nothing ? design_matrix(design, coef_names) :
               y.design !== nothing ? (y.design, something(y.design_names, ["x$j" for j in axes(y.design, 2)])) :
               (ones(narrays, 1), ["GrandMean"])
    P = predictor === nothing ? nothing : checked_predictor(predictor, E)
    prior = prior_weights === nothing ? nothing : as_matrix_weights(prior_weights, ngenes, narrays)[1]
    fit_all(weights; correlated...) =
        lm_fit(E, X; weights = weights === nothing ? y.weights : weights, genes = y.genes, coef_names = names,
               correlated...)

    lost = lost_cells(E, X, imputed)
    corrected = correct_lost_df(fit_all(prior), lost, prior)
    if lost !== nothing
        typical = observed_median(A)
        A[lost.rows] = [corrected.df_residual[row] < 0.5 ? typical : average
                        for (row, average) in zip(lost.rows, row_means(lost.values))]
    end
    predictor_mean = P === nothing ? nothing : mean_predictor(P, lost)
    if span === nothing
        span = legacy_span ? choose_lowess_span(ngenes; small_n = 10, min_span = 0.3, power = 0.5) :
               choose_lowess_span(ngenes; small_n = 50, min_span = 0.3, power = 1 / 3)
    end
    trend = variance_trend(corrected, A, P, predictor_mean, span, lost !== nothing)
    combine(w) = prior === nothing ? w : w .* prior
    weights = combine(trend.weights)

    sw = nothing
    correlation = nothing
    if block !== nothing || with_samples
        # first estimates of sample weights and correlation, then a trend from the fit that uses them
        if with_samples
            sw = array_weights(E, X; weights, var_design, var_group, prior_n)
            block === nothing || (weights = weights .* sw')
        end
        block === nothing || (correlation = consensus(E, X, block, weights))
        corrected = correct_lost_df(fit_all(with_samples ? sw : prior; block, correlation), lost,
                                    with_samples ? repeat(sw', ngenes, 1) : prior; block, correlation)
        trend = variance_trend(corrected, A, P, predictor_mean, span, lost !== nothing)
        weights = combine(trend.weights)
        if with_samples
            sw = array_weights(E, X; weights, var_design, var_group, prior_n)
            weights = weights .* sw'
        end
        block === nothing || (correlation = consensus(E, X, block, weights))
    end

    fit = correct_lost_df(fit_all(weights; block, correlation), lost, weights; block, correlation)
    update(fit; elist = update(y; weights), span = Float64(span), sample_weights = sw,
           trend = (x = trend.x, y = trend.y, line = trend.line, xlabel = trend.xlabel))
end

vooma_lm_fit_with_imputation(y::AbstractMatrix, design = nothing; kwargs...) =
    vooma_lm_fit_with_imputation(EList(E = nan_matrix(y)), design; kwargs...)

"The precision predictor as a matrix of the size of `E`, finite where `E` has values."
function checked_predictor(predictor, E::Matrix{Float64})
    given = predictor isa AbstractVector ? reshape(predictor, :, 1) : predictor
    P = nan_matrix(given)
    size(P, 1) == size(E, 1) && size(P, 2) in (1, size(E, 2)) ||
        throw(ArgumentError("predictor is of wrong dimension"))
    size(P, 2) == size(E, 2) || (P = repeat(P, 1, size(E, 2)))
    any(isinf, P) && throw(ArgumentError("predictor contains infinite values"))
    any(isnan.(P) .& .!isnan.(E)) && throw(ArgumentError("All observed y values must have non-NA predictors"))
    P
end

"""
Cells whose fitted value rests on imputed values alone: the `rows` that have such cells and `E` of these rows with
NaN there; `nothing` when there are none.
"""
function lost_cells(E::Matrix{Float64}, X::Matrix{Float64}, imputed)
    imputed === nothing && return nothing
    size(imputed) == size(E) || throw(ArgumentError("imputed must have same dimensions as y"))
    any(isnan, E) && throw(ArgumentError("y is imputed but also has NAs"))
    maximum(sum(imputed; dims = 2)) <= 1 && return nothing
    narrays = size(E, 2)
    with_intercept = hcat(ones(narrays), X)
    hat = leverages(with_intercept, ones(narrays), ls_fit(with_intercept, zeros(narrays)))
    rows = findall(>(0.9999), imputed * hat)
    isempty(rows) && return nothing
    # a fitted value that does not change when the observed values do rests on imputed ones
    values = E[rows, :]
    shifted = [imputed[i, j] ? E[i, j] : E[i, j] + narrays + 1 for i in rows, j in 1:narrays]
    change = ls_fit(X, permutedims(shifted)).fitted .- ls_fit(X, permutedims(values)).fitted
    lost = imputed[rows, :] .& (abs.(permutedims(change)) .< 0.01)
    affected = findall(vec(any(lost; dims = 2)))
    isempty(affected) && return nothing
    values[lost] .= NaN
    (rows = rows[affected], values = values[affected, :])
end

observed_median(x) = median(filter(!isnan, x))

"""
`fit` with residual standard deviation and degrees of freedom of the rows with lost cells taken from a fit without
these cells; rows without degrees of freedom left get the median standard deviation.
"""
function correct_lost_df(fit::MArrayLM, lost, weights; block = nothing, correlation = nothing)
    lost === nothing && return fit
    without = with_logger(NullLogger()) do
        lm_fit(lost.values, something(fit.design); weights = weights === nothing ? nothing : weights[lost.rows, :],
               block, correlation)
    end
    sigma = copy(fit.sigma)
    df_residual = copy(fit.df_residual)
    typical = observed_median(fit.sigma)
    for (row, own_sigma, df) in zip(lost.rows, without.sigma, without.df_residual)
        sigma[row] = df < 0.5 ? typical : own_sigma
        df_residual[row] = df
    end
    update(fit; sigma, df_residual)
end

"Mean of the predictor over the samples of each row, without the lost cells."
function mean_predictor(P::Matrix{Float64}, lost)
    average = row_means(P)
    lost === nothing && return average
    average[lost.rows] = row_means([isnan(lost.values[k, j]) ? NaN : P[row, j]
                                    for (k, row) in enumerate(lost.rows), j in axes(P, 2)])
    typical = observed_median(average)
    [isnan(v) ? typical : v for v in average]
end

"""
Trend of the square root of the residual standard deviation against the average log-expression, or against its best
linear combination with the predictor, and the weights 1 / variance it predicts for each cell.
"""
function variance_trend(fit::MArrayLM, A::Vector{Float64}, P, predictor_mean, span::Real, df_lost::Bool)
    j = something(fit.pivot)[1:fit.rank]
    mu = fit.coefficients[:, j] * something(fit.design)[:, j]'
    x = A
    y = sqrt.(fit.sigma)
    if P !== nothing
        combined = ls_fit(hcat(ones(length(A)), A, predictor_mean), y)
        b = combined.coefficients
        x = combined.fitted
        mu = b[1] .+ b[2] .* mu .+ b[3] .* P
    end
    line = if df_lost
        o = r_order(x)
        (x = x[o], y = loess_fit(y, x; span, weights = fit.df_residual).fitted[o])
    else
        lowess(x, y; f = span)
    end
    (weights = 1 ./ approx_rule2(line.x, line.y, mu; ordered = true) .^ 4, x = x, y = y, line = line,
     xlabel = P === nothing ? "Average log2 expression" : "Combined predictor")
end

"The consensus correlation within blocks, 0 where it cannot be estimated."
function consensus(E::Matrix{Float64}, X::Matrix{Float64}, block, weights::Matrix{Float64})
    rho = with_logger(NullLogger()) do
        duplicate_correlation(E, X; block, weights).consensus_correlation
    end
    isnan(rho) ? 0.0 : rho
end
