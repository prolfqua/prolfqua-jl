# Imputation by exponential tilting: under a logistic detection curve with slope b, values that are missing have mean
# mu - b * sigma^2 when the observed ones have mean mu and variance sigma^2

"Variance of the observed values of a vector around `center`; NaN for a single value."
function observed_variance(x, center::Float64)
    n = 0
    s = 0.0
    for v in x
        isnan(v) && continue
        n += 1
        s += (v - center)^2
    end
    s / (n - 1)
end

"Variance of the prediction of a missing value from `nobs` observed ones, with `df` degrees of freedom for `sigma2`."
prediction_variance(nobs, sigma2, df, dpc_slope) =
    (nobs + 1) / nobs * sigma2 + 2 / df * (dpc_slope * sigma2)^2

"""
    exp_tilt_by_rows(y; dpc_slope = 0.7, sigma_obs = nothing) -> (mu_missing, prediction_variance, n_missing)

Mean of the missing values of each row by exponential tilting; one standard deviation for all rows, `sigma_obs` or
the square root of the 90% quantile of their variances.
"""
function exp_tilt_by_rows(y::AbstractMatrix; dpc_slope::Real = 0.7, sigma_obs = nothing)
    Y = nan_matrix(y)
    nobs = [count(!isnan, view(Y, i, :)) for i in axes(Y, 1)]
    m = row_means(Y)
    sigma2 = if sigma_obs !== nothing
        Float64(sigma_obs)^2
    elseif maximum(nobs) < 2
        NaN
    else
        quantile7([observed_variance(view(Y, i, :), m[i]) for i in axes(Y, 1) if nobs[i] > 1], [0.9])[1]
    end
    mu_missing = m .- dpc_slope * sigma2
    sigma2 = max(sigma2, 0.001)
    (mu_missing = mu_missing, prediction_variance = prediction_variance.(nobs, sigma2, maximum(nobs) - 1, dpc_slope),
     n_missing = size(Y, 2) .- nobs)
end

"""
    exp_tilt_by_columns(y; dpc_slope = 0.7) -> (mu_missing, prediction_variance, n_missing)

Mean of the missing values of each column by exponential tilting, each column with its own standard deviation; columns
with fewer than 6 observed values take the 75% quantile of the variances.
"""
function exp_tilt_by_columns(y::AbstractMatrix; dpc_slope::Real = 0.7)
    Y = nan_matrix(y)
    nobs = [count(!isnan, view(Y, :, j)) for j in axes(Y, 2)]
    n_missing = size(Y, 1) .- nobs
    maximum(nobs) < 2 &&
        return (mu_missing = fill(NaN, size(Y, 2)), prediction_variance = fill(NaN, size(Y, 2)), n_missing = n_missing)
    m = row_means(permutedims(Y))
    df = max.(nobs .- 1, 0)
    sigma2 = [max(observed_variance(view(Y, :, j), m[j]), 0.1) for j in axes(Y, 2)]
    few = df .< 5
    if any(few)
        sigma2[few] .= quantile7(filter(!isnan, sigma2), [0.75])[1]
        df[few] .= maximum(df)
    end
    (mu_missing = m .- dpc_slope .* sigma2, prediction_variance = prediction_variance.(nobs, sigma2, df, dpc_slope),
     n_missing = n_missing)
end

"""
    impute_by_exp_tilt(y; dpc_slope = 0.7, prior_logfc = nothing, by = "both")

`y` with its missing values replaced by their expected values under exponential tilting, by `"rows"`, `"columns"` or
`"both"`, the mean of the two weighted by precision. An `EList` of raw intensities is log2-transformed first.
"""
function impute_by_exp_tilt(y::AbstractMatrix; dpc_slope::Real = 0.7, prior_logfc = nothing, by::String = "both")
    by in ("rows", "columns", "both") || throw(ArgumentError("by must be \"rows\", \"columns\" or \"both\""))
    Y = nan_matrix(y)
    observed = filter(!isnan, vec(Y))
    if length(observed) < 2
        @warn "Less than 2 observations, exponential tilting not possible, replacing NAs with zeros"
        Y[isnan.(Y)] .= 0
        return Y
    end
    if size(Y, 1) == 1 && by == "both"
        by = "rows"
    end
    rows = by == "columns" ? nothing : exp_tilt_by_rows(Y; dpc_slope, sigma_obs = prior_logfc)
    columns = by == "rows" ? nothing : exp_tilt_by_columns(Y; dpc_slope)
    if by == "rows"
        return [isnan(Y[i, j]) ? rows.mu_missing[i] : Y[i, j] for i in axes(Y, 1), j in axes(Y, 2)]
    elseif by == "columns"
        return [isnan(Y[i, j]) ? columns.mu_missing[j] : Y[i, j] for i in axes(Y, 1), j in axes(Y, 2)]
    end
    # rows and columns without a mean of their own take that of all values
    center = r_mean(observed)
    sigma2 = observed_variance(observed, center)
    overall = (mu = center - dpc_slope * sigma2,
               variance = prediction_variance(length(observed), sigma2, length(observed) - 1, dpc_slope))
    for part in (rows, columns), k in eachindex(part.mu_missing)
        if isnan(part.mu_missing[k])
            part.mu_missing[k] = overall.mu
            part.prediction_variance[k] = overall.variance
        end
    end
    for j in axes(Y, 2), i in axes(Y, 1)
        isnan(Y[i, j]) || continue
        vr = rows.prediction_variance[i]
        vc = columns.prediction_variance[j]
        Y[i, j] = (rows.mu_missing[i] / vr + columns.mu_missing[j] / vc) / (1 / vr + 1 / vc)
    end
    Y
end

impute_by_exp_tilt(y::EList; kwargs...) = (z = log_scale(y); update(z; E = impute_by_exp_tilt(z.E; kwargs...)))

"An EList on the log2 scale: raw intensities log2-transformed, those below 1e-8 missing."
log_scale(y::EList) = y.raw ? update(y; E = log2_or_missing(y.E), raw = false) : y
log2_or_missing(y::AbstractMatrix) = [v < 1e-8 ? NaN : log2(v) for v in y]
