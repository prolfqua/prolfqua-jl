# Detection models: how the missing values of lm_impute enter the refits -----

"""
How the missing values of a feature enter its refit (`lod_weight` of `lm_impute`). A model says which features are refitted
(`refits`), gives each missing cell its value and weights (`cell_weights`), and says when a refit borrows its residual
variance (`borrows_sigma`) and counts as imputed (`marks_imputed`).
"""
abstract type DetectionModel end

"""
`"rescue"`: features without a full fit of their observed values are refitted with every missing value at the LOD.
`"rescue_empty"` (`empty_levels`): only the missing values of factor levels without observations enter.
"""
struct Rescue <: DetectionModel
    empty_levels::Bool
end

"A model with a detection curve: every feature with missing values is refitted."
abstract type CurveModel <: DetectionModel end

"""
`"detection"`: a logistic curve for being missing on the value the observed fit predicts. Only the missingness above
`p0`, the missing rate in the top quarter of the predicted values, depends on intensity; this excess P is the weight of a
missing cell, entered between the LOD and the observed mean of its group. `"detection_p0_sample"`: one `p0` per sample.
"""
struct LogisticCurve <: CurveModel
    p0_by_sample::Bool
end

"""
`"tobit"`: the logistic curve with an intercept and a `p0` per sample; a missing cell enters at the mean of its normal
distribution below the detection threshold of its sample.
"""
struct TobitCurve <: CurveModel end

"""
`"posterior"`: a probit curve with a random-loss floor per sample; a missing cell enters at its posterior mean, counts as
one observation in the estimate and by its information in the standard errors.
"""
struct PosteriorCurve <: CurveModel end

const DETECTION_MODELS = Dict{String,DetectionModel}(
    "rescue" => Rescue(false), "rescue_empty" => Rescue(true), "detection" => LogisticCurve(false),
    "detection_p0_sample" => LogisticCurve(true), "tobit" => TobitCurve(), "posterior" => PosteriorCurve())

refits(::Rescue, needs::Bool, any_missing::Bool) = needs
refits(::CurveModel, needs::Bool, any_missing::Bool) = needs || any_missing
borrows_sigma(::Rescue, df::Real, zero_variance::Bool) = true
borrows_sigma(::CurveModel, df::Real, zero_variance::Bool) = df < 2 || zero_variance
marks_imputed(::Rescue, needs::Bool, any_entered::Bool) = any_entered
marks_imputed(::CurveModel, needs::Bool, any_entered::Bool) = needs
"A refit takes the contrasts its observed values can test from the fit of these values."
keeps_observed_contrasts(::Rescue) = true
keeps_observed_contrasts(::CurveModel) = false

"""
What each missing cell gets, features × samples: `entered` cells take part in the refit with `value`, of which `lod_share`
is the LOD. The weights are relative to a typical observation: `fit` in the estimate, `information` in the covariance,
`residual` in the residual sum of squares. `p_missing` is the share of the missingness explained by low intensity.
"""
struct CellWeights
    entered::Matrix{Bool}
    value::Matrix{Float64}
    lod_share::Matrix{Float64}
    fit::Matrix{Float64}
    information::Matrix{Float64}
    residual::Matrix{Float64}
    p_missing::Matrix{Float64}
end

"Cells weighted by P in the estimate, the covariance and the residual sum of squares."
weighted_by_p(missing_cells, value, lod_share, p) = CellWeights(missing_cells, value, lod_share, p, p, p, p)

"""
    cell_weights(model, data, predicted, sd, lod) -> CellWeights

`predicted` is the value of the observed fit at each cell, NaN where that fit does not predict; `sd` the standard
deviation of a typical observation of each feature.
"""
function cell_weights(model::Rescue, data::ImputeData, predicted, sd, lod::LimitOfDetection)
    entered = Matrix{Bool}(isnan.(data.y))
    model.empty_levels && (entered .&= in_empty_level(data))
    one = ones(size(data.y))
    weighted_by_p(entered, lod.lod .* one, one, one)
end

"Cells whose level of a model term (level combination of an interaction) has no observation of their feature."
function in_empty_level(data::ImputeData)
    empty = falses(size(data.y))
    for term in data.formula.terms
        empty .|= level_sums(.!isnan.(data.y), level_index(data.grid.annotation, term)) .== 0
    end
    empty
end

"All cells in the order feature by feature: missing or not, predicted value (the LOD where there is none), sample."
struct CurveCells
    missing_cell::Vector{Bool}
    predictable::Vector{Bool}
    x::Vector{Float64}
    sample::Vector{Int}
    n_samples::Int
end

function CurveCells(data::ImputeData, predicted::Matrix{Float64}, lod::Float64)
    by_feature(m) = vec(permutedims(m))
    x = by_feature(predicted)
    CurveCells(by_feature(isnan.(data.y)), .!isnan.(x), replace(x, NaN => lod), repeat(axes(data.y, 2), size(data.y, 1)),
               size(data.y, 2))
end

"Values in the order of `CurveCells` as a features × samples matrix."
as_cells(values::Vector{Float64}, cells::CurveCells) = permutedims(reshape(values, cells.n_samples, :))

function cell_weights(model::CurveModel, data::ImputeData, predicted::Matrix{Float64}, sd::Vector{Float64},
                      lod::LimitOfDetection)
    missing_cells = Matrix{Bool}(isnan.(data.y))
    if !any(missing_cells)   # nothing to enter, and a curve would not converge
        one = ones(size(data.y))
        return weighted_by_p(missing_cells, lod.lod .* one, one, 0 .* one)
    end
    curve_weights(model, data, missing_cells, CurveCells(data, predicted, lod.lod), sd, lod.lod)
end

function curve_weights(model::Union{LogisticCurve,TobitCurve}, data::ImputeData, missing_cells::Matrix{Bool},
                       cells::CurveCells, sd::Vector{Float64}, lod::Float64)
    group = sample_term(model) ? cells.sample : ones(Int, length(cells.x))
    curve = binomial_curve(LOGIT, cells.missing_cell, cells.x, group)
    eta = curve.intercept[group] .+ curve.slope .* cells.x
    p0 = p0_of_cells(cells, p0_per_sample(model))
    p = as_cells([cells.predictable[k] ? max(0.0, (logit_inverse(eta[k]) - p0[k]) / (1 - p0[k])) : 1.0
                  for k in eachindex(eta)], cells)
    value, lod_share = entered_values(model, data, cells, eta, curve.slope, p0, sd, lod)
    weighted_by_p(missing_cells, value, lod_share, p)
end

sample_term(::LogisticCurve) = false
sample_term(::TobitCurve) = true
p0_per_sample(model::LogisticCurve) = model.p0_by_sample
p0_per_sample(::TobitCurve) = true

"Between the LOD and the observed mean of the cell's group: the LOD counts as one more value of the group."
function entered_values(::LogisticCurve, data::ImputeData, cells::CurveCells, eta, slope, p0, sd, lod::Float64)
    level = level_index(data.grid.annotation, data.factors)
    observed = .!isnan.(data.y)
    n = level_sums(observed, level)
    total = level_sums(ifelse.(observed, data.y, 0.0), level)
    (lod .+ total) ./ (n .+ 1), 1 ./ (n .+ 1)
end

"""
The mean of a normal around the predicted value truncated at the threshold of the sample, where its curve without random
loss crosses 1/2; the threshold stays within the range of the predicted values. The LOD for cells without prediction.
"""
function entered_values(::TobitCurve, data::ImputeData, cells::CurveCells, eta::Vector{Float64}, slope::Float64,
                        p0::Vector{Float64}, sd::Vector{Float64}, lod::Float64)
    usable(s) = isfinite(s) && s > 0
    typical_sd = any(usable, sd) ? median(filter(usable, sd)) : NaN
    lowest, highest = extrema(cells.x[cells.predictable])
    value = fill(lod, length(eta))
    for k in findall(cells.predictable)
        own = sd[(k-1)÷cells.n_samples+1]
        sigma = usable(own) ? own : typical_sd
        x = cells.x[k]
        threshold = clamp(x + (qlogis(p0[k] + (1 - p0[k]) / 2) - eta[k]) / slope, lowest, highest)
        value[k] = x - sigma * mills_ratio((threshold - x) / sigma)
    end
    as_cells(value, cells), as_cells(ifelse.(cells.predictable, 0.0, 1.0), cells)
end

"dnorm(a) / pnorm(a)"
mills_ratio(a::Float64) = exp(logpdf(Normal(), a) - logcdf(Normal(), a))

"p0 of each predictable cell: the missing rate of the cells in the top quarter of the predicted values, over all cells or per sample."
function p0_of_cells(cells::CurveCells, by_sample::Bool)
    p0 = fill(NaN, length(cells.x))
    group = by_sample ? cells.sample : ones(Int, length(cells.x))
    for g in unique(group)
        rows = findall(cells.predictable .& (group .== g))
        isempty(rows) || (p0[rows] .= p0_top_quarter(cells.missing_cell[rows], cells.x[rows]))
    end
    p0
end

function p0_top_quarter(missing_cell::Vector{Bool}, x::Vector{Float64})
    top = x .>= quantile7(x, [0.75])[1]
    count(missing_cell .& top) / count(top)
end

# Binomial regression on one slope and an intercept per group -----

"Link of a binomial regression: `inverse(eta)`, its `density`, and eta of the starting values 1/4 and 3/4."
struct BinomialLink{F,G}
    inverse::F
    density::G
    eta_quarter::Float64
end

"R's inverse logit, which stays away from 0 and 1."
function logit_inverse(eta::Float64)
    odds = eta < -30 ? eps() : eta > 30 ? 1 / eps() : exp(eta)
    odds / (1 + odds)
end
logit_density(eta::Float64) = abs(eta) > 30 ? eps() : exp(eta) / (1 + exp(eta))^2
const PROBIT_LIMIT = -quantile(Normal(), eps())
const LOGIT = BinomialLink(logit_inverse, logit_density, qlogis(0.25))
const PROBIT = BinomialLink(eta -> cdf(Normal(), clamp(eta, -PROBIT_LIMIT, PROBIT_LIMIT)),
                            eta -> max(pdf(Normal(), eta), eps()), quantile(Normal(), 0.25))

"""
    binomial_curve(link, y, x, group) -> (intercept, slope)

Maximum likelihood of P(y) = inverse(intercept[group] + slope * x) by the iteratively reweighted least squares of R's
`glm.fit`, with its starting values and stopping rule. With one slope each step is a regression within the groups.
"""
function binomial_curve(link::BinomialLink, y::Vector{Bool}, x::Vector{Float64}, group::Vector{Int})
    deviance(mu) = -2 * r_sum(log(y[k] ? mu[k] : 1 - mu[k]) for k in eachindex(y))
    eta = [v ? -link.eta_quarter : link.eta_quarter for v in y]
    mu = link.inverse.(eta)
    previous = deviance(mu)
    intercept = zeros(maximum(group))
    slope = 0.0
    for _ in 1:25
        density = link.density.(eta)
        w = density .^ 2 ./ (mu .* (1 .- mu))
        z = eta .+ (y .- mu) ./ density
        intercept, slope = within_group_line(x, z, w, group, length(intercept))
        eta = intercept[group] .+ slope .* x
        mu = link.inverse.(eta)
        current = deviance(mu)
        abs(current - previous) / (abs(current) + 0.1) < 1e-8 && return (intercept = intercept, slope = slope)
        previous = current
    end
    @warn "the detection curve did not converge"
    (intercept = intercept, slope = slope)
end

"Weighted least squares of `z` on `x` with one slope and an intercept per group."
function within_group_line(x::Vector{Float64}, z::Vector{Float64}, w::Vector{Float64}, group::Vector{Int}, n::Int)
    total, mean_x, mean_z = zeros(n), zeros(n), zeros(n)
    for k in eachindex(x)
        g = group[k]
        total[g] += w[k]
        mean_x[g] += w[k] * x[k]
        mean_z[g] += w[k] * z[k]
    end
    mean_x ./= total
    mean_z ./= total
    sxx = sxz = 0.0
    for k in eachindex(x)
        g = group[k]
        dx = x[k] - mean_x[g]
        sxx += w[k] * dx^2
        sxz += w[k] * dx * (z[k] - mean_z[g])
    end
    slope = sxz / sxx
    mean_z .- slope .* mean_x, slope
end

# Posterior of the missing values -----

"""
A missing cell was censored, not lost at random, with probability `P`; censored, its value has the mean
`x + sigma * k * lambda` with `k = sigma * slope` within [-1, 1] and `lambda = dnorm(eta) / pnorm(eta)`. It enters at the
mean of both cases and carries the information `P * k^2 * lambda * (eta + P * lambda)`, at least 0, into the covariance.
Cells without prediction enter at the LOD with weight 1.
"""
function curve_weights(::PosteriorCurve, data::ImputeData, missing_cells::Matrix{Bool}, cells::CurveCells,
                       sd::Vector{Float64}, lod::Float64)
    curve = floor_curve(cells)
    typical_sd = median(filter(isfinite, sd))
    n = length(cells.x)
    p, value, information = ones(n), fill(lod, n), ones(n)
    for k in findall(cells.predictable)
        own = sd[(k-1)÷cells.n_samples+1]
        sigma = isfinite(own) ? own : typical_sd
        j = cells.sample[k]
        eta = curve.intercept[j] + curve.slope * cells.x[k]
        censored = log1p(-curve.p0[j]) + logcdf(Normal(), eta)
        p[k] = exp(censored - log_add(log(curve.p0[j]), censored))
        lambda = mills_ratio(eta)
        slope = clamp(sigma * curve.slope, -1.0, 1.0)
        value[k] = cells.x[k] + p[k] * sigma * slope * lambda
        information[k] = max(0.0, p[k] * slope^2 * lambda * (eta + p[k] * lambda))
    end
    unpredicted = as_cells(ifelse.(cells.predictable, 0.0, 1.0), cells)
    CellWeights(missing_cells, as_cells(value, cells), unpredicted, ones(size(data.y)), as_cells(information, cells),
                unpredicted, as_cells(p, cells))
end

"log(exp(a) + exp(b)) without overflow"
log_add(a::Float64, b::Float64) = max(a, b) + log1p(exp(min(a, b) - max(a, b)))

"""
    floor_curve(cells) -> (intercept, slope, p0)

Probit detection curve with a random-loss floor per sample, `p0[j] + (1 - p0[j]) * pnorm(intercept[j] + slope * x)`, by
maximum likelihood with `Limma.vmmin`. Parameters, as in R: intercept of the first sample, slope, differences of the other
intercepts to the first, floors on the logit scale. Start: the probit curve of all samples together, and the missing rate in
the top quarter of the predicted values.
"""
function floor_curve(cells::CurveCells)
    m = cells.n_samples
    pooled = binomial_curve(PROBIT, cells.missing_cell, cells.x, ones(Int, length(cells.x)))
    start_p0 = map(1:m) do j
        rows = findall(cells.predictable .& (cells.sample .== j))
        isempty(rows) && throw(ArgumentError("lod_weight \"posterior\": a sample has no value the observed fits predict"))
        clamp(p0_top_quarter(cells.missing_cell[rows], cells.x[rows]), 1e-3, 0.5)
    end
    start = vcat(pooled.intercept[1], pooled.slope, zeros(m - 1), qlogis.(start_p0))
    fit = vmmin(par -> floor_curve_loss(par, cells), (G, par) -> floor_curve_gradient!(G, par, cells), start; maxit = 1000)
    fit.converged || throw(ArgumentError("the detection curve with random-loss floor did not converge"))
    par = fit.par
    (intercept = [sample_intercept(par, j) for j in 1:m], slope = par[2], p0 = plogis.(par[(m+2):end]))
end

sample_intercept(par::Vector{Float64}, j::Int) = j == 1 ? par[1] : par[1] + par[j+1]

"Minus the log-likelihood."
function floor_curve_loss(par::Vector{Float64}, cells::CurveCells)
    m = cells.n_samples
    loss = 0.0
    for k in eachindex(cells.x)
        j = cells.sample[k]
        q = par[m+1+j]
        eta = sample_intercept(par, j) + par[2] * cells.x[k]
        log_kept = -log1pexp(q)
        loss += cells.missing_cell[k] ? log_add(-log1pexp(-q), log_kept + logcdf(Normal(), eta)) :
                log_kept + logcdf(Normal(), -eta)
    end
    -loss
end

function floor_curve_gradient!(G::Vector{Float64}, par::Vector{Float64}, cells::CurveCells)
    m = cells.n_samples
    fill!(G, 0.0)
    for k in eachindex(cells.x)
        j = cells.sample[k]
        q = par[m+1+j]
        eta = sample_intercept(par, j) + par[2] * cells.x[k]
        p0 = plogis(q)
        if cells.missing_cell[k]
            log_missing = log_add(-log1pexp(-q), -log1pexp(q) + logcdf(Normal(), eta))
            d_eta = exp(log1p(-p0) + logpdf(Normal(), eta) - log_missing)
            d_q = exp(logcdf(Normal(), -eta) - log_missing) * p0 * (1 - p0)
        else
            d_eta = -mills_ratio(-eta)
            d_q = -p0
        end
        G[1] -= d_eta
        G[2] -= d_eta * cells.x[k]
        j > 1 && (G[j+1] -= d_eta)
        G[m+1+j] -= d_q
    end
end
