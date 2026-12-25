# The detection probability curve: logit P(observed) = beta0 + beta1 * log-intensity

"Parameters of a detection probability curve: a pair, or the result of `dpc`."
dpc_parameters(curve::NamedTuple) = haskey(curve, :dpc) ? dpc_parameters(curve.dpc) : dpc_parameters(Tuple(curve))
dpc_parameters(curve) = (Float64(curve[1]), Float64(curve[2]))

"""
    dpc(y; model = "cn", dpc_start = nothing, dpc_slope_start = 0.7, iterations = 2, subset = 2000, robust = true)

Detection probability curve of peptide log-intensities `y` (matrix or `EList`): `dpc_cn` (complete values normal,
`model = "cn"`) or `dpc_on` (observed values normal, `model = "on"`). The field `dpc` holds intercept and slope.
"""
function dpc(y; model::String = "cn", dpc_start = nothing, dpc_slope_start::Real = 0.7, iterations::Int = 2,
             subset::Int = 2000, robust::Bool = true)
    model == "cn" && return dpc_cn(y; dpc_start, dpc_slope_start, iterations, subset)
    model == "on" && return dpc_on(y; dpc_start, dpc_slope_start, robust)
    throw(ArgumentError("model must be \"cn\" or \"on\""))
end

"The log-intensities of an `EList` or a matrix, NaN for missing values."
expression(y::EList)::Matrix{Float64} = log_scale(y).E
expression(y::AbstractMatrix)::Matrix{Float64} = nan_matrix(y)

"""
    estimate_dpc_intercept(y; dpc_slope = 0.8)

Intercept of the detection probability curve with a given slope that reproduces the overall share of missing values.
"""
function estimate_dpc_intercept(y; dpc_slope::Real = 0.8)
    Y = expression(y)
    observed = vec(.!isnan.(Y))
    abs(dpc_slope) < 1e-8 && return qlogis(count(observed) / length(observed))
    x::Vector{Float64} = vec(impute_by_exp_tilt(Y; dpc_slope))
    length(x) > 10_000 || return logit_intercept(Float64.(observed), ones(length(x)), dpc_slope .* x)
    # more than 10000 values: 300 intervals of equal width stand for them
    lo, hi = extrema(x)
    breaks = collect(range(lo, hi; length = 301))
    breaks[1] = lo - (hi - lo) / 1000
    breaks[end] = hi + (hi - lo) / 1000
    n = zeros(300)
    total = zeros(300)
    detected = zeros(300)
    for (v, obs) in zip(x, observed)
        k = searchsortedfirst(breaks, v) - 1
        n[k] += 1
        total[k] += v
        detected[k] += obs
    end
    used = n .> 0
    logit_intercept((detected./n)[used], n[used], dpc_slope .* (total./n)[used])
end

"Intercept of a binomial regression with logit link and `offset`, as R's `glm.fit`; `share` observed among `weight`."
function logit_intercept(share::Vector{Float64}, weight::Vector{Float64}, offset::Vector{Float64})
    eta = qlogis.((weight .* share .+ 0.5) ./ (weight .+ 1))
    mu = plogis.(eta)
    part(a, b) = a == 0 ? 0.0 : a * log(a / b)
    deviance(mu) = 2 * r_sum(weight .* (part.(share, mu) .+ part.(1 .- share, 1 .- mu)))
    previous = deviance(mu)
    intercept = 0.0
    for _ in 1:25
        slope = dlogis.(eta)
        w = weight .* slope .^ 2 ./ (mu .* (1 .- mu))
        intercept = r_sum(w .* (eta .- offset .+ (share .- mu) ./ slope)) / r_sum(w)
        eta = offset .+ intercept
        mu = plogis.(eta)
        current = deviance(mu)
        abs(current - previous) / (abs(current) + 0.1) < 1e-8 && break
        previous = current
    end
    intercept
end

const NORMAL_NODES = Ref{NamedTuple{(:nodes, :weights),Tuple{Vector{Float64},Vector{Float64}}}}()
"The 16 nodes and weights with which limpa integrates over a normal distribution."
function normal_nodes()
    isassigned(NORMAL_NODES) || (NORMAL_NODES[] = gauss_quad_prob_normal(16))
    NORMAL_NODES[]
end

"""
Probability that a value from a normal distribution is missing, and its integrals with the density of the curve:
`G` = E[1 - P(eta)], `D` = E[dlogis(eta)], `Dz` = E[z dlogis(eta)], `T` = E[dlogis(eta) tanh(eta / 2)] for
eta = b0 + b1 (mu + sigma z), z standard normal.
"""
@inline function missing_integrals(b0::Float64, b1::Float64, mu::Float64, sigma::Float64, nodes::Vector{Float64},
                                   weights::Vector{Float64})
    G = D = Dz = T = 0.0
    @inbounds for q in eachindex(nodes)
        z = nodes[q]
        eta = b0 + b1 * (mu + sigma * z)
        e = exp(-abs(eta))
        up = eta > 0 ? e / (1 + e) : 1 / (1 + e)
        d = e / (1 + e)^2
        w = weights[q]
        G += w * up
        D += w * d
        Dz += w * z * d
        T += w * d * (eta > 0 ? 1 - e : e - 1) / (1 + e)
    end
    (G = G, D = D, Dz = Dz, T = T)
end

"The probability `G` of `missing_integrals` alone."
@inline function missing_probability(b0::Float64, b1::Float64, mu::Float64, sigma::Float64, nodes::Vector{Float64},
                                     weights::Vector{Float64})
    G = 0.0
    @inbounds for q in eachindex(nodes)
        G += weights[q] / (1 + exp(b0 + b1 * (mu + sigma * nodes[q])))
    end
    G
end

"""
    dpc_cn(y; dpc_start = nothing, dpc_slope_start = 0.7, iterations = 2, subset = 2000)
        -> (dpc, mu, sigma, n_detected, n_samples)

Detection probability curve by maximum likelihood when the complete log-intensities of each peptide are normal, by
alternating between the mean and standard deviation of each peptide (`mu`, `sigma`) and the curve. With more than
`subset` peptides a systematic sample of them is used, sorted by missing values and mean.
"""
function dpc_cn(y; dpc_start = nothing, dpc_slope_start::Real = 0.7, iterations::Int = 2, subset::Int = 2000)
    Y = expression(y)
    size(Y, 1) < 3 && throw(ArgumentError("Too few rows of data to reliably estimate DPC"))
    size(Y, 2) < 2 && throw(ArgumentError("Too few samples"))
    Y = systematic_sample(Y, subset)
    npeptides, nsamples = size(Y)
    b0, b1 = dpc_start !== nothing ? dpc_parameters(dpc_start) :
             (estimate_dpc_intercept(Y; dpc_slope = dpc_slope_start), Float64(dpc_slope_start))

    complete = impute_by_exp_tilt(Y; dpc_slope = b1)
    mu = row_means(complete)
    sigma = [sqrt(observed_variance(view(complete, i, :), mu[i])) for i in 1:npeptides]
    log_sigma = log.(sigma .+ 0.001)
    prior = (mu_mean = r_mean(mu), mu_sd = standard_deviation(mu), log_sigma_mean = r_mean(log_sigma),
             log_sigma_sd = standard_deviation(log_sigma))
    observed = [filter(!isnan, Y[i, :]) for i in 1:npeptides]
    for _ in 1:iterations
        for i in 1:npeptides
            mu[i], sigma[i] = peptide_mu_sigma(observed[i], nsamples, (b0, b1), mu[i], sigma[i], prior)
        end
        b0, b1 = curve_given_peptides(observed, nsamples, mu, sigma, (b0, b1))
    end
    (dpc = (beta0 = b0, beta1 = b1), mu = mu, sigma = sigma, n_detected = length.(observed), n_samples = nsamples)
end

standard_deviation(x::Vector{Float64}) = sqrt(observed_variance(x, r_mean(x)))

"At most `subset` rows of `Y`, evenly spaced in the order of missing values and row mean."
function systematic_sample(Y::Matrix{Float64}, subset::Int)
    n = size(Y, 1)
    n > subset || return Y
    n_missing = vec(sum(isnan, Y; dims = 2))
    average = row_means(Y)
    o = sortperm(collect(zip(n_missing, [isnan(a) ? Inf : a for a in average])))
    Y[o[round.(Int, ((1:subset) .- 0.5) .* n ./ subset)], :]
end

"""
Mean and standard deviation of one peptide at the maximum of their posterior, given the detection curve: normal
complete values, REML for the observed ones, normal priors for the mean and the log standard deviation.
"""
function peptide_mu_sigma(observed::Vector{Float64}, nsamples::Int, curve::NTuple{2,Float64}, mu_start::Float64,
                          sigma_start::Float64, prior)
    b0, b1 = curve
    nodes, weights = normal_nodes()
    nobs = length(observed)
    nmis = nsamples - nobs
    function minus_log_posterior(par)
        mu, log_sigma = par
        sigma = exp(log_sigma)
        Q = ((mu - prior.mu_mean) / prior.mu_sd)^2 + ((log_sigma - prior.log_sigma_mean) / prior.log_sigma_sd)^2
        if nobs > 0
            Q += 2 * (nobs - 1) * log_sigma + sum(v -> (v - mu)^2, observed) / sigma^2
        end
        nmis > 0 && (Q -= 2 * nmis * log(missing_probability(b0, b1, mu, sigma, nodes, weights)))
        Q
    end
    function gradient!(G, par)
        mu, log_sigma = par
        sigma = exp(log_sigma)
        by_mu = 2 * (mu - prior.mu_mean) / prior.mu_sd^2
        by_log_sigma = 2 * (log_sigma - prior.log_sigma_mean) / prior.log_sigma_sd^2
        if nobs > 0
            by_mu -= 2 * sum(v -> v - mu, observed) / sigma^2
            by_log_sigma += 2 * (nobs - 1) - 2 * sum(v -> (v - mu)^2, observed) / sigma^2
        end
        if nmis > 0
            m = missing_integrals(b0, b1, mu, sigma, nodes, weights)
            by_mu += 2 * nmis * b1 * m.D / m.G
            by_log_sigma += 2 * nmis * sigma * b1 * m.Dz / m.G
        end
        G[1] = by_mu
        G[2] = by_log_sigma
    end
    out = vmmin(minus_log_posterior, gradient!, [mu_start, log(sigma_start)])
    out.par[1], exp(out.par[2])
end

"The detection curve of maximum likelihood given the mean and standard deviation of each peptide."
function curve_given_peptides(observed::Vector{Vector{Float64}}, nsamples::Int, mu::Vector{Float64},
                              sigma::Vector{Float64}, start::NTuple{2,Float64})
    nodes, weights = normal_nodes()
    # the slope is optimised as 10 log(slope)
    function minus_log_likelihood(par)
        b0 = par[1]
        b1 = exp(par[2] / 10)
        Q = 0.0
        for i in eachindex(observed)
            for v in observed[i]
                Q -= log1pexp(-(b0 + b1 * v))
            end
            nmis = nsamples - length(observed[i])
            nmis > 0 && (Q += nmis * log(missing_probability(b0, b1, mu[i], sigma[i], nodes, weights)))
        end
        -2 * Q
    end
    function gradient!(G, par)
        b0 = par[1]
        b1 = exp(par[2] / 10)
        by_b0 = by_b1 = 0.0
        for i in eachindex(observed)
            for v in observed[i]
                miss = plogis(-(b0 + b1 * v))
                by_b0 += miss
                by_b1 += v * miss
            end
            nmis = nsamples - length(observed[i])
            if nmis > 0
                m = missing_integrals(b0, b1, mu[i], sigma[i], nodes, weights)
                by_b0 -= nmis * m.D / m.G
                by_b1 -= nmis * (mu[i] * m.D + sigma[i] * m.Dz) / m.G
            end
        end
        G[1] = -2 * by_b0
        G[2] = -2 * by_b1 * b1 / 10
    end
    out = vmmin(minus_log_likelihood, gradient!, [start[1], log(start[2]) * 10])
    out.par[1], exp(out.par[2] / 10)
end

"""
    dpc_on(y; dpc_start = nothing, dpc_slope_start = 0.7, robust = true)

Detection probability curve by maximum likelihood when the observed log-intensities of each peptide are normal: the
number of samples a peptide is detected in is zero-truncated binomial. With `robust` peptides that fit the curve badly
count less, by the FDR of their detection count. Result: `dpc`, `dpc_start`, `n_detected`, `n_samples`, the priors
`mu_prior`, `n_prior`, `df_prior`, `s2_prior`, `mu_obs`, `mu_mis`, `s2_obs`, `neg_loglik`, `outlier_fdr`.
"""
function dpc_on(y; dpc_start = nothing, dpc_slope_start::Real = 0.7, robust::Bool = true)
    Y = remove_na_rows(expression(y))
    nsamples = size(Y, 2)
    size(Y, 1) < 3 && throw(ArgumentError("too few observed rows to estimate the dpc"))
    n_detected = nsamples .- vec(sum(isnan, Y; dims = 2))
    h = observed_hyperparam(Y)
    center = r_mean(h.mu_obs)
    centered = h.mu_obs .- center
    # intercept at the mean of mu_obs, slope
    linear_predictor(par) = par[1] .+ par[2] .* centered .- 0.5 * par[2]^2 .* h.s2_obs
    log_density(par) = dztbinom(n_detected, nsamples, linear_predictor(par); log = true, logit_p = true)

    start = if dpc_start === nothing
        detected = n_detected .+ 0.5
        undetected = nsamples .- n_detected .+ 0.5
        X = hcat(ones(length(detected)), h.mu_obs .- dpc_slope_start .* h.s2_obs)
        Tuple(ls_fit(X, log.(detected ./ undetected), 1 ./ (1 ./ detected .+ 1 ./ undetected)).coefficients)
    else
        dpc_parameters(dpc_start)
    end
    par = [start[1] + start[2] * center, start[2]]
    likelihood(p) = -r_sum(log_density(p))
    out = vmmin(likelihood, numeric_gradient(likelihood), par)
    fdr = nothing
    if robust
        tails = pztbinom_both_tails(n_detected, nsamples, linear_predictor(out.par))
        weight = p_adjust(2 .* min.(tails.left_p_value, tails.right_p_value))
        weighted(p) = -r_sum(weight .* log_density(p))
        # R starts the robust fit from the first starting values again
        out = vmmin(weighted, numeric_gradient(weighted), par)
        fdr = weight
    end
    b1 = out.par[2]
    (dpc = (beta0 = out.par[1] - b1 * center, beta1 = b1), dpc_start = (beta0 = start[1], beta1 = start[2]),
     n_detected = n_detected, n_samples = nsamples, mu_prior = h.mu_prior, n_prior = h.n_prior,
     df_prior = h.df_prior, s2_prior = h.s2_prior, mu_obs = h.mu_obs, mu_mis = h.mu_obs .- b1 .* h.s2_obs,
     s2_obs = h.s2_obs, neg_loglik = out.value, outlier_fdr = fdr)
end

"Empirical-Bayes means and variances of the observed values of each row, with their priors (limpa's `.dpcHyperparam`)."
function observed_hyperparam(Y::Matrix{Float64})
    n = [count(!isnan, view(Y, i, :)) for i in axes(Y, 1)]
    mu = row_means(Y)
    s2 = [observed_variance(view(Y, i, :), mu[i]) for i in axes(Y, 1)]
    sq = squeeze_var(s2, n .- 1)
    mu0 = r_mean(mu)
    moderated_t = (mu .- mu0) ./ sqrt.(sq.var_post ./ n)
    # the prior mean cannot be more reliable than all observations together
    n0 = min(prior_sample_size(moderated_t, sq.df_prior .+ n .- 1, n), sum(n))
    s2_obs = if isinf(sq.df_prior)
        sq.var_post
    else
        # a single value has no variance of its own and keeps that of the prior
        [n[i] < 2 ? sq.var_prior :
         (n[i] * n0 * (mu[i] - mu0)^2 / (n[i] + n0) + (n[i] - 1) * s2[i] + sq.df_prior * sq.var_prior) /
         (n[i] + sq.df_prior) for i in eachindex(n)]
    end
    (mu_prior = mu0, n_prior = n0, df_prior = sq.df_prior, s2_prior = sq.var_prior,
     mu_obs = (n .* mu .+ n0 * mu0) ./ (n .+ n0), s2_obs = s2_obs)
end

"Prior sample size n0 from moderated t-statistics that are sqrt((n + n0) / n0) times a t-distributed variable."
function prior_sample_size(t::Vector{Float64}, df::Vector{Float64}, n::Vector{Int})
    expected = r_mean(logmdigamma.(df ./ 2)) - logmdigamma(0.5)
    target = 2 * r_mean(log.(abs.(t))) - expected
    target <= 0 && return Inf
    v0 = 0.0
    for iter in 1:20
        step = (target - r_mean(log.(1 .+ n .* v0))) / r_mean(n ./ (1 .+ n .* v0))
        v0 += step
        step < 1e-5 && break
        iter == 20 && @warn "Iteration limit reached"
    end
    1 / v0
end

"""
    dpc_legacy(y; maxit = 100, eps = 1e-4, b1_upper = 1)

limpa's first estimate of the detection probability curve (`dpcLegacy`; observed values normal): alternates between
the mean of the missing values and the curve, with intercept ≤ 0 and slope between 0 and `b1_upper`. Result as
`dpc_on`, with the `history` of the iterations.
"""
function dpc_legacy(y; maxit::Int = 100, eps::Real = 1e-4, b1_upper::Real = 1)
    Y = remove_na_rows(expression(y))
    size(Y, 1) < 3 && throw(ArgumentError("too few observed rows for reliable DPC estimation"))
    nsamples = size(Y, 2)
    n_detected = nsamples .- vec(sum(isnan, Y; dims = 2))
    h = observed_hyperparam(Y)
    upper = Float64(b1_upper)
    start = bounded_zt_logit(n_detected, nsamples, h.mu_obs, upper)
    beta = start.beta
    mu_mis = h.mu_obs .- beta[2] .* h.s2_obs
    midpoint(mu_mis)::Vector{Float64} = 0.5 .* (h.mu_obs .+ mu_mis)
    value = zt_logit_loss(n_detected, nsamples, midpoint(mu_mis), beta)
    history = [(beta0 = beta[1], beta1 = beta[2], neg_loglik = value)]
    for _ in 1:maxit
        new = bounded_zt_logit(n_detected, nsamples, midpoint(mu_mis), upper).beta
        mu_mis = h.mu_obs .- new[2] .* h.s2_obs
        new_value = zt_logit_loss(n_detected, nsamples, midpoint(mu_mis), new)
        value - new_value < eps && break
        push!(history, (beta0 = new[1], beta1 = new[2], neg_loglik = new_value))
        beta, value = new, new_value
    end
    (dpc = (beta0 = beta[1], beta1 = beta[2]), history = history,
     dpc_start = (beta0 = start.beta[1], beta1 = start.beta[2]), n_detected = n_detected, n_samples = nsamples,
     mu_prior = h.mu_prior, n_prior = h.n_prior, df_prior = h.df_prior, s2_prior = h.s2_prior, mu_obs = h.mu_obs,
     s2_obs = h.s2_obs, mu_mis = mu_mis)
end

"Minus the log-likelihood of zero-truncated binomial counts with success probability plogis(b0 + b1 x)."
zt_logit_loss(counts, size, x, beta) =
    -r_sum(dztbinom(counts, size, beta[1] .+ beta[2] .* x; log = true, logit_p = true))

"""
Zero-truncated logistic regression on `x` with intercept ≤ 0 and slope in [0, `upper`]. The loss is convex, so the
minimum lies inside the bounds or on the best of their edges; R finds it with L-BFGS-B.
"""
function bounded_zt_logit(counts::Vector{Int}, size::Int, x::Vector{Float64}, upper::Float64)
    # minimum over the free parameters, the others fixed at `at`
    function minimum_of(free::Vector{Int}, at::Vector{Float64})
        beta = copy(at)
        for _ in 1:100
            g = zeros(2)
            H = zeros(2, 2)
            for (k, v) in zip(counts, x)
                p = plogis(beta[1] + beta[2] * v)
                none = exp(size * log1p(-p))
                mean = size * p / (1 - none)
                variance = mean * (1 - p + size * p) - mean^2
                g .+= (mean - k) .* (1.0, v)
                H .+= variance .* [1.0 v; v v^2]
            end
            step = H[free, free] \ g[free]
            before = zt_logit_loss(counts, size, x, beta)
            scale = 1.0
            trial = copy(beta)
            while true
                trial[free] = beta[free] .- scale .* step
                (zt_logit_loss(counts, size, x, trial) <= before || scale < 1e-10) && break
                scale /= 2
            end
            beta = trial
            maximum(abs, scale .* step) < 1e-10 && break
        end
        beta
    end
    inside(b) = b[1] <= 0 && 0 <= b[2] <= upper
    best = minimum_of([1, 2], [-1.0, upper / 2])
    if !inside(best)
        edges = [minimum_of([1], [-1.0, 0.0]), minimum_of([1], [-1.0, upper]), minimum_of([2], [0.0, upper / 2]),
                 [0.0, 0.0], [0.0, upper]]
        candidates = filter(inside, edges)
        best = candidates[argmin([zt_logit_loss(counts, size, x, b) for b in candidates])]
    end
    (beta = best, loss = zt_logit_loss(counts, size, x, best))
end

"""
    observed_moments_cn(; mean_comp = 6, sd_comp = 1, dpc = (-4, 0.7)) -> (mean_obs, sd_obs, prob_obs)

Mean and standard deviation of the observed values, and the probability to observe one, when complete values are
normal. Vectors of means and standard deviations are recycled to one length.
"""
function observed_moments_cn(; mean_comp = 6, sd_comp = 1, dpc = (-4, 0.7))
    b0, b1 = dpc_parameters(dpc)
    nodes, weights = normal_nodes()
    moments = map(recycled(mean_comp, sd_comp)) do (mu, sigma)
        x = mu .+ sigma .* nodes
        w = plogis.(b0 .+ b1 .* x) .* weights
        prob = r_sum(w)
        mean_obs = r_sum(w .* x) / prob
        (mean_obs, sqrt(r_sum(w .* (x .- mean_obs) .^ 2) / prob), prob)
    end
    (mean_obs = first.(moments), sd_obs = getindex.(moments, 2), prob_obs = last.(moments))
end

"""
    complete_moments_on(; mean_obs = 6, sd_obs = 1, dpc = (-4, 0.7)) -> (mean_comp, sd_comp, prob_obs)

Mean and standard deviation of the complete values, and the probability to observe one, when observed values are
normal.
"""
function complete_moments_on(; mean_obs = 6, sd_obs = 1, dpc = (-4, 0.7))
    b0, b1 = dpc_parameters(dpc)
    moments = map(recycled(mean_obs, sd_obs)) do (mu, sigma)
        mu_mis = mu - b1 * sigma^2
        prob = plogis(b0 + b1 * mu - 0.5 * (b1 * sigma)^2)
        mean_comp = mu - (1 - prob) * b1 * sigma^2
        (mean_comp, sqrt(sigma^2 + prob * (mu - mean_comp)^2 + (1 - prob) * (mu_mis - mean_comp)^2), prob)
    end
    (mean_comp = first.(moments), sd_comp = getindex.(moments, 2), prob_obs = last.(moments))
end

"Pairs of the values of `a` and `b`, the shorter one repeated to length `n`."
recycled(a, b; n = max(length(a), length(b))) =
    [(Float64(a[mod1(i, length(a))]), Float64(b[mod1(i, length(b))])) for i in 1:n]
