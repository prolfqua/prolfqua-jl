# Empirical-Bayes variance moderation: limma's squeezeVar, fitFDist, fitFDistRobustly and fitFDistUnequalDF1, and
# statmod's logmdigamma. Missing values are NaN.

"statmod's `logmdigamma(x)`: log(x) - digamma(x) without cancellation for large x."
function logmdigamma(x::Float64)
    (isnan(x) || x <= 0) && return NaN
    if x < 5
        return log(x / (x + 5)) + logmdigamma(x + 5) + 1 / x + 1 / (x + 1) + 1 / (x + 2) + 1 / (x + 3) + 1 / (x + 4)
    end
    z = 1 / x^2
    tail = z * (-1 / 12 + z * (1 / 120 + z * (-1 / 252 + z * (1 / 240 + z * (-1 / 132 +
           z * (691 / 32760 + z * (-1 / 12 + 3617 * z / 8160)))))))
    1 / (2 * x) - tail
end

"limma's `trigammaInverse(x)`: y with trigamma(y) = x, by Newton's method."
function trigamma_inverse(x::Float64)
    isnan(x) && return NaN
    x < 0 && return NaN
    x > 1e7 && return 1 / sqrt(x)
    x < 1e-6 && return 1 / x
    y = 0.5 + 1 / x
    for iter in 1:51
        tri = trigamma(y)
        dif = tri * (1 - tri / x) / polygamma(2, y)
        y += dif
        -dif / y < 1e-8 && break
        iter > 50 && (@warn "trigamma_inverse: iteration limit exceeded"; break)
    end
    y
end

as_df_vector(df1, n::Int) = df1 isa Real ? fill(Float64(df1), n) : Float64.(collect(df1))

"""
    fit_fdist(x, df1; covariate = nothing) -> (scale, df2)

limma's `fitFDist`: moment estimates of a scaled F-distribution for `x` with first degrees of freedom `df1`. With a
covariate the scale follows a natural spline trend in it (a vector of the length of `x`).
"""
function fit_fdist(x::AbstractVector{<:Real}, df1; covariate = nothing)
    x = Float64.(x)
    n = length(x)
    n == 0 && return (scale = NaN, df2 = NaN)
    n == 1 && return (scale = x[1], df2 = 0.0)
    if df1 isa Real
        (isfinite(df1) && df1 > 1e-15) || return (scale = NaN, df2 = NaN)
        ok = trues(n)
    else
        length(df1) == n || throw(ArgumentError("x and df1 have different lengths"))
        ok = isfinite.(df1) .& (df1 .> 1e-15)
    end
    if covariate !== nothing
        covariate = Float64.(covariate)
        length(covariate) == n || throw(ArgumentError("x and covariate must be of same length"))
        any(isnan, covariate) && throw(ArgumentError("NA covariate values not allowed"))
        isfin = isfinite.(covariate)
        if !all(isfin)
            if any(isfin)
                lo, hi = extrema(covariate[isfin])
                covariate[covariate.==-Inf] .= lo - 1
                covariate[covariate.==Inf] .= hi + 1
            else
                covariate = sign.(covariate)
            end
        end
    end
    ok = ok .& isfinite.(x) .& (x .> -1e-15)
    nok = count(ok)
    nok == 1 && return (scale = x[ok][1], df2 = 0.0)
    notallok = nok < n
    covariate_notok = Float64[]
    if notallok
        x = x[ok]
        df1 isa Real || (df1 = df1[ok])
        if covariate !== nothing
            covariate_notok = covariate[.!ok]
            covariate = covariate[ok]
        end
    end
    splinedf = 1
    if covariate !== nothing
        splinedf = min(1 + (nok >= 3) + (nok >= 6) + (nok >= 30), length(unique(covariate)))
        if splinedf < 2
            out = fit_fdist(x, df1)
            return (scale = fill(out.scale, n), df2 = out.df2)
        end
    end
    x = max.(x, 0.0)
    m = median(x)
    if m == 0
        @warn "More than half of residual variances are exactly zero: eBayes unreliable"
        m = 1.0
    elseif any(==(0), x)
        @warn "Zero sample variances detected, have been offset away from zero"
    end
    x = max.(x, 1e-5 * m)
    e = log.(x) .+ logmdigamma.(df1 ./ 2)
    if covariate === nothing
        emean = r_mean(e)
        evar = r_sum((e .- emean) .^ 2) / (nok - 1)
    else
        spline = natural_spline(covariate, splinedf)
        fit = ls_fit(spline(covariate), e)
        if notallok
            emean = zeros(n)
            emean[ok] = fit.fitted
            emean[.!ok] = spline(covariate_notok) * fit.coefficients
        else
            emean = fit.fitted
        end
        evar = r_mean(fit.effects[(fit.rank+1):end] .^ 2)
    end
    evar -= r_mean(trigamma.(df1 isa Real ? [df1 / 2] : df1 ./ 2))
    if evar > 0
        df2 = 2 * trigamma_inverse(evar)
        s20 = exp.(emean .- logmdigamma(df2 / 2))
    else
        df2 = Inf
        s20 = covariate === nothing ? r_mean(x) : exp.(emean)
    end
    (scale = s20, df2 = df2)
end

"""
    fit_fdist_robustly(x, df1; covariate = nothing, winsor_tail_p = (0.05, 0.1))

limma's `fitFDistRobustly`: the scaled F-distribution fitted to Winsorized log-values, with per-value prior df
(`df2_shrunk`) that are smaller for outliers.
"""
function fit_fdist_robustly(x::AbstractVector{<:Real}, df1; covariate = nothing, winsor_tail_p = (0.05, 0.1))
    x = Float64.(x)
    n = length(x)
    n < 2 && return (scale = NaN, df2 = NaN, df2_shrunk = NaN)
    n == 2 && return fit_fdist(x, df1; covariate)
    df1 isa Real || length(df1) == n || throw(ArgumentError("x and df1 are different lengths"))
    if covariate !== nothing
        covariate = Float64.(covariate)
        length(covariate) == n || throw(ArgumentError("x and covariate are different lengths"))
        all(isfinite, covariate) || throw(ArgumentError("covariate contains NA or infinite values"))
    end
    ok = .!isnan.(x) .& isfinite.(df1) .& (df1 .> 1e-6)
    if !all(ok)
        df2_shrunk = copy(x)
        cov_ok = covariate === nothing ? nothing : covariate[ok]
        fit = fit_fdist_robustly(x[ok], df1 isa Real ? df1 : df1[ok]; covariate = cov_ok, winsor_tail_p)
        df2_shrunk[ok] = fit.df2_shrunk
        df2_shrunk[.!ok] .= fit.df2
        if covariate === nothing
            scale = fit.scale
        else
            scale = copy(x)
            scale[ok] = fit.scale
            scale[.!ok] = exp.(approx_rule2(cov_ok, log.(fit.scale), covariate[.!ok]))
        end
        return (scale = scale, df2 = fit.df2, df2_shrunk = df2_shrunk)
    end

    m = median(x)
    m <= 0 && throw(ArgumentError("Variances are mostly <= 0"))
    x[x.<m*1e-12] .= m * 1e-12
    nonrobust = fit_fdist(x, df1; covariate)

    wtp = (Float64(first(winsor_tail_p)), Float64(last(winsor_tail_p)))
    prob = [wtp[1], 1 - wtp[2]]
    all(p -> p < 1 / n, wtp) && return (scale = nonrobust.scale, df2 = nonrobust.df2,
                                        df2_shrunk = fill(nonrobust.df2, n))

    if !(df1 isa Real) && length(df1) > 1
        df1max = maximum(df1)
        i = df1 .< (df1max - 1e-14)
        if any(i)
            prior_scale = nonrobust.scale
            s = prior_scale isa Vector{Float64} ? prior_scale[i] : prior_scale
            f = x[i] ./ s
            df2 = nonrobust.df2
            pupper = pf_upper_log.(f, df1[i], df2)
            plower = pf_lower_log.(f, df1[i], df2)
            up = pupper .< plower
            f[up] = qf_upper_log.(pupper[up], df1max, df2)
            f[.!up] = qf_lower_log.(plower[.!up], df1max, df2)
            x[i] = f .* s
            df1 = df1max
        else
            df1 = df1[1]
        end
    end
    df1 = Float64(df1 isa Real ? df1 : df1[1])

    z = log.(x)
    if covariate === nothing
        ztrend = mean_trim(z, wtp[2])
        zresid = z .- ztrend
    else
        lo = loess_fit(z, covariate; span = 0.4)
        ztrend = lo.fitted
        zresid = lo.residuals
    end
    zrq = quantile7(zresid, prob)
    zwins = min.(max.(zresid, zrq[1]), zrq[2])
    zwmean = r_mean(zwins)
    zwvar = r_mean((zwins .- zwmean) .^ 2) * n / (n - 1)

    g = gauss_quad_prob_uniform(128)
    mom = winsorized_moments(df1, Inf, wtp, g)
    funval_inf = log(zwvar / mom.var)
    if funval_inf <= 0
        ztrendcorrected = ztrend .+ zwmean .- mom.mean
        Fstat = exp.(z .- ztrendcorrected)
        tail_p = pchisq_upper.(Fstat .* df1, df1)
        r = rank_average(Fstat)
        prob_not_outlier = min.(tail_p ./ ((n .- r .+ 0.5) ./ n), 1.0)
        df2_shrunk = fill(Inf, n)
        outlier = prob_not_outlier .< 1
        if any(outlier)
            df2_shrunk[outlier] = prob_not_outlier[outlier] .* (n * df1)
            o = r_order(tail_p)
            df2_shrunk[o] = accumulate(max, df2_shrunk[o])
        end
        return (scale = exp.(ztrendcorrected), df2 = Inf, tail_p_value = tail_p, df2_shrunk = df2_shrunk)
    end

    fun = let df1 = df1, zwvar = zwvar, wtp = wtp, g = g
        v -> log(zwvar / winsorized_moments(df1, link_inv(v), wtp, g).var)
    end
    isinf(nonrobust.df2) && return (scale = nonrobust.scale, df2 = nonrobust.df2,
                                    df2_shrunk = fill(nonrobust.df2, n))
    rbx = link_fun(nonrobust.df2)
    funval_low = fun(rbx)
    df2 = funval_low >= 0 ? nonrobust.df2 :
          link_inv(zeroin(fun, rbx, 1.0, funval_low, funval_inf; tol = 1e-8, maxiter = 1000))

    mom = winsorized_moments(df1, df2, wtp, g)
    ztrendcorrected = ztrend .+ zwmean .- mom.mean
    s20 = exp.(ztrendcorrected)
    Fstat = exp.(z .- ztrendcorrected)
    log_tail_p = pf_upper_log.(Fstat, df1, df2)
    tail_p = exp.(log_tail_p)
    r = rank_average(Fstat)
    log_prob_not_outlier = min.(log_tail_p .- (log.(n .- r .+ 0.5) .- log(n)), 0.0)
    prob_not_outlier = exp.(log_prob_not_outlier)
    prob_outlier = -expm1.(log_prob_not_outlier)
    if any(<(0), log_prob_not_outlier)
        min_log_tail_p = minimum(log_tail_p)
        if min_log_tail_p == -Inf
            df2_outlier = 0.0
            df2_shrunk = prob_not_outlier .* df2
        else
            df2_outlier = log(0.5) / min_log_tail_p * df2
            new_log_tail_p = pf_upper_log(maximum(Fstat), df1, df2_outlier)
            df2_outlier = log(0.5) / new_log_tail_p * df2_outlier
            df2_shrunk = prob_not_outlier .* df2 .+ prob_outlier .* df2_outlier
        end
        df2_shrunk = monotone_in(df2_shrunk, r_order(log_tail_p))
    else
        df2_outlier = df2
        df2_shrunk = fill(df2, n)
    end
    (scale = s20, df2 = df2, tail_p_value = tail_p, prob_outlier = prob_outlier, df2_outlier = df2_outlier,
     df2_shrunk = df2_shrunk)
end

link_fun(v) = v / (1 + v)
link_inv(v) = v / (1 - v)

"Mean and variance of the log of an F(df1, df2) variable Winsorized at `wtp`, by Gaussian quadrature."
function winsorized_moments(df1::Float64, df2::Float64, wtp::NTuple{2,Float64}, g)
    fq = [qf_lower(wtp[1], df1, df2), qf_lower(1 - wtp[2], df1, df2)]
    zq = log.(fq)
    q = link_fun.(fq)
    q21 = q[2] - q[1]
    nodes = q[1] .+ q21 .* g.nodes
    fnodes = link_inv.(nodes)
    znodes = log.(fnodes)
    density = df_density.(fnodes, df1, df2) ./ (1 .- nodes) .^ 2
    tail = [wtp...]
    mom_mean = q21 * r_sum(g.weights .* density .* znodes) + r_sum(zq .* tail)
    mom_var = q21 * r_sum(g.weights .* density .* (znodes .- mom_mean) .^ 2) + r_sum((zq .- mom_mean) .^ 2 .* tail)
    (mean = mom_mean, var = mom_var)
end

"df2_shrunk made non-decreasing along `o` (limma: running means up to their minimum, then cummax)."
function monotone_in(df2_shrunk::Vector{Float64}, o::Vector{Int})
    n = length(o)
    ordered = df2_shrunk[o]
    m = cumsum(ordered) ./ (1:n)
    imin = argmin(m)
    ordered[1:imin] .= m[imin]
    out = copy(df2_shrunk)
    out[o] = accumulate(max, ordered)
    out
end

"""
    fit_fdist_unequal_df1(x, df1; covariate = nothing, span = nothing, robust = false, prior_weights = nothing)

limma's `fitFDistUnequalDF1`: maximum likelihood fit of a scaled F-distribution when the first degrees of freedom
differ between values; with a covariate the scale follows a lowess trend, with `robust` outliers get smaller prior df.
"""
function fit_fdist_unequal_df1(x::AbstractVector{<:Real}, df1; covariate = nothing, span = nothing,
                               robust::Bool = false, prior_weights = nothing)
    x = Float64.(x)
    n = length(x)
    df1 = as_df_vector(df1, n)
    length(df1) == n || throw(ArgumentError("x and df1 are different lengths"))
    any(isnan, df1) && throw(ArgumentError("NA df1 values"))
    if covariate !== nothing
        covariate = Float64.(covariate)
        length(covariate) == n || throw(ArgumentError("x and covariate are different lengths"))
        any(isnan, covariate) && throw(ArgumentError("prior.weights contain NA values"))
    end
    pw = nothing
    if prior_weights !== nothing
        pw = Float64.(collect(prior_weights))
        length(pw) == n || throw(ArgumentError("x and covariate are different lengths"))
        any(isnan, pw) && throw(ArgumentError("prior.weights contain NA values"))
        minimum(pw) < 0 && throw(ArgumentError("prior.weights are negative"))
    end
    if any(isnan, x)
        i = isnan.(x)
        pw === nothing ? (pw = Float64.(.!i)) : (pw[i] .= 0)
        x[i] .= 0
    end
    if minimum(df1) < 0.01
        i = df1 .< 0.01
        pw === nothing ? (pw = Float64.(.!i)) : (pw[i] .= 0)
        df1[i] .= 1
    end
    informative = x .> 0
    pw === nothing || (informative[pw.==0] .= false)
    n_informative = count(informative)
    n_informative < 2 && return (scale = NaN, df2 = NaN)
    if n_informative == 2
        covariate = nothing
        robust = false
        pw = nothing
    end

    xpos = max.(x, 1e-12 * median(x[informative]))
    d1 = df1 ./ 2
    e = log.(xpos) .+ logmdigamma.(d1)
    w = 1 ./ trigamma.(d1)
    pw === nothing || (w = w .* pw)
    if covariate === nothing
        emean = r_sum(w .* e) / r_sum(w)
    else
        span === nothing && (span = choose_lowess_span(n; small_n = 500))
        emean = loess_fit(e, covariate; weights = w ./ quantile7(w, [0.75])[1], min_weight = 1e-8,
                          max_weight = 1e2, span = span, iterations = 1).fitted
    end

    objective = let d1 = d1, d1x = d1 .* xpos, emean = emean, pw = pw
        par -> minus_twice_loglik(par, d1, d1x, emean, pw)
    end
    par = brent_fmin(objective, 0.5, 0.9998)
    d2 = par / (1 - par)
    s20 = exp.(emean .- logmdigamma(d2))
    robust || return (scale = s20, df2 = 2 * d2)

    df2 = 2 * d2
    fstat = x ./ s20
    right_p = pf_upper.(fstat, df1, df2)
    left_p = 1 .- right_p
    if minimum(left_p) < 0.001
        i = left_p .< 0.001
        left_p[i] = pf_lower.(fstat[i], df1[i], df2)
    end
    fdr = p_adjust(2 .* min.(left_p, right_p); method = "BH")
    fdr[fdr.>0.3] .= 1
    minimum(fdr) == 1 && return (scale = s20, df2 = df2)

    outpw = fit_fdist_unequal_df1(x, df1; covariate, robust = false, prior_weights = fdr)
    s20 = outpw.scale
    df2 = outpw.df2
    r = rank_average(fstat)
    prob_not_outlier = min.(right_p ./ ((n .- r .+ 0.5) ./ n), 1.0)
    minimum(prob_not_outlier) == 1 && return outpw
    i = argmin(right_p)
    if right_p[i] == 0
        df2_outlier = 0.0
        df2_shrunk = prob_not_outlier .* df2
    else
        df2_outlier = log(0.5) / log(right_p[i]) * df2
        new_log_right_p = pf_upper_log(fstat[i], df1[i], df2_outlier)
        df2_outlier = log(0.5) / new_log_right_p * df2_outlier
        df2_shrunk = prob_not_outlier .* df2 .+ (1 .- prob_not_outlier) .* df2_outlier
    end
    (scale = s20, df2 = df2, df2_outlier = df2_outlier, df2_shrunk = monotone_in(df2_shrunk, r_order(right_p)))
end

"-2 log-likelihood of the scaled F-distribution with df2 = 2 par / (1 - par) (fitFDistUnequalDF1)."
function minus_twice_loglik(par::Float64, d1::Vector{Float64}, d1x::Vector{Float64}, emean, pw)
    half_df2 = par / (1 - par)
    d2s20 = half_df2 .* exp.(emean .- logmdigamma(half_df2))
    terms = -(d1 .+ half_df2) .* log1p.(d1x ./ d2s20) .- d1 .* log.(d2s20) .+ loggamma.(d1 .+ half_df2) .-
            loggamma(half_df2)
    -2 * r_sum(pw === nothing ? terms : pw .* terms)
end

"""
    squeeze_var(var, df; covariate = nothing, span = nothing, robust = false, winsor_tail_p = (0.05, 0.1),
                legacy = nothing) -> (df_prior, var_prior, var_post)

limma's `squeezeVar`: posterior variances shrunk towards a scaled-F prior. With equal positive df (`legacy`) the
prior is fitted by moments (`fit_fdist`, `fit_fdist_robustly`), otherwise by maximum likelihood
(`fit_fdist_unequal_df1`). `var_prior` is a vector with a covariate, `df_prior` a vector with `robust`.
"""
function squeeze_var(var::AbstractVector{<:Real}, df; covariate = nothing, span = nothing, robust::Bool = false,
                     winsor_tail_p = (0.05, 0.1), legacy::Union{Nothing,Bool} = nothing)
    var = Float64.(var)
    n = length(var)
    n == 0 && throw(ArgumentError("var is empty"))
    n < 3 && return (df_prior = 0.0, var_prior = var, var_post = var)
    df = df isa Real ? Float64(df) : Float64.(collect(df))
    df isa Real || length(df) <= 1 || (var[df.==0] .= 0)
    span === nothing || (legacy = false)
    if legacy === nothing
        dfp = filter(>(0), df isa Real ? [df] : df)
        legacy = !isempty(dfp) && minimum(dfp) == maximum(dfp)
    end
    if legacy
        if robust
            fit = fit_fdist_robustly(var, df; covariate, winsor_tail_p)
            df_prior = fit.df2_shrunk
        else
            fit = fit_fdist(var, df; covariate)
            df_prior = fit.df2
        end
    else
        fit = fit_fdist_unequal_df1(var, df; covariate, span, robust)
        df_prior = haskey(fit, :df2_shrunk) ? fit.df2_shrunk : fit.df2
    end
    any(isnan, df_prior) && throw(ArgumentError("Could not estimate prior df"))
    (df_prior = df_prior, var_prior = fit.scale, var_post = squeeze_var_post(var, df, fit.scale, df_prior))
end

"limma's `.squeezeVar`: posterior variances given the prior (one prior df: infinite means the prior variance)."
function squeeze_var_post(var::Vector{Float64}, df, var_prior, df_prior::Real)
    isfinite(df_prior) && return (df .* var .+ df_prior .* var_prior) ./ (df .+ df_prior)
    var_prior isa Real ? fill(Float64(var_prior), length(var)) : copy(var_prior)
end

function squeeze_var_post(var::Vector{Float64}, df, var_prior, df_prior::Vector{Float64})
    isfinite(maximum(df_prior)) && return (df .* var .+ df_prior .* var_prior) ./ (df .+ df_prior)
    var_post = var_prior isa Real ? fill(Float64(var_prior), length(var)) : copy(var_prior)
    minimum(df_prior) > 1e100 && return var_post
    i = findall(isfinite, df_prior)
    dfi = df isa Real ? df : df[i]
    var_post[i] = (dfi .* var[i] .+ df_prior[i] .* var_post[i]) ./ (dfi .+ df_prior[i])
    var_post
end
