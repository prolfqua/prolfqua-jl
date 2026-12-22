# Empirical-Bayes variance moderation, ported from limma 3.68.5 (squeezeVar, fitFDist, fitFDistUnequalDF1) and
# statmod (logmdigamma). Missing values are NaN. Only the paths prolfqua uses: no covariate, robust = FALSE.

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

"""
    brent_fmin(f, ax, bx; tol = eps()^0.25)

Minimum of `f` on `[ax, bx]`, R's `optimize()` (Brent_fmin in R's optimize.c): same steps, so the same result.
"""
function brent_fmin(f, ax::Float64, bx::Float64; tol::Float64 = eps()^0.25)
    c = (3 - sqrt(5)) * 0.5
    epsilon = sqrt(eps())
    a, b = ax, bx
    v = a + c * (b - a)
    w = x = v
    d = e = 0.0
    fx = f(x)
    fv = fw = fx
    tol3 = tol / 3
    while true
        xm = (a + b) * 0.5
        tol1 = epsilon * abs(x) + tol3
        t2 = tol1 * 2
        abs(x - xm) <= t2 - (b - a) * 0.5 && break
        p = q = r = 0.0
        if abs(e) > tol1
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = (q - r) * 2
            if q > 0
                p = -p
            else
                q = -q
            end
            r = e
            e = d
        end
        if abs(p) >= abs(q * 0.5 * r) || p <= q * (a - x) || p >= q * (b - x)
            e = x < xm ? b - x : a - x
            d = c * e
        else
            d = p / q
            u = x + d
            if u - a < t2 || b - u < t2
                d = x >= xm ? -tol1 : tol1
            end
        end
        u = abs(d) >= tol1 ? x + d : (d > 0 ? x + tol1 : x - tol1)
        fu = f(u)
        if fu <= fx
            if u < x
                b = x
            else
                a = x
            end
            v, w, x = w, x, u
            fv, fw, fx = fw, fx, fu
        else
            if u < x
                a = u
            else
                b = u
            end
            if fu <= fw || w == x
                v, fv = w, fw
                w, fw = u, fu
            elseif fu <= fv || v == x || v == w
                v, fv = u, fu
            end
        end
    end
    x
end

"limma's `fitFDist(x, df1)` without covariate: moment estimate of the scaled F prior (equal df1)."
function fit_fdist(x::Vector{Float64}, df1::Vector{Float64})
    n = length(x)
    n == 0 && return (scale = NaN, df2 = NaN)
    n == 1 && return (scale = x[1], df2 = 0.0)
    ok = isfinite.(df1) .& (df1 .> 1e-15) .& isfinite.(x) .& (x .> -1e-15)
    nok = count(ok)
    nok == 1 && return (scale = x[ok][1], df2 = 0.0)
    x = max.(x[ok], 0.0)
    df1 = df1[ok]
    m = median(x)
    if m == 0
        @warn "More than half of residual variances are exactly zero: eBayes unreliable"
        m = 1.0
    elseif any(==(0), x)
        @warn "Zero sample variances detected, have been offset away from zero"
    end
    x = max.(x, 1e-5 * m)
    e = log.(x) .+ logmdigamma.(df1 ./ 2)
    emean = mean(e)
    evar = sum((e .- emean) .^ 2) / (nok - 1)
    evar -= mean(trigamma.(df1 ./ 2))
    if evar > 0
        df2 = 2 * trigamma_inverse(evar)
        s20 = exp(emean - logmdigamma(df2 / 2))
    else
        df2 = Inf
        s20 = mean(x)
    end
    (scale = s20, df2 = df2)
end

"limma's `fitFDistUnequalDF1(x, df1)` without covariate, robust = FALSE: maximum likelihood for unequal df1."
function fit_fdist_unequal_df1(x::Vector{Float64}, df1::Vector{Float64})
    n = length(x)
    any(isnan, df1) && throw(ArgumentError("NA df1 values"))
    x = copy(x)
    df1 = copy(df1)
    prior_weights = nothing
    if any(isnan, x)
        prior_weights = Float64.(.!isnan.(x))
        x[isnan.(x)] .= 0
    end
    if minimum(df1) < 0.01
        small = df1 .< 0.01
        prior_weights === nothing ? (prior_weights = Float64.(.!small)) : (prior_weights[small] .= 0)
        df1[small] .= 1
    end
    informative = x .> 0
    prior_weights === nothing || (informative[prior_weights .== 0] .= false)
    n_informative = count(informative)
    n_informative < 2 && return (scale = NaN, df2 = NaN)
    n_informative == 2 && (prior_weights = nothing)
    m = median(x[informative])
    xpos = max.(x, 1e-12 * m)
    d1 = df1 ./ 2
    e = log.(xpos) .+ logmdigamma.(d1)
    w = 1 ./ trigamma.(d1)
    prior_weights === nothing || (w = w .* prior_weights)
    emean = sum(w .* e) / sum(w)
    d1x = d1 .* xpos
    pw = prior_weights === nothing ? ones(n) : prior_weights
    function minus_twice_loglik(par)
        half_df2 = par / (1 - par)
        d2s20 = half_df2 * exp(emean - logmdigamma(half_df2))
        -2 * sum(pw .* (-(d1 .+ half_df2) .* log1p.(d1x ./ d2s20) .- d1 .* log(d2s20) .+ loggamma.(d1 .+ half_df2) .-
                        loggamma(half_df2)))
    end
    par = brent_fmin(minus_twice_loglik, 0.5, 0.9998)
    d2 = par / (1 - par)
    (scale = exp(emean - logmdigamma(d2)), df2 = 2 * d2)
end

"""
    squeeze_var(var, df)

limma's `squeezeVar(var, df)` (robust = FALSE, no covariate): posterior variances shrunk towards a scaled-F prior.
With equal positive df the prior is fitted by moments (`fitFDist`), otherwise by maximum likelihood
(`fitFDistUnequalDF1`), as limma ≥ 3.62 does. Returns `(var_post, var_prior, df_prior)`.
"""
function squeeze_var(var::AbstractVector{<:Real}, df::AbstractVector{<:Real})
    var = Float64.(var)
    df = Float64.(df)
    n = length(var)
    n == 0 && throw(ArgumentError("var is empty"))
    n < 3 && return (var_post = var, var_prior = var, df_prior = 0.0)
    length(df) > 1 && (var[df .== 0] .= 0)
    dfp = df[df .> 0]
    legacy = minimum(dfp) == maximum(dfp)
    fit = legacy ? fit_fdist(var, df) : fit_fdist_unequal_df1(var, df)
    isnan(fit.df2) && throw(ArgumentError("Could not estimate prior df"))
    var_post = isfinite(fit.df2) ? (df .* var .+ fit.df2 .* fit.scale) ./ (df .+ fit.df2) : fill(fit.scale, n)
    (var_post = var_post, var_prior = fit.scale, df_prior = fit.df2)
end
