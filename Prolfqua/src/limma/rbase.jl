# R semantics the port relies on: sums in R's order, NA (NaN) handling in ordering and ranks, type-7 quantiles,
# p-value adjustment, linear interpolation, R's optimize() and uniroot(), and the probability functions with R's
# special cases (NaN arguments, infinite degrees of freedom).

"R's `sum(x)`: added in order."
function r_sum(x)
    s = 0.0
    for v in x
        s += v
    end
    s
end

"R's `mean(x)`: the sum divided by n, then corrected by the mean residual."
function r_mean(x)
    n = length(x)
    s = r_sum(x) / n
    isfinite(s) || return s
    t = 0.0
    for v in x
        t += v - s
    end
    s + t / n
end

"R's `rowMeans(x, na.rm = TRUE)`: NaN for rows without values."
function row_means(x::AbstractMatrix{Float64})
    out = Vector{Float64}(undef, size(x, 1))
    for i in axes(x, 1)
        s = 0.0
        k = 0
        for v in view(x, i, :)
            isnan(v) && continue
            s += v
            k += 1
        end
        out[i] = s / k
    end
    out
end

"R's `order(x, decreasing = ...)`: a stable order with NaN last."
function r_order(x::AbstractVector{<:Real}; decreasing::Bool = false)
    ok = findall(!isnan, x)
    vcat(ok[sortperm(view(x, ok); rev = decreasing)], findall(isnan, x))
end

"R's `rank(x)` with ties averaged, for `x` without NaN."
function rank_average(x::AbstractVector{<:Real})
    n = length(x)
    o = sortperm(x)
    r = Vector{Float64}(undef, n)
    i = 1
    while i <= n
        j = i
        while j < n && x[o[j+1]] == x[o[i]]
            j += 1
        end
        for k in i:j
            r[o[k]] = (i + j) / 2
        end
        i = j + 1
    end
    r
end

"R's `quantile(x, probs)` (type 7) for `x` without NaN."
function quantile7(x::AbstractVector{<:Real}, probs::AbstractVector{<:Real})
    s = sort(Float64.(x))
    n = length(s)
    map(probs) do p
        index = 1 + max(n - 1, 0) * p
        lo = floor(Int, index)
        hi = ceil(Int, index)
        qs = s[lo]
        h = index - lo
        index > lo && s[hi] != qs ? (1 - h) * qs + h * s[hi] : qs
    end
end

"R's `mean(x, trim = trim)`."
function mean_trim(x::AbstractVector{<:Real}, trim::Real)
    n = length(x)
    trim >= 0.5 && return median(x)
    trim <= 0 && return r_mean(x)
    lo = floor(Int, n * trim) + 1
    r_mean(sort(x)[lo:(n+1-lo)])
end

"R's `seq.int(0, 1, length.out = n)`, value by value."
function seq_unit(n::Int)
    n == 1 && return [0.0]
    by = 1 / (n - 1)
    [i == 0 ? 0.0 : i == n - 1 ? 1.0 : i < n ÷ 2 ? i * by : 1 - (n - 1 - i) * by for i in 0:(n-1)]
end

"""
    p_adjust(p; method = "BH")

R's `p.adjust`: methods `"BH"` (or `"fdr"`), `"BY"`, `"holm"`, `"hochberg"`, `"bonferroni"` and `"none"`. NaN p-values
stay NaN and are not counted.
"""
function p_adjust(p::AbstractVector{<:Real}; method::AbstractString = "BH")
    out = fill(NaN, length(p))
    idx = findall(!isnan, p)
    n = length(idx)
    n == 0 && return out
    pv = Float64.(p[idx])
    adjusted = if method == "BH" || method == "fdr"
        o = sortperm(pv; rev = true)
        min.(1.0, accumulate(min, n ./ (n:-1:1) .* pv[o]))[invperm(o)]
    elseif method == "BY"
        o = sortperm(pv; rev = true)
        q = r_sum(1 ./ (1:n))
        min.(1.0, accumulate(min, q * n ./ (n:-1:1) .* pv[o]))[invperm(o)]
    elseif method == "holm"
        o = sortperm(pv)
        min.(1.0, accumulate(max, (n + 1 .- (1:n)) .* pv[o]))[invperm(o)]
    elseif method == "hochberg"
        o = sortperm(pv; rev = true)
        min.(1.0, accumulate(min, (n + 1 .- (n:-1:1)) .* pv[o]))[invperm(o)]
    elseif method == "bonferroni"
        min.(1.0, n .* pv)
    elseif method == "none"
        pv
    else
        throw(ArgumentError("p_adjust: unknown method \"$method\""))
    end
    out[idx] = adjusted
    out
end

# Probability functions. R returns NaN for NaN arguments and treats infinite degrees of freedom as the limit
# distribution; Distributions.jl does not, so both cases are handled here.
bad_df(df) = isnan(df) || df <= 0

"R's `pt(q, df)`."
pt_lower(q::Real, df::Real) = isnan(q) || bad_df(df) ? NaN : isinf(df) ? cdf(Normal(), q) : cdf(TDist(df), q)
"R's `pt(q, df, lower.tail = FALSE)`."
pt_upper(q::Real, df::Real) = isnan(q) || bad_df(df) ? NaN : isinf(df) ? ccdf(Normal(), q) : ccdf(TDist(df), q)
"R's `pt(q, df, lower.tail = FALSE, log.p = TRUE)`."
pt_upper_log(q::Real, df::Real) =
    isnan(q) || bad_df(df) ? NaN : isinf(df) ? logccdf(Normal(), q) : logccdf(TDist(df), q)
"R's `qt(p, df)`."
qt_lower(p::Real, df::Real) = isnan(p) || bad_df(df) ? NaN : isinf(df) ? quantile(Normal(), p) : quantile(TDist(df), p)
"R's `qt(p, df, lower.tail = FALSE)`."
qt_upper(p::Real, df::Real) =
    isnan(p) || bad_df(df) ? NaN : isinf(df) ? cquantile(Normal(), p) : cquantile(TDist(df), p)
"R's `qt(lp, df, lower.tail = FALSE, log.p = TRUE)`."
qt_upper_log(lp::Real, df::Real) =
    isnan(lp) || bad_df(df) ? NaN : isinf(df) ? invlogccdf(Normal(), lp) : invlogccdf(TDist(df), lp)

"R's `pchisq(q, df, lower.tail = FALSE)`."
pchisq_upper(q::Real, df::Real) = isnan(q) || bad_df(df) ? NaN : ccdf(Chisq(df), q)

"R's `pf(q, df1, df2, lower.tail = FALSE)`; `df2 = Inf` is the chi-squared limit."
pf_upper(q::Real, df1::Real, df2::Real) =
    isnan(q) || bad_df(df1) || bad_df(df2) ? NaN : isinf(df2) ? ccdf(Chisq(df1), q * df1) : ccdf(FDist(df1, df2), q)
"R's `pf(q, df1, df2)`."
pf_lower(q::Real, df1::Real, df2::Real) =
    isnan(q) || bad_df(df1) || bad_df(df2) ? NaN : isinf(df2) ? cdf(Chisq(df1), q * df1) : cdf(FDist(df1, df2), q)
"R's `pf(q, df1, df2, lower.tail = FALSE, log.p = TRUE)`."
pf_upper_log(q::Real, df1::Real, df2::Real) = isnan(q) || bad_df(df1) || bad_df(df2) ? NaN :
    isinf(df2) ? logccdf(Chisq(df1), q * df1) : logccdf(FDist(df1, df2), q)
"R's `pf(q, df1, df2, log.p = TRUE)`."
pf_lower_log(q::Real, df1::Real, df2::Real) = isnan(q) || bad_df(df1) || bad_df(df2) ? NaN :
    isinf(df2) ? logcdf(Chisq(df1), q * df1) : logcdf(FDist(df1, df2), q)
"R's `qf(p, df1, df2)`."
qf_lower(p::Real, df1::Real, df2::Real) =
    isinf(df2) ? quantile(Chisq(df1), p) / df1 : quantile(FDist(df1, df2), p)
"R's `qf(lp, df1, df2, log.p = TRUE)`."
qf_lower_log(lp::Real, df1::Real, df2::Real) =
    isinf(df2) ? invlogcdf(Chisq(df1), lp) / df1 : invlogcdf(FDist(df1, df2), lp)
"R's `qf(lp, df1, df2, lower.tail = FALSE, log.p = TRUE)`."
qf_upper_log(lp::Real, df1::Real, df2::Real) =
    isinf(df2) ? invlogccdf(Chisq(df1), lp) / df1 : invlogccdf(FDist(df1, df2), lp)
"R's `df(x, df1, df2)`, the F density; `df2 = Inf` is the scaled chi-squared density."
df_density(x::Real, df1::Real, df2::Real) = isinf(df2) ? pdf(Gamma(df1 / 2, 2 / df1), x) : pdf(FDist(df1, df2), x)

"""
R's `approx(x, y, xout, rule = 2, ties = mean)` (`approxfun` with `ties = list("ordered", mean)` when `ordered`): ties
in `x` collapsed to the mean of their `y`, linear interpolation inside the range, the end values outside.
"""
function approx_rule2(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, xout; ordered::Bool = false)
    o = ordered ? collect(eachindex(x)) : sortperm(x)
    xs = Float64.(x[o])
    ys = Float64.(y[o])
    ux = Float64[]
    uy = Float64[]
    i = 1
    while i <= length(xs)
        j = i
        while j < length(xs) && xs[j+1] == xs[i]
            j += 1
        end
        push!(ux, xs[i])
        push!(uy, j == i ? ys[i] : r_mean(view(ys, i:j)))
        i = j + 1
    end
    map(v -> approx1(Float64(v), ux, uy), xout)
end

"R's C `approx1` (linear method) with `rule = 2`."
function approx1(v::Float64, x::Vector{Float64}, y::Vector{Float64})
    isnan(v) && return v
    i, j = 1, length(x)
    v < x[i] && return y[i]
    v > x[j] && return y[j]
    while i < j - 1
        ij = (i + j) ÷ 2
        if v < x[ij]
            j = ij
        else
            i = ij
        end
    end
    v == x[j] && return y[j]
    v == x[i] && return y[i]
    y[i] + (y[j] - y[i]) * ((v - x[i]) / (x[j] - x[i]))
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

"""
    zeroin(f, ax, bx, fa, fb; tol, maxiter = 1000)

Root of `f` in `[ax, bx]` given `f(ax) = fa` and `f(bx) = fb`, R's `uniroot()` (R_zeroin2 in R's zeroin.c).
Non-finite values of `f` are replaced by ±floatmax(), as R does.
"""
function zeroin(f, ax::Float64, bx::Float64, fa::Float64, fb::Float64; tol::Float64, maxiter::Int = 1000)
    g(x) = (y = f(x); isfinite(y) ? y : (y == -Inf ? -floatmax(Float64) : floatmax(Float64)))
    a, b = ax, bx
    c, fc = a, fa
    fa == 0 && return a
    fb == 0 && return b
    for _ in 0:maxiter
        prev_step = b - a
        if abs(fc) < abs(fb)
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        end
        tol_act = 2 * eps() * abs(b) + tol / 2
        new_step = (c - b) / 2
        (abs(new_step) <= tol_act || fb == 0) && return b
        if abs(prev_step) >= tol_act && abs(fa) > abs(fb)
            cb = c - b
            if a == c
                t1 = fb / fa
                p = cb * t1
                q = 1.0 - t1
            else
                q = fa / fc
                t1 = fb / fc
                t2 = fb / fa
                p = t2 * (cb * q * (q - t1) - (b - a) * (t1 - 1.0))
                q = (q - 1.0) * (t1 - 1.0) * (t2 - 1.0)
            end
            if p > 0
                q = -q
            else
                p = -p
            end
            if p < (0.75 * cb * q - abs(tol_act * q) / 2) && p < abs(prev_step * q / 2)
                new_step = p / q
            end
        end
        if abs(new_step) < tol_act
            new_step = new_step > 0 ? tol_act : -tol_act
        end
        a, fa = b, fb
        b += new_step
        fb = g(b)
        if (fb > 0 && fc > 0) || (fb < 0 && fc < 0)
            c, fc = a, fa
        end
    end
    @warn "zeroin: iteration limit reached"
    b
end

"""
statmod's `gauss.quad.prob(n, dist = "uniform", l, u)`: Gauss-Legendre nodes and weights for the uniform
distribution on `[l, u]` (Golub-Welsch); the weights sum to 1.
"""
function gauss_quad_prob_uniform(n::Int; l::Float64 = 0.0, u::Float64 = 1.0)
    k = 1:(n-1)
    E = eigen(SymTridiagonal(zeros(n), k ./ sqrt.(4 .* k .^ 2 .- 1)))
    (nodes = l .+ (u - l) .* (E.values .+ 1) ./ 2, weights = E.vectors[1, :] .^ 2)
end
