# Lowess smoothers: R's lowess() (clowess in R's lowess.c), limma's weightedLowess() (weighted_lowess.c) and
# limma's loessFit(), which chooses between them.

"limma's `chooseLowessSpan`: a large span for few points, a smaller one for many."
choose_lowess_span(n::Real; small_n::Real = 50, min_span::Real = 0.3, power::Real = 1 / 3) =
    min(min_span + (1 - min_span) * (small_n / n)^power, 1.0)

"""
    lowess(x, y; f = 2/3, iter = 3, delta = 0.01 * (maximum(x) - minimum(x)))

R's `lowess()`: robust locally linear smoothing. Returns `(x, y)` with `x` sorted and `y` the smoothed values.
"""
function lowess(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; f::Real = 2 / 3, iter::Integer = 3,
                delta::Real = 0.01 * (maximum(x) - minimum(x)))
    o = sortperm(x)
    xs = Float64.(x[o])
    (x = xs, y = clowess(xs, Float64.(y[o]), Float64(f), Int(iter), Float64(delta)))
end

function lowest(x::Vector{Float64}, y::Vector{Float64}, n::Int, xs::Float64, nleft::Int, nright::Int,
                w::Vector{Float64}, userw::Bool, rw::Vector{Float64})
    range = x[n] - x[1]
    h = max(xs - x[nleft], x[nright] - xs)
    h9 = 0.999 * h
    h1 = 0.001 * h
    a = 0.0
    j = nleft
    while j <= n
        w[j] = 0.0
        r = abs(x[j] - xs)
        if r <= h9
            w[j] = r <= h1 ? 1.0 : (1.0 - (r / h)^3)^3
            userw && (w[j] *= rw[j])
            a += w[j]
        elseif x[j] > xs
            break
        end
        j += 1
    end
    nrt = j - 1
    a <= 0 && return 0.0, false
    for k in nleft:nrt
        w[k] /= a
    end
    if h > 0
        a = 0.0
        for k in nleft:nrt
            a += w[k] * x[k]
        end
        b = xs - a
        c = 0.0
        for k in nleft:nrt
            c += w[k] * (x[k] - a)^2
        end
        if sqrt(c) > 0.001 * range
            b /= c
            for k in nleft:nrt
                w[k] *= (b * (x[k] - a) + 1.0)
            end
        end
    end
    ys = 0.0
    for k in nleft:nrt
        ys += w[k] * y[k]
    end
    ys, true
end

function clowess(x::Vector{Float64}, y::Vector{Float64}, f::Float64, nsteps::Int, delta::Float64)
    n = length(x)
    ys = zeros(n)
    if n < 2
        ys[1] = y[1]
        return ys
    end
    rw = zeros(n)
    res = zeros(n)
    ns = max(2, min(n, trunc(Int, f * n + 1e-7)))
    iter = 1
    while iter <= nsteps + 1
        nleft = 1
        nright = ns
        last = 0
        i = 1
        while true
            if nright < n
                d1 = x[i] - x[nleft]
                d2 = x[nright+1] - x[i]
                if d1 > d2
                    nleft += 1
                    nright += 1
                    continue
                end
            end
            value, ok = lowest(x, y, n, x[i], nleft, nright, res, iter > 1, rw)
            ys[i] = ok ? value : y[i]
            if last < i - 1
                denom = x[i] - x[last]
                for j in (last+1):(i-1)
                    alpha = (x[j] - x[last]) / denom
                    ys[j] = alpha * ys[i] + (1.0 - alpha) * ys[last]
                end
            end
            last = i
            cut = x[last] + delta
            i = last + 1
            while i <= n
                x[i] > cut && break
                if x[i] == x[last]
                    ys[i] = ys[last]
                    last = i
                end
                i += 1
            end
            i = max(last + 1, i - 1)
            last >= n && break
        end
        for k in 1:n
            res[k] = y[k] - ys[k]
        end
        sc = 0.0
        for k in 1:n
            sc += abs(res[k])
        end
        sc /= n
        iter > nsteps && break
        sorted = sort(abs.(res))
        m1 = n ÷ 2
        cmad = iseven(n) ? 3.0 * (sorted[m1+1] + sorted[n-m1]) : 6.0 * sorted[m1+1]
        cmad < 1e-7 * sc && break
        c9 = 0.999 * cmad
        c1 = 0.001 * cmad
        for k in 1:n
            r = abs(res[k])
            rw[k] = r <= c1 ? 1.0 : r <= c9 ? (1.0 - (r / cmad)^2)^2 : 0.0
        end
        iter += 1
    end
    ys
end

const LOWESS_THRESHOLD = 0.0000001

"""
    weighted_lowess(x, y; weights = nothing, delta = nothing, npts = 200, span = 0.3, iterations = 4)

limma's `weightedLowess()`: lowess with prior weights, fitted at about `npts` seed points and interpolated in
between. Returns `(fitted, residuals, weights, delta)` in the original order of `x`.
"""
function weighted_lowess(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; weights = nothing, delta = nothing,
                         npts::Real = 200, span::Real = 0.3, iterations::Integer = 4)
    n = length(x)
    length(y) == n || throw(ArgumentError("x and y should have same length"))
    w = weights === nothing ? ones(n) : Float64.(weights)
    o = sortperm(x)
    xs = Float64.(x[o])
    if delta === nothing
        npts = trunc(Int, npts + 0.5)
        npts < 1 && throw(ArgumentError("number of points should be a positive integer"))
        if npts >= n
            delta = 0.0
        else
            dx = sort(diff(xs))
            cumrange = cumsum(dx)
            delta = minimum(cumrange[length(dx)-k] / (npts - k) for k in 0:(npts-1))
        end
    end
    fit = weighted_lowess_sorted(xs, Float64.(y[o]), w[o], Float64(span), Int(iterations), Float64(delta))
    fitted = similar(fit.fitted)
    fitted[o] = fit.fitted
    robustness = similar(fit.weights)
    robustness[o] = fit.weights
    (fitted = fitted, residuals = Float64.(y) .- fitted, weights = robustness, delta = Float64(delta))
end

function weighted_lowess_sorted(x::Vector{Float64}, y::Vector{Float64}, w::Vector{Float64}, span::Float64,
                                niter::Int, delta::Float64)
    npts = length(x)
    npts < 2 && throw(ArgumentError("need at least two points"))
    totalweight = 0.0
    for v in w
        totalweight += v
    end
    spanweight = totalweight * span
    subrange = (x[npts] - x[1]) / npts

    seeds = [1]
    last_pt = 1
    for pt in 2:(npts-1)
        if x[pt] - x[last_pt] > delta
            push!(seeds, pt)
            last_pt = pt
        end
    end
    push!(seeds, npts)

    nseeds = length(seeds)
    frame_start = zeros(Int, nseeds)
    frame_end = zeros(Int, nseeds)
    max_dist = zeros(nseeds)
    for (s, curpt) in enumerate(seeds)
        left = right = curpt
        curw = w[curpt]
        ende = curpt == npts
        ends = curpt == 1
        mdist = 0.0
        while curw < spanweight && (!ende || !ends)
            if ende
                left -= 1
                curw += w[left]
                left == 1 && (ends = true)
                mdist = max(mdist, x[curpt] - x[left])
            elseif ends
                right += 1
                curw += w[right]
                right == npts && (ende = true)
                mdist = max(mdist, x[right] - x[curpt])
            else
                ldist = x[curpt] - x[left-1]
                rdist = x[right+1] - x[curpt]
                if ldist < rdist
                    left -= 1
                    curw += w[left]
                    left == 1 && (ends = true)
                    mdist = max(mdist, ldist)
                else
                    right += 1
                    curw += w[right]
                    right == npts && (ende = true)
                    mdist = max(mdist, rdist)
                end
            end
        end
        while left > 1 && x[left] == x[left-1]
            left -= 1
        end
        while right < npts && x[right] == x[right+1]
            right += 1
        end
        frame_start[s] = left
        frame_end[s] = right
        max_dist[s] = mdist
    end

    fitted = zeros(npts)
    robustness = ones(npts)
    work = zeros(npts)
    for _ in 1:niter
        fitted[1] = lowess_fit_point(x, y, w, robustness, 1, frame_start[1], frame_end[1], max_dist[1], work)
        last_pt = 1
        for s in 2:nseeds
            pt = seeds[s]
            fitted[pt] = lowess_fit_point(x, y, w, robustness, pt, frame_start[s], frame_end[s], max_dist[s], work)
            if pt - last_pt > 1
                current = x[pt] - x[last_pt]
                if current > LOWESS_THRESHOLD * subrange
                    slope = (fitted[pt] - fitted[last_pt]) / current
                    intercept = fitted[pt] - slope * x[pt]
                    for subpt in (last_pt+1):(pt-1)
                        fitted[subpt] = slope * x[subpt] + intercept
                    end
                else
                    endave = 0.5 * (fitted[pt] + fitted[last_pt])
                    for subpt in (last_pt+1):(pt-1)
                        fitted[subpt] = endave
                    end
                end
            end
            last_pt = pt
        end

        rsd = abs.(y .- fitted)
        resid_scale = 0.0
        for v in rsd
            resid_scale += v
        end
        resid_scale /= npts
        order = sortperm(rsd)
        sorted = rsd[order]
        current = 0.0
        cmad = 0.0
        halfweight = totalweight / 2
        for pt in 1:npts
            current += w[order[pt]]
            if current == halfweight
                cmad = 3 * (sorted[pt] + sorted[pt+1])
                break
            elseif current > halfweight
                cmad = 6 * sorted[pt]
                break
            end
        end
        cmad <= LOWESS_THRESHOLD * resid_scale && break
        for pt in 1:npts
            robustness[order[pt]] = sorted[pt] < cmad ? (1 - (sorted[pt] / cmad)^2.0)^2.0 : 0.0
        end
    end
    (fitted = fitted, weights = robustness)
end

function lowess_fit_point(x, y, w, rw, curpt::Int, left::Int, right::Int, dist::Float64, work::Vector{Float64})
    ymean = 0.0
    allweight = 0.0
    if dist < LOWESS_THRESHOLD
        for pt in left:right
            work[pt] = w[pt] * rw[pt]
            ymean += y[pt] * work[pt]
            allweight += work[pt]
        end
        return ymean / allweight
    end
    xmean = 0.0
    for pt in left:right
        work[pt] = (1 - (abs(x[curpt] - x[pt]) / dist)^3.0)^3.0 * w[pt] * rw[pt]
        xmean += work[pt] * x[pt]
        ymean += work[pt] * y[pt]
        allweight += work[pt]
    end
    xmean /= allweight
    ymean /= allweight
    var = 0.0
    covar = 0.0
    for pt in left:right
        temp = x[pt] - xmean
        var += temp * temp * work[pt]
        covar += temp * (y[pt] - ymean) * work[pt]
    end
    var < LOWESS_THRESHOLD && return ymean
    slope = covar / var
    intercept = ymean - slope * xmean
    slope * x[curpt] + intercept
end

"""
    loess_fit(y, x; weights = nothing, span = 0.3, iterations = 4, min_weight = 1e-5, max_weight = 1e5,
              equal_weights_as_null = true)

limma's `loessFit()`: R's `lowess` without weights, `weighted_lowess` with weights, a weighted straight line when
there are too few points. Returns `(fitted, residuals)`; NaN where `x` or `y` is not finite.
"""
function loess_fit(y::AbstractVector{<:Real}, x::AbstractVector{<:Real}; weights = nothing, span::Real = 0.3,
                   iterations::Integer = 4, min_weight::Real = 1e-5, max_weight::Real = 1e5,
                   equal_weights_as_null::Bool = true)
    n = length(y)
    length(x) == n || throw(ArgumentError("y and x have different lengths"))
    fitted = fill(NaN, n)
    residuals = fill(NaN, n)
    obs = isfinite.(y) .& isfinite.(x)
    xobs = Float64.(x[obs])
    yobs = Float64.(y[obs])
    nobs = length(yobs)
    nobs == 0 && return (fitted = fitted, residuals = residuals)
    if span < 1 / nobs
        fitted[obs] = yobs
        residuals[obs] .= 0
        return (fitted = fitted, residuals = residuals)
    end
    min_weight = max(min_weight, 0)
    wobs = nothing
    if weights !== nothing
        length(weights) == n || throw(ArgumentError("y and weights have different lengths"))
        wobs = Float64.(weights[obs])
        wobs[isnan.(wobs)] .= 0
        wobs = min.(max.(wobs, min_weight), max_weight)
        if equal_weights_as_null
            lo, hi = extrema(wobs)
            hi - lo < 1e-15 && (wobs = nothing)
        end
    end
    if wobs === nothing
        lo = lowess(xobs, yobs; f = span, iter = iterations - 1)
        f = similar(yobs)
        f[sortperm(xobs)] = lo.y
        fitted[obs] = f
        residuals[obs] = yobs .- f
        return (fitted = fitted, residuals = residuals)
    end
    nwobs = min_weight > 0 ? nobs : count(>(0), wobs)
    if nwobs < 4 + 1 / span
        if nwobs == 1
            fitted[obs] .= yobs[wobs.>0][1]
            residuals[obs] = yobs .- fitted[obs]
        else
            line = ls_fit(hcat(ones(nobs), xobs), yobs, wobs)
            fitted[obs] = line.fitted
            residuals[obs] = yobs .- line.fitted
        end
        return (fitted = fitted, residuals = residuals)
    end
    fit = weighted_lowess(xobs, yobs; weights = wobs, span = span, iterations = iterations, npts = 200)
    fitted[obs] = fit.fitted
    residuals[obs] = fit.residuals
    (fitted = fitted, residuals = residuals)
end
