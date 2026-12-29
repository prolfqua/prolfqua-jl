# DEqMS uses a quadratic loess trend against log2 of the largest observed peptide count.
using SpecialFunctions: trigamma

struct DeqmsFacade <: AbstractFacade
    weights::Union{Nothing,String}
    span::Union{Nothing,Float64}
end

# One-dimensional loess, with tricube weights and cubic Hermite interpolation as in stats::loess.
function count_trend(x, y, predict_at)
    order = sortperm(x)
    x, y = x[order], y[order]
    n = length(x)
    k = floor(Int, 0.75 * n)
    low, high = extrema(x)
    low < high || throw(ArgumentError("DEqMS moderation needs different peptide counts."))
    pad = 0.005 * (high - low)
    knots = [low - pad, high + pad]
    function split_cell(left, right)
        (right - left + 1 <= 0.15n || x[left] == x[right]) && return
        mid = (left + right) ÷ 2
        for offset in 0:(right-left), i in (mid + offset, mid - offset)
            left <= i < right && x[i] != x[i + 1] || continue
            push!(knots, x[i])
            split_cell(left, i)
            split_cell(i + 1, right)
            return
        end
    end
    split_cell(1, n)
    sort!(knots)
    function local_fit(t)
        delta = x .- t
        radius = partialsort!(abs.(delta), k)
        iszero(radius) && return (0.0, 0.0)
        w = max.(0.0, 1 .- (abs.(delta) ./ radius) .^ 3) .^ 3
        X = hcat(ones(n), delta, delta .^ 2)
        # R standardises columns before taking a pseudoinverse at tied counts.
        A = X .* sqrt.(w)
        norms = [iszero(norm(a)) ? 1.0 : norm(a) for a in eachcol(A)]
        beta = (pinv(A ./ norms'; rtol = 100eps()) * (y .* sqrt.(w))) ./ norms
        (beta[1], beta[2])
    end
    fits = local_fit.(knots)
    map(predict_at) do t
        first(knots) <= t <= last(knots) || return NaN
        i = min(searchsortedlast(knots, t), length(knots) - 1)
        h = knots[i+1] - knots[i]
        z = (t - knots[i]) / h
        a, b = fits[i]
        c, d = fits[i+1]
        (1 - z)^2 * ((1 + 2z) * a + z * h * b) + z^2 * ((3 - 2z) * c - (1 - z) * h * d)
    end
end

function count_variance(sigma, df, group)
    y, x = log.(sigma .^ 2), log2.(group.peptide_count)
    ok = isfinite.(y) .& isfinite.(x) .& isfinite.(df) .& (df .> 0)
    count(ok) < 4 && return squeeze_var(sigma .^ 2, df)
    trend = count_trend(x[ok], y[ok], x)
    replace!(trend, NaN => mean(filter(isfinite, trend)))
    moment = mean((y[ok] .- trend[ok]).^2 .- trigamma.(df[ok] ./ 2))
    moment <= 0 && return (var_post = exp.(trend), df_prior = 0.0)
    prior = max(0.1, 2 * Limma.trigamma_inverse(moment))
    scale = exp.(trend .+ Limma.logmdigamma.(df ./ 2) .- Limma.logmdigamma(prior / 2))
    (; var_post = (prior .* scale .+ df .* sigma.^2) ./ (prior .+ df), df_prior = prior)
end

function fit_contrasts(f::DeqmsFacade, lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}})
    formula, grid = model_input(lfq, modelstr, contrasts)
    y = cells(grid, response(lfq))
    result = if isnothing(f.span)
        w = something(weight_cells(grid, f.weights), ones(size(y)))
        wald_contrasts(fit_features(grid, formula, y, w), contrasts)
    else
        model = model_design(formula, grid, contrasts)
        fit, w = matrix_fit(LimmaVoomFacade(nothing, f.span, false, false), y, model.X, nothing)
        data = limma_contrasts(fit, y, w, model; trend = false, robust = false, ebayes = false)
        data.sigma_borrowed .= false
        data[!, "lod.variance"] .= 0.0
        data.lod_weight_sum .= 0.0
        select!(data, names(grid.keys), "contrast", :)
    end
    count_col = nr_children_col(lfq)
    isnothing(count_col) && throw(ArgumentError("DEqMS needs peptide counts."))
    keys = relevant_hierarchy_keys(lfq)
    counts = combine(groupby(lfq.data, keys), count_col => (v -> maximum(skipmissing(v); init = 1)) => :peptide_count)
    leftjoin!(result, counts; on = keys)
    select!(moderate_contrasts(result; moderation = count_variance), Not("lod_weight_sum"))
end

register_facade("deqms", (lfq; weights = nr_children_col(lfq)) -> DeqmsFacade(weights, nothing);
                label = "DEqMS",
                description = "Moderate residual variances using the number of contributing measurements.",
                params = (weights = "nr_children_col(lfqdata)",))
register_facade("deqms_voom", (lfq; span = 0.5) -> DeqmsFacade(nothing, span);
                label = "Weighted DEqMS",
                description = "Combine mean-variance precision weights with count-dependent moderation.",
                params = (span = 0.5,))
