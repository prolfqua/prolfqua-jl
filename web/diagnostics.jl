# Preview matrices are features by included runs, with NaN for absent measurements.
function row_stats(x)
    means = fill(NaN, size(x, 1))
    sd = similar(means)
    for (i, row) in enumerate(eachrow(x))
        obs = filter(isfinite, row)
        means[i] = isempty(obs) ? NaN : mean(obs)
        sd[i] = length(obs) < 2 ? NaN : std(obs; mean = means[i])
    end
    (; means, sd)
end

function spread_summary(raw, logged, normalized, groups)
    function summarize(x)
        values = filter(isfinite, x)
        isempty(values) && return Float64[]
        round.(quantile(values, range(0, 1; length = 201)); sigdigits = 5)
    end
    labels = sort!(unique(groups))
    map(1:(length(labels) + 1)) do i
        pooled = i > length(labels)
        group = pooled ? "All samples" : labels[i]
        cols = pooled ? eachindex(groups) : findall(==(group), groups)
        r = row_stats(view(raw, :, cols))
        (; group, cv = summarize(r.sd ./ r.means), log2 = summarize(row_stats(view(logged, :, cols)).sd),
           normalized = summarize(row_stats(view(normalized, :, cols)).sd))
    end
end

function mean_sd(stats)
    ids = findall(isfinite, stats.sd)
    if length(ids) > 2000
        ids = ids[round.(Int, range(1, length(ids); length = 2000))]
    end
    [round.([stats.means[i], stats.sd[i]]; sigdigits = 5) for i in ids]
end

# R's 1D loess uses local quadratic fits with tricube weights at the vertices of
# a median-split tree. Its interpolated surface is cubic Hermite between vertices.
function loess_knots!(knots, x, left, right, maxsize)
    right - left + 1 <= maxsize && return
    middle = (left + right) ÷ 2
    for delta in 0:(right - left)
        k = middle + (iseven(delta) ? -delta ÷ 2 : (delta + 1) ÷ 2)
        if left <= k < right && x[k] < x[k + 1]
            push!(knots, x[k])
            loess_knots!(knots, x, left, k, maxsize)
            loess_knots!(knots, x, k + 1, right, maxsize)
            break
        end
    end
end

function smooth_sd(points)
    length(unique(first.(points))) >= 6 || return nothing
    ordered = sort(points; by = first)
    x, y = first.(ordered), last.(ordered)
    n = length(x)
    lo, hi = extrema(x)
    pad = 0.005 * (hi-lo)
    knots = [lo - pad, hi + pad]
    loess_knots!(knots, x, 1, n, floor(Int, 0.15n))
    sort!(knots)
    fits = map(knots) do t
        dx = x .- t
        radius = partialsort!(abs.(dx), floor(Int, 0.75n))
        w = max.(0.0, 1 .- (abs.(dx) ./ radius).^3).^1.5
        design = [w w .* dx w .* dx.^2]
        design \ (w .* y)
    end
    grid = range(lo, hi; length = 80)
    trend = map(grid) do t
        j = searchsortedlast(knots, t)::Int
        width = knots[j+1] - knots[j]
        a = (t - knots[j]) / width
        b = 1 - a
        b^2 * ((1+2a)*fits[j][1] + a*width*fits[j][2]) +
            a^2 * ((1+2b)*fits[j+1][1] - b*width*fits[j+1][2])
    end
    (; x = collect(grid), y = trend)
end

function sample_pca(x)
    complete = filter(i -> all(isfinite, view(x, i, :)), axes(x, 1))
    length(complete) >= 2 && size(x, 2) >= 3 || return nothing
    m = x[complete, :]
    m .-= mean(m; dims = 2)
    fit = svd(permutedims(m))
    coords = fit.U[:, 1:2] .* fit.S[1:2]'
    variance = round.(100 .* fit.S[1:2].^2 ./ sum(abs2, fit.S); digits = 1)
    (; coords = collect.(eachrow(coords)), variance, features = length(complete))
end

# stats::dist rescales each pair by the fraction of shared observations.
# When a pair has no overlap, use the filled matrix for the entire axis.
function abundance_tree(observed, imputed)
    n, p = size(observed)
    (n < 2 || p == 0) && return nothing
    d = zeros(n, n)
    function distances!(x)
        for j in 2:n, i in 1:j-1
            total, count = 0.0, 0
            for k in axes(x, 2)
                delta = x[i, k] - x[j, k]
                if isfinite(delta)
                    total += delta^2
                    count += 1
                end
            end
            iszero(count) && return false
            d[i, j] = d[j, i] = sqrt(total / (count / p))
        end
        true
    end
    filled = !distances!(observed)
    filled && distances!(imputed)
    fit = Clustering.hclust(d; linkage = :complete, branchorder = :r)
    (; order = fit.order, merge = collect.(eachrow(fit.merges)), height = fit.heights, filled)
end

function sample_views(x::Matrix{Float64}, raw, sd, ids)
    filled = copy(x)
    for column in eachcol(filled)
        limit = quantile(filter(isfinite, column), 0.01)
        replace!(column, NaN => limit)
    end
    # CV is defined on the raw intensity scale. Cluster normalized row z-scores.
    stats = row_stats(raw)
    cv = stats.sd ./ stats.means
    selected = findall(i -> isfinite(cv[i]) && cv[i] > 0 && sd[i] > 0, eachindex(cv))
    sort!(selected; by = i -> cv[i], rev = true)
    selected = first(selected, 500)
    function scale_rows(matrix)
        subset = matrix[selected, :]
        stats = row_stats(subset)
        (subset .- stats.means) ./ stats.sd
    end
    observed = scale_rows(x)
    imputed = scale_rows(filled)
    tree = abundance_tree(observed, imputed)
    rows(m) = [[isnan(v) ? nothing : round(v; digits = 3) for v in m[i, :]] for i in axes(m, 1)]
    (; features = ids[selected], observed = rows(observed), imputed = rows(imputed),
       rowOrder = isnothing(tree) ? collect(eachindex(selected)) : tree.order,
       rowsFilled = !isnothing(tree) && tree.filled, columnTree = abundance_tree(observed', imputed'),
       pca = sample_pca(x), filledPca = sample_pca(filled), missing = vec(sum(isnan, x; dims = 1)))
end
