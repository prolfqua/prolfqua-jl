# Default single-stratum affine fit from Huber et al., vsn 3.80.0 (vsn2.R and vsn2.c).
# Profile out each feature's mean and the common residual variance. Retain the
# Jacobian of the asinh transformation when comparing different sample scales.
function vsn_objective(p, x, residual, derivative, means, counts)
    m, n = size(x)
    fill!(means, 0.0)
    jacobian = 0.0
    for j in 1:n
        scale = exp(p[n + j])
        for i in 1:m
            v = x[i, j]
            isnan(v) && continue
            z = muladd(scale, v, p[j])
            residual[i, j] = asinh(z)
            means[i] += residual[i, j]
            # Match the multiply-adds in the reference fit. Rounding here
            # can change the subsequent trimming of high-residual features.
            denominator = muladd(z, z, 1.0)
            derivative[i, j] = inv(sqrt(denominator))
            jacobian += log(denominator)
        end
    end
    means ./= counts
    ss = 0.0
    for i in 1:m, j in 1:n
        isnan(x[i, j]) && continue
        residual[i, j] -= means[i]
        ss = muladd(residual[i, j], residual[i, j], ss)
    end
    nt = sum(counts)
    variance = ss / nt
    variance > 0 || throw(ArgumentError("VSN needs variation between runs."))
    precision = inv(variance)
    gradient = zeros(2n)
    logscale = 0.0
    for j in 1:n
        scale = exp(p[n + j])
        nj = 0
        for i in 1:m
            v = x[i, j]
            isnan(v) && continue
            z = muladd(scale, v, p[j])
            d = derivative[i, j]
            g = muladd(residual[i, j], precision, d*z)
            gradient[j] = muladd(g, d, gradient[j])
            gradient[n + j] = muladd(g * d, v, gradient[n + j])
            nj += 1
        end
        gradient[n + j] = scale * (gradient[n + j] - nj / scale)
        logscale = muladd(Float64(nj), log(scale), logscale)
    end
    nt/2 * log(2π * variance) + nt/2 + (jacobian/2 - logscale), gradient
end

function vsn_fit(x, start)
    n = size(x, 2)
    upper = [fill(Inf, n); fill(100.0, n)]
    counts = vec(sum(!isnan, x; dims = 2))
    residual, derivative, means = similar(x), similar(x), zeros(size(x, 1))
    objective(p) = vsn_objective(p, x, residual, derivative, means, counts)
    _, result = lbfgsb(objective, start; lb = -upper, ub = upper, m = 5, factr = 5e7, pgtol = 2e-4,
                       maxiter = 60000, maxfun = typemax(Int32))
    result
end

# Keep the entire lowest intensity slice. In the other slices vsn ranks by
# within-feature residual sum of squares, which is undefined on incomplete rows.
function vsn_subset(h)
    means = [mean(filter(!isnan, row)) for row in eachrow(h)]
    ss = vec(sum(abs2, h .- means; dims = 2))
    order = sortperm(means)
    ranks = zeros(length(order))
    i = 1
    while i <= length(order)
        j = i
        while j < length(order) && means[order[j + 1]] == means[order[i]]
            j += 1
        end
        ranks[order[i:j]] .= (i+j)/2
        i = j + 1
    end
    lo, hi = extrema(ranks)
    slice = searchsortedfirst.(Ref(range(lo, hi; length = 6)[2:5]), ranks)
    keep = slice .== 1
    for k in 2:5
        rows = findall(==(k), slice)
        complete = filter(isfinite, ss[rows])
        isempty(complete) && continue
        keep[rows] .= ss[rows] .<= quantile(complete, 0.9)
    end
    keep
end

function vsn_matrix(raw::Matrix{Float64})
    n = size(raw, 2)
    active = map(row -> any(!isnan, row), eachrow(raw))
    x = raw[active, :]
    size(raw, 1) >= 42 || throw(ArgumentError("VSN requires at least 42 features."))
    p = [zeros(n); ones(n)]
    selected = trues(size(x, 1))
    for iteration in 1:7
        p = vsn_fit(x[selected, :], p)
        if iteration < 7
            h = asinh.(x .* exp.(p[n+1:end])' .+ p[1:n]')
            selected = vsn_subset(h)
        end
    end
    offset = log2(2 * exp(mean(p[n+1:end])))
    asinh.(raw .* exp.(p[n+1:end])' .+ p[1:n]') ./ log(2) .- offset
end

function vsn_transform(lfq::LFQData)
    grid = CellGrid(lfq, String[]; keys = hierarchy_keys(lfq))
    raw = cells(grid, response(lfq))
    if size(raw, 2) < 2
        @warn "VSN requires at least two samples. Applying log2 only."
        return log2_response(lfq)
    end
    raw[raw .== 0] .= NaN
    matrix = vsn_matrix(raw)
    data = copy(lfq.data)
    name = response(lfq) * "_vsn..justvsn"
    data[!, response(lfq)] = allowmissing(data[!, response(lfq)])
    replace!(data[!, response(lfq)], 0 => missing)
    data[!, name] = [to_missing(matrix[i, j]) for (i, j) in zip(grid.row, grid.column)]
    with_response(lfq, data, name)
end
