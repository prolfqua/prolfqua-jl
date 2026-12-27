# Same grids as stats::density.default with n = 160, bw = "nrd0" and a Gaussian kernel.
# On 512 bins direct convolution is small and needs no FFT library.
function density_curve(values)
    length(values) >= 2 || return nothing
    deviation = std(values)
    q1, q3 = quantile(values, [0.25, 0.75])
    scale = min(deviation, (q3 - q1) / 1.34)
    scale == 0 && (scale = deviation)
    scale == 0 && (scale = abs(first(values)))
    scale == 0 && (scale = 1.0)
    bw = 0.9 * scale * length(values)^(-0.2)
    left, right = minimum(values) - 3bw, maximum(values) + 3bw
    lo, hi = left - 4bw, right + 4bw
    bins = 512
    step = (hi - lo) / (bins - 1)
    mass = zeros(bins)
    for value in values
        pos = (value - lo) / step
        index = floor(Int, pos)
        frac = pos - index
        mass[index + 1] += 1 - frac
        mass[index + 2] += frac
    end
    kernel = [exp(-0.5 * (k * step / bw)^2) / (sqrt(2π) * bw * length(values)) for k in 0:bins-1]
    curve = [sum(mass[j] * kernel[1 + abs(i - j)] for j in 1:bins) for i in 1:bins]
    xs = range(left, right; length = 160)
    ys = map(xs) do x
        pos = (x - lo) / step
        index = floor(Int, pos)
        frac = pos - index
        (1 - frac) * curve[index + 1] + frac * curve[index + 2]
    end
    (; x = round.(xs; sigdigits = 6), y = round.(ys; sigdigits = 5))
end

function group_stats(matrix, runs)
    n = length(runs)
    counts = zeros(Int, n + 1)
    observed = [Float64[] for _ in 1:n]
    for feature in axes(matrix, 2)
        total, detected = 0.0, 0
        for run in runs
            x = matrix[run, feature]
            if !ismissing(x) && x > 0
                total += x
                detected += 1
            end
        end
        index = n - detected + 1
        counts[index] += 1
        if detected > 0 && isfinite(total)
            push!(observed[index], log10(total / detected))
        end
    end
    (; counts, density = density_curve.(observed))
end

function missingness(root::AbstractString, groups)
    samples = JSON.parsefile(joinpath(root, "original.json"))
    invalid = RequestError(422, "Supply one group index per original run, numbered from 1.")
    groups isa Vector && length(groups) == length(samples) && all(x -> x isa Int, groups) || throw(invalid)
    indices = sort!(unique(groups))
    indices == 1:length(indices) || throw(invalid)
    # All staged benchmarks use X on the level recorded in their sample QC.
    # Align by run name before applying the group indices from the browser.
    level = JSON.parsefile(joinpath(root, "sample-qc.json"))["level"]
    raw = read_parsed_levels(joinpath(root, "result.parquet")).levels[level]
    runs = indexin([sample["file"] for sample in samples], raw.obs_names)
    any(isnothing, runs) && throw(RequestError(422, "The annotation contains an unknown APB run."))
    order = Int.(runs)
    [group_stats(raw.X, order[findall(==(g), groups)]) for g in indices]
end
