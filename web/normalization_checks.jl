# R's set.seed(1) with sample.kind="Rejection". Use a local stream for each
# diagnostic so all methods see the same subset and the same null assignments.
mutable struct ReferenceSampler
    state::Vector{UInt32}
    next::Int
end

function ReferenceSampler()
    state = Vector{UInt32}(undef, 624)
    seed = UInt32(1)
    for i in -50:624
        seed = UInt32(69069) * seed + UInt32(1)
        i > 0 && (state[i] = seed)
    end
    ReferenceSampler(state, 625)
end

function sample_bits(rng)
    s = rng.state
    if rng.next > 624
        for i in eachindex(s)
            z = (s[i] & 0x80000000) | (s[mod1(i+1, 624)] & 0x7fffffff)
            s[i] = s[mod1(i+397, 624)] ⊻ (z >> 1) ⊻ (isodd(z) ? 0x9908b0df : 0x00000000)
        end
        rng.next = 1
    end
    y = s[rng.next]
    rng.next += 1
    y ⊻= y >> 11
    y ⊻= (y << 7) & 0x9d2c5680
    y ⊻= (y << 15) & 0xefc60000
    Int((y ⊻ (y >> 18)) >> 16)
end

function sample_indices(rng, n, k = n)
    pool = collect(1:n)
    selected = Int[]
    for remaining in n:-1:n-k+1
        bits = ndigits(remaining - 1; base = 2, pad = 0)
        i = remaining
        while i >= remaining
            i = 0
            for _ in 0:16:bits
                i = (i << 16) | sample_bits(rng)
            end
            i &= (1 << bits) - 1
        end
        push!(selected, pool[i+1])
        pool[i+1] = pool[remaining]
    end
    selected
end

function null_splits(groups)
    rng = ReferenceSampler()
    strata = [findall(==(g), groups) for g in unique(groups)]
    splits = Vector{String}[]
    keys = Set{BitVector}()
    for _ in 1:1000
        assignment = Vector{String}(undef, length(groups))
        for rows in strata
            assignment[rows] = [isodd(i) ? "A" : "B" for i in sample_indices(rng, length(rows))]
        end
        key = assignment .== assignment[1]
        key in keys && continue
        push!(keys, key)
        push!(splits, assignment)
        length(splits) == 10 && break
    end
    splits
end

function null_summary(lfq, grid, indices)
    selected = in.(grid.row, Ref(Set(indices)))
    data = lfq.data[selected, :]
    cfg = copy(lfq.config)
    cfg.hierarchy_depth = length(cfg.hierarchy)
    push!(cfg.factors, "pseudo_group_")
    groups = grid.annotation.G_
    results = map(null_splits(groups)) do split
        data.pseudo_group_ = split[grid.column[selected]]
        fit = build_contrast_analysis(LFQData(data, cfg), "~ G_ + pseudo_group_",
                                      ["B_vs_A" => "pseudo_group_B - pseudo_group_A"]; method = "limma")
        ct = get_contrasts(fit)
        p = sort!(collect(skipmissing(ct[!, "p.value"])))
        n = length(p)
        d = (1:n) ./ n .- p
        (; p05 = mean(p .< 0.05), fdr = count(<(0.05), skipmissing(ct.FDR)),
           ks = max(maximum(d), 1/n - minimum(d)))
    end
    (; splits = length(results), p05 = median(getproperty.(results, :p05)), fdr = maximum(r.fdr for r in results),
       ks = median(getproperty.(results, :ks)))
end

function normalization_checks(lfq, grid, matrix, calibration)
    groups = grid.annotation.G_
    sets = [findall(==(g), groups) for g in unique(groups)]
    (length(sets) < 2 || length(groups) - length(sets) < 2) && return nothing
    n = size(matrix, 1)
    indices = sample_indices(ReferenceSampler(), n, min(1000, n))
    # One-way ANOVA pooled over full-rank features with at least two residual degrees of freedom.
    between, total, used = 0.0, 0.0, 0
    for i in indices
        row = view(matrix, i, :)
        values = filter(isfinite, row)
        length(values) - length(sets) >= 2 || continue
        subsets = [filter(isfinite, row[cols]) for cols in sets]
        any(isempty, subsets) && continue
        center = mean(values)
        between += sum(length(v) * (mean(v) - center)^2 for v in subsets)
        total += sum(v -> (v - center)^2, values)
        used += 1
    end
    stats = (; eta = total > 0 ? between / total : nothing, used, sampled = length(indices))
    calibration ? (; stats..., null = null_summary(lfq, grid, indices)) : stats
end
