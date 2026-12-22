# Numeric helpers with R semantics. Missing values are NaN inside the numeric code and `missing` in DataFrames.

"R's `median(x, na.rm = TRUE)`: NaN when no value is left."
function nanmedian(x)
    v = filter(!isnan, collect(Float64, x))
    isempty(v) ? NaN : median(v)
end

"R's `mad(x, na.rm = TRUE)` with centre `median(x)` and constant 1.4826."
function nanmad(x)
    v = filter(!isnan, collect(Float64, x))
    isempty(v) && return NaN
    1.4826 * median(abs.(v .- median(v)))
end

to_nan(x) = ismissing(x) ? NaN : Float64(x)
to_missing(x::AbstractFloat) = isnan(x) ? missing : x
to_missing(x) = x

"R's `p.adjust(p, method = \"BH\")`; NaN p-values stay NaN and do not count."
function p_adjust_bh(p::AbstractVector{<:Real})
    out = fill(NaN, length(p))
    idx = findall(!isnan, p)
    n = length(idx)
    n == 0 && return out
    pv = Float64.(p[idx])
    o = sortperm(pv; rev = true)
    adjusted = similar(pv)
    running = Inf
    for (k, j) in enumerate(o)
        i = n - k + 1
        running = min(running, n / i * pv[j])
        adjusted[j] = min(1.0, running)
    end
    out[idx] = adjusted
    out
end

"Two-sided p-value of a t statistic, R's `2 * pt(abs(t), df, lower.tail = FALSE)`."
two_sided_p(t, df) = (isnan(t) || isnan(df) || df <= 0) ? NaN : 2 * ccdf(TDist(df), abs(t))

"R's `-qt((1 - level) / 2, df)`."
t_quantile(level, df) = (isnan(df) || df <= 0) ? NaN : quantile(TDist(df), 1 - (1 - level) / 2)

"Rows of `df` grouped by the values of `keys`, as a key string per row."
unite_keys(df::AbstractDataFrame, keys::Vector{String}) =
    length(keys) == 1 ? string.(df[!, keys[1]]) : [join(string.(collect(r)), "\r") for r in eachrow(df[!, keys])]
