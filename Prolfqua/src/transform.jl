# transform_lfqdata -----

function with_response(lfq::LFQData, data::DataFrame, colname::String; transformed::Bool = true)
    config = copy(lfq.config)
    config.work_intensity = colname
    config.is_response_transformed = transformed
    LFQData(data, config)
end

"""
log2 of the response into `log2_<response>`, as in R prolfqua: 0 means not detected and becomes missing; negative values
become NaN, which models and aggregation reject.
"""
function log2_response(lfq::LFQData)
    data = copy(lfq.data)
    values = data[!, response(lfq)]
    negative = count(v -> !ismissing(v) && v < 0, values)
    negative > 0 && @warn "Log transform: $negative negative values in `$(response(lfq))` become NaN."
    colname = "log2_" * response(lfq)
    data[!, colname] = [ismissing(v) || v == 0 ? missing : v < 0 ? NaN : log2(v) for v in values]
    with_response(lfq, data, colname)
end

log2_unless_transformed(lfq::LFQData) = is_transformed(lfq) ? copy(lfq) : log2_response(lfq)

"Per-sample medians and MADs of the response, samples sorted by name (R's `.lfqdata_robscales`)."
function robscales(lfq::LFQData)
    names_sorted = samples(lfq)
    sample = string.(lfq.data[!, sample_name(lfq)])
    values = to_nan.(lfq.data[!, response(lfq)])
    medians = Dict{String,Float64}()
    mads = Dict{String,Float64}()
    for s in names_sorted
        v = values[sample .== s]
        all(isnan, v) && throw(ArgumentError("Robust scaling needs at least one non-missing value in sample `$s`."))
        medians[s] = nanmedian(v)
        mads[s] = nanmad(v .- medians[s])
    end
    (samples = names_sorted, medians = medians, mads = mads)
end

"Centre each sample at its median and scale it by its MAD relative to the mean MAD, keeping the mean median."
function robscale(lfq::LFQData; colname::String = "transformedIntensity")
    scales = robscales(lfq)
    sample = string.(lfq.data[!, sample_name(lfq)])
    values = to_nan.(lfq.data[!, response(lfq)])
    med = [scales.medians[s] for s in sample]
    scaled = values .- med
    mads = [scales.mads[s] for s in scales.samples]
    if any(m -> abs(m) < sqrt(eps()), mads)
        @warn "Skipping the scaling step: one or more MAD values are zero."
    else
        mean_mad = mean(mads)
        scaled = scaled ./ ([scales.mads[s] for s in sample] ./ mean_mad)
    end
    scaled = scaled .+ mean(values_of(scales.medians, scales.samples))
    data = copy(lfq.data)
    data[!, colname] = [ismissing(v) ? missing : s for (v, s) in zip(data[!, response(lfq)], scaled)]
    with_response(lfq, data, colname)
end

values_of(d::Dict, keys) = [d[k] for k in keys]

"""
    transform_lfqdata(lfq; method = "robscale")

Transform the response: `"robscale"` (log2 unless transformed, then robust per-sample scaling), `"log2"` or `"none"`
(log2 unless transformed). Returns a new LFQData whose response is the transformed column. Data that are already
transformed are not log-transformed again: `"log2"` warns and leaves them unchanged.
"""
function transform_lfqdata(lfq::LFQData; method::String = "robscale")
    method == "robscale" && return robscale(log2_unless_transformed(lfq))
    if method == "log2"
        is_transformed(lfq) || return log2_response(lfq)
        @warn "The data are already transformed; log2 is not applied again."
        return copy(lfq)
    end
    method == "none" && return log2_unless_transformed(lfq)
    throw(ArgumentError("transform_lfqdata: method must be \"robscale\", \"log2\" or \"none\", not \"$method\""))
end
