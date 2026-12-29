# transform_lfqdata -----

function with_response(lfq::LFQData, data::DataFrame, colname::String; transformed::Bool = true)
    config = copy(lfq.config)
    config.work_intensity = colname
    config.is_response_transformed = transformed
    LFQData(data, config; record = lfq.record)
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
function robscale(lfq::LFQData; colname::String = "transformedIntensity", reference = lfq)
    scales = robscales(reference)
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

function lowcv_reference(lfq::LFQData)
    grid = CellGrid(lfq, String[]; keys = hierarchy_keys(lfq))
    x = cells(grid, response(lfq))
    x .-= map(nanmedian, eachcol(x))'
    rows = findall(row -> all(isfinite, row), eachrow(x))
    isempty(rows) && throw(ArgumentError("Low-CV scaling needs features observed in every sample."))
    scores = [std(view(x, i, :)) for i in rows]
    keys = grid.keys[rows, :]
    keys[!, :sd] = scores
    order = sortperm(keys, [:sd; Symbol.(hierarchy_keys(lfq))])
    keep = Set(rows[order[1:max(1, round(Int, length(rows) / 2))]])
    LFQData(lfq.data[in.(grid.row, Ref(keep)), :], lfq.config)
end

const BUILTIN_NORMALIZATIONS = ("robscale", "robscale_lowcv", "vsn", "log2", "none")

normalization_extension() = Base.get_extension(@__MODULE__, :ProlfquaNormalizationExt)

"Names accepted by transform_lfqdata, including the methods from ProlfquaNormalization when loaded."
function list_normalization_methods()
    ext = normalization_extension()
    names = collect(BUILTIN_NORMALIZATIONS)
    isnothing(ext) || union!(names, string.(keys(ext.normalization_methods())))
    names
end

"""
    transform_lfqdata(lfq; method = "robscale")

Transform the response using `"vsn"` (variance stabilization of raw intensities), `"robscale"` (robust scaling on
log2 values), `"robscale_lowcv"` (scaling from the least variable half of complete features), `"log2"` or
`"none"` (log2 unless transformed). Loading ProlfquaNormalization adds the names returned by
`list_normalization_methods()`. Returns a new LFQData whose response is the transformed column.
"""
function transform_lfqdata(lfq::LFQData; method::String = "robscale")
    method == "robscale" && return robscale(log2_unless_transformed(lfq))
    if method == "robscale_lowcv"
        logged = log2_unless_transformed(lfq)
        return robscale(logged; reference = lowcv_reference(logged))
    end
    if method in ("log2", "vsn")
        if !is_transformed(lfq)
            return method == "log2" ? log2_response(lfq) : vsn_transform(lfq)
        end
        @warn "The data are already transformed. Skipping $method."
        return copy(lfq)
    end
    method == "none" && return log2_unless_transformed(lfq)
    ext = normalization_extension()
    if !isnothing(ext) && method in list_normalization_methods()
        return ext.transform_matrix(lfq, method)
    end
    throw(ArgumentError("transform_lfqdata: unknown method \"$method\""))
end
