# AnalysisConfiguration and LFQData -----

"""
    AnalysisConfiguration(; file_name, sample_name, factors, hierarchy, work_intensity, ...)

Column roles of a long LFQ table, as R prolfqua's `AnalysisConfiguration`: `hierarchy` lists the feature keys from
protein down (e.g. `["protein_Id", "peptide_Id"]`), `hierarchy_depth` how many of them identify the modelled
feature, `factors` the explanatory columns, `work_intensity` the response column, `opt_se` a column with the standard
errors of the response (from the limpa aggregation), and `ident_q_value` the optional identification q-value column.
"""
Base.@kwdef mutable struct AnalysisConfiguration
    file_name::String = "raw.file"
    sample_name::String = "sampleName"
    factors::Vector{String} = String[]
    factor_depth::Int = length(factors)
    hierarchy::Vector{String} = String[]
    hierarchy_depth::Int = 1
    work_intensity::String = "abundance"
    nr_children::String = "nr_children"
    is_response_transformed::Bool = false
    opt_se::Union{Nothing,String} = nothing
    ident_q_value::Union{Nothing,String} = nothing
end

Base.copy(c::AnalysisConfiguration) = AnalysisConfiguration(
    c.file_name, c.sample_name, copy(c.factors), c.factor_depth, copy(c.hierarchy), c.hierarchy_depth,
    c.work_intensity, c.nr_children, c.is_response_transformed, c.opt_se, c.ident_q_value,
)

"""
    LFQData(data, config)

A long LFQ table with its `AnalysisConfiguration`. The configured columns must exist, with one row per file and
hierarchy key. Data and configuration are copied, so later changes to them do not reach the LFQData.
"""
struct LFQData
    data::DataFrame
    config::AnalysisConfiguration
    record::DataFrame
    function LFQData(data::AbstractDataFrame, config::AnalysisConfiguration; record = nothing)
        needed = unique(vcat(config.file_name, config.sample_name, config.factors, config.hierarchy,
                             config.work_intensity, something(config.opt_se, String[]),
                             something(config.ident_q_value, String[])))
        absent = setdiff(needed, names(data))
        isempty(absent) || throw(ArgumentError("LFQData: data lacks the configured columns $(join(absent, ", "))"))
        table = DataFrame(data)
        assert_unique_keys(table, unique(vcat(config.file_name, config.hierarchy)))
        if isnothing(record)
            record = DataFrame(call = ["LFQData\$new"], args = NamedTuple[(config = copy(config), prefix = "ms_")])
        else
            record = deepcopy(record)
        end
        new(table, copy(config), record)
    end
end

Base.copy(lfq::LFQData) = LFQData(lfq.data, lfq.config; record = lfq.record)

"A copy of the recorded input calls and their arguments."
settings(lfq::LFQData) = deepcopy(lfq.record)

response(lfq::LFQData) = lfq.config.work_intensity
hierarchy_keys(lfq::LFQData) = lfq.config.hierarchy
relevant_hierarchy_keys(lfq::LFQData) = lfq.config.hierarchy[1:lfq.config.hierarchy_depth]
factor_keys(lfq::LFQData) = lfq.config.factors
relevant_factor_keys(lfq::LFQData) = lfq.config.factors[1:lfq.config.factor_depth]
sample_name(lfq::LFQData) = lfq.config.sample_name
file_name(lfq::LFQData) = lfq.config.file_name
nr_children_col(lfq::LFQData) = lfq.config.nr_children
"The long table, as a copy."
data_long(lfq::LFQData) = copy(lfq.data)
is_transformed(lfq::LFQData) = lfq.config.is_response_transformed

function Base.show(io::IO, lfq::LFQData)
    print(io, "LFQData: ", nrow(lfq.data), " rows, response `", response(lfq), "`, hierarchy ",
          join(hierarchy_keys(lfq), " > "), ", factors ", join(factor_keys(lfq), ", "))
end

"Sorted sample names of `lfq`, R's `sort(unique(sample), method = \"radix\")`."
samples(lfq::LFQData) = sort(unique(string.(lfq.data[!, sample_name(lfq)])))
