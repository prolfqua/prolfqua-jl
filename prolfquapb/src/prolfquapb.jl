"""Read AnnData Proteomics Bridge results into Prolfqua."""
module prolfquapb

using ApbCatalog: DataCatalog, ParsedLevels, answering_sets, read_parsed_levels
using DataFrames: DataFrame, combine, groupby
using Prolfqua: AnalysisConfiguration, LFQData, response, transform_lfqdata, aggregate_lfqdata,
                build_contrast_analysis, get_contrasts, hierarchy_keys, lookup_facade

export LFQData_from_apb

include("apb_to_lfqdata.jl")
include("measurements.jl")
include("analysis.jl")

end
