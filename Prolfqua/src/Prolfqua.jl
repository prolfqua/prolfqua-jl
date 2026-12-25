"""
    Prolfqua

Julia port of the R package prolfqua: label-free quantification data, transformations, aggregation and
differential-expression contrasts. Results reproduce R prolfqua's columns and numbers.
"""
module Prolfqua

using DataFrames
using Distributions: TDist, ccdf, quantile
using LinearAlgebra
using Statistics: mean, median
import StatsModels

include("limma/Limma.jl")
using .Limma: contrast_names, eval_contrast_expression, ls_fit, p_adjust, qr_rank_columns, squeeze_var,
              tokenize_contrast
include("limpa/Limpa.jl")

include("utils.jl")
include("config.jl")
include("formula.jl")
include("checks.jl")
include("cell_grid.jl")
include("transform.jl")
include("aggregate.jl")
include("design.jl")
include("lmfit.jl")
include("contrasts.jl")
include("facades.jl")
include("limma_facades.jl")

export AnalysisConfiguration, LFQData
export response, hierarchy_keys, relevant_hierarchy_keys, factor_keys, sample_name, file_name, nr_children_col
export data_long, is_transformed
export transform_lfqdata, aggregate_lfqdata
export squeeze_var, adjust_p_values
export build_contrast_analysis, get_contrasts, get_missing, register_facade, list_facades

end
