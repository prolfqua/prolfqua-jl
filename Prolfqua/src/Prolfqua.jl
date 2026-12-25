"""
    Prolfqua

Julia port of the R package prolfqua: label-free quantification data, transformations, aggregation and
differential-expression contrasts. Results reproduce R prolfqua's columns and numbers.
"""
module Prolfqua

using DataFrames
using Distributions: Normal, TDist, ccdf, cdf, logcdf, logpdf, pdf, quantile
using LinearAlgebra
using Statistics: mean, median
import StatsModels

include("limma/Limma.jl")
using .Limma: contrast_names, eval_contrast_expression, log1pexp, ls_fit, p_adjust, plogis, qlogis, qr_rank_columns,
              quantile7, r_mean, r_sum, squeeze_var, tokenize_contrast, vmmin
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
include("lod.jl")
include("detection.jl")
include("lm_impute.jl")
include("limma_facades.jl")

export AnalysisConfiguration, LFQData
export response, hierarchy_keys, relevant_hierarchy_keys, factor_keys, sample_name, file_name, nr_children_col
export data_long, is_transformed
export transform_lfqdata, aggregate_lfqdata
export squeeze_var, adjust_p_values
export build_contrast_analysis, get_contrasts, get_missing, register_facade, list_facades

end
