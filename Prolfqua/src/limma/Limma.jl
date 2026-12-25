"""
    Limma

Port of the R package limma 3.68.5 (Gordon Smyth and co-authors, GPL ≥ 2): linear models fitted to each row of an
expression matrix, contrasts, empirical-Bayes moderated t- and F-statistics, TREAT, and voom/vooma precision weights.
Functions keep limma's names in snake_case (`lmFit` is `lm_fit`, `eBayes` is `ebayes`, `topTable` is `top_table`)
and reproduce R's numbers to rounding.

Rows are features (genes, proteins), columns are samples. Missing values are NaN in matrices and `missing` in
returned DataFrames.
"""
module Limma

using DataFrames: DataFrame
using Distributions: Chisq, FDist, Gamma, Normal, TDist, ccdf, cdf, cquantile, invlogccdf, invlogcdf, logccdf,
                     logcdf, pdf, quantile
using LinearAlgebra
using SpecialFunctions: loggamma, polygamma, trigamma
using Statistics: median

include("rbase.jl")
include("optim.jl")
include("splines.jl")
include("smoothers.jl")
include("squeeze.jl")
include("lmfit.jl")
include("blocks.jl")
include("contrasts.jl")
include("ebayes.jl")
include("toptable.jl")
include("voom.jl")

export MArrayLM, EList, ContrastMatrix
export duplicate_correlation, array_weights
export lm_fit, make_contrasts, contrasts_fit, ebayes, treat, top_table, top_treat, decide_tests
export voom, vooma, remove_batch_effect
export squeeze_var, fit_fdist, fit_fdist_robustly, fit_fdist_unequal_df1, p_adjust
export lowess, weighted_lowess, loess_fit, choose_lowess_span

end
