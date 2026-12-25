"""
    Limpa

Port of the R package limpa 1.4.2 (Mengbo Li, Pedro Baldoni and Gordon Smyth, GPL ≥ 2): quantification and
differential expression of proteins from peptide intensities with missing values. A detection probability curve (DPC)
describes how the chance of observing a peptide grows with its log-intensity; `dpc_quant` estimates protein values and
their standard errors from observed and missing values, `dpc_de` fits linear models that use these standard errors.

Functions keep limpa's names in snake_case (`dpcQuant` is `dpc_quant`) and reproduce R's numbers. Rows are peptides or
proteins, columns are samples; missing values are NaN in matrices.

Where the port differs from limpa 1.4.2:

- `dpc_quant` keeps annotation columns with one value per protein; limpa also keeps others by chance
- `remove_na_rows` works on an `EList`; limpa's method stops with an error
- `sim_protein_data_set` uses its argument `sigma`; limpa always takes 0.6
- the fits of `vooma_lm_fit_with_imputation` and `dpc_de` always hold their weights and variance trend, drawn by
  `plot_variance_trend`, instead of the arguments `plot`, `save.plot` and `keep.EList`
- left out: `dpcImpute` and other deprecated names, the argument `path` of the readers
"""
module Limpa

import CSV
using DataFrames
using Distributions: Binomial, Normal
using LinearAlgebra
using Logging: NullLogger, with_logger
using Random: AbstractRNG, default_rng, randperm
using Statistics: median
using ..Limma
using ..Limma: LSFit, approx_rule2, as_matrix_weights, dlogis, gauss_quad_prob_normal, gauss_quad_prob_uniform,
               leverages, log1mexp, log1pexp, logmdigamma, ls_fit, nan_matrix, numeric_gradient, design_matrix,
               p_adjust, plogis, qlogis, quantile7, r_mean, r_order, r_sum, row_means, update, vmmin

include("impute.jl")
include("ztbinom.jl")
include("dpc.jl")
include("quant.jl")
include("voomalmfit.jl")
include("filters.jl")
include("simulate.jl")
include("read.jl")
include("plots.jl")

export dpc, dpc_cn, dpc_on, dpc_legacy, estimate_dpc_intercept, observed_moments_cn, complete_moments_on
export impute_by_exp_tilt, exp_tilt_by_rows, exp_tilt_by_columns
export dpc_quant, dpc_quant_by_row, dpc_quant_hyperparam, dpc_impute_hyperparam
export peptides2proteins, peptides2protein_bfgs, peptides2protein_newton, peptides2protein_without_nas
export protein_res_var_from_complete_peptide_data
export dpc_de, vooma_lm_fit_with_imputation
export dztbinom, pztbinom, pztbinom_both_tails, fit_zt_logit
export filter_by_detection, filter_compound_proteins, filter_non_proteotypic_peptides, filter_singleton_peptides
export remove_na_rows
export sim_complete_data_cn, sim_complete_data_on, sim_protein_data_set
export elist_from_long_format, read_diann, read_fragpipe, read_maxquant, read_spectronaut, read_spectronaut_run_info
export plot_dpc, plot_ave_vs_mis, plot_mds_using_ses, plot_peptides, plot_protein, plot_variance_trend
export mds_using_ses

end
