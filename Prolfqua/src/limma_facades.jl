# Methods on Prolfqua.Limma and Prolfqua.Limpa: limma, limma_voom, both with imputation, limpa, limpa_nested -----

"""
    LimmaFacade(weights, trend, robust)

limma's linear model of all features with moderated contrasts (R prolfqua method `"limma"`). `weights` names the
column of per-observation weights, `nothing` fits unweighted; `trend` and `robust` as in `Limma.ebayes`.
"""
struct LimmaFacade <: AbstractFacade
    weights::Union{Nothing,String}
    trend::Bool
    robust::Bool
end

"""
    LimmaVoomFacade(weights, span, trend, robust)

As `LimmaFacade`, with precision weights from the trend of the residual standard deviation against the mean, multiplied
by the `weights` column (R prolfqua method `"limma_voom"`). `span` is the smoother span of the trend.
"""
struct LimmaVoomFacade <: AbstractFacade
    weights::Union{Nothing,String}
    span::Float64
    trend::Bool
    robust::Bool
end

"""
    LimmaImputeFacade(method, lod, df_method)

`LimmaFacade` or `LimmaVoomFacade` that refits the proteins with an empty group with all their missing values at the
limit of detection (R prolfqua methods `"limma_impute"` and `"limma_voom_impute"`). A contrast that no observed value
enters, e.g. of two empty groups, is not estimated. A value with weight 0 or without weight is missing. The refits
borrow the median residual standard deviation of the other proteins, which gives no degrees of freedom to the
moderation. The unknown level of the values at the LOD adds to the variance of their contrasts.

- `lod`: limit of detection, `nothing` to estimate it
- `df_method`: `"observed"` keeps a refit's own residual degrees of freedom, at least 1; `"borrowed"` takes the median
"""
struct LimmaImputeFacade <: AbstractFacade
    method::Union{LimmaFacade,LimmaVoomFacade}
    lod::Union{Nothing,Float64}
    df_method::String
end

"""
    LimpaFacade(nested, span, trend, robust)

limpa's linear model, which counts imputed values as unobserved (R prolfqua methods `"limpa"` and `"limpa_nested"`).
Values without observed children (`nr_children` 0) are imputed ones; missing values are filled in first; the standard
errors of the limpa aggregation (`opt_se`), if there are any, predict the variance. A `nested` facade takes peptides and
aggregates them with limpa first. `span` is the smoother span of the variance trend, `nothing` for limpa's choice.
"""
struct LimpaFacade <: AbstractFacade
    nested::Bool
    span::Union{Nothing,Float64}
    trend::Bool
    robust::Bool
end

function fit_contrasts(f::Union{LimmaFacade,LimmaVoomFacade}, lfq::LFQData, modelstr::AbstractString,
                       contrasts::Vector{Pair{String,String}})
    model = model_design(model_input(lfq, modelstr, contrasts)..., contrasts)
    y = cells(model.grid, response(lfq))
    fit, weights = matrix_fit(f, y, model.X, weight_cells(model.grid, f.weights))
    limma_contrasts(fit, y, weights, model; f.trend, f.robust)
end

"The limma fit of all features and the weights it used."
matrix_fit(::LimmaFacade, y::Matrix{Float64}, X::Matrix{Float64}, weights) = Limma.lm_fit(y, X; weights), weights

function matrix_fit(f::LimmaVoomFacade, y::Matrix{Float64}, X::Matrix{Float64}, weights)
    precision = voom_weights(y, X, weights, f.span)
    Limma.lm_fit(y, X; weights = precision), precision
end

function fit_contrasts(f::LimmaImputeFacade, lfq::LFQData, modelstr::AbstractString,
                       contrasts::Vector{Pair{String,String}})
    formula, grid = model_input(lfq, modelstr, contrasts; factors = relevant_factor_keys(lfq))
    model = model_design(formula, grid, contrasts)
    data = ImputeData(grid, formula, lfq, f.method.weights)
    weighted = f.method.weights !== nothing
    fit, weights = matrix_fit(f.method, data.y, model.X, weighted ? data.w : nothing)
    # a protein without any observation is not refit: all its values would be the LOD
    refit = vec(any(isnan, fit.coefficients; dims = 2) .& any(!isnan, data.y; dims = 2))
    any(refit) || return limma_contrasts(fit, data.y, weights, model; f.method.trend, f.method.robust)

    donors = findall(.!any(isnan, fit.coefficients; dims = 2)[:, 1] .& isfinite.(fit.sigma) .&
                     .!zero_variance.(fit.sigma, something(fit.Amean)) .& (fit.df_residual .> 1))
    borrowed = lent_variance(fit.sigma[donors], fit.df_residual[donors], f.df_method)
    lod = limit_of_detection(data, f.lod)
    missing_cells = isnan.(data.y)
    lod_fit, lod_weights = matrix_fit(f.method, ifelse.(missing_cells, lod.lod, data.y), model.X,
                                      weighted ? ifelse.(missing_cells, data.typical, data.w) : nothing)
    # change of the coefficients per unit of the LOD
    shift = Limma.lm_fit(Float64.(missing_cells .& refit), model.X; weights = lod_weights).coefficients
    lod_variance = (lod.tau .* shift * permutedims(model.linfct[1:length(model.contrasts), :])) .^ 2
    lod_variance[.!refit, :] .= 0

    n_observed = vec(count(.!missing_cells; dims = 2))
    own_df = df_residual.(Ref(borrowed), n_observed .- size(model.X, 2))
    combined = Limma.MArrayLM(; fit.coefficients, fit.stdev_unscaled, sigma = ifelse.(refit, borrowed.sigma, fit.sigma),
                              df_residual = ifelse.(refit, own_df, fit.df_residual),
                              Amean = ifelse.(refit, something(lod_fit.Amean), something(fit.Amean)))
    weights = weights === nothing ? nothing : ifelse.(refit, something(lod_weights), weights)
    limma_contrasts(combined, ifelse.(missing_cells .& refit, lod.lod, data.y), weights, model; f.method.trend,
                    f.method.robust, refit, lod_variance, entered = missing_cells .& refit)
end

function fit_contrasts(f::LimpaFacade, lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}})
    formula, grid = model_input(lfq, modelstr, contrasts; nested = f.nested)
    if f.nested
        lfq = aggregate_limpa(lfq)
        grid = CellGrid(lfq, predictors(formula))
    end
    model = model_design(formula, grid, contrasts)
    y = cells(grid, response(lfq))
    n_children = cells(grid, nr_children_col(lfq))
    any(isnan.(n_children) .& .!isnan.(y)) &&
        throw(ArgumentError("limpa needs the number of children `$(nr_children_col(lfq))` of every observed value"))
    imputed = isnan.(y) .| (n_children .== 0)
    complete = any(isnan, y) ? Limpa.impute_by_exp_tilt(y) : y
    se = lfq.config.opt_se
    predictor = se === nothing ? nothing : log.(cells(grid, se) .+ 1e-6)
    fit = Limpa.vooma_lm_fit_with_imputation(complete, model.X; predictor, imputed, f.span)
    limma_contrasts(fit, complete, something(fit.elist).weights, model; f.trend, f.robust)
end

"The design of all samples and the linear functions of the contrasts, all of which the model must express."
function model_design(formula::ModelFormula, grid::CellGrid, contrasts::Vector{Pair{String,String}})
    design = something(level_design(formula, grid.annotation))
    functions = contrast_linfct(design, predictors(formula), contrasts)
    absent = setdiff(first.(contrasts), functions.names)
    isempty(absent) || throw(ArgumentError("the model `$(formula.modelstr)` has not all groups of the contrasts " *
                                           quoted(absent)))
    (grid = grid, X = model_matrix(design, grid.annotation), linfct = functions.linfct, contrasts = first.(contrasts))
end

"""
Precision weights of R prolfqua's `limma_voom`: 1 / variance at the fitted value of each cell, from the lowess trend of
the square-root residual standard deviation against the mean, times the given `weights`. Unlike `Limma.vooma` it takes
missing values; features without residual degrees of freedom or without residual variance do not enter the trend. With
fewer than two features for a trend, the given `weights`.
"""
function voom_weights(y::Matrix{Float64}, X::Matrix{Float64}, weights::Union{Nothing,Matrix{Float64}}, span::Float64)
    fit = Limma.lm_fit(y, X; weights)
    level = something(fit.Amean)
    root_sigma = sqrt.(fit.sigma)
    in_trend = isfinite.(root_sigma) .& isfinite.(level) .& .!zero_variance.(fit.sigma, level)
    count(in_trend) < 2 && return weights
    trend = Limma.lowess(level[in_trend], root_sigma[in_trend]; f = span)
    # an empty group has no coefficient; with 0 the fitted values of the observed samples are still right
    fitted = replace(fit.coefficients, NaN => 0.0) * X'
    precision = 1 ./ Limma.approx_rule2(trend.x, trend.y, fitted; ordered = true) .^ 4
    weights === nothing ? precision : precision .* weights
end

"""
Moderated contrasts of a limma fit (R prolfqua's `ContrastsLimma`): estimates and unscaled standard deviations from each
feature's own observations, `Limma.ebayes` for the variances. Features without residual variance stay out of the prior;
when no feature has any variance, the tests are unmoderated. The features `refit` with a borrowed variance add no degrees
of freedom, and their `lod_variance` (features × contrasts) is added after the moderation; `entered` are their values at
the LOD.
"""
function limma_contrasts(fit::Limma.MArrayLM, y::Matrix{Float64}, weights::Union{Nothing,Matrix{Float64}}, model;
                         trend::Bool, robust::Bool, ebayes::Bool = true, refit::AbstractVector{Bool} = falses(size(y, 1)),
                         lod_variance::Matrix{Float64} = zeros(size(y, 1), length(model.contrasts)),
                         entered::BitMatrix = falses(size(y)))
    own = own_contrasts(y, model.X, weights === nothing ? ones(size(y)) : weights, model.linfct, entered)
    n = length(model.contrasts)
    estimate, unscaled = own.estimate[:, 1:n], own.stdev_unscaled[:, 1:n]
    level = something(fit.Amean)
    zero = zero_variance.(fit.sigma, level)
    sigma, df = fit.sigma, fit.df_residual
    if ebayes && any(.!zero .& .!isnan.(fit.sigma))
        # the variance trend needs the mean of every feature: one without any observation has none and stays out
        rows = trend ? findall(isfinite, level) : collect(eachindex(level))
        moderated = Limma.ebayes(Limma.MArrayLM(coefficients = estimate[rows, :], stdev_unscaled = unscaled[rows, :],
                                                sigma = ifelse.(zero, NaN, fit.sigma)[rows],
                                                df_residual = ifelse.(zero .| refit, 0.0, fit.df_residual)[rows],
                                                Amean = level[rows]); trend, robust)
        sigma, df = fill(NaN, length(level)), fill(NaN, length(level))
        sigma[rows] = sqrt.(something(moderated.s2_post))
        df[rows] = something(moderated.df_total)
    end
    with_lod(se) = sqrt.(se .^ 2 .+ lod_variance)
    se = with_lod(sigma .* unscaled)
    statistic = estimate ./ se
    margin = t_quantile.(0.95, df) .* se
    result = repeat(model.grid.keys, n)
    result[!, "contrast"] = repeat(model.contrasts; inner = size(y, 1))
    for (name, values) in ["estimate" => estimate, "std.error.unmoderated" => with_lod(fit.sigma .* unscaled),
                           "df.unmoderated" => repeat(fit.df_residual, 1, n), "std.error" => se,
                           "statistic" => statistic, "p.value" => two_sided_p.(statistic, df),
                           "sigma" => repeat(sigma, 1, n), "df" => repeat(df, 1, n),
                           "conf.low" => estimate .- margin, "conf.high" => estimate .+ margin,
                           "avg_abundance" => own.estimate[:, (n+1):end]]
        result[!, name] = vec(values)
    end
    na_zero_variance!(result, repeat(zero, n), names(model.grid.keys))
    result = select(adjust_p_values(result), names(model.grid.keys), "contrast", "estimate", "FDR", :)
    result[!, "estimate_type"] = repeat(ifelse.(refit, "lod_imputed", "observed"), n)
    result
end

"""
The linear functions `linfct` of each feature's coefficients, features × functions, with their unscaled standard
deviations; NaN where the observed samples (finite value, positive weight) do not determine them, and for contrasts (the
first half of the functions) that depend on `entered` values only.
"""
function own_contrasts(y::Matrix{Float64}, X::Matrix{Float64}, weights::Matrix{Float64}, linfct::Matrix{Float64},
                       entered::BitMatrix)
    estimate = fill(NaN, size(y, 1), size(linfct, 1))
    stdev_unscaled = copy(estimate)
    for i in axes(y, 1)
        used = [isfinite(y[i, j]) && isfinite(weights[i, j]) && weights[i, j] > 0 for j in axes(y, 2)]
        any(used) || continue
        fit = feature_fit(X[used, :], y[i, used], weights[i, used])
        known = estimable(linfct, fit)
        if any(view(entered, i, :))
            # change of the coefficients per unit of each observed value
            units = Matrix{Float64}(I, count(used), count(used))[:, .!entered[i, used]]
            known .&= .!without_observed(linfct, ls_fit(X[used, :], units, weights[i, used]).coefficients)
        end
        for k in findall(known)
            l = linfct[k, :]
            estimate[i, k] = dot(l, fit.coefficients)
            stdev_unscaled[i, k] = sqrt(dot(l, fit.cov_unscaled, l))
        end
    end
    (estimate = estimate, stdev_unscaled = stdev_unscaled)
end

register_facade("limma", (lfq; weights = nr_children_col(lfq), trend = false, robust = false) ->
                             LimmaFacade(weights, trend, robust);
                label = "limma",
                description = "Fit linear models across features with empirical Bayes moderation.",
                params = (weights = "nr_children_col(lfqdata)", trend = false, robust = false))
register_facade("limma_voom", (lfq; weights = nr_children_col(lfq), span = 0.5, trend = false, robust = false) ->
                                  LimmaVoomFacade(weights, span, trend, robust);
                label = "limma with precision weights",
                description = "Estimate precision weights from the mean-variance trend before fitting limma.",
                params = (weights = "nr_children_col(lfqdata)", span = 0.5, trend = false, robust = false))
register_facade("limma_impute",
                (lfq; weights = nr_children_col(lfq), lod = nothing, df_method = "observed", trend = false,
                 robust = false) ->
                    LimmaImputeFacade(LimmaFacade(weights, trend, robust), checked_lod(lod),
                                      checked_option("df_method", df_method, DF_METHODS));
                label = "limma with imputation",
                description = "Use detection-limit estimates for missing groups in a moderated limma fit.",
                imputes = true,
                choices = (df_method = DF_METHODS,),
                params = (weights = "nr_children_col(lfqdata)", lod = nothing, df_method = "observed", trend = false,
                          robust = false))
register_facade("limma_voom_impute",
                (lfq; weights = nr_children_col(lfq), lod = nothing, df_method = "observed", span = 0.5, trend = false,
                 robust = false) ->
                    LimmaImputeFacade(LimmaVoomFacade(weights, span, trend, robust), checked_lod(lod),
                                      checked_option("df_method", df_method, DF_METHODS));
                label = "Weighted limma with imputation",
                description = "Combine mean-variance weights with detection-limit estimates for missing groups.",
                imputes = true,
                choices = (df_method = DF_METHODS,),
                params = (weights = "nr_children_col(lfqdata)", lod = nothing, df_method = "observed", span = 0.5,
                          trend = false, robust = false))
for (name, nested, label, description) in [
    ("limpa", false, "limpa", "Fit a detection probability curve to account for missing intensities."),
    ("limpa_nested", true, "limpa from peptides",
     "Use peptide detection probabilities to estimate protein abundances and contrasts."),
]
    register_facade(name, (lfq; span = nothing, trend = false, robust = false) -> LimpaFacade(nested, span, trend, robust);
                    label, description, needs = nested ? "nested" : "aggregated",
                    params = (span = nothing, trend = false, robust = false))
end
