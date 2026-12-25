# Methods on Prolfqua.Limma and Prolfqua.Limpa: limma, limma_voom, limpa, limpa_nested -----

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

function fit_contrasts(f::LimmaFacade, lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}})
    model = model_design(model_input(lfq, modelstr, contrasts)..., contrasts)
    y = cells(model.grid, response(lfq))
    weights = weight_cells(model.grid, f.weights)
    fit = Limma.lm_fit(y, model.X; weights)
    limma_contrasts(fit, y, weights, model; f.trend, f.robust)
end

function fit_contrasts(f::LimmaVoomFacade, lfq::LFQData, modelstr::AbstractString,
                       contrasts::Vector{Pair{String,String}})
    model = model_design(model_input(lfq, modelstr, contrasts)..., contrasts)
    y = cells(model.grid, response(lfq))
    weights = voom_weights(y, model.X, weight_cells(model.grid, f.weights), f.span)
    fit = Limma.lm_fit(y, model.X; weights)
    limma_contrasts(fit, y, weights, model; f.trend, f.robust)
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

weight_cells(grid::CellGrid, column::Union{Nothing,String}) = column === nothing ? nothing : cells(grid, column)

"""
Precision weights of R prolfqua's `limma_voom`: 1 / variance at the fitted value of each cell, from the lowess trend of
the square-root residual standard deviation against the mean, times the given `weights`. Unlike `Limma.vooma` it takes
missing values; features without residual degrees of freedom do not enter the trend.
"""
function voom_weights(y::Matrix{Float64}, X::Matrix{Float64}, weights::Union{Nothing,Matrix{Float64}}, span::Float64)
    fit = Limma.lm_fit(y, X; weights)
    level = something(fit.Amean)
    root_sigma = sqrt.(fit.sigma)
    known = isfinite.(root_sigma) .& isfinite.(level)
    count(known) < 2 && throw(ArgumentError("limma_voom needs features with residual degrees of freedom"))
    trend = Limma.lowess(level[known], root_sigma[known]; f = span)
    # an empty group has no coefficient; with 0 the fitted values of the observed samples are still right
    fitted = replace(fit.coefficients, NaN => 0.0) * X'
    precision = 1 ./ Limma.approx_rule2(trend.x, trend.y, fitted; ordered = true) .^ 4
    weights === nothing ? precision : precision .* weights
end

"""
Moderated contrasts of a limma fit (R prolfqua's `ContrastsLimma`): estimates and unscaled standard deviations from each
feature's own observations, `Limma.ebayes` for the variances. Features without residual variance stay out of the prior;
when no feature has any variance, the tests are unmoderated.
"""
function limma_contrasts(fit::Limma.MArrayLM, y::Matrix{Float64}, weights::Union{Nothing,Matrix{Float64}}, model;
                         trend::Bool, robust::Bool)
    own = own_contrasts(y, model.X, weights === nothing ? ones(size(y)) : weights, model.linfct)
    n = length(model.contrasts)
    estimate, unscaled = own.estimate[:, 1:n], own.stdev_unscaled[:, 1:n]
    level = something(fit.Amean)
    zero = zero_variance.(fit.sigma, level)
    sigma, df = fit.sigma, fit.df_residual
    if any(.!zero .& .!isnan.(fit.sigma))
        moderated = Limma.ebayes(Limma.MArrayLM(coefficients = estimate, stdev_unscaled = unscaled,
                                                sigma = ifelse.(zero, NaN, fit.sigma),
                                                df_residual = ifelse.(zero, 0.0, fit.df_residual), Amean = level);
                                 trend, robust)
        sigma, df = sqrt.(something(moderated.s2_post)), something(moderated.df_total)
    end
    se = sigma .* unscaled
    statistic = estimate ./ se
    margin = t_quantile.(0.95, df) .* se
    result = repeat(model.grid.keys, n)
    result[!, "contrast"] = repeat(model.contrasts; inner = size(y, 1))
    for (name, values) in ["estimate" => estimate, "std.error.unmoderated" => fit.sigma .* unscaled,
                           "df.unmoderated" => repeat(fit.df_residual, 1, n), "std.error" => se,
                           "statistic" => statistic, "p.value" => two_sided_p.(statistic, df),
                           "sigma" => repeat(sigma, 1, n), "df" => repeat(df, 1, n),
                           "conf.low" => estimate .- margin, "conf.high" => estimate .+ margin,
                           "avg_abundance" => own.estimate[:, (n+1):end]]
        result[!, name] = vec(values)
    end
    na_zero_variance!(result, repeat(zero, n), names(model.grid.keys))
    result = select(adjust_p_values(result), names(model.grid.keys), "contrast", "estimate", "FDR", :)
    result[!, "estimate_type"] .= "observed"
    result
end

"""
The linear functions `linfct` of each feature's coefficients, features × functions, with their unscaled standard
deviations; NaN where the observed samples (finite value, positive weight) do not determine them.
"""
function own_contrasts(y::Matrix{Float64}, X::Matrix{Float64}, weights::Matrix{Float64}, linfct::Matrix{Float64})
    estimate = fill(NaN, size(y, 1), size(linfct, 1))
    stdev_unscaled = copy(estimate)
    for i in axes(y, 1)
        used = [isfinite(y[i, j]) && isfinite(weights[i, j]) && weights[i, j] > 0 for j in axes(y, 2)]
        any(used) || continue
        fit = feature_fit(X[used, :], y[i, used], weights[i, used])
        for k in findall(estimable(linfct, fit))
            l = linfct[k, :]
            estimate[i, k] = dot(l, fit.coefficients)
            stdev_unscaled[i, k] = sqrt(dot(l, fit.cov_unscaled, l))
        end
    end
    (estimate = estimate, stdev_unscaled = stdev_unscaled)
end

register_facade("limma", (lfq; weights = nr_children_col(lfq), trend = false, robust = false) ->
                             LimmaFacade(weights, trend, robust);
                params = (weights = "nr_children_col(lfqdata)", trend = false, robust = false))
register_facade("limma_voom", (lfq; weights = nr_children_col(lfq), span = 0.5, trend = false, robust = false) ->
                                  LimmaVoomFacade(weights, span, trend, robust);
                params = (weights = "nr_children_col(lfqdata)", span = 0.5, trend = false, robust = false))
for (name, nested) in ["limpa" => false, "limpa_nested" => true]
    register_facade(name, (lfq; span = nothing, trend = false, robust = false) -> LimpaFacade(nested, span, trend, robust);
                    params = (span = nothing, trend = false, robust = false))
end
