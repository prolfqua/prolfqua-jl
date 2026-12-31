# Wald contrasts and their empirical-Bayes moderation -----

"Wald test of one linear function of the coefficients of `fit`; NaN where the fit does not determine it."
struct WaldTest
    fit::FeatureFit
    estimate::Float64
    std_error::Float64
    variance_unscaled::Float64
    statistic::Float64
    p_value::Float64
    conf_low::Float64
    conf_high::Float64
    lod_variance::Float64
end

"The variance `l'Cl` of a linear function `l`, from the coefficients with a weight in `l` only; 0 without a covariance."
function function_variance(l::Vector{Float64}, C::Matrix{Float64})
    used = findall(v -> abs(v) > sqrt(eps()), l)
    dot(l[used], C[used, used] * l[used])
end
function_variance(::Vector{Float64}, ::Nothing) = 0.0

"""
Which rows of `linfct` are contrasts (the first half; the second half are average abundances) that do not depend on any
observed value, from the change of the coefficients per unit of each observed value.
"""
function without_observed(linfct::Matrix{Float64}, change::Matrix{Float64})
    effect = linfct * change
    [k <= size(linfct, 1) ÷ 2 && all(v -> abs(v) <= sqrt(eps()), view(effect, k, :)) for k in axes(linfct, 1)]
end

"""
Wald tests of the rows of `linfct`, the first half of them contrasts and the second half their average abundances. No
test for functions the fit cannot estimate, without residual degrees of freedom, and for contrasts that do not depend on
any observed value because all values behind them were entered.
"""
function wald_tests(linfct::Matrix{Float64}, fit::FeatureFit; confint::Float64 = 0.95)
    known = estimable(linfct, fit)
    fit.sensitivity === nothing || (known .&= .!without_observed(linfct, fit.sensitivity))
    tested = fit.df_residual > 0
    q = tested ? t_quantile(confint, fit.df_residual) : NaN
    map(axes(linfct, 1)) do k
        l = linfct[k, :]
        estimate = known[k] ? dot(l, fit.coefficients) : NaN
        unscaled = known[k] && tested ? dot(l, fit.cov_unscaled * l) : NaN
        se = sqrt(fit.scale * unscaled)
        t = estimate / se
        WaldTest(fit, estimate, se, unscaled, t, two_sided_p(t, fit.df_residual), estimate - q * se, estimate + q * se,
                 function_variance(l, fit.lod_covariance))
    end
end

"The tests of feature `i`; `functions(design)` are the linear functions a design expresses."
feature_tests(fitted::FittedFeatures, i::Int, functions) =
    wald_tests(functions(something(fitted.designs[i])).linfct, something(fitted.fits[i]))

"""
Wald tests of `contrasts` per fitted feature (R's `ContrastsMatrixLM`): one row per feature and contrast its design
expresses, with `avg_abundance`, the residual `sigma` and `df`, and NaN statistics where the contrast is not
estimable or the residual variance is zero.
"""
function wald_contrasts(fitted, contrasts::Vector{Pair{String,String}}; keep_zero::Bool = false)
    known = IdDict{SampleDesign,@NamedTuple{names::Vector{String}, linfct::Matrix{Float64}}}()
    functions(design::SampleDesign) =
        get!(() -> contrast_linfct(design.design, fitted.predictors, contrasts), known, design)
    feature_row = Int[]
    contrast = String[]
    tests = WaldTest[]
    avg_abundance = Float64[]
    for (i, design) in enumerate(fitted.designs)
        design === nothing && continue
        own = feature_tests(fitted, i, functions)
        n = length(own) ÷ 2
        append!(feature_row, fill(i, n))
        append!(contrast, functions(design).names[1:n])
        append!(tests, own[1:n])
        append!(avg_abundance, [t.estimate for t in own[(n+1):end]])
    end
    result = fitted.keys[feature_row, :]
    result[!, "contrast"] = contrast
    result[!, "estimate"] = [t.estimate for t in tests]
    result[!, "avg_abundance"] = avg_abundance
    result[!, "sigma"] = [t.fit.sigma for t in tests]
    result[!, "df"] = [t.fit.df_residual for t in tests]
    result[!, "std.error"] = [t.std_error for t in tests]
    keep_zero && (result[!, "variance.unscaled"] = [t.variance_unscaled for t in tests])
    result[!, "statistic"] = [t.statistic for t in tests]
    result[!, "p.value"] = [t.p_value for t in tests]
    result[!, "conf.low"] = [t.conf_low for t in tests]
    result[!, "conf.high"] = [t.conf_high for t in tests]
    result[!, "lod.variance"] = [t.lod_variance for t in tests]
    result[!, "sigma_borrowed"] = [t.fit.sigma_borrowed for t in tests]
    result[!, "lod_weight_sum"] = [t.fit.lod_weight_sum for t in tests]
    result[!, "estimate_type"] = [t.fit.lod_imputed ? "lod_imputed" : "observed" for t in tests]
    keep_zero ? result : na_zero_variance!(result, zero_variance.(result.sigma, avg_abundance), names(fitted.keys))
end

"A residual standard deviation that is rounding noise at this response `level` (R's `.zero_residual_variance`)."
zero_variance(sigma::Float64, level::Float64) =
    !isnan(sigma) && sigma <= sqrt(eps()) * max(1, isnan(level) ? 0.0 : abs(level))

"The tests of the rows `zero`, which have no residual variance, become NaN, with one warning (R's `.na_zero_variance`)."
function na_zero_variance!(result::DataFrame, zero::AbstractVector{Bool}, keys::Vector{String})
    any(zero) || return result
    for c in intersect(["sigma", "std.error", "std.error.unmoderated", "statistic", "p.value", "conf.low", "conf.high"],
                       names(result))
        result[zero, c] .= NaN
    end
    ids = key_ids(result[zero, :], keys)
    @warn "$(length(ids)) features with zero residual variance, e.g. $(examples(ids)): test statistics set to NA."
    result
end

"""
    adjust_p_values(df; column = "p.value", group_by_col = "contrast", newname = "FDR")

A copy of `df` with the Benjamini-Hochberg adjustment of `column` within each group of `group_by_col`; missing p-values
stay missing and do not count.
"""
function adjust_p_values(df::DataFrame; column::String = "p.value", group_by_col::String = "contrast",
                         newname::String = "FDR")
    result = copy(df)
    result[!, newname] = Vector{Union{Missing,Float64}}(missing, nrow(df))
    for g in groupby(result, group_by_col)
        g[:, newname] = to_missing.(p_adjust(to_nan.(g[!, column])))
    end
    result
end

"""
Empirical-Bayes moderation of Wald contrasts per contrast (R's `ContrastsModerated`): residual variances squeezed
with `squeeze_var`, standard errors rescaled to the posterior variance, df increased by the prior df. The variance from
the unknown level of values entered at the limit of detection is not a residual variance and is not rescaled; a borrowed
sigma has no degrees of freedom of its own and stays out of the prior.
"""
function moderate_contrasts(result::DataFrame; confint::Float64 = 0.95, binomial_bound::Bool = false,
                            moderation = (sigma, df, g) -> squeeze_var(sigma .^ 2, df))
    result = copy(result)
    for c in ["std.error.moderated", "statistic.moderated", "df.moderated", "p.value.moderated", "conf.low.moderated",
              "conf.high.moderated", "sigma.moderated"]
        result[!, c] = fill(NaN, nrow(result))
    end
    for g in groupby(result, "contrast")
        sigma = g.sigma
        df = ifelse.(g.sigma_borrowed, 0.0, g.df)
        lod_variance = g[!, "lod.variance"]
        if all(isnan, sigma)
            var_post = fill(NaN, nrow(g))
            df_prior = NaN
        else
            sq = moderation(sigma, df, g)
            var_post = sq.var_post
            df_prior = sq.df_prior
            isinf(df_prior) && (df_prior = mean(filter(!isnan, df)) * count(!isnan, sigma) / 10)
        end
        df_total = df .+ df_prior
        if binomial_bound
            bounded = var_post .< 1
            df_total[bounded] .= Inf
            var_post[bounded] .= 1
        end
        se = if "variance.unscaled" in names(g)
            # The detection GLM can fit perfectly. Recovering this variance as se²/sigma² would give 0/0.
            sqrt.(g[!, "variance.unscaled"] .* var_post)
        else
            sqrt.((g[!, "std.error"] .^ 2 .- lod_variance) .* var_post ./ sigma .^ 2 .+ lod_variance)
        end
        t = g.estimate ./ se
        q = [t_quantile(confint, d) for d in df_total]
        g[:, "std.error.moderated"] = se
        g[:, "statistic.moderated"] = t
        g[:, "df.moderated"] = df_total
        g[:, "p.value.moderated"] = two_sided_p.(t, df_total)
        g[:, "conf.low.moderated"] = g.estimate .- q .* se
        g[:, "conf.high.moderated"] = g.estimate .+ q .* se
        g[:, "sigma.moderated"] = sqrt.(var_post)
    end
    out = select(result, names(result)[1:findfirst(==("contrast"), names(result))::Int],
                 "estimate", "avg_abundance",
                 "std.error" => "std.error.unmoderated", "df" => "df.unmoderated", "lod_weight_sum",
                 "std.error.moderated" => "std.error", "statistic.moderated" => "statistic",
                 "df.moderated" => "df", "p.value.moderated" => "p.value",
                 "conf.low.moderated" => "conf.low", "conf.high.moderated" => "conf.high",
                 "sigma.moderated" => "sigma", "estimate_type")
    adjust_p_values(out)
end
