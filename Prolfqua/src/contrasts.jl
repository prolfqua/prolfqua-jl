# Wald contrasts and their empirical-Bayes moderation -----

const CONTRAST_COLUMNS = ["estimate", "avg_abundance", "sigma", "df", "std.error", "statistic", "p.value",
                          "conf.low", "conf.high"]

"""
Wald tests of `contrasts` per fitted feature (R's `ContrastsMatrixLM`): one row per feature and contrast its design
expresses, with `avg_abundance`, the residual `sigma` and `df`, and NaN statistics where the contrast is not
estimable or the residual variance is zero.
"""
function wald_contrasts(fitted, contrasts::Vector{Pair{String,String}}; confint::Float64 = 0.95)
    linfcts = Dict{String,Any}()
    rows = Dict{String,Vector}(c => Float64[] for c in CONTRAST_COLUMNS)
    feature_row = Int[]
    contrast = String[]
    for (i, entry) in enumerate(fitted.fits)
        entry === nothing && continue
        fit, key = entry
        L = get!(linfcts, key) do
            contrast_linfct(fitted.designs[key].design, fitted.predictors, contrasts)
        end
        n = length(L.names) ÷ 2
        ok = estimable(L.linfct, fit)
        estimate = L.linfct * fit.coefficients
        se = [sqrt(fit.scale * dot(L.linfct[k, :], fit.cov_unscaled * L.linfct[k, :])) for k in 1:2n]
        tested = fit.df_residual > 0
        q = tested ? t_quantile(confint, fit.df_residual) : NaN
        for k in 1:n
            e = ok[k] ? estimate[k] : NaN
            s = (ok[k] && tested) ? se[k] : NaN
            t = e / s
            push!(feature_row, i)
            push!(contrast, L.names[k])
            push!(rows["estimate"], e)
            push!(rows["avg_abundance"], ok[n+k] ? estimate[n+k] : NaN)
            push!(rows["sigma"], fit.sigma)
            push!(rows["df"], fit.df_residual)
            push!(rows["std.error"], s)
            push!(rows["statistic"], t)
            push!(rows["p.value"], two_sided_p(t, fit.df_residual))
            push!(rows["conf.low"], e - q * s)
            push!(rows["conf.high"], e + q * s)
        end
    end
    result = fitted.keys[feature_row, :]
    result[!, "contrast"] = contrast
    for c in CONTRAST_COLUMNS
        result[!, c] = Float64.(rows[c])
    end
    na_zero_variance!(result, zero_variance.(result.sigma, result.avg_abundance), names(fitted.keys))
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
with `squeeze_var`, standard errors rescaled to the posterior variance, df increased by the prior df.
"""
function moderate_contrasts(result::DataFrame; confint::Float64 = 0.95)
    result = copy(result)
    for c in ["std.error.moderated", "statistic.moderated", "df.moderated", "p.value.moderated", "conf.low.moderated",
              "conf.high.moderated", "sigma.moderated"]
        result[!, c] = fill(NaN, nrow(result))
    end
    for g in groupby(result, "contrast")
        sigma = g.sigma
        df = g.df
        if all(isnan, sigma)
            var_post = fill(NaN, nrow(g))
            df_prior = NaN
        else
            sq = squeeze_var(sigma .^ 2, df)
            var_post = sq.var_post
            df_prior = sq.df_prior
            isinf(df_prior) && (df_prior = mean(filter(!isnan, df)) * count(!isnan, sigma) / 10)
        end
        se = sqrt.(g[!, "std.error"] .^ 2 .* var_post ./ sigma .^ 2)
        t = g.estimate ./ se
        df_total = df .+ df_prior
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
                 "std.error" => "std.error.unmoderated", "df" => "df.unmoderated",
                 "std.error.moderated" => "std.error", "statistic.moderated" => "statistic",
                 "df.moderated" => "df", "p.value.moderated" => "p.value",
                 "conf.low.moderated" => "conf.low", "conf.high.moderated" => "conf.high",
                 "sigma.moderated" => "sigma")
    adjust_p_values(out)
end
