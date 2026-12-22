# Empirical-Bayes statistics: limma's eBayes (.ebayes, tmixture.matrix, tmixture.vector), the moderated F-statistic
# of classifyTestsF(fstat.only = TRUE), and treat.

"""
    ebayes(fit; proportion = 0.01, stdev_coef_lim = (0.1, 4), trend = false, span = nothing, robust = false,
           winsor_tail_p = (0.05, 0.1), legacy = nothing) -> MArrayLM

limma's `eBayes`: moderated t-statistics, p-values, log-odds of differential expression (B) and the moderated
F-statistic. `trend = true` lets the prior variance follow `Amean` (or pass a covariate vector); `robust = true`
protects the prior against outlier variances. `legacy` chooses the hyperparameter estimator (default: by whether the
residual df are equal).
"""
function ebayes(fit::MArrayLM; proportion::Real = 0.01, stdev_coef_lim = (0.1, 4.0), trend = false, span = nothing,
                robust::Bool = false, winsor_tail_p = (0.05, 0.1), legacy::Union{Nothing,Bool} = nothing)
    coefficients = fit.coefficients
    stdev_unscaled = fit.stdev_unscaled
    df_residual = fit.df_residual
    maximum(df_residual) == 0 && throw(ArgumentError("No residual degrees of freedom in linear model fits"))
    any(isfinite, fit.sigma) || throw(ArgumentError("No finite residual standard deviations"))
    covariate = if trend isa Bool
        trend && fit.Amean === nothing && throw(ArgumentError("Need Amean component in fit to estimate trend"))
        trend ? fit.Amean : nothing
    else
        length(trend) == length(fit.sigma) || throw(ArgumentError(
            "If trend is numeric then it should have length equal to the number of genes"))
        Float64.(trend)
    end

    sv = squeeze_var(fit.sigma .^ 2, df_residual; covariate, span, robust, winsor_tail_p, legacy)
    s2_post = sv.var_post
    t = coefficients ./ stdev_unscaled ./ sqrt.(s2_post)
    df_total = min.(df_residual .+ sv.df_prior, r_sum(filter(!isnan, df_residual)))
    p_value = 2 .* pt_lower.(-abs.(t), df_total)

    var_prior_lim = [stdev_coef_lim...] .^ 2 ./ median(sv.var_prior isa Real ? [sv.var_prior] : sv.var_prior)
    var_prior = tmixture_matrix(t, stdev_unscaled, df_total, proportion, var_prior_lim)
    if any(isnan, var_prior)
        failed = findall(isnan, var_prior)
        default = 1 ./ sv.var_prior
        var_prior[failed] = default isa Real ? fill(default, length(failed)) : default[1:length(failed)]
        @warn "Estimation of var.prior failed - set to default value"
    end
    r = (stdev_unscaled .^ 2 .+ var_prior') ./ stdev_unscaled .^ 2
    t2 = t .^ 2
    infdf = sv.df_prior isa Real ? fill(sv.df_prior > 1e6, length(df_total)) : sv.df_prior .> 1e6
    kernel = similar(t)
    for j in axes(t, 2), i in axes(t, 1)
        kernel[i, j] = infdf[i] ? t2[i, j] * (1 - 1 / r[i, j]) / 2 :
                       (1 + df_total[i]) / 2 * log((t2[i, j] + df_total[i]) / (t2[i, j] / r[i, j] + df_total[i]))
    end
    lods = log(proportion / (1 - proportion)) .- log.(r) ./ 2 .+ kernel

    F = F_p_value = nothing
    if fit.design !== nothing && is_fullrank(fit.design)
        F, df1, df2 = fstat(t, fit.cov_coefficients, sv.df_prior .+ df_residual)
        F_p_value = pf_upper.(F, df1, df2)
    end
    update(fit; df_prior = sv.df_prior, s2_prior = sv.var_prior, var_prior = var_prior,
           proportion = Float64(proportion),
           s2_post = s2_post, t = t, df_total = df_total, p_value = p_value, lods = lods, F = F, F_p_value = F_p_value)
end

"limma's `tmixture.matrix`: prior variance of the coefficients of differentially expressed features."
function tmixture_matrix(tstat::Matrix{Float64}, stdev_unscaled::Matrix{Float64}, df::Vector{Float64},
                         proportion::Real, v0_lim)
    [tmixture_vector(tstat[:, j], stdev_unscaled[:, j], df, proportion, v0_lim) for j in axes(tstat, 2)]
end

function tmixture_vector(tstat::Vector{Float64}, stdev_unscaled::Vector{Float64}, df::Vector{Float64},
                         proportion::Real, v0_lim)
    o = .!isnan.(tstat)
    tstat = tstat[o]
    stdev_unscaled = stdev_unscaled[o]
    df = df[o]
    ngenes = length(tstat)
    ntarget = ceil(Int, proportion / 2 * ngenes)
    ntarget < 1 && return NaN
    p = max(ntarget / ngenes, proportion)
    tstat = abs.(tstat)
    max_df = maximum(df)
    i = df .< max_df
    if any(i)
        tail_p = pt_upper_log.(tstat[i], df[i])
        tstat[i] = qt_upper_log.(tail_p, max_df)
    end
    o = r_order(tstat; decreasing = true)[1:ntarget]
    tstat = tstat[o]
    v1 = stdev_unscaled[o] .^ 2
    p0 = 2 .* pt_upper.(tstat, max_df)
    ptarget = (((1:ntarget) .- 0.5) ./ ngenes .- (1 - p) .* p0) ./ p
    v0 = zeros(ntarget)
    pos = ptarget .> p0
    if any(pos)
        qtarget = qt_upper.(ptarget[pos] ./ 2, max_df)
        v0[pos] = v1[pos] .* ((tstat[pos] ./ qtarget) .^ 2 .- 1)
    end
    v0_lim === nothing || (v0 = min.(max.(v0, v0_lim[1]), v0_lim[2]))
    r_mean(v0)
end

"""
Moderated F-statistic of all columns of `t` (limma's `classifyTestsF(fstat.only = TRUE)`): returns `(F, df1, df2)`.
"""
function fstat(t::Matrix{Float64}, cov_coefficients, df)
    ntests = size(t, 2)
    ntests == 1 && return vec(t .^ 2), 1, df
    if cov_coefficients === nothing
        r = ntests
        Q = Matrix{Float64}(I, r, r) ./ sqrt(r)
    else
        cov = copy(cov_coefficients)
        d = diagind(cov)
        cov[d[cov[d].==0]] .= 1
        E = eigen(Symmetric(cov2cor(cov)))
        values = reverse(E.values)
        vectors = E.vectors[:, end:-1:1]
        r = count(values ./ values[1] .> 1e-8)
        Q = vectors[:, 1:r] .* (1 ./ sqrt.(values[1:r]))' ./ sqrt(r)
    end
    vec(sum((t * Q) .^ 2; dims = 2)), r, df
end

"""
    treat(fit; fc = 1.2, lfc = nothing, trend = false, robust = false, winsor_tail_p = (0.05, 0.1), legacy = nothing,
          upshot = false) -> MArrayLM

limma's `treat`: moderated t-statistics and p-values for testing that the absolute log-fold-change exceeds `lfc`
(default `log2(fc)`).
"""
function treat(fit::MArrayLM; fc::Real = 1.2, lfc = nothing, trend::Bool = false, robust::Bool = false,
               winsor_tail_p = (0.05, 0.1), legacy::Union{Nothing,Bool} = nothing, upshot::Bool = false)
    coefficients = fit.coefficients
    stdev_unscaled = fit.stdev_unscaled
    df_residual = fit.df_residual
    maximum(df_residual) == 0 && throw(ArgumentError("No residual degrees of freedom in linear model fits"))
    any(isfinite, fit.sigma) || throw(ArgumentError("No finite residual standard deviations"))
    trend && fit.Amean === nothing && throw(ArgumentError("Need Amean component in fit to estimate trend"))
    sv = squeeze_var(fit.sigma .^ 2, df_residual; covariate = trend ? fit.Amean : nothing, robust, winsor_tail_p,
                     legacy)
    df_total = min.(df_residual .+ sv.df_prior, r_sum(filter(!isnan, df_residual)))
    lfc = abs(lfc === nothing ? log2(fc) : Float64(lfc))
    treat_lfc = lfc
    acoef = abs.(coefficients)
    se = stdev_unscaled .* sqrt.(sv.var_post)
    if upshot && lfc > 0
        gq = gauss_quad_prob_uniform(16; l = -lfc, u = lfc)
        p = zeros(size(coefficients))
        for i in 9:16
            p .+= gq.weights[i] .* (pt_upper.((acoef .- gq.nodes[i]) ./ se, df_total) .+
                                    pt_upper.((acoef .+ gq.nodes[i]) ./ se, df_total))
        end
        p_value = 2 .* p
        lfc /= 2
        tstat_right = max.((acoef .- lfc) ./ se, 0.0)
    else
        tstat_right = (acoef .- lfc) ./ se
        p_value = pt_upper.(tstat_right, df_total) .+ pt_upper.((acoef .+ lfc) ./ se, df_total)
        tstat_right = max.(tstat_right, 0.0)
    end
    coef0 = replace(coefficients, NaN => 0.0)
    t = zeros(size(coefficients))
    up = coef0 .> lfc
    down = coef0 .< -lfc
    t[up] = tstat_right[up]
    t[down] = -tstat_right[down]
    update(fit; df_prior = sv.df_prior, s2_prior = sv.var_prior, s2_post = sv.var_post, df_total = df_total,
           treat_lfc = treat_lfc, t = t, p_value = p_value, lods = nothing)
end
