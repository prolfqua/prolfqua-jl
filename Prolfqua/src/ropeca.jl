# ROPECA and the correlation-adjusted median peptide z-score.
using Distributions: Beta, cquantile, logccdf, invlogccdf
using SpecialFunctions: loggamma

struct RopecaFacade <: AbstractFacade
    correlated::Bool
end

function peptide_correlation(fitted, y, keys)
    n = size(y, 2)
    shared, total = 0.0, 0.0
    for group in groupby(fitted.keys, keys)
        nrow(group) < 2 && continue
        residuals, projection = zeros(n), zeros(n, n)
        pairs, expected, ss, df = 0.0, 0.0, 0.0, 0.0
        for i in parentindices(group)[1]
            fit = fitted.fits[i]
            isnothing(fit) && continue
            design = something(fitted.designs[i])
            keep = .!isnan.(y[i, design.samples])
            index, X = design.samples[keep], design.X[keep, :]
            r = y[i, index] .- X * fit.coefficients
            P = I - X * fit.cov_unscaled * X'
            # Every new peptide contributes one cross-product with each preceding peptide.
            pairs += dot(r, residuals[index])
            expected += dot(P, projection[index, index])
            residuals[index] .+= r
            projection[index, index] .+= P
            ss += sum(abs2, r)
            df += tr(P)
        end
        # Disjoint residual subspaces have zero overlap. Rounding noise in their trace
        # must not become the denominator of a protein's covariance estimate.
        if expected > sqrt(eps()) && df > 0
            shared += pairs / expected
            total += ss / df
        end
    end
    total > 0 || throw(ArgumentError("ROPECA V2 needs proteins with multiple fitted peptides."))
    clamp(shared / total, 0.0, 0.95)
end

# Survival of the average of the two middle order statistics, on R's 0.02 grid.
function even_median_logsf(k, index)
    u = 0.02 * index
    upper = cdf(Beta(k + 1, k), ccdf(Normal(), u))
    logc = loggamma(2k + 1) - loggamma(k) - loggamma(k + 1)
    integral = 0.0
    for i in -1000:2index
        a = i * 0.01
        logdensity = logc + (k - 1) * logcdf(Normal(), a) + k * logccdf(Normal(), 2u - a) + logpdf(Normal(), a)
        integral += (i == -1000 || i == 2index ? 0.5 : 1.0) * exp(logdensity)
    end
    log(upper + 0.01 * integral)
end

function median_tail(u, n, cache)
    k = (n + 1) ÷ 2
    isodd(n) && return cdf(Beta(k, k), ccdf(Normal(), u))
    at(i) = get!(() -> even_median_logsf(k, i), cache, (k, i))
    x = clamp(50u, -400, 400)
    i = min(399, floor(Int, x))
    exp((1 - (x - i)) * at(i) + (x - i) * at(i + 1))
end

function correlated_median(rho)
    eigenrule = eigen(SymTridiagonal(zeros(40), sqrt.(1:39)))
    shifts = sqrt(rho) .* eigenrule.values
    weights = eigenrule.vectors[1, :] .^ 2
    cache = Dict{Tuple{Int,Int},Float64}()
    function test(z)
        center = median(z)
        u = (abs(center) .- shifts) ./ sqrt(1 - rho)
        p = min(1.0, 2 * dot(weights, median_tail.(u, length(z), Ref(cache))))
        sign(center) * cquantile(Normal(), p / 2), p, Inf
    end
end

function signed_median(group)
    scaled = ifelse.(group.estimate .> 0, 1.0, -1.0) .* (1 .- group[!, "p.value"])
    df = count(!isnan, scaled)
    shape = (min(10, df) + 1) / 2
    p = cdf(Beta(shape, shape), 1 - abs(nanmedian(scaled)))
    nanmedian(group.statistic), p, Float64(df)
end

function fit_contrasts(f::RopecaFacade, lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}})
    formula, grid = model_input(lfq, modelstr, contrasts; nested = true)
    y = cells(grid, response(lfq))
    fitted = strategy_fits(grid, formula, y)
    tests = wald_contrasts(fitted, contrasts)
    keys = relevant_hierarchy_keys(lfq)
    if f.correlated
        test = correlated_median(peptide_correlation(fitted, y, keys))
        tests = moderate_contrasts(tests)
        filter!(r -> !any(isnan, (r.estimate, r.statistic, r.df)), tests)
        tests.z = [sign(t) * invlogccdf(Normal(), logccdf(TDist(d), abs(t))) for (t, d) in zip(tests.statistic, tests.df)]
    end
    result = combine(groupby(tests, [keys; "contrast"])) do group
        stat, p, df = f.correlated ? test(group.z) : signed_median(group)
        effect = nanmedian(group.estimate)
        se = abs(stat) < sqrt(eps()) ? NaN : effect / stat
        f.correlated && (se = abs(se))
        margin = t_quantile(0.95, max(df, 1)) * abs(se)
        (; avg_abundance = nanmedian(group.avg_abundance), estimate = effect, statistic = stat,
           var"std.error" = se, df, var"p.value" = p, var"conf.low" = effect - margin, var"conf.high" = effect + margin,
           sigma = nanmad(group.estimate), estimate_type = "observed")
    end
    adjust_p_values(result)
end

register_facade("ropeca_nested", lfq -> RopecaFacade(false);
                label = "ROPECA",
                description = "Combine peptide-level evidence into protein-level contrasts.",
                needs = "nested")
register_facade("ropecaV2_nested", lfq -> RopecaFacade(true);
                label = "ROPECA v2",
                description = "Combine peptide contrasts using the second ROPECA procedure.",
                needs = "nested")
