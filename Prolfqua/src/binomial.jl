# Detection counts and the intensity/detection hurdle test.

struct BinomialFacade <: AbstractFacade
    prior_count::Union{Float64,Nothing}  # nothing uses Firth's leverage correction
    bound::Bool
end
struct FirthFacade <: AbstractFacade end
struct HurdleFacade <: AbstractFacade end

function binomial_deviance(y, mu, trials)
    term(a, b) = iszero(a) ? 0.0 : a * log(a / b)
    2 * sum(trials .* (term.(y, mu) .+ term.(1 .- y, 1 .- mu)))
end

# As in glm.fit, the returned covariance uses the last *working* weights.
function quasi_fit(X, detected, trials, prior)
    observed = detected .+ prior
    total = observed .+ ((trials .- detected) .+ prior)
    y = observed ./ total
    mu = (total .* y .+ 0.5) ./ (total .+ 1)
    eta = log.(mu ./ (1 .- mu))
    mu = exp.(eta) ./ (1 .+ exp.(eta))
    previous = binomial_deviance(y, mu, total)
    for iteration in 1:25
        e = exp.(eta)
        derivative = max.(eps(), e ./ (1 .+ e) .^ 2)
        w = total .* derivative .^ 2 ./ (mu .* (1 .- mu))
        fit = ls_fit(X, eta .+ (y .- mu) ./ derivative, w; tol = 1e-11)
        eta = X * fit.coefficients
        e = exp.(eta)
        mu = clamp.(e ./ (1 .+ e), eps(), 1 - eps())
        dev = binomial_deviance(y, mu, total)
        if abs(dev - previous) < 1e-8 * (0.1 + abs(dev)) || iteration == 25
            residual = (y .- mu) ./ max.(eps(), e ./ (1 .+ e) .^ 2)
            scale = sum(w .* residual .^ 2) / (size(X, 1) - size(X, 2))
            return (; fit.coefficients, fit.cov_unscaled, scale, mu)
        end
        previous = dev
    end
end

function detection_fit(X, detected, trials, prior; aggregated = false)
    n, p = size(X)
    hat = ones(n)
    previous = fill(Inf, p)
    for iteration in 1:100
        fit = quasi_fit(X, detected, trials, isnothing(prior) ? hat ./ 2 : prior)
        if !isnothing(prior) || maximum(abs, fit.coefficients .- previous) < 1e-8
            scale = aggregated ? 1.0 : fit.scale
            df = aggregated ? Inf : n - p
            cov_unscaled = aggregated ? inv(X' * (((1 .+ hat) .* fit.mu .* (1 .- fit.mu)) .* X)) : fit.cov_unscaled
            return FeatureFit(; fit.coefficients, cov_unscaled, null_space = zeros(p, 0),
                              sigma = sqrt(scale), scale, df_residual = df, rank = p)
        end
        previous = fit.coefficients
        weights = trials .* fit.mu .* (1 .- fit.mu)
        hat = weights .* vec(sum((X * inv(X' * (weights .* X))) .* X; dims = 2))
    end
    throw(ArgumentError("The Firth iteration did not converge."))
end

function detection_counts(lfq, modelstr, contrasts, prior; nested)
    formula, grid = model_input(lfq, modelstr, contrasts; nested)
    design = something(level_design(formula, grid.annotation))
    X = model_matrix(design, grid.annotation)
    n, p = size(X)
    n - p >= 2 || throw(ArgumentError("A detection model needs at least two residual degrees of freedom."))
    observed = .!isnan.(cells(grid, response(lfq)))
    keys = relevant_hierarchy_keys(lfq)
    groups = groupby(grid.keys, keys; sort = false)
    informative = falses(length(groups))
    fits = Vector{Union{Nothing,FeatureFit}}(nothing, length(groups))
    for (i, group) in enumerate(groups)
        detected = vec(sum(view(observed, parentindices(group)[1], :); dims = 1))
        informative[i] = any(<(nrow(group)), detected)
        fits[i] = detection_fit(X, detected, nrow(group), prior; aggregated = !nested)
    end
    sample = SampleDesign(design, X, collect(1:n))
    fitted = FittedFeatures(unique(grid.keys[!, keys]), predictors(formula), fits, fill(sample, length(groups)))
    tests = wald_contrasts(fitted, contrasts; keep_zero = true)
    informative_rows = repeat(informative; inner = length(contrasts))
    # With partial detection, R leaves a zero-dispersion test undefined. Counting it as
    # p = 1 would add a component to Fisher's test and change the combined p-value.
    tests[informative_rows .& iszero.(tests.sigma), "variance.unscaled"] .= NaN
    tests, informative_rows
end

function fit_contrasts(f::BinomialFacade, lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}})
    isnothing(f.prior_count) || (isfinite(f.prior_count) && f.prior_count >= 0) ||
        throw(ArgumentError("prior_count must be finite and non-negative"))
    tests, _ = detection_counts(lfq, modelstr, contrasts, f.prior_count; nested = true)
    select!(moderate_contrasts(tests; binomial_bound = f.bound), Not("lod_weight_sum"))
end

function fit_contrasts(::FirthFacade, lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}})
    tests, _ = detection_counts(lfq, modelstr, contrasts, nothing; nested = false)
    tests[!, "std.error.unmoderated"] = tests[!, "std.error"]
    tests[!, "df.unmoderated"] = tests.df
    select!(tests, Not(["sigma_borrowed", "lod.variance", "lod_weight_sum", "variance.unscaled"]))
    adjust_p_values(tests)
end

function fit_contrasts(::HurdleFacade, lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}})
    tests, informative = detection_counts(lfq, modelstr, contrasts, nothing; nested = true)
    counts = moderate_contrasts(tests; binomial_bound = true)
    keys = [relevant_hierarchy_keys(lfq); "contrast"]
    detection = select(counts, keys, :estimate => "estimate.detection", "p.value" => "p.value.detection",
                       :FDR => "FDR.detection")
    detection.informative = informative
    fit = build_contrast_analysis(aggregate_lfqdata(lfq), modelstr, contrasts; method = "lm_impute")
    intensity = select(fit.contrast_table, Not("model_name"))
    rename!(intensity, "p.value" => "p.value.intensity", "FDR" => "FDR.intensity")
    table = leftjoin(intensity, detection; on = keys, validate = (true, true), order = :left)
    # Fisher's combined test excludes detection when all children were observed in every sample.
    ip = table[!, "p.value.intensity"]
    dp = ifelse.(table.informative, table[!, "p.value.detection"], NaN)
    table[!, "p.value.detection"] = to_missing.(table[!, "p.value.detection"])
    parts = .!isnan.(ip) .+ .!isnan.(dp)
    logp(p) = isnan(p) ? 0.0 : log(p)
    chi = ifelse.(parts .== 0, NaN, -2 .* (logp.(ip) .+ logp.(dp)))
    table[!, "chisq.hurdle"] = chi
    table[!, "df.hurdle"] = ifelse.(parts .== 0, NaN, 2.0 .* parts)
    table[!, "p.value"] = [n > 0 ? ccdf(Chisq(2n), x) : NaN for (x, n) in zip(chi, parts)]
    table.hurdle_components = [n == 2 ? "both" : n == 0 ? missing : isnan(p) ? "detection" : "intensity"
                               for (n, p) in zip(parts, ip)]
    adjust_p_values(select!(table, Not(:informative)))
end

register_facade("binomial_nested",
    (lfq; prior_count = 0.1, binomial_bound = true) -> BinomialFacade(prior_count, binomial_bound);
                label = "Binomial detection",
                description = "Compare peptide detection counts between groups for each protein.",
                needs = "nested", needs_log = false,
                params = (prior_count = 0.1, binomial_bound = true))
register_facade("binomial_firth_nested", (lfq; binomial_bound = true) -> BinomialFacade(nothing, binomial_bound);
                label = "Firth binomial detection",
                description = "Compare peptide detection counts with bias-reduced logistic regression.",
                needs = "nested", needs_log = false,
                params = (binomial_bound = true,))
register_facade("firth", lfq -> FirthFacade();
                label = "Firth logistic regression",
                description = "Compare detection across groups with bias-reduced logistic regression.",
                needs_log = false)
register_facade("hurdle_nested", lfq -> HurdleFacade();
                label = "Hurdle model",
                description = "Combine peptide detection and intensity evidence for protein differences.",
                needs = "nested")
