# Wilcoxon scores, Jaeckel dispersion and F0 scale as in Rfit 0.27.0.
struct RankFacade <: AbstractFacade
    impute::Bool
    lod::Union{Nothing,Float64}
    df_method::String
end

# Rfit's LIN3 search for an 80% interval of the empirical pairwise differences.
function rank_interval(cdf_at, start, largest)
    a, fa = start, cdf_at(start) - 0.8
    abs(fa) < 1e-5 && return a
    step = -sign(fa) * largest / 8
    b, fb = a, fa
    for _ in 1:1000
        b = clamp(a + step, 0.0, largest)
        fb = cdf_at(b) - 0.8
        abs(fb) < 1e-5 && return b
        fa * fb < 0 && break
        b == a && return b
        a, fa = b, fb
    end
    bisect = false
    for _ in 1:1000
        (abs(a - b) < eps()^0.25 || abs(fa - fb) < 1e-5) && return (a + b) / 2
        c = b + (bisect ? (a - b) / 2 : -fb / ((fb - fa) / (b - a)))
        fc = cdf_at(c) - 0.8
        abs(fc) < 1e-5 && return c
        bisect = false
        if fc * fb <= 0
            a, fa = b, fb
        elseif abs(fc) <= abs(fa / 2)
            fa /= 2
        else
            bisect = true
        end
        b, fb = c, fc
    end
    throw(ArgumentError("The rank scale did not converge."))
end

function rank_scale(r, p, scores)
    n, mad = length(r), nanmad(r)
    differences = sort!([abs(r[i] - r[j]) for i in 1:n for j in (i+1):n])
    gap = last(scores) - first(scores)
    cdf_at(t) = searchsortedlast(differences, t) / length(differences)
    interval = rank_interval(cdf_at, 0.8 / (2 / (mad * gap)), last(differences))
    width = interval / sqrt(n)
    fraction = max(eps()^0.25, count(x -> abs(x) < 2mad, r) / n)
    correction = 1 + (p / n) * ((1 - fraction) / fraction)
    2width / cdf_at(width) / gap * sqrt(n / (n - p)) * correction
end

function minimize_dispersion(X, y, start, scores)
    order = sortperm(y - X * start)
    X, y = X[order, :], y[order]
    function solve(initial, s)
        scaled = y ./ s
        objective(b) = dot(sort!(scaled - X * b), scores)
        grad!(g, b) = mul!(g, X[sortperm(scaled - X * b), :]', -scores)
        vmmin(objective, grad!, initial ./ s; maxit = 200, reltol = eps()^0.75).par .* s
    end
    scaled_start = solve(start, std(y))
    solve(scaled_start, 1.0)
end

function rank_fit(X, y, initial)
    n, p = size(X)
    n - p >= 2 && p > 1 && all(isone, X[:, 1]) && std(y) > 0 || return nothing
    Q = Matrix(qr(X).Q)[:, 2:end]
    scores = collect(sqrt(12) .* ((1:n) ./ (n + 1) .- 0.5))
    scores .-= r_mean(scores)
    scores ./= sqrt(r_sum(scores .^ 2) / (n + 1))
    start = Q' * y
    dispersion(r) = dot(sort(r), scores)
    dispersion(y - Q * start) > dispersion(y) && fill!(start, 0)
    slopes = minimize_dispersion(Q, y, start, scores)
    predicted = Q * slopes
    predicted .+= median(y - predicted)
    coefficients = ls_fit(X, predicted).coefficients
    residual = y - predicted
    if dispersion(y - X * coefficients) > dispersion(y .- median(y))
        coefficients = [median(y); zeros(p - 1)]
        residual = y .- median(y)
    end
    tau = rank_scale(residual, p - 1, scores)
    z = quantile(Normal(), 0.975)
    k = max(0, floor(Int, 0.5 * (n - sqrt(n) * z - 1)))
    sorted = sort(residual)
    location = sqrt(n / (n - p - 1)) * sqrt(n) * (sorted[n-k] - sorted[k+1]) / (2z)
    covariance = tau^2 .* initial.cov_unscaled
    covariance[1, 1] += (location^2 - tau^2) / n
    FeatureFit(; coefficients, cov_unscaled = covariance, initial.null_space, sigma = tau, scale = 1.0,
               df_residual = n - p, rank = p)
end

function fit_contrasts(f::RankFacade, lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}})
    formula, grid = model_input(lfq, modelstr, contrasts; factors = relevant_factor_keys(lfq))
    data = ImputeData(grid, formula, lfq, nothing)
    observed = strategy_fits(grid, formula, data.y, rank_fit)
    if !f.impute
        return select!(moderated_wald_contrasts(observed, contrasts, modelstr), Not("lod_weight_sum"))
    end
    # Rfit rescues only fits with too few coefficients, a failed fit or a singular design.
    lod = limit_of_detection(data, f.lod)
    singular = [is_singular(observed, i) for i in eachindex(observed.fits)]
    sizes = [isnothing(d) ? 0 : ncoefficients(d) for d in observed.designs]
    needs = singular .| (sizes .< maximum(sizes))
    !any(needs) && return moderated_wald_contrasts(observed, contrasts, modelstr)
    # Covariance donors share the most common full design. All successful fits lend sigma and df.
    donors = [isnothing(d) ? "" : join(coefficient_names(d), '\r') for d in observed.designs]
    eligible = donors[.!singular .& (sizes .== maximum(sizes))]
    isempty(eligible) && throw(ArgumentError("No full rank fit is available to lend its covariance."))
    target = first(sort(unique(eligible); by = k -> (-count(==(k), eligible), k)))
    pooled = borrow_variance(observed, singular, "sigma", f.df_method)
    full = borrow_variance(observed, Vector{Bool}(singular .| (donors .!= target)), "vcov", f.df_method)
    borrowed = BorrowedVariance(pooled.sigma, pooled.df, full.names, full.covariance)
    weights = cell_weights(Rescue(false), data, nothing, nothing, lod)
    input = RefitInput(data, weights, Vector{Bool}(needs))
    refit = strategy_fits(grid, formula, input.y, rank_fit)
    fits, designs = copy(observed.fits), copy(observed.designs)
    kept = similar(observed.fits)
    fill!(kept, nothing)
    for i in findall(needs)
        fit = refit.fits[i]
        (isnothing(fit) || all(iszero, fit.coefficients[2:end])) && continue
        df = count(!isnan, data.y[i, :]) - fit.rank
        fits[i] = with_entered_values(refit, data, input, i, OwnVariance(NaN, df, true), borrowed, lod, true)
        designs[i], kept[i] = refit.designs[i], observed.fits[i]
    end
    fitted = ImputedFeatures(grid.keys, observed.predictors, fits, designs, kept, observed.designs)
    moderated_wald_contrasts(fitted, contrasts, modelstr)
end

register_facade("rfit", lfq -> RankFacade(false, nothing, "observed");
                label = "Rank regression",
                description = "Estimate effects by rank-based regression.")
register_facade("rfit_impute", (lfq; lod = nothing, df_method = "observed") ->
    RankFacade(true, checked_lod(lod), checked_option("df_method", df_method, DF_METHODS));
                label = "Rank regression with imputation",
                description = "Combine rank regression with detection-limit estimates for missing groups.",
                imputes = true,
                choices = (df_method = DF_METHODS,),
                params = (lod = nothing, df_method = "observed"))
