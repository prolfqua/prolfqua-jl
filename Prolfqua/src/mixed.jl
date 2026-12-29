# Crossed random intercepts for child feature and sample, as in prolfqua's lmer_nested.
import NLopt

struct MixedFacade <: AbstractFacade end

function mixed_fit(X, y, child, sample)
    n, p = size(X)
    nchild, nsample = length(unique(child)), length(unique(sample))
    1 < nchild < n && 1 < nsample < n && n > p || return nothing
    Z = Float64.(hcat(child .== unique(child)', sample .== unique(sample)'))
    initial = ls_fit(X, y)
    initial.rank == p || return nothing
    # Eliminate fixed effects first. All subsequent factorizations are on the random effects.
    B = initial.cov_unscaled * (X' * Z)
    R = Z - X * B
    r = y - X * initial.coefficients
    A, b = R' * R, R' * r
    df = n - p
    blocks = (1:nchild, (nchild+1):(nchild+nsample))
    function components(theta)
        d = [fill(theta[1], nchild); fill(theta[2], nsample)]
        M = cholesky(Symmetric(I + (d .* A) .* d'))
        W = d .* inv(M) .* d'
        random = M \ (d .* b)
        u = d .* random
        # Subtracting two sums of squares loses precision for nearly exact peptide fits.
        rss = sum(abs2, r - R * u) + sum(abs2, random)
        (; W, u, rss, logdet = logdet(M))
    end
    # A trial step must leave the identity term resolvable in the Cholesky factorization.
    function objective(theta)
        maximum(abs, theta)^2 * maximum(diag(A)) * eps() * size(A, 1) >= 1 && return Inf
        c = components(theta)
        c.rss > 0 ? c.logdet + df * log(c.rss / df) : Inf
    end
    # lme4::nloptwrap uses derivative-free BOBYQA and nonnegative relative standard deviations.
    opt = NLopt.Opt(:LN_BOBYQA, 2)
    NLopt.lower_bounds!(opt, 0.0)
    NLopt.xtol_abs!(opt, 1e-8)
    # Near zero residual variance, a small change in deviance can still move the variance components.
    NLopt.ftol_abs!(opt, 1e-10)
    NLopt.maxeval!(opt, 100_000)
    # lme4 orders grouping factors by descending level count before fitting.
    NLopt.min_objective!(opt, (t, _) -> objective(nsample > nchild ? reverse(t) : t))
    _, theta, status = NLopt.optimize(opt, ones(2))
    nsample > nchild && reverse!(theta)
    if status ∉ (:SUCCESS, :FTOL_REACHED, :XTOL_REACHED)
        @warn "Mixed model REML iteration did not converge" status
        return nothing
    end
    c = components(theta)
    sigma = sqrt(c.rss / df)
    beta = initial.coefficients - B * c.u
    # Differentiate the unprofiled REML deviance and fixed-effect covariance analytically.
    # For block I of random effects, dW/dtheta_i = 2 theta_i Q[I,:]' Q[I,:].
    # This avoids subtracting nearly equal covariance matrices in the Satterthwaite calculation.
    Q = I - A * c.W
    S = Symmetric(Q * A)
    q = R' * (r - R * c.u)
    projected = B * Q'
    cov = sigma^2 .* (initial.cov_unscaled + B * c.W * B')
    H, jac = zeros(3, 3), Matrix{Float64}[]
    for (i, rows) in enumerate(blocks)
        t = theta[i]
        H[i, i] = 2 * (sum(diag(S)[rows]) - sum(abs2, q[rows]) / sigma^2)
        for (j, cols) in enumerate(blocks)
            block = S[rows, cols]
            H[i, j] -= 4 * t * theta[j] * (sum(abs2, block) - 2 * dot(q[rows], block * q[cols]) / sigma^2)
        end
        H[i, 3] = H[3, i] = 4 * t * sum(abs2, q[rows]) / sigma^3
        P = projected[:, rows]
        push!(jac, 2t * sigma^2 * (P * P'))
    end
    H[3, 3] = 4df / sigma^2
    push!(jac, 2 * cov / sigma)
    L = eigen(Symmetric((H + H') / 2))
    positive = L.values .> 1e-8
    vectors = L.vectors[:, positive]
    parameter_cov = vectors * Diagonal(2 ./ L.values[positive]) * vectors'
    (; beta, cov, sigma, jac, parameter_cov)
end

function fit_contrasts(::MixedFacade, lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}})
    formula, grid = model_input(lfq, modelstr, contrasts; nested = true)
    y = cells(grid, response(lfq))
    keys = relevant_hierarchy_keys(lfq)
    groups = groupby(grid.keys, keys; sort = false)
    rows = NamedTuple[]
    for group in groups
        index = parentindices(group)[1]
        cells_used = findall(!isnan, view(y, index, :))
        child = [i[1] for i in cells_used]
        samples = [i[2] for i in cells_used]
        annotation = grid.annotation[samples, :]
        design = level_design(formula, annotation)
        isnothing(design) && continue
        fit = mixed_fit(model_matrix(design, annotation), y[index, :][cells_used], child, samples)
        isnothing(fit) && continue
        functions = contrast_linfct(design, predictors(formula), contrasts)
        n = length(functions.names) ÷ 2
        for i in 1:n
            l = functions.linfct[i, :]
            estimate = dot(l, fit.beta)
            avg = dot(functions.linfct[n + i, :], fit.beta)
            v = dot(l, fit.cov * l)
            grad = [dot(l, J * l) for J in fit.jac]
            df = 2v^2 / dot(grad, fit.parameter_cov * grad)
            se = sqrt(v)
            statistic = estimate / se
            margin = t_quantile(0.95, df) * se
            push!(rows, (; NamedTuple(group[1, keys])..., contrast = functions.names[i], estimate,
                         var"std.error" = se, df, statistic, var"conf.low" = estimate - margin,
                         var"conf.high" = estimate + margin, var"p.value" = two_sided_p(statistic, df),
                         fit.sigma, avg_abundance = avg, var"std.error.unmoderated" = se,
                         var"df.unmoderated" = df, estimate_type = "observed"))
        end
    end
    isempty(rows) && throw(ArgumentError("No estimable mixed models."))
    adjust_p_values(DataFrame(rows))
end

register_facade("lmer_nested", lfq -> MixedFacade();
                label = "Linear mixed model",
                description = "Model peptide and sample effects when estimating protein contrasts.",
                needs = "nested")
