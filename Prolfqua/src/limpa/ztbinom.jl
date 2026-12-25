# The zero-truncated binomial distribution: the number of samples a peptide is detected in, given that it is detected

log_choose(n::Real, k::Real) = Limma.loggamma(n + 1) - Limma.loggamma(k + 1) - Limma.loggamma(n - k + 1)

"Log-density at `x` successes of `size`, from the log-probabilities of success and failure."
function log_dztbinom(x::Real, size::Real, logp::Float64, log1p_::Float64)
    1 <= x <= size || return -Inf
    # with p = 1 every trial succeeds; 0 * -Inf counts as 0
    failures = x == size ? 0.0 : (size - x) * log1p_
    log_choose(size, x) + x * logp + failures - log1mexp(size * log1p_)
end

"""
    dztbinom(x, size, prob; log = false, logit_p = false)

Density of the zero-truncated binomial distribution; with `logit_p`, `prob` is on the logit scale.
"""
function dztbinom(x, size, prob; log::Bool = false, logit_p::Bool = false)
    d = broadcast(x, size, prob) do xi, si, pi
        logp, log1mp = logit_p ? (-log1pexp(-Float64(pi)), -log1pexp(Float64(pi))) :
                       (Base.log(Float64(pi)), log1p(-Float64(pi)))
        log_dztbinom(xi, si, logp, log1mp)
    end
    log ? d : exp.(d)
end

"""
    pztbinom(q, size, prob; lower_tail = true, log_p = false)

Cumulative probability of the zero-truncated binomial distribution: P(X ≤ q), or P(X > q) with `lower_tail = false`.
"""
function pztbinom(q, size, prob; lower_tail::Bool = true, log_p::Bool = false)
    p = broadcast(q, size, prob) do qi, si, pi
        k = clamp(floor(Int, qi), 0, Int(si))
        r_sum([dztbinom(j, si, pi) for j in (lower_tail ? (1:k) : ((k+1):Int(si)))])
    end
    log_p ? Base.log.(p) : p
end

"""
    pztbinom_both_tails(q, size, logit_prob) -> (left_p_value, right_p_value, total_prob)

P(X ≤ q) and P(X ≥ q) of the zero-truncated binomial distribution with one `size` for all values and the success
probabilities on the logit scale (limpa's `pztbinomSameSizeLogitPBothTails`).
"""
function pztbinom_both_tails(q::AbstractVector{<:Real}, size::Integer, logit_prob)
    logits = logit_prob isa Real ? fill(Float64(logit_prob), length(q)) : Float64.(logit_prob)
    counts = 1:size
    left = zeros(length(q))
    right = zeros(length(q))
    total = zeros(length(q))
    for (i, eta) in enumerate(logits)
        logp = -log1pexp(-eta)
        log1mp = -log1pexp(eta)
        d = [exp(log_choose(size, k) + k * logp + (size - k) * log1mp) for k in counts]
        total[i] = r_sum(d)
        left[i] = r_sum(d[1:clamp(floor(Int, q[i]), 0, size)]) / total[i]
        right[i] = r_sum(d[max(ceil(Int, q[i]), 1):size]) / total[i]
    end
    (left_p_value = left, right_p_value = right, total_prob = total)
end

"""
    fit_zt_logit(n_successes, n_trials, X = nothing; capped = false, beta_start = nothing, alpha_start = 0.95)
        -> (beta, alpha, p, deviance, counts)

Logistic regression of zero-truncated binomial counts on the columns of `X` by maximum likelihood. With `capped` the
probability is `alpha * plogis(X * beta)`, `alpha` ≤ 1 estimated as well.
"""
function fit_zt_logit(n_successes::AbstractVector{<:Real}, n_trials, X = nothing; capped::Bool = false,
                      beta_start = nothing, alpha_start::Real = 0.95)
    n = length(n_successes)
    successes = Float64.(n_successes)
    trials = n_trials isa Real ? fill(Float64(n_trials), n) : Float64.(n_trials)
    D = X === nothing ? ones(n, 1) : Matrix{Float64}(X)
    beta0 = beta_start === nothing ?
            ls_fit(D, log.((successes .+ 0.5) ./ (trials .- successes .+ 0.5))).coefficients : Float64.(beta_start)
    # derivative of the log-density by the probability, times the variance p (1 - p)
    score(x, m, p) = x - m * p - p * m * exp((m) * log1p(-p)) / -expm1(m * log1p(-p))
    offset = capped ? 1 : 0
    probabilities(theta) = (eta = D * theta[(1+offset):end]; capped ? plogis(theta[1]) .* plogis.(eta) : plogis.(eta))
    function deviance(theta)
        capped && return -2 * r_sum(dztbinom(successes, trials, probabilities(theta); log = true))
        -2 * r_sum(dztbinom(successes, trials, D * theta; log = true, logit_p = true))
    end
    function gradient!(G, theta)
        p = probabilities(theta)
        eta = D * theta[(1+offset):end]
        s = score.(successes, trials, p)
        if capped
            alpha = plogis(theta[1])
            by_p = s ./ (p .* (1 .- p))
            G[1] = -2 * r_sum(by_p .* dlogis(theta[1]) .* plogis.(eta))
            G[2:end] = -2 .* (D' * (by_p .* alpha .* dlogis.(eta)))
        else
            G .= -2 .* (D' * s)
        end
    end
    out = vmmin(deviance, gradient!, capped ? [qlogis(Float64(alpha_start)); beta0] : beta0)
    (beta = out.par[(1+offset):end], alpha = capped ? plogis(out.par[1]) : 1.0, p = probabilities(out.par),
     deviance = out.value, counts = out.counts)
end
