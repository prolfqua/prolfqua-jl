# Minimisation as R's optim(method = "BFGS"), Gauss-Hermite quadrature and the logistic distribution

plogis(x::Float64) = x >= 0 ? 1 / (1 + exp(-x)) : (e = exp(x); e / (1 + e))
"Density of the logistic distribution."
dlogis(x::Float64) = (e = exp(-abs(x)); e / (1 + e)^2)
qlogis(p::Float64) = log(p) - log1p(-p)
log1pexp(x::Float64) = x > 0 ? x + log1p(exp(-x)) : log1p(exp(x))
"log(1 - exp(x)) for x < 0."
log1mexp(x::Float64) = x > -log(2) ? log(-expm1(x)) : log1p(-exp(x))

"""
    vmmin(f, g!, start; maxit = 100, reltol = sqrt(eps()))

Minimum of `f` by the variable-metric method of R's `optim(method = "BFGS")` (Nash; `vmmin` in R's optim.c, GPL ≥ 2).
`g!(G, x)` writes the gradient. R stops when a step lowers `f` by less than `reltol` times its value, often before the
minimum; a minimiser with another line search or stopping rule ends elsewhere, so this one follows R's step by step.
"""
function vmmin(f, g!, start::Vector{Float64}; maxit::Int = 100, reltol::Float64 = sqrt(eps()))
    n = length(start)
    b = copy(start)
    g = zeros(n)
    X = zeros(n)
    t = zeros(n)
    c = zeros(n)
    B = zeros(n, n)   # symmetric; both triangles are kept
    fmin = f(b)
    isfinite(fmin) || throw(ArgumentError("the function to minimise is not finite at the starting value"))
    fncount = grcount = iter = 1
    g!(g, b)
    ilast = grcount
    count = 0
    converged = true
    while true
        if ilast == grcount
            fill!(B, 0)
            for i in 1:n
                B[i, i] = 1
            end
        end
        gradproj = 0.0
        for i in 1:n
            X[i] = b[i]
            c[i] = g[i]
            s = 0.0
            for j in 1:n
                s -= B[j, i] * g[j]
            end
            t[i] = s
            gradproj += s * g[i]
        end
        if gradproj < 0
            step = 1.0
            fnew = fmin
            while true
                count = 0
                for i in 1:n
                    b[i] = X[i] + step * t[i]
                    count += 10.0 + X[i] == 10.0 + b[i]
                end
                count == n && break
                fnew = f(b)
                fncount += 1
                isfinite(fnew) && fnew <= fmin + gradproj * step * 1e-4 && break
                step *= 0.2
            end
            if !(abs(fnew - fmin) > reltol * (abs(fmin) + reltol))
                count = n
            end
            fmin = fnew
            if count < n
                g!(g, b)
                grcount += 1
                iter += 1
                D1 = 0.0
                for i in 1:n
                    t[i] *= step
                    c[i] = g[i] - c[i]
                    D1 += t[i] * c[i]
                end
                if D1 > 0
                    update_metric!(B, t, c, X, D1)
                else
                    ilast = grcount
                end
            elseif ilast < grcount
                count = 0
                ilast = grcount
            end
        else   # uphill: restart from the gradient unless just restarted
            count = ilast == grcount ? n : 0
            ilast = grcount
        end
        if iter >= maxit
            converged = false
            break
        end
        grcount - ilast > 2n && (ilast = grcount)
        count == n && ilast == grcount && break
    end
    (par = b, value = fmin, counts = (fncount, grcount), converged = converged)
end

"BFGS update of the inverse Hessian `B` with step `t`, gradient change `c` and `D1 = t'c`; `X` is work space."
function update_metric!(B::Matrix{Float64}, t::Vector{Float64}, c::Vector{Float64}, X::Vector{Float64}, D1::Float64)
    n = length(t)
    D2 = 0.0
    for i in 1:n
        s = 0.0
        for j in 1:n
            s += B[j, i] * c[j]
        end
        X[i] = s
        D2 += s * c[i]
    end
    D2 = 1 + D2 / D1
    for i in 1:n, j in 1:i
        B[j, i] += (D2 * t[i] * t[j] - t[i] * X[j] - X[i] * t[j]) / D1
        B[i, j] = B[j, i]
    end
end

"Gradient by central differences with step 1e-3, as R's `optim` without a gradient function."
function numeric_gradient(f)
    function (G, x)
        point = copy(x)
        for i in eachindex(x)
            point[i] = x[i] + 1e-3
            up = f(point)
            point[i] = x[i] - 1e-3
            G[i] = (up - f(point)) / 2e-3
            point[i] = x[i]
        end
    end
end

"statmod's `gauss.quad.prob(n, dist = \"normal\")`: nodes and weights for the standard normal distribution."
function gauss_quad_prob_normal(n::Int)
    E = eigen(SymTridiagonal(zeros(n), sqrt.(1:(n-1))))
    (nodes = E.values, weights = E.vectors[1, :] .^ 2)
end
