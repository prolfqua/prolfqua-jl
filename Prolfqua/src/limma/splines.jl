# Natural cubic splines as R's splines::ns(x, df, intercept = TRUE), used by fit_fdist for a variance trend.
# The B-spline values are a port of spline_basis() in R's splines.c; cursor and boundary handling are R's.

"Cursor of `x` in `knots` (0-based index of the first knot > x) and whether `x` is the right boundary knot."
function spline_cursor(knots::Vector{Float64}, ord::Int, x::Float64)
    nk = length(knots)
    curs = -1
    for i in 0:(nk-1)
        knots[i+1] >= x && (curs = i)
        knots[i+1] > x && break
    end
    boundary = false
    if curs > nk - ord
        last_legit = nk - ord
        if x == knots[last_legit+1]
            boundary = true
            curs = last_legit
        end
    end
    curs, boundary
end

function diff_table!(rdel, ldel, knots, curs::Int, x::Float64, ndiff::Int)
    for i in 0:(ndiff-1)
        rdel[i+1] = knots[curs+i+1] - x
        ldel[i+1] = x - knots[curs-i]
    end
end

"The `ord` non-zero B-spline values at `x` (splines.c `basis_funcs`)."
function basis_funcs!(b, rdel, ldel, knots, curs::Int, ord::Int, x::Float64)
    diff_table!(rdel, ldel, knots, curs, x, ord - 1)
    b[1] = 1.0
    for j in 1:(ord-1)
        saved = 0.0
        for r in 0:(j-1)
            den = rdel[r+1] + ldel[j-r]
            if den != 0
                term = b[r+1] / den
                b[r+1] = saved + rdel[r+1] * term
                saved = ldel[j-r] * term
            else
                (r != 0 || rdel[r+1] != 0) && (b[r+1] = saved)
                saved = 0.0
            end
        end
        b[j+1] = saved
    end
    b
end

"Derivative `nder` at `x` of the spline with local coefficients `a` (splines.c `evaluate`)."
function spline_evaluate!(a, rdel, ldel, knots, curs::Int, boundary::Bool, ord::Int, x::Float64, nder::Int)
    outer = ord - 1
    boundary && nder == outer && return 0.0
    while nder > 0
        nder -= 1
        for k in 0:(outer-1)
            a[k+1] = outer * (a[k+2] - a[k+1]) / (knots[curs+k+1] - knots[curs-outer+k+1])
        end
        outer -= 1
    end
    diff_table!(rdel, ldel, knots, curs, x, outer)
    while outer > 0
        outer -= 1
        for k in 0:outer
            a[k+1] = (a[k+2] * ldel[outer-k+1] + a[k+1] * rdel[k+1]) / (rdel[k+1] + ldel[outer-k+1])
        end
    end
    a[1]
end

"R's `splines::splineDesign(knots, x, ord, derivs)` for `x` inside the boundary knots."
function spline_design(knots::Vector{Float64}, x::AbstractVector{<:Real}, ord::Int, derivs::Vector{Int})
    nk = length(knots)
    design = zeros(length(x), nk - ord)
    rdel = zeros(ord - 1)
    ldel = zeros(ord - 1)
    a = zeros(ord)
    b = zeros(ord)
    for (i, xi) in enumerate(x)
        xf = Float64(xi)
        curs, boundary = spline_cursor(knots, ord, xf)
        io = curs - ord
        io < 0 && throw(ArgumentError("x = $xf is outside the knots"))
        der = derivs[mod1(i, length(derivs))]
        if der > 0
            for ii in 1:ord
                fill!(a, 0.0)
                a[ii] = 1.0
                design[i, io+ii] = spline_evaluate!(a, rdel, ldel, knots, curs, boundary, ord, xf, der)
            end
        else
            basis_funcs!(b, rdel, ldel, knots, curs, ord, xf)
            design[i, (io+1):(io+ord)] = b
        end
    end
    design
end

"Natural cubic spline basis of R's `ns(x, df, intercept = TRUE)`; call it on new values as R's `predict`."
struct NaturalSpline
    aknots::Vector{Float64}
    boundary::NTuple{2,Float64}
    projection::Matrix{Float64}
end

function natural_spline(x::AbstractVector{<:Real}, df::Int)
    b1, b2 = extrema(x)
    n_interior = df - 2
    knots = n_interior > 0 ? quantile7(x, seq_unit(n_interior + 2)[2:(end-1)]) : Float64[]
    if !isempty(knots)
        lo, hi = extrema(knots)
        if lo in (b1, b2)
            i = knots .== b1
            all(i) && throw(ArgumentError("all interior knots match left boundary knot"))
            knots[i] .+= (minimum(knots[knots.>b1]) - b1) / 8
        end
        if hi in (b1, b2)
            i = knots .== b2
            all(i) && throw(ArgumentError("all interior knots match right boundary knot"))
            knots[i] .-= (b2 - maximum(knots[knots.<b2])) / 8
        end
    end
    aknots = sort(vcat(fill(b1, 4), fill(b2, 4), knots))
    constraint = spline_design(aknots, [b1, b2], 4, [2, 2])
    m = size(constraint, 2)
    Q = qr(Matrix(constraint')).Q * Matrix{Float64}(I, m, m)
    NaturalSpline(aknots, (b1, b2), Q[:, 3:m])
end

function (ns::NaturalSpline)(x::AbstractVector{<:Real})
    b1, b2 = ns.boundary
    basis = zeros(length(x), length(ns.aknots) - 4)
    for (i, xi) in enumerate(x)
        if xi < b1 || xi > b2
            pivot = xi < b1 ? b1 : b2
            tt = spline_design(ns.aknots, [pivot, pivot], 4, [0, 1])
            basis[i, :] = tt[1, :] .+ (xi - pivot) .* tt[2, :]
        else
            basis[i, :] = spline_design(ns.aknots, [xi], 4, [0])[1, :]
        end
    end
    basis * ns.projection
end
