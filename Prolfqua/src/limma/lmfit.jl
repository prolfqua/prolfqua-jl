# Linear models for each row: R's lm.fit/lm.wfit with LINPACK rank detection, limma's MArrayLM and EList, and
# lmFit (lm.series).

"""
Columns of `X` that R's LINPACK QR (dqrdc2, tolerance `tol`) keeps: a column is left out when the part of it
orthogonal to the kept columns before it is smaller than `tol` times its norm. At most `nrow(X)` columns are kept.
"""
function qr_rank_columns(X::AbstractMatrix{Float64}; tol::Float64 = 1e-7)
    n, p = size(X)
    kept = Int[]
    basis = zeros(n, 0)
    for j in 1:p
        length(kept) == n && break
        col = X[:, j]
        nrm = norm(col)
        r = col
        if !isempty(kept)
            r = col - basis * (basis' * col)
            r = r - basis * (basis' * r)
        end
        nr = norm(r)
        if nr >= tol * (nrm == 0 ? 1.0 : nrm)
            push!(kept, j)
            basis = hcat(basis, r / nr)
        end
    end
    kept
end

"""
Least-squares fit of one response (vectors) or of several with the same design and weights (matrices with one column
per response), as R's `lm.fit`/`lm.wfit`.
"""
struct LSFit{A<:VecOrMat{Float64}}
    coefficients::A                 # NaN for columns left out
    kept::Vector{Int}               # estimable columns, = pivot[1:rank]
    pivot::Vector{Int}
    rank::Int
    cov_unscaled::Matrix{Float64}   # rank × rank, R's chol2inv(qr)
    effects::A                      # Q'y of the weighted problem
    fitted::A
end

"""
    ls_fit(X, y, w = nothing; tol = 1e-7) -> LSFit

The least-squares fit behind every linear model of Prolfqua and Prolfqua.Limma. `y` is a vector or a samples ×
responses matrix without missing values, `w` positive weights, one per sample.
"""
function ls_fit(X::Matrix{Float64}, y::VecOrMat{Float64}, w::Union{Nothing,Vector{Float64}} = nothing;
                tol::Float64 = 1e-7)
    n, p = size(X)
    responses = Base.tail(axes(y))   # empty for one response
    sw = w === nothing ? ones(n) : sqrt.(w)
    Xw = X .* sw
    yw = y .* sw
    kept = qr_rank_columns(Xw; tol)
    rank = length(kept)
    pivot = vcat(kept, setdiff(1:p, kept))
    coefficients = fill(NaN, p, length.(responses)...)
    rank == 0 && return LSFit(coefficients, kept, pivot, 0, zeros(0, 0), yw, zero(yw))
    F = qr(Xw[:, kept])
    R = UpperTriangular(F.R)
    effects = F.Q' * yw
    b = R \ effects[1:rank, responses...]
    coefficients[kept, responses...] = b
    Rinv = inv(R)
    LSFit(coefficients, kept, pivot, rank, Matrix(Rinv * Rinv'), effects, (Xw[:, kept] * b) ./ sw)
end

"""
    EList

Log-expression values, features × samples, with what belongs to them (limma's EList). `genes` and `samples` name rows
and columns, `annotation` (one row per feature) is limma's `genes` table, `targets` has one row per sample, `other`
holds further matrices of the size of `E`, `parameters` the parameters of the method that computed `E`. With `raw`
the values are intensities, 0 for not detected (limma's EListRaw).
"""
Base.@kwdef struct EList
    E::Matrix{Float64}
    samples::Union{Nothing,Vector{String}} = nothing
    annotation::Union{Nothing,DataFrame} = nothing
    targets::Union{Nothing,DataFrame} = nothing
    other::Dict{String,Matrix} = Dict{String,Matrix}()
    parameters::NamedTuple = NamedTuple()
    raw::Bool = false
    weights::Union{Nothing,Matrix{Float64}} = nothing
    design::Union{Nothing,Matrix{Float64}} = nothing
    design_names::Union{Nothing,Vector{String}} = nothing
    genes::Union{Nothing,Vector{String}} = nothing
    lib_size::Union{Nothing,Vector{Float64}} = nothing
    span::Union{Nothing,Float64} = nothing
end

"""
    MArrayLM

Fitted linear models of all rows (limma's MArrayLM). Matrices have one row per feature and one column per coefficient
(or contrast); `ebayes` and `treat` fill the moderated statistics. A fit with precision weights estimated on the way
also has the data with these weights (`elist`), the `span` and points of the variance `trend`, and `sample_weights`.
"""
Base.@kwdef struct MArrayLM
    coefficients::Matrix{Float64}
    stdev_unscaled::Matrix{Float64}
    sigma::Vector{Float64}
    df_residual::Vector{Float64}
    cov_coefficients::Union{Nothing,Matrix{Float64}} = nothing
    pivot::Union{Nothing,Vector{Int}} = nothing
    rank::Int = size(coefficients, 2)
    Amean::Union{Nothing,Vector{Float64}} = nothing
    design::Union{Nothing,Matrix{Float64}} = nothing
    contrasts::Union{Nothing,Matrix{Float64}} = nothing
    genes::Vector{String} = string.(1:size(coefficients, 1))
    coef_names::Vector{String} = string.(1:size(coefficients, 2))
    method::String = "ls"
    df_prior::Union{Nothing,Float64,Vector{Float64}} = nothing
    s2_prior::Union{Nothing,Float64,Vector{Float64}} = nothing
    var_prior::Union{Nothing,Vector{Float64}} = nothing
    proportion::Union{Nothing,Float64} = nothing
    s2_post::Union{Nothing,Vector{Float64}} = nothing
    t::Union{Nothing,Matrix{Float64}} = nothing
    df_total::Union{Nothing,Vector{Float64}} = nothing
    p_value::Union{Nothing,Matrix{Float64}} = nothing
    lods::Union{Nothing,Matrix{Float64}} = nothing
    F::Union{Nothing,Vector{Float64}} = nothing
    F_p_value::Union{Nothing,Vector{Float64}} = nothing
    treat_lfc::Union{Nothing,Float64} = nothing
    block::Union{Nothing,Vector} = nothing
    correlation::Union{Nothing,Float64} = nothing
    elist::Union{Nothing,EList} = nothing
    span::Union{Nothing,Float64} = nothing
    trend::Union{Nothing,NamedTuple} = nothing
    sample_weights::Union{Nothing,Vector{Float64}} = nothing
end

"A copy of `fit` with the given fields replaced."
function update(fit::MArrayLM; changes...)
    MArrayLM(; (f => (haskey(changes, f) ? changes[f] : getfield(fit, f)) for f in fieldnames(MArrayLM))...)
end

function Base.show(io::IO, fit::MArrayLM)
    state = fit.treat_lfc !== nothing ? "treat" : fit.t !== nothing ? "moderated" : "unmoderated"
    print(io, "MArrayLM: ", size(fit.coefficients, 1), " features × ", size(fit.coefficients, 2),
          " coefficients (", join(fit.coef_names, ", "), "), ", state)
end

function Base.show(io::IO, el::EList)
    print(io, "EList: ", size(el.E, 1), " features × ", size(el.E, 2), " samples", el.raw ? ", raw intensities" : "",
          el.weights === nothing ? "" : ", with weights")
end

"A copy of `el` with the given fields replaced."
function update(el::EList; changes...)
    EList(; (f => (haskey(changes, f) ? changes[f] : getfield(el, f)) for f in fieldnames(EList))...)
end

"The rows `rows` of an EList, with their weights, names, annotation and other matrices."
function Base.getindex(el::EList, rows::AbstractVector)
    pick(x) = x === nothing ? nothing : x[rows, ntuple(_ -> :, ndims(x) - 1)...]
    update(el; E = el.E[rows, :], weights = pick(el.weights), genes = pick(el.genes),
           annotation = pick(el.annotation), other = Dict{String,Matrix}(k => v[rows, :] for (k, v) in el.other))
end

"A Float64 matrix with NaN for missing values."
nan_matrix(y::AbstractMatrix) = Float64[ismissing(v) ? NaN : Float64(v) for v in y]

"The design as a matrix and its column names: a DataFrame keeps its column names."
design_matrix(design::DataFrame, coef_names) = (Matrix{Float64}(design), String.(names(design)))
function design_matrix(design::AbstractMatrix, coef_names)
    X = Matrix{Float64}(design)
    X, coef_names === nothing ? ["x$j" for j in 1:size(X, 2)] : String.(coef_names)
end

"limma's `asMatrixWeights`: probe, array or full-matrix weights as a matrix, and whether they are array weights."
function as_matrix_weights(weights, ngenes::Int, narrays::Int)
    if weights isa AbstractMatrix
        size(weights) == (ngenes, narrays) && return Float64.(weights), false
        size(weights) == (1, narrays) && return repeat(Float64.(weights), ngenes, 1), true
        throw(ArgumentError("weights is of unexpected shape"))
    end
    w = Float64.(collect(weights))
    length(w) == 1 && return fill(w[1], ngenes, narrays), false
    length(w) == ngenes && return repeat(w, 1, narrays), false
    length(w) == narrays && return repeat(w', ngenes, 1), true
    throw(ArgumentError("weights is of unexpected size"))
end

"limma's `is.fullrank`."
function is_fullrank(x::AbstractMatrix{<:Real})
    e = eigvals(Symmetric(Matrix{Float64}(x' * x)))
    e[end] > 0 && abs(e[1] / e[end]) > 1e-13
end

"limma's `nonEstimable`: names of the design columns that the QR leaves out, or `nothing`."
function non_estimable(X::AbstractMatrix{Float64}, coef_names::Vector{String})
    kept = qr_rank_columns(X)
    length(kept) == size(X, 2) && return nothing
    coef_names[setdiff(1:size(X, 2), kept)]
end

"limma's `lm.series`: one QR for all rows when nothing is missing and weights are per array, else one per row."
function lm_series(M::Matrix{Float64}, X::Matrix{Float64}, W::Union{Nothing,Matrix{Float64}}, arrayweights::Bool)
    ngenes, narrays = size(M)
    nbeta = size(X, 2)
    if W !== nothing
        W = copy(W)
        W[W.<=0] .= NaN
        M = copy(M)
        M[.!isfinite.(W)] .= NaN
    end
    stdev_unscaled = fill(NaN, ngenes, nbeta)

    if all(isfinite, M) && (W === nothing || arrayweights)
        shared = ls_fit(X, permutedims(M), W === nothing ? nothing : W[1, :])
        effects = shared.effects
        rank = shared.rank
        stdev_unscaled[:, shared.kept] .= sqrt.(diag(shared.cov_unscaled))'
        df = narrays - rank
        sigma = df > 0 ? [sqrt(r_sum(view(effects, (rank+1):narrays, g) .^ 2) / df) for g in 1:ngenes] :
                fill(NaN, ngenes)
        return (coefficients = permutedims(shared.coefficients), stdev_unscaled = stdev_unscaled, sigma = sigma,
                df_residual = fill(Float64(df), ngenes), cov_coefficients = shared.cov_unscaled,
                pivot = shared.pivot, rank = rank)
    end

    coefficients = fill(NaN, ngenes, nbeta)
    sigma = fill(NaN, ngenes)
    df_residual = zeros(ngenes)
    for i in 1:ngenes
        obs = isfinite.(view(M, i, :))
        any(obs) || continue
        fit = ls_fit(X[obs, :], M[i, obs], W === nothing ? nothing : W[i, obs])
        coefficients[i, :] = fit.coefficients
        stdev_unscaled[i, fit.kept] = sqrt.(diag(fit.cov_unscaled))
        df_residual[i] = count(obs) - fit.rank
        df_residual[i] > 0 && (sigma[i] = sqrt(r_mean(fit.effects[(fit.rank+1):end] .^ 2)))
    end
    design_fit = ls_fit(X, zeros(narrays))
    (coefficients = coefficients, stdev_unscaled = stdev_unscaled, sigma = sigma, df_residual = df_residual,
     cov_coefficients = design_fit.cov_unscaled, pivot = design_fit.pivot, rank = design_fit.rank)
end

"""
    lm_fit(y, design = nothing; weights = nothing, block = nothing, correlation = nothing, genes = nothing,
           coef_names = nothing) -> MArrayLM

limma's `lmFit` (least squares): a linear model per row of `y` (features × samples, NaN or `missing` for missing
values). `design` is a matrix (columns named by `coef_names`) or a DataFrame of numeric columns; without a design
every row gets its mean. `weights` are observation weights (a matrix), probe weights (one per row) or array weights
(one per sample). Samples of one `block` are correlated by `correlation`, see `duplicate_correlation`. An `EList`
brings its own weights and design.
"""
function lm_fit(y::AbstractMatrix, design = nothing; weights = nothing, block = nothing, correlation = nothing,
                genes = nothing, coef_names = nothing)
    E = nan_matrix(y)
    ngenes, narrays = size(E)
    ngenes == 0 && throw(ArgumentError("expression matrix has zero rows"))
    X, names = design === nothing ? (ones(narrays, 1), ["x1"]) : design_matrix(design, coef_names)
    size(X, 1) == narrays ||
        throw(ArgumentError("row dimension of design doesn't match column dimension of data object"))
    any(isnan, X) && throw(ArgumentError("NAs not allowed in design matrix"))
    ne = non_estimable(X, names)
    ne === nothing || @info "Coefficients not estimable: $(join(ne, " "))"
    W, arrayweights = weights === nothing ? (nothing, false) : as_matrix_weights(weights, ngenes, narrays)
    block !== nothing && correlation === nothing &&
        throw(ArgumentError("the correlation must be set, see duplicate_correlation"))
    fit = block === nothing ? lm_series(E, X, W, arrayweights) :
          gls_series(E, X, W, arrayweights, block, Float64(correlation))
    if size(fit.coefficients, 2) > 1
        partial = count(i -> 0 < count(isnan, view(fit.coefficients, i, :)) < size(fit.coefficients, 2), 1:ngenes)
        partial > 0 && @warn "Partial NA coefficients for $partial probe(s)"
    end
    MArrayLM(; fit..., Amean = row_means(E), design = X, coef_names = names,
             genes = genes === nothing ? string.(1:ngenes) : String.(genes),
             block = block === nothing ? nothing : collect(block),
             correlation = block === nothing ? nothing : Float64(correlation))
end

lm_fit(el::EList, design = nothing; weights = el.weights, block = nothing, correlation = nothing, genes = el.genes,
       coef_names = nothing) =
    lm_fit(el.E, design === nothing ? el.design : design; weights, block, correlation, genes,
           coef_names = design === nothing && coef_names === nothing ? el.design_names : coef_names)
