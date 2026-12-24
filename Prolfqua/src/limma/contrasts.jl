# Contrasts: limma's makeContrasts, contrasts.fit and column subsetting of fits ([.MArrayLM), and the parser for
# contrast expressions (+ - * / and parentheses over level names; names with other characters in backticks).

"Tokens of a contrast expression: `operators` as `Char`, `(:name, String)` and `(:number, Float64)`."
function tokenize_contrast(expr::AbstractString; operators::AbstractString = "+-*/()")
    tokens = Any[]
    s = collect(expr)
    i = 1
    while i <= length(s)
        ch = s[i]
        if isspace(ch)
            i += 1
        elseif ch in operators
            push!(tokens, ch)
            i += 1
        elseif ch == '`'
            j = findnext(==('`'), s, i + 1)
            j === nothing && throw(ArgumentError("unclosed backtick in `$expr`"))
            push!(tokens, (:name, String(s[(i+1):(j-1)])))
            i = j + 1
        elseif isdigit(ch) || (ch == '.' && i < length(s) && isdigit(s[i+1]))
            j = i
            while j <= length(s) && (isdigit(s[j]) || s[j] == '.')
                j += 1
            end
            push!(tokens, (:number, parse(Float64, String(s[i:(j-1)]))))
            i = j
        elseif isletter(ch) || ch == '.'
            j = i
            while j <= length(s) && (isletter(s[j]) || isdigit(s[j]) || s[j] in ('_', '.'))
                j += 1
            end
            push!(tokens, (:name, String(s[i:(j-1)])))
            i = j
        else
            throw(ArgumentError("only $(join(operators, " ")) may stand between names, not `$ch` in `$expr`"))
        end
    end
    tokens
end

"Names in a contrast expression."
contrast_names(expr::AbstractString) = [t[2] for t in tokenize_contrast(expr) if t isa Tuple && t[1] == :name]

"""
Value of contrast `expr` given a vector for each name in `terms` (a number if the expression has no names).
Unknown names are an error.
"""
function eval_contrast_expression(expr::AbstractString, terms::Dict{String,Vector{Float64}})
    tokens = tokenize_contrast(expr)
    pos = Ref(1)
    peek() = pos[] <= length(tokens) ? tokens[pos[]] : nothing
    function next!()
        pos[] > length(tokens) && throw(ArgumentError("cannot parse contrast `$expr`"))
        t = tokens[pos[]]
        pos[] += 1
        t
    end
    function primary()
        t = next!()
        if t == '('
            v = sum_expr()
            next!() == ')' || throw(ArgumentError("unbalanced parentheses in `$expr`"))
            return v
        end
        t == '-' && return -primary()
        t == '+' && return primary()
        t isa Tuple || throw(ArgumentError("cannot parse contrast `$expr`"))
        t[1] == :number && return t[2]
        haskey(terms, t[2]) || throw(ArgumentError("`$(t[2])` in contrast `$expr` is not a level"))
        terms[t[2]]
    end
    function product()
        v = primary()
        while peek() in ('*', '/')
            v = next!() == '*' ? v .* primary() : v ./ primary()
        end
        v
    end
    function sum_expr()
        v = product()
        while peek() in ('+', '-')
            v = next!() == '+' ? v .+ product() : v .- product()
        end
        v
    end
    value = sum_expr()
    pos[] <= length(tokens) && throw(ArgumentError("cannot parse contrast `$expr`"))
    value
end

"Contrast matrix of `make_contrasts`: one row per level (coefficient), one column per contrast."
struct ContrastMatrix
    matrix::Matrix{Float64}
    levels::Vector{String}
    names::Vector{String}
end

"""
    make_contrasts(contrasts, levels) -> ContrastMatrix

limma's `makeContrasts(contrasts = ..., levels = ...)`: `contrasts` are expressions in the level names, as strings or
as `name => expression` pairs; `levels` are the coefficient names of the fit.
"""
function make_contrasts(contrasts::AbstractVector, levels::AbstractVector{<:AbstractString})
    levels = String.(levels)
    isempty(levels) && throw(ArgumentError("No levels to construct contrasts from"))
    if levels[1] == "(Intercept)"
        levels[1] = "Intercept"
        @info "Renaming (Intercept) to Intercept"
    end
    n = length(levels)
    terms = Dict(levels[i] => Float64.(1:n .== i) for i in 1:n)
    names = [c isa Pair ? String(first(c)) : String(c) for c in contrasts]
    exprs = [c isa Pair ? String(last(c)) : String(c) for c in contrasts]
    matrix = zeros(n, length(exprs))
    for (j, e) in enumerate(exprs)
        matrix[:, j] .= eval_contrast_expression(e, terms)
    end
    ContrastMatrix(matrix, levels, names)
end

cov2cor(V::AbstractMatrix) = (s = 1 ./ sqrt.(diag(V)); c = s .* V .* s'; c[diagind(c)] .= 1; c)
lower_triangle(A::AbstractMatrix) = [A[i, j] for j in axes(A, 2) for i in axes(A, 1) if i > j]

"""
    contrasts_fit(fit, contrasts; names = nothing, levels = nothing)
    contrasts_fit(fit, cm::ContrastMatrix)
    contrasts_fit(fit; coefficients)

limma's `contrasts.fit`: coefficients and their unscaled standard deviations for the contrasts (columns of the
contrast matrix, rows matching the coefficients), or the fit reduced to the given coefficients.
"""
function contrasts_fit(fit::MArrayLM, contrasts::AbstractMatrix{<:Real}; names = nothing, levels = nothing)
    C = Matrix{Float64}(contrasts)
    any(isnan, C) && throw(ArgumentError("NAs not allowed in contrasts"))
    ncoef = size(fit.coefficients, 2)
    size(C, 1) == ncoef ||
        throw(ArgumentError("Number of rows of contrast matrix must match number of coefficients in fit"))
    size(C, 2) > 0 || throw(ArgumentError("contrast matrix has no columns"))
    if levels !== nothing
        rn = String.(levels)
        cn = copy(fit.coef_names)
        rn[1] == "(Intercept)" && (rn[1] = "Intercept")
        cn[1] == "(Intercept)" && (cn[1] = "Intercept")
        rn == cn || @warn "row names of contrasts don't match col names of coefficients"
    end
    contrast_names = names === nothing ? string.(1:size(C, 2)) : String.(names)

    coefficients = fit.coefficients
    stdev = fit.stdev_unscaled
    cov = fit.cov_coefficients
    if cov === nothing
        @warn "cov.coefficients not found in fit - assuming coefficients are orthogonal"
        cov = diagm(vec(sum(stdev .^ 2; dims = 1)) ./ size(stdev, 1))
    end
    cormatrix = cov2cor(cov)
    r = size(cormatrix, 1)
    if r < ncoef
        fit.pivot === nothing && throw(ArgumentError("cor.coef not full rank but pivot column not found in fit"))
        est = fit.pivot[1:r]
        any(!=(0), C[setdiff(1:ncoef, est), :]) &&
            throw(ArgumentError("trying to take contrast of non-estimable coefficient"))
        C = C[est, :]
        coefficients = coefficients[:, est]
        stdev = stdev[:, est]
    end
    used = findall(i -> any(!=(0), view(C, i, :)), 1:size(C, 1))
    if length(used) < size(C, 1)
        C = C[used, :]
        coefficients = coefficients[:, used]
        stdev = stdev[:, used]
        cov = cov[used, used]
        cormatrix = cormatrix[used, used]
    end
    na_coef = any(isnan, coefficients)
    if na_coef
        missing_coef = isnan.(coefficients)
        coefficients = copy(coefficients)
        stdev = copy(stdev)
        coefficients[missing_coef] .= 0
        stdev[missing_coef] .= 1e30
    end
    new_coefficients = coefficients * C
    orthog = length(cormatrix) < 2 || all(v -> abs(v) < 1e-14, lower_triangle(cormatrix))
    RC = cholesky(Symmetric(cov)).U * C
    new_cov = RC' * RC
    if orthog
        new_stdev = sqrt.(stdev .^ 2 * C .^ 2)
    else
        R = cholesky(Symmetric(cormatrix)).U
        new_stdev = ones(size(new_coefficients))
        for i in axes(stdev, 1)
            RUC = R * (stdev[i, :] .* C)
            new_stdev[i, :] = sqrt.(vec(sum(RUC .^ 2; dims = 1)))
        end
    end
    if na_coef
        big = new_stdev .> 1e20
        new_coefficients[big] .= NaN
        new_stdev[big] .= NaN
    end
    update(fit; coefficients = new_coefficients, stdev_unscaled = new_stdev, cov_coefficients = new_cov,
           contrasts = Matrix{Float64}(contrasts), coef_names = contrast_names, t = nothing, p_value = nothing,
           lods = nothing, F = nothing, F_p_value = nothing)
end

contrasts_fit(fit::MArrayLM, cm::ContrastMatrix) = contrasts_fit(fit, cm.matrix; names = cm.names, levels = cm.levels)

function contrasts_fit(fit::MArrayLM; coefficients)
    subset_coefficients(fit, coefficient_index(fit, coefficients))
end

"Column positions of `coef` (names or positions) in `fit`."
function coefficient_index(fit::MArrayLM, coef)
    map(coef isa AbstractVector ? coef : [coef]) do c
        c isa Integer && return Int(c)
        j = findfirst(==(String(c)), fit.coef_names)
        j === nothing && throw(ArgumentError("coefficient `$c` not found"))
        j
    end
end

"""
`fit` reduced to the coefficients `j` (limma's `fit[, j]`); the F-statistic is recomputed for them.
"""
function subset_coefficients(fit::MArrayLM, j::Vector{Int})
    ncoef = size(fit.coefficients, 2)
    cov = fit.cov_coefficients
    jj = j
    if cov !== nothing && size(cov, 2) < ncoef
        fit.pivot === nothing && throw(ArgumentError("design matrix not of full rank but pivot is missing"))
        estimable = fit.pivot[1:size(cov, 2)]
        all(in(estimable), j) || throw(ArgumentError("Subsetting to non-estimable coefficients is not allowed."))
        jj = findall(in(j), fit.pivot)
    end
    contrasts = fit.contrasts === nothing ? Matrix{Float64}(I, ncoef, ncoef) : fit.contrasts
    cols(m) = m === nothing ? nothing : m[:, j]
    sub = update(fit; coefficients = fit.coefficients[:, j], stdev_unscaled = fit.stdev_unscaled[:, j],
                 t = cols(fit.t), p_value = cols(fit.p_value), lods = cols(fit.lods),
                 cov_coefficients = cov === nothing ? nothing : cov[jj, jj], contrasts = contrasts[:, j],
                 var_prior = fit.var_prior === nothing ? nothing : fit.var_prior[j], coef_names = fit.coef_names[j])
    (fit.F === nothing || sub.t === nothing) && return sub
    if isempty(j)
        return update(sub; F = nothing, F_p_value = nothing)
    end
    df = fit.df_prior === nothing ? Inf : fit.df_prior .+ fit.df_residual
    F, df1, df2 = fstat(sub.t, sub.cov_coefficients, df)
    p = first(df2) > 1e6 ? pchisq_upper.(df1 .* F, df1) : pf_upper.(F, df1, df2)
    update(sub; F = F, F_p_value = p)
end
