# Result tables: limma's topTable (.topTableT for one coefficient, .topTableF for several), topTreat and
# decideTests (methods "separate" and "global").

"R's `make.unique`: a repeated name gets the suffix `.1`, `.2`, ..."
function unique_names(names::Vector{String})
    out = String[]
    for name in names
        candidate, k = name, 0
        while candidate in out || (k > 0 && candidate in names)
            k += 1
            candidate = "$name.$k"
        end
        push!(out, candidate)
    end
    out
end

to_missing_column(v::AbstractVector{Float64}) = any(isnan, v) ? [isnan(x) ? missing : x for x in v] : v

"""
    top_table(fit; coef = nothing, number = 10, adjust_method = "BH", sort_by = "B", resort_by = nothing,
              p_value = 1, fc = nothing, lfc = nothing, confint = false) -> DataFrame

limma's `topTable`: the top features for one coefficient (columns ID, logFC, CI.L, CI.R, AveExpr, t, P.Value,
adj.P.Val, B) or, for several coefficients, by moderated F (ID, one column per coefficient, AveExpr, F, P.Value,
adj.P.Val; repeated names get the suffix `.1`). `coef` takes names or positions; `number = Inf` returns all features;
`confint` is `true` (95%) or a level.
"""
function top_table(fit::MArrayLM; coef = nothing, number::Real = 10, adjust_method::AbstractString = "BH",
                   sort_by::AbstractString = "B", resort_by = nothing, p_value::Real = 1, fc = nothing,
                   lfc = nothing, confint::Union{Bool,Real} = false)
    fit.t === nothing && fit.F === nothing && throw(ArgumentError("Need to run ebayes or treat first"))
    ncoef = size(fit.coefficients, 2)
    if coef === nothing
        if fit.treat_lfc === nothing
            coef = collect(1:ncoef)
            intercept = findfirst(==("(Intercept)"), fit.coef_names)
            if intercept !== nothing
                deleteat!(coef, intercept)
                @info "Removing intercept from test coefficients"
            end
        else
            coef = ncoef
        end
    end
    coef = coefficient_index(fit, coef)
    if fc === nothing
        lfc = lfc === nothing ? 0.0 : Float64(lfc)
    else
        fc < 1 && throw(ArgumentError("fc must be greater than or equal to 1"))
        lfc = log2(fc)
    end
    if length(coef) > 1
        fit.treat_lfc === nothing ||
            throw(ArgumentError("Treat p-values can only be displayed for single coefficients"))
        coef = unique(coef)
        length(coef) < ncoef && (fit = subset_coefficients(fit, coef))
        return top_table_f(fit; number, adjust_method, sort_by = sort_by == "B" ? "F" : sort_by, p_value, lfc)
    end
    top_table_t(fit, coef[1]; number, adjust_method, sort_by, resort_by, p_value, lfc, confint)
end

const SORT_ALIASES = Dict("M" => "logFC", "A" => "AveExpr", "Amean" => "AveExpr", "T" => "t", "p" => "P")

function top_table_t(fit::MArrayLM, coef::Int; number::Real, adjust_method::AbstractString,
                     sort_by::AbstractString, resort_by, p_value::Real, lfc::Real, confint::Union{Bool,Real})
    sort_by = get(SORT_ALIASES, sort_by, sort_by)
    sort_by in ("logFC", "AveExpr", "P", "t", "B", "none") || throw(ArgumentError("unknown sort_by \"$sort_by\""))
    resort_by === nothing || (resort_by = get(SORT_ALIASES, resort_by, resort_by))
    A = fit.Amean
    A === nothing && sort_by == "AveExpr" &&
        throw(ArgumentError("Cannot sort by A-values as these have not been given"))
    include_B = fit.lods !== nothing
    if !include_B
        sort_by == "B" && throw(ArgumentError("Trying to sort_by B, but B-statistic (lods) not found in fit"))
        resort_by == "B" && throw(ArgumentError("Trying to resort_by B, but B-statistic (lods) not found in fit"))
    end
    t_all, p_all = fit.t, fit.p_value
    (t_all === nothing || p_all === nothing) && throw(ArgumentError("Need to run ebayes or treat first"))
    genes = fit.genes
    M = fit.coefficients[:, coef]
    tstat = t_all[:, coef]
    P = p_all[:, coef]
    B = include_B ? fit.lods[:, coef] : Float64[]
    adjP = p_adjust(P; method = adjust_method)
    margin = Float64[]
    if confint !== false
        alpha = confint isa Bool ? 0.975 : (1 + confint) / 2
        margin = sqrt.(fit.s2_post) .* fit.stdev_unscaled[:, coef] .* qt_lower.(alpha, fit.df_total)
    end
    if p_value < 1 || lfc > 0
        sig = (adjP .<= p_value) .& (abs.(M) .>= lfc)
        any(sig) || return DataFrame()
        genes, M, tstat, P, adjP = genes[sig], M[sig], tstat[sig], P[sig], adjP[sig]
        A === nothing || (A = A[sig])
        include_B && (B = B[sig])
        isempty(margin) || (margin = margin[sig])
    end
    number = Int(min(number, length(M)))
    number < 1 && return DataFrame()
    ord = sort_by == "logFC" ? r_order(abs.(M); decreasing = true) :
          sort_by == "AveExpr" ? r_order(something(A); decreasing = true) :
          sort_by == "P" ? r_order(P) :
          sort_by == "t" ? r_order(abs.(tstat); decreasing = true) :
          sort_by == "B" ? r_order(B; decreasing = true) : collect(1:length(M))
    top = ord[1:number]
    tab = DataFrame(ID = genes[top], logFC = M[top])
    if !isempty(margin)
        tab[!, "CI.L"] = M[top] .- margin[top]
        tab[!, "CI.R"] = M[top] .+ margin[top]
    end
    A === nothing || (tab[!, "AveExpr"] = A[top])
    tab[!, "t"] = tstat[top]
    tab[!, "P.Value"] = P[top]
    tab[!, "adj.P.Val"] = adjP[top]
    include_B && (tab[!, "B"] = B[top])
    if resort_by !== nothing
        column = Dict("logFC" => "logFC", "AveExpr" => "AveExpr", "P" => "P.Value", "t" => "t", "B" => "B")[resort_by]
        tab = tab[r_order(tab[!, column]; decreasing = resort_by != "P"), :]
    end
    for c in names(tab)[2:end]
        tab[!, c] = to_missing_column(tab[!, c])
    end
    tab
end

function top_table_f(fit::MArrayLM; number::Real, adjust_method::AbstractString, sort_by::AbstractString,
                     p_value::Real, lfc::Real)
    F, Fp = fit.F, fit.F_p_value
    (F === nothing || Fp === nothing) && throw(ArgumentError("F-statistics not found in fit"))
    sort_by in ("F", "none") || throw(ArgumentError("sort_by must be \"F\" or \"none\" for several coefficients"))
    M = fit.coefficients
    genes = fit.genes
    A = fit.Amean
    adjP = p_adjust(Fp; method = adjust_method)
    if lfc > 0 || p_value < 1
        big = lfc > 0 ? vec(any(abs.(M) .> lfc; dims = 2)) : trues(length(F))
        sig = p_value < 1 ? adjP .<= p_value : trues(length(F))
        keep = big .& sig
        if !all(keep)
            M, genes, F, Fp, adjP = M[keep, :], genes[keep], F[keep], Fp[keep], adjP[keep]
            A === nothing || (A = A[keep])
        end
    end
    number = Int(min(number, size(M, 1)))
    number < 1 && return DataFrame()
    o = sort_by == "F" ? r_order(Fp)[1:number] : collect(1:number)
    columns = Pair{String,AbstractVector}["ID" => genes[o]]
    append!(columns, [name => M[o, j] for (j, name) in enumerate(fit.coef_names)])
    A === nothing || push!(columns, "AveExpr" => A[o])
    push!(columns, "F" => F[o], "P.Value" => Fp[o], "adj.P.Val" => adjP[o])
    tab = DataFrame(unique_names(first.(columns)) .=> last.(columns))
    for c in names(tab)[2:end]
        tab[!, c] = to_missing_column(tab[!, c])
    end
    tab
end

"""
    top_treat(fit; coef = 1, sort_by = "p", resort_by = nothing, kwargs...)

limma's `topTreat`: `top_table` of a `treat` fit for one coefficient, sorted by p-value.
"""
function top_treat(fit::MArrayLM; coef = 1, sort_by::AbstractString = "p", resort_by = nothing, kwargs...)
    if coef isa AbstractVector && length(coef) > 1
        coef = first(coef)
        @warn "Treat is for single coefficients: only first value of coef being used"
    end
    sort_by == "B" && throw(ArgumentError("Trying to sort_by B, but treat doesn't produce a B-statistic"))
    resort_by == "B" && throw(ArgumentError("Trying to resort_by B, but treat doesn't produce a B-statistic"))
    top_table(fit; coef, sort_by, resort_by, kwargs...)
end

"""
    decide_tests(fit; method = "separate", adjust_method = "BH", p_value = 0.05, lfc = 0) -> Matrix

limma's `decideTests` for a fit: -1 (down), 0 or 1 (up) per feature and coefficient, `missing` where the p-value is
missing. `method = "separate"` adjusts each coefficient on its own, `"global"` all together.
"""
function decide_tests(fit::MArrayLM; method::AbstractString = "separate", adjust_method::AbstractString = "BH",
                      p_value::Real = 0.05, lfc::Real = 0)
    fit.p_value === nothing && (fit = ebayes(fit))
    method in ("separate", "global") ||
        throw(ArgumentError("decide_tests: method \"$method\" is not ported; use \"separate\" or \"global\""))
    adjust_method == "fdr" && (adjust_method = "BH")
    adjust_method in ("none", "bonferroni", "holm", "BH", "BY") ||
        throw(ArgumentError("decide_tests: unknown adjust_method \"$adjust_method\""))
    p = copy(something(fit.p_value))
    if method == "separate"
        for j in axes(p, 2)
            p[:, j] = p_adjust(p[:, j]; method = adjust_method)
        end
    else
        p[:] = p_adjust(vec(p); method = adjust_method)
    end
    coefficients = fit.coefficients
    result = Matrix{Union{Missing,Int}}(missing, size(p))
    for k in eachindex(p)
        (isnan(p[k]) || isnan(coefficients[k])) && continue
        result[k] = Int(sign(coefficients[k])) * (p[k] < p_value)
        lfc > 0 && abs(coefficients[k]) <= lfc && (result[k] = 0)
    end
    result
end
