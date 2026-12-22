# Design matrices and linear functions of contrasts -----
#
# A model string is the right-hand side of an R formula on categorical predictors, e.g. "~ group_" or
# "~ Treatment * Background". Design matrices use treatment coding with the first sorted level as reference, as R.

"The right-hand side of `modelstr` as a StatsModels term, response `.response` as placeholder."
function parse_rhs(modelstr::AbstractString)
    rhs = strip(modelstr)
    startswith(rhs, "~") || throw(ArgumentError("modelstr must start with `~`, not `$modelstr`"))
    formula = Core.eval(@__MODULE__, Meta.parse("StatsModels.@formula(var\".response\" " * rhs * ")"))
    terms = formula.rhs
    # R adds the intercept unless the formula removes it; StatsModels only does so inside a model context
    terms = StatsModels.hasintercept(terms) || StatsModels.omitsintercept(terms) ? terms :
            StatsModels.InterceptTerm{true}() + terms
    StatsModels.MatrixTerm(terms)
end

"Predictor names of a right-hand side, in the order of the formula's main-effect terms."
predictors(rhs) = unique(String[string(t.sym) for t in StatsModels.terms(rhs) if t isa StatsModels.Term])

"Design of a level set: the schema-applied terms and the levels of each predictor."
struct LevelDesign
    terms::Any
    levels::Dict{String,Vector{String}}
end

"Design on the levels present in `annotation`; `nothing` when a predictor has fewer than two levels (R's lm fails)."
function level_design(rhs, annotation::DataFrame, preds::Vector{String})
    levels = Dict(p => sort(unique(annotation[!, p])) for p in preds)
    any(length(l) < 2 for l in values(levels)) && return nothing
    hints = Dict{Symbol,Any}(Symbol(p) => StatsModels.DummyCoding() for p in preds)
    schema = StatsModels.schema(rhs, annotation, hints)
    LevelDesign(StatsModels.apply_schema(rhs, schema), levels)
end

model_matrix(design::LevelDesign, data::DataFrame) = Float64.(StatsModels.modelcols(design.terms, data))

"""
Linear functions of the group means of a design (R's `.linfct_from_model`): one row per factor level (the mean of
the cells containing it) and per cell (`a:b`), rows that repeat an earlier row dropped.
"""
function group_linfct(design::LevelDesign, preds::Vector{String})
    grids = Iterators.product((design.levels[p] for p in preds)...)
    cells = DataFrame([p => String[] for p in preds])
    for combination in grids
        push!(cells, collect(combination))
    end
    cell_names = [join((preds[k] * row[preds[k]] for k in eachindex(preds)), ":") for row in eachrow(cells)]
    X = model_matrix(design, cells)
    order = sortperm(cell_names)
    cell_names, X = cell_names[order], X[order, :]
    parts = split.(cell_names, ":")
    levels = unique(reduce(vcat, parts))
    factor_rows = reduce(vcat, [mean(X[[l in p for p in parts], :]; dims = 1) for l in levels])
    lorder = sortperm(levels)
    names_all = vcat(levels[lorder], cell_names)
    rows_all = vcat(factor_rows[lorder, :], X)
    keep = Int[]
    for i in eachindex(names_all)
        any(rows_all[k, :] == rows_all[i, :] for k in keep) || push!(keep, i)
    end
    (names = String.(names_all[keep]), linfct = rows_all[keep, :])
end

"""
Value of contrast `expr` with group vectors `terms`: a vector, or a string naming the groups the model lacks.
"""
function eval_contrast(expr::AbstractString, terms::Dict{String,Vector{Float64}})
    names = contrast_names(expr)
    isempty(names) && throw(ArgumentError("contrast `$expr` must name at least one group"))
    unknown = setdiff(names, keys(terms))
    isempty(unknown) || return "not in the model: " * join(unknown, ", ")
    eval_contrast_expression(expr, terms)
end

"""
Linear functions of `contrasts` on the coefficients of `design` (R's `.linfct`): one row per contrast that the
design can express, then one `avg_<contrast>` row per contrast, the mean of the groups it compares weighted by
their share of its absolute weight.
"""
function contrast_linfct(design::LevelDesign, preds::Vector{String}, contrasts::Vector{Pair{String,String}})
    groups = group_linfct(design, preds)
    ngroups = length(groups.names)
    terms = Dict{String,Vector{Float64}}()
    for (k, name) in enumerate(groups.names)
        e = zeros(ngroups)
        e[k] = 1
        terms[name] = e
    end
    computed = String[]
    for (name, expr) in contrasts
        value = eval_contrast(expr, terms)
        value isa String && continue
        terms[name] = value
        push!(computed, name)
    end
    weights = isempty(computed) ? zeros(0, ngroups) : reduce(vcat, (terms[c]' for c in computed))
    shares = abs.(weights) ./ sum(abs.(weights); dims = 2)
    (names = vcat(computed, "avg_" .* computed), linfct = vcat(weights, shares) * groups.linfct)
end
