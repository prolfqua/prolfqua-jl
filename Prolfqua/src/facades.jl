# Facades: one modelling method each, registered by name (R prolfqua's FACADE_REGISTRY) -----

"A modelling method of `build_contrast_analysis`; subtypes implement `fit_contrasts(facade, lfq, modelstr, contrasts)`."
abstract type AbstractFacade end

"""
The checks before every fit (the `.setup` of R's facades), then the parsed formula and the cell grid of `lfq`. A `nested`
method takes data with a hierarchy level below the modelled feature, the others aggregated data. `factors` are further
sample factors the method needs.
"""
function model_input(lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}};
                     nested::Bool = false, factors::Vector{String} = String[])
    assert_model_input(lfq)
    nested ? assert_aggregatable(lfq) : assert_aggregated(lfq)
    formula = parse_formula(modelstr)
    assert_formula_columns(lfq, formula)
    assert_complete_columns(lfq, predictors(formula))
    assert_contrast_groups(lfq, contrasts)
    grid = CellGrid(lfq, union(predictors(formula), factors); keys = hierarchy_keys(lfq))
    assert_full_rank_design(formula, grid.annotation)
    formula, grid
end

"""
    LMFacade(weights)

Per-feature linear model with moderated Wald contrasts (R prolfqua method `"lm"`). `weights` names the column of
per-observation weights; `nothing` fits unweighted.
"""
struct LMFacade <: AbstractFacade
    weights::Union{Nothing,String}
end

function fit_contrasts(f::LMFacade, lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}})
    formula, grid = model_input(lfq, modelstr, contrasts)
    y = cells(grid, response(lfq))
    w = something(weight_cells(grid, f.weights), ones(size(y)))
    warn_negative_weights(grid, y, w)
    select!(moderated_wald_contrasts(fit_features(grid, formula, y, w), contrasts, modelstr), Not("lod_weight_sum"))
end

"The moderated contrasts of per-feature fits."
function moderated_wald_contrasts(fitted, contrasts::Vector{Pair{String,String}}, modelstr::AbstractString)
    assert_estimable_fit(fitted.fits)
    result = wald_contrasts(fitted, contrasts)
    nrow(result) == 0 && throw(ArgumentError("the model `$modelstr` has none of the groups the contrasts name"))
    moderate_contrasts(result)
end

const FACADE_REGISTRY = Dict{String,NamedTuple}()

"""
    register_facade(name, constructor; params)

Register a modelling method: `constructor(lfq; params...)` returns an `AbstractFacade`; `params` lists the method's
parameters with their defaults (a function of the LFQData where the default depends on it).

A package that adds a method registers it in its `__init__` function, which runs when the package is loaded:

```julia
module MyMethods
using Prolfqua
__init__() = register_facade("my_method", (lfq; span = 0.5) -> MyFacade(span); params = (span = 0.5,))
end
```

At the top level of a module the call runs only while the package is precompiled, and the method is not there afterwards.
"""
function register_facade(name::String, constructor; params::NamedTuple = NamedTuple())
    FACADE_REGISTRY[name] = (constructor = constructor, params = params)
    nothing
end

"Registered modelling methods with their parameters."
list_facades() = Dict(name => entry.params for (name, entry) in FACADE_REGISTRY)

register_facade("lm", (lfq; weights = nr_children_col(lfq)) -> LMFacade(weights);
                params = (weights = "nr_children_col(lfqdata)",))

"Result of `build_contrast_analysis`: the method, its input and the contrast table."
struct ContrastAnalysis
    method::String
    facade::AbstractFacade
    lfqdata::LFQData
    modelstr::String
    contrasts::Vector{Pair{String,String}}
    contrast_table::DataFrame
end

"""
    build_contrast_analysis(lfqdata, modelstr, contrasts; method = "lm")

Fit `modelstr` (e.g. `"~ group_"`) per feature with a registered method and compute `contrasts`, pairs of name and
expression on group names such as `"A_vs_Ctrl" => "group_A - group_Ctrl"`. `method` is a method name or a
NamedTuple `(name = "lm", weights = nothing)` with parameters; `list_facades()` lists methods and parameters. Results:
`get_contrasts(analysis)`, and `get_missing(analysis)` for what could not be estimated.
"""
function build_contrast_analysis(lfqdata::LFQData, modelstr::AbstractString, contrasts;
                                 method::Union{String,NamedTuple} = "lm")
    spec = method isa String ? (name = method,) : method
    haskey(spec, :name) || throw(ArgumentError("method needs a `name`"))
    name = String(spec.name)
    haskey(FACADE_REGISTRY, name) ||
        throw(ArgumentError("unknown method \"$name\"; registered: $(join(sort(collect(keys(FACADE_REGISTRY))), ", "))"))
    entry = FACADE_REGISTRY[name]
    params = Base.structdiff(spec, NamedTuple{(:name,)})
    unknown = setdiff(keys(params), keys(entry.params))
    isempty(unknown) || throw(ArgumentError("method \"$name\" takes no parameter $(join(unknown, ", "))"))
    contrast_pairs = Pair{String,String}[String(k) => String(v) for (k, v) in contrasts]
    isempty(contrast_pairs) && throw(ArgumentError("contrasts must not be empty"))
    facade = entry.constructor(lfqdata; params...)
    needs_log(facade) && assert_log_scale(lfqdata)
    table = fit_contrasts(facade, lfqdata, modelstr, contrast_pairs)
    table = table[.!isnan.(table.estimate), :]
    insertcols!(table, 1, "model_name" => fill(name, nrow(table)))
    select!(table, "model_name", "estimate_type", Not(["model_name", "estimate_type"]))
    ContrastAnalysis(name, facade, lfqdata, String(modelstr), contrast_pairs, table)
end

needs_log(::AbstractFacade) = true

"Contrast table of an analysis; missing values as `missing`."
get_contrasts(a::ContrastAnalysis) = mapcols(c -> eltype(c) <: AbstractFloat ? to_missing.(c) : c, a.contrast_table)

"The features and contrasts of an analysis without an estimate, one row per pair, sorted."
function get_missing(a::ContrastAnalysis)
    keys = relevant_hierarchy_keys(a.lfqdata)
    expected = crossjoin(unique(a.lfqdata.data[!, keys]), DataFrame(contrast = first.(a.contrasts)))
    sort!(antijoin(expected, a.contrast_table; on = [keys; "contrast"]))
end
