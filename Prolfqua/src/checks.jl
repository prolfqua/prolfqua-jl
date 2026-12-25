# Input checks, as R prolfqua's conditions.R and the `.setup` of its facades: invalid input stops before the fit.

examples(ids::Vector{String}) = string(join(first(ids, 5), ", "), length(ids) > 5 ? ", ..." : "")
key_ids(data::AbstractDataFrame, keys::Vector{String}) = unique(replace.(unite_keys(data, keys), "\r" => "~"))
quoted(names) = join(("`$n`" for n in names), ", ")

"One row per file and hierarchy key (R's `.assert_unique_keys`)."
function assert_unique_keys(data::DataFrame, keys::Vector{String})
    groups = groupby(data, keys)
    length(groups) == nrow(data) && return
    repeated = [parentindices(g)[1][1] for g in groups if nrow(g) > 1]
    throw(ArgumentError("More than one row for $(length(repeated)) combinations of $(quoted(keys)), e.g. " *
                        examples(key_ids(data[repeated, :], keys)) * ". Each hierarchy key must be observed at most " *
                        "once per sample; aggregate or deduplicate the rows first."))
end

"""
Rows, a finite response and complete keys (R's `.assert_model_input`). `missing` marks a missing observation; NaN and
Inf are errors.
"""
function assert_model_input(lfq::LFQData)
    data = lfq.data
    nrow(data) == 0 && throw(ArgumentError("lfqdata must have at least one row"))
    nonfinite = findall(v -> !ismissing(v) && !isfinite(v), data[!, response(lfq)])
    isempty(nonfinite) ||
        throw(ArgumentError("Response `$(response(lfq))` has $(length(nonfinite)) non-finite values (Inf, -Inf or " *
                            "NaN), e.g. $(examples(key_ids(data[nonfinite, :], relevant_hierarchy_keys(lfq)))). " *
                            "Remove or replace them before modelling; `missing` marks a missing observation."))
    assert_complete_columns(lfq, unique(vcat(file_name(lfq), sample_name(lfq), factor_keys(lfq), hierarchy_keys(lfq))))
end

"The key columns and the columns a model names have a value in every row."
function assert_complete_columns(lfq::LFQData, columns::Vector{String})
    incomplete = filter(c -> any(ismissing, lfq.data[!, c]), columns)
    isempty(incomplete) ||
        throw(ArgumentError("Key or model columns contain missing values: $(quoted(incomplete)). " *
                            "Every row needs hierarchy, factor and sample values."))
end

"A sample has one file: with two, an aggregated value would belong to neither."
function assert_one_file_per_sample(lfq::LFQData)
    files = unique(lfq.data[!, unique([sample_name(lfq), file_name(lfq)])])
    repeated = unique(files[nonunique(files, sample_name(lfq)), sample_name(lfq)])
    isempty(repeated) ||
        throw(ArgumentError("aggregation needs one file per sample; several files have the `$(sample_name(lfq))` " *
                            examples(string.(repeated))))
end

"A response on the log scale (R's `.assert_log_scale`)."
assert_log_scale(lfq::LFQData) = is_transformed(lfq) ||
    throw(ArgumentError("lfqdata must be log-transformed; use transform_lfqdata(), or set `is_response_transformed` " *
                        "in the configuration of a response that is already on the log scale"))

"The modelled feature is the lowest hierarchy level (R's `.assert_aggregated_facade_input`)."
assert_aggregated(lfq::LFQData) = relevant_hierarchy_keys(lfq) == hierarchy_keys(lfq) ||
    throw(ArgumentError("the model needs aggregated data: the hierarchy goes down to `$(last(hierarchy_keys(lfq)))`, " *
                        "but `$(join(relevant_hierarchy_keys(lfq), "~"))` is modelled. Use aggregate_lfqdata() first."))

"There is a hierarchy level below the modelled feature (R's `.check_aggregatable`)."
assert_aggregatable(lfq::LFQData) = length(relevant_hierarchy_keys(lfq)) < length(hierarchy_keys(lfq)) ||
    throw(ArgumentError("lfqdata needs a hierarchy level below `$(join(relevant_hierarchy_keys(lfq), "~"))` to aggregate " *
                        "from; hierarchy_depth must be below the number of hierarchy levels"))

"The formula names columns of the data (R's `.as_model_rhs`)."
function assert_formula_columns(lfq::LFQData, formula::ModelFormula)
    unknown = setdiff(predictors(formula), names(lfq.data))
    isempty(unknown) ||
        throw(ArgumentError("modelstr must name columns of lfqdata; `$(formula.modelstr)` names $(quoted(unknown))"))
    isempty(formula.terms) && throw(ArgumentError("modelstr must name at least one column, not `$(formula.modelstr)`"))
end

"""
Contrasts name groups with observations (a factor followed by a level, `group_A`, or `a:b` of those) or earlier
contrasts, and do not cancel (R's `.assert_contrast_groups`). Their names are unique, and none is that of the average
abundance of another contrast, `avg_` followed by its name.
"""
function assert_contrast_groups(lfq::LFQData, contrasts::Vector{Pair{String,String}})
    clashing = filter(n -> count(==(n), first.(contrasts)) > 1 || n in "avg_" .* first.(contrasts), first.(contrasts))
    isempty(clashing) ||
        throw(ArgumentError("contrasts must have unique names, none of them `avg_` followed by the name of another " *
                            "contrast; not $(quoted(unique(clashing)))"))
    observed = .!ismissing.(lfq.data[!, response(lfq)])
    factors = factor_keys(lfq)
    with_data = Set(f * string(level) for f in factors for level in unique(lfq.data[observed, f]))
    used = Dict(name => contrast_names(expr) for (name, expr) in contrasts)
    groups = setdiff(unique(reduce(vcat, values(used))), first.(contrasts))
    vectors = Dict(g => Float64.(groups .== g) for g in groups)
    for (k, (name, expr)) in enumerate(contrasts)
        isempty(used[name]) && throw(ArgumentError("contrast `$name` ($expr) must name at least one group"))
        tokens = unique(reduce(vcat, split.(setdiff(used[name], first.(contrasts[1:(k-1)])), ":"); init = String[]))
        unknown = filter(t -> !any(f -> startswith(t, f), factors), tokens)
        isempty(unknown) ||
            throw(ArgumentError("contrasts must name only groups (a factor followed by a level) or earlier " *
                                "contrasts; contrast `$name` ($expr) names $(quoted(unknown)); factors: " *
                                join(factors, ", ")))
        without_data = setdiff(tokens, with_data)
        isempty(without_data) ||
            throw(ArgumentError("contrasts must name only groups with samples; contrast `$name` ($expr) names " *
                                "$(quoted(without_data)); groups with samples: " *
                                join(sort(collect(with_data)), ", ")))
        weights = eval_contrast_expression(expr, vectors)
        all(==(0), weights) &&
            throw(ArgumentError("contrasts must put a non-zero weight on at least one group; the groups of " *
                                "contrast `$name` ($expr) cancel"))
        vectors[name] = weights
    end
end

"The design has full rank across all samples (R's `.assert_full_rank_design`)."
function assert_full_rank_design(formula::ModelFormula, annotation::DataFrame)
    constant = filter(p -> length(unique(annotation[!, p])) < 2, predictors(formula))
    isempty(constant) || throw(ArgumentError("predictors need at least two levels; $(quoted(constant)) has one"))
    design = something(level_design(formula, annotation))
    X = model_matrix(design, annotation)
    kept = qr_rank_columns(X)
    length(kept) == size(X, 2) && return
    aliased = StatsModels.coefnames(design.terms)[setdiff(axes(X, 2), kept)]
    throw(ArgumentError("The design `$(formula.modelstr)` is not of full rank across the $(nrow(annotation)) " *
                        "samples: $(quoted(aliased)) are linear combinations of the other columns (collinear " *
                        "or empty factor combinations). Remove or merge the aliased factors."))
end

"Some feature has all coefficients and more than one residual degree of freedom (R's `.matrix_lm_complete_design`)."
function assert_estimable_fit(fits)
    fitted = FeatureFit[f for f in fits if f !== nothing]
    isempty(fitted) && throw(ArgumentError("No feature has an lm fit, so there are no contrasts."))
    full = maximum(f.rank for f in fitted)
    any(f -> f.rank == full && f.df_residual > 1, fitted) ||
        throw(ArgumentError("No feature with all coefficients estimated has more than one residual degree of freedom."))
end
