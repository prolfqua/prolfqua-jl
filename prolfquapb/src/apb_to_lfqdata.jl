const LFQ_SETS = [
    "apb_alpha", "abundance_alpha", "confidence_alpha", "evidence_alpha", "obs_annotation_alpha",
    "fasta_peptides_alpha", "fasta_proteins_alpha", "fasta_inference_alpha",
]

apb_catalog(result) = DataCatalog(result, intersect(LFQ_SETS, answering_sets(result))...)
apb_column(field, primary = nothing) = field == "X" ? primary : replace(field, r"^v:" => "")

# APB matrices are run × feature. Julia's column-major order gives all runs for each feature, as in R.
function apb_long(raw, fields, factors, var_fields, layer_fields)
    runs = repeat(raw.obs_names; outer = length(raw.var_names))
    data = DataFrame("raw.file" => runs, "sampleName" => runs)
    for (name, key) in factors
        data[!, name] = repeat(fields.obs[key]; outer = length(raw.var_names))
    end
    for (name, key) in var_fields
        data[!, name] = repeat(fields.var[key]; inner = length(raw.obs_names))
    end
    for field in layer_fields
        matrix = field == "X" ? raw.X : fields.layers[field]
        data[!, apb_column(field, raw.primary_layer)] = vec(matrix)
    end
    data
end

"""
    LFQData_from_apb(result; level, hierarchy, response, factors,
                     ident_q_value = nothing, nr_children = nothing, columns = [])

Read a level from an APB Parquet directory or a parsed APB result into a Prolfqua `LFQData`.
Pass `hierarchy`, `factors` and `columns` as ordered pairs of output names and catalog keys.
Use `"v:field"` for a literal field and `"X"` for the primary layer. Each run is both the
file and the sample. The optional `columns` stay in the long table without a configured role.

```julia
LFQData_from_apb(path; level = "peptidoform_ion",
    hierarchy = ["protein_Id" => "protein_assignment", "peptide_Id" => "peptide",
                 "precursor_Id" => "peptidoform_ion"],
    response = "intensity", factors = ["group." => "group"], ident_q_value = "q_value")
```
"""
function LFQData_from_apb(result::Union{AbstractString,ParsedLevels};
                          level, hierarchy, response, factors, ident_q_value = nothing,
                          nr_children = nothing, columns = Pair{String,String}[])
    path = result isa AbstractString ? result : missing
    parsed = result isa AbstractString ? read_parsed_levels(result) : result
    catalog = apb_catalog(parsed)
    haskey(catalog.levels, level) ||
        throw(ArgumentError("the result has no level '$level'; levels: $(join(keys(parsed.levels), ", "))"))
    raw = parsed.levels[level]

    var_fields = collect(hierarchy)
    isnothing(nr_children) || push!(var_fields, "nr_children" => nr_children)
    append!(var_fields, columns)
    layers = isnothing(ident_q_value) ? [response] : [response, ident_q_value]
    data = apb_long(raw, catalog.levels[level], factors, var_fields, layers)
    if ("protein_Id" => "inferred_protein_assignment") in hierarchy
        filter!(:protein_Id => id -> !ismissing(id) && !isempty(id), data)
        isempty(data) && throw(ArgumentError("No features assigned to inferred protein groups"))
    end
    isnothing(nr_children) && (data[!, "nr_children"] .= 1)

    config = AnalysisConfiguration(
        hierarchy = first.(hierarchy), factors = first.(factors),
        work_intensity = apb_column(response, raw.primary_layer),
        ident_q_value = isnothing(ident_q_value) ? nothing : apb_column(ident_q_value),
    )
    lfq = LFQData(data, config)
    args = (; path, level, hierarchy, response, factors, ident_q_value, nr_children, columns)
    push!(lfq.record, (call = "LFQData_from_apb", args = deepcopy(args)))
    lfq
end
