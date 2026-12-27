# AnnData stores observations on rows. HDF5.jl reverses the matrix dimensions on disk.
function encoding(obj, kind, version = "0.2.0")
    attrs = HDF5.attributes(obj)
    attrs["encoding-type"] = kind
    attrs["encoding-version"] = version
    obj
end

function h5group(parent, name)
    encoding(HDF5.create_group(parent, name), "dict", "0.1.0")
end

# AnnData encodes Booleans as an enum. HDF5.jl's native Bool is a bitfield.
function h5value(parent, key, value::AbstractVector{Bool})
    dtype = HDF5.Datatype(HDF5.API.h5t_create(HDF5.API.H5T_ENUM, 1))
    try
        HDF5.API.h5t_enum_insert(dtype, "FALSE", Ref(Int8(0)))
        HDF5.API.h5t_enum_insert(dtype, "TRUE", Ref(Int8(1)))
        ds = HDF5.create_dataset(parent, key, dtype, (length(value),))
        HDF5.write_dataset(ds, dtype, Int8.(value))
        encoding(ds, "array")
    finally
        close(dtype)
    end
end

function h5value(parent, key, value)
    kind = value isa AbstractString ? "string" : value isa Number ? "numeric-scalar" :
        eltype(value) <: AbstractString ? "string-array" : "array"
    parent[key] = value
    encoding(parent[key], kind)
end

function h5frame(parent, name, ids, columns)
    frame = encoding(HDF5.create_group(parent, name), "dataframe")
    HDF5.attributes(frame)["_index"] = "_index"
    HDF5.attributes(frame)["column-order"] = String[first(c) for c in columns]
    h5value(frame, "_index", String.(ids))
    for (key, value) in columns
        h5value(frame, key, value)
    end
end

function explore_contrast(de, mapping, varm, ids, key, table, design, contrast, lod)
    labels = Dict(string("G_", label) => group for (label, group) in zip(design.labels, design.groups))
    parts = strip.(split(contrast.expression, '-'))
    length(parts) == 2 && all(haskey(labels, part) for part in parts) ||
        throw(RequestError(422, "exploreDE requires a difference between two groups."))
    slot = strip(replace(lowercase(contrast.name), r"[^a-z0-9]+" => "_"), '_')
    !isempty(slot) && !haskey(de, slot) || throw(RequestError(422, "Use distinct contrast names for exploreDE."))
    item = h5group(de, String(slot))
    for (k, value) in ("test_group" => labels[first(parts)], "reference_group" => labels[last(parts)],
                       "model" => first(table.model_name), "contrast_formula" => contrast.name,
                       "factor_used" => "factor_group")
        h5value(item, k, value)
    end
    if !isnothing(lod)
        h5value(item, "detection_limit", lod)
        h5value(item, "detection_limit_source", "supplied")
    end
    thresholds = h5group(item, "thresholds")
    h5value(thresholds, "fdr", 0.1)
    h5value(thresholds, "log2fc", 1.0)
    scores = h5group(mapping, String(slot))
    for k in ("score_col", "score_label")
        h5value(scores, k, "score_pvalue")
    end
    idx = indexin(ids, table[!, key])
    function numeric(col)
        [isnothing(i) ? NaN : coalesce(table[i, col], NaN) for i in idx]
    end
    types = [isnothing(i) ? "" : String(coalesce(table[i, :estimate_type], "")) for i in idx]
    h5frame(varm, "de_" * slot, ids, ["effect_log2fc" => numeric(:estimate),
        "score_pvalue" => numeric("p.value"), "score" => numeric("p.value"),
        "score_fdr" => numeric(:FDR), "estimate_type" => types])
end

function export_h5ad(out, root::AbstractString, name::AbstractString, request, data)
    path = joinpath(root, "result.parquet")
    result = read_parsed_levels(path)
    config = saved_settings(path, name)
    level = config["level"]
    axis = feature_axis(result, level, config["assignment"], nothing)
    raw = result.levels[axis.storage]
    layer = name * (level == config["values"] ? "_normalized" : "_aggregated")
    matrix = raw.primary_layer == layer ? raw.X : raw.layers[layer]
    design = prolfquapb.sample_design(request.samples)
    ids = unique(data[!, axis.id])
    idx = Int.(indexin(ids, data[!, axis.id]))
    values = matrix[Int.(indexin(design.files, raw.obs_names)), Int.(indexin(ids, axis.features))]
    x = permutedims(Float64.(coalesce.(values, NaN)))
    record = JSON.parsefile(joinpath(path, "prolfquapb", name, "record.json"))
    build = findfirst(s -> s.call == "build_model", record.steps)
    lod = isnothing(build) ? nothing : get(record.steps[build].args, "lod", nothing)
    HDF5.h5open(out, "w") do file
        encoding(file, "anndata", "0.1.0")
        h5value(file, "X", x)
        h5value(h5group(file, "layers"), "intensities", x)
        for k in ("obsm", "obsp", "varp")
            h5group(file, k)
        end
        h5frame(file, "obs", design.files, ["file" => design.files, "name" => design.names,
            "factor_group" => design.groups, "subject" => design.subjects, "sample_label" => design.names])
        var = Pair{String,Any}["label_gene_id" => ids, "label_gene_symbol" => ids]
        for k in ("protein_Id", "peptide_Id", "contaminant", "fasta_gene_names", "fasta_descriptions",
                  "fasta_organism_names", "inferred_winning_proteins", "inferred_subsumed_proteins",
                  "inferred_group_peptide_count", "inferred_group_protein_count")
            k in names(data) || continue
            col = data[idx, k]
            labels = Base.nonmissingtype(eltype(col)) <: Number ? coalesce.(col, 0) : String.(coalesce.(col, ""))
            push!(var, "label_" * lowercase(k) => labels)
        end
        h5frame(file, "var", ids, var)
        uns = h5group(file, "uns")
        h5value(uns, "schema_version", "exploreDE/1.0")
        h5value(uns, "omics_type", "proteomics")
        h5value(uns, "feature_id_kind", level)
        h5value(h5group(uns, "provenance"), "source_format", "prolfquapb.jl")
        hierarchy = h5group(uns, "hierarchy")
        h5value(hierarchy, "levels", level)
        h5value(hierarchy, "unit", level)
        groups = h5group(uns, "design")
        h5value(groups, "factors", "factor_group")
        h5value(groups, "grouping", "factor_group")
        h5group(uns, "enrichment")
        h5group(uns, "enrichment_support")
        h5value(h5group(uns, "enrichment_filter"), "column", "p.adjust")
        mapping = h5group(h5group(h5group(uns, "exploreDE"), "mapping"), "de")
        defaults = h5group(mapping, "default")
        for (key, value) in ("effect_log2fc_col" => "estimate", "score_pvalue_col" => "p.value", "score_fdr_col" => "FDR")
            h5value(defaults, key, value)
        end
        mapped = h5group(mapping, "contrasts")
        de = h5group(uns, "de")
        varm = h5group(file, "varm")
        for contrast in request.contrasts
            table = data[data.contrast .== contrast.name, :]
            isempty(table) || explore_contrast(de, mapped, varm, ids, axis.id, table, design, contrast, lod)
        end
    end
end
