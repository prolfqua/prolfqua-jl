# Align each layer and contrast to the APB axes before the catalog publishes a new manifest.
storage_level(level, assignment) = assignment == "prozor" ? "prozor_" * level : level

function feature_axis(result, level, assignment, ids)
    storage = storage_level(level, assignment)
    id = level * "_Id"
    protein = assignment == "prozor" ? "inferred_protein_assignment" : "protein_assignment"
    key = level == "protein" ? protein : "peptide"
    var = nothing
    if haskey(result.levels, storage)
        labels = result.levels[storage].var_names
        features = if prolfquapb.derived_axis(result, storage, key) || prolfquapb.derived_axis(result, storage, id)
            labels
        else
            prolfquapb.apb_catalog(result).levels[storage].var[key]
        end
    else
        var = level == "protein" ? DataFrame(protein => unique(ids.protein_Id)) :
            DataFrame(key => ids.peptide_Id, protein => ids.protein_Id)
        features = labels = var[!, key]
    end
    allunique(features) || throw(ArgumentError("APB feature identifiers are not unique for $level."))
    (; features, labels, var, storage, id, identity = isnothing(var) ? nothing : key)
end

function aligned_layer(lfq, runs, axis)
    matrix = Matrix{Union{Missing,Float64}}(missing, length(runs), length(axis.features))
    data = lfq.data
    i = Int.(indexin(data[!, "raw.file"], runs))
    j = Int.(indexin(data[!, axis.id], axis.features))
    indices = CartesianIndex.(i, j)
    allunique(indices) || throw(ArgumentError("Duplicate APB measurement."))
    matrix[indices] = data[!, response(lfq)]
    matrix
end

function aligned_tables(stats, axis, name)
    tables = Pair{String,DataFrame}[]
    for (index, rows) in enumerate(groupby(stats, :contrast; sort = false))
        ids = rows[!, axis.id]
        allunique(ids) && issubset(ids, axis.features) || throw(ArgumentError("Invalid contrast feature IDs."))
        order = Int.(indexin(ids, axis.features))
        table = DataFrame()
        for col in names(rows)
            values = Vector{Union{Missing,eltype(rows[!, col])}}(missing, length(axis.features))
            values[order] = rows[!, col]
            table[!, col] = values
        end
        push!(tables, name * "_contrast_$index" => table)
    end
    tables
end

function prepare_layers(result, analysis, settings, name)
    runs = first(values(result.levels)).obs_names
    additions = Pair{String,Addition}[]
    for level in unique([settings.values, settings.level])
        axis = feature_axis(result, level, analysis.assignment, analysis.ids)
        norm = level == settings.values
        layer = aligned_layer(norm ? analysis.normalized : analysis.report, runs, axis)
        tables = level == settings.level ? aligned_tables(analysis.stats, axis, name) : Pair{String,DataFrame}[]
        key = name * (norm ? "_normalized" : "_aggregated")
        push!(additions, axis.storage => Addition(; obs_names = runs, var_names = axis.labels,
              layers = [key => layer], varm = tables, var = axis.var, identity = axis.identity))
    end
    additions, stack_contrasts(last(additions).second.varm)
end

function stack_contrasts(tables)
    isempty(tables) && throw(ArgumentError("Missing contrast tables."))
    dropmissing(reduce(vcat, last.(tables)), :contrast)
end

function saved_tables(level, name)
    prefix = name * "_contrast_"
    [key => table for (key, table) in level.varm if startswith(key, prefix) &&
        occursin(r"^\d+\z", chop(key; head = length(prefix), tail = 0))]
end

function annotate!(data, result)
    if hasproperty(data, :inferred_winning_proteins) || !haskey(result.levels, "protein") ||
            !("fasta_proteins_alpha" in answering_sets(result)) ||
            prolfquapb.derived_axis(result, "protein", "protein_assignment")
        return data
    end
    var = prolfquapb.apb_catalog(result).levels["protein"].var
    idx = indexin(data.protein_Id, var["protein_assignment"])
    for key in intersect(["fasta_gene_names", "fasta_descriptions", "fasta_organism_names"], keys(var))
        vals = var[key]
        data[!, key] = [isnothing(i) ? missing : vals[i] for i in idx]
    end
    data
end

function design_table(request)
    rows = request.samples
    columns = setdiff(collect(keys(first(rows))), ["CONTROL", "ContrastName", "Contrast"])
    n = max(length(rows), length(request.contrasts))
    table = DataFrame()
    for col in columns
        table[!, col] = [i <= length(rows) ? get(rows[i], col, "") : "" for i in 1:n]
    end
    for (key, col) in (("name", "ContrastName"), ("expression", "Contrast"))
        table[!, col] = [i <= length(request.contrasts) ? request.contrasts[i][key] : "" for i in 1:n]
    end
    table
end

function index_results(folder, data, result)
    annotate!(data, result)
    ApbCatalog.with_database() do db
        ApbCatalog.write_table(db, folder, "contrasts", data)
    end
    (; rows = nrow(data), hits = count(==(true), skipmissing(data.significant)))
end

function write_analysis(root::AbstractString, name::AbstractString, request)
    path = joinpath(root, "result.parquet")
    result = read_parsed_levels(path)
    options = request.settings
    method = (; (Symbol(k) => v for (k, v) in options.method)...)
    contrasts = [item.name => item.expression for item in request.contrasts]
    analysis = prolfquapb.fit_dea(result, request.samples, contrasts; level = options.level,
        values = options.values, normalization = options.normalization, method)
    saved = copy(options)
    saved["assignment"] = analysis.assignment
    saved["input_level"] = analysis.source
    folder = joinpath(path, "prolfquapb", name)
    ispath(folder) && throw(ArgumentError("Analysis already exists."))
    mkpath(folder)
    try
        YAML.write_file(joinpath(folder, "settings.yaml"), Dict(saved))
        CSV.write(joinpath(folder, "annotation.tsv"), design_table(request); delim = '\t', quotestrings = true)
        steps = Any[(call = "LFQData_from_apb", args = (; level = analysis.source, assignment = analysis.assignment)),
                    (call = "transform_lfqdata", args = (; method = options.normalization))]
        entry = lookup_facade(method.name)
        options.level != options.values && entry.needs == "aggregated" &&
            push!(steps, (call = "aggregate_lfqdata", args = (; method = "medpolish")))
        model = (; formula = analysis.formula, method...)
        if entry.imputes
            formula, grid = Prolfqua.model_input(analysis.report, analysis.formula, contrasts;
                                                factors = Prolfqua.relevant_factor_keys(analysis.report))
            weights = get(method, :weights, nr_children_col(analysis.report))
            impute = Prolfqua.ImputeData(grid, formula, analysis.report, weights)
            limit = Prolfqua.limit_of_detection(impute, Prolfqua.checked_lod(get(method, :lod, nothing)))
            model = (; model..., lod = limit.lod, lod_spread = limit.tau)
        end
        push!(steps, (call = "build_model", args = model),
              (call = "contrasts", args = request.contrasts))
        write_state(folder, "record.json", (; schema_version = "1.0.0", steps, backend = "julia",
                    version = string(Base.pkgversion(Prolfqua))))
        additions, data = prepare_layers(result, analysis, options, name)
        summary = index_results(joinpath(root, "jobs", name), data, result)
        # Publish the manifest last. An indexing error must leave the APB unchanged.
        append_parquet(path, additions...)
        summary
    catch
        rm(joinpath(root, "jobs", name, "contrasts.parquet"); force = true)
        rm(folder; recursive = true)
        rethrow()
    end
end
