function read_results(job)
    file = joinpath(job, "contrasts.parquet")
    isfile(file) || throw(RequestError(404, "Results not found."))
    ApbCatalog.with_database() do db
        DataFrame(DuckDB.DBInterface.execute(db, "SELECT * FROM read_parquet(?)", (file,)))
    end
end

function comparison(root::AbstractString, names)
    length(names) >= 2 && allunique(names) || throw(RequestError(422, "Select at least two distinct analyses."))
    jobs = [job_folder(root, name) for name in names]
    path = joinpath(root, "result.parquet")
    configs = [saved_settings(path, name) for name in names]
    allequal(saved_level.(configs)) || throw(RequestError(422, "Select analyses with the same level and assignment."))
    id = first(configs)["level"] * "_Id"
    data = read_results.(jobs)
    allequal([Set(d.contrast) for d in data]) || throw(RequestError(422, "Use the same contrast names."))
    tables = map(data, names) do d, name
        df = select(d, id, :contrast, :estimate => :effect, :statistic, "p.value", :FDR, :estimate_type)
        df.method .= name
        df
    end
    rows = reduce(vcat, tables)
    pairs = unique(rows[!, [id, "contrast"]])
    aligned = leftjoin(crossjoin(pairs, DataFrame(method = names)), rows;
                       on = [id, "contrast", "method"], order = :left, validate = (true, true))
    function status(effect, fdr)
        ismissing(effect) && return "not estimated"
        ismissing(fdr) && return "not tested"
        fdr < 0.1 && effect > 0 && return "up"
        fdr < 0.1 && effect < 0 && return "down"
        "not significant"
    end
    aligned.status = status.(aligned.effect, aligned.FDR)
    groups = groupby(aligned, [id, "contrast"]; sort = false)
    sets = [join(part.method[part.status .!= "not estimated"], " & ") for part in groups]
    coverage = combine(groupby(DataFrame(estimated_by = sets), :estimated_by), nrow => :pairs)
    sort!(coverage, :pairs; rev = true)
    conflicts = copy(pairs)
    for key in ("up", "down", "not significant", "not tested", "not estimated")
        conflicts[!, replace(key, " " => "_")] = [count(==(key), part.status) for part in groups]
    end
    hits = conflicts.up .+ conflicts.down .> 0
    conflicts.sign_conflict = (conflicts.up .> 0) .& (conflicts.down .> 0)
    conflicts.significance_conflict = hits .& (conflicts.not_significant .> 0)
    conflicts.coverage_conflict = hits .& (conflicts.not_estimated .> 0)
    (; aligned, coverage, conflicts)
end

function remove_analysis(root::AbstractString, name::AbstractString)
    job = job_folder(root, name)
    path = joinpath(root, "result.parquet")
    folder = joinpath(path, "prolfquapb", name)
    if isdir(folder)
        manifest = ApbCatalog.parquet_manifest(path)
        config = saved_settings(path, name)
        files = String[]
        generated = String[]
        for level in unique([config["level"], config["values"]])
            storage = storage_level(level, config["assignment"])
            entry = manifest["levels"][storage]
            dir = ApbCatalog.child_path(joinpath(path, "levels"), entry["directory"])
            layer = name * (level == config["values"] ? "_normalized" : "_aggregated")
            prefix = name * "_contrast_"
            tables = [k for k in entry["varm_order"] if startswith(k, prefix) &&
                      occursin(r"^\d+\z", chop(k; head = length(prefix), tail = 0))]
            for (slot, order, keys) in (("layers", "layer_order", [layer]), ("varm", "varm_order", tables))
                for k in keys
                    table = pop!(entry[slot], k)
                    filter!(!=(k), entry[order])
                    push!(files, ApbCatalog.child_path(joinpath(dir, slot), table["file"]))
                end
            end
            if isempty(entry["layer_order"])
                isempty(entry["varm_order"]) || throw(RequestError(409, "Other tables require this APB level."))
                delete!(manifest["levels"], storage)
                push!(generated, dir)
                filter!(!=(storage), manifest["level_order"])
                # Only remove generated files. Uploaded directories may be shared with other levels.
                for slot in ("obs", "var")
                    push!(files, ApbCatalog.child_path(dir, entry[slot]["file"]))
                end
            elseif entry["primary_layer"] == layer
                entry["primary_layer"] = first(entry["layer_order"])
            end
        end
        write_state(path, "manifest.json", manifest)
        foreach(file -> rm(file; force = true), files)
        for dir in generated, subdir in (joinpath(dir, "layers"), joinpath(dir, "varm"), dir)
            isdir(subdir) && isempty(readdir(subdir)) && rm(subdir)
        end
        rm(folder; recursive = true)
    end
    rm(job; recursive = true)
end

function attachment(file, filename)
    HTTP.Response(200, ["Content-Type" => "application/octet-stream",
                        "Content-Disposition" => "attachment; filename=\"$filename\""], read(file))
end

function download(generate, root::AbstractString, req, name::AbstractString)
    id = bytes2hex(rand(RandomDevice(), UInt8, 24))
    dir = mkpath(joinpath(root, "downloads", id))
    output = joinpath(dir, name)
    prepared = false
    try
        generate(output)
        if get(HTTP.queryparams(HTTP.URI(req.target)), "prepare", "") == "1"
            Timer(_ -> rm(dir; recursive = true, force = true), 60)
            prepared = true
            return reply((; id))
        end
        attachment(output, name)
    finally
        prepared || rm(dir; recursive = true, force = true)
    end
end

function analysis_file(root::AbstractString, req, name::AbstractString, field::AbstractString)
    job = job_folder(root, name)
    if field in ("request", "contrasts")
        file = joinpath(job, field == "request" ? "request.json" : "contrasts.parquet")
        isfile(file) || throw(RequestError(404, "Analysis output not found."))
        return field == "request" ? send_file(file) : attachment(file, "contrasts.parquet")
    end
    folder = joinpath(root, "result.parquet", "prolfquapb", name)
    if field in ("annotation.tsv", "settings.yaml", "record.json")
        isfile(joinpath(folder, field)) || throw(RequestError(404, "Analysis output not found."))
        return download(root, req, "$name-$field") do out
            cp(joinpath(folder, field)::String, out)
        end
    end
    field in ("xlsx", "h5ad") || throw(RequestError(404, "Analysis output not found."))
    download(root, req, name * "." * field) do out
        request = JSON.parsefile(joinpath(job, "request.json"))
        data = read_results(job)
        if field == "xlsx"
            XLSX.writetable(out, ["contrasts" => data, "annotation" => design_table(request)]; streaming = true)
        else
            export_h5ad(out, root, name, request, data)
        end
    end
end
