const ARCHIVE_LIMIT = 2_000_000_000
const SAVED_FILE = r"^prolfquapb/[A-Za-z0-9_][A-Za-z0-9_.-]{0,79}/(annotation\.tsv|settings\.yaml|record\.json)\z"

function unpack_zip(bytes, path)
    reader = ZipFile.Reader(IOBuffer(bytes))
    try
        files = filter(f -> !endswith(f.name, "/") && !startswith(f.name, "__MACOSX/"), reader.files)
        for f in files
            any(p -> p in ("", ".", "..") || occursin(r"[\\:\x00-\x1f]", p), split(f.name, '/')) &&
                throw(ArgumentError("Invalid ZIP path."))
        end
        manifests = filter(f -> basename(f.name) == "manifest.json", files)
        length(manifests) == 1 || throw(ArgumentError("Upload one APB manifest.json."))
        prefix = chop(only(manifests).name; head = 0, tail = length("manifest.json"))
        remaining = ARCHIVE_LIMIT
        for f in files
            startswith(f.name, prefix) || continue
            relative = chop(f.name; head = length(prefix), tail = 0)
            relative == "manifest.json" || endswith(relative, ".parquet") || occursin(SAVED_FILE, relative) || continue
            f.uncompressedsize <= remaining || throw(ArgumentError("The extracted APB result exceeds 2 GB."))
            remaining -= Int(f.uncompressedsize)
            output = joinpath(path, relative)
            ispath(output) && throw(ArgumentError("Duplicate ZIP entry."))
            mkpath(dirname(output))
            open(output, "w") do stream
                while !eof(f)
                    write(stream, read(f, 1024^2))
                end
            end
        end
    finally
        close(reader)
    end
end

function zip_result(path::AbstractString, output::AbstractString)
    writer = ZipFile.Writer(output)
    try
        for (dir, _, files) in walkdir(path)
            for file in files
                source = joinpath(dir, file)
                item = ZipFile.addfile(writer, relpath(source, dirname(path)); method = ZipFile.Deflate)::IO
                open(source) do stream
                    while !eof(stream)
                        write(item, read(stream, 1024^2))
                    end
                end
            end
        end
    finally
        close(writer)
    end
end

saved_settings(path::AbstractString, name::AbstractString) = YAML.load_file(joinpath(path, "prolfquapb", name, "settings.yaml"))
saved_level(settings) = storage_level(settings["level"], get(settings, "assignment", "vendor"))

function restore(root::AbstractString, result, name::AbstractString)
    valid_name(name) || throw(ArgumentError("Invalid analysis name."))
    path = joinpath(root, "result.parquet")
    options = saved_settings(path, name)
    options["level"] in ("protein", "peptide") || throw(ArgumentError("Invalid analysis level."))
    axis = result.levels[saved_level(options)]
    stats = stack_contrasts(saved_tables(axis, name))
    delete!(options, "input_level")
    delete!(options, "assignment")
    options["method"] isa String && (options["method"] = Dict("name" => options["method"]))
    rows = import_annotation(read(joinpath(path, "prolfquapb", name, "annotation.tsv")), "tsv")
    samples = Dict{String,String}[]
    contrasts = NamedTuple[]
    for row in rows
        id = pop!(row, "ContrastName", "")
        expr = pop!(row, "Contrast", "")
        isempty(id) || push!(contrasts, (; name = id, expression = expr))
        isempty(row["file"]) && continue
        get!(row, "subject", "")
        row["CONTROL"] = ""
        push!(samples, row)
    end
    validate_samples(root, samples)
    folder = mkpath(joinpath(root, "jobs", name))
    write_state(folder, "request.json", (; samples, contrasts, settings = options))
    summary = index_results(folder, stats, result)
    write_state(folder, "state.json", (; name, state = "done", settings = options, summary...))
end

function upload(store::AbstractString, bytes)
    id = bytes2hex(rand(RandomDevice(), UInt8, 24))
    target = joinpath(store, id)
    mktempdir(store) do temp::String
        root = mkdir(joinpath(temp, id); mode = 0o700)
        path = joinpath(root, "result.parquet")
        unpack_zip(bytes, path)
        result = read_parsed_levels(path)
        inspect_upload(root, result)
        saved = joinpath(path, "prolfquapb")
        if isdir(saved)
            for name in readdir(saved)
                restore(root, result, name)
            end
        end
        mv(root, target)
    end
    describe(target)
end
