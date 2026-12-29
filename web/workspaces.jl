const ID = r"^[0-9a-f]{48}\z"
const LIFETIME = 30 * 24 * 3600

function example_folder(examples::AbstractString, index, id::AbstractString)
    any(entry -> entry["id"] == id, index) || throw(RequestError(422, "Unknown example."))
    path = joinpath(examples, id)
    isdir(path) || throw(RequestError(422, "Benchmark has not been staged."))
    path
end

function describe(root::AbstractString)
    state = JSON.parsefile(joinpath(root, "info.json"))
    state["id"] = basename(root)
    state["jobs"] = job_states(root)
    state["inputModes"] = input_modes(state)
    state
end

function copy_example(source::AbstractString, target::AbstractString)
    mkdir(target; mode = 0o700)
    for file in ("info.json", "annotation.json", "sample-qc.json", "result.parquet")
        cp(joinpath(source, file), joinpath(target, file))
    end
    cp(joinpath(target, "annotation.json"), joinpath(target, "original.json"))
    touch(joinpath(target, "info.json"))
end

function open_example(store::AbstractString, source::AbstractString)
    id = bytes2hex(rand(RandomDevice(), UInt8, 24))
    root = joinpath(store, id)
    mktempdir(store) do temp::String
        staged = joinpath(temp, id)
        copy_example(source, staged)
        mv(staged, root)
    end
    describe(root)
end

# This server owns only its own workspace tree. Never follow a symlink when expiring a workspace.
function workspace_exists(root::AbstractString)
    occursin(ID, basename(root)) && !islink(root) && isfile(joinpath(root, "info.json"))
end

expired(root::AbstractString) = time() - mtime(joinpath(root, "info.json")) >= LIFETIME

function sweep(store::AbstractString)
    for root in readdir(store; join = true)
        if workspace_exists(root) && expired(root)
            rm(root; recursive = true)
        end
    end
end

function workspace(store::AbstractString, id::AbstractString)
    root = joinpath(store, id)
    occursin(ID, id) && workspace_exists(root) && !expired(root) || throw(RequestError(404, "Workspace not found."))
    touch(joinpath(root, "info.json"))
    root
end

function validate_samples(root::AbstractString, rows; allow_contrasts = false)
    rows isa Vector || throw(RequestError(422, "Expected a sample table."))
    original = JSON.parsefile(joinpath(root, "original.json"))
    runs = Set(row["file"] for row in original)
    included = String[]
    for row in rows
        row isa AbstractDict && all(pair -> !isempty(first(pair)) && last(pair) isa String &&
            !occursin(r"[\t\r\n]", first(pair)) && !occursin(r"[\t\r\n]", last(pair)), row) ||
            throw(RequestError(422, "Invalid annotation cell."))
        # Additional contrast rows have no associated sample.
        file = get(row, "file", "")
        if isempty(file)
            allow_contrasts || throw(RequestError(422, "Include a file name for each run."))
        else
            push!(included, file)
        end
    end
    !isempty(included) && allunique(included) && issubset(included, runs) ||
        throw(RequestError(422, "Each included file must match one APB run exactly."))
end

function write_state(root::AbstractString, file, value)
    destination = joinpath(root, file)
    mktemp(root) do path, io
        write(io, JSON.json(value))
        close(io)
        Base.rename(path, destination)
    end
    value
end

function save_annotation(root::AbstractString, rows)
    validate_samples(root, rows; allow_contrasts = true)
    write_state(root, "annotation.json", rows)
end

const ANNOTATION_FORMATS = ("tsv", "csv", "xlsx")

function import_annotation(bytes, ext)
    ext in ANNOTATION_FORMATS || throw(RequestError(422, "Expected CSV, TSV or XLSX annotations."))
    if ext == "xlsx"
        table = DataFrame(XLSX.readtable(IOBuffer(bytes), 1; infer_eltypes = false))
        :file in propertynames(table) || throw(RequestError(422, "Include a file column in the annotation."))
        return [Dict(key => string(coalesce(r[key], "")) for key in names(table)) for r in eachrow(table)]
    end
    input = CSV.File(bytes; delim = ext == "csv" ? ',' : '\t', types = String, strict = true)
    :file in propertynames(input) || throw(RequestError(422, "Include a file column in the annotation."))
    [Dict(String(key) => coalesce(row[key], "") for key in propertynames(input)) for row in input]
end
