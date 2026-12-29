module BenchmarkServer

using ApbCatalog, DataFrames
import DuckDB, YAML, XLSX, ZipFile, HDF5, Clustering
using CSV, HTTP, JSON, LinearAlgebra, Random, Statistics
using Prolfqua, prolfquapb
import ProlfquaNormalization

const WEB = normpath(joinpath(@__DIR__, "../../prolfquapb/web"))
const DIST = get(ENV, "PROLFQUAPB_UI", normpath(joinpath(@__DIR__, "../../prolfquapb-web/dist")))
const PROJECT_STORE = joinpath(@__DIR__, "workspaces")
const API = "/prolfqua/api"
const MAX_BODY = 4_000_000

struct RequestError <: Exception
    status::Int
    message::String
end

include("workspaces.jl")
include("missingness.jl")
include("normalization.jl")
include("preview_jobs.jl")
include("storage.jl")
include("analysis_jobs.jl")
include("inspect.jl")
include("archives.jl")
include("results.jl")
include("explore.jl")
include("analysis_routes.jl")

const MIME_TYPES = Dict(".html" => "text/html; charset=utf-8", ".js" => "text/javascript",
                        ".css" => "text/css", ".png" => "image/png", ".svg" => "image/svg+xml",
                        ".json" => "application/json")

function send_file(path::AbstractString)
    mime = get(MIME_TYPES, splitext(path)[2], nothing)
    !isnothing(mime) && isfile(path) || throw(RequestError(404, "File not found."))
    HTTP.Response(200, ["Content-Type" => mime], read(path))
end

reply(value, status = 200) = HTTP.Response(status, ["Content-Type" => "application/json"], JSON.json(value))

function parse_body(request)
    try
        JSON.parse(request.body; duplicate_keys = :error)
    catch e
        e isa ArgumentError || rethrow()
        throw(RequestError(422, "Invalid JSON request."))
    end
end

function routes(store::AbstractString)
    examples = joinpath(WEB, "examples")
    isfile(joinpath(DIST, "index.html")) || error("Build prolfquapb-web with npm run build. Expected UI in $DIST.")
    index = JSON.parsefile(joinpath(examples, "index.json"))
    for entry in index
        entry["studio"] = false
    end
    unknown(req) = reply((error = "No matching API route. The server received $(req.method).",), 404)
    router = HTTP.Router(unknown, unknown)
    route(method, path, f) = HTTP.register!(router, method, path, f)
    route("GET", "/prolfqua", function(req)
        path = joinpath(DIST, "index.html")
        HTTP.header(req, "X-Forwarded-Prefix") == "/prolfqua/julia" || return send_file(path)
        # Keep the portal's Julia page independent of the R server, including static files.
        html = replace(read(path, String), "/prolfqua/assets/" => "/prolfqua/julia/assets/")
        HTTP.Response(200, ["Content-Type" => MIME_TYPES[".html"]], html)
    end)
    route("GET", "/prolfqua/assets/{file}", function(req)
        file = HTTP.getparam(req, "file")
        occursin(r"^[a-zA-Z0-9_-][a-zA-Z0-9_.-]*\z", file) || throw(RequestError(404, "File not found."))
        send_file(joinpath(DIST, "assets", file))
    end)
    capabilities = (apiVersion = 1, backend = "julia", version = string(Base.pkgversion(prolfquapb)),
                    normalizations = NORMALIZATIONS, normalizationLabels = NORMALIZATION_LABELS,
                    annotationFormats = ANNOTATION_FORMATS,
                    features = (annotation = true, normalization = true, dea = true, var"export" = true, upload = true))
    route("GET", API * "/capabilities", req -> reply(capabilities))
    route("GET", API * "/examples", req -> reply(index))
    for verb in ("GET", "POST")
        route(verb, API * "/examples/{example}", function(req)
            example_folder(examples, index, HTTP.getparam(req, "example"))
            reply((state = "ready",))
        end)
    end
    route("GET", API * "/methods", req -> reply(method_catalog()))
    route("POST", API * "/workspaces", function(req)
        id = get(HTTP.queryparams(HTTP.URI(req.target)), "example", nothing)
        if isnothing(id)
            try
                return reply(upload(store, req.body), 201)
            catch e
                e isa InterruptException && rethrow()
                e isa RequestError && rethrow()
                @error "Could not read APB upload" exception_type = typeof(e)
                throw(RequestError(422, "Upload a valid ZIP containing a single APB result."))
            end
        end
        reply(open_example(store, example_folder(examples, index, id)), 201)
    end)
    function workspace_route(handler, method, suffix)
        route(method, API * "/workspaces/{id}" * suffix, function(req)
            root = workspace(store, HTTP.getparam(req, "id"))
            handler(root, req)
        end)
    end
    workspace_route("GET", "") do root, _
        reply(describe(root))
    end
    previews = PreviewJobs()
    workspace_route("DELETE", "") do root, _
        lock(previews.guard) do
            ensure_idle(previews, root)
            rm(root; recursive = true)
        end
        reply((deleted = true,))
    end
    for (url, file) in ("/annotation" => "annotation.json", "/annotation/original" => "original.json",
                        "/plots/qc" => "sample-qc.json")
        workspace_route("GET", url) do root::String, _
            send_file(joinpath(root, file))
        end
    end
    workspace_route("PUT", "/annotation") do root, req
        reply(save_annotation(root, parse_body(req)))
    end
    workspace_route("POST", "/annotation/{ext}") do _, req
        reply(import_annotation(req.body, HTTP.getparam(req, "ext")))
    end
    workspace_route("POST", "/plots/missingness") do root, req
        reply(missingness(root, parse_body(req)))
    end
    workspace_route("POST", "/plots/normalization") do root, req
        reply(submit_preview(previews, root, parse_body(req)), 202)
    end
    workspace_route("GET", "/plots/normalization/{name}") do root, req
        reply(read_preview(previews, root, HTTP.getparam(req, "name")))
    end
    analysis_routes(workspace_route, previews)
    router
end

function handle(router, req)
    origin = HTTP.header(req, "Origin")
    host = HTTP.header(req, "Host")
    isempty(origin) || origin in ("http://" * host, "https://" * host) ||
        throw(RequestError(403, "Use the application on the same host."))
    router(req)
end

# Bound request bodies while reading. Do not log or echo private workspace URLs.
function serve_request(router, stream)
    req = stream.message
    res = try
        limit = req.method == "POST" && req.target == API * "/workspaces" ? ARCHIVE_LIMIT : MAX_BODY
        body = UInt8[]
        while !eof(stream)
            append!(body, readavailable(stream, min(1024^2, limit + 1 - length(body))))
            length(body) <= limit || throw(RequestError(413, "Request exceeds the size limit."))
        end
        req.body = body
        handle(router, req)
    catch e
        if e isa RequestError
            reply((error = e.message,), e.status)
        elseif e isa ArgumentError
            reply((error = "Invalid input. Check the design and analysis settings.",), 422)
        else
            e isa InterruptException && rethrow()
            @error "Request failed" exception_type = typeof(e)
            reply((error = "Could not complete the request.",), 500)
        end
    end
    req.response = res
    res.request = req
    HTTP.setheader(res, "Cache-Control" => "no-store")
    HTTP.setheader(res, "X-Content-Type-Options" => "nosniff")
    HTTP.setheader(res, "Referrer-Policy" => "no-referrer")
    HTTP.setheader(res, "Content-Length" => string(length(res.body)))
    res.status == 413 && HTTP.setheader(res, "Connection" => "close")
    HTTP.startwrite(stream)
    write(stream, res.body)
end

function start(store::AbstractString = PROJECT_STORE; host = "127.0.0.1", port = 8772)
    mkpath(store; mode = 0o700)
    router = routes(store)
    sweep(store)
    recover_jobs(store)
    timer = Timer(_ -> sweep(store), 3600; interval = 3600)
    HTTP.serve!(stream -> serve_request(router, stream), host, port;
                stream = true, listenany = port == 0, on_shutdown = () -> close(timer), verbose = -1)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    host = get(ENV, "PROLFQUAPB_HOST", "127.0.0.1")
    port = parse(Int, get(ENV, "PORT", "8772"))
    store = isempty(ARGS) ? BenchmarkServer.PROJECT_STORE : only(ARGS)
    server = BenchmarkServer.start(store; host, port)
    println("Julia prolfquapb at http://$host:$port/prolfqua")
    wait(server)
end
