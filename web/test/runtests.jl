using HTTP, JSON, Test, Prolfqua
include("../server.jl")
using .BenchmarkServer: WEB, DIST, group_stats, density_curve, start, sweep
include("normalization.jl")

@testset "Server uses registered parameter types and compatible models" begin
    server = BenchmarkServer
    register_facade("pair", identity; needs = "nested", label = "Child pairs",
                    params = (tag = "example", iterations = 4, run = true, scale = 0.5),
                    choices = (tag = ("example", "demo"),))
    register_facade("custom_output", identity; standard_contrasts = false)
    try
        methods = server.method_catalog()
        @test all(m -> m.name != "custom_output", methods)
        pair = only(m for m in methods if m.name == "pair")
        @test pair.label == "Child pairs"
        info = JSON.parse("""{"levels":{"peptidoform_ion":3},"inference":{}}""")
        mode = only(server.input_modes(info, [pair]))
        @test mode.defaultMethod == "pair"
        @test mode.label == "Prozor groups · nested model"
        @test isempty(server.input_modes(JSON.parse("""{"levels":{"protein":3}}"""), [pair]))
        valid = Dict{String,Any}("name" => "pair", "iterations" => 3, "tag" => "demo", "scale" => 1, "run" => true)
        @test isnothing(server.validate_method(valid))
        for invalid in ("iterations" => 1.5, "tag" => "unknown", "run" => 1, "scale" => true, "extra" => 1)
            @test_throws server.RequestError server.validate_method(merge(valid, Dict(invalid)))
        end
    finally
        delete!(Prolfqua.FACADE_REGISTRY, "pair")
        delete!(Prolfqua.FACADE_REGISTRY, "custom_output")
    end
end

function request(method, url, status = 200; data = "", headers = [])
    r = HTTP.request(method, url, headers, data; status_exception = false, retry = false)
    @test r.status == status
    @test HTTP.header(r, "Referrer-Policy") == "no-referrer"
    @test HTTP.header(r, "Cache-Control") == "no-store"
    if status >= 400
        @test !occursin(r"[a-f0-9]{48}", String(copy(r.body)))
        @test !isempty(JSON.parse(r.body).error)
    end
    r.body
end

function compare_groups(stats, reference)
    @test length(stats) == length(reference)
    for (actual, expected) in zip(stats, reference)
        @test actual.counts == expected.counts
        @test length(actual.density) == length(expected.density)
        for (curve, target) in zip(actual.density, expected.density)
            if isnothing(curve) || isnothing(target)
                @test curve === target
            else
                @test curve.x == target.x
                # R rounds the plotted y values to five significant figures after FFT convolution.
                @test all(isapprox.(curve.y, target.y; rtol = 1e-4, atol = 1e-13))
            end
        end
    end
end

function benchmark(api, store, example, reference)
    folder = joinpath(WEB, "examples", example.id)
    original = read(joinpath(folder, "annotation.json"))
    manifest = read(joinpath(folder, "result.parquet", "manifest.json"))
    for method in ("POST", "GET")
        @test JSON.parse(request(method, "$api/examples/$(example.id)")).state == "ready"
    end
    ws = JSON.parse(request("POST", "$api/workspaces?example=$(example.id)", 201))
    @test occursin(r"^[a-f0-9]{48}\z", ws.id)
    @test ws.label == example.label && ws.levels == example.levels && isempty(ws.jobs)
    root = joinpath(store, ws.id)
    @test filemode(root) & 0o077 == 0
    @test !islink(joinpath(root, "result.parquet"))
    @test read(joinpath(root, "result.parquet", "manifest.json")) == manifest
    url = "$api/workspaces/$(ws.id)"
    @test JSON.parse(request("GET", url)) == ws
    @test request("GET", "$url/annotation/original") == original
    a = JSON.parse(request("GET", "$url/annotation"))
    @test length(a) == example.runs
    qc = request("GET", "$url/plots/qc")
    @test qc == read(joinpath(folder, "sample-qc.json"))
    labels = [row.group for row in a]
    groups = Int.(indexin(labels, unique(labels)))
    stats = JSON.parse(request("POST", "$url/plots/missingness"; data = JSON.json(groups)))
    @test length(stats) == example.groups
    @test all(g -> sum(g.counts) == JSON.parse(qc).features, stats)
    @test all(g -> length(g.counts) == length(g.density) + 1, stats)
    if !isnothing(reference)
        compare_groups(stats, JSON.parsefile(joinpath(reference, example.id * ".json")))
    end
    if example.id == "QExactive_MaxQuant"
        @test stats[findfirst(==("A"), unique(labels))].counts == [28753, 7767, 5306, 4734]
        request("POST", "$url/plots/missingness", 422; data = "[1,2]")
        request("POST", "$url/plots/missingness", 422; data = "[1,3,1,3,1,3]")
        request("PUT", "$url/annotation", 422; data = "{")
        request("PUT", "$url/annotation", 422; data = JSON.json([first(a), first(a)]))
        request("PUT", "$url/annotation", 422; data = """[{"file":"unknown"}]""")
        request("PUT", "$url/annotation", 413; data = "x" ^ 4_000_001)
        for (ext, sep) in (("csv", ","), ("tsv", "\t"))
            input = "file$(sep)group\n001$(sep)B\n"
            imported = JSON.parse(request("POST", "$url/annotation/$ext"; data = input))
            @test only(imported).file == "001"
        end
        request("PUT", "$url/dea/one", 422)
        request("GET", "$url/extra", 404)
    end
    if example.id in ("CPTAC_MaxQuant", "QExactive_MaxQuant")
        test_normalization(url, example.id, a, reference)
    end
    edited = a[2:end]
    edited[1]["name"] = "Edited"
    request("PUT", "$url/annotation"; data = JSON.json(edited))
    @test JSON.parse(request("GET", "$url/annotation")) == edited
    @test request("GET", "$url/annotation/original") == original
    @test JSON.parse(request("DELETE", url)).deleted
    request("GET", url, 404)
    @test !ispath(root)
    @test read(joinpath(folder, "annotation.json")) == original
    @test read(joinpath(folder, "result.parquet", "manifest.json")) == manifest
end

function with_server(f, store)
    server = start(store; port = 0)
    try
        f("http://127.0.0.1:$(HTTP.port(server))/prolfqua")
    finally
        close(server)
    end
end

function restart_and_expiry(store)
    id, edited = with_server(store) do base
        ws = JSON.parse(request("POST", "$base/api/workspaces?example=QExactive_MaxQuant", 201))
        url = "$base/api/workspaces/$(ws.id)/annotation"
        rows = JSON.parse(request("GET", url))
        rows[1]["name"] = "Before restart"
        request("PUT", url; data = JSON.json(rows))
        (ws.id, rows)
    end
    root = joinpath(store, id)
    interrupted = mkpath(joinpath(root, "jobs", "interrupted"))
    BenchmarkServer.write_state(interrupted, "state.json", (; name = "interrupted", state = "running"))
    with_server(store) do base
        url = "$base/api/workspaces/$id"
        @test only(JSON.parse(request("GET", url)).jobs).state == "failed"
        request("DELETE", "$url/dea/interrupted")
        @test isempty(JSON.parse(request("GET", url)).jobs)
        @test JSON.parse(request("GET", "$url/annotation")) == edited
        @test JSON.parse(request("GET", "$url/annotation/original")) != edited
        info = joinpath(root, "info.json")
        run(`touch -t 200001010000 $info`)
        request("GET", url, 404)
        sweep(store)
        @test !ispath(root)
    end
end

@testset "Native benchmark server" begin
    @testset "Reject unsafe or ambiguous archives before extraction" begin
        mktempdir() do tmp
            for other in ("../outside.parquet", "nested/manifest.json")
                file = joinpath(tmp, "upload.zip")
                zip = BenchmarkServer.ZipFile.Writer(file)
                for name in ("manifest.json", other)
                    write(BenchmarkServer.ZipFile.addfile(zip, name), "{}")
                end
                close(zip)
                @test_throws ArgumentError BenchmarkServer.unpack_zip(read(file), joinpath(tmp, "destination"))
                @test readdir(tmp) == ["upload.zip"]
            end
        end
    end
    @testset "R raw CV ranking, clustered rows and sample dendrogram" begin
        ref = JSON.parsefile(joinpath(@__DIR__, "reference", "fixtures", "heatmap.json"))
        x = map(v -> isnothing(v) ? NaN : Float64(v), reduce(vcat, permutedims.(ref.values)))
        views = BenchmarkServer.sample_views(x, 2 .^ x, BenchmarkServer.row_stats(x).sd, ["a", "b", "c", "d"])
        @test views.features == ref.features
        @test views.rowOrder == ref.rowOrder
        @test views.rowsFilled == ref.rowsFilled
        tree, expected = views.columnTree, ref.columnTree
        @test tree.filled == expected.filled
        @test tree.order == expected.order
        @test tree.merge == expected.merge
        @test tree.height ≈ Float64.(expected.height)
    end
    @testset "R density curves and counts" begin
        ref = JSON.parsefile(joinpath(@__DIR__, "reference", "fixtures", "grouped.json"))
        matrix = reduce(vcat, permutedims.(ref.values))
        matrix = map(x -> isnothing(x) ? missing : x, matrix)
        for (g, expected) in enumerate(ref.expected)
            actual = group_stats(matrix, findall(==(g), ref.groups))
            @test actual.counts == expected.counts
            for (curve, target) in zip(actual.density, expected.density)
                @test curve.x == target.x
                @test curve.y == target.y
            end
        end
        @test isnothing(density_curve([1.0]))
        @test all(isfinite, density_curve([0.0, 0.0]).y)
    end

    mktempdir() do tmp
        store = joinpath(tmp, "workspaces")
        reference = if "compare" in ARGS
            output = mkdir(joinpath(tmp, "reference"))
            script = joinpath(@__DIR__, "reference", "benchmarks.R")
            run(`Rscript --vanilla $script $WEB $output`)
            output
        end
        with_server(store) do base
            api = base * "/api"
            @test request("GET", base) == read(joinpath(DIST, "index.html"))
            portal = String(request("GET", base; headers = ["X-Forwarded-Prefix" => "/prolfqua/julia"]))
            @test occursin("/prolfqua/julia/assets/", portal)
            @test !occursin("/prolfqua/assets/", portal)
            for file in readdir(joinpath(DIST, "assets"))
                @test request("GET", "$base/assets/$file") == read(joinpath(DIST, "assets", file))
            end
            caps = JSON.parse(request("GET", "$api/capabilities"))
            @test caps.apiVersion == 1 && caps.backend == "julia"
            @test first(caps.normalizations) == "vsn"
            @test issetequal(caps.normalizations, setdiff(list_normalization_methods(), ["none"]))
            for (name, entry) in pairs(BenchmarkServer.ProlfquaNormalization.normalization_methods())
                @test string(name) in caps.normalizations
                @test caps.normalizationLabels[string(name)] == entry.label
            end
            @test caps.features.normalization && caps.features.dea && caps.features.upload && caps.features.export
            request("GET", "$base/assets/missing.js", 404)
            request("GET", "$api/workspaces/invalid", 404)
            request("POST", "$api/examples/unknown", 422)
            request("POST", "$api/workspaces?example=unknown", 422)
            request("POST", "$api/workspaces", 422)
            request("POST", "$api/workspaces?example=QExactive_MaxQuant", 403;
                    headers = ["Origin" => "https://example.org"])
            methods = JSON.parse(request("GET", "$api/methods"))
            @test Set(m.name for m in methods) == Set(id for id in keys(list_facades())
                                                       if lookup_facade(id).standard_contrasts)
            examples = JSON.parse(request("GET", "$api/examples"))
            # `no-benchmarks` runs the checks that need no staged benchmark data, for CI.
            @test length(examples) == ("no-benchmarks" in ARGS ? 0 : 12)
            @testset "$(example.id)" for example in examples
                benchmark(api, store, example, reference)
            end
            @test isempty(readdir(store))
        end
        if !("no-benchmarks" in ARGS)
            @testset "Restart and expiry" begin
                restart_and_expiry(store)
            end
        end
    end
end
