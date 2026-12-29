using Test, CSV, DataFrames, Prolfqua, prolfquapb, ApbCatalog, JSON
include("../server.jl")
const B = BenchmarkServer

function reference_layer(lfq, result, level, key, layer)
    ids = prolfquapb.apb_catalog(result).levels[level].var[key]
    frame = result.levels[level]
    index = CartesianIndex.(Int.(indexin(lfq.data[!, "raw.file"], frame.obs_names)),
                             Int.(indexin(lfq.data[!, level * "_Id"], ids)))
    frame.layers[layer][index]
end

function compare_stats(actual, reference, id; same_input = false)
    sort!(actual, [:contrast, :protein_Id])
    sort!(reference, [:contrast, :protein_Id])
    @test Set(names(reference)) == Set(names(actual))
    for key in names(reference)
        x, y = actual[!, key], reference[!, key]
        if Base.nonmissingtype(eltype(y)) <: AbstractFloat
            @test ismissing.(x) == ismissing.(y)
            keep = .!ismissing.(y)
            # The 1e-9 VSN difference on IonStar propagates through near-zero standard errors.
            atol = if same_input || id == "QExactive_MaxQuant"
                1e-9
            elseif key == "statistic"
                2e-7
            elseif key in ("p.value", "FDR")
                6e-8
            else
                3e-9
            end
            @test all(isapprox.(x[keep], y[keep]; rtol = 1e-8, atol))
        else
            @test isequal(x, y)
        end
    end
end

function check_model_families(normalized, contrasts, dir)
    ids = readlines(joinpath(dir, "proteins.txt"))
    data = normalized.data
    peptides = LFQData(data[in.(data.protein_Id, Ref(ids)), :], normalized.config)
    proteins = aggregate_lfqdata(peptides)
    @test length(unique(proteins.data.protein_Id)) == 150
    files = filter(f -> endswith(f, ".csv") && f != "reference.csv", readdir(dir))
    @test length(files) == 12
    @testset "$(filename)" for filename in files
        method = splitext(filename)[1]
        model = lookup_facade(method).needs == "nested" ? peptides : proteins
        fit = build_contrast_analysis(model, "~ G_", contrasts; method)
        a = sort!(get_contrasts(fit), [:protein_Id, :contrast])
        b = sort!(CSV.read(joinpath(dir, filename), DataFrame; stringtype = String), [:protein_Id, :contrast])
        @test a.protein_Id == b.protein_Id
        @test a.contrast == b.contrast
        @test a.estimate_type == b.estimate_type
        if method == "hurdle_nested"
            @test isequal(a.hurdle_components, b.hurdle_components)
        end
        significant(t) = coalesce.((t.FDR .< 0.1) .& (abs.(t.estimate) .> 1), false)
        @test significant(a) == significant(b)
        for key in ("estimate", "p.value", "FDR")
            x, y = a[!, key], b[!, key]
            different = ismissing.(x) .!= ismissing.(y)
            if startswith(method, "binomial") && key != "estimate"
                # With constant detection the last GLM step can have zero dispersion in one solver only.
                @test all(abs.(a.estimate[different]) .< 1e-10)
                @test all(coalesce.(x[different], y[different]) .> 1 - 1e-10)
            else
                @test !any(different)
            end
            delta = maximum(abs, skipmissing(x .- y))
            tolerance = method == "lmer_nested" ? 0.05 : method == "firth" ? 1e-6 : 1e-8
            @test delta < tolerance
        end
    end
end

function check_analysis(id, out)
    dir = joinpath(@__DIR__, "../../../prolfquapb/web/examples", id)
    result = read_parsed_levels(joinpath(dir, "result.parquet"))
    samples = JSON.parsefile(joinpath(dir, "annotation.json"))
    ctrl = first(row.group for row in samples if row.CONTROL == "C")
    tests = setdiff(unique([row.group for row in samples]), [ctrl])
    contrasts = ["$(g)_vs_$ctrl" => "G_$g - G_$ctrl" for g in tests]
    analysis = prolfquapb.fit_dea(result, samples, contrasts; level = "protein", values = "peptide",
                                   normalization = "vsn", method = (name = "lm_impute",))
    reference = CSV.read(joinpath(out, id, "reference.csv"), DataFrame; stringtype = String)
    compare_stats(analysis.stats, reference, id)
    id == "QExactive_MaxQuant" && check_model_families(analysis.normalized, contrasts, joinpath(out, id))
    # Repeat from the R-normalized peptide layer to test aggregation and fitting independently.
    saved = read_parsed_levels(joinpath(out, id, "result.parquet"))
    norm = analysis.normalized
    target = reference_layer(norm, saved, "peptide", "peptide", "first_normalized")
    @test maximum(abs, skipmissing(target .- norm.data[!, response(norm)])) < 2e-9
    norm.data[!, response(norm)] = target
    agg = aggregate_lfqdata(norm)
    target = reference_layer(agg, saved, "protein", "protein_assignment", "first_aggregated")
    @test isequal(ismissing.(target), ismissing.(agg.data[!, response(agg)]))
    @test maximum(abs, skipmissing(target .- agg.data[!, response(agg)])) < 1e-12
    fit = get_contrasts(build_contrast_analysis(agg, "~ G_", contrasts; method = "lm_impute"))
    compare_stats(fit, select(reference, Not([:significant, :contaminant])), id; same_input = true)
end

@testset "Native fits vs R" begin
    for id in ("QExactive_MaxQuant", "IonStar_MaxQuant")
        @testset "$id" begin
            check_analysis(id, only(ARGS))
        end
    end
    @testset "R archive to Julia and back" begin
        out = only(ARGS)
        ws = B.upload(out, read(joinpath(out, "QExactive_MaxQuant", "reference.zip")))
        @test only(ws.jobs).rows == 6361
        root = joinpath(out, ws.id)
        request = JSON.parsefile(joinpath(root, "jobs", "first", "request.json"))
        B.validate_fit(root, request)
        job = mkpath(joinpath(root, "jobs", "second"))
        summary = B.write_analysis(root, "second", request)
        @test summary == (rows = 6361, hits = 622)
        B.write_state(job, "state.json", (; name = "second", state = "done", settings = request.settings, summary...))
        compare = B.comparison(root, ["first", "second"])
        @test nrow(compare.coverage) == 1
        @test !any(compare.conflicts.significance_conflict)
        B.export_h5ad(joinpath(out, "julia.h5ad"), root, "second", request, B.read_results(job))
        B.remove_analysis(root, "first")
        @test only(B.job_states(root)).name == "second"
        B.zip_result(joinpath(root, "result.parquet"), joinpath(out, "julia.zip"))

        register_facade("child_pair", lfq -> Prolfqua.RopecaFacade(false); needs = "nested", label = "Child pairs")
        try
            modes = B.describe(root).inputModes
            @test only(m.id for m in modes if "child_pair" in m.methods) == "nested"
            request.settings["method"] = JSON.parse("""{"name":"child_pair"}""")
            B.validate_fit(root, request)
            @test B.write_analysis(root, "third", request).rows > 0
            steps = JSON.parsefile(joinpath(root, "result.parquet/prolfquapb/third/record.json")).steps
            @test !any(step -> step.call == "aggregate_lfqdata", steps)
            @test only(step for step in steps if step.call == "build_model").args.name == "child_pair"
            request.settings["level"] = "peptide"
            @test_throws B.RequestError B.validate_fit(root, request)
        finally
            delete!(Prolfqua.FACADE_REGISTRY, "child_pair")
        end
    end
end
