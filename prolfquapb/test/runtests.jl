using prolfquapb, ApbCatalog, Prolfqua, DataFrames
using Aqua, CodecZlib, JSON, Tar, Test

include("reference/compare.jl")

function check_case(root, case)
    path = joinpath(root, case.args.path)
    args = read_args(case.args)
    expected = DataFrame([k => something.(v, missing) for (k, v) in case.data])
    for source in (path, read_parsed_levels(path))
        lfq = LFQData_from_apb(source; args...)
        @test lfq isa LFQData
        compare_table(lfq, expected; atol = 1e-14)
        compare_config(lfq, case.config)
        record = settings(lfq)
        @test record.call == case.calls
        @test isequal(record.args[2], (; path = source isa String ? path : missing, args...))
        @test record.args[1].config.ident_q_value == lfq.config.ident_q_value
    end
end

@testset "prolfquapb" begin
    mktempdir() do root
        cases = JSON.parsefile(joinpath(@__DIR__, "reference", "fixtures", "cases.json"))
        wanted = Set(case.args.path for case in values(cases))
        archive = joinpath(pkgdir(ApbCatalog), "test", "test-bundle", "results.tar.gz")
        open(GzipDecompressorStream, archive) do io
            Tar.extract(h -> first(splitpath(h.path)) in wanted, io, root)
        end
        @testset "R parity: $name" for (name, case) in cases
            check_case(root, case)
        end
        @testset "Rejected inputs" begin
            args = read_args(cases.annotated.args)
            result = read_parsed_levels(joinpath(root, cases.annotated.args.path))
            @test_throws "no level 'protein'; levels: peptidoform_ion" LFQData_from_apb(
                result; args..., level = "protein")
            @test_throws KeyError LFQData_from_apb(result; args..., response = "v:absent")
            @test_throws "More than one row" LFQData_from_apb(result; args..., hierarchy = ["id" => "decoy"])
            sdrf = read_parsed_levels(joinpath(root, cases.sdrf.args.path))
            @test_throws UnresolvedField LFQData_from_apb(sdrf; args...)
            inferred = read_parsed_levels(joinpath(root, cases.inferred.args.path))
            inference = inferred.levels["peptidoform_ion"].varm["fasta_inference"]
            inference.inferred_protein_assignment[1] = ""
            @test_throws "No features assigned to inferred protein groups" LFQData_from_apb(
                inferred; read_args(cases.inferred.args)...)
        end
        @testset "Input settings survive copies, normalization and aggregation" begin
            args = read_args(cases.annotated.args)
            path = joinpath(root, cases.annotated.args.path)
            lfq = LFQData_from_apb(path; args...)
            args.hierarchy[1] = "protein_Id" => "changed"
            steps = settings(lfq)
            steps.args[2].hierarchy[1] = "protein_Id" => "edited"
            @test first(settings(lfq).args[2].hierarchy) == ("protein_Id" => "protein_assignment")
            transformed = transform_lfqdata(copy(lfq); method = "log2")
            @test transformed.config.ident_q_value == "q_value"
            aggregate = aggregate_lfqdata(transformed)
            @test isnothing(aggregate.config.ident_q_value)
            @test settings(aggregate).args[2].path == path
        end
    end
    @testset "Aqua" begin
        Aqua.test_all(prolfquapb)
    end
end
