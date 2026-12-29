using Test, CSV, DataFrames

builtin_names = ["robscale", "robscale_lowcv", "vsn", "log2", "none"]
if only(ARGS) == "extension-first"
    using ProlfquaNormalization
    using Prolfqua
else
    using Prolfqua
    @test list_normalization_methods() == builtin_names
    using ProlfquaNormalization
end

@testset "Optional normalization: $(only(ARGS))" begin
    data = CSV.read(joinpath(@__DIR__, "../reference/fixtures/normalization_input.csv"), DataFrame)
    data = reverse(data[2:end, :])
    data.abundance[1:2] .= [0, 1]
    config = AnalysisConfiguration(file_name = "sample", hierarchy = ["protein_Id"])
    raw = LFQData(data, config)
    @test list_normalization_methods() == [builtin_names; "tic"; "median"; "pqn"; "rlr"; "rlrma"; "loessf"]
    @test isequal(data_long(transform_lfqdata(raw)), data_long(transform_lfqdata(raw; method = "robscale")))
    @test_throws ArgumentError transform_lfqdata(raw; method = "bogus")
    grid = Prolfqua.CellGrid(raw, String[])
    x = Prolfqua.cells(grid, "abundance")
    x[x .== 0] .= NaN
    logged = transform_lfqdata(raw; method = "log2")
    for (name, entry) in pairs(normalization_methods())
        method = string(name)
        result = transform_lfqdata(raw; method)
        ref = entry.input_scale == "raw" ? log2.(entry.fun(x)) : entry.fun(log2.(x))
        expected = [Prolfqua.to_missing(ref[i, j]) for (i, j) in zip(grid.row, grid.column)]
        @test isequal(result.data[!, response(result)], expected)
        @test isequal(result.data[:, names(data)], data)
        @test is_transformed(result)
        @test last(settings(result).args) == (method = method, output_scale = "log2")
        if entry.input_scale == "raw"
            @test_throws ArgumentError transform_lfqdata(logged; method)
        else
            again = transform_lfqdata(logged; method)
            @test isequal(again.data[!, response(again)], expected)
        end
    end
    @test isequal(raw.data, data)
    @test nrow(settings(raw)) == 1
end
