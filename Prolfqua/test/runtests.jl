using Prolfqua
using Aqua, CSV, DataFrames, JSON, Test

const FIXTURES = joinpath(@__DIR__, "reference", "fixtures")
read_fixture(name) = CSV.read(joinpath(FIXTURES, name * ".csv"), DataFrame; stringtype = String)
const CASES = JSON.parsefile(joinpath(FIXTURES, "cases.json"))

as_vector(x) = x isa AbstractVector ? String.(x) : [String(x)]

function config_of(case)
    c = case["config"]
    AnalysisConfiguration(
        file_name = c["file_name"], sample_name = c["sample_name"], factors = as_vector(c["factors"]),
        factor_depth = c["factor_depth"], hierarchy = as_vector(c["hierarchy"]),
        hierarchy_depth = c["hierarchy_depth"], work_intensity = c["work_intensity"],
        nr_children = c["nr_children"], is_response_transformed = c["is_response_transformed"],
    )
end

same(a, b; rtol = 1e-8, atol = 1e-10) =
    (ismissing(a) && ismissing(b)) || (!ismissing(a) && !ismissing(b) && isapprox(a, b; rtol = rtol, atol = atol))

"Rows of `julia` and `r` match one to one on `keys`, and agree on `columns`."
function test_matches(julia::DataFrame, r::DataFrame, keys, columns; rtol = 1e-8)
    @test nrow(julia) == nrow(r)
    joined = innerjoin(julia, r; on = keys, renamecols = "" => "_r")
    @test nrow(joined) == nrow(r)
    for c in columns
        agree = [same(a, b; rtol = rtol) for (a, b) in zip(joined[!, c], joined[!, c * "_r"])]
        all(agree) ||
            @info "column $c differs" first_rows = joined[findall(.!agree)[1:min(3, end)], [keys; c; c * "_r"]]
        @test all(agree)
    end
end

const RESULT_COLUMNS = ["estimate", "avg_abundance", "std.error.unmoderated", "df.unmoderated", "std.error",
                        "statistic", "df", "p.value", "conf.low", "conf.high", "sigma", "FDR"]

@testset "Prolfqua" begin
@testset "limma squeeze_var" begin
    for name in ["squeezevar_equal", "squeezevar_unequal"]
        r = read_fixture(name)
        var = [ismissing(v) ? NaN : v for v in r.var]
        sq = squeeze_var(var, r.df)
        @test all(same.(Prolfqua.to_missing.(sq.var_post), r.var_post; rtol = 1e-10))
        @test sq.var_prior ≈ r.var_prior[1] rtol = 1e-10
        # the prior df is the optimum of a flat likelihood: R and Julia round its terms differently
        @test sq.df_prior ≈ r.df_prior[1] rtol = 1e-8
    end
end

include("test_limma.jl")

@testset "R parity: $name" for name in ["protein", "peptide", "two_factor"]
    case = CASES[name]
    lfq = LFQData(read_fixture(name * "_input"), config_of(case))
    keys = relevant_hierarchy_keys(lfq)
    sname = sample_name(lfq)

    transformed = transform_lfqdata(lfq; method = "robscale")
    @test response(transformed) == "transformedIntensity"
    test_matches(data_long(transformed), read_fixture(name * "_robscale"), [hierarchy_keys(lfq); sname],
                 ["transformedIntensity"]; rtol = 1e-10)

    model_input = transformed
    if isfile(joinpath(FIXTURES, name * "_medpolish.csv"))
        model_input = aggregate_lfqdata(transformed)
        r = read_fixture(name * "_medpolish")
        @test names(data_long(model_input)) == names(r)
        test_matches(data_long(model_input), r, [keys; sname], ["medpolish", nr_children_col(model_input)];
                     rtol = 1e-10)
    end

    contrasts = [String(k) => String(v) for (k, v) in case["contrasts"]]
    weighted = build_contrast_analysis(model_input, case["modelstr"], contrasts; method = "lm")
    r = read_fixture(name * "_lm_contrasts")
    @test names(get_contrasts(weighted)) == names(r)
    test_matches(get_contrasts(weighted), r, [keys; "contrast"], RESULT_COLUMNS)

    unweighted = build_contrast_analysis(model_input, case["modelstr"], contrasts;
                                         method = (name = "lm", weights = nothing))
    test_matches(get_contrasts(unweighted), read_fixture(name * "_lm_unweighted_contrasts"), [keys; "contrast"],
                 RESULT_COLUMNS)
end

include("test_formula.jl")
include("test_input_checks.jl")

@testset "Aqua" begin
    Aqua.test_all(Prolfqua)
end

@testset "facade registry" begin
    @test haskey(list_facades(), "lm")
    lfq = LFQData(read_fixture("protein_input"), config_of(CASES["protein"]))
    @test_throws ArgumentError build_contrast_analysis(lfq, "~ group_", ["a" => "group_A - group_Ctrl"]; method = "nope")
    @test_throws ArgumentError build_contrast_analysis(lfq, "~ group_", ["a" => "group_A - group_Ctrl"];
                                                       method = (name = "lm", span = 0.5))
end
end
