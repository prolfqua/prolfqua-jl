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
        opt_se = get(c, "opt_se", nothing),
    )
end

same(a, b; rtol = 1e-8, atol = 1e-10) =
    (ismissing(a) && ismissing(b)) || (!ismissing(a) && !ismissing(b) && isapprox(a, b; rtol = rtol, atol = atol))

"Rows of `julia` and `r` match one to one on `keys`, and agree on `columns`."
function test_matches(julia::DataFrame, r::DataFrame, keys, columns; rtol = 1e-8, effect_atol = 1e-10)
    @test nrow(julia) == nrow(r)
    joined = innerjoin(julia, r; on = keys, renamecols = "" => "_r")
    @test nrow(joined) == nrow(r)
    for c in columns
        atol = c in ("estimate", "statistic") ? effect_atol : 1e-10
        agree = [same(a, b; rtol, atol) for (a, b) in zip(joined[!, c], joined[!, c * "_r"])]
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
include("test_limpa.jl")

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

@testset "one least-squares fit" begin
    X = [1.0 0 1; 1 0 1; 1 0 1; 0 1 1; 0 1 1; 0 1 1]      # third column = first + second
    Y = [3.1 1.0; 2.7 1.5; 3.3 0.2; 5.0 2.2; 5.4 2.9; 4.7 2.4]
    w = [1.0, 2, 0.5, 3, 1, 2]
    together = Prolfqua.ls_fit(X, Y, w)
    for g in 1:2
        single = Prolfqua.ls_fit(X, Y[:, g], w)
        @test single.kept == together.kept == [1, 2]
        @test isequal(isnan.(single.coefficients), [false, false, true])
        for field in (:coefficients, :effects, :fitted)
            @test isapprox(getfield(single, field), getfield(together, field)[:, g]; rtol = 1e-12, nans = true)
        end
    end
    # the per-feature fit of `lm`: weight 0 is an observation left out, left-out columns span the null space
    zero_weight = Prolfqua.feature_fit(X, Y[:, 1], [0.0; w[2:end]])
    left_out = Prolfqua.feature_fit(X[2:end, :], Y[2:end, 1], w[2:end])
    @test all(getfield(zero_weight, f) == getfield(left_out, f) for f in fieldnames(Prolfqua.FeatureFit))
    @test (left_out.rank, left_out.df_residual) == (2, 3)
    @test left_out.null_space ≈ reshape([-1.0, -1, 1], 3, 1)
    @test Prolfqua.estimable([-1.0 1 0; 0 0 1], left_out) == [true, false]
end

include("test_formula.jl")
include("test_input_checks.jl")
include("test_facades.jl")

@testset "Aqua" begin
    Aqua.test_all(Prolfqua)
end

@testset "facade registry" begin
    @test haskey(list_facades(), "lm")
    @test isnothing(lookup_facade("unknown"))
    @test_throws ArgumentError facade_schema("unknown")
    @test_throws ArgumentError register_facade("invalid", identity; needs = "unknown")
    for (name, params) in list_facades()
        entry = lookup_facade(name)
        @test entry.needs in ("aggregated", "nested")
        @test entry.package == "Prolfqua"
        @test !isempty(entry.label) && !isempty(entry.description)
        @test entry.params == params
        @test issetequal(keys(facade_schema(name).properties), ["name"; collect(string.(keys(params)))])
    end
    @test facade_schema("lm").properties["weights"].type == ["string", "null"]
    @test facade_schema("lm_impute").properties["df_method"].enum == ["observed", "borrowed"]
    lfq = LFQData(read_fixture("protein_input"), config_of(CASES["protein"]))
    @test_throws ArgumentError build_contrast_analysis(lfq, "~ group_", ["a" => "group_A - group_Ctrl"]; method = "nope")
    @test_throws ArgumentError build_contrast_analysis(lfq, "~ group_", ["a" => "group_A - group_Ctrl"];
                                                       method = (name = "lm", span = 0.5))
end

@testset "a method registered by another package" begin
    mktempdir() do packages
        # the package is precompiled, so only what its __init__ registers is there after loading
        folder = joinpath(packages, "AddsMethod")
        mkpath(joinpath(folder, "src"))
        write(joinpath(folder, "Project.toml"), """
              name = "AddsMethod"
              uuid = "0b0e7a52-5f0c-4c0e-8a51-6f3c1f1d2a77"
              version = "0.1.0"

              [deps]
              Prolfqua = "$(Base.PkgId(Prolfqua).uuid)"
              """)
        write(joinpath(folder, "src", "AddsMethod.jl"), """
              module AddsMethod
              using Prolfqua
              __init__() = register_facade("added_lm", lfq -> Prolfqua.LMFacade(nothing); label = "Added model")
              end
              """)
        push!(LOAD_PATH, packages)
        try
            Base.require(Main, :AddsMethod)
            lfq = LFQData(read_fixture("protein_input"), config_of(CASES["protein"]))
            contrasts = ["a" => "group_A - group_Ctrl"]
            fit(method) = select(get_contrasts(build_contrast_analysis(lfq, "~ group_", contrasts; method)), Not("model_name"))
            # invokelatest: the package was loaded while this block runs
            @test isequal(Base.invokelatest(fit, "added_lm"), fit((name = "lm", weights = nothing)))
        finally
            pop!(LOAD_PATH)
            delete!(Prolfqua.FACADE_REGISTRY, "added_lm")
        end
    end
end
end
