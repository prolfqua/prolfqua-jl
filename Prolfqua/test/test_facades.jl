# The methods beside `lm` against R prolfqua: contrasts, rows without estimate, limpa's aggregation.

const RUNS = JSON.parsefile(joinpath(FIXTURES, "methods.json"))

function edge_case(name)
    case = CASES[name]
    LFQData(read_fixture(case["input"]), config_of(case)), contrasts_of(case)
end
contrasts_of(case) = [String(k) => String(v) for (k, v) in case["contrasts"]]

"What R fitted: the data of an edge case, or a simulated case after robscale and median polish."
function model_data(name, method)
    haskey(CASES[name], "input") && return edge_case(name)
    lfq = transform_lfqdata(LFQData(read_fixture(name * "_input"), config_of(CASES[name])))
    aggregated = name == "peptide" && method != "limpa_nested"
    aggregated ? aggregate_lfqdata(lfq) : lfq, contrasts_of(CASES[name])
end

@testset "R parity of $(run["case"]) $(run["run"])" for run in RUNS
    method = NamedTuple(Symbol(k) => v for (k, v) in run["method"])
    lfq, contrasts = model_data(run["case"], method.name)
    table = get_contrasts(build_contrast_analysis(lfq, CASES[run["case"]]["modelstr"], contrasts; method))
    r = read_fixture("$(run["case"])_$(run["run"])_contrasts")
    # limpa's protein values are optima, reproducible to about 1e-4 in R itself, and so is the detection curve of
    # `posterior`; a protein without residual variance puts rounding noise into the trend of limma_voom
    rtol = method.name == "limpa_nested" ? 1e-4 :
           get(method, :lod_weight, "") == "posterior" ? 1e-5 :
           startswith(method.name, "limma_voom") && run["case"] in ("features", "zero_and_absent") ? 1e-6 : 1e-8
    keys = [relevant_hierarchy_keys(lfq); "contrast"]
    test_matches(table, r, keys, [RESULT_COLUMNS; intersect(["lod_weight_sum"], names(r))]; rtol)
    types = innerjoin(table, r; on = keys, renamecols = "" => "_r")
    @test types.estimate_type == types.estimate_type_r
    @test all(table.model_name .== method.name)
    run["case"] == "protein" && @test names(table) == names(r)
end

@testset "features and contrasts without an estimate: $method" for method in ["lm", "limma"]
    lfq, contrasts = edge_case("features")
    analysis = build_contrast_analysis(lfq, "~ group_", contrasts; method)
    r = read_fixture("features_$(method)_missing")
    @test isequal(get_missing(analysis), r[!, ["protein_Id", "contrast"]])
    @test nrow(get_missing(analysis)) + nrow(get_contrasts(analysis)) == 2 * length(unique(lfq.data.protein_Id))
end

@testset "weights that are not configured" begin
    lfq, contrasts = edge_case("weights")
    own = copy(lfq.data)
    own.my_weight = own.nrPeptides
    named = LFQData(own, lfq.config)
    for name in ["limma", "limma_voom"]
        fit(weights) = get_contrasts(build_contrast_analysis(named, "~ group_", contrasts; method = (; name, weights)))
        @test isequal(fit("my_weight"), fit("nrPeptides"))
        @test !isequal(fit(nothing).estimate, fit("nrPeptides").estimate)
        @test_throws ArgumentError fit("no_such_column")
    end
end

@testset "borrowed covariance without a coefficient of the borrower" begin
    # all donors miss group B, the borrowers have one value per group: they borrow sigma. R leaves out the variance of
    # the coefficient the donors lack and gets too small standard errors
    data = edge_data()
    proteins = unique(data.protein_Id)
    few = in.(data.protein_Id, Ref(proteins[1:10]))
    first_sample = Set(minimum(g.sampleName) for g in groupby(data, :group_))
    data.abundance[.!few .& (data.group_ .== "B")] .= missing
    data.abundance[few .& .!in.(data.sampleName, Ref(first_sample))] .= missing
    fit(borrow_method) = get_contrasts(fit_edge(data; method = (; name = "lm_impute", lod_weight = "detection", borrow_method)))
    @test isequal(fit("vcov"), fit("sigma"))
end

@testset "limpa aggregation" begin
    peptides = transform_lfqdata(LFQData(read_fixture("peptide_input"), config_of(CASES["peptide"])))
    for (impute_only, name) in [false => "limpa_proteins", true => "limpa_peptides"]
        result = aggregate_lfqdata(peptides; method = "limpa", impute_only)
        r = read_fixture(name)
        keys = hierarchy_keys(result)
        @test names(result.data) == names(r)
        @test keys == (impute_only ? ["protein_Id", "peptide_Id"] : ["protein_Id"])
        @test (response(result), result.config.opt_se) == ("limpa", "limpa_se")
        test_matches(data_long(result), r, [keys; "sampleName"], [nr_children_col(result)])
        test_matches(data_long(result), r, [keys; "sampleName"], ["limpa", "limpa_se"]; rtol = 2e-4)
        joined = innerjoin(result.data, r; on = [keys; "sampleName"], renamecols = "" => "_r")
        @test count(isapprox.(joined.limpa, joined.limpa_r; rtol = 1e-6)) > 0.95 * nrow(r)
    end
    @test_throws ArgumentError aggregate_lfqdata(peptides; method = "mean")

    # proteins with one peptide each, which R's AggregateLimpa stops on: the values of the peptides
    first_peptide = Dict(reverse(unique(tuple.(peptides.data.protein_Id, peptides.data.peptide_Id))))
    single = peptides.data[[first_peptide[p] == q for (p, q) in zip(peptides.data.protein_Id, peptides.data.peptide_Id)], :]
    single = LFQData(single, peptides.config)
    proteins = aggregate_lfqdata(single; method = "limpa")
    filled = aggregate_lfqdata(single; method = "limpa", impute_only = true)
    @test hierarchy_keys(proteins) == ["protein_Id"]
    test_matches(data_long(proteins), data_long(filled), ["protein_Id", "sampleName"], ["limpa", "limpa_se"])
    # median polish leaves no standard errors behind
    polished = aggregate_lfqdata(aggregate_lfqdata(peptides; method = "limpa", impute_only = true))
    @test polished.config.opt_se === nothing
    contrasts = contrasts_of(CASES["peptide"])
    @test nrow(get_contrasts(build_contrast_analysis(polished, "~ group_", contrasts; method = "limpa"))) == 120
end
