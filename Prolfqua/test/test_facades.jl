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
    aggregated = name == "peptide" && !endswith(method, "_nested")
    aggregated ? aggregate_lfqdata(lfq) : lfq, contrasts_of(CASES[name])
end

# The R wrapper's 0/0 at zero dispersion can depend on BLAS rounding. The supplementary
# reference uses R's vcov.glm(dispersion = 1) for those rows and p.adjust across the full family.
function bounded_reference(r, method)
    ref = read_fixture("peptide_detection_bounded")
    hurdle = method == "hurdle_nested"
    name = hurdle ? "binomial_firth_nested" : method
    ref = ref[ref.model_name .== name, Not(:model_name)]
    keys = [:protein_Id, :contrast]
    if hurdle
        ref = select(ref, keys, "p.value" => "p.value.detection", :FDR => "FDR.detection")
    end
    innerjoin(select(r, Not(setdiff(names(ref), string.(keys)))), ref; on = keys, validate = (true, true))
end

@testset "R parity of $(run["case"]) $(run["run"])" for run in RUNS
    method = NamedTuple(Symbol(k) => v for (k, v) in run["method"])
    lfq, contrasts = model_data(run["case"], method.name)
    table = get_contrasts(build_contrast_analysis(lfq, CASES[run["case"]]["modelstr"], contrasts; method))
    r = read_fixture("$(run["case"])_$(run["run"])_contrasts")
    if method.name in ("binomial_nested", "binomial_firth_nested", "hurdle_nested")
        @test nrow(r) == nrow(table)
        r = bounded_reference(r, method.name)
    end
    # limpa's protein values are optima, reproducible to about 1e-4 in R itself, and so is the detection curve of
    # `posterior`
    # `two_empty`: several floors p0 near 0 leave the likelihood flat; when its start values move by 1e-14, R's own
    # estimates move by up to 8e-4 and its weight sums by 4e-3
    rtol = method.name == "limpa_nested" ? 1e-4 : get(method, :lod_weight, "") != "posterior" ? 1e-8 :
           run["case"] == "two_empty" ? 5e-3 : 1e-5
    keys = [relevant_hierarchy_keys(lfq); "contrast"]
    columns = startswith(method.name, "ropeca") ? setdiff(RESULT_COLUMNS, ["std.error.unmoderated", "df.unmoderated"]) :
              [RESULT_COLUMNS; intersect(["lod_weight_sum"], names(r))]
    if method.name == "hurdle_nested"
        append!(columns, ["p.value.intensity", "FDR.intensity", "estimate.detection", "p.value.detection",
                          "FDR.detection", "chisq.hurdle", "df.hurdle"])
    end
    if method.name in ("lmer_nested", "firth", "rfit", "rfit_impute")
        test_matches(table, r, keys, String[])
        joined = innerjoin(table, r; on = keys, renamecols = "" => "_r")
        for col in columns
            # Different optimizers for the REML and Firth likelihoods. The rank scale depends on
            # the stopping point of a search on a step function of pairwise residual differences.
            atol = if method.name == "lmer_nested"
                col in ("df", "df.unmoderated") ? 0.55 :
                col in ("conf.low", "conf.high") ? 0.002 :
                col in ("statistic", "sigma") ? 0.004 : col in ("estimate", "avg_abundance") ? 3e-5 : 5e-4
            elseif col in ("estimate", "avg_abundance")
                1e-8
            else
                method.name == "firth" ? 5e-6 : 3e-5
            end
            agree = same.(joined[!, col], joined[!, col * "_r"]; atol)
            all(agree) || @info "column $col differs" rows = joined[.!agree, [keys; col; col * "_r"]]
            @test all(agree)
        end
        @test coalesce.(joined.FDR .< 0.1, false) == coalesce.(joined.FDR_r .< 0.1, false)
    else
        # Refitting the rounded weights CSV in R shifts posterior estimates by up to 8e-8.
        # Near zero use an absolute tolerance for the effect and t statistic only.
        effect_atol = run["case"] == "weights" && run["run"] == "posterior" ? 8e-8 : 1e-10
        test_matches(table, r, keys, columns; rtol, effect_atol)
    end
    types = innerjoin(table, r; on = keys, renamecols = "" => "_r")
    @test types.estimate_type == types.estimate_type_r
    if method.name == "hurdle_nested"
        @test isequal(types.hurdle_components, types.hurdle_components_r)
    end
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
    # all donors miss group B, the borrowers have one value per group: they borrow sigma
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

    # proteins with one peptide each: the values of the peptides
    single = LFQData(read_fixture("one_peptide_input"), peptides.config)
    proteins = aggregate_lfqdata(single; method = "limpa")
    filled = aggregate_lfqdata(single; method = "limpa", impute_only = true)
    keys = ["protein_Id", "sampleName"]
    @test hierarchy_keys(proteins) == ["protein_Id"]
    test_matches(data_long(proteins), data_long(filled), keys, ["limpa", "limpa_se"])
    test_matches(data_long(proteins), read_fixture("one_peptide_limpa"), keys, ["limpa", "limpa_se"]; rtol = 2e-4)
    # median polish leaves no standard errors behind
    polished = aggregate_lfqdata(aggregate_lfqdata(peptides; method = "limpa", impute_only = true))
    @test polished.config.opt_se === nothing
    test_matches(data_long(polished), read_fixture("completed_medpolish"), keys, ["medpolish"]; rtol = 2e-4)
    table = get_contrasts(build_contrast_analysis(polished, "~ group_", contrasts_of(CASES["peptide"]); method = "limpa"))
    test_matches(table, read_fixture("completed_medpolish_limpa_contrasts"), ["protein_Id", "contrast"], ["estimate"];
                 rtol = 1e-3)
end
