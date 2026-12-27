# Input R prolfqua rejects must stop here too, and calls must leave their input unchanged.

const EDGE = CASES["no_intercept"]
edge_data() = allowmissing(read_fixture("edge_input"))
edge_groups() = ["A_vs_Ctrl" => "group_A - group_Ctrl", "B_vs_Ctrl" => "group_B - group_Ctrl"]
fit_edge(data = edge_data(); modelstr = "~ group_", contrasts = edge_groups(), config = config_of(EDGE),
         method = "lm") = build_contrast_analysis(LFQData(data, config), modelstr, contrasts; method)
raw_config() = (config = config_of(EDGE); config.is_response_transformed = false; config)
peptide_config() = (config = config_of(CASES["peptide"]); config.work_intensity = "abundance"; config)

"The edge data with `value` in `column` at `rows`."
function changed(column, rows, value; data = edge_data())
    data[rows, column] .= value
    data
end
first_observed(data = edge_data()) = [findfirst(!ismissing, data.abundance)]

"All but the first sample of each group missing: no residual degrees of freedom."
function one_replicate()
    data = edge_data()
    kept = Set(minimum(g.sampleName) for g in groupby(data, :group_))
    data.abundance[.!in.(data.sampleName, Ref(kept))] .= missing
    data
end

"The second sample under the name of the first."
function two_files()
    data = edge_data()
    names = unique(data.sampleName)
    data.sampleName = replace(data.sampleName, names[2] => names[1])
    data
end

"Peptides with the second sample under the name of the first."
function two_files_of_peptides()
    data = read_fixture("empty_sample_input")
    samples = unique(data.sampleName)
    data.sampleName = replace(data.sampleName, samples[2] => samples[1])
    LFQData(data, peptide_config())
end

"A contrast of the factor the model leaves out."
other_factor(method) = fit_edge(read_fixture("edge_two_input"); modelstr = "~ Treatment", method,
                                config = config_of(CASES["two_additive"]),
                                contrasts = ["main" => "TreatmentB - TreatmentA", "b" => "BackgroundX - BackgroundZ"])

const REJECTED_DATA = Dict{String,Function}(
    "duplicate_row" => () -> (data = edge_data(); fit_edge(vcat(data, data[first_observed(), :]))),
    "missing_key" => () -> fit_edge(changed("protein_Id", first_observed(), missing)),
    "missing_factor" => () -> fit_edge(changed("group_", first_observed(), missing)),
    "infinite_response" => () -> fit_edge(changed("abundance", first_observed(), Inf)),
    "nan_response" => () -> fit_edge(changed("abundance", first_observed(), NaN)),
    "not_transformed" => () -> fit_edge(config = raw_config()),
    "negative_intensity" => () -> begin
        raw = changed("abundance", first_observed(), -1.0; data = allowmissing(read_fixture("raw_input")))
        lfq = LFQData(raw, raw_config())
        logged = @test_logs (:warn, r"negative") match_mode = :any transform_lfqdata(lfq; method = "log2")
        build_contrast_analysis(logged, "~ group_", edge_groups())
    end,
    "not_aggregated" => () -> fit_edge(read_fixture("empty_sample_input"); config = peptide_config()),
    "group_without_data" => () -> fit_edge(changed("abundance", findall(==("B"), edge_data().group_), missing)),
    "no_residual_df" => () -> fit_edge(one_replicate()),
    "zero_rows" => () -> fit_edge(edge_data()[1:0, :]),
    "two_files_one_sample" => () -> fit_edge(two_files()),
    "two_files_one_sample_limma" => () -> fit_edge(two_files(); method = "limma"),
    "other_factor_limma" => () -> other_factor("limma"),
    "other_factor_limma_voom" => () -> other_factor("limma_voom"),
    "other_factor_limpa" => () -> other_factor("limpa"),
    "not_aggregated_limma" => () -> fit_edge(read_fixture("empty_sample_input"); config = peptide_config(), method = "limma"),
    "aggregated_limpa_nested" => () -> fit_edge(method = "limpa_nested"),
    "missing_count_limpa" => () -> fit_edge(changed("nrPeptides", first_observed(), missing); method = "limpa"),
    "no_donors_lm_impute" => () -> fit_edge(one_replicate(); method = "lm_impute"),
    "no_donors_limma_impute" => () -> fit_edge(one_replicate(); method = "limma_impute"),
    "infinite_lod" => () -> fit_edge(method = (name = "lm_impute", lod = Inf)),
    "unknown_lod_weight" => () -> fit_edge(method = (name = "lm_impute", lod_weight = "none")),
    "unknown_borrow_method" => () -> fit_edge(method = (name = "lm_impute", borrow_method = "none")),
    "unknown_df_method" => () -> fit_edge(method = (name = "limma_impute", df_method = "none")),
    "not_aggregated_lm_impute" => () -> fit_edge(read_fixture("empty_sample_input"); config = peptide_config(), method = "lm_impute"),
    "duplicate_contrast" => () -> fit_edge(contrasts = ["x" => "group_A - group_Ctrl", "x" => "group_B - group_Ctrl"]),
    "average_contrast" => () -> fit_edge(contrasts = ["x" => "group_A - group_Ctrl", "avg_x" => "group_B - group_Ctrl"]),
    "average_contrast_limma" => () -> fit_edge(contrasts = ["x" => "group_A - group_Ctrl", "avg_x" => "group_B - group_Ctrl"],
                                               method = "limma"),
    "two_files_medpolish" => () -> aggregate_lfqdata(two_files_of_peptides()),
    "aggregate_proteins_limpa" => () -> aggregate_lfqdata(LFQData(edge_data(), config_of(EDGE)); method = "limpa"),
)

@testset "rejected as in R: $(row.kind) $(row.case)" for row in eachrow(read_fixture("rejected"))
    run = row.kind == "formula" ? () -> fit_edge(modelstr = row.case) :
          row.kind == "contrast" ? () -> fit_edge(contrasts = ["x" => row.case]) : REJECTED_DATA[row.case]
    @test_throws ArgumentError run()
end

@testset "rejected on construction and aggregation" begin
    data = edge_data()
    @test_throws ArgumentError LFQData(vcat(data, data[first_observed(), :]), config_of(EDGE))
    peptides = allowmissing(read_fixture("empty_sample_input"))
    peptides[findfirst(!ismissing, peptides.abundance), "abundance"] = Inf
    @test_throws ArgumentError aggregate_lfqdata(LFQData(peptides, peptide_config()))
end

@testset "a missing value in a model column that is no factor" begin
    data = edge_data()
    data.extra = allowmissing([isodd(parse(Int, last(s))) ? "x" : "y" for s in data.sampleName])
    fit(method) = fit_edge(data; modelstr = "~ group_ + extra", method)
    methods = ["lm", "limma", "limma_voom", "limma_impute", "lm_impute", "limpa"]
    @test all(nrow(get_contrasts(fit(m))) > 0 for m in methods)
    # R's lm leaves out the samples without a value; here they would become a group named "missing"
    data.extra[data.sampleName .== first(data.sampleName)] .= missing
    for m in methods
        @test_throws "missing values: `extra`" fit(m)
    end
end

@testset "aggregation with two files for a sample" begin
    @test_throws "one file per sample" aggregate_lfqdata(two_files_of_peptides())
    @test_throws "one file per sample" aggregate_lfqdata(two_files_of_peptides(); method = "limpa")
end

@testset "models without the groups of the contrasts" begin
    @test_throws ArgumentError fit_edge(modelstr = "~ 1")
    two = LFQData(read_fixture("edge_two_input"), config_of(CASES["two_additive"]))
    background, treatment = "b" => "BackgroundX - BackgroundZ", "t" => "TreatmentB - TreatmentA"
    @test_throws ArgumentError build_contrast_analysis(two, "~ Treatment", [background])
    # as in R, a contrast the model cannot express is left out when others can be computed
    table = get_contrasts(build_contrast_analysis(two, "~ Treatment", [background, treatment]))
    @test unique(table.contrast) == ["t"]
    # cells are named in the order of the model's terms
    cells = ["c" => "`BackgroundX:TreatmentB` - `BackgroundX:TreatmentA`"]
    @test nrow(get_contrasts(build_contrast_analysis(two, "~ Background * Treatment", cells))) == 30
end

@testset "log2 of raw intensities, and of transformed data" begin
    raw = LFQData(read_fixture("raw_input"), raw_config())
    transformed = transform_lfqdata(raw; method = "log2")
    @test response(transformed) == "log2_abundance" && is_transformed(transformed)
    test_matches(data_long(transformed), read_fixture("raw_log2"), ["protein_Id", "sampleName"], ["log2_abundance"])
    test_matches(data_long(transform_lfqdata(raw)), read_fixture("raw_robscale"), ["protein_Id", "sampleName"],
                 ["transformedIntensity"]; rtol = 1e-10)
    again = @test_logs (:warn, r"already transformed") transform_lfqdata(transformed; method = "log2")
    @test response(again) == "log2_abundance"
    @test isequal(data_long(again), data_long(transformed))
end

@testset "matrix normalization against R" begin
    raw = LFQData(read_fixture("normalization_input"), raw_config())
    for method in ("vsn", "robscale_lowcv")
        normalized = transform_lfqdata(raw; method)
        @test is_transformed(normalized)
        test_matches(data_long(normalized), read_fixture("raw_" * method), ["protein_Id", "sampleName"],
                     [response(normalized)])
    end
    @test raw.data.abundance[3] == 0
end

@testset "aggregation with a sample without observations" begin
    lfq = LFQData(read_fixture("empty_sample_input"), peptide_config())
    aggregated = aggregate_lfqdata(lfq)
    test_matches(data_long(aggregated), read_fixture("empty_sample_medpolish"), ["protein_Id", "sampleName"],
                 ["medpolish"]; rtol = 1e-10)
    test_matches(data_long(transform_lfqdata(aggregated)), read_fixture("empty_sample_robscale"),
                 ["protein_Id", "sampleName"], ["transformedIntensity"]; rtol = 1e-10)
end

@testset "calls leave their input unchanged" begin
    data, config = edge_data(), config_of(EDGE)
    lfq = LFQData(data, config)
    config.work_intensity = "qValue"
    push!(config.factors, "other")
    @test response(lfq) == "abundance" && factor_keys(lfq) == ["group_"]
    data_long(lfq).abundance .= 1.0
    @test isequal(data_long(lfq), edge_data())
    for method in ["none", "robscale"]
        result = transform_lfqdata(lfq; method)
        @test result !== lfq && result.data !== lfq.data && result.config !== lfq.config
    end
    build_contrast_analysis(lfq, "~ group_", edge_groups())
    @test isequal(data_long(lfq), edge_data())

    p = DataFrame("contrast" => ["a", "a", "a", "b"], "p.value" => [0.01, missing, 0.03, 0.5])
    before = copy(p)
    adjusted = adjust_p_values(p)
    @test isequal(p, before)
    @test isequal(adjusted.FDR, [0.02, missing, 0.03, 0.5])
    named = adjust_p_values(DataFrame(g = [1, 1], p = [0.01, 0.02]); column = "p", group_by_col = "g", newname = "q")
    @test named.q == [0.02, 0.02]
end

@testset "negative weights fail one protein with a warning" begin
    case = CASES["weights"]
    lfq = LFQData(read_fixture(case["input"]), config_of(case))
    @test_logs (:warn, r"negative weight") match_mode = :any build_contrast_analysis(lfq, "~ group_", edge_groups())
end
