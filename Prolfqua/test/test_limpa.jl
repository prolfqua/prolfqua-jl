# Parity of Prolfqua.Limpa with R limpa 1.4.2: fixtures from test/reference/generate_limpa_fixtures.R.
# Uses the helpers of test_limma.jl.

using Prolfqua.Limpa
using Prolfqua.Limma: update
using Prolfqua.Limpa: row_means
using Random: Xoshiro

const LIMPA_FIXTURES = joinpath(@__DIR__, "reference", "fixtures", "limpa")
read_limpa(name) = CSV.read(joinpath(LIMPA_FIXTURES, name * ".csv"), DataFrame; stringtype = String)

"The long tables written by `dump_fields`: field => matrix."
function read_fields(name)
    fields = Dict{String,Matrix{Float64}}()
    for g in groupby(read_limpa(name), :field; sort = false)
        M = fill(NaN, maximum(g.i), maximum(g.j))
        for r in eachrow(g)
            M[r.i, r.j] = coalesce(r.value, NaN)
        end
        fields[g.field[1]] = M
    end
    fields
end

"Values computed in Julia agree with the fields of a fixture: pairs of field name and value."
function check_fields(name, pairs...; rtol = 1e-8, atol = 1e-12)
    r = read_fields(name)
    for (field, value) in pairs
        @test agrees(as_matrix(value), r[field]; rtol, atol, label = "$name $field")
    end
end
numbers(x::NamedTuple) = collect(Float64, values(x))
numbers(x::Tuple) = collect(Float64, x)
id_matrix(df, columns = names(df)[2:end]) = reduce(hcat, [nan(df[!, c]) for c in columns])

const PEPTIDES = let df = read_limpa("peptides")
    EList(E = id_matrix(df, ["S$j" for j in 1:12]), genes = df.ID, samples = ["S$j" for j in 1:12],
          annotation = df[!, ["Protein.Group", "Genes", "Charge"]])
end
const LARGE = id_matrix(read_limpa("large"))

@testset "limpa: detection curves" begin
    y = PEPTIDES.E
    seen = vec(any(!isnan, y; dims = 2))
    fit = dpc(PEPTIDES)
    check_fields("dpc_cn", "dpc" => numbers(fit.dpc), "mu" => fit.mu, "sigma" => fit.sigma,
                 "n.detected" => fit.n_detected, "nsamples" => fit.n_samples; rtol = 1e-7)
    check_fields("dpc_cn_large", "dpc" => numbers(dpc_cn(LARGE).dpc))
    check_fields("dpc_cn_start", "dpc" => numbers(dpc_cn(y; dpc_start = (-3, 0.5), iterations = 4).dpc))
    for (name, robust) in (("dpc_on", true), ("dpc_on_not_robust", false))
        on = dpc(y; model = "on", robust)
        check_fields(name, "dpc" => numbers(on.dpc), "dpc.start" => numbers(on.dpc_start), "mu.obs" => on.mu_obs,
                     "mu.mis" => on.mu_mis, "s2.obs" => on.s2_obs, "mu.prior" => on.mu_prior, "n.prior" => on.n_prior,
                     "df.prior" => on.df_prior, "s2.prior" => on.s2_prior)
    end
    # R's L-BFGS-B stops before the minimum
    check_fields("dpc_legacy", "dpc" => numbers(dpc_legacy(y).dpc); rtol = 1e-3)
    check_fields("dpc_legacy_large", "dpc" => numbers(dpc_legacy(LARGE).dpc); rtol = 1e-3)
    slopes = vec(read_fields("dpc_intercept")["slope"])
    check_fields("dpc_intercept", "small" => [estimate_dpc_intercept(y; dpc_slope = s) for s in slopes],
                 "large" => [estimate_dpc_intercept(LARGE; dpc_slope = s) for s in slopes])
    cn = observed_moments_cn(; mean_comp = [2, 4, 6, 9], sd_comp = [0.5, 1, 2, 3])
    on = complete_moments_on(; mean_obs = [2, 4, 6, 9], sd_obs = [0.5, 1, 2, 3])
    check_fields("moments", "cn_mean" => cn.mean_obs, "cn_sd" => cn.sd_obs, "cn_prob" => cn.prob_obs,
                 "on_mean" => on.mean_comp, "on_sd" => on.sd_comp, "on_prob" => on.prob_obs)
    @test_throws ArgumentError dpc(y; model = "both")
    @test_throws ArgumentError dpc(y[1:2, :])
end

@testset "limpa: imputation" begin
    y = PEPTIDES.E
    columns(x) = hcat(x.mu_missing, x.prediction_variance, x.n_missing)
    check_fields("impute", "both" => impute_by_exp_tilt(y), "both" => impute_by_exp_tilt(PEPTIDES).E,
                 "prior" => impute_by_exp_tilt(y; dpc_slope = 0.5, prior_logfc = 1.5),
                 "by_rows" => columns(exp_tilt_by_rows(y)), "by_columns" => columns(exp_tilt_by_columns(y)))
    raw = EList(E = [isnan(v) ? 0.0 : 2^v for v in y], raw = true)
    @test impute_by_exp_tilt(raw).E ≈ impute_by_exp_tilt(y)
end

@testset "limpa: zero-truncated binomial" begin
    r = read_fields("ztbinom")
    x = vec(r["x"])
    p = vec(r["p"])
    logit(p) = log(p / (1 - p))
    tails = pztbinom_both_tails([1, 2, 5, 9, 10], 10, logit.([0.1, 0.3, 0.5, 0.9, 0.999]))
    y = PEPTIDES.E
    seen = vec(any(!isnan, y; dims = 2))
    detected = vec(sum(!isnan, y; dims = 2))[seen]
    X = hcat(ones(count(seen)), row_means(y)[seen])
    fit = fit_zt_logit(detected, 12, X)
    capped = fit_zt_logit(detected, 12, X; capped = true)
    not_one = p .!= 1
    check_fields("ztbinom", "density" => dztbinom(x, 10, p), "log_density" => dztbinom(x, 10, p; log = true),
                 "logit_density" => dztbinom(x[not_one], 10, logit.(p[not_one]); log = true, logit_p = true),
                 "lower" => pztbinom(x, 10, p), "upper" => pztbinom(x, 10, p; lower_tail = false),
                 "left" => tails.left_p_value, "right" => tails.right_p_value, "total" => tails.total_prob,
                 "beta" => fit.beta, "deviance" => fit.deviance, "fitted" => fit.p, "capped_beta" => capped.beta,
                 "capped_alpha" => capped.alpha, "capped_deviance" => capped.deviance)
end

@testset "limpa: one protein" begin
    matrix(name) = id_matrix(read_limpa(name), names(read_limpa(name)))
    y = matrix("one_protein")
    w = matrix("one_protein_weights")
    fields(fit) = ("protein.expression" => fit.protein_expression, "standard.error" => fit.standard_error,
                   "value" => fit.value)
    check_fields("protein_bfgs", fields(peptides2protein_bfgs(y))...)
    check_fields("protein_bfgs_weights",
                 fields(peptides2protein_bfgs(y; weights = w, sigma = 0.3, newton_polish = false))...)
    check_fields("protein_bfgs_with_empty", fields(peptides2protein_bfgs(matrix("one_protein_with_empty")))...)
    check_fields("protein_newton", fields(peptides2protein_newton(y))...)
    complete = impute_by_exp_tilt(y)
    check_fields("protein_without_nas", "plain" => peptides2protein_without_nas(complete),
                 "weighted" => peptides2protein_without_nas(complete; weights = w, sigma = 0.3, prior_logfc = 1))
end

"The protein values R computed, as an EList: input of all that follows the quantification."
function read_quantified(name)
    r = read_fields(name)
    genes = read_limpa(name * "_genes")
    EList(E = r["E"], samples = PEPTIDES.samples, genes = genes.ID, annotation = genes[!, 2:end],
          other = Dict("standard_error" => r["standard.error"], "n_observations" => r["n.observations"]))
end
const QUANTIFIED = read_quantified("quant")

@testset "limpa: all proteins" begin
    # R stops its optimiser early: a change of the starting values by 1e-15 moves single proteins by 1e-4. So most
    # proteins agree to rounding and a few to 1e-4.
    function check_quant(q, name)
        r = read_quantified(name)
        for (julia, reference) in ((q.E, r.E), (q.other["standard_error"], r.other["standard_error"]))
            difference = vec(maximum(abs.(julia .- reference); dims = 2))
            @test maximum(difference) < 2e-4
            @test count(<(1e-6), difference) > 0.9 * length(difference)
        end
        check_fields(name, "n.observations" => q.other["n_observations"], "dpc" => numbers(q.parameters.dpc))
        @test q.genes == r.genes
        @test q.samples == PEPTIDES.samples
        @test q.annotation.PropObs ≈ r.annotation.PropObs
        q
    end
    q = check_quant(dpc_quant(PEPTIDES; dpc = dpc(PEPTIDES)), "quant")
    check_fields("quant", "prior.mean" => q.parameters.prior_mean, "prior.sd" => q.parameters.prior_sd,
                 "prior.logFC" => q.parameters.prior_logfc)
    # limpa also keeps Charge, which differs between the peptides of a protein
    @test q.annotation[!, ["Genes", "NPrec"]] == QUANTIFIED.annotation[!, ["Genes", "NPrec"]]
    @test names(q.annotation) == ["Genes", "NPrec", "PropObs"]
    check_quant(dpc_quant(PEPTIDES), "quant_default_slope")
    by_row = check_quant(dpc_quant_by_row(PEPTIDES; dpc = dpc(PEPTIDES)), "quant_by_row")
    @test by_row.annotation[!, 1:3] == PEPTIDES.annotation
    single = update(PEPTIDES; annotation = DataFrame("Protein.Group" => PEPTIDES.genes))
    @test (@test_logs (:info,) dpc_quant(single; dpc = dpc(PEPTIDES))).E == by_row.E
    @test dpc_quant(PEPTIDES.E, PEPTIDES.annotation[!, "Protein.Group"]).E == dpc_quant(PEPTIDES).E

    ids = PEPTIDES.annotation[!, "Protein.Group"]
    h = dpc_quant_hyperparam(PEPTIDES, ids)
    rows = dpc_impute_hyperparam(PEPTIDES)
    o = sortperm(ids)
    residual = protein_res_var_from_complete_peptide_data(impute_by_exp_tilt(PEPTIDES.E)[o, :], ids[o])
    check_fields("hyperparam", "mean" => h.prior_mean, "sd" => h.prior_sd, "logfc" => h.prior_logfc,
                 "sigma" => h.sigma, "row_mean" => rows.prior_mean, "row_sd" => rows.prior_sd,
                 "row_logfc" => rows.prior_logfc, "s2" => residual.s2, "df" => residual.df_residual)
    @test_throws ArgumentError dpc_quant(PEPTIDES, "Protein")
end

@testset "limpa: linear models" begin
    group = repeat(["A", "B", "C"]; inner = 4)
    design = DataFrame([g => Float64.(group .== g) for g in ("A", "B", "C")])
    block = repeat(1:4; outer = 3)
    function check_model(fit, name; rtol = 1e-6)
        for (field, value) in read_fields(name)
            jvalue = field == "weights" ? fit.elist.weights : field == "trend.x" ? fit.trend.x :
                     field == "trend.y" ? fit.trend.y : field == "sample.weights" ? fit.sample_weights :
                     field == "correlation" ? fit.correlation : field == "span" ? fit.span :
                     getfield(fit, R_FIELDS[field])
            @test agrees(as_matrix(jvalue), value; rtol, atol = 1e-10, label = "$name $field")
        end
    end
    check_model(ebayes(dpc_de(QUANTIFIED, design)), "de")
    check_model(dpc_de(QUANTIFIED, design; sample_weights = true), "de_sample_weights")
    check_model(dpc_de(QUANTIFIED, design; block), "de_block")
    check_model(dpc_de(QUANTIFIED, design; block, var_group = group), "de_block_var_group")
    check_model(vooma_lm_fit_with_imputation(QUANTIFIED, design), "vooma_plain")
    prior = read_limpa("prior_weights")
    check_model(vooma_lm_fit_with_imputation(QUANTIFIED, design; imputed = QUANTIFIED.other["n_observations"] .== 0,
                                             prior_weights = id_matrix(prior, names(prior)), legacy_span = true),
                "vooma_prior_weights")
    @test_throws ArgumentError dpc_de(PEPTIDES, design)
    @test_throws ArgumentError dpc_de(QUANTIFIED, design; prior_weights = ones(12), sample_weights = true)
end

@testset "limpa: scaling and filters" begin
    # the sign of an axis is arbitrary
    for (name, m) in (("mds", mds_using_ses(QUANTIFIED; top = 30)),
                      ("mds_common", mds_using_ses(QUANTIFIED; top = 30, gene_selection = "common", dim_plot = (1, 3))))
        r = read_fields(name)
        @test abs.(m.x) ≈ abs.(vec(r["x"])) rtol = 1e-6
        @test abs.(m.y) ≈ abs.(vec(r["y"])) rtol = 1e-6
        @test m.var_explained ≈ vec(r["var.explained"]) rtol = 1e-6
    end

    groups = copy(PEPTIDES.annotation[!, "Protein.Group"])
    groups[[3, 17, 40]] .*= ";Q1"
    annotation = copy(PEPTIDES.annotation)
    annotation[!, "Protein.Group"] = groups
    annotation.Proteotypic = [(1, 1, 0, 1, 1, 1, 0)[mod1(i, 7)] for i in eachindex(groups)]
    y = update(PEPTIDES; annotation)
    kept = filter_singleton_peptides(filter_non_proteotypic_peptides(filter_compound_proteins(y)); min_n_peptides = 3)
    r = read_limpa("filtered_genes")
    @test kept.genes == r.ID
    @test kept.annotation == r[!, 2:end]
    @test isequal(kept.E, PEPTIDES.E[indexin(kept.genes, PEPTIDES.genes), :])
    single = filter_compound_proteins(PEPTIDES.E, groups)
    @test size(single, 1) == length(groups) - 3
    proteins = PEPTIDES.annotation[!, "Protein.Group"]
    @test size(filter_singleton_peptides(PEPTIDES.E, proteins; min_n_peptides = 8), 1) == 80
    @test_throws ArgumentError filter_non_proteotypic_peptides(PEPTIDES.E, fill(2, length(groups)))
    @test filter_by_detection(QUANTIFIED; n_samples = 5, n_detections = 2) == (read_limpa("detected").detected .== 1)
    @test remove_na_rows(PEPTIDES; nobs_min = 6).genes == read_limpa("nobs6").ID
    @test isequal(remove_na_rows(PEPTIDES.E; nobs_min = 6), remove_na_rows(PEPTIDES; nobs_min = 6).E)
end

@testset "limpa: simulated data" begin
    # share of missing values and the effect sizes; the random numbers are not R's
    y = sim_protein_data_set(; n_peptides = 4000, prop_missing = 0.3, rng = Xoshiro(1))
    @test 0.28 < count(isnan, y.E) / length(y.E) < 0.32
    @test sort(unique(y.annotation.DEStatus)) == ["Down", "NotDE", "Up"]
    change = row_means(y.other["E_complete"][:, 6:10]) .- row_means(y.other["E_complete"][:, 1:5])
    @test abs(sum(change[y.annotation.DEStatus.=="Up"]) / count(==("Up"), y.annotation.DEStatus) - 1) < 0.1
    @test y.genes[1] == "Peptide0001" && y.annotation.Protein[5] == "Protein0002"
    @test y.targets.Group == repeat(1:2; inner = 5)
    # the estimated curve is close to the simulated one
    curve = dpc(y).dpc
    @test abs(curve.beta1 - y.parameters.dpc[2]) < 0.1
    cn = sim_complete_data_cn(100_000; rng = Xoshiro(2))
    @test abs(count(!, cn.is_missing) / 100_000 - observed_moments_cn().prob_obs[1]) < 0.01
    on = sim_complete_data_on(100_000; rng = Xoshiro(3))
    @test abs(sum(on.y_complete) / 100_000 - complete_moments_on().mean_comp[1]) < 0.02
end

@testset "limpa: readers" begin
    file(name) = joinpath(LIMPA_FIXTURES, name)
    function check_read(el, name)
        r = read_limpa(name * "_E")
        @test el.genes == r.ID
        @test el.samples == names(r)[2:end]
        @test agrees(el.E, id_matrix(r); label = name)
        isfile(file(name * "_genes.csv")) || return
        annotation = read_limpa(name * "_genes")
        @test names(el.annotation) == names(annotation)[2:end]
        @test all(isequal(string.(el.annotation[!, c]), string.(annotation[!, c])) for c in names(el.annotation))
    end
    quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
    diann = quiet(() -> read_diann(file("diann_report.tsv")))
    check_read(diann, "diann")
    from_table = quiet(() -> read_diann(CSV.read(file("diann_report.tsv"), DataFrame; delim = '\t')))
    @test isequal(from_table.E, diann.E)
    raw = elist_from_long_format(file("diann_report.tsv"); run_column = "Run",
                                 feature_column = ["Precursor.Id", "Proteotypic"],
                                 intensity_column = "Precursor.Normalised", matrix_columns = "RT", log = false)
    @test raw.raw
    check_read(raw, "long_raw")
    @test raw.other["RT"] == id_matrix(read_limpa("long_raw_RT"))
    spectronaut = quiet(() -> read_spectronaut(file("spectronaut_report.tsv")))
    check_read(spectronaut, "spectronaut")
    targets = read_limpa("spectronaut_targets")
    @test spectronaut.targets[!, "R.FileName"] == spectronaut.samples == targets.ID
    @test spectronaut.targets[!, "R.Condition"] == targets[!, "R.Condition"]
    check_read(quiet(() -> read_fragpipe(file("combined_ion.tsv"))), "fragpipe")
    check_read(quiet(() -> read_fragpipe(file("combined_ion.tsv"); log = false, maxlfq = true)), "fragpipe_raw")
    matched = quiet(() -> read_fragpipe(file("combined_ion.tsv"); match_type_key = " Match Type"))
    @test all((matched.other["match_type"] .== "MS/MS") .== .!isnan.(matched.E))
    check_read(quiet(() -> read_maxquant(file("peptides.txt"))), "maxquant")
    @test_throws ArgumentError read_diann(file("diann_report.tsv"); run_column = "File")
    @test_throws ArgumentError read_diann(file("diann_report.csv"))
    @test_throws ArgumentError read_diann(file("diann_report.parquet"))   # DuckDB not loaded
end
