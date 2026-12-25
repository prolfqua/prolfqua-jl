# Parity of Prolfqua.Limma with R limma 3.68.5: fixtures from test/reference/generate_limma_fixtures.R.

using Prolfqua.Limma
using Prolfqua.Limma: natural_spline, ls_fit

const LIMMA_FIXTURES = joinpath(@__DIR__, "reference", "fixtures", "limma")
read_limma(name) = CSV.read(joinpath(LIMMA_FIXTURES, name * ".csv"), DataFrame; stringtype = String)
nan(v) = [ismissing(x) ? NaN : Float64(x) for x in v]

"A fixture with an ID column as (matrix, ids, column names)."
function read_limma_matrix(name)
    df = read_limma(name)
    reduce(hcat, [nan(df[!, c]) for c in names(df)[2:end]]), String.(df.ID), names(df)[2:end]
end

"A fitted object dumped as field, i, j, value: field => matrix."
function read_limma_fit(name)
    df = read_limma(name)
    fields = Dict{String,Matrix{Float64}}()
    for g in groupby(df, :field; sort = false)
        M = fill(NaN, maximum(g.i), maximum(g.j))
        for r in eachrow(g)
            M[r.i, r.j] = coalesce(r.value, NaN)
        end
        fields[g.field[1]] = M
    end
    fields
end

const R_FIELDS = Dict("coefficients" => :coefficients, "stdev.unscaled" => :stdev_unscaled, "sigma" => :sigma,
                      "df.residual" => :df_residual, "Amean" => :Amean, "cov.coefficients" => :cov_coefficients,
                      "df.prior" => :df_prior, "s2.prior" => :s2_prior, "var.prior" => :var_prior,
                      "s2.post" => :s2_post, "t" => :t, "df.total" => :df_total, "p.value" => :p_value,
                      "lods" => :lods, "F" => :F, "F.p.value" => :F_p_value, "E" => :E, "weights" => :weights)

as_matrix(v::Real) = fill(Float64(v), 1, 1)
as_matrix(v::AbstractVector) = reshape(Float64.(v), :, 1)
as_matrix(v::AbstractMatrix) = Float64.(v)

"Elementwise agreement (NaN where R has NA); prints the worst element when it fails."
function agrees(j::AbstractMatrix, r::AbstractMatrix; rtol = 1e-8, atol = 1e-12, label = "")
    if size(j) != size(r)
        println("  $label: size $(size(j)) vs R $(size(r))")
        return false
    end
    worst, at = 0.0, nothing
    for k in eachindex(r)
        x, y = j[k], r[k]
        if isnan(x) || isnan(y)
            isnan(x) && isnan(y) && continue
            println("  $label: NaN mismatch at $(Tuple(CartesianIndices(r)[k])): $x vs R $y")
            return false
        end
        x == y && continue
        excess = abs(x - y) / (atol + rtol * max(abs(x), abs(y)))
        excess > worst && ((worst, at) = (excess, k))
    end
    worst <= 1 && return true
    where = Tuple(CartesianIndices(r)[at])
    println("  $label: at $where $(j[at]) vs R $(r[at]) ($(round(worst; sigdigits = 3)) × tol)")
    false
end

"All fields of the R fixture `name` agree with `fit`."
function check_fit(fit, name; rtol = 1e-8, atol = 1e-12, tol = Dict{String,Float64}())
    for (field, value) in read_limma_fit(name)
        jvalue = getfield(fit, R_FIELDS[field])
        ok = jvalue !== nothing &&
             agrees(as_matrix(jvalue), value; rtol = get(tol, field, rtol), atol, label = "$name $field")
        @test ok
    end
end

"A top table agrees with the R fixture: same columns, rows in the same order, values to `rtol`."
function check_table(tab::DataFrame, name; rtol = 1e-8)
    r = read_limma(name)
    @test names(tab) == names(r)
    @test String.(tab.ID) == String.(r.ID)
    for c in names(r)[2:end]
        @test agrees(as_matrix(nan(tab[!, c])), as_matrix(nan(r[!, c])); rtol, label = "$name $c")
    end
end

@testset "Limma parity with R limma" begin
    y, genes, _ = read_limma_matrix("y")
    ym, _, _ = read_limma_matrix("ym")
    obs_weights, _, _ = read_limma_matrix("weights")
    samples = read_limma("samples")
    design_df = read_limma("design")
    design, design_names = Matrix{Float64}(design_df), names(design_df)

    cm = make_contrasts(["BvsA" => "groupB - groupA", "CvsA" => "groupC - groupA",
                         "avg" => "(groupB + groupC) / 2 - groupA"], design_names)
    @test cm.matrix == read_limma_matrix("contrast_matrix")[1]

    @testset "complete data" begin
        fit = lm_fit(y, design; genes, coef_names = design_names)
        check_fit(fit, "complete_lmfit")
        fit2 = contrasts_fit(fit, cm)
        check_fit(fit2, "complete_contrasts")
        eb = ebayes(fit2)
        check_fit(eb, "complete_ebayes")
        check_fit(ebayes(fit2; trend = true), "complete_ebayes_trend")
        check_fit(ebayes(fit2; robust = true), "complete_ebayes_robust")
        check_fit(ebayes(fit2; trend = true, robust = true), "complete_ebayes_trend_robust")
        check_fit(ebayes(fit2; legacy = false), "complete_ebayes_newhyper")
        check_table(top_table(eb; coef = "BvsA", number = Inf, confint = true), "complete_toptable_bvsa")
        check_table(top_table(eb; number = Inf), "complete_toptable_f")
        check_table(top_table(eb; coef = 1:2, number = Inf), "complete_toptable_f12")
        check_table(top_table(eb; coef = 2, number = 25, sort_by = "logFC", p_value = 0.3, lfc = 0.2),
                    "complete_toptable_filtered")
        @test agrees(as_matrix(nan(decide_tests(eb))), read_limma_matrix("complete_decidetests")[1])
        @test agrees(as_matrix(nan(decide_tests(eb; method = "global", p_value = 0.1, lfc = 0.5))),
                     read_limma_matrix("complete_decidetests_global")[1])
        tr = treat(fit2; lfc = 0.5)
        check_fit(tr, "complete_treat")
        check_table(top_treat(tr; coef = 1, number = Inf), "complete_toptreat")
    end

    @testset "missing values" begin
        fitm = lm_fit(ym, design; genes, coef_names = design_names)
        check_fit(fitm, "missing_lmfit")
        fitm2 = contrasts_fit(fitm, cm)
        check_fit(fitm2, "missing_contrasts")
        ebm = ebayes(fitm2)
        check_fit(ebm, "missing_ebayes")
        check_fit(ebayes(fitm2; trend = true), "missing_ebayes_trend")
        check_fit(ebayes(fitm2; robust = true), "missing_ebayes_robust")
        check_fit(ebayes(fitm2; trend = true, robust = true), "missing_ebayes_trend_robust")
        check_fit(ebayes(fitm2; legacy = true), "missing_ebayes_legacy")
        check_fit(ebayes(fitm2; legacy = true, trend = true), "missing_ebayes_legacy_trend")
        check_fit(ebayes(fitm2; legacy = true, robust = true), "missing_ebayes_legacy_robust")
        check_table(top_table(ebm; coef = 1, number = Inf, confint = 0.9), "missing_toptable")
        check_table(top_table(ebm; number = Inf), "missing_toptable_f")
        @test agrees(as_matrix(nan(decide_tests(ebm))), read_limma_matrix("missing_decidetests")[1])
    end

    @testset "more than 200 features, infinite prior df" begin
        y_many, ids, _ = read_limma_matrix("y_many")
        fit = contrasts_fit(lm_fit(y_many, design; genes = ids, coef_names = design_names), cm)
        check_fit(ebayes(fit; trend = true), "many_ebayes_trend")
        check_fit(ebayes(fit; trend = true, robust = true), "many_ebayes_trend_robust")
        y_equal, ids, _ = read_limma_matrix("y_equal")
        fit = contrasts_fit(lm_fit(y_equal, design; genes = ids, coef_names = design_names), cm)
        eb = ebayes(fit)
        @test eb.df_prior == Inf
        check_fit(eb, "equal_ebayes")
        check_fit(ebayes(fit; robust = true), "equal_ebayes_robust")
    end

    @testset "coefficients named like result columns" begin
        eb = ebayes(lm_fit(y, design; genes, coef_names = ["F", "ID", "AveExpr"]))
        tab = top_table(eb; number = 5)
        @test names(tab) == ["ID", "F", "ID.1", "AveExpr", "AveExpr.1", "F.1", "P.Value", "adj.P.Val"]
        r = read_limma("clash_toptable_f")
        @test tab.ID == r.ID
        @test agrees(as_matrix(tab[!, "F.1"]), as_matrix(r[!, "F.1"]))
        rows = indexin(tab.ID, genes)
        @test tab.F == eb.coefficients[rows, 1] && tab[!, "ID.1"] == eb.coefficients[rows, 2]
        @test tab[!, "AveExpr.1"] == eb.Amean[rows]
    end

    @testset "weights and designs" begin
        check_fit(ebayes(lm_fit(y, design; weights = obs_weights, genes, coef_names = design_names)),
                  "weights_ebayes")
        check_fit(ebayes(lm_fit(y, design; weights = samples.array_weights, genes, coef_names = design_names)),
                  "arrayweights_ebayes")
        design_int_df = read_limma("design_int")
        fit_int = lm_fit(y, Matrix{Float64}(design_int_df); genes, coef_names = names(design_int_df))
        cm_int = make_contrasts(["CvsB" => "groupC - groupB", "B" => "groupB"], names(design_int_df))
        check_fit(ebayes(contrasts_fit(fit_int, cm_int)), "intercept_ebayes")
        design_rd_df = read_limma("design_rd")
        fit_rd = lm_fit(y, Matrix{Float64}(design_rd_df); genes, coef_names = names(design_rd_df))
        check_fit(ebayes(fit_rd), "rankdef_ebayes")
        check_fit(ebayes(contrasts_fit(fit_rd, vcat(cm.matrix, zeros(1, 3)); names = cm.names)),
                  "rankdef_contrasts_ebayes")
    end

    @testset "voom, vooma, removeBatchEffect" begin
        counts, count_genes, _ = read_limma_matrix("counts")
        design2_df = read_limma("design2")
        v = voom(counts, Matrix{Float64}(design2_df); genes = count_genes, coef_names = names(design2_df))
        check_fit(v, "voom")
        check_fit(ebayes(lm_fit(v)), "voom_ebayes")
        va = vooma(y, design; genes, coef_names = design_names)
        check_fit(va, "vooma")
        check_fit(ebayes(lm_fit(va)), "vooma_ebayes")
        rb = remove_batch_effect(y; batch = samples.batch, covariates = samples.covariate, design)
        @test agrees(rb, read_limma_matrix("remove_batch_effect")[1])
    end

    @testset "blocks and sample weights" begin
        correlations = read_limma("block_correlations")
        consensus = read_limma("block_consensus")
        for (column, data, weights) in (("missing", ym, nothing), ("weighted", y, obs_weights))
            dc = duplicate_correlation(data, design; block = samples.batch, weights)
            # the correlation of a row is estimated by an iteration that stops at a tolerance of 1e-6
            @test agrees(as_matrix(dc.atanh_correlations), as_matrix(nan(correlations[!, column])); rtol = 1e-6)
            @test dc.consensus_correlation ≈ consensus[1, column] rtol = 1e-7
        end
        block = (block = samples.batch, correlation = 0.3)
        check_fit(lm_fit(y, design; block...), "block_lmfit")
        check_fit(lm_fit(y, design; weights = samples.array_weights, block...), "block_lmfit_arrayweights")
        check_fit(lm_fit(ym, design; weights = obs_weights, block...), "block_lmfit_missing")
        reliability = read_limma("array_weights")
        for (column, w) in (("gene_by_gene", array_weights(y, design)), ("missing", array_weights(ym, design)),
                            ("weighted", array_weights(y, design; weights = obs_weights)),
                            ("groups", array_weights(ym, design; var_group = repeat(["A", "B", "C"]; inner = 3))))
            @test agrees(as_matrix(w), as_matrix(reliability[!, column]); label = "array_weights $column")
        end
        @test_throws ArgumentError lm_fit(y, design; block = samples.batch)
    end

    @testset "smoothers, splines, p_adjust" begin
        s = read_limma("smoothers")
        x, yy, w = s.x, s.y, s.w
        o = sortperm(x)
        in_input_order(v) = (out = similar(v); out[o] = v; out)
        @test agrees(as_matrix(in_input_order(lowess(x, yy; f = 0.3).y)), as_matrix(s.lowess_f03))
        @test agrees(as_matrix(in_input_order(lowess(x, yy).y)), as_matrix(s.lowess_default))
        @test agrees(as_matrix(weighted_lowess(x, yy; weights = w, span = 0.3).fitted), as_matrix(s.weighted_lowess))
        @test agrees(as_matrix(loess_fit(yy, x; span = 0.4).fitted), as_matrix(s.loessfit_unweighted))
        @test agrees(as_matrix(loess_fit(yy, x; weights = w, span = 0.4, iterations = 1, min_weight = 1e-8,
                                         max_weight = 1e2).fitted), as_matrix(s.loessfit_weighted))
        spline = natural_spline(x, 4)
        nsfit = ls_fit(spline(x), Float64.(yy))
        @test agrees(as_matrix(nsfit.fitted), as_matrix(s.ns_fitted))
        pred = read_limma("ns_predict")
        @test agrees(as_matrix(spline(pred.newx) * nsfit.coefficients), as_matrix(pred.ns_predicted))
        pa = read_limma("p_adjust")
        for method in ["BH", "BY", "holm", "hochberg", "bonferroni"]
            @test agrees(as_matrix(p_adjust(nan(pa.p); method)), as_matrix(nan(pa[!, method])); label = method)
        end
    end
end
