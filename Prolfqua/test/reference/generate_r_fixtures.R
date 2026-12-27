# Reference outputs of R prolfqua for the Julia parity tests.
# Run from prolfqua-jl/Prolfqua: Rscript test/reference/generate_r_fixtures.R
suppressMessages({
  library(prolfqua)
  library(jsonlite)
})

out <- "test/reference/fixtures"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write_fixture <- function(x, name) {
  utils::write.csv(as.data.frame(x), file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
}

config_json <- function(config) {
  json <- list(
    file_name = config$file_name,
    sample_name = config$sample_name,
    factors = names(config$factors),
    factor_depth = config$factor_depth,
    hierarchy = names(config$hierarchy),
    hierarchy_depth = config$hierarchy_depth,
    work_intensity = config$work_intensity,
    nr_children = config$nr_children,
    is_response_transformed = config$is_response_transformed
  )
  if (length(config$opt_se) > 0) {
    json$opt_se <- config$opt_se
  }
  json
}

# Contrasts of the other methods on the input of a case: <case>_<run>_contrasts, listed in methods.json
default_runs <- list(limma = "limma", limma_voom = "limma_voom", limpa = "limpa")
option_runs <- list(
  limma_options = list(name = "limma", weights = NULL, trend = TRUE, robust = TRUE),
  limma_trend = list(name = "limma", trend = TRUE),
  limma_voom_options = list(name = "limma_voom", weights = NULL, span = 0.8, trend = TRUE),
  limma_voom_robust = list(name = "limma_voom", robust = TRUE),
  limpa_options = list(name = "limpa", span = 0.6, trend = TRUE, robust = TRUE)
)
lod_weights <- c("rescue", "rescue_empty", "detection", "detection_p0_sample", "tobit", "posterior")
impute_runs <- c(
  stats::setNames(lapply(lod_weights, function(m) list(name = "lm_impute", lod_weight = m)), lod_weights),
  list(limma_impute = "limma_impute", limma_voom_impute = "limma_voom_impute")
)
impute_option_runs <- list(
  rescue_vcov = list(name = "lm_impute", borrow_method = "vcov"),
  rescue_borrowed = list(name = "lm_impute", df_method = "borrowed", weights = NULL, lod = 14),
  detection_options = list(name = "lm_impute", lod_weight = "detection", borrow_method = "vcov", df_method = "borrowed"),
  posterior_options = list(name = "lm_impute", lod_weight = "posterior", weights = NULL),
  limma_impute_options = list(name = "limma_impute", lod = 14, df_method = "borrowed", weights = NULL, trend = TRUE),
  limma_voom_impute_options = list(name = "limma_voom_impute", span = 0.8, robust = TRUE)
)
method_runs <- list()
run_methods <- function(case, lfq, modelstr, contrasts, runs = default_runs) {
  for (run in names(runs)) {
    fa <- suppressMessages(suppressWarnings(build_contrast_analysis(lfq, modelstr, contrasts, method = runs[[run]])))
    write_fixture(fa$get_contrasts(), paste0(case, "_", run, "_contrasts"))
    method_runs[[length(method_runs) + 1]] <<- list(case = case, run = run, method = as.list(
      if (is.character(runs[[run]])) list(name = runs[[run]]) else runs[[run]]
    ))
  }
}

run_case <- function(name, sim, modelstr, contrasts, aggregate = FALSE) {
  write_fixture(sim$data, paste0(name, "_input"))
  lfq <- LFQData$new(sim$data, sim$config)
  tr <- transform_lfqdata(lfq, "robscale")
  write_fixture(tr$data_long(), paste0(name, "_robscale"))
  model_input <- tr
  if (aggregate) {
    model_input <- tr$get_aggregator("medpolish")$aggregate()
    write_fixture(model_input$data_long(), paste0(name, "_medpolish"))
  }
  fa <- build_contrast_analysis(model_input, modelstr, contrasts, method = "lm")
  write_fixture(fa$get_contrasts(), paste0(name, "_lm_contrasts"))
  fu <- build_contrast_analysis(model_input, modelstr, contrasts, method = list(name = "lm", weights = NULL))
  write_fixture(fu$get_contrasts(), paste0(name, "_lm_unweighted_contrasts"))
  run_methods(
    name,
    model_input,
    modelstr,
    contrasts,
    c(default_runs, if (name == "protein") option_runs, if (name == "peptide") impute_runs["posterior"] else impute_runs)
  )
  list(config = config_json(sim$config), modelstr = modelstr, contrasts = as.list(contrasts))
}

cases <- list()
cases$protein <- run_case(
  "protein",
  sim_lfq_data(level = "protein", n_proteins = 100, weight_missing = 0.3, seed = 11),
  "~ group_",
  c(A_vs_Ctrl = "group_A - group_Ctrl", B_vs_Ctrl = "group_B - group_Ctrl", AB_vs_Ctrl = "(group_A + group_B) / 2 - group_Ctrl")
)
cases$peptide <- run_case(
  "peptide",
  sim_lfq_data(level = "peptide", n_proteins = 60, weight_missing = 0.3, seed = 12),
  "~ group_",
  c(A_vs_Ctrl = "group_A - group_Ctrl", B_vs_A = "group_B - group_A"),
  aggregate = TRUE
)
two <- sim_lfq_data(level = "protein", design = "two_factor", n_proteins = 80, weight_missing = 0.3, seed = 13)
f <- names(two$config$factors)
two_levels <- lapply(two$data[f], function(x) sort(unique(as.character(x))))
cell <- function(a, b) sprintf("`%s%s:%s%s`", f[1], a, f[2], b)
cases$two_factor <- run_case(
  "two_factor",
  two,
  paste("~", f[1], "*", f[2]),
  stats::setNames(
    c(
      sprintf("%s%s - %s%s", f[1], two_levels[[1]][2], f[1], two_levels[[1]][1]),
      sprintf("%s - %s", cell(two_levels[[1]][2], two_levels[[2]][1]), cell(two_levels[[1]][1], two_levels[[2]][1])),
      sprintf(
        "(%s - %s) - (%s - %s)",
        cell(two_levels[[1]][2], two_levels[[2]][2]), cell(two_levels[[1]][1], two_levels[[2]][2]),
        cell(two_levels[[1]][2], two_levels[[2]][1]), cell(two_levels[[1]][1], two_levels[[2]][1])
      )
    ),
    c("main_1", "at_2", "interaction")
  )
)
# Edge cases R accepts: one lm analysis of `data` as given, no transformation
run_edge <- function(name, data, config, modelstr, contrasts, input = paste0(name, "_input"), runs = list()) {
  write_fixture(data, input)
  lfq <- LFQData$new(data, config)
  run_methods(name, lfq, modelstr, contrasts, runs)
  fa <- suppressWarnings(build_contrast_analysis(lfq, modelstr, contrasts, method = "lm"))
  write_fixture(fa$get_contrasts(), paste0(name, "_lm_contrasts"))
  list(config = config_json(config), modelstr = modelstr, contrasts = as.list(contrasts), input = input)
}
with_factors <- function(config, factors) {
  config <- config$clone(deep = TRUE)
  config$factors <- stats::setNames(as.list(factors), factors)
  config
}

edge <- sim_lfq_data(level = "protein", n_proteins = 40, weight_missing = 0.2, seed = 5)
base <- as.data.frame(edge$data)
base$other <- ifelse(base$group_ == "A", "u", "v")
base$single <- "s"
groups <- c(A_vs_Ctrl = "group_A - group_Ctrl", B_vs_Ctrl = "group_B - group_Ctrl")
no_intercept <- c(no_intercept = "~ 0 + group_", minus_one_first = "~ -1 + group_", minus_one_last = "~ group_ - 1")
for (name in names(no_intercept)) {
  cases[[name]] <- run_edge(name, base, edge$config, no_intercept[[name]], groups, input = "edge_input")
}
dotted <- base
names(dotted)[names(dotted) == "group_"] <- "my.group"
cases$dotted <- run_edge("dotted", dotted, with_factors(edge$config, "my.group"), "~ my.group",
                         c(A_vs_Ctrl = "my.groupA - my.groupCtrl"))

edge_two <- sim_lfq_data(level = "protein", design = "two_factor", n_proteins = 30, weight_missing = 0.2, seed = 7)
main <- c(main = "TreatmentB - TreatmentA")
two_formulas <- c(
  two_additive = "~ Treatment + Background",
  two_colon = "~ Treatment + Background + Treatment:Background",
  two_colon_first = "~ Treatment:Background + Background + Treatment",
  two_no_intercept = "~ 0 + Treatment * Background",
  two_minus_term = "~ Treatment * Background - Treatment:Background",
  two_parentheses = "~ (Treatment + Background) * Treatment"
)
for (name in names(two_formulas)) {
  cases[[name]] <- run_edge(name, edge_two$data, edge_two$config, two_formulas[[name]], main, input = "edge_two_input")
}

observed <- which(!is.na(base$abundance))
replicate_nr <- ave(seq_len(nrow(base)), base$protein_Id, base$group_, FUN = seq_along)
proteins <- unique(base$protein_Id)
of_protein <- function(i) which(base$protein_Id == proteins[i] & !is.na(base$abundance))
weights <- base
weights$nrPeptides[of_protein(2)[1]] <- NA # missing: that cell is left out
weights$nrPeptides[of_protein(3)[1:2]] <- 0
weights$nrPeptides[of_protein(5)[1]] <- -1 # negative: the fit of this protein fails
# limpa needs the number of peptides of every observed value: only limma and limma_voom take a missing one
cases$weights <- run_edge("weights", weights, edge$config, "~ group_", groups, runs = c(default_runs[c("limma", "limma_voom")], impute_runs))
features <- base
features$abundance[of_protein(3)] <- 7 # zero residual variance
features$abundance[features$protein_Id %in% proteins[4:7] & features$group_ == "B"] <- NA
cases$features <- run_edge("features", features, edge$config, "~ group_", groups,
                           runs = c(default_runs, impute_runs, impute_option_runs))
for (method in c("lm", "limma")) {
  fa <- suppressWarnings(build_contrast_analysis(LFQData$new(features, edge$config), "~ group_", groups, method = method))
  write_fixture(fa$get_missing(), paste0("features_", method, "_missing"))
}
# zero residual variance and an empty group in one protein; a protein without any observation
both <- features
both$abundance[both$protein_Id == proteins[4] & !is.na(both$abundance)] <- 9
both$abundance[both$protein_Id == proteins[9]] <- NA
cases$zero_and_absent <- run_edge("zero_and_absent", both, edge$config, "~ group_", groups,
                                  runs = c(default_runs, impute_runs, impute_option_runs["limma_impute_options"]))
# proteins missing a group keep three values, one residual df: they lend nothing, so all donors have the same
# coefficients, which the borrowed covariance needs
same_coefficients <- base
kept <- c(A = 2, B = 0, Ctrl = 1)[as.character(base$group_)]
same_coefficients$abundance[base$protein_Id %in% proteins[4:7] & replicate_nr > kept] <- NA
cases$same_coefficients <- run_edge(
  "same_coefficients", same_coefficients, edge$config, "~ group_", groups,
  runs = c(impute_runs["rescue"], impute_option_runs[c("rescue_vcov", "detection_options")])
)
# the same data without rows for the missing values: the limit of detection counts the rows of a group
cases$rows_absent <- run_edge("rows_absent", features[!is.na(features$abundance), ], edge$config, "~ group_", groups,
                              runs = impute_runs[c("rescue", "detection", "limma_impute")])
# nothing missing: no value to enter, and a detection curve could not be fitted
complete <- base[!base$protein_Id %in% base$protein_Id[is.na(base$abundance)], ]
cases$complete <- run_edge("complete", complete, edge$config, "~ group_", groups,
                           runs = impute_runs[c("rescue", "detection", "posterior", "limma_impute")])
# one replicate per group: limma has estimates without tests, limpa tests with the imputed values
one_replicate <- base
one_replicate$abundance[replicate_nr > 1] <- NA
write_fixture(one_replicate, "one_replicate_input")
run_methods("one_replicate", LFQData$new(one_replicate, edge$config), "~ group_", groups, default_runs)
cases$one_replicate <- list(config = config_json(edge$config), modelstr = "~ group_", contrasts = as.list(groups),
                            input = "one_replicate_input")
# proteins without two groups, and one never observed: a contrast of two empty groups has no observed value
two_empty <- base
two_empty$abundance[two_empty$protein_Id %in% proteins[4:6] & two_empty$group_ != "Ctrl"] <- NA
two_empty$abundance[two_empty$protein_Id == proteins[9]] <- NA
cases$two_empty <- run_edge("two_empty", two_empty, edge$config, "~ group_", c(A_vs_B = "group_A - group_B", groups),
                            runs = c(default_runs[c("limma", "limma_voom")], impute_runs))
# constant proteins at levels where rounding leaves a residual standard deviation of 0 or of about 1e-15
constant <- base
for (i in 1:12) {
  constant$abundance[of_protein(i)] <- c(19.1, 20, 21.3, 23.7, 14.9, 17.3, 18.77, 22.2, 24.01, 15.55, 16.6, 25.123)[i]
}
cases$constant <- run_edge("constant", constant, edge$config, "~ group_", groups,
                           runs = c(default_runs[c("limma", "limma_voom")], impute_runs))
# no protein has residual variance: estimates without tests
noiseless <- base
noiseless$abundance <- 15 + match(base$protein_Id, proteins) / 7 + 0.3 * (base$group_ == "A")
write_fixture(noiseless, "noiseless_input")
cases$noiseless <- list(config = config_json(edge$config), modelstr = "~ group_", contrasts = as.list(groups),
                        input = "noiseless_input")
run_methods("noiseless", LFQData$new(noiseless, edge$config), "~ group_", groups, default_runs[c("limma", "limma_voom")])
# every protein with more than one residual degree of freedom lacks group B: these lend no covariance for it
no_donor <- base
one_df <- base$protein_Id %in% proteins[36:40] & base$group_ == "Ctrl"
donor <- base$protein_Id %in% proteins[1:30]
no_donor$abundance[(donor & base$group_ == "B") | (!donor & replicate_nr > ifelse(one_df, 2, 1))] <- NA
write_fixture(no_donor, "no_donor_input")
cases$no_donor <- list(config = config_json(edge$config), modelstr = "~ group_", contrasts = as.list(groups),
                       input = "no_donor_input")
run_methods("no_donor", LFQData$new(no_donor, edge$config), "~ group_", groups,
            c(impute_runs["rescue"], impute_option_runs["rescue_vcov"]))
# two columns identify a feature: four sites share a protein
sites <- features
sites$site <- paste0("s", (match(features$protein_Id, proteins) - 1) %% 4)
sites$protein_Id <- sprintf("P%02d", (match(features$protein_Id, proteins) - 1) %/% 4)
site_config <- edge$config$clone(deep = TRUE)
site_config$hierarchy <- list(protein_Id = "protein_Id", site = "site")
site_config$hierarchy_depth <- 2
cases$sites <- run_edge("sites", sites, site_config, "~ group_", groups, runs = c(default_runs, impute_runs))
# weights from a column the configuration does not name
own_weight <- base
own_weight$my_weight <- with(own_weight, 1 + (match(protein_Id, proteins) * match(sampleName, unique(sampleName))) %% 7)
cases$own_weight <- run_edge(
  "own_weight", own_weight, edge$config, "~ group_", groups,
  runs = lapply(
    c(lm_weight = "lm", limma = "limma", limma_voom = "limma_voom", limma_impute = "limma_impute",
      limma_voom_impute = "limma_voom_impute", rescue = "lm_impute"),
    function(name) list(name = name, weights = "my_weight")
  )
)
# a contrast of contrasts; one sample without missing values and one without observations
chained <- c(groups, difference = "A_vs_Ctrl - B_vs_Ctrl")
samples <- unique(base$sampleName)
uneven <- base
uneven$abundance[base$sampleName == samples[1] & is.na(base$abundance)] <- 18.5
uneven$abundance[base$sampleName == samples[2]] <- NA
cases$uneven <- run_edge("uneven", uneven, edge$config, "~ group_", chained, runs = c(default_runs[c("limma", "limma_voom")], impute_runs))
# paired design
paired <- base[base$group_ != "B", ]
paired$subject <- paste0("S", replicate_nr[base$group_ != "B"])
cases$paired <- run_edge("paired", paired, with_factors(edge$config, c("group_", "subject")), "~ group_ + subject",
                         groups["A_vs_Ctrl"], runs = c(default_runs, impute_runs))
# two factors, many proteins without a cell of the design
sparse <- sim_lfq_data(level = "protein", design = "two_factor", n_proteins = 50, weight_missing = 0.6, seed = 9)
cases$two_sparse <- run_edge(
  "two_sparse", as.data.frame(sparse$data), sparse$config, "~ Treatment * Background",
  c(main, interaction = paste("(`TreatmentB:BackgroundZ` - `TreatmentA:BackgroundZ`) -",
                              "(`TreatmentB:BackgroundX` - `TreatmentA:BackgroundX`)")),
  runs = c(default_runs, impute_runs)
)

# Raw intensities with zeros through log2; aggregation with a sample without observations, then robscale
raw <- base
raw$abundance <- round(2^raw$abundance, 2)
raw$abundance[observed[c(3, 50, 120)]] <- 0
raw_config <- edge$config$clone(deep = TRUE)
raw_config$is_response_transformed <- FALSE
write_fixture(raw, "raw_input")
raw_log2 <- transform_lfqdata(LFQData$new(raw, raw_config), "log2")
write_fixture(raw_log2$data_long(), "raw_log2")
write_fixture(transform_lfqdata(LFQData$new(raw, raw_config), "robscale")$data_long(), "raw_robscale")

# VSN requires at least 42 rows. Keep a mix of complete and incomplete features.
norm <- sim_lfq_data(level = "protein", n_proteins = 65, weight_missing = 0.06, seed = 34)
values <- as.data.frame(norm$data)
values$abundance <- round(2^values$abundance, 2)
values$abundance[3] <- 0
norm$config$is_response_transformed <- FALSE
input <- LFQData$new(values, norm$config)
write_fixture(values, "normalization_input")
for (method in c("vsn", "robscale_lowcv")) {
  output <- transform_lfqdata(input, method)
  write_fixture(output$data_long()[c("protein_Id", "sampleName", output$response())], paste0("raw_", method))
}

peptides <- sim_lfq_data(level = "peptide", n_proteins = 20, weight_missing = 0.2, seed = 6)
empty <- as.data.frame(peptides$data)
empty$abundance[empty$sampleName == empty$sampleName[1]] <- NA
write_fixture(empty, "empty_sample_input")
aggregated <- LFQData$new(empty, peptides$config)$get_aggregator("medpolish")$aggregate()
write_fixture(aggregated$data_long(), "empty_sample_medpolish")
write_fixture(transform_lfqdata(aggregated, "robscale")$data_long(), "empty_sample_robscale")

# limpa's protein values from peptides, the peptides with missing values filled in, and the contrasts of both ways to fit
# them: `limpa` on the protein values and `limpa_nested` on the peptides
peptide_input <- transform_lfqdata(
  LFQData$new(utils::read.csv(file.path(out, "peptide_input.csv")), sim_lfq_data(level = "peptide", seed = 12)$config),
  "robscale"
)
peptide_contrasts <- unlist(cases$peptide$contrasts)
limpa_proteins <- peptide_input$get_aggregator("limpa")$aggregate()
write_fixture(limpa_proteins$data_long(), "limpa_proteins")
write_fixture(peptide_input$get_aggregator("limpa", impute_only = TRUE)$aggregate()$data_long(), "limpa_peptides")
cases$limpa_proteins <- list(config = config_json(limpa_proteins$get_config()), modelstr = "~ group_",
                             contrasts = as.list(peptide_contrasts), input = "limpa_proteins")
run_methods("limpa_proteins", limpa_proteins, "~ group_", peptide_contrasts, 
            c(list(limpa = "limpa", limma = "limma"), impute_runs[c("rescue", "posterior", "limma_impute", "limma_voom_impute")]))
run_methods("peptide", peptide_input, "~ group_", peptide_contrasts, list(limpa_nested = "limpa_nested"))
nested_methods <- c("binomial_nested", "binomial_firth_nested", "hurdle_nested", "ropeca_nested",
                    "ropecaV2_nested", "lmer_nested")
protein_methods <- c("rlm", "deqms", "deqms_voom", "firth", "rfit", "rfit_impute")
run_methods("peptide", peptide_input, "~ group_", peptide_contrasts, as.list(setNames(nested_methods, nested_methods)))

# Keep the original prolfqua results above. For a perfect fit the wrapper rescales a zero
# standard error by a zero dispersion. Evaluate the unit variance floor directly in R.
bounded_detection <- function(strategy) {
  name <- strategy$model_name
  tab <- read.csv(file.path(out, paste0("peptide_", name, "_contrasts.csv")))
  counts <- prolfqua:::.summarize_detection_counts(prolfqua:::.prepare_detection_lfqdata(peptide_input))
  for (id in unique(tab$protein_Id[is.na(tab$std.error)])) {
    rows <- tab$protein_Id == id
    dat <- counts[counts$protein_Id == id, ]
    stopifnot(all(dat$undetected == 0), all(tab$std.error.unmoderated[rows] == 0), all(tab$sigma[rows] == 1))
    fit <- strategy$model_fun(dat)
    # The fixture has A as reference. Its contrasts are A - Ctrl and B - A.
    se <- sqrt(diag(vcov(fit, dispersion = 1)))
    errors <- c(A_vs_Ctrl = unname(se["group_Ctrl"]), B_vs_A = unname(se["group_B"]))
    tab$std.error[rows] <- errors[tab$contrast[rows]]
    tab$statistic[rows] <- tab$estimate[rows] / tab$std.error[rows]
    tab$p.value[rows] <- 2 * pnorm(-abs(tab$statistic[rows]))
    tab$conf.low[rows] <- tab$estimate[rows] - qnorm(0.975) * tab$std.error[rows]
    tab$conf.high[rows] <- tab$estimate[rows] + qnorm(0.975) * tab$std.error[rows]
  }
  tab$FDR <- ave(tab$p.value, tab$contrast, FUN = function(p) p.adjust(p, "BH"))
  tab[c("model_name", "protein_Id", "contrast", "std.error", "statistic", "conf.low", "conf.high", "p.value", "FDR")]
}
write_fixture(rbind(
  bounded_detection(prolfqua:::strategy_binomial("~ group_")),
  bounded_detection(prolfqua:::strategy_binomial_firth("~ group_"))
), "peptide_detection_bounded")

run_methods("peptide", peptide_input$get_aggregator("medpolish")$aggregate(), "~ group_", peptide_contrasts,
            as.list(setNames(protein_methods, protein_methods)))
# one peptide per protein
first_peptide <- !duplicated(peptide_input$data_long()[c("protein_Id", "sampleName")])
one_peptide <- peptide_input$with_data(peptide_input$data_long()[first_peptide, ])
write_fixture(one_peptide$data_long(), "one_peptide_input")
write_fixture(suppressMessages(one_peptide$get_aggregator("limpa")$aggregate())$data_long(), "one_peptide_limpa")
# median polish of the peptides limpa completed
completed <- peptide_input$get_aggregator("limpa", impute_only = TRUE)$aggregate()$get_aggregator("medpolish")$aggregate()
write_fixture(completed$data_long(), "completed_medpolish")
completed_limpa <- build_contrast_analysis(completed, "~ group_", peptide_contrasts, method = "limpa")
write_fixture(completed_limpa$get_contrasts(), "completed_medpolish_limpa_contrasts")

writeLines(toJSON(cases, auto_unbox = TRUE, pretty = TRUE), file.path(out, "cases.json"))
writeLines(toJSON(method_runs, auto_unbox = TRUE, pretty = TRUE, null = "null"), file.path(out, "methods.json"))

# Input R rejects: the Julia port must stop on every row of rejected.csv
fit <- function(data = base, modelstr = "~ group_", contrasts = groups, config = edge$config, method = "lm") {
  build_contrast_analysis(LFQData$new(data, config), modelstr, contrasts, method = method)$get_contrasts()
}
# a contrast of the factor the model leaves out
other_factor <- function(method) {
  fit(edge_two$data, "~ Treatment", c(main, b = "BackgroundX - BackgroundZ"), edge_two$config, method)
}
changed <- function(column, rows, value, data = base) {
  data[[column]][rows] <- value
  data
}
formulas <- c(
  "~ group_ + sqrt(2)", "~ nope", "group_", "abundance ~ group_", "~ group_); print(\"run\"); (1", "~ group_ +",
  "~ group_ + other", "~ single", "~ other / group_"
)
expressions <- c("group_a - group_Ctrl", "foo - group_Ctrl", "group_A - group_A", "group_A -")
two_files <- base
two_files$sampleName[two_files$sampleName == unique(base$sampleName)[2]] <- base$sampleName[1]
data_cases <- list(
  duplicate_row = function() fit(rbind(base, base[observed[1], ])),
  missing_key = function() fit(changed("protein_Id", observed[1], NA)),
  missing_factor = function() fit(changed("group_", observed[1], NA)),
  infinite_response = function() fit(changed("abundance", observed[1], Inf)),
  nan_response = function() fit(changed("abundance", observed[1], NaN)),
  not_transformed = function() fit(config = raw_config),
  negative_intensity = function() {
    negative <- LFQData$new(changed("abundance", observed[1], -1, raw), raw_config)
    lfq <- suppressWarnings(transform_lfqdata(negative, "log2"))
    build_contrast_analysis(lfq, "~ group_", groups, method = "lm")
  },
  not_aggregated = function() fit(as.data.frame(peptides$data), config = peptides$config),
  group_without_data = function() fit(changed("abundance", base$group_ == "B", NA)),
  no_residual_df = function() fit(one_replicate),
  zero_rows = function() fit(base[0, ]),
  two_files_one_sample = function() fit(two_files),
  two_files_one_sample_limma = function() fit(two_files, method = "limma"),
  other_factor_limma = function() other_factor("limma"),
  other_factor_limma_voom = function() other_factor("limma_voom"),
  other_factor_limpa = function() other_factor("limpa"),
  not_aggregated_limma = function() fit(as.data.frame(peptides$data), config = peptides$config, method = "limma"),
  aggregated_limpa_nested = function() fit(method = "limpa_nested"),
  missing_count_limpa = function() fit(changed("nrPeptides", observed[1], NA), method = "limpa"),
  no_donors_lm_impute = function() fit(one_replicate, method = "lm_impute"),
  no_donors_limma_impute = function() fit(one_replicate, method = "limma_impute"),
  infinite_lod = function() fit(method = list(name = "lm_impute", lod = Inf)),
  unknown_lod_weight = function() fit(method = list(name = "lm_impute", lod_weight = "none")),
  unknown_borrow_method = function() fit(method = list(name = "lm_impute", borrow_method = "none")),
  unknown_df_method = function() fit(method = list(name = "limma_impute", df_method = "none")),
  not_aggregated_lm_impute = function() fit(as.data.frame(peptides$data), config = peptides$config, method = "lm_impute"),
  duplicate_contrast = function() fit(contrasts = c(x = groups[[1]], x = groups[[2]])),
  average_contrast = function() fit(contrasts = c(x = groups[[1]], avg_x = groups[[2]])),
  average_contrast_limma = function() fit(contrasts = c(x = groups[[1]], avg_x = groups[[2]]), method = "limma"),
  two_files_medpolish = function() {
    files <- as.data.frame(peptides$data)
    files$sampleName[files$sampleName == unique(files$sampleName)[2]] <- files$sampleName[1]
    LFQData$new(files, peptides$config)$get_aggregator("medpolish")$aggregate()
  },
  aggregate_proteins_limpa = function() LFQData$new(base, edge$config)$get_aggregator("limpa")$aggregate()
)
message_of <- function(case, run) {
  tryCatch(
    {
      suppressWarnings(run())
      stop("fixture error: R accepts case `", case, "`", call. = FALSE)
    },
    error = function(e) {
      text <- gsub("\\s+", " ", conditionMessage(e))
      if (startsWith(text, "fixture error")) stop(text, call. = FALSE)
      substr(text, 1, 200)
    }
  )
}
rejected <- rbind(
  data.frame(kind = "formula", case = formulas,
             r_message = vapply(formulas, function(m) message_of(m, function() fit(modelstr = m)), "")),
  data.frame(kind = "contrast", case = expressions,
             r_message = vapply(expressions, function(k) message_of(k, function() fit(contrasts = c(x = k))), "")),
  data.frame(kind = "data", case = names(data_cases),
             r_message = vapply(names(data_cases), function(n) message_of(n, data_cases[[n]]), ""))
)
write_fixture(rejected, "rejected")

# limma squeezeVar: equal df (legacy fitFDist) and unequal df (fitFDistUnequalDF1)
set.seed(7)
var_eq <- rchisq(200, df = 6) / 6 * 0.3
df_eq <- rep(6, 200)
var_uneq <- c(rchisq(150, df = 6) / 6 * 0.3, rchisq(50, df = 3) / 3 * 0.3, NA, NA)
df_uneq <- c(rep(6, 150), rep(3, 50), 4, 0)
sq_eq <- limma::squeezeVar(var_eq, df_eq)
sq_uneq <- limma::squeezeVar(var_uneq, df_uneq)
write_fixture(
  data.frame(case = "equal", var = var_eq, df = df_eq, var_post = sq_eq$var.post, var_prior = sq_eq$var.prior,
             df_prior = sq_eq$df.prior),
  "squeezevar_equal"
)
write_fixture(
  data.frame(case = "unequal", var = var_uneq, df = df_uneq, var_post = sq_uneq$var.post,
             var_prior = sq_uneq$var.prior, df_prior = sq_uneq$df.prior),
  "squeezevar_unequal"
)
writeLines(trimws(capture.output(sessionInfo()), which = "right"), file.path(out, "sessionInfo.txt"))
