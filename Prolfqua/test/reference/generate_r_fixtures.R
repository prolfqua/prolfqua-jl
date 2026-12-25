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
run_methods("one_replicate", LFQData$new(one_replicate, edge$config), "~ group_", groups, default_runs[c("limma", "limpa")])
cases$one_replicate <- list(config = config_json(edge$config), modelstr = "~ group_", contrasts = as.list(groups),
                            input = "one_replicate_input")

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
  no_residual_df_limma_voom = function() fit(one_replicate, method = "limma_voom"),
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
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
