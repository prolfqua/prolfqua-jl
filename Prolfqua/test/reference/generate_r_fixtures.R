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
  list(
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
writeLines(toJSON(cases, auto_unbox = TRUE, pretty = TRUE), file.path(out, "cases.json"))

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
