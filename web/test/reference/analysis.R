# Generate numerical references and an interoperable R archive outside both workspace trees.
args <- commandArgs(TRUE)
web <- normalizePath(args[1])
out <- normalizePath(args[2])
library(prolfquapb)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
for (id in c("QExactive_MaxQuant", "IonStar_MaxQuant")) {
  source <- file.path(web, "examples", id)
  dst <- file.path(out, id)
  stopifnot(dir.create(dst), file.copy(file.path(source, "result.parquet"), dst, recursive = TRUE))
  path <- file.path(dst, "result.parquet")
  a <- jsonlite::read_json(file.path(source, "annotation.json"), simplifyVector = TRUE)
  g <- unique(a$group)
  control <- a$group[match("C", a$CONTROL)]
  tests <- setdiff(g, control)
  a$CONTROL <- NULL
  a$ContrastName <- a$Contrast <- NA_character_
  a$ContrastName[seq_along(tests)] <- paste0(tests, "_vs_", control)
  a$Contrast[seq_along(tests)] <- paste0("G_", tests, " - G_", control)
  result <- run_dea(path, "first", a, method = list(name = "lm_impute"))
  write.csv(result, file.path(dst, "reference.csv"), row.names = FALSE, na = "")
  print(c(id, nrow(result), names(result)))
  if (id == "QExactive_MaxQuant") {
    export_dea(path, "first", file.path(dst, "reference.h5ad"))
    zip::zip(file.path(dst, "reference.zip"), "result.parquet", root = dst, mode = "mirror")
    apb <- apbCatalogR::read_parsed_levels(file.path(source, "result.parquet"))
    design <- read_apb_annotation(a, rownames(apb$levels[[1]]$obs))
    input <- prolfquapb:::.dea_input(apb, "peptide", design$samples)
    norm <- prolfqua::transform_lfqdata(input$lfq, "vsn")
    data <- norm$data_long()
    ids <- head(unique(data$protein_Id), 150L)
    writeLines(ids, file.path(dst, "proteins.txt"))
    small <- norm$with_data(data[data$protein_Id %in% ids, ])
    methods <- c("binomial_nested", "binomial_firth_nested", "hurdle_nested", "firth", "rlm", "deqms",
                 "deqms_voom", "ropeca_nested", "ropecaV2_nested", "rfit", "rfit_impute", "lmer_nested")
    for (key in methods) {
      model <- prolfquapb:::.dea_model(small, "protein", "peptide", endsWith(key, "_nested"), key, design$samples)
      fit <- prolfqua::build_contrast_analysis(model$lfq, model$formula, design$contrasts, key)
      write.csv(fit$get_contrasts(), file.path(dst, paste0(key, ".csv")), row.names = FALSE, na = "")
    }
  }
}
