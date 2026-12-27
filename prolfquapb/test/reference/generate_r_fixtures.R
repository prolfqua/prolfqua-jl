# Run from prolfquapb/ with the installed R packages.
suppressPackageStartupMessages(library(prolfquapb))
suppressPackageStartupMessages(library(apbCatalogR))
suppressPackageStartupMessages(library(prolfqua))

source("test/reference/describe_lfq.R")
out <- "test/reference/fixtures"
dir.create(out, showWarnings = FALSE)
root <- tempfile()
utils::untar(system.file("extdata", "test-bundle", "results.tar.gz", package = "apbCatalogR"), exdir = root)

ions <- c(protein_Id = "protein_assignment", peptide_Id = "peptide", precursor_Id = "peptidoform_ion")
reference <- function(dataset, level = "peptidoform_ion", hierarchy = ions, response = "intensity",
                      factors = character(), ident_q_value = NULL, nr_children = NULL, columns = character()) {
  path <- file.path(root, paste0(dataset, ".parquet"))
  lfq <- LFQData_from_apb(path, level, hierarchy, response, factors, ident_q_value, nr_children, columns)
  c(describe_lfq(lfq), list(data = lfq$data_long()))
}

cases <- list(
  annotated = reference(
    "edge-prolfquapp", factors = c(group. = "group", subject = "subject"), ident_q_value = "q_value"
  ),
  primary = reference("edge-prolfquapp", response = "X", factors = c(group. = "group")),
  literal = reference(
    "edge-fasta", response = "v:Precursor_Quantity", factors = c(run = "v:Run"), ident_q_value = "v:Q_Value",
    columns = c(species = "fasta_matching_organisms")
  ),
  sdrf = reference(
    "edge-sdrf", factors = c(treatment = "v:factor_value_treatment", dose = "v:factor_value_dose"),
    columns = c(decoy = "decoy", contaminant = "contaminant")
  ),
  proteins = reference(
    "maxquant_wide-protein", "protein", hierarchy = c(protein_Id = "protein_assignment"), nr_children = "peptide_count"
  ),
  inferred = reference(
    "edge-inference", hierarchy = c(protein_Id = "inferred_protein_assignment", ions[-1]),
    columns = c(status = "inference_status")
  ),
  normalized = reference(
    "edge-two-levels", "protein", hierarchy = c(protein_Id = "protein_assignment"), response = "intensity_norm_settings"
  )
)
jsonlite::write_json(
  cases, file.path(out, "cases.json"), auto_unbox = TRUE, dataframe = "columns", pretty = TRUE, digits = NA,
  null = "null", na = "null"
)
writeLines(trimws(capture.output(sessionInfo()), which = "right"), file.path(out, "sessionInfo.txt"))
