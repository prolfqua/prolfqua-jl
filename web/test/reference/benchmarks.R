# Recompute the plotted data with the R web app, in a temporary directory.
args <- commandArgs(trailingOnly = TRUE)
web <- args[[1]]
output <- args[[2]]
source(file.path(web, "inspect.R"))
examples <- file.path(web, "examples")
for (entry in jsonlite::read_json(file.path(examples, "index.json"))) {
  folder <- file.path(examples, entry$id)
  rows <- jsonlite::read_json(file.path(folder, "annotation.json"), simplifyVector = TRUE)
  qc <- jsonlite::read_json(file.path(folder, "sample-qc.json"), simplifyVector = TRUE)
  result <- apbCatalogR::read_parsed_levels(file.path(folder, "result.parquet"))
  x <- result$levels[[qc$level]]$X
  stopifnot(identical(rownames(x), rows$file))
  x[x <= 0] <- NA_real_
  stopifnot(
    ncol(x) == qc$features,
    sum(colSums(!is.na(x)) == 0L) == qc$unmeasured,
    all(round(rowMeans(is.na(x)) * 100, 2) == qc$missing)
  )
  # The older FragPipe ion files predate the installed abundance_alpha field rules.
  # For those two, use the primary matrix checked against the staged QC above.
  if (!entry$id %in% c("QExactive_FragPipe", "QExactive_FragPipe_MBR")) {
    stopifnot(identical(x, overview_intensities(result, rows$file, overview_level(result))))
  }
  groups <- match(rows$group, unique(rows$group))
  save_json(missing_by_group(x, groups), file.path(output, paste0(entry$id, ".json")))
}

source(file.path(web, "server", "normalization.R"))
source(file.path(web, "server", "validation.R"))
library(prolfquanormalization)
for (id in c("CPTAC_MaxQuant", "QExactive_MaxQuant")) {
  folder <- file.path(examples, id)
  rows <- jsonlite::read_json(file.path(folder, "annotation.json"), simplifyVector = TRUE)
  calibration <- id == "QExactive_MaxQuant"
  if (calibration) {
    rows <- rows[nrow(rows):2, ]
  }
  methods <- if (calibration) "robscale" else normalizations
  for (method in methods) {
    request <- list(samples = rows, values = "peptide", normalization = method, calibration = calibration)
    preview <- normalization_preview(folder, request)
    save_json(preview, file.path(output, paste0(id, "-", method, ".json")))
  }
}
