# Reference outputs of R limpa for the parity tests of Prolfqua.Limpa.
# Run from prolfqua-jl/Prolfqua: Rscript test/reference/generate_limpa_fixtures.R
suppressMessages({
  library(limma)
  library(limpa)
})
# protein IDs sorted by character code, as in Julia
invisible(Sys.setlocale("LC_COLLATE", "C"))

out <- "test/reference/fixtures/limpa"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write_table <- function(x, name) {
  utils::write.csv(as.data.frame(x), file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
}
with_id <- function(x) data.frame(ID = rownames(x), as.data.frame(x), check.names = FALSE)

# Numeric vectors and matrices of a list as one long table: field, row i, column j, value
dump_fields <- function(x, name) {
  parts <- lapply(names(x), function(f) {
    m <- x[[f]]
    if (is.null(m)) return(NULL)
    m <- as.matrix(m)
    data.frame(field = f, i = as.vector(row(m)), j = as.vector(col(m)), value = as.vector(m) + 0)
  })
  write_table(do.call(rbind, parts), name)
}
fit_fields <- c(
  "coefficients", "stdev.unscaled", "sigma", "df.residual", "Amean", "df.prior", "s2.prior", "s2.post", "t",
  "df.total", "p.value", "F", "F.p.value", "correlation", "span"
)
dump_fit <- function(fit, name) {
  fields <- unclass(fit)[fit_fields]
  names(fields) <- fit_fields
  fields$weights <- fit$EList$weights
  fields$sample.weights <- fit$targets$sample.weight
  fields$trend.x <- fit$voom.xy$x
  fields$trend.y <- fit$voom.xy$y
  dump_fields(fields, name)
}

## Peptide data: 320 peptides of 90 proteins in 3 groups of 4 samples, about 35% missing
set.seed(20261225)
samples <- paste0("S", 1:12)
group <- rep(c("A", "B", "C"), each = 4)
n_per_protein <- c(rep(1, 10), rep(2, 20), rep(3, 20), rep(4, 20), rep(5, 10), rep(8, 10))
protein_i <- rep(seq_along(n_per_protein), n_per_protein)
npep <- length(protein_i)
abundance <- rnorm(length(n_per_protein), 7, 1.5)
effect <- cbind(0, rnorm(length(n_per_protein), 0, 0.5), rnorm(length(n_per_protein), 0, 0.5))
complete <- abundance[protein_i] + rnorm(npep, 0, 1) + effect[protein_i, rep(1:3, each = 4)] +
  rnorm(npep * 12, 0, rep(sqrt(0.1 * 5 / rchisq(npep, 5)), 12))
y <- round(complete, 5)
y[runif(length(y)) > plogis(-4 + 0.7 * complete)] <- NA
# not seen in group B, only in group A, in one sample, two peptides never seen
y[protein_i %in% 31:33, 5:8] <- NA
y[protein_i %in% 34:35, 5:12] <- NA
y[protein_i == 36, -2] <- NA
y[which(protein_i == 85)[1:2], ] <- NA
keep <- rowSums(!is.na(y)) > 0 | protein_i == 85
y <- y[keep, ]
protein_i <- protein_i[keep]
dimnames(y) <- list(sprintf("pep%03d", seq_len(nrow(y))), samples)
protein <- sprintf("P%02d", protein_i)
annotation <- data.frame(
  Protein.Group = protein, Genes = paste0("gene", protein_i), Charge = rep_len(2:4, nrow(y)), row.names = rownames(y)
)
# rows in random order: the protein values must not depend on it
shuffled <- sample(nrow(y))
y <- y[shuffled, ]
annotation <- annotation[shuffled, ]
peptides <- new("EList", list(E = y, genes = annotation))
write_table(data.frame(with_id(y), annotation), "peptides")

## Large data: more than 2000 peptides and more than 10000 values
nlarge <- 2300
mu_large <- rnorm(nlarge, 7, 1.8)
large <- mu_large + matrix(rnorm(nlarge * 5, 0, 0.5), nlarge)
large[runif(length(large)) > plogis(-5 + 0.8 * large)] <- NA
large <- round(large, 3)
rownames(large) <- paste0("r", seq_len(nlarge))
colnames(large) <- paste0("s", 1:5)
write_table(with_id(large), "large")

## Detection curves
dump_curve <- function(fit, name) {
  fit <- unclass(fit)
  dump_fields(fit[setdiff(names(Filter(is.numeric, fit)), "history")], name)
}
dump_curve(dpc(y), "dpc_cn")
dump_curve(dpc(large)["dpc"], "dpc_cn_large")
dump_curve(dpcCN(y, dpc.start = c(-3, 0.5), iterations = 4), "dpc_cn_start")
dump_curve(dpc(y, model = "on"), "dpc_on")
dump_curve(dpcON(y, robust = FALSE), "dpc_on_not_robust")
dump_curve(suppressMessages(dpcLegacy(y)), "dpc_legacy")
dump_curve(suppressMessages(dpcLegacy(large))[c("dpc", "dpc.start")], "dpc_legacy_large")
slopes <- c(0, 0.3, 0.7, 0.8, 1.2)
dump_fields(list(
  slope = slopes,
  small = sapply(slopes, function(s) estimateDPCIntercept(y, dpc.slope = s)),
  large = sapply(slopes, function(s) estimateDPCIntercept(large, dpc.slope = s))
), "dpc_intercept")
means <- c(2, 4, 6, 9)
dump_fields(c(
  list(mean = means, sd = c(0.5, 1, 2, 3)),
  setNames(observedMomentsCN(mean.comp = means, sd.comp = c(0.5, 1, 2, 3)), c("cn_mean", "cn_sd", "cn_prob")),
  setNames(completeMomentsON(mean.obs = means, sd.obs = c(0.5, 1, 2, 3)), c("on_mean", "on_sd", "on_prob"))
), "moments")

## Imputation
dump_fields(list(
  both = imputeByExpTilt(y),
  prior = imputeByExpTilt(y, dpc.slope = 0.5, prior.logfc = 1.5),
  by_rows = do.call(cbind, expTiltByRows(y)), by_columns = do.call(cbind, expTiltByColumns(y))
), "impute")

## Zero-truncated binomial
x <- c(1, 2, 5, 9, 10, 10, 3)
p <- c(0.1, 0.3, 0.5, 0.9, 1, 0.999, 1e-6)
tails <- pztbinomSameSizeLogitPBothTails(c(1, 2, 5, 9, 10), 10, qlogis(c(0.1, 0.3, 0.5, 0.9, 0.999)))
nd <- rowSums(!is.na(y))
seen <- nd > 0
average <- rowMeans(y, na.rm = TRUE)
zt <- fitZTLogit(nd[seen], 12, cbind(1, average[seen]))
zt_capped <- fitZTLogit(nd[seen], 12, cbind(1, average[seen]), capped = TRUE)
dump_fields(list(
  x = x, p = p, density = dztbinom(x, 10, p), log_density = dztbinom(x, 10, p, log = TRUE),
  logit_density = dztbinom(x[-5], 10, qlogis(p[-5]), log = TRUE, logit.p = TRUE),
  lower = pztbinom(x, 10, p), upper = pztbinom(x, 10, p, lower.tail = FALSE),
  left = tails$left.p.value, right = tails$right.p.value, total = tails$total.prob,
  beta = zt$beta, deviance = zt$deviance, fitted = zt$p,
  capped_beta = zt_capped$beta, capped_alpha = zt_capped$alpha, capped_deviance = zt_capped$deviance
), "ztbinom")

## One protein
one <- y[annotation$Protein.Group == "P81", ]
with_empty <- y[annotation$Protein.Group == "P85", ]
w <- matrix(round(runif(length(one), 0.5, 2), 3), nrow(one))
dump_one <- function(fit, name) dump_fields(fit[c("protein.expression", "standard.error", "value")], name)
write_table(one, "one_protein")
write_table(with_empty, "one_protein_with_empty")
write_table(w, "one_protein_weights")
complete_one <- imputeByExpTilt(one)
dump_one(peptides2ProteinBFGS(one, standard.errors = TRUE), "protein_bfgs")
dump_one(peptides2ProteinBFGS(one, weights = w, sigma = 0.3, newton.polish = FALSE, standard.errors = TRUE),
         "protein_bfgs_weights")
dump_one(peptides2ProteinBFGS(with_empty, standard.errors = TRUE), "protein_bfgs_with_empty")
newton <- peptides2ProteinNewton(one, standard.errors = TRUE)
dump_one(newton, "protein_newton")
dump_fields(list(plain = peptides2ProteinWithoutNAs(complete_one),
                 weighted = peptides2ProteinWithoutNAs(complete_one, weights = w, sigma = 0.3, prior.logFC = 1)),
            "protein_without_nas")

## All proteins
dump_quant <- function(q, name) {
  dump_fields(list(E = q$E, standard.error = q$other$standard.error, n.observations = q$other$n.observations,
                   dpc = q$dpc, prior.mean = q$prior.mean, prior.sd = q$prior.sd, prior.logFC = q$prior.logFC), name)
  write_table(data.frame(ID = rownames(q), q$genes), paste0(name, "_genes"))
}
curve <- dpc(y)
quantified <- suppressMessages(dpcQuant(peptides, dpc = curve, verbose = FALSE))
dump_quant(quantified, "quant")
dump_quant(suppressMessages(dpcQuant(peptides, verbose = FALSE)), "quant_default_slope")
dump_quant(suppressMessages(dpcQuantByRow(peptides, dpc = curve, verbose = FALSE)), "quant_by_row")
o <- order(protein[shuffled])
residual <- proteinResVarFromCompletePeptideData(imputeByExpTilt(y)[o, ], annotation$Protein.Group[o])
dump_fields(c(
  setNames(dpcQuantHyperparam(y[o, ], annotation$Protein.Group[o]), c("mean", "sd", "logfc", "sigma")),
  setNames(dpcImputeHyperparam(y), c("row_mean", "row_sd", "row_logfc")),
  setNames(residual, c("s2", "df"))
), "hyperparam")

## Linear models
design <- model.matrix(~ 0 + factor(group))
colnames(design) <- c("A", "B", "C")
block <- rep(1:4, 3)
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
de <- function(...) quiet(dpcDE(quantified, design, plot = FALSE, save.plot = TRUE, ...))
dump_fit(eBayes(de()), "de")
dump_fit(de(sample.weights = TRUE), "de_sample_weights")
dump_fit(de(block = block), "de_block")
dump_fit(de(block = block, var.group = group), "de_block_var_group")
v <- function(...) quiet(voomaLmFitWithImputation(quantified, design, save.plot = TRUE, ...))
imputed <- !quantified$other$n.observations
prior <- matrix(round(runif(length(quantified$E), 0.5, 2), 3), nrow(quantified))
write_table(prior, "prior_weights")
dump_fit(v(), "vooma_plain")
dump_fit(v(imputed = imputed, prior.weights = prior, legacy.span = TRUE), "vooma_prior_weights")

## Two-dimensional scaling
dump_mds <- function(name, ...) {
  m <- plotMDSUsingSEs(quantified, plot = FALSE, ...)
  dump_fields(list(x = m$x, y = m$y, var.explained = m$var.explained, eigen.values = m$eigen.values), name)
}
dump_mds("mds", top = 30)
dump_mds("mds_common", top = 30, gene.selection = "common", dim.plot = c(1, 3))

## Filters
groups <- annotation$Protein.Group
groups[c(3, 17, 40)] <- paste0(groups[c(3, 17, 40)], ";Q1")
filtered <- peptides
filtered$genes$Protein.Group <- groups
filtered$genes$Proteotypic <- rep_len(c(1, 1, 0, 1, 1, 1, 0), nrow(y))
kept <- filterSingletonPeptides(filterNonProteotypicPeptides(filterCompoundProteins(filtered)), min.n.peptides = 3)
write_table(data.frame(ID = rownames(kept), kept$genes), "filtered_genes")
write_table(data.frame(ID = rownames(quantified), detected = filterByDetection(quantified, 5, 2) + 0), "detected")
# the EList method of limpa 1.4.2 stops when there is a row to remove
write_table(data.frame(ID = rownames(removeNARows(y, nobs.min = 6))), "nobs6")

## Reports: small files in the formats of the search programs, and what limpa makes of them
dump_read <- function(el, name) {
  write_table(with_id(el$E), paste0(name, "_E"))
  if (!is.null(el$genes)) write_table(data.frame(ID = rownames(el), el$genes, check.names = FALSE), paste0(name, "_genes"))
}
tsv <- function(x, file) data.table::fwrite(x, file.path(out, file), sep = "\t", quote = FALSE, na = "")
precursors <- expand.grid(Run = paste0("run_", 1:4), Precursor.Id = sprintf("PEPTIDE%02d%d", 1:15, rep_len(2:3, 15)),
                          stringsAsFactors = FALSE)
n <- nrow(precursors)
precursors <- data.frame(
  precursors, Protein.Group = paste0("P", (seq_len(n) - 1) %/% 12), Protein.Names = "NAME", Genes = "gene",
  Proteotypic = 1L, Precursor.Normalised = round(2^rnorm(n, 15, 2), 2), Q.Value = round(runif(n, 0, 0.012), 5),
  Lib.Q.Value = 0.001, Lib.PG.Q.Value = round(runif(n, 0, 0.0105), 5), RT = round(runif(n, 1, 60), 3), Unused = "x"
)
precursors <- precursors[sample(n, 50), ]
tsv(precursors, "diann_report.tsv")
nanoparquet::write_parquet(precursors, file.path(out, "diann_report.parquet"), compression = "zstd")
diann <- quiet(readDIANN("diann_report.tsv", path = out))
dump_read(diann, "diann")
raw <- quiet(EListFromLongFormatFile(
  "diann_report.tsv", path = out, run.column = "Run", feature.column = c("Precursor.Id", "Proteotypic"),
  intensity.column = "Precursor.Normalised", matrix.columns = "RT", log = FALSE
))
dump_read(raw, "long_raw")
write_table(with_id(raw$other$RT), "long_raw_RT")

run_i <- match(precursors$Run, paste0("run_", 1:4))
spectronaut <- data.frame(
  R.Condition = ifelse(run_i <= 2, "ctrl", "treated"), R.FileName = precursors$Run, R.Replicate = run_i,
  PG.ProteinAccessions = precursors$Protein.Group, PG.Genes = "g", EG.ModifiedSequence = precursors$Precursor.Id,
  FG.Charge = 2L, EG.Qvalue = precursors$Q.Value, PG.Qvalue = 0.001,
  EG.IsImputed = c(rep(c("False", "False", "False", "True"), 12), "False", "False")
)
spectronaut[["EG.TotalQuantity (Settings)"]] <- replace(precursors$Precursor.Normalised, c(5, 9), c(0, NA))
tsv(spectronaut, "spectronaut_report.tsv")
sp <- quiet(readSpectronaut("spectronaut_report.tsv", path = out))
dump_read(sp, "spectronaut")
write_table(with_id(sp$targets), "spectronaut_targets")

intensities <- matrix(round(2^rnorm(60, 20, 2)), 20, dimnames = list(NULL, paste0("sample_", 1:3)))
intensities[sample(60, 20)] <- 0
intensities[7, ] <- 0
ids <- sprintf("PEPT%02dK", 1:20)
fragpipe <- data.frame(ids, rep_len(2:3, 20), check.names = FALSE)
names(fragpipe) <- c("Modified Sequence", "Charge")
for (j in 1:3) fragpipe[[paste0("sample_", j, " Match Type")]] <- ifelse(intensities[, j] > 0, "MS/MS", "unmatched")
for (j in 1:3) fragpipe[[paste0("sample_", j, " Intensity")]] <- intensities[, j]
for (j in 1:3) fragpipe[[paste0("sample_", j, " MaxLFQ Intensity")]] <- intensities[, j] + 1
fragpipe[["Protein"]] <- paste0("sp|P", 1:20, "|X")
fragpipe[["Gene"]] <- paste0("g", 1:20)
tsv(fragpipe, "combined_ion.tsv")
dump_read(quiet(readFragPipe("combined_ion.tsv", path = out)), "fragpipe")
dump_read(quiet(readFragPipe("combined_ion.tsv", path = out, log = FALSE, maxlfq = TRUE)), "fragpipe_raw")

maxquant <- data.frame(Sequence = ids, PEP = round(runif(20, 0, 0.013), 5), Proteins = paste0("P", 1:20),
                       check.names = FALSE)
maxquant[["Gene names"]] <- paste0("g", 1:20)
maxquant[["Intensity"]] <- rowSums(intensities)
for (j in 1:3) maxquant[[paste0("Intensity sample_", j)]] <- intensities[, j]
tsv(maxquant, "peptides.txt")
dump_read(quiet(readMaxQuant("peptides.txt", path = out)), "maxquant")

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
