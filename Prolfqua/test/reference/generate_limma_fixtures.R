# Reference outputs of R limma for the parity tests of Prolfqua.Limma.
# Run from prolfqua-jl/Prolfqua: Rscript test/reference/generate_limma_fixtures.R
suppressMessages(library(limma))

out <- "test/reference/fixtures/limma"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write_fixture <- function(x, name) {
  utils::write.csv(as.data.frame(x), file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
}
with_id <- function(x) data.frame(ID = rownames(x), as.data.frame(x), check.names = FALSE)
as_plain <- function(m) matrix(as.vector(m), nrow(m), dimnames = dimnames(m))

# A fitted object as one long table: field, row i, column j, value (vectors are one-column matrices)
fit_fields <- c(
  "coefficients", "stdev.unscaled", "sigma", "df.residual", "Amean", "cov.coefficients", "df.prior", "s2.prior",
  "var.prior", "s2.post", "t", "df.total", "p.value", "lods", "F", "F.p.value", "E", "weights"
)
dump_fit <- function(fit, name, fields = fit_fields) {
  parts <- lapply(fields, function(f) {
    x <- fit[[f]]
    if (is.null(x)) return(NULL)
    x <- as.matrix(x)
    data.frame(field = f, i = as.vector(row(x)), j = as.vector(col(x)), value = as.vector(x))
  })
  write_fixture(do.call(rbind, parts), name)
}

# Simulated log-expression: 200 genes, three groups of three, variance trend in the mean, four outlier variances
set.seed(2024)
ngenes <- 200
group <- factor(rep(c("A", "B", "C"), each = 3))
design <- model.matrix(~ 0 + group)
mu <- rnorm(ngenes, 8, 1.5)
s2 <- 0.05 * 4 / rchisq(ngenes, df = 4) * exp(-0.3 * (mu - 8))
s2[1:4] <- s2[1:4] * 20
effect <- matrix(0, ngenes, 3)
effect[11:30, 2] <- rnorm(20, 0, 1.5)
effect[21:40, 3] <- rnorm(20, 0, 1.5)
y <- round(mu + effect[, as.integer(group)] + matrix(rnorm(ngenes * 9), ngenes) * sqrt(s2), 5)
dimnames(y) <- list(sprintf("g%03d", seq_len(ngenes)), paste0("s", 1:9))

# Missing values: random 10%, group C absent, one observation per group (df 0), a single observation
ym <- y
ym[sample(length(ym), round(0.1 * length(ym)))] <- NA
ym[41:45, 7:9] <- NA
ym[46:50, c(2, 3, 5, 6, 8, 9)] <- NA
ym[51, -1] <- NA

weights <- matrix(round(runif(ngenes * 9, 0.2, 2), 4), ngenes, dimnames = dimnames(y))
array_weights <- c(1, 0.5, 2, 1, 1.5, 0.8, 1.2, 1, 0.7)
design_int <- model.matrix(~ group)
design_rd <- cbind(design, AB = design[, 1] + design[, 2])
batch <- factor(c(1, 2, 3, 1, 2, 3, 1, 2, 3))
covariate <- c(0.3, -1.2, 0.8, 1.5, -0.4, 0.1, -0.9, 0.6, 1.1)

write_fixture(with_id(y), "y")
write_fixture(with_id(ym), "ym")
write_fixture(with_id(weights), "weights")
write_fixture(design, "design")
write_fixture(design_int, "design_int")
write_fixture(design_rd, "design_rd")
write_fixture(data.frame(array_weights, batch = as.integer(batch), covariate), "samples")

cm <- makeContrasts(BvsA = groupB - groupA, CvsA = groupC - groupA, avg = (groupB + groupC) / 2 - groupA,
                    levels = design)
write_fixture(with_id(cm), "contrast_matrix")

# Complete data: one QR for all genes, equal df (legacy hyperparameters)
fit <- lmFit(y, design)
fit2 <- contrasts.fit(fit, cm)
dump_fit(fit, "complete_lmfit")
dump_fit(fit2, "complete_contrasts")
eb <- eBayes(fit2)
dump_fit(eb, "complete_ebayes")
dump_fit(eBayes(fit2, trend = TRUE), "complete_ebayes_trend")
dump_fit(eBayes(fit2, robust = TRUE), "complete_ebayes_robust")
dump_fit(eBayes(fit2, trend = TRUE, robust = TRUE), "complete_ebayes_trend_robust")
dump_fit(eBayes(fit2, legacy = FALSE), "complete_ebayes_newhyper")
write_fixture(with_id(topTable(eb, coef = "BvsA", number = Inf, confint = TRUE)), "complete_toptable_bvsa")
write_fixture(with_id(topTable(eb, number = Inf)), "complete_toptable_f")
write_fixture(with_id(topTable(eb, coef = 1:2, number = Inf)), "complete_toptable_f12")
write_fixture(with_id(topTable(eb, coef = 2, number = 25, sort.by = "logFC", p.value = 0.3, lfc = 0.2)),
              "complete_toptable_filtered")
write_fixture(with_id(as_plain(decideTests(eb))), "complete_decidetests")
write_fixture(with_id(as_plain(decideTests(eb, method = "global", p.value = 0.1, lfc = 0.5))),
              "complete_decidetests_global")
tr <- treat(fit2, lfc = 0.5)
dump_fit(tr, "complete_treat")
write_fixture(with_id(topTreat(tr, coef = 1, number = Inf)), "complete_toptreat")

# Missing values: genewise QR, unequal df (fitFDistUnequalDF1), partial NA coefficients
fitm <- suppressWarnings(lmFit(ym, design))
fitm2 <- contrasts.fit(fitm, cm)
dump_fit(fitm, "missing_lmfit")
dump_fit(fitm2, "missing_contrasts")
ebm <- eBayes(fitm2)
dump_fit(ebm, "missing_ebayes")
dump_fit(eBayes(fitm2, trend = TRUE), "missing_ebayes_trend")
dump_fit(eBayes(fitm2, robust = TRUE), "missing_ebayes_robust")
dump_fit(eBayes(fitm2, trend = TRUE, robust = TRUE), "missing_ebayes_trend_robust")
dump_fit(suppressWarnings(eBayes(fitm2, legacy = TRUE)), "missing_ebayes_legacy")
dump_fit(suppressWarnings(eBayes(fitm2, legacy = TRUE, trend = TRUE)), "missing_ebayes_legacy_trend")
dump_fit(suppressWarnings(eBayes(fitm2, legacy = TRUE, robust = TRUE)), "missing_ebayes_legacy_robust")
write_fixture(with_id(topTable(ebm, coef = 1, number = Inf, confint = 0.9)), "missing_toptable")
write_fixture(with_id(topTable(ebm, number = Inf)), "missing_toptable_f")
write_fixture(with_id(as_plain(decideTests(ebm))), "missing_decidetests")

# 400 genes with unequal df and a trend: more than 200 points, so weightedLowess interpolates between seed points
moderation_fields <- c(
  "df.prior", "s2.prior", "var.prior", "s2.post", "t", "df.total", "p.value", "lods", "F", "F.p.value"
)
set.seed(31)
many <- 400
mu_many <- rnorm(many, 8, 1.5)
sd_many <- sqrt(0.05 * 4 / rchisq(many, df = 4) * exp(-0.3 * (mu_many - 8)))
y_many <- round(mu_many + matrix(rnorm(many * 9), many) * sd_many, 5)
y_many[sample(length(y_many), 500)] <- NA
y_many[rowSums(!is.na(y_many)) == 0, 1] <- 8
dimnames(y_many) <- list(sprintf("m%03d", seq_len(many)), colnames(y))
write_fixture(with_id(y_many), "y_many")
fit_many <- suppressWarnings(contrasts.fit(lmFit(y_many, design), cm))
dump_fit(eBayes(fit_many, trend = TRUE), "many_ebayes_trend", moderation_fields)
dump_fit(eBayes(fit_many, trend = TRUE, robust = TRUE), "many_ebayes_trend_robust", moderation_fields)

# One true variance for all genes: the prior df is infinite
set.seed(32)
y_equal <- round(matrix(rnorm(100 * 9, 8, 0.4), 100, dimnames = list(sprintf("e%03d", 1:100), colnames(y))), 5)
write_fixture(with_id(y_equal), "y_equal")
eb_equal <- eBayes(contrasts.fit(lmFit(y_equal, design), cm))
stopifnot(is.infinite(eb_equal$df.prior))
dump_fit(eb_equal, "equal_ebayes", moderation_fields)
dump_fit(eBayes(contrasts.fit(lmFit(y_equal, design), cm), robust = TRUE), "equal_ebayes_robust", moderation_fields)

# Weights: observation weights (genewise) and array weights (one weighted QR)
dump_fit(eBayes(lmFit(y, design, weights = weights)), "weights_ebayes")
dump_fit(eBayes(lmFit(y, design, weights = array_weights)), "arrayweights_ebayes")

# Design with intercept (non-orthogonal contrasts) and a rank-deficient design
fit_int <- lmFit(y, design_int)
cm_int <- makeContrasts(CvsB = groupC - groupB, B = groupB, levels = design_int)
dump_fit(eBayes(contrasts.fit(fit_int, cm_int)), "intercept_ebayes")
fit_rd <- lmFit(y, design_rd)
dump_fit(eBayes(fit_rd), "rankdef_ebayes")
dump_fit(eBayes(contrasts.fit(fit_rd, rbind(cm, AB = 0))), "rankdef_contrasts_ebayes")

# voom on negative-binomial counts with three all-zero genes, vooma on the log-expression
set.seed(11)
ncount <- 300
group2 <- factor(rep(c("A", "B"), each = 3))
design2 <- model.matrix(~ group2)
lib_size <- round(runif(6, 0.8, 1.2) * 1e6)
abundance <- exp(rnorm(ncount, -8.5, 1.8))
counts <- matrix(rnbinom(ncount * 6, mu = outer(abundance, lib_size), size = 8), ncount,
                 dimnames = list(sprintf("c%03d", seq_len(ncount)), paste0("s", 1:6)))
counts[11:30, 4:6] <- rnbinom(60, mu = 4 * outer(abundance[11:30], lib_size[4:6]), size = 8)
counts[1:3, ] <- 0
write_fixture(with_id(counts), "counts")
write_fixture(design2, "design2")
v <- voom(counts, design2)
dump_fit(v, "voom")
dump_fit(eBayes(lmFit(v, design2)), "voom_ebayes")
va <- vooma(y, design)
dump_fit(va, "vooma")
dump_fit(eBayes(lmFit(va, design)), "vooma_ebayes")

# Coefficients named like a column of the F-table
clash <- lmFit(y, cbind(F = design[, 1], AveExpr = design[, 2], other = design[, 3]))
write_fixture(with_id(topTable(eBayes(clash), number = 5)), "clash_toptable_f")

# removeBatchEffect
write_fixture(with_id(removeBatchEffect(y, batch = batch, covariates = covariate, design = design)),
              "remove_batch_effect")

# Smoothers, splines and p-value adjustment
set.seed(5)
x <- round(runif(120, 0, 10), 1)
yy <- round(sin(x) + rnorm(120, 0, 0.3), 4)
ww <- round(runif(120, 0.1, 2), 3)
newx <- c(-1, 0.5, 5.55, 10, 11.2)
basis <- splines::ns(x, df = 4, intercept = TRUE)
nsfit <- lm.fit(basis, yy)
wl <- weightedLowess(x, yy, weights = ww, span = 0.3)
write_fixture(data.frame(
  x, y = yy, w = ww,
  lowess_f03 = lowess(x, yy, f = 0.3)$y[order(order(x))],
  lowess_default = lowess(x, yy)$y[order(order(x))],
  weighted_lowess = wl$fitted,
  loessfit_unweighted = loessFit(yy, x, span = 0.4)$fitted,
  loessfit_weighted = loessFit(yy, x, weights = ww, span = 0.4, iterations = 1, min.weight = 1e-8,
                               max.weight = 1e2)$fitted,
  ns_fitted = nsfit$fitted.values
), "smoothers")
write_fixture(data.frame(newx, ns_predicted = drop(predict(basis, newx) %*% nsfit$coefficients)), "ns_predict")

p <- c(round(runif(50), 5), NA, 0.001, 0.001)
write_fixture(data.frame(
  p, BH = p.adjust(p, "BH"), BY = p.adjust(p, "BY"), holm = p.adjust(p, "holm"),
  hochberg = p.adjust(p, "hochberg"), bonferroni = p.adjust(p, "bonferroni")
), "p_adjust")

# Samples in blocks (three blocks of three), and the reliability of samples. Last, so that the data above keep their
# random numbers
blocks <- as.integer(batch)
dc <- suppressWarnings(duplicateCorrelation(ym, design, block = blocks))
dcw <- suppressWarnings(duplicateCorrelation(y, design, block = blocks, weights = weights))
write_fixture(data.frame(missing = dc$atanh.correlations, weighted = dcw$atanh.correlations), "block_correlations")
write_fixture(data.frame(missing = dc$consensus.correlation, weighted = dcw$consensus.correlation), "block_consensus")
dump_fit(lmFit(y, design, block = blocks, correlation = 0.3), "block_lmfit")
dump_fit(lmFit(y, design, block = blocks, correlation = 0.3, weights = array_weights), "block_lmfit_arrayweights")
dump_fit(suppressWarnings(lmFit(ym, design, block = blocks, correlation = 0.3, weights = weights)),
         "block_lmfit_missing")
write_fixture(data.frame(
  gene_by_gene = arrayWeights(y, design, method = "genebygene"), missing = arrayWeights(ym, design),
  weighted = arrayWeights(y, design, weights = weights), groups = arrayWeights(ym, design, var.group = group)
), "array_weights")

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
