# Small, reproducible reference for group counts and the plotted density curves.
source("../../prolfquapb/web/inspect.R")
m <- rbind(
  c(1, 4, NA, 2, NA, NA, 16, 8, NA),
  c(1, 2, 32, NA, NA, NA, 8, 4, NA),
  c(4, 8, 2, 16, 2, 32, NA, NA, NA)
)
groups <- c(1L, 1L, 2L)
dir.create("test/reference/fixtures", showWarnings = FALSE)
save_json(list(values = m, groups = groups, expected = missing_by_group(m, groups)),
          "test/reference/fixtures/grouped.json")
source("../../prolfquapb/web/server/normalization.R")
x <- rbind(a = c(1, 5, NA, NA), b = c(NA, NA, 4, 7), c = c(1, 3, 9, 4), d = c(4, 2, 1, 8))
views <- sample_views(x, 2^x)
save_json(list(values = x, features = views$features, rowOrder = views$rowOrder,
               rowsFilled = views$rowsFilled, columnTree = views$columnTree),
          "test/reference/fixtures/heatmap.json")
writeLines(trimws(capture.output(sessionInfo()), which = "right"), "test/reference/fixtures/sessionInfo.txt")
