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
writeLines(trimws(capture.output(sessionInfo()), which = "right"), "test/reference/fixtures/sessionInfo.txt")
