# test_results_series.R — results_select_series() (results_core.R): the
#   results.series switch between the latent and the detected simulated series.
#
# Usage:
#   Rscript analysis/tests/test_results_series.R
#
# Details:
#   Run from the project root. Not registered in analysis/tests/run_all.R.

suppressPackageStartupMessages(library(dplyr))
source("analysis/utils/results_core.R")
source("analysis/tests/helpers.R")

ev <- tibble::tibble(
  rep_id = 1:4,
  cases = c(5, 6, 7, 8),
  detected = c(1L, 0L, 1L, 0L)
)
grd <- tibble::tibble(
  Y = c(1L, 1L, 0L),
  cases_month = c(10, 20, NA),
  detected = c(1L, 0L, 0L)
)
expect_true(
  identical(results_select_series(ev, "latent", "x"), ev),
  info = "latent: events unchanged"
)
expect_true(
  identical(results_select_series(ev, NULL, "x"), ev),
  info = "NULL series = latent"
)
expect_true(
  identical(results_select_series(ev, "detected", "x")$rep_id, c(1L, 3L)),
  info = "detected: event rows filtered to detected episodes"
)
g <- results_select_series(grd, "detected", "x", kind = "grid")
expect_true(
  nrow(g) == 3L &&
    identical(g$Y, c(1L, 0L, 0L)) &&
    identical(g$cases_month, c(10, NA, NA)),
  info = "detected: grid kept complete, undetected Y/cases zeroed"
)
expect_true(
  inherits(
    try(
      results_select_series(dplyr::select(ev, -detected), "detected", "run X"),
      silent = TRUE
    ),
    "try-error"
  ),
  info = "detected on a run without the column -> error (no silent fall-back)"
)
expect_true(
  inherits(
    try(results_select_series(ev, "observed", "x"), silent = TRUE),
    "try-error"
  ),
  info = "unknown series -> error"
)

test_done()
