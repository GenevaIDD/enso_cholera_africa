# test_hindcast_draw_mode.R — HARD: the hindcasts' posterior-draw mode and
#   replicate count (make_hindcast_configs.R).
#
# Usage:
#   Rscript analysis/tests/test_hindcast_draw_mode.R
#
# Details:
#   Quick-safe: no fit, no data, no simulation output. Pins
#   hindcast_param_draw_mode() and hindcast_n_replicates(): defaults leave a
#   patched config unchanged, joint mode's preconditions and refusals, and
#   the replicate-count override.

suppressPackageStartupMessages({
  library(optparse)
})
source("analysis/utils/base.R")
source("analysis/utils/make_hindcast_configs.R") # CLI guarded (sys.nframe() == 0L)

source("analysis/tests/helpers.R")
cat("# hindcast posterior-draw mode and replicates\n")
err <- function(e) inherits(try(e, silent = TRUE), "try-error")

cfg0 <- list(
  simulator = list(
    n_replicates = 10000L,
    max_draws = 100L,
    forecast = list(param_draw_mode = "random", handoff_weighting = "uniform")
  )
)

# [1] defaults: "" and 0 leave a patched config unchanged (patch_hindcast_config()'s
#     random at the template's count, the behaviour before the keys);
cat("# [1] defaults\n")
expect_true(
  identical(hindcast_param_draw_mode(cfg0, ""), cfg0) &&
    identical(hindcast_param_draw_mode(cfg0, NULL), cfg0),
  info = "mode '' / NULL: config unchanged"
)
expect_true(
  identical(hindcast_n_replicates(cfg0, 0L), cfg0) &&
    identical(hindcast_n_replicates(cfg0, NULL), cfg0),
  info = "n_replicates 0 / NULL: config unchanged"
)

# [2] joint: written with a uniform handoff and max_draws = the smoothing's
#     replicates; refused with a shuffled handoff, a max_draws that differs, or
#     an unknown replicate count; random is written as is; unknown modes refused;
cat("# [2] joint\n")
j <- hindcast_param_draw_mode(cfg0, "joint", n_smoothing = 100L)
expect_true(
  identical(j$simulator$forecast$param_draw_mode, "joint"),
  info = "joint written with uniform handoff, max_draws = nrep"
)
sh <- cfg0
sh$simulator$forecast$handoff_weighting <- "shuffled"
expect_true(
  err(hindcast_param_draw_mode(sh, "joint", 100L)),
  info = "joint refused with a shuffled handoff"
)
expect_true(
  err(hindcast_param_draw_mode(cfg0, "joint", 200L)),
  info = "joint refused when max_draws != smoothing replicates"
)
expect_true(
  err(hindcast_param_draw_mode(cfg0, "joint", NA_integer_)) &&
    err(hindcast_param_draw_mode(cfg0, "joint", NULL)),
  info = "joint refused without the smoothing's replicate count"
)
expect_true(
  identical(
    hindcast_param_draw_mode(sh, "random")$simulator$forecast$param_draw_mode,
    "random"
  ),
  info = "random written as is (any handoff)"
)
expect_true(
  err(hindcast_param_draw_mode(cfg0, "cycle")),
  info = "unknown mode refused"
)

# [3] replicates: a positive count replaces the template's, negatives refused.
cat("# [3] replicates\n")
expect_true(
  hindcast_n_replicates(cfg0, 5000L)$simulator$n_replicates == 5000L,
  info = "5000 replaces the template's 10000"
)
expect_true(
  err(hindcast_n_replicates(cfg0, -1L)),
  info = "a negative count refused"
)

test_done()
