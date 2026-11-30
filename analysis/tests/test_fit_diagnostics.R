# test_fit_diagnostics.R — HARD: the utils/diagnostics.R::fit_diagnostics()
#   contract.
#
# Usage:
#   Rscript analysis/tests/test_fit_diagnostics.R
#   Rscript analysis/tests/test_fit_diagnostics.R --fit <brmsfit.rds>
#
# Details:
#   On a Stan-free fake kl_fit (tests/helpers_synth.R::make_fake_kl_fit()) and,
#   when the deployed best-lag archive is present locally (or --fit is given),
#   on one real deployed brmsfit (no sampling).

suppressPackageStartupMessages(library(optparse))
source("analysis/tests/helpers.R")
source("analysis/utils/base.R")
source("analysis/utils/diagnostics.R")
source("analysis/tests/helpers_synth.R")

args <- parse_args(OptionParser(
  option_list = list(
    make_option(
      "--fit",
      default = "",
      type = "character",
      help = "a saved brmsfit to check [default: first duration fit of the newest local best-lag archive]"
    )
  )
))

FIELDS <- c(
  "summary",
  "sampler",
  "settings",
  "versions",
  "thresholds",
  "n_params",
  "max_rhat",
  "min_ess_bulk",
  "min_ess_tail",
  "n_rhat_gt",
  "n_ess_bulk_lt",
  "n_ess_tail_lt",
  "divergences",
  "treedepth_hits",
  "min_ebfmi"
)

cat("# [1] kl_fit branch (fake fit, 4 chains, 2 modes)\n")
fk <- make_fake_kl_fit(
  rbind(c(0, 9), c(0, 9), c(-6, 4), c(0.1, 9)),
  divergent = 2L
)
d <- fit_diagnostics(fk)
expect_true(identical(names(d), FIELDS), info = "fields in contract order")
expect_true(
  nrow(d$sampler) == 4L && identical(d$sampler$chain, 1:4),
  info = "one sampler row per chain"
)
expect_true(
  identical(d$divergences, 8L),
  info = "divergences summed over chains"
)
expect_true(
  d$n_params == nrow(d$summary) &&
    !any(d$summary$variable %in% c("lp__", "lprior")),
  info = "n_params = summary rows; lp__ excluded"
)
expect_true(isTRUE(d$max_rhat > 1.1), info = "mixed modes give a large R-hat")
d2 <- fit_diagnostics(fk, chains = c(1, 2, 4))
expect_true(
  identical(d2$sampler$chain, c(1L, 2L, 4L)) && d2$settings$n_chains == 3L,
  info = "chain subset keeps the chosen chains"
)
expect_true(
  isTRUE(d2$max_rhat < d$max_rhat),
  info = "agreeing chains reduce R-hat"
)
expect_true(all(is.na(unlist(d$versions))), info = "kl_fit versions are NA")
r <- fit_diagnostics_row(d2)
expect_true(
  nrow(r) == 1L && r$n_chains == 3L,
  info = "fit_diagnostics_row: one row"
)
expect_true(
  inherits(tryCatch(fit_diagnostics(list()), error = identity), "error"),
  info = "unsupported class is an error"
)

cat("# [2] brmsfit branch (a saved deployed fit; skipped when none is local)\n")
f <- args$fit
if (!nzchar(f)) {
  arch <- Sys.glob("generated_data/enso_best_lag_fits*")
  arch <- arch[order(file.mtime(arch), decreasing = TRUE)]
  cand <- unlist(lapply(
    arch,
    list.files,
    pattern = "^outbreak_duration_brms_cb_fit_.*\\.rds$",
    full.names = TRUE
  ))
  f <- if (length(cand)) cand[1] else ""
}
if (!nzchar(f) || !file.exists(f)) {
  cat("  SKIP: no saved brmsfit found\n")
} else {
  fit <- readRDS(f)
  b <- fit_diagnostics(fit)
  expect_true(identical(names(b), FIELDS), info = "fields in contract order")
  expect_true(
    nrow(b$sampler) == brms::nchains(fit),
    info = "one sampler row per chain"
  )
  expect_true(
    all(is.finite(b$sampler$ebfmi) & b$sampler$ebfmi > 0),
    info = "E-BFMI finite and > 0"
  )
  expect_true(
    identical(b$versions$brms, as.character(fit$version$brms)),
    info = "versions from fit$version"
  )
  expect_true(
    b$settings$n_draws == brms::ndraws(fit),
    info = "n_draws = ndraws(fit)"
  )
  expect_true(
    is.finite(b$settings$max_treedepth),
    info = "max_treedepth read from the fit's control args"
  )
}

test_done()
