#!/usr/bin/env Rscript
# test_enso_cfsv2_calibration.R — HARD: CFSv2 hindcast calibration (CPC "PDF +
#   spread correction" replica, utils/enso.R) and the crossbasis knot clamp.
#
# Usage:
#   Rscript analysis/tests/test_enso_cfsv2_calibration.R
#
# Details:
#   Covers fit_cfsv2_calibration(), apply_cfsv2_calibration(),
#   .cfsv2_anchor_analysis_rows() and the calibration mode of
#   sample_enso_cfsv2_trajectories(), plus the crossbasis boundary-knot clamp
#   helper .clamp_cb_range() (utils/dlnm.R) used by the forecast-phase
#   simulator (simulator.enso.clamp_to_knots). Synthetic data only, no MCMC.

suppressPackageStartupMessages({
  library(dplyr)
  library(lubridate)
})
source("analysis/utils/base.R")
source("analysis/utils/enso.R")
source("analysis/utils/dlnm.R")
source("analysis/tests/helpers.R")

# --- synthetic hindcast: model = 1.5 x observed + 0.4 + member noise ---------
# Observed anomaly y ~ N(0, 1) per (start, lead) target; the model is too
# strong (x1.5) and too warm (+0.4) in the 26 degC climatology, so a correct
# percentile map must undo both, and the spread factor must match the error.
set.seed(1)
starts <- seq(as.Date("1991-01-01"), as.Date("2020-12-01"), by = "month")
leads <- 0:2
n_mem <- 20L
targets <- sort(unique(do.call(
  c,
  lapply(leads, function(l) starts %m+% months(l))
)))
obs_tbl <- tibble(date = targets, enso_index = rnorm(length(targets)))
hind <- bind_rows(lapply(leads, function(l) {
  td <- starts %m+% months(l)
  y <- obs_tbl$enso_index[match(td, obs_tbl$date)]
  bind_rows(lapply(seq_len(n_mem), function(m) {
    tibble(
      init_date = starts,
      lead = l,
      target_date = td,
      member = m,
      sst = 26 + 0.4 + 1.5 * y + rnorm(length(y), sd = 0.3)
    )
  }))
}))

cat("\n## fit_cfsv2_calibration()\n")
cal <- fit_cfsv2_calibration(
  hind,
  list(ersst = obs_tbl),
  window = c(1991L, 2020L)
)
expect_true(nrow(cal$clim) == 36L, info = "fits 12 start months x 3 leads")
expect_true(
  all(cal$targets$ersst$ref$n_years == 30L) &&
    all(lengths(cal$targets$ersst$ref$model) == 30L * n_mem),
  info = "reference samples per cell: 30 obs years, 600 member values"
)
expect_true(
  abs(mean(cal$clim$clim) - 26.4) < 0.1,
  info = "model climatology ~ 26.4 (warm bias kept in clim)"
)

cat("\n## .cfsv2_quantile_map()\n")
r <- cal$targets$ersst$ref[1, ]
x_mid <- stats::quantile(r$model[[1]], c(0.25, 0.5, 0.75), names = FALSE)
y_mid <- stats::quantile(r$obs[[1]], c(0.25, 0.5, 0.75), names = FALSE)
expect_true(
  max(abs(.cfsv2_quantile_map(x_mid, r$model[[1]], r$obs[[1]]) - y_mid)) < 0.15,
  info = "quartiles map onto observed quartiles (within 0.15)"
)
cap <- .cfsv2_quantile_map(c(-99, 99), r$model[[1]], r$obs[[1]])
expect_true(
  identical(
    cap,
    .cfsv2_quantile_map(range(r$model[[1]]), r$model[[1]], r$obs[[1]])
  ) &&
    cap[1] >= min(r$obs[[1]]) &&
    cap[2] <= max(r$obs[[1]]),
  info = "values beyond the reference range are held at the reference extremes"
)
expect_true(
  !is.unsorted(.cfsv2_quantile_map(seq(-5, 5, 0.1), r$model[[1]], r$obs[[1]])),
  info = "map is monotone"
)

cat("\n## apply_cfsv2_calibration()\n")
# Real-time matrix: 2 analysis rows (identical members) then 3 forecast rows.
dates <- as.Date(c(
  "2026-08-01",
  "2026-09-01",
  "2026-10-01",
  "2026-11-01",
  "2026-12-01"
))
X <- rbind(
  rep(1.0, 8),
  rep(1.2, 8),
  1.5 * c(-1, -.5, -.2, 0, .1, .3, .6, 1) + 0.5,
  1.5 * c(-1, -.5, -.2, 0, .1, .3, .6, 1) + 0.8,
  1.5 * c(-1, -.5, -.2, 0, .1, .3, .6, 1) + 0.2
)
rownames(X) <- as.character(dates)
Y <- apply_cfsv2_calibration(X, cal, "ersst")
expect_true(
  identical(Y[1:2, ], X[1:2, ]),
  info = "analysis rows left unchanged"
)
expect_true(
  identical(attr(Y, "first_forecast_row"), 3L),
  info = "first forecast row detected (row 3)"
)
g1 <- cal$targets$ersst$spread$g[
  cal$targets$ersst$spread$sm == 10 & cal$targets$ersst$spread$lead == 0
]
expect_true(
  abs(sd(Y[3, ]) - g1 * sd(X[3, ])) < 1e-12,
  info = "spread = g x raw spread (lead 0)"
)
expect_true(
  identical(order(Y[4, ]), order(X[4, ])),
  info = "member order preserved (coherent replicates)"
)
expect_true(
  abs(mean(Y[4, ])) < abs(mean(X[4, ])),
  info = "too-strong model anomaly is shrunk toward obs scale"
)
expect_true(
  inherits(
    try(apply_cfsv2_calibration(X, cal, "oisst"), silent = TRUE),
    "try-error"
  ),
  info = "unknown target stops"
)

cat("\n## .cfsv2_anchor_analysis_rows()\n")
# ONI published to Sep (centre) i.e. ASO not yet; JAS centre = Aug.
oni_lkp <- stats::setNames(c(0.9, 1.1), c("2026-07-01", "2026-08-01"))
hist_lkp <- stats::setNames(c(0.8, 0.9), c("2026-06-01", "2026-07-01"))
Xa <- X
Xa[1, ] <- 1.6
Xa[2, ] <- 1.9 # Aug, Sep analysis rows (unobserved)
an <- .cfsv2_anchor_analysis_rows(Xa, 3L, hist_lkp, oni_lkp)
# Latest centre with a full window: Aug (Jul obs 0.9, Aug/Sep analysis):
# shift = (3*1.1 - (0.9 + 1.6 + 1.9)) / 2 = -0.55
expect_true(
  identical(an$season_centre, as.Date("2026-08-01")),
  info = "anchors to latest ONI season (centre Aug)"
)
expect_true(
  abs((0.9 + mean(an$cfs_wide[1, ]) + mean(an$cfs_wide[2, ])) / 3 - 1.1) <
    1e-12,
  info = "shift reproduces the ONI 3-month mean"
)
expect_true(
  identical(an$cfs_wide[3:5, ], Xa[3:5, ]),
  info = "forecast rows untouched"
)
an0 <- .cfsv2_anchor_analysis_rows(
  Xa,
  3L,
  stats::setNames(
    c(0.8, 0.9, 1.0, 1.2),
    c("2026-06-01", "2026-07-01", "2026-08-01", "2026-09-01")
  ),
  oni_lkp
)
expect_true(
  an0$delta == 0 && identical(an0$cfs_wide, Xa),
  info = "no-op when the observed series covers the analysis rows"
)

cat("\n## sample_enso_cfsv2_trajectories(calibration = ...)\n")
cf_long <- expand.grid(i = seq_len(nrow(X)), member = seq_len(ncol(X)))
cfsv2_data <- tibble(
  init_date = dates[1],
  target_date = dates[cf_long$i],
  lead = cf_long$i - 1L,
  member = cf_long$member,
  nino34_anomaly = X[cbind(cf_long$i, cf_long$member)]
)
oni_hist <- tibble(
  year = c(2026L, 2026L),
  month = c(7L, 8L),
  enso_index = c(0.9, 1.1)
)
n34_hist <- tibble(
  year = c(2026L, 2026L),
  month = c(6L, 7L),
  enso_index = c(0.8, 0.9)
)
sm <- seq(as.Date("2026-09-01"), as.Date("2026-11-01"), by = "month")
res <- suppressMessages(sample_enso_cfsv2_trajectories(
  cfsv2_data,
  n_rep = 50,
  historical_oni = oni_hist,
  historical_nino34 = n34_hist,
  sim_months = sm,
  max_lag = 1L,
  seed = 1,
  calibration = cal,
  calibration_target = "ersst"
))
expect_true(
  all(dim(res$enso_lag0) == c(3L, 50L)),
  info = "returns enso_lag0/1 matrices [M x n_rep]"
)
expect_true(!anyNA(res$enso_lag0), info = "no NA in forecast ENSO")
# Pin: under calibration the seam rebase is skipped -- the
# sampler sets rebase <- "none" after anchoring the analysis rows
# (sample_enso_cfsv2_trajectories(), utils/enso.R) -- so simulator.enso.cfsv2_rebase
# is inert there: "seam" (the default), "none" and a numeric shift give the same
# trajectories. A change that makes the rebase act under calibration must
# update this check deliberately.
run_rb <- function(rb, cal_arg = cal) {
  suppressMessages(sample_enso_cfsv2_trajectories(
    cfsv2_data,
    n_rep = 50,
    historical_oni = oni_hist,
    historical_nino34 = n34_hist,
    sim_months = sm,
    max_lag = 1L,
    seed = 1,
    rebase = rb,
    calibration = cal_arg,
    calibration_target = "ersst"
  ))
}
res_rb <- lapply(list(seam = "seam", none = "none", shift = 0.3), run_rb)
expect_true(
  identical(res_rb$seam, res),
  info = "calibration on: the default call is rebase = 'seam'"
)
expect_true(
  identical(res_rb$seam, res_rb$none) && identical(res_rb$seam, res_rb$shift),
  info = "calibration on: identical output under rebase 'seam', 'none' and 0.3"
)
# Control: without calibration the same numeric shift does move the output,
# so the identity above is the skip, not an inert argument.
expect_true(
  !identical(run_rb(0.3, NULL)$enso_lag0, run_rb("none", NULL)$enso_lag0),
  info = "calibration off: rebase 0.3 differs from 'none' (control)"
)
for (args in list(list(sd_correction = TRUE), list(target_peak = 2.5))) {
  expect_true(
    inherits(
      try(
        do.call(
          sample_enso_cfsv2_trajectories,
          c(
            list(
              cfsv2_data,
              n_rep = 5,
              historical_oni = oni_hist,
              calibration = cal
            ),
            args
          )
        ),
        silent = TRUE
      ),
      "try-error"
    ),
    info = paste("mutually exclusive with", names(args))
  )
}

cat("\n## .clamp_cb_range() (simulator.enso.clamp_to_knots)\n")
expect_true(
  identical(.clamp_cb_range(c(-1, 0, 2.5), c(-1.6, 2.59)), c(-1, 0, 2.5)),
  info = "no-op inside the range"
)
expect_true(
  identical(.clamp_cb_range(c(-3, 3), c(-1.6, 2.59)), c(-1.6, 2.59)),
  info = "held exactly at the edges"
)
expect_true(
  identical(.clamp_cb_range(c(-3, 3), NULL), c(-3, 3)),
  info = "NULL range is a no-op"
)
expect_true(
  isTRUE(all.equal(
    .clamp_cb_range(c(-9, -1.8, 2.9, 9), c(-1.6, 2.4), 0.25),
    c(-2, -1.8, 2.9, 3)
  )),
  info = "margin widens each bound by its own magnitude (25%: -1.6 -> -2, 2.4 -> 3)"
)
expect_true(
  identical(
    dim(.clamp_cb_range(matrix(c(-3, 0, 3, 1), 2), c(-1, 2))),
    c(2L, 2L)
  ),
  info = "matrix shape preserved"
)

test_done()
