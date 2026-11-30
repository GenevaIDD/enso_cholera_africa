# test_loo_compare_paths.R — HARD: LOO ranking artefacts live under
#   generated_data/loo_compare/<batch>/ and every reader uses one locator.
#
# Usage:
#   Rscript analysis/tests/test_loo_compare_paths.R
#
# Details:
#   No fit, no data, no MCMC. Pins make_loo_compare_run_file() names, the
#   loo_compare_ranking_files() locator (new dir beats legacy, mtime
#   tiebreak) and a static scan that no reader re-implements the glob.

source("analysis/utils/base.R")
source("analysis/utils/paths.R")
source("analysis/utils/loo_lags.R")

source("analysis/tests/helpers.R")

cat("# loo_compare paths + locator\n")

# [1] path helper ----------------------------------------------------------
# [1] make_loo_compare_run_file(): dir/batch-name equivalence, five distinct
#     kinds; the lag-sidecar name never matches the ranking regex.
cat("\n[1] make_loo_compare_run_file\n")
d_path <- make_loo_compare_run_file(
  list(outdir = "gd"),
  "loo_compare_dir",
  batch = "analysis/configs/x/"
)
d_name <- make_loo_compare_run_file(
  list(outdir = "gd"),
  "loo_compare_dir",
  batch = "x"
)
expect_true(
  identical(d_path, d_name),
  info = "batch dir path and bare batch name resolve to the same dir"
)
expect_true(
  identical(unname(d_name), file.path("gd", "loo_compare", "x")),
  info = "dir is <outdir>/loo_compare/<batch>"
)
kinds <- c(
  "loo_compare_dir",
  "loo_compare_ranking",
  "loo_compare_png",
  "loo_compare_coef",
  "loo_compare_lag_sidecar"
)
paths <- vapply(
  kinds,
  function(k) {
    make_loo_compare_run_file(
      list(outdir = "gd"),
      k,
      batch = "x",
      group = "enso_east",
      date = as.Date("2026-01-02")
    )
  },
  character(1)
)
expect_true(
  !anyDuplicated(paths),
  info = "the five kinds give pairwise distinct paths"
)
expect_true(
  grepl(
    "lag_loo_sidecar_enso_east_20260102\\.rds$",
    paths[["loo_compare_lag_sidecar"]]
  ),
  info = "sidecar filename = lag_loo_sidecar_<group>_<YYYYMMDD>.rds"
)
side_names <- basename(c(
  paths[["loo_compare_lag_sidecar"]],
  make_loo_compare_run_file(
    list(),
    "loo_compare_lag_sidecar",
    batch = "x",
    date = as.Date("2026-01-02")
  )
))
expect_true(
  !any(grepl(LOO_COMPARE_RANKING_RE, side_names)) &&
    all(grepl(LAG_LOO_SIDECAR_RE, side_names)),
  info = "sidecar filenames (grouped / ungrouped) never match the ranking regex"
)
expect_true(
  grepl(LOO_COMPARE_RANKING_RE, basename(paths[["loo_compare_ranking"]])) &&
    !grepl(LAG_LOO_SIDECAR_RE, basename(paths[["loo_compare_ranking"]])),
  info = "and the ranking filename never matches the sidecar regex"
)
expect_true(
  grepl(
    "loo_compare_lags_enso_east_20260102\\.rds$",
    paths[["loo_compare_ranking"]]
  ),
  info = "ranking filename = loo_compare_lags_<group>_<YYYYMMDD>.rds"
)
expect_true(
  grepl(
    "/loo_compare_lags\\.rds$|loo_compare_lags_20260102\\.rds$",
    make_loo_compare_run_file(
      list(),
      "loo_compare_ranking",
      batch = "x",
      date = as.Date("2026-01-02")
    )
  ),
  info = "ungrouped ranking filename omits the group token"
)

# [2] locator ---------------------------------------------------------------
# [2] loo_compare_ranking_files(): new dir beats legacy; legacy fallback;
#     mtime tiebreak at equal date; group = "" / NULL semantics.
cat("\n[2] loo_compare_ranking_files\n")
tmp <- tempfile("loo_paths_")
dir.create(tmp)
opt <- list(outdir = file.path(tmp, "gd"))
batch <- file.path(tmp, "configs", "b_occ_grouped_enso_singlelag") # legacy dir = batch dir
newdir <- make_loo_compare_run_file(opt, "loo_compare_dir", batch = batch)
dir.create(batch, recursive = TRUE)
dir.create(newdir, recursive = TRUE)
touch <- function(dir, name, age_days = 0) {
  f <- file.path(dir, name)
  saveRDS(list(ranking = data.frame(single_lag = 1L)), f)
  Sys.setFileTime(f, Sys.time() - 86400 * age_days)
  f
}

f_leg <- touch(batch, "loo_compare_lags_enso_east_20260901.rds")
lf <- loo_compare_ranking_files(batch, "enso_east", opt = opt)
expect_true(
  nrow(lf) == 1L && lf$legacy && identical(lf$file, f_leg),
  info = "new dir empty -> legacy fallback is read (flagged legacy = TRUE)"
)

f_new <- touch(newdir, "loo_compare_lags_enso_east_20260101.rds")
lf <- loo_compare_ranking_files(batch, "enso_east", opt = opt)
expect_true(
  nrow(lf) == 1L && !lf$legacy && identical(lf$file, f_new),
  info = "new dir beats legacy even when the legacy file has a newer date"
)

f_new2 <- touch(
  newdir,
  "loo_compare_lags_enso_east_20260301.rds",
  age_days = 30
)
invisible(touch(newdir, "loo_compare_lags_enso_west_20260301.rds"))
invisible(touch(newdir, "loo_compare_lags_20260301.rds")) # ungrouped
expect_true(
  identical(latest_ranking_file(batch, "enso_east", opt = opt), f_new2),
  info = "latest = filename date descending (older mtime, newer date wins)"
)
all_rows <- loo_compare_ranking_files(batch, opt = opt)
expect_true(
  nrow(all_rows) == 3L,
  info = "group = NULL, latest_only: one row per group (east, west, ungrouped)"
)
invisible(touch(
  newdir,
  basename(make_loo_compare_run_file(
    opt,
    "loo_compare_lag_sidecar",
    batch = batch,
    group = "enso_east",
    date = as.Date("2026-12-31")
  ))
))
expect_true(
  identical(latest_ranking_file(batch, "enso_east", opt = opt), f_new2) &&
    nrow(loo_compare_ranking_files(batch, opt = opt, latest_only = FALSE)) ==
      4L,
  info = "a (newer-dated) lag sidecar in the dir is invisible to the ranking locator"
)
expect_true(
  nrow(loo_compare_ranking_files(batch, "", opt = opt)) == 1L &&
    is.na(loo_compare_ranking_files(batch, "", opt = opt)$group),
  info = 'group = "" matches the ungrouped file only'
)
expect_true(
  nrow(loo_compare_ranking_files(
    batch,
    "enso_east",
    opt = opt,
    latest_only = FALSE
  )) ==
    2L,
  info = "latest_only = FALSE returns every dated file for the group"
)
expect_true(
  is.null(latest_ranking_file(batch, "enso_nowhere", opt = opt)),
  info = "no match -> NULL"
)
expect_true(
  is.null(read_latest_ranking(
    batch,
    "enso_nowhere",
    opt = opt,
    required = FALSE
  )),
  info = "read_latest_ranking(required = FALSE) -> NULL"
)
expect_true(
  inherits(
    try(read_latest_ranking(batch, "enso_nowhere", opt = opt), silent = TRUE),
    "try-error"
  ),
  info = "read_latest_ranking(required = TRUE) stops"
)

# [3] static scan -------------------------------------------------------------
# [3] Static scan: no non-comment line outside utils/loo_lags.R and
#     utils/paths.R spells the `loo_compare_lags_` filename pattern, i.e. no
#     reader re-implements the glob.
cat("\n[3] no reader re-implements the filename glob\n")
allowed <- c(
  "analysis/utils/loo_lags.R",
  "analysis/utils/paths.R",
  "analysis/tests/test_loo_compare_paths.R",
  "analysis/tests/test_loo_lags_helpers.R"
)
files <- c(
  list.files("analysis", pattern = "\\.(R|sh)$", full.names = TRUE),
  list.files("analysis/utils", pattern = "\\.R$", full.names = TRUE),
  list.files("analysis/scratchpads", pattern = "\\.R$", full.names = TRUE),
  list.files(
    "analysis/bash",
    pattern = "\\.sh$",
    full.names = TRUE,
    recursive = TRUE
  ),
  list.files("notebooks", pattern = "\\.Rmd$", full.names = TRUE)
)
files <- setdiff(unique(files[!nzchar(Sys.readlink(files))]), allowed) # skip bash/ back-compat symlinks
# Code lines only: drop `#` comments (R/sh); for .Rmd keep just the fenced
# chunk bodies, since markdown prose may legitimately name the file.
code_lines <- function(f) {
  txt <- readLines(f, warn = FALSE)
  if (grepl("\\.Rmd$", f)) {
    in_chunk <- cumsum(grepl("^```\\{", txt)) >
      cumsum(grepl("^```\\s*$", txt)) &
      !grepl("^```", txt)
    txt <- txt[in_chunk]
  }
  txt[!grepl("^\\s*#", txt)]
}
offenders <- Filter(
  function(f) any(grepl("loo_compare_lags_", code_lines(f), fixed = TRUE)),
  files
)
expect_true(
  !length(offenders),
  info = if (length(offenders)) {
    paste(
      "loo_compare_lags_ pattern re-implemented in:",
      paste(offenders, collapse = ", ")
    )
  } else {
    "no non-comment `loo_compare_lags_` outside the locator + path helper"
  }
)

test_done()
