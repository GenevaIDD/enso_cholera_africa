# test_duration_filename_roundtrip.R — HARD: make_duration_run_file()
#   (analysis/utils/paths.R) never maps two different fits to one name.
#
# Usage:
#   Rscript analysis/tests/test_duration_filename_roundtrip.R
#
# Details:
#   The failure mode is a silent COLLISION: every fit script early-exits with
#   status 0 when its output path exists and --overwrite is off, so two
#   configs that differ in a load-bearing field but share a filename do not
#   error: the second reports success and leaves the
#   FIRST one's fit on disk under its name, and every downstream artefact
#   describes a model that was never fitted. Pure path arithmetic: no data, no
#   fit, no filesystem writes.

source("analysis/utils/base.R")
source("analysis/utils/gid.R")
source("analysis/utils/paths.R")

source("analysis/tests/helpers.R")

# Minimal resolved-option shape; make_duration_run_file() reads nothing else.
mk_opt <- function(...) {
  o <- list(
    baseline = "1990_2019",
    country = "all",
    outdir = "generated_data/",
    enso = list(lag_months = 11L),
    grouping = list(enable = FALSE),
    duration = list(
      backend = "brms",
      admin_level = "ADM1",
      basehaz_duration = "factor",
      basehaz_poisson = "none",
      mso_breaks = c(1, 2, 3, 4, 6, 9, Inf),
      covariates = list(),
      random_effects = list()
    )
  )
  mods <- list(...)
  for (nm in names(mods)) {
    if (nm %in% names(o$duration)) {
      o$duration[[nm]] <- mods[[nm]]
    } else {
      o[[nm]] <- mods[[nm]]
    }
  }
  o
}
base_opt <- mk_opt()
nm <- function(opt, kind = "dur_fit") {
  basename(make_duration_run_file(opt, kind))
}

cat("== test_duration_filename_roundtrip ==\n")

# ---------------------------------------------------------------------------
# 1. Shape
# ---------------------------------------------------------------------------
cat("\n-- shape\n")

p <- make_duration_run_file(base_opt, "dur_fit")
expect_true(grepl("^generated_data/", p), info = "path is rooted at opt$outdir")
expect_true(grepl("\\.rds$", p), info = "path carries the .rds extension")
expect_true(
  identical(
    nm(base_opt),
    "outbreak_duration_brms_fit_base-1990_2019_ctry-all_bhd-factor_adm-ADM1.rds"
  ),
  info = "default config resolves to the documented canonical name"
)

expect_true(
  identical(
    make_duration_run_file(mk_opt(outdir = "/tmp/x"), "dur_fit"),
    file.path("/tmp/x", nm(base_opt))
  ),
  info = "opt$outdir is honoured verbatim"
)

expect_true(
  inherits(
    try(make_duration_run_file(base_opt, "size_fit"), silent = TRUE),
    "try-error"
  ),
  info = "an unknown kind is rejected by match.arg rather than silently accepted"
)

# 05_fit_postprocess.R reaches every track through the one make_run_file() facade
# with a per-track kind prefix. Without the `^dur_` arm, a duration kind falls
# through to make_occ_run_file() and silently yields an OCCURRENCE path -- which
# exists, so the postprocessor would load the wrong fit rather than fail.
expect_true(
  identical(
    make_run_file(base_opt, "dur_fit"),
    make_duration_run_file(base_opt, "dur_fit")
  ),
  info = "make_run_file() routes dur_* kinds to make_duration_run_file()"
)
expect_true(
  all(vapply(
    c("dur_re_stats", "dur_coef_summary", "dur_loo", "dur_pp_check"),
    function(k) {
      identical(make_run_file(base_opt, k), make_duration_run_file(base_opt, k))
    },
    logical(1)
  )),
  info = "... for every duration kind, not just dur_fit"
)

# ---------------------------------------------------------------------------
# 2. Every kind is distinct
# ---------------------------------------------------------------------------
cat("\n-- kinds\n")

kinds <- c(
  "dur_fit",
  "dur_re_stats",
  "dur_coef_summary",
  "dur_loo",
  "dur_pp_check"
)
paths <- vapply(kinds, function(k) nm(base_opt, k), character(1))
expect_true(
  length(unique(paths)) == length(kinds),
  info = "the five artefact kinds resolve to five distinct filenames"
)
expect_true(
  all(mapply(
    function(k, f) grepl(sub("^dur_", "", k), f, fixed = TRUE),
    kinds,
    paths
  )),
  info = "each filename contains its own kind label"
)

# ---------------------------------------------------------------------------
# 3. Load-bearing fields separate
# ---------------------------------------------------------------------------
# Each entry is a config that differs from the default in exactly one field.
# None may collide with the default, or with each other.
# The fields that MUST separate: baseline, country/group scope, backend, kind,
# both baseline hazards, admin_level, the ENSO lag, and (specific to this
# track) `mso_breaks`, because load_duration_data() rebuilds `mso_band` from
# config at every load, so the band set is a property of the FIT and not of
# the prepared panel. (On the size track a legacy- and a crosswalk-built
# mean_rate table could collide on one filename; see
# .size_estimand_path_token() in paths.R.)
cat("\n-- separation\n")

variants <- list(
  baseline = mk_opt(baseline = "1980_2009"),
  country = mk_opt(country = "ETH"),
  grouped = mk_opt(
    grouping = list(
      enable = TRUE,
      source = "enso_grouping",
      group = "enso_east"
    )
  ),
  basehaz_duration = mk_opt(basehaz_duration = "ms"),
  basehaz_none = mk_opt(basehaz_duration = "none"),
  basehaz_poisson = mk_opt(basehaz_poisson = "seasonal"),
  mso_breaks = mk_opt(mso_breaks = c(1, 2, 3, 4, Inf)),
  admin_level = mk_opt(admin_level = "ADM2"),
  admin_pooled = mk_opt(admin_level = "ADM1-ADM2"),
  adm2_intercept = mk_opt(random_effects = list(re_adm2_intercept = TRUE)),
  leaf_adm2 = mk_opt(random_effects = list(re_adm2_leaf_scope = "adm2_only")),
  enso = mk_opt(covariates = list(enso = TRUE))
)
for (v in names(variants)) {
  expect_true(
    !identical(nm(variants[[v]]), nm(base_opt)),
    info = sprintf("changing `%s` alone changes the filename", v)
  )
}
all_names <- c(nm(base_opt), vapply(variants, nm, character(1)))
expect_true(
  length(unique(all_names)) == length(all_names),
  info = "no two single-field variants collide with each other"
)

# The one that is specific to this track and easiest to forget. Called out
# separately so a regression names itself rather than hiding in the loop above.
expect_true(
  grepl("_mso-1-2-3-4_", nm(variants$mso_breaks)),
  info = "a non-default mso break set is encoded as _mso-<edges> (finite edges only)"
)
expect_true(
  !grepl("_mso-", nm(base_opt)),
  info = "the DEFAULT break set earns no token, so existing artefact names are stable"
)

# Same for the second baseline hazard: `none` is the default and must stay inert.
expect_true(
  !grepl("_bhp-", nm(base_opt)) &&
    grepl("_bhp-seasonal_", nm(variants$basehaz_poisson)),
  info = "basehaz_poisson tokenises only when it is not `none`"
)

# ADM1-ADM2 rows + ADM2 leaf (monthly's tokens, monthly's order); the defaults
# (re_adm2_intercept FALSE, leaf scope all) earn no token.
expect_true(
  grepl(
    "_adm-ADM1-ADM2_adm2i_leaf-adm2",
    nm(mk_opt(
      admin_level = "ADM1-ADM2",
      random_effects = list(
        re_adm2_intercept = TRUE,
        re_adm2_leaf_scope = "adm2_only"
      )
    ))
  ) &&
    !grepl("_adm2i|_leaf-", nm(base_opt)) &&
    identical(
      nm(mk_opt(
        random_effects = list(
          re_adm2_intercept = FALSE,
          re_adm2_leaf_scope = "all"
        )
      )),
      nm(base_opt)
    ),
  info = "ADM2 intercept / leaf tokenise only when switched on (_adm-ADM1-ADM2_adm2i_leaf-adm2)"
)

# Grouping mode replaces the country token rather than appending to it -- the
# grouped simulator discovers fits by the `grp-<source>-<group>` key.
expect_true(
  grepl("_grp-enso_grouping-enso_east_", nm(variants$grouped)) &&
    !grepl("ctry-", nm(variants$grouped)),
  info = "grouping mode swaps ctry-<...> for grp-<source>-<group>"
)

# ---------------------------------------------------------------------------
# 4. Determinism
# ---------------------------------------------------------------------------
cat("\n-- determinism\n")

expect_true(
  identical(nm(mk_opt()), nm(mk_opt())),
  info = "the same config resolves to the same path on repeated calls"
)
expect_true(
  identical(nm(mk_opt(mso_breaks = list(1, 2, 3, 4, 6, 9, Inf))), nm(base_opt)),
  info = "YAML list-of-scalars mso_breaks resolves identically to the numeric vector"
)

test_done()
