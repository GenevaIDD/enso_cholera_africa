# test_deploy_config_coverage.R — HARD: every shipped deploy config restates
#   the whole `deploy:` default block.
#
# Usage:
#   Rscript analysis/tests/test_deploy_config_coverage.R
#
# Details:
#   The `deploy:` block is the authoritative record of a production
#   deployment's decisions (fit batches, contagion naming, templates, forecast
#   and hindcast outdirs and manifests, the hindcast launch grid). Mirrors the
#   results contract (test_results_config_coverage.R). Checks leaf-path parity
#   with the defaults [1], zero default fills [2], the run tag [3], recursive
#   merge [4] and the season-end keys [5]. Pure config resolution: no fit, no
#   data, no network.

suppressPackageStartupMessages({
  library(yaml)
})

source("analysis/utils/base.R") # %||%, used by paths.R
source("analysis/utils/config.R")
source("analysis/utils/paths.R") # make_deploy_run_file()

source("analysis/tests/helpers.R")

# Every shipped deploy config is guarded (prod_run, synth_run1, ...): sections
# [1]/[2] loop over the whole directory so a new deploy rollout cannot drift out
# of sync with the defaults. Section [3]'s stem assertions stay pinned to
# prod_run.yml.
CONFIG_PATHS <- sort(list.files(
  "analysis/configs/deploy",
  pattern = "\\.yml$",
  full.names = TRUE
))
CONFIG_PATH <- "analysis/configs/deploy/prod_run.yml"

# Every leaf path of a nested list, as dot-separated strings (a character
# vector, an unnamed list and an empty mapping each stay one leaf).
leaf_paths <- config_leaf_paths # config.R

# deploy.sim.<arm> is a free-form overlay of dotted template leaves
# (--stage gen_templates): its four arm keys are required, its contents are
# opaque. Collapse every sim.<arm>.* path to sim.<arm> on both sides, the same
# way test_config_defaults_parity.R::drop_deploy() treats the deploy subtree.
collapse_opaque <- function(p) {
  unique(sub(
    "^(sim\\.(shared|historical|forecast|counterfactual))(\\..*)?$",
    "\\1",
    p
  ))
}

defaults <- get_default_options()

# The two failure modes:
#   1. The shipped deploy config drifts out of sync with the defaults: a key
#      added to get_default_options()$deploy but never restated in a deploy YAML
#      would be silently supplied from config_defaults.yml, so reading the YAML
#      would no longer tell you the whole deployment decision set. The reverse
#      (an orphan key) means a decision nobody consumes.
#   2. The deploy provenance manifest path stops tracking the config it was
#      derived from.
cat("# prod_run deploy config coverage\n")
cat(sprintf(
  "# guarding %d deploy config(s): %s\n",
  length(CONFIG_PATHS),
  paste(basename(CONFIG_PATHS), collapse = ", ")
))

expect_true(
  !is.null(defaults$deploy),
  info = "get_default_options() has a deploy block"
)
expect_true(
  length(CONFIG_PATHS) >= 1L,
  info = "at least one analysis/configs/deploy/*.yml exists"
)

for (cfg_path in CONFIG_PATHS) {
  cfg_name <- basename(cfg_path)
  shipped <- yaml::read_yaml(cfg_path)

  # --- 1. Leaf-path parity, both directions ----------------------------------
  cat(sprintf("\n[1] defaults <-> %s leaf-path parity\n", cfg_name))

  expect_true(
    !is.null(shipped$deploy),
    info = sprintf("%s has a deploy block", cfg_name)
  )

  def_leaves <- sort(collapse_opaque(leaf_paths(defaults$deploy)))
  ship_leaves <- sort(collapse_opaque(leaf_paths(shipped$deploy)))

  missing <- setdiff(def_leaves, ship_leaves)
  orphan <- setdiff(ship_leaves, def_leaves)

  expect_true(
    length(missing) == 0L,
    info = sprintf(
      "%s restates every default key (missing: %s)",
      cfg_name,
      if (length(missing)) paste(missing, collapse = ", ") else "none"
    )
  )
  expect_true(
    length(orphan) == 0L,
    info = sprintf(
      "%s has no orphan key (orphan: %s)",
      cfg_name,
      if (length(orphan)) paste(orphan, collapse = ", ") else "none"
    )
  )
  expect_true(
    setequal(names(defaults$deploy), names(shipped$deploy)),
    info = sprintf(
      "%s: same sub-blocks (defaults: %s | shipped: %s)",
      cfg_name,
      paste(sort(names(defaults$deploy)), collapse = ","),
      paste(sort(names(shipped$deploy)), collapse = ",")
    )
  )
  # YAML 1.1 trap: a bare off / on / yes / no reads as a
  # logical, so a string-valued default leaf restated unquoted (e.g.
  # convergence.action: off) arrives as FALSE. Every leaf whose default is a
  # single string must be shipped as a string.
  str_leaves <- Filter(
    function(p) {
      v <- config_get_leaf(defaults$deploy, p)
      is.character(v) && length(v) == 1L
    },
    setdiff(
      def_leaves,
      c("sim.shared", "sim.historical", "sim.forecast", "sim.counterfactual")
    )
  )
  bad_type <- Filter(
    function(p) is.logical(config_get_leaf(shipped$deploy, p)),
    str_leaves
  )
  expect_true(
    length(bad_type) == 0L,
    info = sprintf(
      "%s: no string-valued key shipped as a YAML boolean (bare off/on/yes/no: %s)",
      cfg_name,
      if (length(bad_type)) paste(bad_type, collapse = ", ") else "none"
    )
  )

  # --- 2. config is self-contained -------------------------------------------
  cat(sprintf("\n[2] resolving %s performs zero default fills\n", cfg_name))

  opt <- make_options_from_config(
    option_list = list(),
    cli_argv = c("--config", cfg_path)
  )

  expect_true(
    identical(opt$deploy, shipped$deploy),
    info = sprintf(
      "%s: resolved opt$deploy is identical to the raw YAML (nothing filled in)",
      cfg_name
    )
  )
  expect_true(
    is.null(opt$occurrence) && is.null(opt$size),
    info = sprintf(
      "%s: no model block is materialised (detected_model is NULL for a deploy config)",
      cfg_name
    )
  )
}

# --- 3. make_deploy_run_file() tracks the config stem ---------------------------
cat("\n[3] make_deploy_run_file() derives the run tag from the config stem\n")

# Re-resolve against the pinned prod_run config (the loop above leaves `opt` at the
# last config). The run tag is derived from config_path's stem, not opt's content.
opt <- make_options_from_config(
  option_list = list(),
  cli_argv = c("--config", CONFIG_PATH)
)

run_dir <- make_deploy_run_file(opt, "deploy", config_path = CONFIG_PATH)
manifest <- make_deploy_run_file(
  opt,
  "deploy_manifest",
  config_path = CONFIG_PATH
)

expect_true(
  grepl("^generated_data/+deploy/prod_run/?$", run_dir),
  info = sprintf(
    "deploy run dir lands at <outdir>/deploy/<config run tag> (got %s)",
    run_dir
  )
)
expect_true(
  grepl("^generated_data/+deploy/prod_run/deploy_manifest\\.qs$", manifest),
  info = sprintf(
    "deploy manifest is deploy_manifest.qs under the run dir (got %s)",
    manifest
  )
)

other <- make_deploy_run_file(
  opt,
  "deploy_manifest",
  config_path = "analysis/configs/deploy/synth_run1.yml"
)
expect_true(
  !identical(other, manifest),
  info = "a different config stem changes the deploy manifest path"
)

# --- 4. Registry entry merges recursively ------------------------------------
cat("\n[4] deploy is registered as a recursive, always-filled block\n")

expect_true(
  identical(.CONFIG_TOPLEVEL_BLOCKS$deploy$merge, "recursive"),
  info = "deploy merges recursively (the block is >=2 levels deep)"
)
expect_true(
  identical(.CONFIG_TOPLEVEL_BLOCKS$deploy$fill_when_absent, TRUE),
  info = "deploy is materialised even when a config omits it"
)

tmp <- tempfile(fileext = ".yml")
on.exit(unlink(tmp), add = TRUE)
writeLines(c("deploy:", "  contagion:", "    rho_km: 999"), tmp)
opt_min <- make_options_from_config(
  option_list = list(),
  cli_argv = c("--config", tmp)
)

expect_true(
  identical(opt_min$deploy$contagion$rho_km, 999L) ||
    identical(opt_min$deploy$contagion$rho_km, 999),
  info = "explicit nested deploy.contagion.rho_km overrides the default"
)
expect_true(
  identical(opt_min$deploy$contagion$scale, defaults$deploy$contagion$scale),
  info = "untouched nested sibling deploy.contagion.scale still fills (.merge_recursive ran at depth 2)"
)
expect_true(
  identical(opt_min$deploy$fits, defaults$deploy$fits),
  info = "untouched sibling sub-block deploy.fits still fills"
)

# --- 5. Season-end keys reach the generators ----------------------------------
# hindcast.season_end, season_min_window_months, event_attribution.season_end
# and event_attribution.n_replicates reach the generator opts.
cat(
  "\n[5] deploy_prod_run.R .hindcast_opt() / .event_opt() pass the season-end keys\n"
)

source("analysis/utils/deploy_core.R") # load_deploy_config()
# The two builders are lifted out of the CLI script (it parses argv at top
# level) and evaluated against a deploy block, as the script does.
dpr <- parse("analysis/utils/deploy_prod_run.R", keep.source = FALSE)
fn_env <- new.env(parent = globalenv())
for (e in dpr) {
  if (
    is.call(e) &&
      identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in%
        c(".hindcast_opt", ".event_opt", ".deploy_nbr_partition_source")
  ) {
    eval(e, fn_env)
  }
}
opts_for <- function(cfg_path) {
  fn_env$DEP <- load_deploy_config(cfg_path)
  fn_env$CONFIG_PATH <- cfg_path
  fn_env$opt <- list(outdir = "generated_data/")
  ev <- if (nzchar(as.character(fn_env$DEP$event_attribution$events %||% ""))) {
    fn_env$.event_opt()
  } else {
    NULL
  }
  list(h = fn_env$.hindcast_opt(), e = ev)
}
# Fixtures: prod_run.yml with the keys a case needs edited, written to a temp
# file (the generators read nothing but the deploy block).
td5 <- tempfile("dep5")
dir.create(td5)
deploy_fixture <- function(name, edit) {
  y <- yaml::read_yaml(CONFIG_PATH)
  y$deploy <- edit(y$deploy)
  p <- file.path(td5, paste0(name, ".yml"))
  yaml::write_yaml(y, p)
  p
}
op <- opts_for(CONFIG_PATH)
expect_true(
  identical(op$h$season_end, "by_country_from_panel") &&
    identical(op$h$season_min_window_months, 6L),
  info = "season_end by_country_from_panel: hindcast generator gets it, min window 6"
)
expect_true(
  identical(op$e$season_end, "by_country_from_panel") &&
    identical(op$e$season_min_window_months, 6L),
  info = "season_end by_country_from_panel: event generator inherits the hindcast's (event_attribution.season_end \"\")"
)
p_grp <- deploy_fixture("by_group", function(d) {
  d$hindcast$season_end <- "by_group"
  d$event_attribution$season_end <- ""
  d
})
og <- opts_for(p_grp)
expect_true(
  identical(og$h$season_end, "by_group") &&
    identical(og$e$season_end, "by_group"),
  info = "season_end by_group: by_group for both generators"
)
p5 <- deploy_fixture("by_group_event_override", function(d) {
  d$hindcast$season_end <- "by_group"
  d$event_attribution$season_end <- "by_country_from_panel"
  d
})
o5 <- opts_for(p5)
expect_true(
  identical(o5$h$season_end, "by_group") &&
    identical(o5$e$season_end, "by_country_from_panel"),
  info = "an explicit event_attribution.season_end wins over the hindcast's"
)
expect_true(
  identical(defaults$deploy$hindcast[["season_end"]], "by_group") &&
    identical(defaults$deploy$hindcast$season_min_window_months, 6L) &&
    identical(defaults$deploy$event_attribution[["season_end"]], ""),
  info = "defaults: hindcast.season_end by_group, season_min_window_months 6, event_attribution.season_end \"\""
)
p0 <- deploy_fixture("event_reps_template", function(d) {
  d$event_attribution$n_replicates <- 0L
  d
})
o0 <- opts_for(p0)
expect_true(
  identical(op$e$n_replicates, 10000L) &&
    identical(o0$e$n_replicates, 0L) &&
    identical(defaults$deploy$event_attribution$n_replicates, 0L),
  info = "event_attribution.n_replicates reaches the event generator (10000 = 100 x 100; 0 = template's; default 0)"
)

test_done()
