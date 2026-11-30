# test_deploy_episode_key.R — HARD: `deploy.episodes.key`, the rollout's single
#   declaration of the cross-track episode definition.
#
# Usage:
#   Rscript analysis/tests/test_deploy_episode_key.R
#
# Details:
#   The deploy tool threads deploy.episodes.key into (i) the fit collector,
#   which refuses per-lag configs / fits / prep artefacts of another key and
#   never prunes another episode definition's fits, (ii) the smoothing stage,
#   which refuses a historical template declaring another key, and (iii) the
#   forecast / hindcast generators, which write the key into every generated
#   config (apply_episode_key_to_sim_config()) and pre-flight the prep
#   artefacts it will read (preflight_sim_episode_inputs()). The default
#   `lp_season` must leave every generated config byte-identical.

suppressPackageStartupMessages({
  library(dplyr)
})

source("analysis/utils/deploy_core.R") # sources config/base/paths/provenance/loo_lags

source("analysis/tests/helpers.R")
throws <- function(expr, pattern = NULL) {
  r <- tryCatch(
    {
      force(expr)
      NULL
    },
    error = function(e) conditionMessage(e)
  )
  !is.null(r) && (is.null(pattern) || grepl(pattern, r))
}

cat("# deploy.episodes.key\n")

# Pure synthetic. No fits, no MCMC, no data/.
cat("\n[1] schema default\n")
expect_true(
  identical(get_default_options()$deploy$episodes$key, "lp_season"),
  info = "get_default_options()$deploy$episodes$key == 'lp_season'"
)
td <- tempfile("dep")
dir.create(td)
dy <- file.path(td, "d.yml")
yaml::write_yaml(list(deploy = list(fits = list(dest = "x"))), dy)
expect_true(
  identical(load_deploy_config(dy)$episodes$key, "lp_season"),
  info = "a deploy YAML without `episodes` inherits lp_season"
)
yaml::write_yaml(list(deploy = list(episodes = list(key = "gid_season"))), dy)
expect_true(
  identical(load_deploy_config(dy)$episodes$key, "gid_season"),
  info = "a deploy YAML can declare gid_season"
)

cat("\n[2] apply_episode_key_to_sim_config()\n")
tpl <- list(baseline = "1990_2019", simulator = list(run_tag = "t"))
expect_true(
  identical(apply_episode_key_to_sim_config(tpl, ""), tpl) &&
    identical(apply_episode_key_to_sim_config(tpl, NULL), tpl),
  info = "no key (standalone CLI) -> template untouched"
)
expect_true(
  identical(apply_episode_key_to_sim_config(tpl, "lp_season"), tpl),
  info = "lp_season on a template without `episodes` -> byte-identical config"
)
g <- apply_episode_key_to_sim_config(tpl, "gid_season")
expect_true(
  identical(g$episodes, list(key = "gid_season")),
  info = "gid_season is written"
)
tpl_gs <- c(tpl, list(episodes = list(key = "gid_season")))
expect_true(
  throws(
    apply_episode_key_to_sim_config(tpl_gs, "lp_season", "t"),
    "template declares"
  ),
  info = "template declaring another key -> error"
)
expect_true(
  identical(apply_episode_key_to_sim_config(tpl_gs, "gid_season"), tpl_gs),
  info = "template already agreeing -> unchanged"
)
expect_true(
  throws(apply_episode_key_to_sim_config(tpl, "gid")),
  info = "unknown key -> error"
)

cat("\n[3] preflight_sim_episode_inputs()\n")
mk <- function(nm, key = NULL, digest = NA_character_) {
  p <- file.path(td, nm)
  saveRDS(1, p)
  if (!is.null(key)) {
    persist_prep_policy_stamp(
      p,
      prep_policy_stamp(
        "crosswalk",
        "drop_collapse",
        .9,
        "derived",
        episode_key = key,
        episode_digest = digest
      )
    )
  }
  p
}
panel_lp <- mk("panel_lp.rds")
size_lp <- mk("size_lp.rds")
surv_lp <- mk("surv_lp.rds")
panel_gs <- mk("panel_gs.rds", "gid_season", "abc")
size_gs <- mk("size_gs.rds", "gid_season", "abc")
surv_gs <- mk("surv_gs.rds", "gid_season", "abc")
size_gs2 <- mk("size_gs2.rds", "gid_season", "zzz")
cfg <- function(panel, size, key = NULL) {
  c(
    list(
      baseline = "1990_2019",
      simulator = list(
        climate_panel = panel,
        location_frame = list(size_data_path = size)
      )
    ),
    if (!is.null(key)) list(episodes = list(key = key))
  )
}
expect_true(
  !throws(preflight_sim_episode_inputs(
    cfg(panel_lp, size_lp),
    surv_path = surv_lp
  )),
  info = "historical config + unstamped artefacts -> silent"
)
expect_true(
  !throws(preflight_sim_episode_inputs(
    cfg(panel_gs, size_gs, "gid_season"),
    surv_path = surv_gs
  )),
  info = "gid_season config + gid_season artefacts sharing a digest -> passes"
)
expect_true(
  throws(
    preflight_sim_episode_inputs(
      cfg(panel_lp, size_gs, "gid_season"),
      surv_path = surv_gs
    ),
    "climate_panel"
  ),
  info = "gid_season config + an unrebuilt climate panel -> error naming it"
)
expect_true(
  throws(preflight_sim_episode_inputs(
    cfg(panel_gs, size_gs2, "gid_season"),
    surv_path = surv_gs
  )),
  info = "digest mismatch between the size frame and the panels -> error"
)
expect_true(
  throws(preflight_sim_episode_inputs(
    cfg(panel_gs, size_gs, NULL),
    surv_path = surv_gs
  )),
  info = "historical config pointed at gid_season artefacts -> error"
)

cat("\n[4] the fit collector never prunes the other episode definition\n")
files <- c(
  "outbreaks_survival_poisson_fit_base-1990_2019_grp-enso_grouping-enso_east_sl5.rds",
  "outbreaks_survival_poisson_fit_base-1990_2019_grp-enso_grouping-enso_east_sl5_ep-gs.rds"
)
expect_true(
  identical(.deploy_foreign_episode_artefacts(files, "lp_season"), files[2]),
  info = "lp_season deploy: the _ep-gs fit is foreign"
)
expect_true(
  identical(.deploy_foreign_episode_artefacts(files, "gid_season"), files[1]),
  info = "gid_season deploy: the untokenised fit is foreign"
)

test_done()
