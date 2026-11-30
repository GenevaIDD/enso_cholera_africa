# test_event_attribution_configs.R — HARD: the past-ENSO-event attribution
#   generator and its registry.
#
# Usage:
#   Rscript analysis/tests/test_event_attribution_configs.R
#
# Details:
#   Covers analysis/utils/make_event_attribution_configs.R and
#   analysis/configs/enso_events_v2.yml. Quick-safe: pure helpers, no fit, no
#   simulation. Section [2] is skipped when generated_data/enso_oni_cache.rds
#   is absent; the by_country_from_panel generator run is
#   test_deployed_lag_horizon.R [9].

suppressPackageStartupMessages({
  library(yaml)
  library(lubridate)
})
source("analysis/utils/make_event_attribution_configs.R")

source("analysis/tests/helpers.R")

REG <- "analysis/configs/enso_events_v2.yml"
cat("# event attribution configs\n")

# --- 1. registry -------------------------------------------------------------
# Every registry event loads and validates (annual relaunch = +12 months).
cat("\n[1] registry\n")
ids <- setdiff(names(yaml::read_yaml(REG)$events), "lanina_2020_23") # the single-winter events
ev <- load_enso_events(REG, ids)
expect_true(
  length(ev) == 5L,
  info = sprintf("five events load (%s)", paste(ids, collapse = ", "))
)
expect_true(
  all(vapply(ev, function(e) e$launch < e$peak, logical(1))),
  info = "every launch precedes its peak"
)
expect_true(
  ev$lanina_2022$launch == ev$lanina_2021$launch %m+% months(12L),
  info = "lanina_2022 relaunches 12 months after lanina_2021"
)
bad_reg <- tempfile(fileext = ".yml")
yaml::write_yaml(
  list(
    events = list(
      x = list(
        phase = "lanina",
        peak = "2022-10-01",
        launch = "2022-07-01",
        peak_season_year = 2022L,
        launch_rule = "annual",
        relaunch_of = "y"
      ),
      y = list(
        phase = "lanina",
        peak = "2021-11-01",
        launch = "2021-08-01",
        peak_season_year = 2021L
      )
    )
  ),
  bad_reg
)
expect_true(
  inherits(try(load_enso_events(bad_reg, "x"), silent = TRUE), "try-error"),
  info = "an annual launch that is not relaunch_of + 12 months is refused"
)
expect_true(
  inherits(
    try(load_enso_events(REG, "elnino_1997"), silent = TRUE),
    "try-error"
  ),
  info = "an unknown event id is refused"
)
expect_true(
  inherits(try(load_enso_events(REG, ""), silent = TRUE), "try-error"),
  info = "an empty selection is refused"
)

# --- 2. crossing rule on the cached ONI -------------------------------------
# The crossing-rule launches equal utils/enso.R::enso_event_launch() on the
# cached ONI.
cat("\n[2] crossing-rule launches vs the ONI cache\n")
oni_cache <- "generated_data/enso_oni_cache.rds"
if (file.exists(oni_cache)) {
  oni <- as.data.frame(fetch_enso_index(
    "oni",
    cache_dir = "generated_data/",
    refresh = FALSE
  ))
  oni$date <- as.Date(oni$date)
  for (e in ev) {
    if (identical(e$launch_rule, "crossing")) {
      got <- enso_event_launch(oni, e$peak, e$phase)
      expect_true(
        got == e$launch,
        info = sprintf(
          "%s: registry launch %s == enso_event_launch() %s",
          e$id,
          e$launch,
          got
        )
      )
    }
  }
  # The annual event: the crossing rule names the earlier year's launch.
  expect_true(
    enso_event_launch(oni, ev$lanina_2022$peak, "lanina") ==
      ev$lanina_2021$launch,
    info = "lanina_2022: the crossing rule falls back to lanina_2021's launch (why it is annual)"
  )
} else {
  cat("  (skipped: no ONI cache)\n")
}
syn <- data.frame(
  date = seq(as.Date("2020-01-01"), by = "month", length.out = 8),
  enso_index = c(0.1, 0.6, 0.2, 0.4, 0.55, 0.9, 1.2, 0.7)
)
expect_true(
  enso_event_launch(syn, "2020-07-01", "elnino") == as.Date("2020-04-01"),
  info = "enso_event_launch(): the month before the last unbroken run into the peak"
)
expect_true(
  inherits(
    try(enso_event_launch(syn, "2020-03-01", "elnino"), silent = TRUE),
    "try-error"
  ),
  info = "enso_event_launch(): a peak outside the phase is refused"
)

# --- 3. windows --------------------------------------------------------------
# event_group_window(): season containing the peak, + max positive lag.
cat("\n[3] event_group_window()\n")
w <- event_group_window(
  "2014-09-01",
  "2015-12-01",
  7L,
  c(occ = 0L, dur = -1L, mon = 2L)
)
expect_true(
  w$season_end == as.Date("2016-07-01") &&
    w$horizon_end == as.Date("2016-09-01") &&
    w$max_lag == 2L,
  info = "El Nino peak Dec 2015, season end July: 2016-07 + max lag 2 = 2016-09"
)
w <- event_group_window("2020-08-01", "2020-11-01", 11L, c(-6L, -4L, -8L))
expect_true(
  w$season_end == as.Date("2020-11-01") &&
    w$horizon_end == as.Date("2020-11-01") &&
    w$max_lag == 0L,
  info = "season end on the peak month counts; all-lead groups add nothing"
)
w <- event_group_window("2014-09-01", "2015-12-01", 9L, c(10L, 7L, 10L))
expect_true(
  w$horizon_end == as.Date("2017-07-01"),
  info = "Horn: 2016-09 + 10 = 2017-07"
)
expect_true(
  inherits(
    try(event_group_window("2020-08-01", "2020-11-01", 7L, -3L), silent = TRUE),
    "try-error"
  ) ==
    FALSE,
  info = "a season end after the launch is accepted"
)
expect_true(
  inherits(
    try(event_group_window("2021-08-01", "2021-01-01", 4L, 0L), silent = TRUE),
    "try-error"
  ),
  info = "a window ending before the launch is refused"
)

# --- 4. Lenssen trajectory length ------------------------------------------
# event_lenssen_lead_months() covers every panel month + the leads.
cat("\n[4] event_lenssen_lead_months()\n")
expect_true(
  event_lenssen_lead_months("2014-09-01", "2026-08-01", 11L) == 155L,
  info = "2014-09 .. 2026-08 is 144 panel months; + 11 leads = 155 (n_months 156 >= 144 + 11)"
)
expect_true(
  event_lenssen_lead_months("2026-08-01", "2026-08-01", 0L) == 1L,
  info = "one month, no lead"
)

# --- 5. cache status ---------------------------------------------------------
# event_lenssen_status(): absent / horizon / length / season-year / ok.
cat("\n[5] event_lenssen_status()\n")
root <- tempfile("lenssen_events_")
e <- ev$elnino_2015
st <- event_lenssen_status(e, root, 155L, "neutral")
expect_true(!st$ok && grepl("absent", st$reason), info = "absent cache")
d <- make_event_lenssen_dir(root, e$id)
dir.create(d, recursive = TRUE)
saveRDS(list(), make_lenssen_analog_file(d))
meta <- list(
  horizon_start = "2014-09-01",
  lead_months = 155L,
  n_total_analogs = 550L,
  set_definition = list(
    peak_season_year = 2015L,
    counts = list(nina = 0L, neutral = 200L, elnino = 350L)
  )
)
mp <- file.path(d, "lenssen_nino34_analogs_meta.yml")
yaml::write_yaml(meta, mp)
st <- event_lenssen_status(e, root, 155L, "neutral")
expect_true(
  st$ok && st$n_set == 200L,
  info = "matching cache is ready (neutral = 200)"
)
expect_true(
  !event_lenssen_status(e, root, 155L, "nina")$ok,
  info = "an empty analog set is not ready"
)
expect_true(
  !event_lenssen_status(e, root, 160L, "neutral")$ok,
  info = "too-short trajectories are not ready"
)
yaml::write_yaml(
  utils::modifyList(meta, list(horizon_start = "2015-05-01")),
  mp
)
expect_true(
  !event_lenssen_status(e, root, 155L, "neutral")$ok,
  info = "another horizon_start is not ready"
)
yaml::write_yaml(
  utils::modifyList(
    meta,
    list(set_definition = list(peak_season_year = 2014L))
  ),
  mp
)
expect_true(
  !event_lenssen_status(e, root, 155L, "neutral")$ok,
  info = "sets classified at another DJF are not ready"
)
cmd <- event_lenssen_command(e, root, 155L)
expect_true(
  grepl("--horizon_start 2014-09-01", cmd) &&
    grepl("--set_peak_season_year 2015", cmd) &&
    grepl("--lead_months 155", cmd) &&
    grepl("--oni_cache_dir generated_data/", cmd),
  info = "the build command pins launch, peak season year, length and the shared ONI cache"
)

# --- 6. deploy blocks + factual builder ------------------------------------
# The shipped deploy blocks name registry events; patch_hindcast_config() is
# reachable at top level (the factual arm's builder).
cat("\n[6] deploy blocks\n")
for (f in sort(list.files(
  "analysis/configs/deploy",
  "\\.yml$",
  full.names = TRUE
))) {
  ea <- yaml::read_yaml(f)$deploy$event_attribution
  evs <- trimws(strsplit(as.character(ea$events %||% ""), ",")[[1L]])
  evs <- evs[nzchar(evs)]
  # Each deploy's own registry (enso_events_v2.yml by default).
  reg_f <- as.character(ea[["registry"]] %||% REG)
  if (length(evs)) {
    expect_true(
      file.exists(reg_f) &&
        all(evs %in% names(yaml::read_yaml(reg_f)$events)) &&
        nzchar(ea$run_tag_base) &&
        nzchar(ea$config_outdir) &&
        nzchar(ea$manifest),
      info = sprintf(
        "%s: events in its registry (%s) and run-specific outputs set",
        basename(f),
        basename(reg_f)
      )
    )
  }
}
expect_true(
  is.function(patch_hindcast_config),
  info = "patch_hindcast_config() is top level"
)

# --- 7. event_param_draw_mode() ---------------------------------------------
# '' = unchanged; cycle needs max_draws coprime to the smoothing's replicate
# count under uniform handoff (shuffled: any).
cat("\n[7] event_param_draw_mode()\n")
cfg0 <- list(
  simulator = list(
    max_draws = 199L,
    forecast = list(param_draw_mode = "random")
  )
)
expect_true(
  identical(event_param_draw_mode(cfg0, ""), cfg0),
  info = "'' leaves the config unchanged (the default)"
)
expect_true(
  identical(event_param_draw_mode(cfg0, NULL), cfg0),
  info = "NULL leaves the config unchanged"
)
expect_true(
  identical(
    event_param_draw_mode(
      cfg0,
      "cycle",
      100L
    )$simulator$forecast$param_draw_mode,
    "cycle"
  ),
  info = "cycle with max_draws 199 vs 100 smoothing replicates is set"
)
cfg200 <- cfg0
cfg200$simulator$max_draws <- 200L
e200 <- try(event_param_draw_mode(cfg200, "cycle", 100L), silent = TRUE)
expect_true(
  inherits(e200, "try-error") && grepl("e.g. 199", e200),
  info = "cycle with max_draws 200 vs 100 is refused, suggesting 199"
)
expect_true(
  inherits(
    try(event_param_draw_mode(cfg0, "cycle", NA), silent = TRUE),
    "try-error"
  ),
  info = "cycle without the smoothing replicate count is refused"
)
cfg200s <- cfg200
cfg200s$simulator$forecast$handoff_weighting <- "shuffled"
expect_true(
  identical(
    event_param_draw_mode(
      cfg200s,
      "cycle",
      100L
    )$simulator$forecast$param_draw_mode,
    "cycle"
  ) &&
    identical(
      event_param_draw_mode(
        cfg200s,
        "cycle",
        NA
      )$simulator$forecast$param_draw_mode,
      "cycle"
    ),
  info = "shuffled handoff: cycle with max_draws 200 vs 100 is set (no coprime check, no count needed)"
)
cfg200u <- cfg200
cfg200u$simulator$forecast$handoff_weighting <- "uniform"
expect_true(
  inherits(
    try(event_param_draw_mode(cfg200u, "cycle", 100L), silent = TRUE),
    "try-error"
  ),
  info = "explicit uniform handoff: max_draws 200 vs 100 still refused"
)
expect_true(
  inherits(
    try(event_param_draw_mode(cfg0, "sequential"), silent = TRUE),
    "try-error"
  ),
  info = "an unknown mode is refused"
)
expect_true(
  identical(
    event_param_draw_mode(cfg0, "random")$simulator$forecast$param_draw_mode,
    "random"
  ),
  info = "random is accepted without the replicate count"
)

# --- 7b. event_n_replicates() -------------------------------------------------
# 0 / NULL = the template's count; N sets both arms; negative or NA refused;
# CLI default 0.
cat("\n[7b] event_n_replicates()\n")
cfg_n <- list(simulator = list(n_replicates = 9950L))
expect_true(
  identical(event_n_replicates(cfg_n, 0L), cfg_n),
  info = "0 leaves the template's n_replicates (the default)"
)
expect_true(
  identical(event_n_replicates(cfg_n, NULL), cfg_n),
  info = "NULL leaves the template's n_replicates"
)
expect_true(
  identical(event_n_replicates(cfg_n, 5000L)$simulator$n_replicates, 5000L),
  info = "N sets simulator.n_replicates"
)
expect_true(
  inherits(try(event_n_replicates(cfg_n, -1L), silent = TRUE), "try-error"),
  info = "a negative count is refused"
)
expect_true(
  inherits(try(event_n_replicates(cfg_n, NA), silent = TRUE), "try-error"),
  info = "NA is refused"
)
po7 <- optparse::parse_args(
  optparse::OptionParser(option_list = option_list),
  args = character(0)
)
expect_true(
  identical(po7$n_replicates, 0L) &&
    identical(get_default_options()$deploy$event_attribution$n_replicates, 0L),
  info = "CLI --n_replicates default 0 = deploy.event_attribution.n_replicates default"
)

# --- 8. season-end options (per-country season ends) -------------
# Defaults (by_group, 6 months), no partial match on season_end_by_group,
# event_group_window() = event_window_end().
cat("\n[8] --season_end options\n")
po <- optparse::parse_args(
  optparse::OptionParser(option_list = option_list),
  args = character(0)
)
expect_true(
  identical(po$season_end, "by_group") &&
    identical(po$season_min_window_months, 6L),
  info = "CLI defaults: --season_end by_group, --season_min_window_months 6"
)
expect_true(
  is.null(list(season_end_by_group = "enso_east=7")[["season_end"]]),
  info = "a deploy opt without season_end does not partial-match season_end_by_group ([[ ]] read)"
)
w <- event_group_window(
  "2014-09-01",
  "2015-12-01",
  7L,
  c(occ = 0L, dur = -1L, mon = 2L)
)
expect_true(
  identical(w, event_window_end(as.Date("2015-12-01"), 7L, c(0L, -1L, 2L))),
  info = "event_group_window() is season_calendar.R::event_window_end() + the launch check"
)
expect_true(
  grepl(
    "by_country_from_panel",
    paste(
      readLines("analysis/utils/make_event_attribution_configs.R"),
      collapse = "\n"
    )
  ),
  info = "the generator documents by_country_from_panel"
)

test_done()
