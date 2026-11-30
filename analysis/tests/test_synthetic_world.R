# test_synthetic_world.R — SOFT: the synthetic world feeds the real 00 -> 03
#   steps.
#
# Usage:
#   Rscript analysis/tests/test_synthetic_world.R
#
# Details:
#   Run from the repository root; skipped by run_all.R under --quick. Builds a
#   sandbox in a temp dir and runs the data phase of
#   analysis/bash/tools/run_synthetic_pipeline.sh (00_ingest_synthetic.R, the
#   real 00 ingest, 01, 02 population / crosswalk / climate and every 03 panel;
#   ~2 min, no fit, no network), then checks with the pipeline's own readers.

source("analysis/tests/helpers.R")
for (p in c("taxdat", "sf", "arrow", "terra", "giscoR", "OutbreakExtractR")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    test_skip(sprintf("package %s not installed", p))
  }
}

repo <- getwd()
sandbox <- file.path(tempdir(), "synthetic_world_test")
unlink(sandbox, recursive = TRUE)
cat("# synthetic world: data phase in", sandbox, "\n")
st <- system2(
  "bash",
  c(
    "analysis/bash/tools/run_synthetic_pipeline.sh",
    "--sandbox",
    sandbox,
    "--until",
    "data",
    "--cores",
    "2"
  ),
  stdout = TRUE,
  stderr = TRUE
)
cat(paste(st, collapse = "\n"), "\n")
expect_true(
  is.null(attr(st, "status")),
  info = "run_synthetic_pipeline.sh --until data exits 0"
)
if (!is.null(attr(st, "status"))) {
  fail("run_synthetic_pipeline.sh --until data failed")
}

setwd(sandbox)
Sys.setenv(
  CHOLERA_OUTBREAK_DATA_DIR = file.path(
    sandbox,
    "secure",
    "cholera_outbreak_data"
  )
)
suppressPackageStartupMessages({
  library(dplyr)
})
for (m in c("base", "gid", "paths", "provenance", "national_zero")) {
  source(file.path("analysis/utils", paste0(m, ".R")))
}

# [1] no real country --------------------------------------------------------
# [1] no real country: every ISO3 in the database, GADM, WHO and seasonality
#     files is a synthetic XA? code, and no real country name appears.
cat("\n[1] only synthetic countries\n")
reg <- synthetic_countries()
e <- new.env()
utils::data("gisco_countrycode", package = "giscoR", envir = e)
real_iso3 <- e$gisco_countrycode$ISO3_CODE
real_names <- tolower(e$gisco_countrycode$cldr.short.en)
db <- read.csv(
  file.path(default_outbreak_data_dir(), "combined_outbreaks_cholera.csv"),
  stringsAsFactors = FALSE
)
iso_db <- unique(db$country_iso3)
gadm1 <- sf::st_drop_geometry(sf::st_read(
  "data/geodata/gadm_valid.gpkg",
  layer = "ADM_1",
  quiet = TRUE
))
who <- readRDS("data/who_annual_report_africa/who_annual_report_africa.rds")
seas <- read.csv("data/best_seasonality_estimates.csv")
all_iso <- unique(c(iso_db, gadm1$GID_0, who$iso3, seas$country))
expect_true(
  all(all_iso %in% reg$iso3) && !any(all_iso %in% real_iso3),
  info = sprintf(
    "every ISO3 is synthetic (%s)",
    paste(all_iso, collapse = ", ")
  )
)
tokens <- unique(tolower(unlist(strsplit(
  c(db$location, gadm1$NAME_1, gadm1$COUNTRY),
  "[: ]+"
))))
expect_true(
  !any(tokens %in% real_names[nchar(real_names) > 3]),
  info = "no real country name in locations or GADM names"
)

# [2] national-zero stamp ----------------------------------------------------
# [2] the national-zero months carry the r3 rule digest 03 checks.
cat("\n[2] national-zero months\n")
nz <- make_national_zero_months_file(60L, "r3")
stamp <- read_prep_policy_stamp(nz)
expect_true(
  file.exists(nz) &&
    identical(stamp$rule, "r3") &&
    identical(
      stamp$rule_params_digest,
      national_zero_rule_digest(national_zero_rule_params("r3"))
    ),
  info = "national_zero_months_t60_r3 carries the r3 rule digest"
)

# [3] one episode definition -------------------------------------------------
# [3] the occurrence, duration and monthly panels and the simulator panel are
#     gid_season panels of one episode definition (sim_episode_check).
cat("\n[3] episode stamps\n")
panel <- function(rx) {
  f <- list.files("generated_data", rx, full.names = TRUE)
  f[!grepl("policy|meta|csv$", f)][1]
}
preps <- list(
  occ = panel(
    "^outbreaks_survival_data_base-1990_2019_ep-gs_nz60-r3_ae_a1c\\.rds$"
  ),
  dur = panel("^outbreaks_duration_data_base-1990_2019_ep-gs.*\\.rds$"),
  mon = panel("^outbreaks_monthly_data_base-1990_2019_ep-gs.*\\.rds$"),
  sim = panel("^sim_climate_panel_base-1990_2019_ep-gs\\.rds$")
)
expect_true(
  all(vapply(preps, function(p) !is.na(p) && file.exists(p), TRUE)),
  info = sprintf(
    "the four gid_season panels exist (%s)",
    paste(basename(unlist(preps)), collapse = ", ")
  )
)
ok <- tryCatch(
  {
    sim_episode_check(preps = preps, episode_key = "gid_season")
    TRUE
  },
  error = function(e) {
    cat("  ", conditionMessage(e), "\n")
    FALSE
  }
)
expect_true(
  ok,
  info = "sim_episode_check(): the panels share one gid_season episode definition"
)

# [4] occurrence panel -------------------------------------------------------
# [4] the occurrence panel: both synthetic groups and all four countries, no NA
#     AFRO_region (the synthetic fill), the deployed contagion column of the
#     synthetic partition without NA, onsets present.
cat("\n[4] occurrence panel\n")
occ <- readRDS(preps$occ)
expect_true(
  setequal(unique(as.character(occ$country)), reg$iso3),
  info = "all four synthetic countries"
)
expect_true(!anyNA(occ$AFRO_region), info = "AFRO_region filled for every row")
nbr <- nbr_covariate_name(500L, "rownorm", "registry", "hmm_clusters_synth")
expect_true(
  nbr %in% names(occ) && !anyNA(occ[[nbr]]),
  info = sprintf("%s present, no NA", nbr)
)
expect_true(
  sum(occ$outbreak, na.rm = TRUE) > 50,
  info = sprintf(
    "onsets in the panel (%d)",
    as.integer(sum(occ$outbreak, na.rm = TRUE))
  )
)

# [5] simulator panel climate ------------------------------------------------
# [5] the simulator panel has no NA climate in the fit window.
cat("\n[5] simulator panel climate\n")
sp <- readRDS(preps$sim)
win <- sp$t_start >= as.Date("2010-01-01") & sp$t_start <= as.Date("2024-12-01")
cl <- intersect(
  c("mean_precip", "dev_precip", "mean_temp_daymean", "dev_temp_daymean"),
  names(sp)
)
expect_true(
  length(cl) == 4L && !anyNA(sp[win, cl]),
  info = "no NA climate in 2010-2024"
)

# [6] no download ------------------------------------------------------------
# [6] nothing was downloaded (ENSO caches are the synthetic ones).
cat("\n[6] offline\n")
meta <- yaml::read_yaml("generated_data/enso_oni_download_meta.yml")
expect_true(
  grepl("synthetic", meta$url %||% ""),
  info = "the ONI cache is still the synthetic one"
)

setwd(repo)

test_done()
