# test_enso_continuation_skill.R — HARD: skill by lead of the ENSO
#   continuation (utils/enso_continuation_skill.R).
#
# Usage:
#   Rscript analysis/tests/test_enso_continuation_skill.R
#
# Details:
#   The skill table is written by
#   `03_prepare_enso_continuation_library.R --validate`. Quick, synthetic
#   inputs only (no library file, no ONI cache, no network).

source("analysis/tests/helpers.R")
source("analysis/utils/base.R")
source("analysis/utils/enso.R")
source("analysis/utils/obs_sim_compare.R")
source("analysis/utils/enso_continuation_skill.R")
err_of <- function(expr) {
  tryCatch(
    {
      force(expr)
      NULL
    },
    error = function(e) conditionMessage(e)
  )
}

# --- synthetic observed ONI ----------------------------------------------------
obs_d <- seq(as.Date("1960-01-01"), as.Date("2000-12-01"), by = "month")
set.seed(3)
obs <- as.numeric(stats::arima.sim(list(ar = 0.9), n = length(obs_d), sd = 0.3))
obs_m <- as.integer(format(obs_d, "%m"))
H <- 6L

# A degenerate (all-equal) ensemble and a one-member forecast score |error|;
# the pairwise term lowers a spread ensemble's score.
cat("\n[1] fair CRPS\n")
expect_true(
  isTRUE(all.equal(crps_fair(rep(0.7, 25), -0.4), 1.1)),
  info = "degenerate ensemble: CRPS = |error|"
)
expect_true(
  isTRUE(all.equal(crps_fair(0.7, -0.4), 1.1)),
  info = "one-member forecast: CRPS = |error|"
)
expect_true(
  crps_fair(c(-0.4, 0.6, 0.8, 1.0), -0.4) <
    mean(abs(c(-0.4, 0.6, 0.8, 1.0) + 0.4)),
  info = "spread ensemble: pairwise term lowers the score"
)

# History (6 months) and horizon respected; seam state features.
cat("\n[2] seams\n")
seams <- enso_skill_seams(obs_d, "1960-01-01", "2000-12-01", horizon = H)
expect_true(
  min(seams) == 7L && max(seams) == length(obs_d) - H,
  info = "seams need 6 months of history and H months of future"
)
s <- enso_skill_seams(obs_d, "1970-01-01", "1970-12-01", horizon = H)
expect_true(
  length(s) == 12L && all(format(obs_d[s], "%Y") == "1970"),
  info = "window restricts the seams"
)
st <- enso_skill_seam_state(obs, obs_m, 100L)
expect_true(
  identical(
    st,
    list(
      mon = obs_m[100],
      v = obs[100],
      tend = obs[100] - obs[97],
      phase = obs[94]
    )
  ),
  info = "seam state: v, tend = v - ONI(s-3), phase = ONI(s-6), calendar month"
)
expect_true(
  !is.null(err_of(enso_continuation_hindcast(
    obs,
    obs_d,
    obs_m,
    list(n = enso_skill_method_neutral()),
    length(obs) - 2L,
    horizon = H
  ))),
  info = "a seam without H months of future is refused"
)

# An oracle method that returns obs[s + k] at lead k scores 0 at every lead; a
# one-month-late oracle does not; ar1 rows are phi^k * ONI(s).
cat("\n[3] lead indexing\n")
oracle <- function(shift) {
  function(ctx) matrix(ctx$obs[ctx$s + seq_len(ctx$H) + shift], ctx$H, 3L)
}
s_test <- seams[seq(1, length(seams), by = 37)]
sc <- enso_continuation_hindcast(
  obs,
  obs_d,
  obs_m,
  list(
    oracle = oracle(0L),
    late = oracle(1L),
    ar1 = enso_skill_method_ar1(0.9)
  ),
  s_test[s_test + H + 1L <= length(obs)],
  horizon = H,
  progress = 0L
)
expect_true(
  all(sc$crps[sc$method == "oracle"] == 0),
  info = "oracle (obs[s + k] at lead k) scores 0 at every lead"
)
expect_true(
  all(sc$crps[sc$method == "late"] > 0),
  info = "one-month-late oracle scores > 0"
)
expect_true(identical(sort(unique(sc$lead)), seq_len(H)), info = "leads 1..H")
a1 <- sc[sc$method == "ar1", ]
expect_true(
  isTRUE(all.equal(a1$mean, 0.9^a1$lead * a1$x0)) && all(a1$sd == 0),
  info = "ar1 lead k = phi^k * ONI(s), sd 0"
)
o1 <- sc[sc$method == "oracle", ]
expect_true(
  isTRUE(all.equal(o1$y, obs[match(o1$seam, obs_d) + o1$lead])),
  info = "y at lead k = observed ONI(s + k)"
)

# CRPSS of a reference against itself is 0 (per seed and over seeds);
# climatology draws only same-calendar-month values outside the +- exclude
# window.
cat("\n[4] references\n")
clim <- enso_skill_method_clim(
  n_ens = 50L,
  pool_from = "1960-01-01",
  exclude = 24L
)
set.seed(9)
ctx <- list(
  s = 200L,
  x0 = obs[200],
  state = enso_skill_seam_state(obs, obs_m, 200L),
  H = H,
  obs = seq_along(obs) + 0,
  obs_month = obs_m,
  obs_date = obs_d
) # values = indices
e <- clim(ctx)
expect_true(identical(dim(e), c(H, 50L)), info = "climatology [H x n_ens]")
expect_true(
  all(abs(e - 200) > 24),
  info = "climatology leaves out +- exclude months around the seam"
)
expect_true(
  all(vapply(
    seq_len(H),
    function(k) all(obs_m[e[k, ]] == ((obs_m[200] - 1L + k) %% 12L) + 1L),
    TRUE
  )),
  info = "climatology at lead k draws the target calendar month only"
)
meths <- list(
  neutral = enso_skill_method_neutral(),
  clim = clim,
  ar1 = enso_skill_method_ar1(0.9)
)
sc2 <- enso_continuation_hindcast(
  obs,
  obs_d,
  obs_m,
  meths,
  s_test,
  horizon = H,
  seed = 1L,
  progress = 0L
)
by <- enso_skill_by_lead(sc2, references = c("clim", "neutral"))
expect_true(
  all(by$crpss_vs_clim[by$method == "clim"] == 0) &&
    all(by$crpss_vs_neutral[by$method == "neutral"] == 0),
  info = "a reference's CRPSS against itself is 0"
)
expect_true(
  all(is.na(by$r_seam[by$method == "neutral"])),
  info = "r_seam NA for a constant forecast"
)
set.seed(1)
sc3 <- enso_continuation_hindcast(
  obs,
  obs_d,
  obs_m,
  meths,
  s_test,
  horizon = H,
  progress = 0L
)
expect_true(
  identical(sc2, sc3),
  info = "seed = s equals set.seed(s) before the call (one RNG stream)"
)

# [H x n_ens] from continue_enso_analog(), seed-reproducible;
# enso_continuation_library_rehorizon() recomputes the candidate rule.
cat("\n[5] analog method\n")
mk <- function(n) as.numeric(stats::arima.sim(list(ar = 0.9), n = n, sd = 0.3))
set.seed(11)
xa <- mk(400)
xb <- mk(300)
lib <- list(
  series = list(A = xa, B = xb),
  features = rbind(
    enso_continuation_features(xa, rep_len(1:12, 400), "A", 24L),
    enso_continuation_features(xb, rep_len(1:12, 300), "B", 24L)
  )
)
okk <- lib$features$ok
lib$feature_sd <- vapply(
  c("v", "tend", "phase"),
  function(f) sd(lib$features[[f]][okk]),
  numeric(1)
)
lib$meta <- list(horizon_months = 24L)
cand <- lib$features[okk, c("model", "i", "mon", "v", "tend", "phase")]
lib$by_month <- split(cand, factor(cand$mon, levels = 1:12))
re <- enso_continuation_library_rehorizon(lib, 24L)
expect_true(
  identical(re$features, lib$features) &&
    isTRUE(all.equal(re$feature_sd, lib$feature_sd)) &&
    identical(re$by_month, lib$by_month),
  info = "rehorizon to the same horizon is the identity"
)
re12 <- enso_continuation_library_rehorizon(lib, 12L)
expect_true(
  sum(re12$features$ok) == sum(okk) + 2L * 12L &&
    re12$meta$horizon_months == 12L,
  info = "rehorizon to 12 months adds 12 candidate starts per series"
)
an <- enso_skill_method_analog(
  lib,
  n_ens = 20L,
  k = 5L,
  blend_months = 3,
  min_sep = 24L,
  exclude_models = "B"
)
ctx$obs <- obs
set.seed(4)
m1 <- an(ctx)
set.seed(4)
m2 <- an(ctx)
set.seed(4)
m3 <- continue_enso_analog(
  lib,
  rep(ctx$state$v, 20L),
  rep(ctx$state$tend, 20L),
  rep(ctx$state$phase, 20L),
  ctx$state$mon,
  H,
  k = 5L,
  blend_months = 3,
  min_sep = 24L,
  exclude_models = "B"
)
expect_true(
  identical(dim(m1), c(H, 20L)) && identical(m1, m2) && identical(m1, m3),
  info = "analog = continue_enso_analog() on the seam state, [H x n_ens], seed-reproducible"
)

# compute_enso_continuation_skill(): columns, one row per method x lead,
# n_seeds, seed range ordered.
cat("\n[6] output schema\n")
meths$analog <- enso_skill_method_analog(lib, n_ens = 20L, k = 5L)
sk <- compute_enso_continuation_skill(
  obs,
  obs_d,
  obs_m,
  meths,
  s_test,
  horizon = H,
  seeds = c(1L, 2L)
)
want_cols <- c(
  "method",
  "lead",
  "n_seams",
  "n_seeds",
  "crps",
  "rmse",
  "spread",
  "r_seam",
  "crps_clim",
  "crpss_vs_clim",
  "crpss_vs_clim_min",
  "crpss_vs_clim_max",
  "crps_neutral",
  "crpss_vs_neutral",
  "crpss_vs_neutral_min",
  "crpss_vs_neutral_max"
)
expect_true(identical(names(sk), want_cols), info = "skill table columns")
expect_true(
  nrow(sk) == 4L * H && !anyDuplicated(paste(sk$method, sk$lead)),
  info = "one row per method x lead"
)
expect_true(
  all(sk$n_seeds == 2L) && all(sk$n_seams == length(s_test)),
  info = "n_seeds, n_seams"
)
expect_true(
  all(sk$crpss_vs_clim[sk$method == "clim"] == 0),
  info = "clim vs itself 0 over seeds"
)
expect_true(
  all(sk$crpss_vs_clim_min <= sk$crpss_vs_clim_max),
  info = "seed range ordered"
)
one <- enso_skill_by_lead(enso_continuation_hindcast(
  obs,
  obs_d,
  obs_m,
  meths,
  s_test,
  horizon = H,
  seed = 1L,
  progress = 0L
))
sk1 <- compute_enso_continuation_skill(
  obs,
  obs_d,
  obs_m,
  meths,
  s_test,
  horizon = H,
  seeds = 1L
)
expect_true(
  isTRUE(all.equal(sk1$crps, one$crps)) &&
    isTRUE(all.equal(sk1$crpss_vs_clim, one$crpss_vs_clim)),
  info = "one seed: the skill table equals enso_skill_by_lead() of that seed"
)

# The defaults' simulator.enso.continuation, overlaid by a deploy YAML's
# deploy.enso_continuation (.inf -> Inf, exclude_models).
cat("\n[7] settings\n")
d <- enso_continuation_skill_settings("analysis/config_defaults.yml")
expect_true(
  identical(d$exclude_models, "CM2.1-NMME") &&
    is.infinite(d$max_per_model) &&
    d$k == 30L &&
    d$min_sep == 24L &&
    d$blend_months == 3,
  info = "defaults: k 30, blend 3, min_sep 24, no cap, CM2.1-NMME out"
)
dep <- tempfile(fileext = ".yml")
yaml::write_yaml(
  list(
    deploy = list(
      enso_continuation = list(
        method = "analog",
        k = 10L,
        exclude_models = list()
      )
    )
  ),
  dep
)
o <- enso_continuation_skill_settings("analysis/config_defaults.yml", dep)
expect_true(
  o$method == "analog" &&
    o$k == 10L &&
    length(o$exclude_models) == 0L &&
    o$min_sep == 24L &&
    o$source == dep,
  info = "deploy block overlays the defaults leaf by leaf"
)
yaml::write_yaml(list(deploy = list(other = 1)), dep)
expect_true(
  !is.null(err_of(enso_continuation_skill_settings(
    "analysis/config_defaults.yml",
    dep
  ))),
  info = "a deploy YAML without deploy.enso_continuation is refused"
)

test_done()
