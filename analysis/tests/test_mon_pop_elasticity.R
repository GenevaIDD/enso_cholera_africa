# test_mon_pop_elasticity.R — HARD: the monthly track's denominator /
#   population-elasticity apparatus.
#
# Usage:
#   Rscript analysis/tests/test_mon_pop_elasticity.R
#
# Details:
#   The apparatus guards against a ~76x monthly overestimate in CMR. Not the
#   formula string (test_formula_builder_golden.R) but two SILENT failures:
#   kernel re-centring of log_pop_c when the training centres are not found,
#   and artefacts built under different denominators colliding on one name.
#   Plus the invariant that makes `fixed` and `free` NESTED. Pure config /
#   attribute / vector arithmetic: no data/, no fit, no filesystem writes.
#
# See: test_mon_filename_roundtrip.R, test_monthly_offset_wellformed.R

suppressPackageStartupMessages({
  library(dplyr)
})

source("analysis/utils/base.R")
source("analysis/utils/gid.R")
source("analysis/utils/paths.R")
source("analysis/utils/provenance.R")
source("analysis/utils/siz_data.R") # .add_log_pop_centred()
source("analysis/utils/dlnm.R")
source("analysis/utils/simulator_core.R") # .recover_log_pop_centres(), .admin_level_from_gid()

source("analysis/tests/helpers.R")

cat("# monthly pop-elasticity / estimand apparatus\n")

# ---------------------------------------------------------------------------
# [1] P0 -- resolve_monthly_estimand() defaults and validation
# ---------------------------------------------------------------------------
cat("\n[1] P0: monthly estimand resolution\n")

# Absent block must resolve to TODAY's deployed mon behaviour, bit-for-bit.
es0 <- resolve_monthly_estimand(list(monthly = list()))
expect_true(
  identical(es0$denominator, "footprint") &&
    identical(es0$rate_denominator, "footprint") &&
    identical(es0$underreporting_multiplier, 1.0) &&
    identical(es0$pop_elasticity, "fixed"),
  info = "absent monthly.estimand resolves to footprint/footprint/1/fixed"
)
expect_true(
  identical(es0$track, "monthly"),
  info = "monthly estimand records track = 'monthly' (not 'size')"
)

# The two tracks must not share a resolver result: a mon config's keys must not
# be read out of opt$size, nor vice versa.
opt_split <- list(
  size = list(estimand = list(denominator = "gid")),
  monthly = list()
)
expect_true(
  identical(resolve_size_estimand(opt_split)$denominator, "gid") &&
    identical(resolve_monthly_estimand(opt_split)$denominator, "footprint"),
  info = "size.estimand does not leak into the monthly resolution"
)

# denominator != rate_denominator is the whole point of the block: hard error.
err <- tryCatch(
  {
    resolve_monthly_estimand(list(
      monthly = list(
        estimand = list(
          denominator = "gid",
          rate_denominator = "footprint"
        )
      )
    ))
    NULL
  },
  error = function(e) conditionMessage(e)
)
expect_true(
  !is.null(err) && grepl("rate_denominator", err, fixed = TRUE),
  info = "monthly denominator != rate_denominator is a hard error"
)
expect_true(
  !is.null(err) && grepl("monthly", err, fixed = TRUE),
  info = "the mismatch error names the `monthly` block (not `size`)"
)

# A typo must NOT silently fall back to the default.
for (bad in list(
  list(denominator = "footprnt"),
  list(underreporting_multiplier = 0)
)) {
  e <- tryCatch(
    {
      resolve_monthly_estimand(list(monthly = list(estimand = bad)))
      NULL
    },
    error = function(e) conditionMessage(e)
  )
  expect_true(
    !is.null(e),
    info = sprintf(
      "monthly.estimand %s is refused, not defaulted",
      names(bad)[1]
    )
  )
}
e <- tryCatch(
  {
    resolve_monthly_estimand(list(monthly = list(pop_elasticity = "loose")))
    NULL
  },
  error = function(e) conditionMessage(e)
)
expect_true(
  !is.null(e),
  info = "monthly.pop_elasticity typo is refused, not defaulted"
)

# ---------------------------------------------------------------------------
# [2] P1 -- resolve_size_pop_column() on a monthly estimand
# ---------------------------------------------------------------------------
cat("\n[2] P1: pop column resolution under a monthly estimand\n")

d_p1 <- data.frame(
  pop = c(10, 20),
  pop_footprint = c(10, 20),
  pop_gid = c(100, 200)
)

d_fp <- suppressMessages(resolve_size_pop_column(d_p1, es0, tag = "test"))
expect_true(
  identical(d_fp$pop, c(10, 20)),
  info = "denominator 'footprint' points pop at pop_footprint"
)

es_gid <- resolve_monthly_estimand(list(
  monthly = list(estimand = list(denominator = "gid"))
))
d_gid <- suppressMessages(resolve_size_pop_column(d_p1, es_gid, tag = "test"))
expect_true(
  identical(d_gid$pop, c(100, 200)),
  info = "denominator 'gid' points pop at pop_gid"
)

# Asymmetric fallback: footprint tolerates a pre-P1 panel (back-compat), gid
# must NOT -- silently handing back a footprint population under a gid stamp is
# the exact substitution this machinery exists to prevent.
d_pre <- data.frame(pop = c(10, 20))
expect_true(
  identical(
    suppressMessages(resolve_size_pop_column(d_pre, es0, tag = "test"))$pop,
    c(10, 20)
  ),
  info = "pre-P1 panel + footprint falls back to `pop` (existing mon configs unchanged)"
)
e <- tryCatch(
  {
    suppressMessages(resolve_size_pop_column(d_pre, es_gid, tag = "test"))
    NULL
  },
  error = function(e) conditionMessage(e)
)
expect_true(
  !is.null(e) && grepl("pop_gid", e, fixed = TRUE),
  info = "pre-P1 panel + gid is a hard error, never a silent footprint fallback"
)
expect_true(
  !is.null(e) && grepl("03_prepare_mon", e, fixed = TRUE),
  info = "the error names 03_prepare_mon.R as the prep script to re-run"
)

# ---------------------------------------------------------------------------
# [3] P4 -- .add_log_pop_centred() nesting invariant
# ---------------------------------------------------------------------------
# The invariant that makes `fixed` and `free` NESTED rather than merely
# similar: log_pop_c is centred WITHIN admin_level, so a coefficient of 0
# reproduces the offset-only model exactly.
cat("\n[3] P4: log_pop_c centring\n")

d_p4 <- data.frame(
  admin_level = c("ADM1", "ADM1", "ADM1", "ADM2", "ADM2"),
  pop = c(1e5, 2e5, 4e5, 1e4, 9e4)
)
d_c <- suppressMessages(.add_log_pop_centred(d_p4, tag = "test/P4"))
ctr <- attr(d_c, "log_pop_centres")

expect_true(
  setequal(names(ctr), c("ADM1", "ADM2")),
  info = "centres are computed per admin_level, one per level present"
)
expect_true(
  isTRUE(all.equal(unname(ctr[["ADM1"]]), mean(log(c(1e5, 2e5, 4e5))))) &&
    isTRUE(all.equal(unname(ctr[["ADM2"]]), mean(log(c(1e4, 9e4))))),
  info = "each centre is the mean log(pop) of ITS level (not the global mean)"
)

# The nesting invariant: within each level the deviation sums to zero, so the
# term cannot move the intercept and coefficient 0 recovers `fixed` exactly.
by_lvl <- tapply(d_c$log_pop_c, d_c$admin_level, sum)
expect_true(
  all(abs(by_lvl) < 1e-10),
  info = "log_pop_c sums to 0 WITHIN each level (fixed and free stay nested)"
)
expect_true(
  isTRUE(all.equal(
    log(d_c$pop) - d_c$log_pop_c,
    unname(ctr[as.character(d_c$admin_level)])
  )),
  info = "log(pop) - log_pop_c == centre[admin_level] by construction"
)

# The fallback path (no admin_level column) must still be usable and must use
# the "ALL" key .recover_log_pop_centres() expects.
d_all <- suppressMessages(.add_log_pop_centred(
  data.frame(pop = c(1e5, 4e5)),
  tag = "test/P4"
))
expect_true(
  identical(names(attr(d_all, "log_pop_centres")), "ALL"),
  info = "no admin_level column -> a single centre keyed 'ALL'"
)

# ---------------------------------------------------------------------------
# [4] P4 carriage -- the mon stamp, and .recover_log_pop_centres() reading it
# ---------------------------------------------------------------------------
# Silent failure 1: a mon fit is run with `pop_elasticity: free`, the kernel
# cannot find the training centres, and re-centres frame units on their own
# mean instead. Every prediction is then rescaled by exp((beta - 1) * shift)
# with no diagnostic that could detect it. The mon stamp is written under a
# DIFFERENT attribute name (`mon_estimand`) than size's (`size_estimand`),
# so a `.recover_log_pop_centres()` that only knew the size name would fall
# through to the fit$data path -- or, on a fit whose data was rebuilt by a
# dplyr verb, hard-error at forecast time.
cat("\n[4] P4 carriage: mon_estimand stamp -> kernel centres\n")

opt_free <- list(monthly = list(pop_elasticity = "free"))
stamp <- monthly_estimand_stamp(opt_free, extra = list(log_pop_centres = ctr))

expect_true(
  identical(stamp$track, "monthly") && identical(stamp$pop_elasticity, "free"),
  info = "monthly_estimand_stamp() records the monthly track and its elasticity mode"
)
expect_true(
  identical(stamp$pop_column, "pop_footprint"),
  info = "the stamp records WHICH population column the run resolved to"
)

# Attribute name: mon and size stamp under deliberately DISTINCT names, so a
# mon artefact cannot satisfy a size assertion.
obj <- attach_size_estimand(list(), stamp, track = "monthly")
expect_true(
  !is.null(get_monthly_estimand(obj)) && is.null(get_size_estimand(obj)),
  info = "a monthly stamp is readable as monthly and NOT as size"
)

# (1) stamp path -- the one the fit scripts now write.
fit_stamped <- structure(list(), mon_estimand = stamp)
rec <- .recover_log_pop_centres(fit_stamped, tag = "monthly")
expect_true(
  isTRUE(all.equal(rec, stats::setNames(as.numeric(ctr), names(ctr)))),
  info = ".recover_log_pop_centres() reads the `mon_estimand` stamp (not just size)"
)

fit_siz <- structure(list(), size_estimand = list(log_pop_centres = ctr))
expect_true(
  isTRUE(all.equal(
    .recover_log_pop_centres(fit_siz, tag = "size"),
    stats::setNames(as.numeric(ctr), names(ctr))
  )),
  info = "the size stamp path still works (the mon lookup is additive)"
)

# (2) fit$data path -- what makes the fix apply to mon fits already on disk,
# which predate the stamp. brms keeps only formula variables, so admin_level
# may be absent and the level key is rebuilt from the gid.
fit_data <- structure(
  list(
    data = data.frame(
      pop = d_p4$pop,
      log_pop_c = d_c$log_pop_c,
      gid = c("CMR_5_1", "CMR_5_2", "CMR_5_3", "CMR_5_1_1", "CMR_5_1_2")
    )
  ),
  class = "list"
)
expect_true(
  identical(
    .admin_level_from_gid(c("CMR_5_1", "CMR_5_1_1")),
    c("ADM1", "ADM2")
  ),
  info = ".admin_level_from_gid(): gid depth is the canonical admin level"
)
rec2 <- .recover_log_pop_centres(fit_data, tag = "monthly")
expect_true(
  isTRUE(all.equal(
    rec2[c("ADM1", "ADM2")],
    stats::setNames(as.numeric(ctr[c("ADM1", "ADM2")]), c("ADM1", "ADM2"))
  )),
  info = "centres recovered exactly from fit$data via the gid-derived level key"
)

# (3) neither source -- hard error, never a silent 0.
e <- tryCatch(
  {
    .recover_log_pop_centres(structure(list(), class = "list"), tag = "monthly")
    NULL
  },
  error = function(e) conditionMessage(e)
)
expect_true(
  !is.null(e) && grepl("mon_estimand", e, fixed = TRUE),
  info = "no stamp and no usable fit$data is a hard error naming mon_estimand"
)

# ---------------------------------------------------------------------------
# [5] The kernel whitelist covers log_pop_c on the monthly track
# ---------------------------------------------------------------------------
cat("\n[5] kernel consumption of the log_pop_c fixed effect\n")

expect_true(
  isTRUE(.assert_lp_terms_consumed(
    c("Intercept", "mean_precip", "log_pop_c"),
    "monthly",
    "mon test"
  )),
  info = "a monthly fit carrying log_pop_c passes .assert_lp_terms_consumed()"
)
e <- tryCatch(
  {
    .assert_lp_terms_consumed(
      c("Intercept", "log_pop_UNSCORED"),
      "monthly",
      "mon test"
    )
    NULL
  },
  error = function(e) conditionMessage(e)
)
expect_true(
  !is.null(e) && grepl("log_pop_UNSCORED", e, fixed = TRUE),
  info = "an unscored monthly fixed effect is still a hard error (gate is live)"
)

# ---------------------------------------------------------------------------
# [6] Filename separation -- estimand/elasticity must reach the artefact name
# ---------------------------------------------------------------------------
# Silent failure 2: a mon artefact built under one denominator silently
# overwrites one built under another, because `file.exists()` early-exit
# means colliding names neither overwrite nor error (see
# test_mon_filename_roundtrip.R's header).
cat("\n[6] _estnd- path token on monthly artefacts\n")

mk_opt <- function(...) {
  o <- list(
    baseline = "1990_2019",
    country = "all",
    outdir = "generated_data/",
    enso = list(lag_months = 0L),
    grouping = list(enable = FALSE),
    monthly = list(
      backend = "brms",
      family = "negbinomial",
      seasonal_term = "harmonic2",
      admin_level = "ADM1-ADM2",
      offset_pop = TRUE,
      phi_re = "constant"
    )
  )
  o$monthly <- utils::modifyList(o$monthly, list(...))
  o
}

base_file <- make_monthly_run_file(mk_opt(), "mon_fit")
expect_true(
  !grepl("_estnd-", base_file, fixed = TRUE),
  info = "default (footprint/fixed) monthly run file carries NO _estnd- token"
)

free_file <- make_monthly_run_file(mk_opt(pop_elasticity = "free"), "mon_fit")
gid_file <- make_monthly_run_file(
  mk_opt(estimand = list(denominator = "gid", rate_denominator = "gid")),
  "mon_fit"
)
both_file <- make_monthly_run_file(
  mk_opt(
    estimand = list(denominator = "gid", rate_denominator = "gid"),
    pop_elasticity = "free",
    canonical_admin_level = TRUE
  ),
  "mon_fit"
)

expect_true(
  grepl("_estnd-free", free_file, fixed = TRUE),
  info = "pop_elasticity 'free' is encoded in the monthly run file name"
)
expect_true(
  grepl("_estnd-gid", gid_file, fixed = TRUE),
  info = "denominator 'gid' is encoded in the monthly run file name"
)
expect_true(
  grepl("_estnd-gid-free-canon", both_file, fixed = TRUE),
  info = "denominator + elasticity + canonical level compose into one token"
)
expect_true(
  length(unique(c(base_file, free_file, gid_file, both_file))) == 4L,
  info = "all four monthly estimand variants resolve to DISTINCT filenames"
)

# The anchor table is keyed on the same population, so it must separate too --
# a footprint-based base_rate_mon must not be reused by a gid run.
base_anchor <- make_monthly_run_file(
  mk_opt(offset_baserate = TRUE),
  "mon_base_rate"
)
gid_anchor <- make_monthly_run_file(
  mk_opt(
    offset_baserate = TRUE,
    estimand = list(denominator = "gid", rate_denominator = "gid")
  ),
  "mon_base_rate"
)
expect_true(
  !identical(base_anchor, gid_anchor),
  info = "the mon base-rate anchor file separates footprint from gid runs"
)

# The size token must be untouched by the generalisation (it is the documented
# token in every archived size artefact name).
expect_true(
  identical(.size_estimand_path_token(list(size = list())), "") &&
    identical(
      .size_estimand_path_token(list(size = list(pop_elasticity = "free"))),
      "_estnd-free"
    ),
  info = "the size token is unchanged by the track generalisation"
)
expect_true(
  identical(
    .estimand_path_token(
      list(
        monthly = list(
          mean_rate = list(level_factor = FALSE)
        )
      ),
      "monthly"
    ),
    ""
  ),
  info = "size-only mean_rate knobs are NOT encoded into the monthly token"
)

test_done()
