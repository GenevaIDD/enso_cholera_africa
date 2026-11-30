# test_occ_panel_masks.R — HARD: occurrence-panel masks, ADM1-overlap
#   orphans, discarded onsets, the TTLO level "none".
#
# Usage:
#   Rscript analysis/tests/test_occ_panel_masks.R
#
# Details:
#   Quick: synthetic tables only. The default mask spec returns the panel
#   IDENTICAL; at_risk_start = after_episode and adm1_overlap = censor_orphan
#   mask only what they should (no onset is ever censored by the overlap
#   rule); the TTLO "none" level, discarded-onset reasons and the exclusions
#   report table are pinned.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(lubridate)
})
source("analysis/tests/helpers.R")
for (m in c(
  "base",
  "gid",
  "paths",
  "provenance",
  "occ_data",
  "footprint",
  "occ_post"
)) {
  source(sprintf("analysis/utils/%s.R", m))
}
errmsg <- function(expr) {
  tryCatch(
    {
      force(expr)
      ""
    },
    error = function(e) conditionMessage(e)
  )
}
d <- as.Date
mrow <- function(gid, m, onset = NA, al = "ADM2", nz = FALSE) {
  t0 <- d(m)
  tibble(
    gid = gid,
    t_start = t0,
    t_end = if (is.na(onset)) ceiling_date(t0, "month") - 1 else d(onset),
    outbreak = !is.na(onset),
    admin_level = al,
    country = "AAA",
    national_zero_fill = nz
  )
}

# [1] mask_occ_panel_rows() at the default spec returns the panel IDENTICAL.
cat("\n[1] default spec: identical\n")
ep <- tibble(
  gid = "AAA.1.1_1",
  year_seas = c(2015L, 2016L),
  TL = d(c("2015-11-10", "2016-02-05")),
  TR = d(c("2016-02-20", "2016-03-31")),
  min_seas = 1L,
  country = "AAA",
  admin_level = "ADM2"
)
surv <- bind_rows(
  mrow("AAA.1.1_1", sprintf("2015-%02d-01", 1:10)),
  mrow("AAA.1.1_1", "2015-11-01", onset = "2015-11-10"),
  mrow("AAA.1.1_1", "2016-01-01"),
  mrow("AAA.1.1_1", "2016-02-01", onset = "2016-02-05"),
  mrow("AAA.1.1_1", "2016-12-01", nz = TRUE)
)
sp0 <- .occ_panel_spec("gid_season")
expect_true(
  identical(mask_occ_panel_rows(surv, ep, sp0), surv),
  info = "season / drop: panel returned identical, no attributes"
)

# [2] at_risk_start = after_episode: rows of a later season inside (TL, TR] of
#     an earlier-season episode are masked, the episode's own onset row is
#     kept, an onset there is masked and counted, zero-fill rows counted.
cat("\n[2] at_risk_start = after_episode\n")
spA <- .occ_panel_spec("gid_season", at_risk_start = "after_episode")
mA <- mask_occ_panel_rows(surv, ep, spA)
expect_true(
  !any(mA$t_start %in% d(c("2016-01-01", "2016-02-01"))) &&
    any(mA$t_start == d("2015-11-01") & mA$outbreak),
  info = "Jan / Feb 2016 (inside the 2015 episode, a later season) masked; the 2015 onset row kept"
)
expect_true(
  attr(mA, "n_rows_masked_running_episode") == 2L &&
    attr(mA, "n_onsets_masked_running_episode") == 1L,
  info = "2 rows masked, 1 of them an onset (the 2016 episode starts inside the running 2015 one)"
)
expect_true(
  any(mA$t_start == d("2016-12-01")) && attr(mA, "n_nz_rows_masked") == 0L,
  info = "a zero-fill row after the episode ended is kept"
)
surv_nz <- bind_rows(surv, mrow("AAA.1.1_1", "2016-03-01", nz = TRUE))
expect_true(
  attr(mask_occ_panel_rows(surv_nz, ep, spA), "n_nz_rows_masked") == 0L,
  info = "a same-season zero-fill row is not the running-episode mask's (the fill excludes it)"
)
ep_run <- tibble(
  gid = "AAA.1.1_1",
  year_seas = 2015L,
  TL = d("2015-11-10"),
  TR = d("2016-03-31"),
  min_seas = 1L
)
surv_nz2 <- bind_rows(surv[1:11, ], mrow("AAA.1.1_1", "2016-03-01", nz = TRUE))
mz <- mask_occ_panel_rows(surv_nz2, ep_run, spA)
expect_true(
  attr(mz, "n_nz_rows_masked") == 1L && !any(mz$t_start == d("2016-03-01")),
  info = "a zero-fill row inside the previous season's running episode is masked and counted"
)
mr <- attr(mA, "masked_rows")
expect_true(
  identical(
    names(mr),
    c("gid", "t_start", "outbreak", "national_zero_fill", "reason")
  ) &&
    all(mr$reason == "running_episode"),
  info = "masked_rows sidecar rows"
)

# [3] adm1_overlap = censor_orphan: adm1_overlap_parents() classifies parent
#     episodes orphan / covered at month level; only the ADM2 children's rows
#     inside an ORPHAN span leave; no onset is ever censored.
cat("\n[3] adm1_overlap = censor_orphan\n")
par <- "AAA.2_1"
c1 <- "AAA.2.1_1"
c2 <- "AAA.2.2_1"
solo <- "AAA.3_1"
ep3 <- tibble(
  gid = c(par, par, c1, solo),
  year_seas = c(2016L, 2017L, 2017L, 2016L),
  TL = d(c("2016-05-01", "2017-03-01", "2017-04-10", "2016-05-01")),
  TR = d(c("2016-06-30", "2017-04-30", "2017-05-31", "2016-05-31")),
  min_seas = 1L
)
surv3 <- bind_rows(
  mrow(par, "2016-04-01", al = "ADM1"),
  mrow(par, "2016-05-01", onset = "2016-05-01", al = "ADM1"),
  mrow(c1, sprintf("2016-%02d-01", 4:7)),
  mrow(c2, sprintf("2016-%02d-01", 4:7)),
  mrow(c1, "2017-03-01"),
  mrow(c1, "2017-04-01", onset = "2017-04-10"),
  mrow(solo, "2016-05-01", onset = "2016-05-01", al = "ADM1")
)
ov <- adm1_overlap_parents(surv3, ep3)
expect_true(
  nrow(ov) == 2L &&
    identical(ov$class, c("orphan", "covered")) &&
    all(ov$gid == par),
  info = "parent episodes: 2016 orphan, 2017 covered (child c1's episode overlaps); the ADM1-only unit is no parent"
)
spC <- .occ_panel_spec("gid_season", adm1_overlap = "censor_orphan")
mC <- mask_occ_panel_rows(surv3, ep3, spC, overlap = ov)
gone <- anti_join(surv3, mC, by = c("gid", "t_start"))
expect_true(
  setequal(
    paste(gone$gid, gone$t_start),
    paste(rep(c(c1, c2), each = 2), d(c("2016-05-01", "2016-06-01")))
  ) &&
    attr(mC, "n_child_rows_censored_adm1") == 4L,
  info = "the children's May-Jun 2016 rows (the orphan span) are censored; the parent and 2017 rows stay"
)
expect_true(!any(gone$outbreak), info = "no onset censored")
bad_ov <- mutate(ov, class = "orphan")
expect_true(
  grepl(
    "onset row",
    errmsg(mask_occ_panel_rows(surv3, ep3, spC, overlap = bad_ov))
  ),
  info = "an onset inside an 'orphan' span is a hard error"
)
expect_true(
  grepl(
    "needs adm1_overlap_parents",
    errmsg(mask_occ_panel_rows(surv3, ep3, spC))
  ),
  info = "censor_orphan without the classification refused"
)

# [4] .overlap_adm1_set() keeps filter_overlapping_adm1() /
#     drop_overlapping_adm1_from_frame() identical to their former bodies.
cat("\n[4] .overlap_adm1_set() refactor\n")
old_filter <- function(dat) {
  adm1_with_adm2 <- dat %>%
    dplyr::filter(admin_level == "ADM2", !is.na(ADM1)) %>%
    dplyr::pull(ADM1) %>%
    unique()
  dplyr::filter(dat, !(admin_level == "ADM1" & ADM1 %in% adm1_with_adm2))
}
dat4 <- tibble(
  admin_level = factor(c("ADM1", "ADM2", "ADM1", "ADM2", "ADM1")),
  ADM1 = factor(c("A_1", "A_1", "A_2", NA, "A_3")),
  gid = letters[1:5]
)
expect_true(
  identical(filter_overlapping_adm1(dat4), old_filter(dat4)) &&
    identical(
      filter_overlapping_adm1(mutate(dat4, across(everything(), as.character))),
      old_filter(mutate(dat4, across(everything(), as.character)))
    ),
  info = "filter_overlapping_adm1() identical to its pre-P4 body (factor and character columns)"
)
expect_true(
  identical(
    nrow(drop_overlapping_adm1_from_frame(tibble(gid = letters[1:5]), dat4)),
    4L
  ),
  info = "drop_overlapping_adm1_from_frame() drops the one overlapping ADM1 gid"
)

# [5] make_time_to_last_outbreak_cat(no_prior_level = TRUE): "none" appended
#     after "[6,Inf]", "[0,1)" stays the reference; ttlo_no_prior_onset();
#     canonicalize_term() maps time_to_last_outbreaknone; fit token "_ttn".
cat("\n[5] TTLO level none\n")
tt <- tibble(
  t_start = d(c("2010-01-01", "2010-02-01", "2012-03-01", "2012-04-01")),
  time_to_last_outbreak = c(
    NA,
    as.numeric(d("2010-02-01") - .TTLO_ORIGIN),
    400,
    40
  )
)
c0 <- make_time_to_last_outbreak_cat(tt)
c1n <- make_time_to_last_outbreak_cat(tt, no_prior_level = TRUE)
expect_true(
  identical(c0, make_time_to_last_outbreak_cat(tt, no_prior_level = FALSE)),
  info = "flag off: unchanged"
)
expect_true(
  identical(levels(c1n$time_to_last_outbreak), c(.TTLO_LEVELS, "none")) &&
    levels(c1n$time_to_last_outbreak)[1] == "[0,1)",
  info = "levels: the seven bins, then \"none\" (reference [0,1) unchanged)"
)
expect_true(
  identical(
    as.character(c1n$time_to_last_outbreak),
    c("none", "none", "[1,2)", "[0,1)")
  ),
  info = "NA and origin rows -> none; other rows keep their bin"
)
expect_true(
  identical(
    ttlo_no_prior_onset(tt$t_start, tt$time_to_last_outbreak),
    c(TRUE, TRUE, FALSE, FALSE)
  ),
  info = "ttlo_no_prior_onset(): is.na(ttlo) | t_start - ttlo == .TTLO_ORIGIN"
)
expect_true(
  identical(
    canonicalize_term(c(
      "time_to_last_outbreaknone",
      "time_to_last_outbreak12"
    )),
    c("ttlo_none", "ttlo_1_2")
  ),
  info = "canonicalize_term(): time_to_last_outbreaknone -> ttlo_none"
)
o <- list(
  baseline = "1990_2019",
  occurrence = list(backend = "brms"),
  episodes = list(
    key = "gid_season",
    national_zero_fill = TRUE,
    national_zero_threshold = 60L
  )
)
f0 <- basename(make_occ_run_file(o, "fit"))
o$occurrence$ttlo_no_prior_level <- TRUE
f1 <- basename(make_occ_run_file(o, "fit"))
expect_true(
  !grepl("_ttn", f0) &&
    identical(sub("_ttn_ep-gs", "_ep-gs", f1), f0) &&
    grepl("_ttn_ep-gs_nz60\\.rds$", f1),
  info = "fit token _ttn only with the flag, just before the panel token"
)

# [6] discarded_onset_table() reasons; adm0_episode_counts().
cat("\n[6] discarded onsets, ADM0\n")
ob2 <- tibble(
  location_period_id = c("L1", "L1", "L1", "L2"),
  gid = c("g1", "g1", "g1", "g2"),
  country = "AAA",
  TL = d(c("2015-02-01", "2015-08-01", "2015-03-01", "2015-02-01")),
  TR = d(c("2015-04-30", "2015-09-30", "2015-03-20", "2015-03-31")),
  suspected_cases = c(100, 80, 60, 70),
  year_seas = 2015L,
  min_seas = 1L
)
ob3 <- ob2[c(1, 4), ]
mem <- tibble(
  gid = c("g1", "g2"),
  year_seas = 2015L,
  uid = c("u1", "u2"),
  location_period_id = c("L1", "L2"),
  TL = ob3$TL,
  TR = ob3$TR,
  suspected_cases = c(100, 70)
)
er <- list(
  episodes = tibble(
    gid = c("g1", "g2"),
    min_seas = 1L,
    country = "AAA",
    year_seas = 2015L
  ),
  members = mem,
  member_rows = ob3
)
dt <- discarded_onset_table(ob2, ob3, ob3, er)
expect_true(
  nrow(dt) == 2L &&
    all(dt$reason == "lp_second_onset") &&
    identical(dt$after_episode_end[order(dt$TL)], c(FALSE, TRUE)),
  info = "two LP second onsets, one after the kept episode ended (a second wave)"
)
expect_true(sum(dt$cases) == 140, info = "their cases")
mem2 <- bind_rows(
  mem,
  tibble(
    gid = "g1",
    year_seas = 2015L,
    uid = "u3",
    location_period_id = "L3",
    TL = d(c("2015-04-10")),
    TR = d("2015-05-30"),
    suspected_cases = 5
  ),
  tibble(
    gid = "g2",
    year_seas = 2015L,
    uid = "u4",
    location_period_id = "L4",
    TL = d(c("2015-06-15")),
    TR = d("2015-07-30"),
    suspected_cases = 9
  )
)
er2 <- er
er2$members <- mem2
dt2 <- discarded_onset_table(ob2, ob3, ob3, er2)
expect_true(
  setequal(
    dt2$reason[dt2$reason != "lp_second_onset"],
    c("absorbed_member", "absorbed_after_gap")
  ),
  info = "absorbed members: within the episode, and after a > 31-day gap"
)
a0 <- adm0_episode_counts(tibble(
  country = c("AAA", "AAA", "BBB"),
  admin_level = c("ADM0", "ADM0", "ADM1"),
  suspected_cases = c(10, 20, 5)
))
expect_true(
  identical(a0$country, "AAA") &&
    a0$n_adm0_episodes == 2L &&
    a0$cases_adm0 == 30,
  info = "adm0_episode_counts(): ADM0 rows per country"
)

# [7] report_occ_panel_exclusions table D31 columns (pinned).
cat("\n[7] D31 table\n")
if (exists("occ_panel_exclusions_table", mode = "function") || TRUE) {
  for (m in c("config", "results_core", "national_zero")) {
    source(sprintf("analysis/utils/%s.R", m))
  }
  source("analysis/utils/results_derive.R")
  s37 <- occ_panel_exclusions_table(
    ov %>% mutate(country = "AAA"),
    dt2,
    a0,
    bind_rows(mr, attr(mC, "masked_rows")) %>% mutate(country = "AAA")
  )
  expect_true(
    identical(names(s37), OCC_PANEL_EXCLUSION_COLS) &&
      identical(
        OCC_PANEL_EXCLUSION_COLS[1:4],
        c(
          "country",
          "adm1_overlap_parent_episodes",
          "adm1_overlap_orphan",
          "adm1_overlap_covered"
        )
      ),
    info = "D31 columns pinned"
  )
  a <- s37[s37$country == "AAA", ]
  expect_true(
    a$adm1_overlap_orphan == 1 &&
      a$child_rows_censored == 4 &&
      a$onsets_masked_running_episode == 1 &&
      a$onsets_discarded_lp_second_onset == 2 &&
      a$members_absorbed_after_gap == 1 &&
      a$adm0_rows_dropped == 2 &&
      a$cases_adm0_dropped == 30,
    info = "D31 counts per country from the sidecars"
  )
  s37e <- occ_panel_exclusions_table(NULL, NULL, NULL, NULL)
  expect_true(
    nrow(s37e) == 0L && identical(names(s37e), OCC_PANEL_EXCLUSION_COLS),
    info = "no sidecar rows -> empty table"
  )
}

test_done()
