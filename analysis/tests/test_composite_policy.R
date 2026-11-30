# test_composite_policy.R — HARD: composite location-period handling policy
#   (`--composite_policy`).
#
# Usage:
#   Rscript analysis/tests/test_composite_policy.R
#
# Details:
#   apportion_composite_cases() expands one location-period observation into K
#   member-gid rows, which the likelihood treats as K independent data points.
#   `--composite_policy` is the fix; this file pins its four policies (listed
#   above the first section) and the dominance-vs-multiplicity definition of
#   "composite" (fixture note). Pure synthetic tables: no sf, raster, SQLite,
#   network or data/.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

source("analysis/utils/population.R") # apportion_composite_cases() -- used directly
source("analysis/utils/composite_lp.R") # collapse_composite_lps()/lp_composite_status() -- used directly

source("analysis/tests/helpers.R") # expect/fail/expect_true/expect_equal
near <- function(a, b, tol = 1e-9) {
  isTRUE(length(a) == length(b)) && all(is.finite(a)) && all(abs(a - b) <= tol)
}

# Two non-equivalent definitions of "composite" coexist (the reason for
# section [2]):
#   is_composite  dominance     gid_cover < 0.90
#   apportioned   multiplicity  n_members > 1
# `drop` keys on dominance; keying it on multiplicity would silently discard
# almost every event row.
# ---------------------------------------------------------------------------
# Fixture — the three cases that separate DOMINANCE from MULTIPLICITY
#
#   lp_true_comp  w = .40/.35/.25  gid_cover = .40  COMPOSITE, multi-member
#   lp_dominant   w = .97/.03      gid_cover = .97  not composite, MULTI-MEMBER
#   lp_single     w = 1            gid_cover = 1    not composite, single
#   lp_absent     not in crosswalk                  passthrough
#
# lp_dominant is the key case: multi-member but not composite, so only
# `collapse` (not `drop`) removes its row inflation.
#
# lp_boundary sits at gid_cover EXACTLY 0.90 — `<` means it is NOT composite.
# ---------------------------------------------------------------------------
mk_xw <- function(lp, gids, H, year, level = "ADM1") {
  tibble(
    lctn_pr = lp,
    gid = gids,
    gadm_level = level,
    year = as.integer(year),
    H = as.numeric(H)
  ) %>%
    group_by(lctn_pr, gadm_level, year) %>%
    mutate(P_l = sum(H), w = H / P_l, Q = H, c = 1) %>%
    ungroup()
}

xwalk <- bind_rows(
  # deliberately NOT in descending H order, so "argmax H" cannot be faked by
  # taking the first matched row
  mk_xw(
    "lp_true_comp",
    c("AAA.1_1", "AAA.2_1", "AAA.3_1"),
    c(3500, 4000, 2500),
    2015
  ), # cover .40 on AAA.2_1
  mk_xw("lp_dominant", c("BBB.1_1", "BBB.2_1"), c(300, 9700), 2015), # cover .97 on BBB.2_1
  mk_xw("lp_single", "CCC.1_1", 10000, 2015),
  mk_xw("lp_boundary", c("DDD.1_1", "DDD.2_1"), c(9000, 1000), 2015) # cover EXACTLY .90
)

dat <- tibble(
  location_period_id = c(
    "lp_true_comp",
    "lp_dominant",
    "lp_single",
    "lp_boundary",
    "lp_absent"
  ),
  gid = c("AAA.3_1", "BBB.1_1", "CCC.1_1", "DDD.2_1", "ZZZ.9_1"),
  admin_level = "ADM1",
  year_seas = 2015L,
  suspected_cases = c(1000, 2000, 500, 300, 42),
  outbreak = 1L,
  pop = c(10000, 10000, 10000, 10000, 999)
)

# Why a policy: after the expansion the likelihood treats the K member rows as
# K independent data points.
#   occurrence: the 0/1 indicator is PROPAGATED, so "at least one member had an
#     outbreak" is fitted as "all K members had one simultaneously";
#   size: cases and pop are scaled by the same w, so all K siblings carry an
#     IDENTICAL implied attack rate Y_l/P_l and row-wise PSIS-LOO holds out a
#     row whose siblings already encode it. ELPD optimism scales with K.
# K is geographically clustered (KEN/COD/MWI/SDN), so both distortions are
# region-dependent, which is why this reaches the ENSO regional best-lag
# results, selected by LOO. The four policies:
#   keep          expand to K rows (regression baseline)
#   collapse      one row per LP-event at the dominant member, nothing dropped
#   drop          remove TRUE composites, expand the rest
#   drop_collapse remove TRUE composites, collapse the rest        [the default]
cat("# composite location-period policy\n")

# ===========================================================================
cat("\n[1] lp_composite_status: one row per input row, dominance criterion\n")

st <- lp_composite_status(dat, xwalk)

expect_true(
  nrow(st) == nrow(dat) && identical(st$.row, seq_len(nrow(dat))),
  info = "one status row per input row, in input order"
)
expect_true(
  near(st$gid_cover[st$lctn_pr == "lp_true_comp"], 0.40) &&
    near(st$gid_cover[st$lctn_pr == "lp_dominant"], 0.97) &&
    near(st$gid_cover[st$lctn_pr == "lp_single"], 1.00),
  info = "gid_cover == max_g w, not 1/K and not the input row's own share"
)
expect_true(
  identical(st$is_composite, c(TRUE, FALSE, FALSE, FALSE, FALSE)),
  info = "ONLY lp_true_comp is composite — lp_dominant is multi-member but NOT"
)
expect_true(
  identical(st$n_member, c(3L, 2L, 1L, 2L, 1L)),
  info = "n_member is multiplicity and is reported separately from dominance"
)
expect_true(
  near(
    st$n_gid_eff[st$lctn_pr == "lp_true_comp"],
    1 / (0.40^2 + 0.35^2 + 0.25^2)
  ),
  info = "n_gid_eff is inverse-Simpson over the surviving pieces"
)
expect_true(
  isFALSE(st$matched[st$lctn_pr == "lp_absent"]) &&
    isFALSE(st$is_composite[st$lctn_pr == "lp_absent"]),
  info = "an LP the crosswalk never saw is NOT declared composite — never drop on an absent measurement"
)

# ===========================================================================
cat("\n[2] the threshold is `<`, evaluated at run time\n")

expect_true(
  isFALSE(lp_composite_status(dat, xwalk, cover_threshold = 0.90)$is_composite[
    st$lctn_pr == "lp_boundary"
  ]),
  info = "gid_cover EXACTLY 0.90 is NOT composite — the test is strict `<`"
)
expect_true(
  isTRUE(lp_composite_status(dat, xwalk, cover_threshold = 0.95)$is_composite[
    st$lctn_pr == "lp_boundary"
  ]),
  info = "...and raising the threshold to 0.95 flips it, so the knob is live"
)
expect_true(
  sum(lp_composite_status(dat, xwalk, cover_threshold = 0.99)$is_composite) ==
    3L,
  info = "threshold 0.99 catches true_comp + dominant + boundary, never single"
)
expect_true(
  sum(lp_composite_status(dat, xwalk, cover_threshold = 0.0)$is_composite) ==
    0L,
  info = "threshold 0 catches nothing — `<` cannot fire on a share"
)

# ===========================================================================
cat("\n[3] collapse: at most one row per input row, NEVER more\n")

col_all <- collapse_composite_lps(dat, xwalk, drop_composites = FALSE)
rep_all <- attr(col_all, "collapse_report")

expect_true(
  nrow(col_all) == nrow(dat),
  info = "drop_composites = FALSE keeps every input row — 5 in, 5 out"
)
expect_true(
  nrow(col_all) <= nrow(dat),
  info = "the invariant: output rows never exceed input rows"
)
expect_true(
  rep_all$n_rows_if_keep == 3L + 2L + 1L + 2L + 1L,
  info = "the report carries the `keep` counterfactual (9 rows) without a second run"
)
expect_true(
  all(table(col_all$location_period_id) == 1L),
  info = "exactly one row per retained LP-event"
)

# ===========================================================================
cat("\n[4] the dominant member is chosen by max H, not by input order\n")

expect_true(
  col_all$gid[col_all$location_period_id == "lp_true_comp"] == "AAA.2_1",
  info = "lp_true_comp collapses onto AAA.2_1 (H = 4000), not the first-listed AAA.1_1"
)
expect_true(
  col_all$gid[col_all$location_period_id == "lp_dominant"] == "BBB.2_1",
  info = "lp_dominant collapses onto BBB.2_1 (H = 9700), not the incoming centroid BBB.1_1"
)
expect_true(
  col_all$gid_centroid[col_all$location_period_id == "lp_dominant"] ==
    "BBB.1_1",
  info = "...and the incoming centroid gid is preserved as gid_centroid"
)
tie_xw <- mk_xw("lp_tie", c("TTT.2_1", "TTT.1_1"), c(5000, 5000), 2015)
tie_in <- tibble(
  location_period_id = "lp_tie",
  gid = "TTT.2_1",
  admin_level = "ADM1",
  year_seas = 2015L,
  suspected_cases = 100,
  pop = 10000
)
expect_true(
  collapse_composite_lps(tie_in, tie_xw, drop_composites = FALSE)$gid ==
    "TTT.1_1",
  info = "an exact H tie breaks on gid string order — deterministic, not join-order"
)

# ===========================================================================
cat("\n[5] NOTHING is scaled — the whole point of collapse vs apportion\n")

expect_true(
  near(sort(col_all$suspected_cases), sort(dat$suspected_cases)),
  info = "case counts pass through untouched — no multiplication by w"
)
expect_true(
  all(col_all$outbreak == 1L),
  info = "the occurrence indicator passes through untouched"
)
expect_true(
  near(sum(col_all$suspected_cases), sum(dat$suspected_cases)),
  info = "so total case mass is conserved trivially, not by a rounding accident"
)

# ===========================================================================
cat("\n[6] the denominator is P_l, so the attack rate stays Y_l / P_l\n")

expect_true(
  near(col_all$pop[col_all$location_period_id == "lp_true_comp"], 10000),
  info = "pop == P_l = sum_g H (10000), NOT the dominant member's H = 4000"
)
expect_true(
  near(col_all$pop[col_all$location_period_id == "lp_dominant"], 10000),
  info = "...same for lp_dominant: 10000, not 9700"
)
ap <- apportion_composite_cases(dat, xwalk)
ar_ap <- ap$suspected_cases[ap$location_period_id == "lp_true_comp"] /
  ap$pop[ap$location_period_id == "lp_true_comp"]
ar_col <- col_all$suspected_cases[
  col_all$location_period_id == "lp_true_comp"
] /
  col_all$pop[col_all$location_period_id == "lp_true_comp"]
expect_true(
  near(ar_col, unique(round(ar_ap, 12))) &&
    length(unique(round(ar_ap, 12))) == 1L,
  info = "the collapsed row's attack rate EQUALS every apportioned sibling's — w cancels"
)
expect_true(
  near(col_all$pop_lp[col_all$location_period_id == "lp_true_comp"], 10000),
  info = "the incoming pop is preserved as pop_lp, same convention as apportion"
)

# ===========================================================================
cat("\n[7] schema parity with the expansion path\n")

expect_true(
  all(
    c(
      "gid_centroid",
      "pop_lp",
      "pop_tier",
      "pop_year",
      "apportion_w",
      "n_apportion_members",
      "apportioned"
    ) %in%
      names(col_all)
  ),
  info = "every column apportion_composite_cases() emits is present"
)
expect_true(
  near(col_all$apportion_w, rep(1, nrow(col_all))) &&
    all(col_all$n_apportion_members == 1L) &&
    !any(col_all$apportioned),
  info = "apportion_w == 1, n_apportion_members == 1, apportioned == FALSE"
)
expect_true(
  all(
    col_all$pop_tier[col_all$location_period_id != "lp_absent"] ==
      "lp_collapsed"
  ) &&
    col_all$pop_tier[col_all$location_period_id == "lp_absent"] ==
      "unmatched_lp",
  info = "pop_tier distinguishes a collapsed row from an unmatched passthrough"
)
expect_true(
  identical(col_all$n_member_orig, c(3L, 2L, 1L, 2L, 1L)),
  info = "n_member_orig records the multiplicity that WOULD have been created"
)
expect_true(
  identical(col_all$collapsed, c(TRUE, TRUE, TRUE, TRUE, FALSE)),
  info = "`collapsed` flags the reduced rows; the unmatched passthrough is not one"
)

# ===========================================================================
cat("\n[8] drop_collapse: true composites removed, the rest collapsed\n")

dc <- collapse_composite_lps(dat, xwalk, drop_composites = TRUE)
rdc <- attr(dc, "collapse_report")

expect_true(
  nrow(dc) == 4L && !("lp_true_comp" %in% dc$location_period_id),
  info = "lp_true_comp is dropped; the other four survive"
)
expect_true(
  "lp_dominant" %in% dc$location_period_id,
  info = "lp_dominant SURVIVES — dropping keys on dominance, not multiplicity"
)
expect_true(
  identical(attr(dc, "collapse_dropped_lp"), "lp_true_comp"),
  info = "the dropped LP ids are returned, so callers can restate their gates"
)
expect_true(
  rdc$n_lp_dropped == 1L &&
    rdc$n_rows_dropped == 1L &&
    rdc$n_rows_in - rdc$n_rows_dropped == rdc$n_rows_out,
  info = "rows_out + rows_dropped == rows_in — the reporting block reconciles"
)
expect_true(
  near(sum(dc$suspected_cases), sum(dat$suspected_cases) - 1000),
  info = "dropped case mass equals exactly the dropped LP's cases (1000)"
)
expect_true(
  identical(
    attr(
      collapse_composite_lps(dat, xwalk, drop_composites = FALSE),
      "collapse_dropped_lp"
    ),
    character(0)
  ),
  info = "drop_composites = FALSE reports nothing dropped"
)

# ===========================================================================
cat("\n[9] drop (without collapse) = filter on dominance, then expand\n")

# This is what 03_*.R does for --composite_policy drop.
keep_rows <- !lp_composite_status(dat, xwalk)$is_composite
dr <- apportion_composite_cases(dat[keep_rows, , drop = FALSE], xwalk)

expect_true(
  nrow(dr) == 2L + 1L + 2L + 1L,
  info = "drop leaves 6 rows: the 3-way composite is gone, the 2-way fringe is NOT"
)
expect_true(
  nrow(dr) > nrow(dc),
  info = "drop still carries the multiplicity that drop_collapse removes"
)
expect_true(
  near(sum(dr$suspected_cases), sum(dat$suspected_cases) - 1000),
  info = "drop conserves cases among RETAINED LPs — same mass as drop_collapse"
)

# ===========================================================================
cat(
  "\n[10] keep is untouched — the .match_lp_members() extraction is behaviour-free\n"
)

expect_true(
  nrow(ap) == 3L + 2L + 1L + 2L + 1L,
  info = "keep still expands to 9 rows"
)
expect_true(
  near(sum(ap$suspected_cases), sum(dat$suspected_cases)),
  info = "keep still conserves cases across the expansion"
)
expect_true(
  all(
    c(
      "apportion_w",
      "n_apportion_members",
      "apportioned",
      "gid_centroid",
      "pop_lp",
      "pop_tier",
      "pop_year"
    ) %in%
      names(ap)
  ) &&
    !any(c("gid_cover", "collapsed", "n_member_orig") %in% names(ap)),
  info = "keep's schema is unchanged — collapse-only columns did not leak into it"
)

# ===========================================================================
cat("\n[11] silent-corruption guards fire\n")

expect_true(
  inherits(
    try(collapse_composite_lps(dat, xwalk %>% select(-H)), silent = TRUE),
    "try-error"
  ),
  info = "a crosswalk missing H is an error, not a silent no-op"
)
expect_true(
  inherits(
    try(collapse_composite_lps(dat, xwalk, lp_col = "nope"), silent = TRUE),
    "try-error"
  ),
  info = "an absent lp_col is an error, not zero matches"
)
expect_true(
  inherits(
    try(
      collapse_composite_lps(dat, xwalk, cover_threshold = 1.5),
      silent = TRUE
    ),
    "try-error"
  ),
  info = "a cover_threshold outside [0, 1] is an error — it is a share, not a count"
)
expect_true(
  nrow(collapse_composite_lps(dat[0, ], xwalk)) == 0L,
  info = "an empty input returns empty, without erroring"
)
expect_true(
  nrow(collapse_composite_lps(
    dat,
    xwalk,
    drop_composites = FALSE,
    keep_unmatched = FALSE
  )) ==
    4L,
  info = "keep_unmatched = FALSE drops the crosswalk-absent LP"
)
zero_xw <- xwalk %>% mutate(H = if_else(gid == "AAA.2_1", 0, H))
z <- collapse_composite_lps(dat, zero_xw, drop_composites = FALSE)
expect_true(
  z$gid[z$location_period_id == "lp_true_comp"] == "AAA.1_1" &&
    near(z$pop[z$location_period_id == "lp_true_comp"], 6000),
  info = "a zero-mass piece is excluded from BOTH the argmax and P_l"
)

# ===========================================================================
cat(
  "\n[12] tiling: the level an LP is READ at comes from geometry, not the corpus label\n"
)
#
# The bug all four policies inherited. The corpus's admin depth is NOT GADM's:
# Malawi's corpus "ADM2" is a district, which GADM calls ADM1 (GADM's ADM2 is
# the Traditional Authority). Reading that district at GADM ADM2 shatters it
# into its TAs, gid_cover reads the biggest TA's share of its own district, and
# `drop_collapse` deletes a perfectly ordinary district. 256 of 1410 corpus LPs
# were destroyed this way. The crosswalk now carries the geometry-derived
# `lp_level`; `.match_lp_members()` reads it, so one change covers both tracks and
# all four policies.
{
  # One district. GADM ADM1 = the district itself; GADM ADM2 = its 25 TAs.
  xw_mwi <- bind_rows(
    mk_xw("lp_mwi", "MWI.11_1", 2585480, 2015, level = "ADM1"),
    mk_xw(
      "lp_mwi",
      sprintf("MWI.11.%d_1", 1:25),
      c(0.394, rep((1 - 0.394) / 24, 24)) * 2585480,
      2015,
      level = "ADM2"
    )
  ) %>%
    mutate(lp_level = "ADM1") # what derive_lp_tiling_level() froze at 02c

  # The corpus calls it "ADM2" — the label that used to pick the tiling.
  dat_mwi <- tibble(
    location_period_id = "lp_mwi",
    gid = "MWI.11.1_1",
    admin_level = "ADM2",
    year_seas = 2015L,
    suspected_cases = 900,
    outbreak = 1L,
    pop = 2585480
  )

  st_derived <- lp_composite_status(dat_mwi, xw_mwi) # default
  st_label <- lp_composite_status(dat_mwi, xw_mwi, tiling = "corpus_label")

  expect_true(
    !isTRUE(st_derived$is_composite) && near(st_derived$gid_cover, 1),
    info = "derived tiling reads the district at GADM ADM1: cover 1, NOT composite"
  )
  expect_true(
    st_derived$n_member == 1L,
    info = "derived tiling sees ONE member, not the 25 TAs inside the district"
  )
  expect_true(
    isTRUE(st_label$is_composite) && near(st_label$gid_cover, 0.394, 1e-3),
    info = "corpus_label reproduces the bug exactly (cover 0.394, composite) -- side-by-side, not deleted"
  )

  # The consequence the whole fix exists for.
  keep_derived <- collapse_composite_lps(
    dat_mwi,
    xw_mwi,
    drop_composites = TRUE
  )
  keep_label <- collapse_composite_lps(
    dat_mwi,
    xw_mwi,
    drop_composites = TRUE,
    tiling = "corpus_label"
  )
  expect_true(
    nrow(keep_derived) == 1L && keep_derived$gid == "MWI.11_1",
    info = "drop_collapse RETAINS the district and puts it on its own GADM ADM1 gid"
  )
  expect_true(
    nrow(keep_label) == 0L,
    info = "under corpus_label the same district is dropped -- the 256-LP data loss"
  )
  expect_true(
    near(keep_derived$pop, 2585480),
    info = "the retained row carries the WHOLE district population, not one TA's"
  )

  # An LP the crosswalk has no lp_level for must not become unreadable.
  xw_na <- xw_mwi %>% mutate(lp_level = NA_character_)
  st_na <- lp_composite_status(dat_mwi, xw_na)
  expect_true(
    isTRUE(st_na$matched),
    info = "no derived level -> fall back to the corpus label, never zero matches"
  )

  # A crosswalk predating the fix has no column at all; behaviour is unchanged.
  st_old <- lp_composite_status(dat_mwi, xw_mwi %>% select(-lp_level))
  expect_true(
    isTRUE(st_old$is_composite),
    info = "a pre-fix crosswalk (no lp_level column) keeps the old behaviour exactly"
  )

  expect_true(
    inherits(
      try(lp_composite_status(dat_mwi, xw_mwi, tiling = "nope"), silent = TRUE),
      "try-error"
    ),
    info = "an unknown tiling value is an error, not a silent default"
  )
  expect_true(
    inherits(
      try(
        lp_composite_status(
          dat_mwi,
          xw_mwi %>%
            mutate(lp_level = if_else(gadm_level == "ADM1", "ADM1", "ADM2"))
        ),
        silent = TRUE
      ),
      "try-error"
    ),
    info = "two lp_level values for one LP is an error -- it must be one decision per LP"
  )
}

# ===========================================================================

test_done()
