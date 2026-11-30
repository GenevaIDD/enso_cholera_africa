# test_nbr_rownorm_parity.R — fit-side vs simulator-side neighbour covariate.
#
# Usage:
#   Rscript analysis/tests/test_nbr_rownorm_parity.R
#
# Details:
#   Run from the project root. The occurrence fit's contagion columns
#   (build_contagion_table(), 03_prepare_occ.R) and the simulator kernels
#   (build_partition_nbr_kernel() -> v1 / spatPomp C) must yield the same
#   value for the same ADM1 activity; both go through build_nbr_kernel().
#   Pinned for every scale x partition, including a frame that is a strict
#   subset of its partition (unseen_adm1: restrict), where the row-normalising
#   denominator must still be the fit-time one. Inputs: the cached ADM1
#   distance matrix (make_adm1_dist_file()) and groupings/enso_grouping.csv.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(stringr)
})
source("analysis/utils/base.R")
source("analysis/utils/provenance.R")
source("analysis/utils/paths.R")
source("analysis/utils/config.R") # load_grouping()
source("analysis/utils/gid.R")
source("analysis/utils/spatial_contagion.R")
source("analysis/tests/helpers.R")
TOL <- 1e-12

dist_file <- make_adm1_dist_file()
if (!file.exists(dist_file)) {
  test_skip(paste0(dist_file, " not found (run 03_prepare_occ.R once)."))
}
D <- readRDS(dist_file)
reg <- load_grouping("enso_grouping")
reg <- reg[reg$iso3 %in% str_extract(rownames(D), "^[A-Z]{3}"), ]
grp <- "enso_south"
g_iso3 <- reg$iso3[reg$group == grp]
stopifnot(length(g_iso3) >= 2L)

# Synthetic lag-1 activity: every ADM1 in the matrix, 4 months, ~30% active.
set.seed(1L)
months <- seq(as.Date("2015-01-01"), by = "month", length.out = 4L)
active_long <- expand.grid(
  ADM1 = rownames(D),
  t_start = months,
  stringsAsFactors = FALSE
) %>%
  mutate(ongoing_outbreak_lag1 = runif(n()) < 0.3)

fit_tbl <- build_contagion_table(active_long, D, rhos = 500L, partition = reg)

cat("\n## 1. unpartitioned columns are unchanged by the partition argument\n")
fit_tbl0 <- build_contagion_table(active_long, D, rhos = 500L)
expect_true(
  identical(fit_tbl0, fit_tbl[, names(fit_tbl0)]),
  info = "raw/_rn columns byte-identical with and without `partition`"
)
expect_true(
  all(c("nbr_lag1_r500_pg", "nbr_lag1_r500_rn_pg") %in% names(fit_tbl)),
  info = "partitioned siblings written"
)
expect_true(
  all(
    fit_tbl$nbr_lag1_r500_rn_pg >= 0 & fit_tbl$nbr_lag1_r500_rn_pg <= 1 + TOL
  ),
  info = "_rn_pg bounded in [0, 1]"
)

# Simulator frame: the group's ADM1s, minus a third of them (unseen_adm1: restrict).
g_adm1 <- rownames(D)[str_extract(rownames(D), "^[A-Z]{3}") %in% g_iso3]
frame_adm1 <- sort(sample(g_adm1, ceiling(2 * length(g_adm1) / 3)))
frame_tu <- tibble(adm1_unit = frame_adm1)
# Units outside the frame must be inactive for numerators to agree (they never
# carry simulated activity); zero them in the reference activity too.
sim_month <- months[2L]
A <- active_long %>% filter(t_start == sim_month)
A_vec <- setNames(as.numeric(A$ongoing_outbreak_lag1), A$ADM1)
A_vec[!(names(A_vec) %in% frame_adm1)] <- 0
ref_long <- active_long %>%
  filter(t_start == sim_month) %>%
  mutate(ongoing_outbreak_lag1 = ADM1 %in% names(A_vec)[A_vec > 0])
ref <- build_contagion_table(ref_long, D, rhos = 500L, partition = reg) %>%
  filter(ADM1 %in% frame_adm1)

cat(
  "\n## 2. simulator kernel reproduces every fit-side column (frame subset of group)\n"
)
for (sc in c("raw", "rownorm")) {
  for (pt in c("none", "group")) {
    col <- nbr_covariate_name(500L, sc, pt)
    K <- build_partition_nbr_kernel(
      frame_tu,
      500L,
      scale = sc,
      partition = if (pt == "group") reg else NULL
    )
    sim <- setNames(nbr_from_adm1_active(A_vec[rownames(K)], K), rownames(K))
    want <- setNames(ref[[col]], ref$ADM1)[names(sim)]
    expect_true(
      max(abs(sim - want)) < TOL,
      info = sprintf(
        "%s: max |sim - fit| < %g (got %.2e)",
        col,
        TOL,
        max(abs(sim - want))
      )
    )
  }
}

cat("\n## 3. raw unpartitioned kernel is the pre-existing one\n")
K_raw <- build_partition_nbr_kernel(frame_tu, 500L)
K_old <- kernel_from_dist(D, 500L)[frame_adm1, frame_adm1]
diag(K_old) <- 0
expect_true(
  identical(unname(K_raw), unname(K_old)),
  info = "raw kernel identical to kernel_from_dist subset"
)

cat("\n## 4. resolve_nbr_spec parses the fit's FE name\n")
mk <- function(nm) {
  list(fe = matrix(0, 2, 2, dimnames = list(NULL, c("b_Intercept", nm))))
}
s0 <- resolve_nbr_spec(list(enable = FALSE), mk("nbr_lag1_r500"))
expect_true(!s0$use, info = "disabled flag -> use FALSE")
s1 <- resolve_nbr_spec(list(enable = TRUE, rho_km = 500L), mk("nbr_lag1_r500"))
expect_true(
  s1$use && s1$scale == "raw" && s1$partition == "none" && is.null(s1$registry),
  info = "raw term -> raw/none spec"
)
s2 <- resolve_nbr_spec(
  list(enable = TRUE, grouping_source = "enso_grouping"),
  mk("nbr_lag1_r500_rn_pg")
)
expect_true(
  s2$use &&
    s2$scale == "rownorm" &&
    s2$partition == "group" &&
    is.data.frame(s2$registry),
  info = "rn_pg term -> rownorm/group spec with registry"
)
expect_true(
  inherits(
    try(
      resolve_nbr_spec(list(enable = TRUE), mk("nbr_lag1_r500_rn_pg")),
      silent = TRUE
    ),
    "try-error"
  ),
  info = "partitioned term without grouping source -> error"
)
expect_true(
  inherits(
    try(
      resolve_nbr_spec(list(enable = TRUE, rho_km = 200L), mk("nbr_lag1_r500")),
      silent = TRUE
    ),
    "try-error"
  ),
  info = "config rho disagreeing with the fit's term -> error"
)
grp_arg <- list(
  draws_occ_by_group = list(a = mk("nbr_lag1_r500"), b = mk("nbr_lag1_r500_rn"))
)
expect_true(
  inherits(
    try(resolve_nbr_spec(list(enable = TRUE), NULL, grp_arg), silent = TRUE),
    "try-error"
  ),
  info = "groups with different nbr terms -> error"
)
expect_true(
  identical(
    resolve_use_nbr(list(enable = TRUE), mk("nbr_lag1_r500_rn_pg")),
    TRUE
  ),
  info = "resolve_use_nbr recognises the _pg term"
)

test_done()
