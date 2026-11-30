# test_style_air.R — HARD: the R code is formatted as air formats it (air.toml).
#
# Usage:
#   Rscript analysis/tests/test_style_air.R
#
# Details:
#   Runs `air format --check` over the repo (air.toml: line width 80,
#   scratchpads excluded) and fails on any file air would change; fix with
#   `bash analysis/bash/tools/style.sh --fix`. SKIPs (passes) when air is not
#   installed, so a machine without the formatter can still run the suite.
#
# See: analysis/bash/tools/style.sh

source("analysis/tests/helpers.R")

cat("# R code formatted by air\n")

air <- Sys.which("air")
if (!nzchar(air)) {
  test_skip("air is not on PATH (https://posit-dev.github.io/air/)")
}
ver <- suppressWarnings(system2(air, "--version", stdout = TRUE, stderr = TRUE))
cat(sprintf("  %s\n", ver[1]))

expect_true(file.exists("air.toml"), info = "air.toml at the repo root")
out <- suppressWarnings(system2(
  air,
  c("format", "--check", "."),
  stdout = TRUE,
  stderr = TRUE
))
status <- attr(out, "status") %||% 0L
offenders <- trimws(sub("^\\s*-\\s*", "", grep("^\\s*- ", out, value = TRUE)))
expect_true(
  identical(as.integer(status), 0L),
  info = sprintf(
    "air format --check: every file formatted (%d to reformat%s)",
    length(offenders),
    if (length(offenders)) {
      paste0(": ", paste(head(offenders, 10), collapse = ", "))
    } else {
      ""
    }
  )
)

test_done()
