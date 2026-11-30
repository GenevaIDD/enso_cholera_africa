# test_helpers_testthat.R — HARD: helpers.R runs testthat (edition 3)
#   expectations that keep going after a failure and set the exit status.
#
# Usage:
#   Rscript analysis/tests/test_helpers_testthat.R
#
# Details:
#   Each case writes a small child script that sources helpers.R, runs it with
#   run_rscript() and checks its output and exit status: edition 3, a failure
#   that prints its diff and lets the file run on, no expectations = exit 1,
#   test_skip() = exit 0, a second source() not doubling the counts.

source("analysis/tests/helpers.R")

child <- function(body) {
  f <- tempfile(fileext = ".R")
  writeLines(c('source("analysis/tests/helpers.R")', body), f)
  r <- run_rscript(f)
  unlink(f)
  r
}
has <- function(r, pattern) any(grepl(pattern, r$out))

r <- child(c('cat("edition", testthat::edition_get(), "\\n")', "test_done()"))
expect_true(has(r, "^edition 3"), info = "edition 3 inside a test file")
expect_equal(r$status, 1L, info = "a file with no expectation exits 1")

r <- child(c(
  'expect_equal(c(a = 1), c(b = 1), info = "names differ")',
  "expect_true(TRUE)",
  'cat("reached end\\n")',
  "test_done()"
))
expect_true(has(r, "FAIL"), info = "a failure is printed")
expect_true(has(r, "names\\(actual\\)"), info = "with the waldo diff")
expect_true(has(r, "names differ"), info = "and its info text")
expect_true(has(r, "reached end"), info = "the file runs on after a failure")
expect_true(has(r, "^1 pass, 1 fail"), info = "both expectations counted")
expect_equal(r$status, 1L, info = "a failure exits 1")

r <- child(c("expect_true(TRUE)", "expect_equal(1, 1)", "test_done()"))
expect_equal(r$status, 0L, info = "all passing exits 0")

r <- child(c(
  "expect_true(FALSE)",
  'test_skip("no data")',
  'cat("not reached\\n")'
))
expect_true(has(r, "^SKIP: no data"), info = "test_skip prints its reason")
expect_false(has(r, "not reached"), info = "test_skip ends the file")
expect_equal(r$status, 1L, info = "test_skip keeps an earlier failure")

r <- child(c('test_skip("no data")'))
expect_equal(r$status, 0L, info = "test_skip alone exits 0")

r <- child(c(
  'source("analysis/tests/helpers.R")',
  "expect_true(TRUE)",
  "test_done()"
))
expect_true(has(r, "^1 pass, 0 fail"), info = "a second source() counts once")

r <- child(c(
  "library(dplyr, warn.conflicts = FALSE)",
  'd <- select(data.frame(ab = 1, cd = 2), matches("^a"))',
  'expect_identical(names(d), "ab")',
  'expect_true(exists("fail") && !is.null(body(fail)), info = "own fail()")',
  "test_done()"
))
expect_equal(r$status, 0L, info = "testthat masks no tidyselect helper")

test_done()
