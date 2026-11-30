# helpers.R — the shared test setup every test file sources: testthat
#   expectations with a keep-going counter, plus test runners.
#
# Provides:
#   expect_*()       testthat's expectations (edition 3), attached
#   test_done()      print the counts; exit 1 on a failure or no expectations
#   test_skip()      skip the rest of the file (exit 0), through test_done()
#   fail()           hard-fail gate: message, then quit(status = 1)
#   run_rscript()    run an R CLI, capture output + status
#   legacy_names()   old code replayed from git history
#
# Details:
#   source("analysis/tests/helpers.R") at the top level of a test file (never
#   inside suppressMessages() or another wrapper: globalCallingHandlers()
#   refuses to register under a handler), then call expect_*() directly and
#   end the file with test_done(). A failed expectation prints testthat's
#   message and the file runs on; test_done() exits 1 if any failed. Give an
#   expectation its description with `info =`. A failed expectation is an
#   error condition, so never call one inside try() or tryCatch(error =).

# Only the expect*() family is attached, so testthat's other exports
# (fail(), skip(), matches(), is_null(), ...) never mask anything.
suppressPackageStartupMessages(library(
  testthat,
  include.only = grep(
    "^expect",
    getNamespaceExports("testthat"),
    value = TRUE
  )
))
# local_edition() does not outlive source(); testthat reads this variable.
Sys.setenv(TESTTHAT_EDITION = "3")

# --- keep-going counter ----------------------------------------------------
# testthat signals every expectation; outside test_that() a failure offers a
# "continue_test" restart, which the handler takes so the file runs on. The
# guard keeps a second source() from registering the handlers twice.
if (!exists(".tt", envir = globalenv(), inherits = FALSE)) {
  assign(".tt", new.env(), envir = globalenv())
  .tt$pass <- 0L
  .tt$fail <- 0L
  .tt$failed <- character()
  .tt$skipped <- FALSE
  globalCallingHandlers(
    expectation_success = function(e) {
      .tt$pass <- .tt$pass + 1L
    },
    expectation_failure = function(e) {
      msg <- conditionMessage(e)
      .tt$fail <- .tt$fail + 1L
      .tt$failed <- c(.tt$failed, strsplit(msg, "\n")[[1]][1])
      cat("  FAIL  ", gsub("\n", "\n        ", msg), "\n", sep = "")
      invokeRestart("continue_test")
    }
  )
}

# --- test_done() — end of every test file -----------------------------------
# Exit 1 when an expectation failed, or when none ran (a file that silently
# stopped asserting), unless test_skip() ended it.
test_done <- function() {
  cat(sprintf("\n%d pass, %d fail\n", .tt$pass, .tt$fail))
  if (.tt$fail > 0) {
    cat("Failed:\n", paste0("  - ", .tt$failed, "\n"), sep = "")
  }
  none <- .tt$pass + .tt$fail == 0L && !.tt$skipped
  if (none) {
    message("FAIL: no expectation ran")
  }
  quit(status = if (.tt$fail > 0 || none) 1L else 0L)
}

# --- test_skip(reason) — stop early without losing earlier failures ---------
test_skip <- function(reason) {
  cat("SKIP: ", reason, "\n", sep = "")
  .tt$skipped <- TRUE
  test_done()
}

# --- fail(msg) — hard-fail gate style (message + quit) --------------------
fail <- function(msg) {
  message("FAIL: ", msg)
  quit(status = 1)
}

# --- run_rscript(script, args) — run an R CLI, capture output + status -----
# For tests that drive a CLI end to end (e.g. deploy_prod_run.R --stage ...).
# Returns list(out = stdout+stderr lines, status = exit code).
run_rscript <- function(script, args = character()) {
  out <- suppressWarnings(system2(
    "Rscript",
    c(script, args),
    stdout = TRUE,
    stderr = TRUE
  ))
  status <- attr(out, "status")
  list(out = out, status = if (is.null(status)) 0L else status)
}

# --- legacy_names(env) — old code replayed from git history ----------------
# Tests that source a pinned older version of a module (git show <rev>:...)
# get code written before the camelCase -> snake_case function rename
# (fixtures/function_renames.csv). In that code's environment, bind the new
# name to each old function it defines, and each old name it calls to today's
# function, so both spellings resolve. Returns env invisibly.
legacy_names <- function(env) {
  m <- utils::read.csv(
    "analysis/tests/fixtures/function_renames.csv",
    stringsAsFactors = FALSE
  )
  for (i in seq_len(nrow(m))) {
    o <- m$old[i]
    n <- m$new[i]
    if (exists(o, envir = env, inherits = FALSE)) {
      assign(n, get(o, envir = env), envir = env)
    } else if (exists(n, mode = "function")) {
      assign(o, get(n, mode = "function"), envir = env)
    }
  }
  invisible(env)
}
