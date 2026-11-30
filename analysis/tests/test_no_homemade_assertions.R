# test_no_homemade_assertions.R — HARD: test files assert with testthat
#   through helpers.R and end with test_done(); no homemade assertions.
#
# Usage:
#   Rscript analysis/tests/test_no_homemade_assertions.R
#
# Details:
#   Parse-based scan of analysis/tests/*.R (helpers excluded). Fails on: a
#   local expect*() / skip() / pass() definition, a counter bumped with `<<-`,
#   a label in a testthat argument slot that means something else (3rd
#   positional of expect_equal / expect_identical, 2nd of expect_error),
#   `tol =`, an expectation inside try() / tryCatch() (a failure would be
#   swallowed), and a file with expectations that does not end with
#   test_done() or calls quit() itself. Ratchet: KNOWN is empty.

source("analysis/tests/helpers.R")
source("analysis/tests/helpers_parse.R") # parse_data_of()

cat("# test files assert with testthat (no homemade assertions)\n")

KNOWN <- character(0) # "file:rule" entries; empty by design

HOMEMADE <- c("expect", "skip", "pass")
# positional slot that a label must not occupy, per expectation
LABEL_SLOT <- c(
  expect_equal = 3L,
  expect_identical = 3L,
  expect_error = 2L,
  expect_warning = 2L,
  expect_message = 2L
)

files <- setdiff(
  list.files("analysis/tests", pattern = "\\.R$", full.names = TRUE),
  file.path(
    "analysis/tests",
    c(
      "helpers.R",
      "helpers_parse.R",
      "helpers_synth.R",
      "run_all.R",
      "run_all_size.R"
    )
  )
)

# positional (unnamed) arguments of the call whose function token is row i
call_args <- function(pd, i) {
  call_id <- pd$parent[pd$id == pd$parent[i]]
  kids <- pd[pd$parent == call_id, ]
  kids <- kids[order(kids$line1, kids$col1), ]
  out <- list()
  cur <- NULL
  for (k in seq_len(nrow(kids))) {
    tk <- kids$token[k]
    if (tk == "'('") {
      cur <- list()
    } else if (!is.null(cur) && tk %in% c("','", "')'")) {
      out[[length(out) + 1]] <- cur
      cur <- list()
    } else if (!is.null(cur)) {
      cur[[length(cur) + 1]] <- kids[k, ]
    }
  }
  Filter(length, out)
}

ancestors <- function(pd, id) {
  a <- integer()
  repeat {
    id <- pd$parent[pd$id == id]
    if (!length(id) || id == 0) {
      break
    }
    a <- c(a, id)
  }
  a
}

found <- character()
hit <- function(f, rule, line) {
  found[[length(found) + 1]] <<- sprintf("%s:%s", basename(f), rule)
  cat(sprintf("  %s:%d  %s\n", basename(f), line, rule))
}

for (f in files) {
  pd <- parse_data_of(f)
  if (is.null(pd)) {
    hit(f, "unparseable", NA_integer_)
    next
  }
  term <- pd[pd$terminal, ]
  # 1. local assertion / skip definitions: `name <- function`
  for (k in which(term$token == "SYMBOL")) {
    nm <- term$text[k]
    if (!(nm %in% HOMEMADE || grepl("^expect", nm))) {
      next
    }
    nxt <- term[
      term$line1 > term$line1[k] |
        (term$line1 == term$line1[k] & term$col1 > term$col1[k]),
    ]
    nxt <- nxt[order(nxt$line1, nxt$col1), ][1:2, ]
    if (
      identical(nxt$token, c("LEFT_ASSIGN", "FUNCTION")) ||
        identical(nxt$token, c("EQ_ASSIGN", "FUNCTION"))
    ) {
      hit(f, paste0("defines ", nm, "()"), term$line1[k])
    }
  }
  # 2. counters bumped with <<-
  for (k in which(term$token == "LEFT_ASSIGN" & term$text == "<<-")) {
    prev <- term[term$line1 == term$line1[k] & term$col1 < term$col1[k], ]
    if (
      nrow(prev) && grepl("(?i)pass|fail", prev$text[nrow(prev)], perl = TRUE)
    ) {
      hit(f, "counter <<-", term$line1[k])
    }
  }
  # 3./4./5. argument slots, tol =, expectations inside try()/tryCatch()
  fc <- which(pd$token == "SYMBOL_FUNCTION_CALL")
  wrap_calls <- vapply(
    fc[pd$text[fc] %in% c("try", "tryCatch")],
    function(i) pd$parent[pd$id == pd$parent[i]],
    numeric(1)
  )
  n_expect <- 0L
  for (i in fc[grepl("^expect", pd$text[fc])]) {
    fn <- pd$text[i]
    n_expect <- n_expect + 1L
    args <- call_args(pd, i)
    pos <- 0L
    for (a in args) {
      if (a[[1]]$token == "SYMBOL_SUB") {
        if (a[[1]]$text == "tol") {
          hit(f, "tol =", a[[1]]$line1)
        }
        next
      }
      pos <- pos + 1L
      if (fn %in% names(LABEL_SLOT) && pos == LABEL_SLOT[[fn]]) {
        hit(f, paste0("positional label in ", fn, "()"), a[[1]]$line1)
      }
    }
    if (any(ancestors(pd, pd$id[i]) %in% wrap_calls)) {
      hit(f, paste0(fn, "() inside try/tryCatch"), pd$line1[i])
    }
  }
  # 6. ending
  if (n_expect > 0L) {
    top <- pd[pd$parent == 0 & pd$token != "COMMENT", ]
    top <- top[order(top$line1), ]
    last <- gsub("\\s", "", utils::getParseText(pd, top$id[nrow(top)]))
    # a file other tests source() keeps its body under
    # `if (sys.nframe() == 0L) { ... }`: its ending is the guard's last call
    guarded <- "^if\\(sys\\.nframe\\(\\)==0L?\\)\\{.*test_done\\(\\)\\}$"
    if (grepl(guarded, last)) {
      last <- "test_done()"
    }
    if (!identical(last, "test_done()")) {
      hit(f, "does not end with test_done()", top$line1[nrow(top)])
    }
    for (i in fc[pd$text[fc] == "quit"]) {
      hit(f, "calls quit() (use test_skip() / fail())", pd$line1[i])
    }
  }
}

found <- unique(found)
new <- setdiff(found, KNOWN)
stale <- setdiff(KNOWN, found)
expect_length(new, 0L)
expect_length(stale, 0L)
test_done()
