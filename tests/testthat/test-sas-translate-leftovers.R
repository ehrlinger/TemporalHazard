# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# What the translator records and emits for SELECTION, PARMS and phase
# statements that hold a macro or a value it cannot use (#431, #506, #560),
# and where a %repeat rewrite stop goes when SAS refuses a job (#824).

.left_job <- function(parms = "PARMS MUE=0.2 THALF=0.3 NU=1 M=0.5;",
                      rest = "EARLY AGE;", before = NULL, data = "D") {
  c(before,
    paste0("%HAZARD( PROC HAZARD DATA=", data, "; EVENT DEAD; TIME TT;"),
    parms, rest, ");")
}

.left_translate <- function(...) {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(c(...), f)
  suppressWarnings(hzr_translate_sas(f))
}

.left_screen <- function(sel) {
  .left_translate(.left_job(rest = c("EARLY AGE;", sel)))
}

test_that("a flag given a macro value is a syntax error, not an unknown (#431)", {
  parms <- "PARMS MUE=0.2 THALF=0.3 NU=1 M=0.5 FIXNU=&X;"
  got <- .left_translate(.left_job(parms, rest = NULL))
  row <- got$untranslated[got$untranslated$construct == "FIXNU=&X", ]
  expect_equal(nrow(row), 1L)
  expect_match(row$reason, "FIXNU takes no value")
  # A value operand is still SAS's to expand.
  got <- .left_translate(.left_job("PARMS MUE=0.2 THALF=0.3 NU=&X M=0.5;",
                                   rest = NULL))
  row <- got$untranslated[got$untranslated$construct == "NU=&X", ]
  expect_match(row$reason, "cannot tell what it becomes")
})

test_that("only the last MAXSTEPS decides whether the screen runs (#506)", {
  runs <- .left_screen("SELECTION MAXSTEPS=-1; SELECTION MAXSTEPS=5;")
  expect_equal(runs$calls$fit[[3L]][[1L]], quote(hzr_stepwise))
  expect_equal(runs$calls$fit[[3L]]$max_steps, 5)
  refused <- .left_screen("SELECTION MAXSTEPS=5; SELECTION MAXSTEPS=-1;")
  expect_match(paste(deparse(refused$calls$fit), collapse = ""),
               "refuses a negative MAXSTEPS")
  # SAS tests the value before it truncates it.
  expect_equal(.hzr_selection_spec("MAXSTEPS=-0.5")$refuse, "MAXSTEPS=-0.5")
})

test_that("a macro in SELECTION is named with the value the screen uses (#506)", {
  got <- .left_screen("SELECTION SLE=0.05; SELECTION SLE=&LEV;")
  expect_equal(got$calls$fit[[3L]]$slentry, 0.05)
  row <- got$untranslated[got$untranslated$construct == "SLE=&LEV", ]
  expect_match(row$reason, "the screen uses SLENTRY=0.05", fixed = TRUE)

  got <- .left_screen("SELECTION SLE &X;")
  expect_equal(got$calls$fit[[3L]]$slentry, 0.3)
  row <- got$untranslated[got$untranslated$construct == "SLE &X", ]
  expect_match(row$reason, "the screen uses SLENTRY=0.3", fixed = TRUE)
  # The macro may expand to `= NUMBER`, so nothing says the job is refused.
  expect_null(got$calls$refusal)
  # The value named is the one left after PROC HAZARD's own clamps.
  used <- function(sel, op) {
    got <- .left_screen(sel)
    list(call = got$calls$fit[[3L]],
         row = got$untranslated$reason[got$untranslated$construct == op])
  }
  x <- used("SELECTION SLE=5; SELECTION SLE=&X;", "SLE=&X")
  expect_equal(x$call$slentry, 0.3)
  expect_match(x$row, "the screen uses SLENTRY=0.3", fixed = TRUE)
  x <- used("SELECTION MOVE=3 NOSW; SELECTION MOVE=&X;", "MOVE=&X")
  expect_equal(x$call$max_move, 1)
  expect_match(x$row, "the screen uses MOVE=1", fixed = TRUE)
  # Known positive: a number without `=` is refused.
  expect_false(is.null(.left_screen("SELECTION SLE 0.2;")$calls$refusal))
})

test_that("a macro value does not lift a cap or a syntax error (#506)", {
  # Every number MAXVARS can hold caps the screen or stops the job.
  for (sel in c("SELECTION MAXVARS=&N;", "SELECTION MAXVARS &N;")) {
    got <- .left_screen(sel)
    expect_match(paste(deparse(got$calls$fit), collapse = ""),
                 "SELECTION carries MAXVARS", info = sel)
  }
  # No expansion of `&X` removes the `=` from a keyword that takes no value.
  got <- .left_screen("SELECTION BACKWARD=&X;")
  expect_equal(got$calls$fit[[3L]]$direction, "backward")
  expect_equal(got$calls$fit[[3L]]$slstay, 0.05)
  expect_false(is.null(got$calls$refusal))
  row <- got$untranslated[got$untranslated$construct == "BACKWARD=&X", ]
  expect_match(row$reason, "takes none")
})

test_that("one rejected or repeated SELECTION option is recorded once (#506)", {
  rows <- .left_screen("SELECTION NOPRINTS=1;")$untranslated$construct
  expect_equal(grep("NOPRINTS", rows, value = TRUE), "NOPRINTS=1")
  expect_equal(.hzr_selection_spec(c("FAST", "MAXVARS=2", "FAST"))$refuse,
               c("FAST", "MAXVARS"))
  robust <- .hzr_selection_spec(c("ROBUST", "ROBUST"))
  expect_equal(sum(robust$untranslated$construct == "ROBUST"), 1L)
})

test_that("a call inside %NRSTR() is text, so its empty item is seen (#560)", {
  empty <- function(stmt) {
    rows <- .left_translate(.left_job(rest = stmt))$untranslated$reason
    any(grepl("needs at least one variable", rows))
  }
  expect_true(empty("EARLY %NRSTR(%F(A,,B));"))
  # SAS runs these calls, and an empty macro argument is valid.
  expect_false(empty("EARLY %F(A,,B);"))
  expect_false(empty("EARLY %STR(%F(A,,B));"))
  # %NRBQUOTE() runs the call and masks its result; only %NRSTR() stops it.
  expect_false(empty("EARLY %NRBQUOTE(%F(A,,B));"))
  expect_equal(.hzr_sas_split_items("%NRBQUOTE(%F(A,B)),C"),
               c("%NRBQUOTE(%F(A,B))", "C"))
  expect_equal(.hzr_sas_split_items("%NRSTR(%F(A,B)),C"),
               c("%NRSTR(%F(A", "B))", "C"))
  expect_equal(.hzr_sas_split_items("%STR(%F(A,B)),C"),
               c("%STR(%F(A,B))", "C"))
})

test_that("a %repeat rewrite stop skips a job SAS refuses (#824)", {
  before <- c(
    paste0("%repeat(in=bd, out=events, id=ccfid, eventype=ce, iv_end=iv_end, ",
           "rcensor=cn, event=ev);"),
    "data events; set events; x=1;"
  )
  # SETG3910: no phase can be built, so the job's fit is NULL.
  refused <- "PARMS MUL=0.2 TAU=1 GAMMA=0 FIXGAMMA ETA=1;"
  runs <- "PARMS MUE=0.2 THALF=0.3 NU=1 M=0.5;"
  job <- function(parms, before = NULL) {
    .left_job(parms, rest = NULL, before = before, data = "events")
  }
  n_stops <- function(x) sum(grepl("^rewrite", names(x$calls)))

  # Known positive: a job SAS runs gets the stop.
  expect_equal(n_stops(.left_translate(job(runs, before))), 1L)

  got <- .left_translate(job(refused, before))
  expect_identical(got$calls$fit, quote(fit <- NULL))
  expect_equal(n_stops(got), 0L)
  # The next job that reads the data still gets it, ahead of its own fit.
  got <- .left_translate(c(job(refused, before), job(runs)))
  expect_equal(n_stops(got), 1L)
  nms <- names(got$calls)
  fits <- grep("^fit", nms)
  expect_length(fits, 2L)
  stop_at <- grep("^rewrite", nms)
  expect_gt(stop_at, fits[1L])
  expect_lt(stop_at, fits[2L])
})
