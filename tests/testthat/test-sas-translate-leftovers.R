# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# How the translator reads SELECTION (#506), where a %repeat rewrite stop goes
# when SAS refuses a job (#824), and what a step with SAS macros gives (#404).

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

test_that("one rejected or repeated SELECTION option is recorded once (#506)", {
  rows <- .left_screen("SELECTION NOPRINTS=1;")$untranslated$construct
  expect_equal(grep("NOPRINTS", rows, value = TRUE), "NOPRINTS=1")
  expect_equal(.hzr_selection_spec(c("FAST", "MAXVARS=2", "FAST"))$refuse,
               c("FAST", "MAXVARS"))
  robust <- .hzr_selection_spec(c("ROBUST", "ROBUST"))
  expect_equal(sum(robust$untranslated$construct == "ROBUST"), 1L)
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

test_that("a step with SAS macros gives one message and no fit (#404)", {
  msg_of <- function(x) tryCatch(eval(x$calls$refusal), warning = conditionMessage)
  # Each was a different failure: an error about EVENT, an R parse error, a
  # fit on a column named `&EV`, a screen at a value the job did not give.
  steps <- list(
    c("%HAZARD( PROC HAZARD DATA=D; &CENS; TIME TT; PARMS MUE=0.2; );", "&CENS"),
    c("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT; PARMS MUE=0.2; EARLY %VARS(A,B); );",
      "%VARS"),
    c("%HAZARD( PROC HAZARD DATA=D; EVENT &EV; TIME TT; PARMS MUE=0.2; );", "&EV"),
    c("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT; PARMS MUE=0.2; EARLY AGE; SELECTION SLE=&A SLS=&B; );",
      "&A, &B")
  )
  for (s in steps) {
    got <- .left_translate(s[[1L]])
    expect_identical(got$calls$fit, quote(fit <- NULL), info = s[[2L]])
    expect_identical(got$untranslated$construct, s[[2L]])
    expect_match(msg_of(got), paste0("uses SAS macros (", s[[2L]], ")"),
                 fixed = TRUE)
    expect_match(msg_of(got), "options mprint;", fixed = TRUE)
  }
  # An unspaced AND reads as a macro reference; the message says what to do,
  # and doing it translates the step.
  unspaced <- .left_translate(.left_job(rest = c("WHERE AGE>5&MALE=1;",
                                                 "EARLY AGE;")))
  expect_match(msg_of(unspaced), "put a space on each side", fixed = TRUE)
  spaced <- .left_translate(.left_job(rest = c("WHERE AGE>5 & MALE=1;",
                                               "EARLY AGE;")))
  expect_false("&MALE" %in% spaced$untranslated$construct)
  expect_identical(spaced$calls$fit[[3L]][[1L]], quote(hazard))
  # Known negatives: the %HAZARD wrapper itself, and text in quotes.
  plain <- .left_translate(.left_job())
  expect_identical(plain$calls$fit[[3L]][[1L]], quote(hazard))
  quoted <- .left_translate(.left_job(rest = c("EARLY AGE;", "TITLE 'A&B %C';")))
  expect_identical(quoted$calls$fit[[3L]][[1L]], quote(hazard))
})

test_that("a macro step does not stop the rest of the job (#404)", {
  got <- .left_translate(c(
    "%HAZARD( PROC HAZARD DATA=D OUTHAZ=L.ONE; EVENT &EV; TIME TT; PARMS MUE=0.2; );",
    "%HAZPRED( PROC HAZPRED DATA=G INHAZ=L.ONE OUT=P; TIME TT; );",
    .left_job()
  ))
  fits <- grep("^fit", names(got$calls), value = TRUE)
  expect_length(fits, 2L)
  expect_null(got$calls[[fits[1L]]][[3L]])
  expect_identical(got$calls[[fits[2L]]][[3L]][[1L]], quote(hazard))
  # The prediction from the untranslated fit is not made from the other one.
  preds <- got$calls[grepl("^pred", names(got$calls))]
  expect_false(any(grepl(fits[2L], vapply(preds, function(x) {
    paste(deparse(x), collapse = " ")
  }, ""), fixed = TRUE)))
})

test_that("a prediction never reads a fit a macro step replaced (#404)", {
  grid <- "DATA G; DO TT=1 TO 5; OUTPUT; END; RUN;"
  one <- "%HAZARD( PROC HAZARD DATA=D OUTHAZ=L.ONE; EVENT DEAD; TIME TT; PARMS MUE=0.2; );"
  pred <- "%HAZPRED( PROC HAZPRED DATA=G INHAZ=L.ONE OUT=P; TIME TT; );"
  # SAS runs the macro step, which rewrites L.ONE (or may, when the name is
  # itself a macro), so the first fit is not the one it predicts from.
  for (outhaz in c("L.ONE", "L.&NAME")) {
    macro <- paste0("%HAZARD( PROC HAZARD DATA=D2 OUTHAZ=", outhaz,
                    "; EVENT DEAD; TIME TT; PARMS MUE=0.2; EARLY &VARS; );")
    got <- .left_translate(c(one, macro, grid, pred))
    txt <- paste(deparse(got$calls$pred), collapse = " ")
    expect_match(txt, "SAS macros", info = outhaz)
    expect_no_match(txt, "did not run", info = outhaz)
    expect_no_match(txt, "predict(", fixed = TRUE, info = outhaz)
  }
  # The known negative: written before the plain fit, it changes nothing.
  got <- .left_translate(c(macro, one, grid, pred))
  expect_match(paste(deparse(got$calls$pred), collapse = " "), "predict(",
               fixed = TRUE)
})

test_that("macro code after a step is not the step's (#404)", {
  step <- "PROC HAZARD DATA=D OUTHAZ=L.ONE; EVENT DEAD; TIME TT; PARMS MUE=0.2;"
  for (job in list(c(step, "%LET Z=1;", "PROC PRINT; RUN;"),
                   c("%MACRO DOIT;", step, "%MEND DOIT;", "%DOIT;"))) {
    expect_identical(.left_translate(job)$calls$fit[[3L]][[1L]], quote(hazard))
  }
})

test_that("a macro in the PROC statement may write any OUTHAZ= (#404)", {
  grid <- "DATA G; DO TT=1 TO 5; OUTPUT; END; RUN;"
  one <- "%HAZARD( PROC HAZARD DATA=D OUTHAZ=L.ONE; EVENT DEAD; TIME TT; PARMS MUE=0.2; );"
  pred <- "%HAZPRED( PROC HAZPRED DATA=G INHAZ=L.ONE OUT=P; TIME TT; );"
  pred_after <- function(opts) {
    step <- paste0("%HAZARD( PROC HAZARD ", opts,
                   "; EVENT DEAD; TIME TT; PARMS MUE=0.2; EARLY &VARS; );")
    paste(deparse(.left_translate(c(one, step, grid, pred))$calls$pred),
          collapse = " ")
  }
  for (opts in c("DATA=D2 &OPTS", "DATA=D2 OUTHAZ=L.TWO %MORE")) {
    expect_no_match(pred_after(opts), "predict(", fixed = TRUE, info = opts)
  }
  # A macro that is another option's value, or in another statement, cannot.
  for (opts in c("DATA=&D2 OUTHAZ=L.TWO", "DATA=D2")) {
    expect_match(pred_after(opts), "predict(", fixed = TRUE, info = opts)
  }
})

test_that("a DATA step in the macro call around a skipped step is seen (#824)", {
  rewrite <- "data events; set events; x=1;"
  rep <- paste0("%repeat(in=bd, out=events, id=ccfid, eventype=ce, ",
                "iv_end=iv_end, rcensor=cn, event=ev);")
  step <- "PROC HAZARD DATA=events; EVENT &EV; TIME TT; PARMS MUE=0.2;"
  after <- .left_job(rest = NULL, data = "events")
  n_stops <- function(...) {
    sum(grepl("^rewrite", names(.left_translate(c(...))$calls)))
  }
  expect_gt(n_stops(rep, "%run(", rewrite, step, ");", after), 0L)
  expect_gt(n_stops("%run(", rep, rewrite, step, ");", after), 0L)
  expect_identical(n_stops(rep, "%run(", step, ");", after), 0L)
})

test_that("an %IF around a step is not a macro in it (#404)", {
  step <- "PROC HAZARD DATA=D; EVENT DEAD; TIME TT; PARMS MUE=0.2;"
  for (job in list(c("%IF 1 %THEN %DO;", step, "%END;"),
                   c("%IF 1 %THEN %DO;", step, "%END; %ELSE %DO;",
                     "PROC PRINT; RUN; %END;"))) {
    expect_identical(.left_translate(job)$calls$fit[[3L]][[1L]], quote(hazard))
  }
  # One inside the step decides what the step says.
  inside <- .left_translate(sub("PARMS", "%IF &A %THEN %DO; EARLY AGE; %END; PARMS",
                                step))
  expect_null(inside$calls$fit[[3L]])
  tail_if <- .left_translate(paste(step, "%IF &A %THEN %DO; EARLY AGE; %END;"))
  expect_null(tail_if$calls$fit[[3L]])
})
