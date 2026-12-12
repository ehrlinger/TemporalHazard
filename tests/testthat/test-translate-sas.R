test_that("a job with no recognisable block errors and writes nothing", {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(c("DATA X; SET Y;", "PROC PRINT;"), f)
  out <- withr::local_tempdir()
  expect_error(hzr_translate_sas(f, out_dir = out), "no SAS statements|no HAZARD")
  expect_length(list.files(out, pattern = "[.]qmd$"), 0L)
})

test_that("librefs resolves an INHAZ that no translated job wrote", {
  f <- withr::local_tempfile(fileext = ".sas")
  # The grid DATA step is load bearing: a DATA= grid the translator cannot
  # build is refused, and the refusal is itself a stop() chunk, so without it
  # the "no stop()" assertion below would be about the wrong stop().
  writeLines(paste(
    "DATA P; DO MONTHS=1 TO 12 BY 1; OUTPUT; END;",
    "%HAZPRED( PROC HAZPRED DATA=P INHAZ=EX.HZD OUT=P; TIME MONTHS; );"
  ), f)
  out <- withr::local_tempdir()
  job <- hzr_translate_sas(f, out_dir = out, librefs = c(EX = "estimates"))
  qmd <- readLines(file.path(out, sub("[.]sas$", ".qmd", basename(f))))
  expect_true(any(grepl("hzr_read_outhaz", qmd, fixed = TRUE)))
  expect_false(any(grepl("stop(", qmd, fixed = TRUE)))
})

test_that("without librefs an unresolved INHAZ warns and emits stop()", {
  f <- withr::local_tempfile(fileext = ".sas")
  # Translatable grid, so the stop() this asserts on can only be the
  # unresolved INHAZ -- a refused grid emits a stop() of its own.
  writeLines(paste(
    "DATA P; DO MONTHS=1 TO 12 BY 1; OUTPUT; END;",
    "%HAZPRED( PROC HAZPRED DATA=P INHAZ=EX.HZD OUT=P; TIME MONTHS; );"
  ), f)
  out <- withr::local_tempdir()
  expect_warning(hzr_translate_sas(f, out_dir = out), "unresolved")
  qmd <- readLines(file.path(out, sub("[.]sas$", ".qmd", basename(f))))
  expect_true(any(grepl("stop(", qmd, fixed = TRUE)))
  expect_true(any(grepl("EX.HZD", qmd, fixed = TRUE)))
})

test_that("a malformed librefs is rejected with a clear error", {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines("%HAZPRED( PROC HAZPRED DATA=P INHAZ=EX.HZD OUT=P; TIME MONTHS; );", f)
  expect_error(hzr_translate_sas(f, librefs = "estimates"), "named character vector")
  expect_error(hzr_translate_sas(f, librefs = c(EX = 1)), "named character vector")
  # An NA name used to pass: nzchar() defaults to keepNA = FALSE, so
  # nzchar(NA_character_) is TRUE and any(!nzchar(...)) never sees it. The
  # validation now rejects it with the same message the empty-name case gets.
  na_named <- c(EX = "estimates", "other")
  names(na_named)[2] <- NA
  expect_error(hzr_translate_sas(f, librefs = na_named),
               "named character vector")
  expect_error(hzr_translate_sas(f, librefs = c(EX = "estimates", "")),
               "named character vector")
})

test_that("a block missing both EVENT and ICENSOR fails cleanly, naming the file", {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(
    "%HAZARD( PROC HAZARD DATA=X; TIME T; PARMS MUE=1 THALF=1; );",
    f
  )
  err <- tryCatch(hzr_translate_sas(f), error = function(e) e)
  expect_s3_class(err, "error")
  expect_true(grepl(basename(f), conditionMessage(err), fixed = TRUE))
  expect_true(grepl("EVENT", conditionMessage(err), fixed = TRUE))
})

test_that("a hazard() call with data= gets a loud missing-data guard chunk, first", {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(
    "%HAZARD( PROC HAZARD DATA=AVCS; EVENT DEAD; TIME T; PARMS MUE=1 THALF=1; );",
    f
  )
  out <- withr::local_tempdir()
  job <- hzr_translate_sas(f, out_dir = out)

  expect_identical(names(job$calls)[[1L]], "data")
  expect_true(any(grepl("exists(\"AVCS\", mode = \"list\", inherits = FALSE)",
                         deparse(job$calls$data, width.cutoff = 500L),
                         fixed = TRUE)))

  qmd <- readLines(file.path(out, sub("[.]sas$", ".qmd", basename(f))))
  expect_true(any(grepl("AVCS", qmd, fixed = TRUE)))
  data_line <- grep("label: data", qmd, fixed = TRUE)
  fit_line <- grep("label: fit", qmd, fixed = TRUE)
  expect_length(data_line, 1L)
  expect_length(fit_line, 1L)
  expect_true(data_line < fit_line)
})

test_that("the missing-data guard is not satisfied by a base function's name (#499)", {
  # DATA=D used to pass exists() through stats::D, and the fit then failed
  # on a function where a data frame belonged.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(
    "%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME T; PARMS MUE=1 THALF=1; );",
    f
  )
  job <- hzr_translate_sas(f, out_dir = withr::local_tempdir())
  guard <- job$calls$data
  expect_error(eval(guard, new.env(parent = globalenv())),
               "This job read D from a SAS DATA step", fixed = TRUE)
  e <- new.env(parent = globalenv())
  e$D <- data.frame(DEAD = 1, T = 1)
  expect_no_error(eval(guard, e))
  # Nor by a `datasets` frame of the name: DATA=CO2 is the job's own data.
  writeLines(
    "%HAZARD( PROC HAZARD DATA=CO2; EVENT DEAD; TIME T; PARMS MUE=1 THALF=1; );",
    f
  )
  job <- hzr_translate_sas(f, out_dir = withr::local_tempdir())
  expect_true(exists("CO2", mode = "list"))
  expect_error(eval(job$calls$data, new.env(parent = globalenv())),
               "This job read CO2 from a SAS DATA step", fixed = TRUE)
  e <- new.env(parent = globalenv())
  e$CO2 <- data.frame(DEAD = 1, T = 1)
  expect_no_error(eval(job$calls$data, e))
  # A frame in the global environment satisfies it from a child environment,
  # as a document rendered into a fresh env under globalenv() would see it.
  withr::defer(rm("CO2", envir = globalenv()))
  assign("CO2", data.frame(DEAD = 1, T = 1), envir = globalenv())
  expect_no_error(eval(job$calls$data, new.env(parent = globalenv())))
})

test_that("a bare `PROC HAZARD;` is found as a block (#474)", {
  # With a space before the `;` it was already found, and without one the
  # job stopped with "no HAZARD or HAZPRED block found". Found, it meets the
  # same no-DATA= refusal as the spaced form, which is the %HAZARD macro's.
  f <- withr::local_tempfile(fileext = ".sas")
  for (proc in c("PROC HAZARD;", "PROC HAZARD ;")) {
    writeLines(paste("%HAZARD(", proc,
                     "EVENT DEAD; TIME T; PARMS MUE=1 THALF=1; );"), f)
    job <- suppressWarnings(hzr_translate_sas(f))
    # SAS does not run it, so the fit is NULL under a warning (#435).
    expect_identical(names(job$calls), c("refusal", "fit"))
    expect_null(job$calls$fit[[3L]])
    expect_warning(eval(job$calls$refusal), "names no DATA= dataset",
                   fixed = TRUE)
  }
})

test_that("hzr_translate_sas parses the packaged example without writing when out_dir is NULL", {
  f <- system.file("extdata", "hz-example.sas", package = "TemporalHazard")
  # The example carries QUASI and CONDITION=14, which hazard() has no
  # equivalent for, so they are recorded and the translator says so (#384).
  expect_warning(job <- hzr_translate_sas(f),
                 "2 untranslated construct(s) in hz-example.sas: QUASINEWTON, CONDITION",
                 fixed = TRUE)
  expect_s3_class(job, "hzr_sas_job")
  expect_true(job$coverage$tokens_seen > 0L)
})

test_that("a librefs-resolved INHAZ emits a path with a real extension", {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(
    "%HAZPRED( PROC HAZPRED DATA=P INHAZ=EX.HZD OUT=P; TIME MONTHS; );", f)
  out <- withr::local_tempdir()
  suppressWarnings(hzr_translate_sas(f, out_dir = out, librefs = c(EX = "est")))
  qmd <- readLines(list.files(out, pattern = "[.]qmd$", full.names = TRUE))
  line <- grep("hzr_read_outhaz", qmd, value = TRUE)
  expect_length(line, 1L)
  # The emitted path must be one hzr_read_outhaz() can actually dispatch on.
  expect_match(line, "\\.(sas7bdat|rds)")
})

test_that("a librefs value that already carries an .rds extension is used verbatim", {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(
    "%HAZPRED( PROC HAZPRED DATA=P INHAZ=EX.HZD OUT=P; TIME MONTHS; );", f)
  out <- withr::local_tempdir()
  suppressWarnings(hzr_translate_sas(
    f, out_dir = out, librefs = c(EX = "estimates/hzdeath.rds")))
  qmd <- readLines(list.files(out, pattern = "[.]qmd$", full.names = TRUE))
  line <- grep("hzr_read_outhaz", qmd, value = TRUE)
  expect_length(line, 1L)
  expect_true(any(grepl("estimates/hzdeath.rds", line, fixed = TRUE)))
  # No file.path() re-derivation from the member name when the librefs
  # value already names the file directly -- no separate ".sas7bdat" form.
  expect_false(any(grepl("sas7bdat", line, fixed = TRUE)))
})

test_that("a two-PROC-HAZARD job yields two distinct fit calls, not one dropped", {
  # This is the package's signature defect: a second block of the same kind
  # silently overwrote the first. Both fits must survive, under distinct,
  # stable names, and both must actually appear in the emitted .qmd.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste(
    "%HAZARD( PROC HAZARD DATA=X OUTHAZ=A; EVENT DEAD; TIME T;",
    "PARMS MUE=1 THALF=1; );",
    "%HAZARD( PROC HAZARD DATA=X OUTHAZ=B; EVENT DEAD; TIME T;",
    "PARMS MUE=2 THALF=2; );"
  ), f)
  out <- withr::local_tempdir()
  job <- hzr_translate_sas(f, out_dir = out)

  expect_true(all(c("fit", "fit_2") %in% names(job$calls)))
  expect_equal(job$outhaz, c("A", "B"))
  # The two fits must not be identical calls -- otherwise the second block
  # would still be silently dropped in substance, even under a new name.
  expect_false(identical(job$calls$fit, job$calls$fit_2))

  qmd <- readLines(file.path(out, sub("[.]sas$", ".qmd", basename(f))))
  expect_length(grep("^#\\| label: fit$", qmd), 1L)
  expect_length(grep("^#\\| label: fit_2$", qmd), 1L)
  expect_true(any(grepl("t_half = 1", qmd, fixed = TRUE)))
  expect_true(any(grepl("t_half = 2", qmd, fixed = TRUE)))
})

test_that("a three-HAZPRED job yields three predict calls", {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste(
    "%HAZPRED( PROC HAZPRED DATA=P INHAZ=EX.A OUT=P NOHAZ; TIME MONTHS; );",
    "%HAZPRED( PROC HAZPRED DATA=P INHAZ=EX.B OUT=P NOHAZ; TIME MONTHS; );",
    "%HAZPRED( PROC HAZPRED DATA=P INHAZ=EX.C OUT=P NOHAZ; TIME MONTHS; );"
  ), f)
  out <- withr::local_tempdir()
  job <- suppressWarnings(hzr_translate_sas(f, out_dir = out))

  expect_equal(names(job$calls), c("pred", "pred_2", "pred_3"))

  qmd <- readLines(file.path(out, sub("[.]sas$", ".qmd", basename(f))))
  expect_length(grep("^#\\| label: pred$", qmd), 1L)
  expect_length(grep("^#\\| label: pred_2$", qmd), 1L)
  expect_length(grep("^#\\| label: pred_3$", qmd), 1L)
})

test_that("several fits with the same OUTHAZ resolve predict() positionally", {
  # Two PROC HAZARD blocks that both write OUTHAZ=OUTEST -- SAS semantics:
  # the second write overwrites the dataset the first one wrote. A HAZPRED
  # block that appears between them must reference the first fit; one after
  # both must reference the second. This is not "ambiguous": document order
  # of the blocks fully determines it.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste(
    "DATA P; DO MONTHS=1 TO 12 BY 1; OUTPUT; END;",
    "%HAZARD( PROC HAZARD DATA=X OUTHAZ=OUTEST; EVENT DEAD; TIME T;",
    "PARMS MUE=1 THALF=1; );",
    "%HAZPRED( PROC HAZPRED DATA=P INHAZ=OUTEST OUT=P NOHAZ; TIME MONTHS; );",
    "%HAZARD( PROC HAZARD DATA=X OUTHAZ=OUTEST; EVENT DEAD; TIME T;",
    "PARMS MUE=2 THALF=2; );",
    "%HAZPRED( PROC HAZPRED DATA=P INHAZ=OUTEST OUT=P NOHAZ; TIME MONTHS; );"
  ), f)
  job <- suppressWarnings(hzr_translate_sas(f))

  expect_equal(job$calls$pred[[2L]], as.name("fit"))
  expect_equal(job$calls$pred_2[[2L]], as.name("fit_2"))
  # Neither is a genuine ambiguity: the same-job resolution above is
  # deterministic, so no "ambiguous" row is expected here.
  expect_false(any(grepl("ambiguous", job$untranslated$reason)))
})

test_that("an INHAZ that matches none of several local OUTHAZ is recorded ambiguous", {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste(
    "DATA P; DO MONTHS=1 TO 12 BY 1; OUTPUT; END;",
    "%HAZARD( PROC HAZARD DATA=X OUTHAZ=A; EVENT DEAD; TIME T;",
    "PARMS MUE=1 THALF=1; );",
    "%HAZARD( PROC HAZARD DATA=X OUTHAZ=B; EVENT DEAD; TIME T;",
    "PARMS MUE=2 THALF=2; );",
    "%HAZPRED( PROC HAZPRED DATA=P INHAZ=EX.C OUT=P NOHAZ; TIME MONTHS; );"
  ), f)
  job <- suppressWarnings(hzr_translate_sas(f))

  # Falls back to `fit` rather than guessing which local fit was meant.
  expect_equal(job$calls$pred[[2L]], as.name("fit"))
  expect_true(any(grepl("ambiguous", job$untranslated$reason)))
})

test_that("a corpus round-trip on hz.te123.OMC.sas preserves both HAZARD and both HAZPRED blocks", {
  skip_on_cran()
  repo <- Sys.getenv("HAZARD_REPO", "~/Documents/GitHub/hazard")
  f <- file.path(path.expand(repo), "examples", "hz.te123.OMC.sas")
  skip_if_not(file.exists(f), "hz.te123.OMC.sas not available")

  job <- suppressWarnings(hzr_translate_sas(f))

  # HAZARD 2, HAZPRED 2 (measured 2026-08-20): both fits and both predict()
  # families -- four calls of the expected kinds -- must all survive.
  expect_true(all(c("fit", "fit_2", "pred", "pred_2") %in% names(job$calls)))
  expect_equal(job$outhaz, c("OUTEST", "OUTEST"))
  expect_false(identical(job$calls$fit, job$calls$fit_2))
  # Both PROC HAZPRED blocks in this file omit NOSURV/NOHAZ, so each also
  # emits a paired hazard predict() -- these must survive too, not just the
  # four minimum kinds.
  expect_true(all(c("pred_haz", "pred_haz_2") %in% names(job$calls)))
})

# The translator emits its fit as `fit <- hazard(...)`, so the call head is
# `<-` and a naive identical(x[[1]], quote(hazard)) never matches -- an
# assertion that "no fit was emitted" would then pass unconditionally.
.is_hazard_fit <- function(x) {
  if (!is.call(x)) return(FALSE)
  if (identical(x[[1L]], quote(`<-`)) && is.call(x[[3L]])) x <- x[[3L]]
  identical(x[[1L]], quote(hazard))
}

test_that("a PROC HAZARD job with no PARMS is refused, not fitted", {
  # PROC HAZARD does not run this job: with no active phase modterm.c:18-22
  # raises ERROR 1001 and hazard.c:299-302 exits via hzfxit("SEMANTIC") before
  # results(). Before this guard the job translated with an EMPTY $untranslated
  # frame and full token coverage, emitting a runnable single-distribution fit
  # for a job the reference refuses outright.
  #
  # The assertion that carries the weight is the absence of a hazard() call:
  # an $untranslated row alone leaves the fit chunk in place, so a reader who
  # renders past the callout still gets a converged fit with a populated
  # summary standing in for a job that produced no result at all.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(c("PROC HAZARD DATA=D;", "  TIME FU;", "  EVENT DEAD;", "RUN;"), f)
  job <- suppressWarnings(hzr_translate_sas(f))

  expect_false(any(vapply(job$calls, .is_hazard_fit, logical(1))))
  says_refused <- function(x) {
    any(grepl("No phase selected", as.character(x), fixed = TRUE))
  }
  expect_true(any(vapply(job$calls, says_refused, logical(1))))
  expect_equal(job$untranslated$construct,
               "no PARMS operands (no MUE, MUC or MUL)")
})

test_that("a PARMS this parser cannot read is recorded but NOT refused", {
  # The false positive the refusal gate exists to prevent, and it is not
  # hypothetical: .hzr_parse_hazard() splits operands on " ", so `MUE = 0.2`
  # yields "MUE", "=", "0.2" and nothing parses -- while HAZARD's own lexer
  # discards whitespace unconditionally (hazard_l.l:32, rule at :50), making
  # this a well-formed parmsopt (hazard_y.y:138) whose job RUNS with an active
  # early phase. Attributing a refusal to PROC HAZARD here would be false.
  #
  # Nor can it be fitted: with no phase built there are no starting values,
  # and the fit chunk this used to emit -- hazard(fit = TRUE, theta = c())
  # under the default Weibull -- bound an unfitted object, and now errors.
  # So the translator stops in place of the fit, saying the limit is its own.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste("PROC HAZARD DATA=D; TIME FU; EVENT DEAD;",
                   "PARMS &ALLPARMS; RUN;"), f)
  job <- suppressWarnings(hzr_translate_sas(f))

  expect_false(any(grepl("No phase selected", job$untranslated$reason,
                         fixed = TRUE)))
  expect_false(any(vapply(job$calls, .is_hazard_fit, logical(1))))
  says_limit <- function(x) {
    any(grepl("not a PROC HAZARD refusal", as.character(x), fixed = TRUE))
  }
  expect_true(any(vapply(job$calls, says_limit, logical(1))))
  # ... and the operands it could not read are still reported, so declining to
  # refuse is not the same as declaring the job fine.
  expect_true("&ALLPARMS" %in% job$untranslated$construct)
})

test_that("a second PARMS statement adds to the first rather than replacing it", {
  # PROC HAZARD keeps its PARMS fields in one table that parmprc() reads once,
  # after every statement is processed, so `PARMS MUE=0.2 ...; PARMS FIXNU;`
  # runs with an active early phase. Overwriting parms_ops dropped MUE and made
  # the no-phase guard refuse a job the reference accepts.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste("PROC HAZARD DATA=D; TIME FU; EVENT DEAD;",
                   "PARMS MUE=0.2 THALF=1 NU=1; PARMS FIXNU; RUN;"), f)
  job <- suppressWarnings(hzr_translate_sas(f))

  expect_false(any(grepl("No phase selected", job$untranslated$reason,
                         fixed = TRUE)))
  fit <- Filter(.is_hazard_fit, job$calls)
  expect_length(fit, 1L)
  expect_equal(fit[[1L]][[3L]]$dist, "multiphase")
})

test_that("a stray `=` on the PROC line keeps the option after it (#474)", {
  # `DATA=D = MAXITER=50` lost MAXITER=50 with the stray `=`; an orphan
  # value (`DATA = MAXITER = 50` leaves `50`) is still dropped.
  f <- withr::local_tempfile(fileext = ".sas")
  emit <- function(proc) {
    writeLines(paste("%HAZARD(", proc,
                     "EVENT DEAD; TIME T; PARMS MUE=1 THALF=1; );"), f)
    job <- suppressWarnings(hzr_translate_sas(f))
    list(maxit = grepl("maxit = 50", paste(deparse(job$calls$fit),
                                          collapse = " "), fixed = TRUE),
         rows = NROW(job$untranslated))
  }
  expect_identical(emit("PROC HAZARD DATA=D MAXITER=50 ;"),
                   list(maxit = TRUE, rows = 0L))
  expect_identical(emit("PROC HAZARD DATA=D = MAXITER=50 ;"),
                   list(maxit = TRUE, rows = 1L))
  expect_identical(emit("PROC HAZARD DATA = MAXITER = 50 ;"),
                   list(maxit = FALSE, rows = 1L))
})

test_that("a rejected SELECTION operand is not counted as mapped (#506)", {
  f <- withr::local_tempfile(fileext = ".sas")
  cov_of <- function(sel) {
    writeLines(paste0("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME T; ",
                      "PARMS MUE=1 THALF=1; SELECTION ", sel,
                      "; EARLY AGE; );"), f)
    suppressWarnings(hzr_translate_sas(f))$coverage
  }
  ok <- cov_of("SLE=0.2")
  expect_identical(ok$tokens_mapped, ok$tokens_seen)
  bad <- cov_of("SLE=ABC")
  expect_identical(bad$tokens_seen, ok$tokens_seen)
  expect_identical(bad$tokens_mapped, ok$tokens_mapped - 1L)
})

test_that("a refusal a later macro could clear is worded as uncertain (#560)", {
  st <- c("PROC HAZARD DATA=D", " EARLY AGE*SEX", " CONSTANT %F")
  expect_identical(.hzr_sas_paren_reset(st, 2L, 3L, 3L), "macro")
  # A blind statement that is not a macro (TIME, EVENT) carries no doubt.
  expect_identical(.hzr_sas_paren_reset(st, 2L, 3L), "none")
  # Known negative: no macro after the refusal, so it stands as certain.
  expect_identical(.hzr_sas_paren_reset(st[1:2], 2L, integer(0)), "none")
  # A macro BEFORE the refusal cannot clear it.
  st2 <- c("PROC HAZARD DATA=D", " CONSTANT %F", " EARLY AGE*SEX")
  expect_identical(.hzr_sas_paren_reset(st2, 3L, 2L, 2L), "none")
  # A literal clearing `(` still wins.
  st3 <- c("PROC HAZARD DATA=D", " EARLY AGE*SEX", " CONSTANT LOG()")
  expect_identical(.hzr_sas_paren_reset(st3, 2L, integer(0)), "cleared")
  expect_match(.hzr_sas_not_run_lead("macro"), "unless a macro reference",
               fixed = TRUE)
  expect_identical(.hzr_sas_not_run_lead("none"),
                   "PROC HAZARD does not run this job: ")
  # A dirty `(` after the refusal raises the flag again whatever the macro
  # expands to, so the refusal stays certain.
  st4 <- c("PROC HAZARD DATA=D", " EARLY AGE*SEX", " CONSTANT %F",
           " LATE LOG(X)")
  expect_identical(.hzr_sas_paren_reset(st4, 2L, 3:4, 3L), "none")
  expect_identical(.hzr_sas_paren_reset(st, 2L, 3L, 3L), "macro")
  # End to end: ordinary statements after a refusal (TIME, EVENT) are not
  # macros, so the lead stays certain (r-reviewer on #560).
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste("%HAZARD( PROC HAZARD DATA=D NOCOV=1; EVENT DEAD;",
                   "TIME TT; PARMS MUE=0.2 THALF=1; );"), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  m <- tryCatch({
    eval(job$calls$refusal, new.env())
    "no warning"
  }, warning = conditionMessage)
  expect_match(m, "^PROC HAZARD does not run this job: ")
  writeLines(paste("%HAZARD( PROC HAZARD DATA=D NOCOV=1; EVENT DEAD;",
                   "TIME TT; PARMS MUE=0.2 THALF=1; CONSTANT %F; );"), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  m <- tryCatch({
    eval(job$calls$refusal, new.env())
    "no warning"
  }, warning = conditionMessage)
  expect_match(m, "unless a macro reference", fixed = TRUE)
})

test_that("paren-reset verdicts read as the binary measured them (#480)", {
  f <- withr::local_tempfile(fileext = ".sas")
  job_of <- function(s) {
    writeLines(paste("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT;",
                     "PARMS MUE=0.2 THALF=1 NU=1 MUC=0.01;", s, ");"), f)
    suppressWarnings(hzr_translate_sas(f))
  }
  msg_of <- function(job) {
    tryCatch({
      eval(job$calls$refusal, new.env())
      "no warning"
    }, warning = conditionMessage)
  }
  # A `(`-only phase item is refused by the binary (SYNTAX at initprz), so
  # the verdict is certain, not "cannot tell".
  for (s in c("EARLY AGE, ();", "EARLY ();", "EARLY AGE; EARLY ( );")) {
    m <- msg_of(job_of(s))
    expect_match(m, "^PROC HAZARD does not run this job: ", info = s)
    expect_no_match(m, "cannot tell", fixed = TRUE)
  }
  # Known negative: `EARLY AGE*SEX, LOG();` keeps "cannot tell", and its
  # wording does not put earlier errors in the `(`'s own statement.
  m <- msg_of(job_of("EARLY AGE*SEX, LOG();"))
  expect_match(m, "cannot tell", fixed = TRUE)
  expect_match(m, "the last is followed by a `(` in its own statement",
               fixed = TRUE)
  # On a cleared job the rows no longer say the job does not run.
  j <- job_of("EARLY AGE*SEX; CONSTANT LOG();")
  expect_match(msg_of(j), "does not stop this job", fixed = TRUE)
  expect_no_match(j$untranslated$reason,
                  "stops the job|does not run|exits \"SYNTAX\"|rejects this job")
  expect_match(j$untranslated$reason, "a later `(` clears it", fixed = TRUE)
  # The rows are rewritten from wording made elsewhere, so every refusal kind
  # a `(` clears is held here, each followed by `CONSTANT LOG();`.
  f2 <- withr::local_tempfile(fileext = ".sas")
  kinds <- c(
    stray = "PROC HAZARD DATA=D = MAXITER=50; EVENT DEAD; TIME TT;",
    maxiter = "PROC HAZARD DATA=D MAXITER=ABC; EVENT DEAD; TIME TT;",
    option = "PROC HAZARD DATA=D FOO=1; EVENT DEAD; TIME TT;",
    sle = "PROC HAZARD DATA=D; EVENT DEAD; TIME TT; SELECTION SLE=ABC;",
    name = "PROC HAZARD DATA=D; EVENT DEAD; TIME TT; EARLY 1AGE;",
    value = "PROC HAZARD DATA=D; EVENT DEAD; TIME TT; EARLY AGE=ABC;",
    icensor = "PROC HAZARD DATA=D; EVENT DEAD; TIME TT; ICENSOR C3=TL,AGE;")
  n <- 0L
  for (k in names(kinds)) {
    writeLines(paste("%HAZARD(", kinds[[k]],
                     "PARMS MUE=0.2 THALF=1 NU=1 MUC=0.01; CONSTANT LOG(); );"),
               f2)
    j <- suppressWarnings(hzr_translate_sas(f2))
    expect_gte(NROW(j$untranslated), 1L)
    expect_no_match(j$untranslated$reason,
                    "stops the job|does not run|exits \"SYNTAX\"|rejects this job",
                    info = k)
    n <- n + 1L
  }
  expect_identical(n, length(kinds))
  # The stray-`=` row is still a sentence.
  writeLines(paste("%HAZARD(", kinds[["stray"]],
                   "PARMS MUE=0.2 THALF=1; EARLY AGE; CONSTANT LOG(); );"), f2)
  j <- suppressWarnings(hzr_translate_sas(f2))
  expect_match(j$untranslated$reason[j$untranslated$construct == "PROC HAZARD"],
               "and raises a syntax error, which a later `(` clears",
               fixed = TRUE)
})

test_that("ICENSOR with no time variable is not cleared by a later `(` (#552)", {
  # The binary stops `ICENSOR C3 TL; ... CONSTANT LOG();` with SEMANTIC,
  # VARIABLE NOT FOUND (vfynvar.c:14, hazard.c:249-251), which no `(` clears.
  f <- withr::local_tempfile(fileext = ".sas")
  msg_of <- function(s) {
    writeLines(paste("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT;", s,
                     "PARMS MUE=0.2 THALF=1 NU=1 MUC=0.01; CONSTANT LOG(); );"),
               f)
    job <- suppressWarnings(hzr_translate_sas(f))
    tryCatch({
      eval(job$calls$refusal, new.env())
      "no warning"
    }, warning = conditionMessage)
  }
  m <- msg_of("ICENSOR C3 TL;")
  expect_match(m, "^PROC HAZARD does not run this job: ")
  expect_match(m, "VARIABLE NOT FOUND", fixed = TRUE)
  # Known negative, measured: `C3=TL,AGE` uses C3 and TL once cleared.
  expect_match(msg_of("ICENSOR C3=TL,AGE;"), "does not stop this job",
               fixed = TRUE)
})

test_that("sweep: macro calls stay one phase item, rows are not doubled (#560, #552, #480)", {
  f <- withr::local_tempfile(fileext = ".sas")
  job_of <- function(s) {
    writeLines(paste("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT;",
                     "PARMS MUE=0.2 THALF=1;", s, ");"), f)
    suppressWarnings(hzr_translate_sas(f))
  }
  # A comma inside a macro call's arguments does not split the item.
  for (s in c("%F(A,B)", "%TRIM(%SCAN(X,1))")) {
    j <- job_of(paste0("EARLY ", s, ", AGE;"))
    terms <- attr(stats::terms(eval(j$calls$fit[[3L]]$phases[[2L]]$formula)),
                  "term.labels")
    expect_identical(terms, c(paste0("`", s, "`"), "AGE"), info = s)
    expect_identical(NROW(j$untranslated), 0L, info = s)
  }
  # An empty item next to a `()` item is one refusal, one row.
  for (s in c("LATE ,();", "EARLY AGE,,();")) {
    j <- job_of(s)
    expect_identical(NROW(j$untranslated), 1L, info = s)
  }
  # A `()` item alone keeps its own row.
  expect_identical(NROW(job_of("EARLY AGE, ();")$untranslated), 1L)
  # A skipped item's `(` still refuses every later item of the statement.
  j <- job_of("EARLY AGE,,(,SEX;")
  expect_true("SEX" %in% j$untranslated$construct)
  expect_false("SEX" %in% all.vars(eval(j$calls$fit[[3L]]$phases[[2L]]$formula)))
})

test_that("sweep: a stray `=` keeps a following flag (#474)", {
  f <- withr::local_tempfile(fileext = ".sas")
  job_of <- function(proc) {
    writeLines(paste("%HAZARD( PROC HAZARD", proc, "; EVENT DEAD; TIME TT;",
                     "PARMS MUE=0.2 THALF=1; EARLY AGE; );"), f)
    suppressWarnings(hzr_translate_sas(f))
  }
  # CONSERVE after the stray `=` reaches the fit as it does without it.
  with_eq <- job_of("DATA=D = CONSERVE")
  without <- job_of("DATA=D CONSERVE")
  expect_identical(with_eq$calls$fit[[3L]]$control,
                   without$calls$fit[[3L]]$control)
  expect_false(is.null(without$calls$fit[[3L]]$control))
  expect_identical(with_eq$untranslated$construct, "PROC HAZARD")
  # A keyword that takes a value is no flag: one row, as before.
  expect_identical(NROW(job_of("DATA=D = MAXITER")$untranslated), 1L)
  # An orphan value is still dropped.
  j <- job_of("DATA = MAXITER = 50")
  expect_null(j$calls$fit[[3L]]$control$maxit)
})
