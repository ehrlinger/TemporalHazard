# #480 items 3, 5 and 7: verdicts on syntax errors a later `(` may clear,
# against the HAZARD and HAZPRED binaries (data-raw/paren-reset-oracle-480.R).
# The fixture's verdict is the parse's: "refused" is a SYNTAX fatal exit,
# "runs" is anything later.
skip_on_cran()

.p480_oracle <- function() {
  path <- test_path("fixtures", "paren-reset-oracle-480.csv")
  utils::read.csv(path, comment.char = "#", stringsAsFactors = FALSE)
}

.p480_translate <- function(lines) {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(lines, f)
  suppressWarnings(hzr_translate_sas(f))
}

# The emitted refusal chunk's warning, or "" when there is none.
.p480_hazard_msg <- function(job) {
  if (identical(job$calls$fit[[3L]][[1L]], as.name("stop"))) {
    return(paste("does not run this job (stops):", job$calls$fit[[3L]][[2L]]))
  }
  nm <- grep("^refusal", names(job$calls), value = TRUE)
  if (!length(nm)) return("")
  tryCatch({
    eval(job$calls[[nm[[1L]]]], new.env())
    ""
  }, warning = conditionMessage)
}

# The text of every stop() or warning() the HAZPRED block emits, whether it
# predicts, and whether it halts. A block PROC HAZPRED rejects warns and makes
# no prediction; one this translation cannot reproduce stops (#514, #435).
.p480_hazpred <- function(job) {
  heads <- vapply(job$calls, function(x) as.character(x[[1L]])[[1L]], "")
  stops <- job$calls[heads %in% c("stop", "warning")]
  list(msg = paste(vapply(stops, function(x) x[[2L]], ""), collapse = " | "),
       predicts = "predict" %in% heads, halts = "stop" %in% heads)
}

test_that("the #480 oracle covers every item and both verdicts", {
  oracle <- .p480_oracle()
  expect_setequal(unique(oracle$item), c(3L, 5L, 7L))
  for (p in c("HAZARD", "HAZPRED")) {
    expect_setequal(unique(oracle$verdict[oracle$proc == p]),
                    c("refused", "runs"))
  }
})

test_that("PROC HAZARD verdicts match the binary for #480 items 3 and 5", {
  oracle <- .p480_oracle()
  oracle <- oracle[oracle$proc == "HAZARD", ]
  # The one row the translation keeps refused although the binary runs it:
  # PROC HAZARD's error recovery does not report an error raised within
  # three tokens of the last, so `PARMS ();` straight after a refused
  # operand passes. `PARMS ();` alone is refused, and that is the rule the
  # translation has.
  keeps <- "NU=ABC; PARMS (); EARLY AGE;"
  n <- c(runs = 0L, refused = 0L, keeps = 0L)
  for (k in seq_len(nrow(oracle))) {
    o <- oracle[k, ]
    job <- .p480_translate(paste0("%HAZARD( ", o$job, " );"))
    msg <- .p480_hazard_msg(job)
    if (grepl(keeps, o$job, fixed = TRUE)) {
      expect_identical(o$verdict, "runs")
      expect_match(msg, "does not run this job", fixed = TRUE)
      n[["keeps"]] <- n[["keeps"]] + 1L
      next
    }
    if (o$verdict == "refused") {
      expect_match(msg, "does not run this job", fixed = TRUE, info = o$job)
      n[["refused"]] <- n[["refused"]] + 1L
      next
    }
    expect_no_match(msg, "does not run this job", fixed = TRUE, info = o$job)
    if (grepl("NOCOV=1", o$job, fixed = TRUE)) {
      # The PROC-line refusal is there, and the `(` clears it.
      expect_match(msg, "does not stop this job for the syntax error",
                   fixed = TRUE, info = o$job)
    } else {
      # A `()` closing PARMS is no operand: nothing to report (item 3).
      expect_identical(msg, "", info = o$job)
      expect_identical(NROW(job$untranslated), 0L, info = o$job)
    }
    n[["runs"]] <- n[["runs"]] + 1L
  }
  expect_identical(n, c(runs = 13L, refused = 22L, keeps = 1L))
})

test_that("PROC HAZPRED verdicts match the binary for #480 item 7", {
  oracle <- .p480_oracle()
  oracle <- oracle[oracle$proc == "HAZPRED", ]
  # Kept refused although the binary runs it: a `(` on the PROC line, which
  # the translation never takes as clearing (a bad OUT= value with the same
  # `()` is refused, so the parser's place decides, which it does not model).
  keeps <- "OUT=P = NOCL (); TIME TT;"
  n <- c(runs = 0L, refused = 0L, keeps = 0L)
  for (k in seq_len(nrow(oracle))) {
    o <- oracle[k, ]
    job <- .p480_translate(c(
      "DATA G; AGE=50; DO TT=1,2; OUTPUT; END; RUN;",
      paste0("%HAZPRED( ", o$job, " );")))
    out <- .p480_hazpred(job)
    if (grepl(keeps, o$job, fixed = TRUE)) {
      expect_identical(o$verdict, "runs")
      expect_match(out$msg, "rejects this block", fixed = TRUE)
      n[["keeps"]] <- n[["keeps"]] + 1L
      next
    }
    if (o$verdict == "refused") {
      # Never a prediction, never the cleared verdict, and no halt: SAS
      # rejects the block, so the document warns and goes on (#514).
      expect_false(out$predicts, info = o$job)
      expect_false(out$halts, info = o$job)
      expect_no_match(out$msg, "does not stop this block", fixed = TRUE,
                      info = o$job)
      n[["refused"]] <- n[["refused"]] + 1L
      next
    }
    expect_no_match(out$msg, "rejects this block", fixed = TRUE, info = o$job)
    # Either the block predicts, or a cleared refusal stops it; never both.
    cleared <- grepl("does not stop this block", out$msg, fixed = TRUE)
    expect_true(xor(out$predicts, cleared), info = o$job)
    n[["runs"]] <- n[["runs"]] + 1L
  }
  expect_identical(n, c(runs = 13L, refused = 20L, keeps = 1L))
})

test_that("a cleared HAZPRED refusal still stops the predictions (#480)", {
  job <- .p480_translate(c(
    "DATA G; AGE=50; DO TT=1,2; OUTPUT; END; RUN;",
    "%HAZPRED( PROC HAZPRED DATA=G INHAZ=O OUT=P; TIME TT AGE; TIME TT (); );"))
  out <- .p480_hazpred(job)
  expect_false(out$predicts)
  expect_match(out$msg, "TIME TT AGE", fixed = TRUE)
  expect_match(out$msg, "hazpred_l.l:32", fixed = TRUE)
  row <- job$untranslated[job$untranslated$construct == "TIME TT AGE", ]
  expect_equal(nrow(row), 1L)
  expect_match(row$reason, "a later `(` clears", fixed = TRUE)
  expect_no_match(row$reason, "PROC HAZPRED stops", fixed = TRUE)
})
