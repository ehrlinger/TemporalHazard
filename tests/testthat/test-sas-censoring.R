# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

test_that("ICENSOR produces interval code 2 and a status-gated time_lower", {
  # ICENSOR's grammar is `ICENSOR c3 = ctime;` (src/hazard/hazard_y.y): C3 is
  # an event COUNT (OBS column 4), not a 0/1 flag -- a row is
  # interval-censored where C3 > 0.
  st <- list(EVENT = "DEAD", TIME = "T", ICENSOR = c("C3", "CTIME"))
  got <- .hzr_censor_spec(st)
  expect_equal(got$status_name, as.name(".hzr_status"))
  # time_lower is gated on status, not unconditional -- passing a bound for
  # every row is wrong for every non-interval row. No time_upper is emitted:
  # the interval's upper bound is TIME, which is exactly what hazard()'s
  # time_upper already defaults to.
  expect_null(got$time_upper)
  env <- list(.hzr_status = c(1, 2), CTIME = c(99, 5))
  expect_equal(eval(got$time_lower, env), c(0, 5))
  # Assert the exact codes. `all(status %in% c(0,1,2,3))` cannot fail and is
  # the assertion shape that hid this class of bug for years.
  expect_equal(
    eval(got$status_expr, list(DEAD = c(1, 0), C3 = c(0, 3), CTIME = c(2, 2))),
    c(1, 2)
  )
})

test_that("LCENSOR is left-truncation: status is untouched, time_lower is the entry time", {
  # LCENSOR is the counting-process entry time, not left-censoring -- HAZARD
  # has no left-censoring in this package's sense (FIXTURE-GAP-LIST.md Q1).
  # status = -1 must never be produced by this translator.
  st <- list(EVENT = "DEAD", TIME = "T", LCENSOR = "STARTTME")
  got <- .hzr_censor_spec(st)
  expect_equal(got$status_name, as.name(".hzr_status"))
  expect_equal(eval(got$status_expr, list(DEAD = c(1, 0))), c(1, 0))
  expect_equal(got$time_lower, as.name("STARTTME"))
  expect_null(got$time_upper)
})

test_that("RCENSOR produces 0", {
  st <- list(EVENT = "DEAD", TIME = "T", RCENSOR = "RFLAG")
  got <- .hzr_censor_spec(st)
  expect_equal(eval(got$status_expr, list(DEAD = c(0, 1), RFLAG = c(1, 0))),
               c(0, 1))
})

test_that("no censoring statement still derives status from EVENT > 0, not from EVENT", {
  # EVENT is a COUNT (readc1.c keeps any C1 >= 0). Mapped straight onto
  # status, DEAD = 2 reads as INTERVAL-CENSORED in this package's -1/0/1/2
  # coding and DEAD = 3 falls outside it altogether (#157).
  st <- list(EVENT = "DEAD", TIME = "T")
  got <- .hzr_censor_spec(st)
  expect_equal(eval(got$status_expr, list(DEAD = c(0, 1, 2, 3))),
               c(0, 1, 1, 1))
  expect_null(got$time_lower)
  expect_null(got$time_upper)
})

test_that("time_lower/time_upper are NULL, not names, when neither ICENSOR nor LCENSOR is given", {
  st <- list(EVENT = "DEAD", TIME = "T", RCENSOR = "RFLAG")
  got <- .hzr_censor_spec(st)
  expect_null(got$time_lower)
  expect_null(got$time_upper)
})

test_that("untranslated is a well-formed empty frame, not merely non-NULL", {
  st <- list(EVENT = "DEAD", TIME = "T")
  got <- .hzr_censor_spec(st)
  expect_equal(nrow(got$untranslated), 0L)
  expect_equal(names(got$untranslated), c("line", "construct", "reason"))
})

test_that("an ICENSOR-only job needs no EVENT statement", {
  # HAZARD terminates only when BOTH EVENT and ICENSOR are missing
  # (src/hazard/varterm.c), so ICENSOR alone is a legitimate job.
  st <- list(TIME = "T", ICENSOR = c("C3", "CTIME"))
  got <- .hzr_censor_spec(st)
  expect_equal(eval(got$status_expr, list(C3 = c(1, 0), CTIME = c(2, NA))),
               c(2, 0))
})

test_that("a job with neither EVENT nor ICENSOR is rejected", {
  expect_error(.hzr_censor_spec(list(TIME = "T")), "EVENT|ICENSOR")
})

test_that("a row that is both an event and interval-censored stops, rather than picking one", {
  # setlik.c SUMS the contributions of one OBS record
  # (c1c2c3 = c1w + c2 + c3w; llike gains c1w*log h AND c3w*lct), so such a
  # row is an event of weight C1*WT and an interval observation of weight
  # C3*WT at once. hazard() has one status and one weight per row and cannot
  # say that. This translator used to pick the event branch and drop c3w --
  # a fit that converges and reports plausibly over a model it is not.
  st <- list(EVENT = "DEAD", TIME = "T", ICENSOR = c("C3", "CTIME"))
  got <- .hzr_censor_spec(st)
  expect_error(
    eval(got$status_expr,
         list(DEAD = c(1, 0), C3 = c(1, 1), CTIME = c(2, 2), T = c(5, 5))),
    "both non-zero"
  )
  # Non-mixed rows are unaffected: the guard is not a blanket refusal of
  # EVENT + ICENSOR jobs.
  expect_equal(
    eval(got$status_expr,
         list(DEAD = c(1, 0), C3 = c(0, 1), CTIME = c(2, 2), T = c(5, 5))),
    c(1, 2)
  )
})

test_that("the both-fire guard names the counts and event weights the split-out rows need", {
  st <- list(EVENT = "DEAD", TIME = "T", ICENSOR = c("C3", "CTIME"),
             WEIGHT = "WT")
  got <- .hzr_censor_spec(st)
  err <- tryCatch(
    eval(got$status_expr, list(DEAD = 1, C3 = 1, WT = 2, CTIME = 2, T = 5)),
    error = function(e) conditionMessage(e)
  )
  # Each split-out row takes its count as `weights` and WT as `event_weights`
  # (#840); WT is never folded into a count.
  expect_match(err, "with count DEAD and", fixed = TRUE)
  expect_match(err, "with count C3.", fixed = TRUE)
  expect_match(err, "WT as `event_weights`", fixed = TRUE)
  expect_false(grepl("* WT", err, fixed = TRUE))
})

test_that("LCENSOR and ICENSOR together are refused, not translated", {
  # This test used to assert the opposite -- time_lower = ifelse(status == 2,
  # CTIME, STARTTME) -- which reads as if it preserved the entry time. It does
  # not: on the interval rows the entry time is gone, so a left-truncated
  # interval-censored subject is fitted as at risk from time 0. There is no
  # expression that serves, because time_lower is one column carrying two
  # meanings. SAS carries three times (TIME, CTIME, STIME) and subtracts
  # H(STIME) for every row, so a faithful translation needs a hazard()
  # argument that does not exist yet (#155). Refuse until it does.
  st <- list(EVENT = "DEAD", TIME = "T", LCENSOR = "STARTTME",
             ICENSOR = c("C3", "CTIME"))
  got <- .hzr_censor_spec(st)
  expect_true(isTRUE(got$refused))
  expect_equal(got$untranslated$construct, "LCENSOR + ICENSOR")
  expect_match(got$untranslated$reason, "entry-time")
  # Nothing is emitted: a partial spec is how a wrong fit gets built anyway.
  expect_null(got$status_expr)
  expect_null(got$status_name)
  expect_null(got$time_lower)
  expect_null(got$weights_expr)
  # Both returns carry the same element names, so a caller reading one never
  # meets an unexpected missing field.
  expect_equal(
    sort(names(got)),
    sort(names(.hzr_censor_spec(list(EVENT = "DEAD", TIME = "T"))))
  )
})

test_that("LCENSOR combined with ICENSOR is refused, not silently mis-fitted", {
  txt <- .hzr_sas_normalise(paste(
    "%HAZARD( PROC HAZARD DATA=A CONDITION=14;",
    "EVENT DEAD; TIME T; LCENSOR ST; ICENSOR C3 = CT;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ))
  got <- .hzr_parse_hazard(.hzr_sas_blocks(txt)[[1L]])
  expect_true(any(grepl("LCENSOR", got$untranslated$construct)))
  # time_lower cannot carry both an entry time and an interval lower bound,
  # so the job must not translate to a silently wrong fit (#155).
  expect_null(got$call[["time_lower"]])
  # The callout alone is not enough -- a reader who renders past it would
  # still get a fit. The emitted call must itself refuse.
  expect_identical(got$call[[1L]], as.name("stop"))
  expect_error(eval(got$call), "LCENSOR")
  expect_null(got$status_call)
})

test_that("the refusal does not leak into LCENSOR-only or ICENSOR-only jobs", {
  # ICENSOR appears in 64 of 93 production PROC HAZARD jobs and LCENSOR in 10;
  # a refusal that fired on either alone would be far worse than the bug it
  # replaces.
  lonly <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T",
                                 LCENSOR = "STARTTME"))
  expect_false(isTRUE(lonly$refused))
  expect_equal(lonly$time_lower, as.name("STARTTME"))
  expect_equal(nrow(lonly$untranslated), 0L)

  ionly <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T",
                                 ICENSOR = c("C3", "CTIME")))
  expect_false(isTRUE(ionly$refused))
  expect_equal(
    eval(ionly$time_lower, list(.hzr_status = c(2, 0), CTIME = c(5, 5))),
    c(5, 0)
  )
  expect_equal(nrow(ionly$untranslated), 0L)

  # And through the whole block parser, not just the spec helper: both still
  # emit a real hazard() call.
  for (stmt in c("LCENSOR ST;", "ICENSOR C3 = CT;")) {
    txt <- .hzr_sas_normalise(paste(
      "%HAZARD( PROC HAZARD DATA=A CONDITION=14;",
      "EVENT DEAD; TIME T;", stmt,
      "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
    ))
    got <- .hzr_parse_hazard(.hzr_sas_blocks(txt)[[1L]])
    expect_identical(got$call[[1L]], as.name("hazard"))
    expect_false(any(grepl("LCENSOR", got$untranslated$construct)))
    expect_false(is.null(got$call[["time_lower"]]))
  }
})

test_that("the weight is each row's own count, and 1 on right-censored rows", {
  # setlik.c: c1c2c3 = c1w + c2 + c3w, with c1w = C1 * WT and c3w = C3 * WT.
  # C2 -- which readc2.c sets to ONE on exactly the rows where neither other
  # count fires -- is the ONE term not multiplied by the weight (#158).
  # Discarding a magnitude fits a 3-event row as a single observation (#154,
  # #157); emitting a bare count gives every other row a weight of ZERO,
  # deleting it from the likelihood without a word.
  st <- list(EVENT = "DEAD", TIME = "T", ICENSOR = c("C3", "CTIME"))
  got <- .hzr_censor_spec(st)
  env <- list(DEAD = c(2, 0, 0), C3 = c(0, 3, 0), CTIME = c(1, 1, 1),
              T = c(5, 5, 5))
  expect_equal(eval(got$weights_expr, env), c(2, 3, 1))
  expect_false(any(eval(got$weights_expr, env) == 0))
})

test_that("EVENT's count is carried as a weight even with no ICENSOR", {
  # #157: c1w = C1 * weight, so the event COUNT weights the row's whole
  # contribution whether or not the job has an ICENSOR statement.
  got <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T"))
  expect_equal(eval(got$weights_expr, list(DEAD = c(0, 1, 2, 3))),
               c(1, 1, 2, 3))
})

test_that("WEIGHT goes to event_weights and leaves the counts in weights", {
  # setlik.c weights each row's exposure by its count and multiplies WT into
  # the event term only (#840). A WEIGHT that is 0 on censored rows -- the
  # shape of hz.tm123.OMC.sas's WEIGHT MORBID -- deletes them from the fit
  # outright when emitted as a weight (#158).
  got <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T", WEIGHT = "WT"))
  d <- list(DEAD = c(1, 0, 2), WT = c(4, 0, 3))
  w <- eval(got$weights_expr, d)
  expect_equal(w, c(1, 1, 2))
  expect_equal(eval(got$event_weights_expr, d), c(4, 1, 3))
  expect_false(any(w == 0))
})

test_that("?hazard's WEIGHT recipe gives the translator's arguments (#755, #840)", {
  # ?hazard tells a SAS user to pass WT as event_weights, and the event count
  # (1 on censored rows) as weights. That must stay what the translator
  # emits. The data has the cases where a bare WT as weights differs:
  # censored rows with WT other than 1, one with WT = 0, and a count of 2.
  d <- list(DEAD = c(1, 0, 2, 0, 1), WT = c(4, 0, 3, 2.5, 0.5))
  status <- as.numeric(d$DEAD > 0)
  got <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T", WEIGHT = "WT"))
  translated <- eval(got$weights_expr, d)
  expect_equal(translated, ifelse(status == 0, 1, d$DEAD))
  expect_equal(eval(got$event_weights_expr, d), ifelse(status == 0, 1, d$WT))
  # The bare WT the old ?hazard text invited differs.
  expect_false(isTRUE(all.equal(translated, d$WT)))
})

test_that("an ICENSOR-only job weights interval rows by C3, events by WT", {
  got <- .hzr_censor_spec(list(TIME = "T", ICENSOR = c("C3", "CTIME"),
                               WEIGHT = "WT"))
  d <- list(C3 = c(3, 0), WT = c(2, 5))
  expect_equal(eval(got$weights_expr, d), c(3, 1))
  expect_equal(eval(got$event_weights_expr, d), c(2, 1))
})

test_that("the emitted call carries ICENSOR's count as weights", {
  txt <- .hzr_sas_normalise(paste(
    "%HAZARD( PROC HAZARD DATA=A CONDITION=14;",
    "EVENT DEAD; TIME T; ICENSOR C3 = CT;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ))
  got <- .hzr_parse_hazard(.hzr_sas_blocks(txt)[[1L]])
  expect_equal(
    eval(got$call[["weights"]], list(DEAD = c(0, 0), C3 = c(3, 0))),
    c(3, 1)
  )
})

test_that("ICENSOR's count and WEIGHT reach the interval rows separately (#840)", {
  txt <- .hzr_sas_normalise(paste(
    "%HAZARD( PROC HAZARD DATA=A CONDITION=14;",
    "EVENT DEAD; TIME T; ICENSOR C3 = CT; WEIGHT WT;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ))
  got <- .hzr_parse_hazard(.hzr_sas_blocks(txt)[[1L]])
  expect_equal(
    eval(got$call[["weights"]],
         list(DEAD = c(0, 0), C3 = c(3, 0), WT = c(2, 2))),
    c(3, 1)
  )
  expect_equal(
    eval(got$call[["event_weights"]],
         list(DEAD = c(0, 0), C3 = c(3, 0), WT = c(2, 2))),
    c(2, 1)
  )
})

test_that("a WEIGHT job's censored rows are not weighted by the WEIGHT variable", {
  # #158's decisive shape at the emitted-call level: the translator used to
  # emit a bare WT here, which over-weights every censored row and deletes
  # them entirely when WT is 0 there.
  txt <- .hzr_sas_normalise(paste(
    "%HAZARD( PROC HAZARD DATA=A CONDITION=14;",
    "EVENT DEAD; TIME T; WEIGHT WT;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ))
  got <- .hzr_parse_hazard(.hzr_sas_blocks(txt)[[1L]])
  expect_equal(
    eval(got$call[["weights"]], list(DEAD = c(1, 0), WT = c(4, 0))),
    c(1, 1)
  )
  expect_equal(
    eval(got$call[["event_weights"]], list(DEAD = c(1, 0), WT = c(4, 0))),
    c(4, 1)
  )
})

test_that("a plain 0/1 EVENT job's emitted weights are unit weights, as before", {
  # #154 non-regression: nothing about a job whose counts are all 0/1 may
  # change. Asserted on the evaluated weights, not on the call's shape.
  txt <- .hzr_sas_normalise(paste(
    "%HAZARD( PROC HAZARD DATA=A CONDITION=14;",
    "EVENT DEAD; TIME T;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ))
  got <- .hzr_parse_hazard(.hzr_sas_blocks(txt)[[1L]])
  expect_equal(eval(got$call[["weights"]], list(DEAD = c(1, 0, 1))),
               c(1, 1, 1))
  # And an ICENSOR job with a 0/1 EVENT and no WEIGHT still weights interval
  # rows by C3 and everything else by 1 -- what #154 shipped.
  txt2 <- .hzr_sas_normalise(paste(
    "%HAZARD( PROC HAZARD DATA=A CONDITION=14;",
    "EVENT DEAD; TIME T; ICENSOR C3 = CT;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ))
  got2 <- .hzr_parse_hazard(.hzr_sas_blocks(txt2)[[1L]])
  env <- list(DEAD = c(1, 0, 0), C3 = c(0, 3, 0), CT = c(1, 1, 1),
              T = c(5, 5, 5))
  expect_equal(eval(got2$call[["weights"]], env), c(1, 3, 1))
})

test_that("the refusal reaches both the untranslated callout and a stop() chunk", {
  # Two places, and the second is the one that matters: a reader who scrolls
  # past a callout still gets whatever the fit chunk produces.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(c(
    "%HAZARD( PROC HAZARD DATA=A CONDITION=14;",
    "EVENT DEAD; TIME T; LCENSOR ST; ICENSOR C3 = CT;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ), f)
  expect_warning(hzr_translate_sas(f), "LCENSOR")
  job <- suppressWarnings(hzr_translate_sas(f))
  expect_true("LCENSOR + ICENSOR" %in% job$untranslated$construct)
  qmd <- paste(.hzr_render_qmd(job), collapse = "\n")
  expect_match(qmd, "UNTRANSLATED: LCENSOR \\+ ICENSOR")
  expect_match(qmd, "stop\\(")
  # No fit is emitted at all -- not a fit guarded by a warning.
  expect_false(grepl("fit <- hazard(", qmd, fixed = TRUE))
})

test_that("RCENSOR's C2 is a count: a censored row's weight is C2, not 1", {
  # #162: RCENSOR names C2 itself (hazard_y.y `rcensorstmt : RCENSOR NAME
  # { setvar(13,$2); }`; rcnsprc.c sets c2name from statement field 13), and
  # C2 is "COUNT OF CENSORED INDIVIDUALS AT TIME=T" (setlik.c header). When
  # c2name is non-blank readc2.c reads it straight from the data -- the
  # `C2 = ONE` derivation applies only when it is BLANK. So a genuine count
  # of 4 is four censored individuals, not one.
  got <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T",
                               RCENSOR = "NCENS"))
  expect_equal(
    eval(got$weights_expr, list(DEAD = c(0, 0, 2), NCENS = c(1, 4, 0))),
    c(1, 4, 2)
  )
})

test_that("C2 stays unweighted by WEIGHT, count or not", {
  # WT multiplies no exposure (#840), C2's least of all, and that does not
  # change just because the job named C2 itself (#158).
  got <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T",
                               RCENSOR = "NCENS", WEIGHT = "WT"))
  expect_equal(
    eval(got$weights_expr,
         list(DEAD = c(0, 2), NCENS = c(4, 0), WT = c(9, 3))),
    c(4, 2)
  )
  # A censored row never reads WT, even through event_weights.
  expect_equal(
    eval(got$event_weights_expr,
         list(DEAD = c(0, 2), NCENS = c(4, 0), WT = c(9, 3))),
    c(1, 3)
  )
})

test_that("an ICENSOR + RCENSOR job weights its censored rows by C2", {
  got <- .hzr_censor_spec(list(TIME = "T", ICENSOR = c("C3", "CTIME"),
                               RCENSOR = "NCENS"))
  expect_equal(
    eval(got$weights_expr, list(C3 = c(3, 0), NCENS = c(0, 5))),
    c(3, 5)
  )
})

test_that("RCENSOR still adds no status branch: C2 > 0 is right-censored, code 0", {
  got <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T",
                               RCENSOR = "NCENS"))
  expect_equal(
    eval(got$status_expr, list(DEAD = c(0, 0, 2), NCENS = c(1, 4, 0))),
    c(0, 0, 1)
  )
})

test_that("a row that is both an event and right-censored stops, rather than picking one", {
  # readobs.c deletes a row only when BOTH counts are zero (ic10 && ic20), so
  # a row with C1 > 0 AND C2 > 0 survives and setlik.c sums the two
  # contributions: it is an event of count C1 AND a right-censored
  # observation of count C2 at once. hazard() carries one status and one
  # weight per row and cannot say that (#162).
  got <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T",
                               RCENSOR = "NCENS", WEIGHT = "WT"))
  err <- tryCatch(
    eval(got$status_expr, list(DEAD = 1, NCENS = 2, WT = 3)),
    error = function(e) conditionMessage(e)
  )
  expect_match(err, "both non-zero")
  # The message must name the counts and event weights the split-out rows
  # need, or the remedy it prescribes cannot be carried out.
  expect_match(err, "with count DEAD and", fixed = TRUE)
  # "NCENS" alone also matches "NCENS * WT", so it cannot catch c2 being
  # weighted here -- #158 re-introduced inside the remedy this very message
  # prescribes. Assert the count C2 actually needs, and that it is bare.
  expect_match(err, "with count NCENS.", fixed = TRUE)
  expect_false(grepl("NCENS * WT", err, fixed = TRUE))
  expect_match(err, "WT as `event_weights`", fixed = TRUE)
  # Non-mixed rows are untouched: this is not a blanket refusal of the job.
  expect_equal(
    eval(got$status_expr,
         list(DEAD = c(1, 0), NCENS = c(0, 2), WT = c(3, 3))),
    c(1, 0)
  )
})

test_that("a row that is both interval- and right-censored stops", {
  # The C2 + C3 pairing has its own deletion rule in readobs.c (ic30 && ic20),
  # so it too survives with both counts positive (#162).
  got <- .hzr_censor_spec(list(TIME = "T", ICENSOR = c("C3", "CTIME"),
                               RCENSOR = "NCENS"))
  expect_error(
    eval(got$status_expr, list(C3 = 1, NCENS = 2, CTIME = 4, T = 5)),
    "both non-zero"
  )
  expect_equal(
    eval(got$status_expr,
         list(C3 = c(1, 0), NCENS = c(0, 2), CTIME = c(4, 4), T = c(5, 5))),
    c(2, 0)
  )
  # A row readct.c deletes (CTIME after TIME) is no collision (#556).
  expect_no_error(
    eval(got$status_expr, list(C3 = 1, NCENS = 2, CTIME = 6, T = 5)))
})

test_that("the EVENT/ICENSOR guard reads the rows readct.c leaves (#556)", {
  # On the binary, a row with DEAD > 0 and C3 > 0 is fitted as one event of
  # count DEAD + C3 when CTIME == TIME (readct.c:18-23), and deleted when
  # CTIME is after TIME, missing or negative (readct.c:9-17). Only a row
  # with a genuine interval is both at once.
  got <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T",
                               ICENSOR = c("C3", "CT"), WEIGHT = "WT"))
  d <- list(DEAD = c(1, 2, 1), C3 = c(2, 1, 1), CT = c(5, 7, NA),
            T = c(5, 5, 5), WT = c(4, 3, 1))
  expect_equal(eval(got$status_expr, d), c(1, 1, 1))
  # The degenerate row's count is DEAD + C3, and its event weight WT.
  expect_equal(eval(got$weights_expr, d)[[1L]], 3)
  expect_equal(eval(got$event_weights_expr, d)[[1L]], 4)
  expect_false(eval(got$keep_expr, d)[[2L]])
  expect_false(eval(got$keep_expr, d)[[3L]])
  # Known negative: CTIME before TIME is a real interval on an event row.
  expect_error(eval(got$status_expr,
                    list(DEAD = 1, C3 = 1, CT = 2, T = 5, WT = 1)),
               "both non-zero")
  # Without the degenerate interval, an event row's count is unchanged.
  expect_equal(eval(got$weights_expr,
                    list(DEAD = 2, C3 = 0, CT = 0, T = 5, WT = 3)), 2)
})

test_that("the guard is hoisted into its own chunk even with no ICENSOR", {
  # The guard has to run BEFORE the fit, and a braced block buried in
  # hazard(status = ...) is not something a reader of the rendered document
  # can see fire. ICENSOR jobs already hoist; an EVENT + RCENSOR job needs
  # the same treatment even though its time_lower gates on nothing.
  got <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T",
                               RCENSOR = "NCENS"))
  expect_equal(got$status_name, as.name(".hzr_status"))
  # And through the parser: the emitted status is the hoisted name, not the
  # expression, and the assignment chunk carries the guard.
  txt <- .hzr_sas_normalise(paste(
    "%HAZARD( PROC HAZARD DATA=A CONDITION=14;",
    "EVENT DEAD; TIME T; RCENSOR NCENS;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ))
  parsed <- .hzr_parse_hazard(.hzr_sas_blocks(txt)[[1L]])
  expect_equal(parsed$call[["status"]], as.name(".hzr_status"))
  expect_false(is.null(parsed$status_call))
  expect_error(
    eval(parsed$status_call, list(A = data.frame(DEAD = 1, NCENS = 1))),
    "both non-zero"
  )
})

test_that("no RCENSOR statement leaves the censored weight the literal 1", {
  # #154/#157/#158 non-regression. Without RCENSOR, c2name is blank and
  # readc2.c DERIVES C2 = ONE on exactly the rows where no other count
  # fires -- so 1 is right there, and no guard is possible either, because
  # the derived C2 cannot collide with a count that fired.
  for (st in list(list(EVENT = "DEAD", TIME = "T"),
                  list(EVENT = "DEAD", TIME = "T", WEIGHT = "WT"),
                  list(TIME = "T", ICENSOR = c("C3", "CTIME")))) {
    got <- .hzr_censor_spec(st)
    w <- eval(got$weights_expr,
              list(DEAD = 0, C3 = 0, WT = 7, CTIME = 1))
    expect_equal(w, 1)
  }
  plain <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T"))
  # Hoisted even here: the missing/negative guard on EVENT has to run ahead
  # of the fit, and every non-refused job names at least one count.
  expect_equal(plain$status_name, as.name(".hzr_status"))
  expect_equal(eval(plain$status_expr, list(DEAD = c(0, 1))), c(0, 1))
})

test_that("a 0/1 RCENSOR flag fits exactly as it did before #162", {
  # hz.te123.OMC.sas and hz.tm123.OMC.sas -- the only two corpus jobs with an
  # RCENSOR statement -- set CENSORED to 0/1, mutually exclusive with TE.
  # Their weights must not move: the fix is for counts above 1, and a
  # translator change that shifted the corpus would be the defect, not the
  # fix.
  got <- .hzr_censor_spec(list(EVENT = "TE", TIME = "INT_TE",
                               LCENSOR = "STARTTME", RCENSOR = "CENSORED"))
  env <- list(TE = c(1, 0, 1, 0), CENSORED = c(0, 1, 0, 1))
  expect_equal(eval(got$weights_expr, env), c(1, 1, 1, 1))
  expect_equal(eval(got$status_expr, env), c(1, 0, 1, 0))
  # LCENSOR still supplies the entry time, unconditionally.
  expect_equal(got$time_lower, as.name("STARTTME"))
})

test_that("a missing or negative count stops instead of fitting as censored", {
  # readc1.c/readc2.c/readc3.c apply ONE rule to every count the job names,
  # guarded only by the name being non-blank: ISMISS sets mdel, < ZERO sets
  # del, and readobs.c then skips setobs() and subtracts the row from Nobs.
  # A deleted row contributes nothing -- it is NOT a right-censored row of
  # weight 1, which is what `ifelse(count > 0, ...)` alone makes of a
  # negative count, and NA is what it makes of a missing one. Both change
  # the likelihood against SAS, so both stop.
  cases <- list(
    list(st = list(EVENT = "DEAD", TIME = "T"),
         var = "DEAD", ok = list(DEAD = c(0, 1, 2)),
         bad = list(list(DEAD = c(0, 1, NA)), list(DEAD = c(0, 1, -1)))),
    list(st = list(EVENT = "DEAD", TIME = "T", RCENSOR = "NCENS"),
         var = "NCENS", ok = list(DEAD = c(0, 1), NCENS = c(3, 0)),
         bad = list(list(DEAD = c(0, 1), NCENS = c(NA, 0)),
                    list(DEAD = c(0, 1), NCENS = c(-2, 0)))),
    list(st = list(TIME = "T", ICENSOR = c("C3", "CTIME")),
         # The status also reads CTIME against TIME since #543 (readct.c's
         # CTIME == TIME rule), so each frame carries both.
         var = "C3", ok = list(C3 = c(0, 4), CTIME = c(0, 1), T = c(1, 2)),
         bad = list(list(C3 = c(0, NA), CTIME = c(0, 1), T = c(1, 2)),
                    list(C3 = c(0, -4), CTIME = c(0, 1), T = c(1, 2))))
  )
  for (case in cases) {
    got <- .hzr_censor_spec(case$st)
    # The guard must be capable of NOT firing: a clean count still returns a
    # status vector, so a red result below is the guard, not a broken chunk.
    expect_type(eval(got$status_expr, case$ok), "double")
    for (env in case$bad) {
      expect_error(eval(got$status_expr, env), case$var, fixed = TRUE)
      expect_error(eval(got$status_expr, env), "missing or negative")
      expect_error(eval(got$status_expr, env), "deletes such rows")
    }
  }
})

test_that("a missing count is NOT treated as a zero count", {
  # Zero and missing are opposite in SAS: a zero count is KEPT (readobs.c
  # deletes an all-zero row only under its two blank-name-guarded rules, and
  # never when all three counts are named), while a missing one is always
  # deleted. Treating NA as non-firing would land the row in the fit as
  # right-censored of weight 1 -- a row SAS removed, contributing survival
  # mass at its time. Pin the asymmetry: zero flows through, NA stops.
  got <- .hzr_censor_spec(list(EVENT = "DEAD", TIME = "T"))
  expect_equal(eval(got$status_expr, list(DEAD = c(0, 1))), c(0, 1))
  expect_equal(eval(got$weights_expr, list(DEAD = c(0, 1))), c(1, 1))
  expect_error(eval(got$status_expr, list(DEAD = c(0, NA))),
               "missing or negative")
})

test_that("a missing count stops before hazard()'s weights check", {
  # The reported reproduction (PR #164 review): with the count NA, the
  # emitted weights ifelse() yields NA and hazard() aborts with "'weights'
  # must be non-negative and finite" -- a message that names neither the
  # variable nor the cause. The hoisted status chunk runs first and says
  # both, so that incidental message is never what the reader sees.
  txt <- .hzr_sas_normalise(paste(
    "%HAZARD( PROC HAZARD DATA=A CONDITION=14;",
    "EVENT DEAD; TIME T;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ))
  parsed <- .hzr_parse_hazard(.hzr_sas_blocks(txt)[[1L]])
  expect_equal(parsed$call[["status"]], as.name(".hzr_status"))
  a <- data.frame(DEAD = c(1, 0, 1, 0), T = c(1, 2, 3, 4))
  a$DEAD[3] <- NA
  env <- new.env()
  assign("A", a, envir = env)
  err <- expect_error(eval(parsed$status_call, env), "DEAD", fixed = TRUE)
  expect_no_match(conditionMessage(err), "non-negative and finite")
  # Same job, same data, count repaired: the chunk runs and the fit follows.
  a$DEAD[3] <- 1
  assign("A", a, envir = env)
  expect_silent(eval(parsed$status_call, env))
  expect_equal(get("A", envir = env)$.hzr_status, c(1, 0, 1, 0))
})
