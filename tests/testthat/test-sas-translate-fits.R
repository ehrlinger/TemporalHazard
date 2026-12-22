# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# test-sas-translate-fits.R -- nothing in the rest of the suite ever fits
# the translator's own output. An ICENSOR job's emitted call errored outright
# (time_lower carried the raw ICENSOR bounds for every row, which are NA off
# the interval-censored subset) until .hzr_censor_spec() started
# status-gating it; these tests fit the emitted calls so a regression here
# fails loudly instead of shipping as a document that merely renders.

test_that("an ICENSOR job's emitted call actually fits", {
  skip_on_cran()
  set.seed(1)
  n <- 40
  AVCS <- data.frame(
    INT_DEAD = stats::rexp(n, 0.2),
    DEAD = rep(c(1, 0, 0), length.out = n)
  )
  # ICENSOR's grammar (src/hazard/hazard_y.y) is `ICENSOR c3 = ctime;` -- an
  # event-COUNT variable (OBS column 4, C3), not a 0/1 flag, and a second
  # time variable that is the interval's LOWER bound (the interval runs
  # ctime -> TIME). C3FLAG is a count (any positive value fires), not
  # NA-gated; CTIME must precede INT_DEAD to be a valid lower bound.
  # Gated on DEAD == 0: a row where EVENT and C3 both fire is refused at
  # fit time (setlik.c sums the two contributions and hazard() carries one
  # status per row), so a fixture that mixes them tests the refusal, not
  # the fit.
  AVCS$C3FLAG <- as.numeric(seq_len(n) %% 5 == 0 & AVCS$DEAD == 0)
  AVCS$ICTIME <- ifelse(AVCS$C3FLAG > 0, AVCS$INT_DEAD * 0.5, NA)

  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste(
    "%HAZARD( PROC HAZARD DATA=AVCS CONDITION=14;",
    "EVENT DEAD; TIME INT_DEAD; ICENSOR C3FLAG = ICTIME;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ), f)

  job <- suppressWarnings(hzr_translate_sas(f))
  expect_equal(names(job$calls), c("data", "status", "fit"))
  # job$calls$fit is now `fit <- hazard(...)`; index into the hazard() call.
  # time_upper names TIME, hazard()'s own default, so hazard() does not warn
  # on every render that it used the default (#499).
  expect_identical(job$calls$fit[[3L]][["time_upper"]], as.name("INT_DEAD"))

  # Evaluate every emitted call in order, in an env holding the data. The
  # "data" chunk is a guard that fails loudly when the DATA= dataset was
  # never assigned (see translate-sas.R); it checks for a bound variable
  # literally named "AVCS", which the fit call's `data = AVCS` argument
  # never forces (hazard() only touches `data` on the formula path), so
  # bind AVCS itself. The "status" chunk this job emits
  # (.hzr_status <- with(AVCS, ifelse(...))) now wraps its SAS-column
  # expression in with(AVCS, ...), so it resolves those columns from AVCS
  # itself and needs no separate per-column binding.
  env <- new.env(parent = environment())
  env$AVCS <- AVCS
  w <- character()
  for (nm in names(job$calls)) {
    withCallingHandlers(eval(job$calls[[nm]], env), warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
  }
  expect_false(any(grepl("'time_upper' not provided", w, fixed = TRUE)))
  fit <- env$fit
  expect_s3_class(fit, "hazard")

  # This package has no logLik.hazard method (confirmed: methods("logLik")
  # lists none for class "hazard", and getS3method("logLik", "hazard",
  # optional = TRUE) is NULL). The translator now emits dist = "multiphase"
  # whenever it emits `phases` (see .hzr_parse_hazard()), but it still never
  # emits fit = TRUE -- forcing fit = TRUE here now fails with
  # "'names' attribute [5] must be the same length as the vector [2]" from
  # .hzr_optim_multiphase(), because the translator's `theta` carries only
  # the log(MUE)/log(MUC) scale starts, not the full parameter vector the
  # multiphase engine expects to seed from (it also wants the phase shape
  # starts, e.g. t_half/nu). That is a separate, already-tracked translator
  # gap (the "blind-start convergence" item), out of scope here. So
  # "actually fits" in this test still means: hazard()'s own
  # finite/non-negative validation on time_lower passes -- exactly the check
  # that errored before this fix -- and the bound is genuinely status-gated,
  # not just populated. time_upper is TIME itself, the ICENSOR interval's
  # upper bound. Comparing replicates (interval vs. non-interval rows), not a
  # summary statistic, per AGENTS.md's assertion-discipline rule.
  interval <- fit$data$status == 2
  expect_true(any(interval))
  expect_equal(fit$data$time_upper, fit$data$time)
  expect_false(anyNA(fit$data$time_lower))
  expect_true(all(fit$data$time_lower[!interval] == 0))
  expect_true(all(fit$data$time_lower[interval] > 0))
  expect_true(all(fit$data$time_lower[interval] < fit$data$time[interval]))
})

test_that("hz.te123.OMC's LCENSOR STARTTME round-trips to time_lower with no time_upper", {
  skip_on_cran()
  dir <- .hzr_sas_fixture_dir() # nolint: object_usage_linter.
  skip_if(is.na(dir), "SAS HAZARD fixture directory not available")
  src <- file.path(dir, "hz.te123.OMC.sas")
  skip_if_not(file.exists(src), "hz.te123.OMC.sas not available")

  # hz.te123.OMC.sas has TWO PROC HAZARD blocks; hzr_translate_sas() keeps
  # only the last block's fit call (translate-sas.R: `calls$fit <- r$call`
  # overwrites per block), and the second block has no LCENSOR at all.
  # Isolate the first block -- the one carrying the real corpus's
  # `LCENSOR STARTTME;` -- from the actual file text, rather than
  # hand-copying it, so this stays tied to the real corpus job rather than a
  # paraphrase of it.
  lines <- readLines(src, warn = FALSE)
  start <- grep("%HAZARD\\(", lines)[[1L]]
  stop_rel <- grep("^\\s*\\);\\s*$", lines[start:length(lines)])[[1L]]
  block <- lines[start:(start + stop_rel - 1L)]
  expect_true(any(grepl("LCENSOR\\s+STARTTME", block)))

  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(block, f)

  job <- suppressWarnings(hzr_translate_sas(f, out_dir = withr::local_tempdir()))
  # job$calls$fit is now `fit <- hazard(...)`; the hazard() call itself is
  # the assignment's right-hand side.
  fit_call <- job$calls$fit[[3L]]
  expect_equal(fit_call[["time_lower"]], as.name("STARTTME"))
  expect_null(fit_call[["time_upper"]])
})

test_that("a plain EVENT/TIME job's emitted call fits with no time_lower/time_upper", {
  skip_on_cran()
  set.seed(2)
  n <- 40
  AVCS <- data.frame(
    INT_DEAD = stats::rexp(n, 0.2),
    DEAD = rep(c(1, 0, 0), length.out = n)
  )

  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste(
    "%HAZARD( PROC HAZARD DATA=AVCS CONDITION=14;",
    "EVENT DEAD; TIME INT_DEAD;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ), f)

  job <- suppressWarnings(hzr_translate_sas(f))
  # The status chunk is emitted for every job now, not only ICENSOR or
  # multi-count ones: it carries the missing/negative guard on EVENT, which
  # has to run and be seen to run ahead of the fit.
  expect_equal(names(job$calls), c("data", "status", "fit"))
  # job$calls$fit is now `fit <- hazard(...)`; index into the hazard() call.
  expect_null(job$calls$fit[[3L]][["time_lower"]])
  expect_null(job$calls$fit[[3L]][["time_upper"]])

  env <- new.env(parent = environment())
  env$AVCS <- AVCS
  for (nm in names(job$calls)) suppressWarnings(eval(job$calls[[nm]], env))
  fit <- env$fit
  expect_s3_class(fit, "hazard")
  expect_null(fit$data$time_lower)
  expect_null(fit$data$time_upper)
})

test_that("a PARMS that builds no usable phase emits a stop(), not a fit", {
  # A template's `?` builds no phase and is not refused: the parser cannot
  # read it. (A MUE without a shape operand used to be here too; it now
  # builds on SAS's defaults, #345, and is executed in the test below.) The fit chunk
  # used to be hazard(fit = TRUE, theta = c()) under the default Weibull,
  # which rendered an unfitted object. The test above is the paired case: a
  # usable PARMS still emits hazard().
  # (A template's `?` used to be the example; PROC HAZARD's lexer rejects `?`,
  # so it is now a syntax stop (U1). An operand written with spaces around `=`
  # is joined and read now (#421). A macro-only PARMS is the parser's own
  # limit: SAS expands it and runs the job, this parser cannot read it.)
  for (parms in c("PARMS &ALLPARMS;")) {
    f <- withr::local_tempfile(fileext = ".sas")
    writeLines(paste(
      "%HAZARD( PROC HAZARD DATA=AVCS CONDITION=14;",
      "EVENT DEAD; TIME INT_DEAD;", parms, ");"
    ), f)
    job <- suppressWarnings(hzr_translate_sas(f))
    expect_identical(job$calls$fit[[3L]][[1L]], as.name("stop"), info = parms)
    msg <- tryCatch(eval(job$calls$fit, new.env()), error = conditionMessage)
    expect_match(msg, "builds no phase this translator could use", info = parms)
    # A MUE or MUL with no shape operand now builds its phase (#345), so the
    # message must not offer it as a cause.
    expect_no_match(msg, "with no shape operand", fixed = TRUE, info = parms)
    # Not the reference's own refusal, which needs a PARMS the parser read.
    expect_false(any(grepl("modterm.c", job$untranslated$reason, fixed = TRUE)),
                 info = parms)
  }
})

# #683: times drawn from one exponential give the early phase nothing to fit,
# so its t_half runs past the data and hazard() refuses the fit. Here 30% of
# the times come from an early hazard (mean 0.125, near the jobs' THALF=0.15),
# so the early phase is identified and the fit stays clear of the limit.
early_tt <- function(n) {
  ifelse(stats::runif(n) < 0.3, stats::rexp(n, 8), stats::rexp(n, 0.2))
}

test_that("the emitted call fits the multiphase model, not a Weibull", {
  skip_on_cran()
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste(
    "%HAZARD( PROC HAZARD DATA=D CONDITION=14;",
    "EVENT DEAD; TIME TT;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  # job$calls$fit is now `fit <- hazard(...)`; index into the hazard() call.
  cl <- job$calls$fit[[3L]]
  # phases are silently discarded unless dist is multiphase
  expect_equal(cl[["dist"]], "multiphase")

  set.seed(1)
  n <- 200
  D <- data.frame(TT = early_tt(n),
                  DEAD = rep(c(1, 0), length.out = n))
  env <- new.env(parent = environment())
  for (nm in names(job$calls)) {
    if (identical(nm, "data")) next
    eval(job$calls[[nm]], env)
  }
  fit <- env$fit
  expect_s3_class(fit, "hazard")
  # The decisive assertion: the fitted object must actually BE multiphase.
  expect_equal(fit$spec$dist, "multiphase")
  expect_length(fit$spec$phases, 2L)
  expect_null(fit$fit$limit)
})

test_that("evaluating the emitted call emits no 'phases is ignored' warning", {
  skip_on_cran()
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste(
    "%HAZARD( PROC HAZARD DATA=D CONDITION=14;",
    "EVENT DEAD; TIME TT;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  set.seed(1)
  n <- 200
  D <- data.frame(TT = early_tt(n),
                  DEAD = rep(c(1, 0), length.out = n))
  env <- new.env(parent = environment())
  w <- character(0)
  withCallingHandlers(
    for (nm in names(job$calls)) {
      if (identical(nm, "data")) next
      eval(job$calls[[nm]], env)
    },
    warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("phases' is ignored", w, fixed = TRUE)))
  expect_null(env$fit$fit$limit)
})

# theta used to carry only c(log(MUE), log(MUC)) -- the multiphase engine's
# theta_start is the full interleaved vector (one block per phase; see
# .hzr_phase_theta_names()), so forcing fit = TRUE on the emitted call
# failed outright with "'names' attribute [5] must be the same length as
# the vector [2]". .hzr_parse_parms() now builds theta by walking the same
# early -> constant -> late phase order the phases themselves are built in.

test_that("theta is the full interleaved multiphase vector", {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste(
    "%HAZARD( PROC HAZARD DATA=D CONDITION=14;",
    "EVENT DEAD; TIME TT;",
    "PARMS MUE=0.2361727 THALF=0.1512095 NU=1.438652 M=1 FIXM",
    "MUC=0.0005436977; );"
  ), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  # job$calls$fit is now `fit <- hazard(...)`; index into the hazard() call.
  expect_equal(
    eval(job$calls$fit[[3L]][["theta"]]),
    c(log(0.2361727), log(0.1512095), 1.438652, 1, log(0.0005436977))
  )
})

test_that("the emitted call fits end to end", {
  skip_on_cran()
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste(
    "%HAZARD( PROC HAZARD DATA=D CONDITION=14;",
    "EVENT DEAD; TIME TT;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  ), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  set.seed(1)
  n <- 300
  D <- data.frame(TT = stats::rexp(n, 0.2),
                  DEAD = rep(c(1, 0), length.out = n))
  env <- new.env(parent = environment())
  for (nm in names(job$calls)) {
    if (identical(nm, "data")) next
    eval(job$calls[[nm]], env)
  }
  fit <- env$fit
  expect_s3_class(fit, "hazard")
  expect_equal(fit$spec$dist, "multiphase")
  expect_length(fit$fit$theta, 5L)
})

# The emitted HAZPRED survival call carries conf.type = "logit" because SAS's
# hzp_calc_srv_CL.c builds the limits on Z = log(e^H - 1) = logit(1 - S),
# where predict.hazard() defaults to "log-log". A shape assertion on the call
# cannot tell whether predict() honours the argument or silently ignores it,
# so this evaluates the emitted call and checks the bounds it actually
# produces.

test_that("the emitted HAZPRED call produces logit bounds, not the default", {
  skip_on_cran()
  set.seed(17)
  n <- 60
  df <- data.frame(time = stats::rexp(n, 0.3),
                   status = stats::rbinom(n, 1, 0.6),
                   x = stats::rnorm(n))
  fit <- hazard(survival::Surv(time, status) ~ x, data = df, dist = "weibull",
                theta = c(0.5, 1, 0), fit = TRUE)

  txt <- .hzr_sas_normalise(paste(
    "DATA P; DO MONTHS=1 TO 12 BY 1; OUTPUT; END;",
    # TIME names a variable of the grid: `TIME TIME;` over this grid is a job
    # PROC HAZPRED stops on (hazpred/timeprc.c:16-20), and the grid is refused.
    "%HAZPRED( PROC HAZPRED DATA=P INHAZ=E.H OUT=P; TIME MONTHS; );"
  ))
  emitted <- .hzr_parse_hazpred(.hzr_sas_blocks(txt)[[1L]], txt)$call

  env <- new.env(parent = environment())
  env$fit <- fit
  env$P <- data.frame(time = c(0.5, 1, 2, 5), x = 0)
  got <- eval(emitted, env)

  # At PROC HAZPRED's default one-SE level (#493): the emitted call carries
  # it, so a reference at predict()'s 0.95 default would differ in level,
  # not only in transform.
  one_se <- 2 * stats::pnorm(1) - 1
  logit <- predict(fit, newdata = env$P, type = "survival", se.fit = TRUE,
                   level = one_se, conf.type = "logit")
  loglog <- predict(fit, newdata = env$P, type = "survival", se.fit = TRUE,
                    level = one_se, conf.type = "log-log")

  expect_equal(got, logit)
  # The decisive check: the two transforms must genuinely disagree here, or
  # `expect_equal(got, logit)` would pass no matter which one predict() used.
  expect_false(isTRUE(all.equal(logit$lower, loglog$lower)))
  expect_false(isTRUE(all.equal(logit$upper, loglog$upper)))
  expect_true(all(got$lower <= got$fit & got$fit <= got$upper))
  expect_true(all(got$lower >= 0 & got$upper <= 1))
})

# PROC HAZPRED draws a one-SE band unless CLIMITS= names a level in (0, 1):
# its default CLIMITS is 0 (hazpred/stmtprc.c:14) and any value outside
# (0, 1) gives a multiplier of one (hazpred/hzpp.c:8-9). The emitted
# predict() calls left `level` at 0.95 and discarded CLIMITS=, so every band
# was 1.96 times too wide (#493). These evaluate the emitted calls and
# compare their bounds with predict() at the level SAS would use.
hazpred_493 <- local({
  fit <- NULL
  function(opts) {
    if (is.null(fit)) {
      set.seed(17)
      df <- data.frame(time = stats::rexp(60, 0.3),
                       status = stats::rbinom(60, 1, 0.6),
                       x = stats::rnorm(60))
      fit <<- hazard(survival::Surv(time, status) ~ x, data = df,
                     dist = "weibull", theta = c(0.5, 1, 0), fit = TRUE)
    }
    txt <- .hzr_sas_normalise(paste(
      "DATA P; DO MONTHS=1 TO 12 BY 1; OUTPUT; END;",
      sprintf(
        "%%HAZPRED( PROC HAZPRED DATA=P INHAZ=E.H OUT=P %s; TIME MONTHS; );",
        opts
      )
    ))
    parsed <- .hzr_parse_hazpred(.hzr_sas_blocks(txt)[[1L]], txt)
    env <- new.env(parent = globalenv())
    env$fit <- fit
    env$P <- data.frame(time = c(0.5, 1, 2, 5), x = 1)
    ref <- function(type, level) {
      predict(fit, newdata = env$P, type = type, se.fit = TRUE, level = level,
              conf.type = if (type == "survival") "logit" else "log-log")
    }
    # A block PROC HAZPRED rejects emits a warning and no prediction (#514),
    # so the warnings are collected rather than left to the test's reporter.
    warns <- character(0)
    run <- function(call) {
      if (is.null(call)) return(NULL)
      withCallingHandlers(eval(call, env), warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    }
    surv <- run(parsed$call)
    haz <- run(parsed$call_haz)
    list(surv = surv, haz = haz, ref = ref, warnings = warns,
         untranslated = parsed$untranslated)
  }
})
one_se_493 <- 2 * stats::pnorm(1) - 1

test_that("emitted HAZPRED bands are one SE by default, not 95% (#493)", {
  skip_on_cran()
  got <- hazpred_493("")
  # Known positive: the standard errors are real, so a 95% and a one-SE band
  # genuinely differ and the comparisons below can fail.
  expect_true(all(got$surv$se.fit > 0) && all(got$haz$se.fit > 0))
  expect_equal(got$surv, got$ref("survival", one_se_493))
  expect_equal(got$haz, got$ref("hazard", one_se_493))
  # The width against predict()'s 95% default, on the logit scale the
  # survival limits are built on, is 1 / 1.96, not 1.
  wide <- got$ref("survival", 0.95)
  ratio <- (stats::qlogis(got$surv$upper) - stats::qlogis(got$surv$lower)) /
    (stats::qlogis(wide$upper) - stats::qlogis(wide$lower))
  expect_equal(ratio, rep(1 / stats::qnorm(0.975), 4L))
})

test_that("CLIMITS=0.9 draws 90% bands on both calls (#493)", {
  skip_on_cran()
  got <- hazpred_493("CLIMITS=0.9")
  expect_equal(got$surv, got$ref("survival", 0.9))
  expect_equal(got$haz, got$ref("hazard", 0.9))
  expect_false(isTRUE(all.equal(got$surv$lower,
                                got$ref("survival", one_se_493)$lower)))
})

test_that("CLIMITS=95, outside (0, 1), is SAS's one-SE band (#493)", {
  skip_on_cran()
  got <- hazpred_493("CLIMITS=95")
  expect_equal(got$surv, got$ref("survival", one_se_493))
  expect_equal(got$haz, got$ref("hazard", one_se_493))
})

test_that("CLIMITS=1, the upper boundary, is SAS's one-SE band (#493)", {
  skip_on_cran()
  # hzpp.c:8 tests CLimit >= ONE, so 1 itself is outside (0, 1). A level of
  # 1 passed to predict() is an error, not a band.
  got <- hazpred_493("CLIMITS=1")
  expect_equal(got$surv, got$ref("survival", one_se_493))
})

# PROC HAZPRED rejects the block, so the document warns and predicts nothing
# rather than drawing a band SAS never draws (#514).
expect_no_prediction_493 <- function(got, opt) {
  expect_null(got$haz)
  expect_false(is.data.frame(got$surv))
  expect_length(got$warnings, 1L)
  expect_match(got$warnings, "This document makes no prediction for this block.",
               fixed = TRUE, info = opt)
  expect_match(got$warnings, paste0("not `", sub("^CLIMITS=", "", opt), "`"),
               fixed = TRUE, info = opt)
}

test_that("CLIMITS=1. and CLIMITS=9E-1 are rejected, as SAS rejects them (#493)", {
  skip_on_cran()
  # The SAS lexer's NUMBER needs digits after a point and a point before an
  # exponent (hazpred_l.l:13-16), so both are syntax errors there.
  for (opt in c("CLIMITS=1.", "CLIMITS=9E-1")) {
    got <- hazpred_493(opt)
    expect_equal(got$untranslated$construct, "CLIMITS", info = opt)
    expect_match(got$untranslated$reason, "syntax error", fixed = TRUE,
                 info = opt)
    expect_no_prediction_493(got, opt)
  }
})

test_that("CLIMITS=0 is SAS's one-SE band (#493)", {
  skip_on_cran()
  got <- hazpred_493("CLIMITS=0")
  expect_equal(got$surv, got$ref("survival", one_se_493))
})

test_that("NOCL wins over a later CLIMITS=, as in hzpp.c (#493)", {
  skip_on_cran()
  got <- hazpred_493("NOCL CLIMITS=0.9")
  # se.fit = FALSE: a bare vector of survival, with no bounds at all.
  expect_false(is.data.frame(got$surv))
  expect_equal(got$surv, got$ref("survival", one_se_493)$fit)
})

test_that("a CLIMITS= value SAS cannot lex is recorded, not read (#493)", {
  skip_on_cran()
  got <- hazpred_493("CLIMITS=-0.9")
  expect_equal(got$untranslated$construct, "CLIMITS")
  expect_match(got$untranslated$reason, "syntax error", fixed = TRUE)
  expect_no_prediction_493(got, "CLIMITS=-0.9")
})

test_that("an orphan MUE and MUL translate to the fit of their written defaults (#345)", {
  skip_on_cran()
  # Execute the emitted chunks, not their text: PARMS names both phases by
  # scale only, and PROC HAZARD runs them on its shape defaults. The fit must
  # be the one the same defaults written out produce -- same model, same
  # start -- and a real likelihood, not the optimizer's 1e10 penalty.
  translate_and_fit <- function(parms, data) {
    f <- withr::local_tempfile(fileext = ".sas")
    writeLines(paste(
      "%HAZARD( PROC HAZARD DATA=D NOCONSERVE;",
      "EVENT DEAD; TIME TT;", parms, ");"
    ), f)
    job <- suppressWarnings(hzr_translate_sas(f))
    env <- new.env(parent = asNamespace("TemporalHazard"))
    env$D <- data
    for (nm in names(job$calls)) suppressWarnings(eval(job$calls[[nm]], env))
    list(job = job, fit = env$fit)
  }
  withr::local_seed(345)
  n <- 400
  dat <- data.frame(TT = stats::rweibull(n, 0.8, 5),
                    DEAD = stats::rbinom(n, 1, 0.7))
  orphan <- translate_and_fit("PARMS MUE=0.2 MUL=0.05;", dat)
  written <- translate_and_fit(
    "PARMS MUE=0.2 THALF=1 NU=2 M=1 MUL=0.05 GAMMA=1 ALPHA=1 ETA=2;", dat
  )
  expect_s3_class(orphan$fit, "hazard")
  expect_equal(length(orphan$fit$spec$phases), 2L)
  expect_true(orphan$fit$fit$converged)
  expect_gt(orphan$fit$fit$objective, -1e9)
  expect_identical(orphan$fit$fit$theta, written$fit$fit$theta)
  expect_identical(orphan$fit$fit$objective, written$fit$fit$objective)
  expect_equal(orphan$job$untranslated$reason, written$job$untranslated$reason)
})

test_that("every covariate after a '/' option reaches the fitted model (#342)", {
  skip_on_cran()
  # Executed, not shape-asserted: the fit must carry OPMOS and Y, and must
  # not carry the excluded X. Before #342 the chunk fitted ~AGE + MAL only.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste(
    "%HAZARD( PROC HAZARD DATA=D CONDITION=14;",
    "EVENT DEAD; TIME TT;",
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005;",
    "EARLY AGE, MAL/I, OPMOS;",
    "CONSTANT X/E, Y; );"
  ), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  set.seed(3)
  n <- 150
  D <- data.frame(TT = early_tt(n),
                  DEAD = rep(c(1, 0, 1), length.out = n),
                  AGE = stats::rnorm(n), MAL = rep(0:1, length.out = n),
                  OPMOS = stats::runif(n), X = stats::rnorm(n),
                  Y = stats::rnorm(n))
  res <- suppressWarnings(render_sim(job, list(D = D)))
  expect_true(res$ok, info = paste(res$results, collapse = "; "))
  cf <- names(stats::coef(res$env$fit))
  expect_true(all(c("phase_1.AGE", "phase_1.MAL", "phase_1.OPMOS",
                    "phase_2.Y") %in% cf), info = paste(cf, collapse = " "))
  expect_false(any(grepl("\\.X$", cf)), info = paste(cf, collapse = " "))
  expect_null(res$env$fit$fit$limit)
})

test_that("a phase variable outside the model still deletes its missing rows (#342)", {
  skip_on_cran()
  # getrisk.c collects every phase-statement variable and readobs.c drops a
  # row where any is missing, whether or not the variable is estimated. An
  # /E variable is not in hazard()'s formula, so hazard() cannot drop those
  # rows. The status chunk used to stop and say so (#344); since #395 its
  # keep column drops them, as SAS does, and warns with the count.
  job_for <- function(stmts) {
    f <- withr::local_tempfile(fileext = ".sas", .local_envir = parent.frame())
    writeLines(paste(
      "%HAZARD( PROC HAZARD DATA=D CONDITION=14; EVENT DEAD; TIME TT;",
      "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005;", stmts, ");"), f)
    suppressWarnings(hzr_translate_sas(f))
  }
  set.seed(4)
  n <- 150
  D <- data.frame(TT = stats::rexp(n, 0.2),
                  DEAD = rep(c(1, 0, 1), length.out = n),
                  AGE = stats::rnorm(n), X = stats::rnorm(n),
                  Y = stats::rnorm(n))
  D_na <- D
  D_na$X[1:40] <- NA

  job <- job_for("EARLY AGE; CONSTANT X/E, Y;")
  warned <- character(0)
  res <- withCallingHandlers(
    render_sim(job, list(D = D_na)),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(res$ok, info = paste(res$results, collapse = "; "))
  hit <- grep("missing phase variable", warned, value = TRUE)
  expect_length(hit, 1L)
  expect_match(hit, ": 40 rows of 150.", fixed = TRUE)
  expect_match(hit, "X 40", fixed = TRUE)
  expect_identical(length(res$env$fit$data$time), 110L)
  # Complete X: nothing to delete, and the model still leaves X out.
  res <- suppressWarnings(render_sim(job, list(D = D)))
  expect_true(res$ok, info = paste(res$results, collapse = "; "))

  # X missing only where the modelled AGE is missing too: hazard() drops
  # those rows itself, so they are exactly the rows SAS deletes, and there is
  # nothing to stop for (#340 item 8). The guard used to stop here.
  D_same <- D
  D_same$AGE[1:40] <- NA
  D_same$X[1:40] <- NA
  res <- suppressWarnings(render_sim(job, list(D = D_same)))
  expect_true(res$ok, info = paste(res$results, collapse = "; "))
  # The fit used exactly the rows SAS keeps: the same chunks rendered on the
  # 110 complete rows give the same estimates. (fit$data keeps all rows; the
  # multiphase path drops incomplete design rows while fitting.)
  sub <- suppressWarnings(render_sim(job, list(D = D_same[-(1:40), ])))
  expect_true(sub$ok, info = paste(sub$results, collapse = "; "))
  expect_equal(stats::coef(res$env$fit), stats::coef(sub$env$fit))

  # A second statement for a phase adds to the first (hazard_y.y appends),
  # it does not replace it.
  job <- job_for("EARLY AGE; EARLY Y;")
  res <- suppressWarnings(render_sim(job, list(D = D)))
  expect_true(res$ok, info = paste(res$results, collapse = "; "))
  expect_true(all(c("phase_1.AGE", "phase_1.Y") %in%
                    names(stats::coef(res$env$fit))))
})

# A job PROC HAZARD itself does not run binds its fit to NULL under a warning
# that carries the reason (#435); before, the fit chunk was a stop(), which
# halted the render at the first such job. Returns that warning's text, and
# asserts the binding and that no hazard() call was emitted.
.null_fit_msg <- function(job, slot = "fit", info = NULL) {
  expect_identical(job$calls[[slot]], call("<-", as.name(slot), NULL),
                   info = info)
  expect_false("hazard" %in% unlist(lapply(job$calls, all.names)), info = info)
  ch <- grep("^refusal", names(job$calls), value = TRUE)
  expect_length(ch, 1L)
  if (!length(ch)) return("no refusal chunk")
  tryCatch({
    eval(job$calls[[ch]], new.env())
    "no warning"
  }, warning = conditionMessage)
}

test_that("a job with no DATA= and phase covariates emits no fit (#311, #435)", {
  # With no DATA= the fit chunk has no `data`, and hazard() refuses a phase
  # formula with nothing to evaluate it in (#299): the chunk stopped with
  # advice to pass `data =`, an argument the SAS job never had.
  translate <- function(src) {
    f <- withr::local_tempfile(fileext = ".sas", .local_envir = parent.frame())
    writeLines(src, f)
    suppressWarnings(hzr_translate_sas(f))
  }
  parms <- "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005;"
  set.seed(1)
  n <- 60
  D <- data.frame(TT = stats::rexp(n, 0.2),
                  DEAD = rep(c(1, 0), length.out = n),
                  MAL = rep(c(0, 1, 1), length.out = n))

  for (cov in c("EARLY MAL=0;", "CONSTANT MAL=0;")) {
    job <- translate(paste("%HAZARD( PROC HAZARD CONDITION=14;",
                           "EVENT DEAD; TIME TT;", parms, cov, ");"))
    expect_match(.null_fit_msg(job, info = cov), "no DATA=", info = cov)
    expect_true(any(job$untranslated$construct == "DATA="), info = cov)
    # Executed where the variables exist as vectors, the way a reader who
    # binds them would render it: no fit is drawn from them.
    res <- suppressWarnings(render_sim(job, as.list(D)))
    expect_true(res$ok, info = cov)
    expect_null(res$env$fit)
  }

  # No covariates: still refused, because %HAZARD refuses any job with no
  # DATA= (#497). This control used to assert a fit from the bound vectors.
  # The reason no longer claims a phase has covariates.
  job <- translate(paste("%HAZARD( PROC HAZARD CONDITION=14;",
                         "EVENT DEAD; TIME TT;", parms, ");"))
  expect_match(.null_fit_msg(job), "names no DATA= dataset. SAS", fixed = TRUE)
  expect_true(any(job$untranslated$construct == "DATA="))

  # Paired control. DATA= with the same covariate: a fit, and the phase carries MAL.
  skip_on_cran()
  job <- translate(paste("%HAZARD( PROC HAZARD DATA=D CONDITION=14;",
                         "EVENT DEAD; TIME TT;", parms, "EARLY MAL=0; );"))
  expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"))
  expect_false(any(job$untranslated$construct == "DATA="))
  res <- suppressWarnings(render_sim(job, list(D = D)))
  expect_true(res$ok, info = paste(res$results, collapse = "; "))
  expect_true("phase_1.MAL" %in% names(stats::coef(res$env$fit)))
})

test_that("a job with no DATA= and no phase variable is refused, as %HAZARD refuses it (#497)", {
  # %HAZARD looks for DATA on the PROC statement and, finding none, prints
  # "HAZARD not attempted" (hazard.sas:11-15, :145-152). The chunk used to fit
  # from whatever INT_DEAD and DEAD the rendering session held.
  translate <- function(src) {
    f <- withr::local_tempfile(fileext = ".sas", .local_envir = parent.frame())
    writeLines(src, f)
    suppressWarnings(hzr_translate_sas(f))
  }
  body <- "CONDITION=14; EVENT DEAD; TIME INT_DEAD; PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"
  n <- 60
  D <- data.frame(INT_DEAD = stats::qexp(seq_len(n) / (n + 1), 0.2),
                  DEAD = rep(c(1, 0), length.out = n))

  job <- translate(paste("%HAZARD( PROC HAZARD", body))
  expect_match(.null_fit_msg(job), "HAZARD not attempted", fixed = TRUE)
  row <- job$untranslated[job$untranslated$construct == "DATA=", ]
  expect_equal(nrow(row), 1L)
  expect_match(row$reason, "hazard.sas:11-15", fixed = TRUE)
  # Rendered where the variables exist, the document fits nothing from them.
  res <- suppressWarnings(render_sim(job, as.list(D)))
  expect_true(res$ok)
  expect_null(res$env$fit)

  # Known positive: the same job with DATA= fits from that dataset.
  job <- translate(paste("%HAZARD( PROC HAZARD DATA=D", body))
  expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"))
  expect_false(any(job$untranslated$construct == "DATA="))
  res <- suppressWarnings(render_sim(job, list(D = D)))
  expect_true(res$ok, info = paste(res$results, collapse = "; "))
  expect_s3_class(res$env$fit, "hazard")
})

test_that("the no-DATA= refusal claims a SAS refusal only where SAS makes one (#497 review)", {
  msg_for <- function(proc) {
    f <- withr::local_tempfile(fileext = ".sas", .local_envir = parent.frame())
    writeLines(paste("%HAZARD(", proc, "EVENT DEAD; TIME INT_DEAD;",
                     "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005; );"), f)
    job <- suppressWarnings(hzr_translate_sas(f))
    # Only a certain SAS refusal binds a NULL fit (#435); an uncertain one
    # (a macro that may carry DATA=, a substring DATA) still stops, since
    # SAS may run it and there is nothing here to fit it from.
    if (identical(job$calls$fit[[3L]][[1L]], as.name("stop"))) {
      return(tryCatch(eval(job$calls$fit), error = conditionMessage))
    }
    .null_fit_msg(job, info = proc)
  }
  # SAS expands &OPTS before %HAZARD reads the statement, so it may carry DATA=.
  m <- msg_for("PROC HAZARD &OPTS CONDITION=14;")
  expect_no_match(m, "SAS does not run it", fixed = TRUE)
  expect_match(m, "&OPTS", fixed = TRUE)
  # %HAZARD's check is a substring test (hazard.sas:11), which the DATA in
  # MYDATA satisfies, so the macro does not stop with "HAZARD not attempted".
  m <- msg_for("PROC HAZARD OUTHAZ=MYDATA CONDITION=14;")
  expect_no_match(m, "HAZARD not attempted", fixed = TRUE)
  expect_match(m, "substring", fixed = TRUE)
  # DATA=WORK. names WORK; the syntax error is the `.` after it.
  m <- msg_for("PROC HAZARD DATA=WORK. CONDITION=14;")
  expect_match(m, "unexpected text (hazard_l.l:79-80, :176)", fixed = TRUE)
  # Known positive: no DATA anywhere, no macro: the macro refusal stands.
  expect_match(msg_for("PROC HAZARD CONDITION=14;"), "HAZARD not attempted", fixed = TRUE)
})

test_that("a job PROC HAZARD rejects at parse emits no fit (#340, #435)", {
  job_for <- function(stmt) {
    f <- withr::local_tempfile(fileext = ".sas", .local_envir = parent.frame())
    writeLines(paste("%HAZARD( PROC HAZARD DATA=D CONDITION=14; EVENT DEAD; TIME TT;",
                     "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005;", stmt, ");"), f)
    suppressWarnings(hzr_translate_sas(f))
  }
  cases <- c("EARLY AGE/EI, Y;" = "hazard_l.l:176",
             "EARLY AGE/E ORDER=2, Y;" = "przconc.c:45-53",
             "EARLY AGE/E/I, Y;" = "syntax error",
             "SELECTION; EARLY AGE/EI, Y;" = "hazard_l.l:176")
  for (stmt in names(cases)) {
    job <- job_for(stmt)
    m <- .null_fit_msg(job, info = stmt)
    expect_match(m, cases[[stmt]], fixed = TRUE, info = stmt)
    expect_match(m, "PROC HAZARD does not run this job", fixed = TRUE,
                 info = stmt)
    expect_false("fit_base" %in% names(job$calls), info = stmt)
  }
  # SAS stops at parse before any semantic check, so the parse refusal must
  # win even over a job that also lacks EVENT, which otherwise stops the
  # whole translation first (Copilot, #396).
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines("%HAZARD( PROC HAZARD DATA=D; TIME TT; PARMS MUE=0.2 THALF=0.15 NU=1; EARLY AGE/EI; );", f)
  job <- suppressWarnings(hzr_translate_sas(f))
  expect_match(.null_fit_msg(job), "hazard_l.l:176", fixed = TRUE)
  # Control: the same options written the way SAS accepts them still fit.
  job <- job_for("EARLY AGE/E I, Y;")
  expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"))
})

test_that("a phase variable missing from the data is named, not 'object not found' (#340)", {
  f <- withr::local_tempfile(fileext = ".sas")
  # The shapes are held (FIXTHALF FIXNU): the data are noise, and with a free
  # t_half the control fit sat at the t_half -> Inf limit, kept on one machine
  # and refused on another (the 1.3.1 lri release suite). The test is about
  # the column check, not the fit.
  writeLines(paste("%HAZARD( PROC HAZARD DATA=D CONDITION=14; EVENT DEAD; TIME TT;",
                   "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005 FIXTHALF FIXNU;",
                   "EARLY AGE, ZZ; CONSTANT QQ/E; );"), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  set.seed(9)
  D <- data.frame(TT = stats::rexp(60), DEAD = rep(c(1, 0), 30), AGE = stats::rnorm(60))
  res <- suppressWarnings(render_sim(job, list(D = D)))
  expect_false(res$ok)
  expect_match(res$results[["status"]], "phase statements name ZZ, QQ", fixed = TRUE)
  expect_match(res$results[["status"]], "not columns of D", fixed = TRUE)
  expect_false(exists("fit", envir = res$env, inherits = FALSE))
  # Control: with the columns present, the chunk runs.
  D$ZZ <- stats::rnorm(60)
  D$QQ <- stats::rnorm(60)
  res <- suppressWarnings(render_sim(job, list(D = D)))
  expect_true(res$ok, info = paste(res$results, collapse = "; "))
  # A column named like the dataset must not mask it (Copilot, #396). Inside
  # transform(), `D` resolved to that column, whose names() are NULL, so the
  # check refused a job whose variables were all present.
  D$D <- seq_len(60)
  res <- suppressWarnings(render_sim(job, list(D = D)))
  expect_true(res$ok, info = paste(res$results, collapse = "; "))
  # A phase variable that is not numeric: PROC HAZARD refuses the job
  # (vfynvar.c:22-26 "VARIABLE NOT NUMERIC" sets semerr; hazard.c:249-251
  # exits), while hazard() would dummy-code it and fit.
  D$ZZ <- rep(c("a", "b"), 30)
  res <- suppressWarnings(render_sim(job, list(D = D)))
  expect_false(res$ok)
  expect_match(res$results[["status"]], "These phase variables are not numeric: ZZ.",
               fixed = TRUE)
  expect_false(exists("fit", envir = res$env, inherits = FALSE))
})

test_that("every reachable SETG3 refusal reaches the reader (#359)", {
  # The whole reachable set, not a sample. Twelve codes can fire through
  # .hzr_parse_parms(): the nine the exhaustive search in
  # test-sas-parse-parms.R pins for the .hzr_setg3_notes() trace, plus the
  # three the FIXGE2/FIXGAE2 constraint block raises itself (SETG3940,
  # SETG3990, SETG31000). Each is RENDERED: the fit chunk must fail and bind
  # no `fit`, which is the consequence a reader meets, rather than the
  # message text we happen to emit.
  refusals <- c(
    # site: .hzr_setg3_notes() -- entry checks, setg3.c:269-284
    SETG3900 = "PARMS MUL=0.2 TAU=0 FIXTAU GAMMA=2 ETA=1;",
    SETG3910 = "PARMS MUL=0.2 TAU=1 GAMMA=0 FIXGAMMA ETA=1;",
    SETG3920 = "PARMS MUL=0.2 TAU=1 GAMMA=2 ALPHA=-1 FIXALPHA ETA=1;",
    SETG3930 = "PARMS MUL=0.2 TAU=1 GAMMA=2 ETA=0 FIXETA;",
    # site: .hzr_setg3_notes() -- SETG3_weibull and the alpha fixup
    SETG3960 = "PARMS MUL=0.2 TAU=1 GAMMA=0 ETA=0.25 FIXGE2 WEIBULL;",
    SETG3970 = "PARMS MUL=0.2 TAU=1 GAMMA=2 ETA=0 WEIBULL;",
    SETG3980 = "PARMS MUL=0.2 TAU=1 GAMMA=4 ETA=0.25 ALPHA=0 WEIBULL;",
    SETG31020 = "PARMS MUL=0.2 TAU=1 GAMMA=1 ETA=1 FIXGAMMA FIXETA;",
    SETG31040 = "PARMS MUL=0.2 TAU=1 GAMMA=1 ETA=1 ALPHA=3 FIXALPHA;",
    # site: the constraint block's own alpha = 0 case, which the trace cannot
    # see because it takes ga_two as FALSE
    SETG3980_gae2 = paste("PARMS MUL=0.2 TAU=1 GAMMA=4 ETA=0.25 ALPHA=0",
                          "FIXALPHA FIXGAE2 WEIBULL;"),
    # site: the constraint block, FIXGE2 with both shapes fixed off 2
    SETG3990 = paste("PARMS MUL=0.2 TAU=1 GAMMA=4 ETA=0.25 FIXGAMMA FIXETA",
                     "FIXGE2 WEIBULL;"),
    # site: the constraint block, FIXGAE2 with ALPHA fixed off the constraint
    SETG31000 = paste("PARMS MUL=0.2 TAU=1 GAMMA=4 ETA=0.25 ALPHA=3 FIXALPHA",
                      "FIXGAE2 WEIBULL;"),
    # site: SETG3_ignore_tau under both flags, ALPHA fixed away from 1
    SETG3940 = paste("PARMS MUL=0.2 TAU=1 GAMMA=4 ETA=0.5 ALPHA=3 FIXALPHA",
                     "FIXGAE2 FIXGE2 WEIBULL;")
  )
  translate <- function(parms) {
    f <- withr::local_tempfile(fileext = ".sas", .local_envir = parent.frame())
    writeLines(paste("%HAZARD( PROC HAZARD DATA=D CONDITION=14;",
                     "EVENT DEAD; TIME TT;", parms, ");"), f)
    suppressWarnings(hzr_translate_sas(f))
  }
  set.seed(359)
  n <- 80
  D <- data.frame(TT = stats::rexp(n, 0.2), DEAD = rep(c(1, 0), length.out = n))

  # Since 2026-09-22 every such job warns, so a rendered document completes
  # and carries the reason instead of halting on it. Most still emit the fit.
  #
  # These five refuse a shape value that is out of range, and hzr_phase()
  # will not build a phase from that same value, so a fit chunk would halt
  # the render there. Since #435 they bind the fit to NULL instead, under the
  # same warning, which now also says no fit is emitted.
  no_fit <- c("SETG3910", "SETG3920", "SETG3930", "SETG3960", "SETG3970")
  for (label in names(refusals)) {
    code <- sub("_gae2$", "", label)
    job <- translate(refusals[[label]])
    warn_nm <- grep("^refusal", names(job$calls), value = TRUE)
    expect_length(warn_nm, 1L)
    msgs <- character(0)
    withCallingHandlers(eval(job$calls[[warn_nm[[1L]]]], new.env()),
                        warning = function(x) {
                          msgs <<- c(msgs, conditionMessage(x))
                          invokeRestart("muffleWarning")
                        })
    # The code reaches the reader, the construct is listed, and the fit is
    # emitted, or NULL exactly where no phase can be built. All three, for
    # every class.
    expect_match(paste(msgs, collapse = " "), code, fixed = TRUE, info = label)
    expect_gt(NROW(job$untranslated), 0L)
    if (label %in% no_fit) {
      expect_identical(job$calls$fit, quote(fit <- NULL), info = label)
      expect_match(paste(msgs, collapse = " "), "emits no fit for this job",
                   fixed = TRUE, info = label)
      res <- suppressWarnings(render_sim(job, list(D = D)))
      expect_true(res$ok, info = label)
      expect_null(res$env$fit)
    } else {
      expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"),
                       info = label)
    }
  }

  # The paired control: a job PROC HAZARD runs still renders a fit. Without
  # it, a fix that refused everything would pass every assertion above.
  ok <- translate("PARMS MUL=0.2 TAU=1 GAMMA=4 ETA=0.25 WEIBULL;")
  ok_res <- suppressWarnings(render_sim(ok, list(D = D)))
  expect_true(ok_res$ok)
  expect_s3_class(get("fit", envir = ok_res$env, inherits = FALSE), "hazard")

  # The second control, and the one this change nearly got wrong: a constraint
  # flag without WEIBULL reaches SETG3 down a path the trace does not model,
  # so the trace's verdict is not PROC HAZARD's. PROC HAZARD fits both of
  # these, and the old narrowing let them render. Under U1 (and after two
  # review passes found the hand-derived non-WEIBULL path wrong both ways)
  # the translation stops on them, saying it cannot tell -- never calling
  # them refused.
  for (ops in c("PARMS MUL=0.2 TAU=1 GAMMA=4 ETA=0.5 FIXGAMMA FIXETA FIXGE2;",
                "PARMS MUL=0.2 TAU=1 GAMMA=4 ETA=1 ALPHA=2 FIXALPHA FIXGAE2;")) {
    job <- translate(ops)
    # These now warn and still fit, so the reason reaches the reader through
    # the refusal chunk rather than through an error.
    warn_nm <- grep("^refusal", names(job$calls), value = TRUE)
    expect_length(warn_nm, 1L)
    msgs <- character(0)
    withCallingHandlers(eval(job$calls[[warn_nm[[1L]]]], new.env()),
                        warning = function(x) {
                          msgs <<- c(msgs, conditionMessage(x))
                          invokeRestart("muffleWarning")
                        })
    msg <- paste(msgs, collapse = " ")
    expect_match(msg, "cannot tell whether PROC HAZARD refuses", fixed = TRUE, info = ops)
    expect_no_match(msg, "refused before any fit", fixed = TRUE, info = ops)
  }
})

# --- U1: a job PROC HAZARD refuses, or fits differently, warns and fits -----
# John's decision (2026-09-19), as amended on 2026-09-22: when the translator
# knows PROC HAZARD refuses a job, or fits a model other than the one it would
# emit, the document EMITS the fit with a loud warning above it and a row in
# $untranslated, rather than either stopping or fitting with a row the reader
# may never see. The first form of the decision stopped; that halted Quarto
# before it wrote any output, including for the jobs preceding the refused
# one, so the warning carries the message instead.

.u1_job <- function(proc = "", parms, env = parent.frame()) {
  f <- withr::local_tempfile(fileext = ".sas", .local_envir = env)
  writeLines(paste0("%HAZARD( PROC HAZARD DATA=D", proc,
                    "; EVENT DEAD; TIME TT; PARMS ", parms, "; );"), f)
  suppressWarnings(hzr_translate_sas(f))
}
# Since 2026-09-22 a job PROC HAZARD would refuse, or fit differently, is
# EMITTED with a loud warning and an $untranslated row, so a rendered
# document completes and carries the reason instead of halting on it. These
# helpers assert that whole contract, not just one half of it.
.u1_refusal_chunk <- function(job) {
  nm <- grep("^refusal", names(job$calls), value = TRUE)
  if (!length(nm)) NULL else job$calls[[nm[[1L]]]]
}
# The no-fit routes. A job SAS certainly does not run warns in the refusal
# chunk and binds the fit to NULL (#435); one this translation cannot emit
# although SAS may run it (a syntax error a later `(` clears, #461) still
# stops in the fit chunk.
.u1_halts <- function(job) {
  identical(job$calls$fit[[3L]][[1L]], as.name("stop"))
}
.u1_null_fit <- function(job) {
  !is.null(.u1_refusal_chunk(job)) &&
    identical(job$calls$fit, quote(fit <- NULL))
}
.u1_stops <- function(job) .u1_halts(job) || .u1_null_fit(job)
# The warn route: the fit IS emitted, a refusal chunk warns, and the
# construct is listed. All three, because any one alone is a half-contract.
.u1_warns_and_fits <- function(job) {
  !is.null(.u1_refusal_chunk(job)) &&
    NROW(job$untranslated) > 0L &&
    identical(job$calls$fit[[3L]][[1L]], as.name("hazard"))
}
# A refusal must reach the reader by ONE of two routes and never neither:
# it warns and still fits, or -- where the value PROC HAZARD refuses is also
# one hzr_phase() will not build -- there is no fit to emit and it stops.
.u1_refuses <- function(job) .u1_warns_and_fits(job) || .u1_stops(job)
# The reason text, by whichever route carried it.
.u1_msg <- function(job) {
  ch <- .u1_refusal_chunk(job)
  if (is.null(ch)) {
    if (!.u1_halts(job)) {
      return("no refusal")
    }
    return(tryCatch({
      eval(job$calls$fit, new.env())
      "no error"
    }, error = conditionMessage))
  }
  # Evaluate the emitted chunk rather than reading its text: what a reader of
  # the rendered document receives is the warning, not the source.
  msgs <- character(0)
  withCallingHandlers(eval(ch, new.env()), warning = function(x) {
    msgs <<- c(msgs, conditionMessage(x))
    invokeRestart("muffleWarning")
  })
  if (length(msgs)) paste(msgs, collapse = " ") else "no warning"
}

test_that("a PARMS syntax error warns and still fits (U1, #421)", {
  for (p in c("MUE=0.2 THALF=0.5 NU=1E-3", "MUE=0.2 THALF=0.5 NU",
              "MUE=0.2 THALF=0.5 NU = ABC", "MUE=0.2 THALF=0.5 FIXG1")) {
    job <- .u1_job(parms = p)
    expect_true(.u1_refuses(job), info = p)
    expect_match(.u1_msg(job), "PROC HAZARD does not run this job", fixed = TRUE,
                 info = p)
  }
  # Controls. An ordinary job is not refused at all. A macro piece is
  # INDETERMINATE, not a syntax error: SAS expands it before PROC HAZARD
  # reads the statement, so it must never be reported as a job PROC HAZARD
  # does not run. (It is still carried as an unread operand, which is a
  # different claim and is asserted elsewhere.)
  job <- .u1_job(parms = "MUE=0.2 THALF=0.5 NU=1")
  expect_false(.u1_refuses(job))
  job <- .u1_job(parms = "MUE=0.2 THALF=0.5 NU=1 &X")
  expect_false(grepl("PROC HAZARD does not run this job", .u1_msg(job),
                     fixed = TRUE))
})

test_that("a PROC-line value the lexer rejects warns and still fits (U1, #403)", {
  for (proc in c(" MAXITER=1E5", " CONDITION=5.")) {
    job <- .u1_job(proc = proc, parms = "MUE=0.2 THALF=1 NU=1")
    expect_true(.u1_refuses(job), info = proc)
    msg <- .u1_msg(job)
    expect_match(msg, "PROC HAZARD does not run this job", fixed = TRUE, info = proc)
    expect_match(msg, "hazard_l.l:33-38", fixed = TRUE, info = proc)
  }
  job <- .u1_job(proc = " MAXITER=200 CONDITION=14", parms = "MUE=0.2 THALF=1 NU=1")
  expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"))
})

test_that("MAXITER or CONDITION with no value warns and still fits (U1, #433)", {
  # hazard_y.y:63-64 are `MAXITER '=' NUMBER` and `CONDITION '=' NUMBER`.
  # No NUMBER, no rule: the option falls to `hazardopt : error` (:77),
  # yyerror latches yysynerr (yyerror.c:19) and initprz.c:75-77 terminates
  # the procedure. So an empty value is a syntax error exactly as a
  # non-numeric one is, and a bare keyword with no `=` is too.
  for (proc in c(" MAXITER=", " MAXITER =", " CONDITION=", " CONDITION =",
                 " MAXITER", " CONDITION")) {
    job <- .u1_job(proc = proc, parms = "MUE=0.2 THALF=1 NU=1")
    expect_true(.u1_refuses(job), info = proc)
    msg <- .u1_msg(job)
    expect_match(msg, "PROC HAZARD does not run this job", fixed = TRUE, info = proc)
    expect_match(msg, "hazard_y.y:63-64", fixed = TRUE, info = proc)
  }
  # A macro is still exempt: SAS expands it before PROC HAZARD reads the
  # statement, so whether a NUMBER arrives is not knowable here.
  job <- .u1_job(proc = " MAXITER=&N", parms = "MUE=0.2 THALF=1 NU=1")
  expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"))
  # And a value that is present and numeric is untouched. MAXITER alone
  # leaves no row; CONDITION always leaves one, because hazard() reads no
  # `condition` and that is recorded rather than emitted (#384). So the
  # assertion is that neither is REJECTED, not that nothing is recorded.
  job <- .u1_job(proc = " MAXITER=200", parms = "MUE=0.2 THALF=1 NU=1")
  expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"))
  expect_identical(NROW(job$untranslated), 0L)
  job <- .u1_job(proc = " MAXITER=200 CONDITION=14", parms = "MUE=0.2 THALF=1 NU=1")
  expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"))
  expect_false(any(grepl("syntax error", job$untranslated$reason, fixed = TRUE)))
})

test_that("a spaced PROC-line option is read, not dropped (U1 review 4, #421)", {
  # SAS's lexer skips whitespace (hazard_l.l:32), so MAXITER = 250 is one
  # option. Read as three tokens it is dropped, and the fit then runs on
  # hazard()'s own iteration limit rather than the job's 250 -- a different
  # model with no refusal. Asserted on the emitted call, not on the parse.
  for (p in c(" MAXITER=250", " MAXITER = 250", " MAXITER= 250",
              " MAXITER =250")) {
    job <- .u1_job(proc = p, parms = "MUE=0.2 THALF=1 NU=1")
    expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"), info = p)
    expect_true(any(grepl("maxit = 250", deparse(job$calls$fit), fixed = TRUE)),
                info = p)
    expect_identical(NROW(job$untranslated), 0L, info = p)
  }
  # The PROC HAZPRED line joins the same way: its grid name survives.
  hp <- .hzr_parse_hazpred(list(text = "PROC HAZPRED DATA = G INHAZ = HZ"), "")
  expect_false(any(hp$untranslated$reason == "unknown PROC HAZPRED option"))
})

test_that("FIXMNU1 on an active early phase warns and still fits (U1, #358)", {
  job <- .u1_job(parms = "MUE=0.2 THALF=1 NU=2 M=0.5 FIXMNU1")
  expect_true(.u1_refuses(job))
  msg <- .u1_msg(job)
  expect_match(msg, "FIXMNU1", fixed = TRUE)
  expect_match(msg, "|M*NU| = 1", fixed = TRUE)
  expect_match(msg, "#358", fixed = TRUE)
  # With no early phase there is nothing for FIXMNU1 to constrain: SAS fits.
  job <- .u1_job(parms = "MUL=0.2 TAU=1 GAMMA=2 ETA=1 FIXMNU1")
  expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"))
})

# --- U1, r-reviewer pass 1 on the branch: false refusals and missed ones ---

test_that("a macro value or call is never refused as a syntax error (U1 review)", {
  # SAS expands `&X` and `%CALL` before PROC HAZARD reads the statement.
  for (cs in list(list(proc = " MAXITER=&MX", parms = "MUE=0.2 THALF=1 NU=1"),
                  list(proc = " CONDITION=&C", parms = "MUE=0.2 THALF=1 NU=1"),
                  list(proc = "", parms = "MUE=0.2 THALF=1 NU=1 %FIXOPTS"),
                  list(proc = "", parms = "MUE=0.2 THALF=1 NU=&V"))) {
    job <- .u1_job(proc = cs$proc, parms = cs$parms)
    info <- paste(cs$proc, cs$parms)
    expect_false(grepl("does not run", .u1_msg(job), fixed = TRUE), info = info)
  }
})

test_that("an unspaced non-numeric PARMS value is a syntax error (U1 review)", {
  job <- .u1_job(parms = "MUE=0.2 THALF=0.5 NU=ABC")
  expect_true(.u1_refuses(job))
  expect_match(.u1_msg(job), "PROC HAZARD does not run this job", fixed = TRUE)
})

test_that("FIXMNU1 warns honestly, even where it might constrain nothing (U1 review 2)", {
  # The vacuous-FIXMNU1 exemption was dropped after its sign cases went wrong
  # (M*NU = -1 is vacuous too; M = NU = -1 is SETG1920). The stop claims
  # neither that PROC HAZARD runs the job nor that it refuses it.
  for (p in c("MUE=0.2 THALF=1 NU=1 M=1 FIXM FIXNU FIXMNU1",
              "MUE=0.2 THALF=0.5 M=-1 NU=1 FIXM FIXNU FIXMNU1")) {
    job <- .u1_job(parms = p)
    expect_true(.u1_refuses(job), info = p)
    msg <- .u1_msg(job)
    expect_match(msg, "cannot emit PROC HAZARD's model", fixed = TRUE, info = p)
    expect_no_match(msg, "runs this job", fixed = TRUE, info = p)
  }
  # M = NU = -1, both fixed, IS SETG1920, and the HAZARD binary refuses it
  # (fixtures/setg1-oracle.csv), so it now says so rather than that it
  # cannot tell (#424).
  msg <- .u1_msg(.u1_job(
    parms = "MUE=0.2 THALF=0.5 M=-1 NU=-1 FIXM FIXNU FIXMNU1"))
  expect_match(msg, "(SETG1920)", fixed = TRUE)
  expect_no_match(msg, "cannot emit PROC HAZARD's model", fixed = TRUE)
})

test_that("SETG3's entry refusals warn on the constraint path too (U1 review)", {
  # setg3.c:269-284 run before any constraint or WEIBULL logic.
  for (p in c("MUL=0.2 TAU=0 FIXTAU GAMMA=2 ETA=1 FIXGE2",
              "MUL=0.2 TAU=1 GAMMA=0 FIXGAMMA ETA=1 FIXGAE2",
              "MUL=0.2 TAU=1 GAMMA=2 ALPHA=-1 FIXALPHA ETA=1 FIXGE2")) {
    job <- .u1_job(parms = p)
    expect_true(.u1_refuses(job), info = p)
    expect_match(.u1_msg(job), "SETG39[0-3]0", info = p)
  }
})

test_that("FIXGE2/FIXGAE2 without WEIBULL warns, saying it cannot tell (U1 review 2)", {
  # The non-WEIBULL constraint path (SETG3_all_gt_0(), SETG3_alpha_le_0(), ...)
  # is not modelled here, and hand-deriving it went wrong twice. Every such
  # job stops and claims neither a refusal nor a run -- including the jobs
  # where the emitted phase happens to be SAS's model (loud, not wrong).
  for (p in c("MUL=0.2 TAU=1 GAMMA=4 ETA=0.25 FIXGAMMA FIXETA FIXGE2",
              "MUL=0.2 TAU=1 GAMMA=3 ETA=1 FIXGE2",
              "MUL=0.2 TAU=1 GAMMA=4 ETA=0.5 FIXGAMMA FIXETA FIXGE2",
              "MUL=0.2 TAU=1 GAMMA=1 ETA=1 ALPHA=0 FIXALPHA FIXGAMMA FIXETA FIXGE2",
              "MUL=0.2 TAU=1 GAMMA=4 ETA=1 ALPHA=0 FIXALPHA FIXGAMMA FIXETA FIXGAE2",
              "MUL=0.2 TAU=1 GAMMA=4 ETA=1 ALPHA=3 FIXGAMMA FIXETA FIXGAE2")) {
    job <- .u1_job(parms = p)
    expect_true(.u1_refuses(job), info = p)
    msg <- .u1_msg(job)
    expect_match(msg, "cannot tell whether PROC HAZARD refuses", fixed = TRUE, info = p)
    expect_no_match(msg, "runs this job", fixed = TRUE, info = p)
  }
  # The same shapes with WEIBULL are the mirrored path, and fit.
  expect_false(.u1_refuses(.u1_job(parms = "MUL=0.2 TAU=1 GAMMA=3 ETA=1 FIXGE2 WEIBULL")))
  expect_false(.u1_refuses(.u1_job(parms = "MUL=0.2 TAU=1 GAMMA=4 ETA=0.5 FIXGAMMA FIXETA FIXGE2 WEIBULL")))
})

test_that("DELTA != 0 and a FIXTAU with no TAU written warn (U1 review)", {
  job <- .u1_job(parms = "MUE=0.2 THALF=1 NU=1 DELTA=0.5")
  expect_true(.u1_refuses(job))
  expect_match(.u1_msg(job), "DELTA", fixed = TRUE)
  job <- .u1_job(parms = "MUL=0.2 GAMMA=2 ETA=1 FIXTAU")
  expect_true(.u1_refuses(job))
  expect_match(.u1_msg(job), "0.75*Tmax", fixed = TRUE)
  # Controls: DELTA = 0 is R's model; a written positive TAU is fixed at it.
  expect_false(.u1_refuses(.u1_job(parms = "MUE=0.2 THALF=1 NU=1 DELTA=0")))
  # DELTA is read only by SETG1 (setg1.c:306), which runs only for an active
  # early phase (shape.c:19-21): a late-only job ignores it.
  expect_false(.u1_refuses(.u1_job(parms = "MUL=0.2 TAU=1 GAMMA=2 ETA=1 DELTA=0.5")))
  expect_false(.u1_refuses(.u1_job(parms = "MUL=0.2 TAU=2 GAMMA=2 ETA=1 FIXTAU")))
})

test_that("a template placeholder or a bare % is a syntax error, not filled in (U1 review 2)", {
  # `NU=?` used to fit with NU filled from SAS's default; PROC HAZARD's lexer
  # rejects `?` (hazard_l.l:178). `50%` is no macro: % with no name after it.
  for (p in c("MUE=0.2 THALF=1 NU=?", "MUE=0.2 THALF=1 NU=50%")) {
    job <- .u1_job(parms = p)
    expect_true(.u1_refuses(job), info = p)
    expect_match(.u1_msg(job), "PROC HAZARD does not run this job", fixed = TRUE, info = p)
  }
  expect_match(.u1_msg(.u1_job(parms = "MUE=0.2 THALF=1 NU=?")), "fill it in", fixed = TRUE)
})

test_that("U1 review 3: the last DELTA wins, and more known-unfittable jobs warn", {
  # hazard_y.y:138 is last-wins, so DELTA=0.5 DELTA=0 runs at delta = 0 --
  # exactly what is emitted.
  expect_false(.u1_refuses(.u1_job(parms = "MUE=0.2 DELTA=0.5 DELTA=0 NU=1 M=1 THALF=1")))
  # An unknown PROC option IS a lexer catch-all in PROC HAZARD, but this
  # parser's block text can carry another step's keywords (a %repeat call
  # brings a DATA step through), so it is recorded rather than refused.
  job <- .u1_job(proc = " FOO", parms = "MUE=0.2 THALF=1 NU=1")
  expect_false(.u1_refuses(job))
  expect_true("FOO" %in% job$untranslated$construct)
  # FIXTAU whose TAU this parser could not read: PROC HAZARD fixes TAU at the
  # written value or at 0.75*Tmax, never at the 1 the emitted phase pins.
  job <- .u1_job(parms = "MUL=0.2 GAMMA=1 TAU=&T FIXTAU")
  expect_true(.u1_refuses(job))
  expect_match(.u1_msg(job), "FIXTAU", fixed = TRUE)
  # An active MU whose phase this parser could not build: PROC HAZARD fits
  # that phase, so the emitted model is short of one.
  job <- .u1_job(parms = "MUE=0.2 THALF=0.5 NU=1 M=1 MUL=0.3 &SHAPE FIXGE2")
  expect_true(.u1_refuses(job))
  expect_match(.u1_msg(job), "MUL", fixed = TRUE)
  # Control: the same job with the late shape written builds both phases.
  expect_false(.u1_refuses(.u1_job(parms = "MUE=0.2 THALF=0.5 NU=1 M=1 MUL=0.3 GAMMA=2 ETA=1 WEIBULL")))
})

test_that("U1 review 4: spaces around `=` are SAS's job, not a refusal (#421)", {
  # hazard_l.l:32 skips whitespace, so `MAXITER = 50` and `THALF = 0.3` are
  # the same jobs as their unspaced forms. They used to be split apart here:
  # the PROC line called them a syntax error (a false refusal), and PARMS
  # filled the operand from SAS's default and fitted a model PROC HAZARD does
  # not fit. Operands are joined before parsing.
  job <- .u1_job(proc = " MAXITER = 50", parms = "MUE=0.2 THALF=1 NU=1")
  expect_false(.u1_refuses(job))
  # `fit_base` exists only for a SELECTION job, and this one has none, so an
  # earlier `expect_equal(job$calls$fit_base %||% job$calls$fit,
  # job$calls$fit)` reduced to expect_equal(x, x) and could not fail (#433
  # review). Assert the property that was meant instead: no base-fit chunk is
  # emitted, which a SELECTION regression here WOULD break.
  expect_false("fit_base" %in% names(job$calls))
  # The value is read, not defaulted.
  job <- .u1_job(parms = "MUE=0.2 THALF = 0.3 NU = 1 M=1")
  expect_false(.u1_refuses(job))
  src <- paste(deparse(job$calls$fit), collapse = " ")
  expect_match(src, "t_half = 0.3", fixed = TRUE)
  expect_match(src, "nu = 1", fixed = TRUE)
  # Each spelling joins.
  for (p in c("MUE=0.2 THALF= 0.3 NU=1 M=1", "MUE=0.2 THALF =0.3 NU=1 M=1")) {
    src <- paste(deparse(.u1_job(parms = p)$calls$fit), collapse = " ")
    expect_match(src, "t_half = 0.3", fixed = TRUE, info = p)
  }
  # A joined operand SAS still rejects is still a syntax stop.
  expect_true(.u1_refuses(.u1_job(parms = "MUE=0.2 THALF = ABC NU=1")))
  # An unknown HAZARD statement keyword is recorded, for the same reason.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT; FOO BAR;",
                   "PARMS MUL=0.2 TAU=1 GAMMA=2 ETA=1 WEIBULL; );"), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  expect_false(.u1_refuses(job))
  expect_true("FOO" %in% job$untranslated$construct)
})

test_that("every refusal class warns AND lists a row, and a clean job does neither", {
  # The contract John set on 2026-09-22, asserted as a whole and over the
  # whole class list rather than one example: a job PROC HAZARD would refuse,
  # or would fit differently, EMITS the fit, warns loudly, and names the
  # construct in $untranslated. Any one of the three alone is a half-contract:
  # a warning nobody can grep afterwards, a row nobody reads at render, or a
  # fit that quietly disappeared.
  classes <- list(
    "PARMS value the lexer rejects"  = list("", "MUE=0.2 THALF=1 NU=1E-3"),
    "PARMS value keyword, no number" = list("", "MUE=0.2 THALF=1 NU"),
    "PARMS keyword outside grammar"  = list("", "MUE=0.2 THALF=1 NU=1 FIXG1"),
    "PARMS flag given a value"       = list("", "MUE=0.2 THALF=1 NU=1 FIXNU=1"),
    "PROC value the lexer rejects"   = list(" MAXITER=1E5", "MUE=0.2 THALF=1 NU=1"),
    "PROC option with no value"      = list(" MAXITER=", "MUE=0.2 THALF=1 NU=1"),
    "template ? placeholder"         = list("", "MUE=0.2 THALF=? NU=1"),
    "FIXMNU1 on an active early"     = list("", "MUE=0.2 THALF=1 NU=2 M=0.5 FIXMNU1"),
    "DELTA != 0 on an active early"  = list("", "MUE=0.2 THALF=0.3 NU=1 DELTA=0.5"),
    "FIXTAU with no TAU written"     = list("", "MUL=0.2 GAMMA=2 ETA=1 ALPHA=1 FIXTAU"),
    "FIXGAE2 without WEIBULL"        = list("", "MUL=0.1 TAU=8 ALPHA=2 GAMMA=5 ETA=1 FIXGAE2"),
    "an operand read as a macro"     = list("", "MUE=0.2 THALF=0.3 NU=1 M=0 &FLAGS")
  )
  for (nm in names(classes)) {
    job <- .u1_job(proc = classes[[nm]][[1L]], parms = classes[[nm]][[2L]])
    expect_true(.u1_warns_and_fits(job), info = nm)
    # Spelled out, so a failure says which half broke.
    expect_false(is.null(.u1_refusal_chunk(job)), info = nm)
    expect_gt(NROW(job$untranslated), 0L)
    expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"), info = nm)
    expect_no_match(.u1_msg(job), "no warning", fixed = TRUE, info = nm)
  }

  # KNOWN NEGATIVE: a job PROC HAZARD runs, translated faithfully, must raise
  # neither half. Without it a change that warned on everything would satisfy
  # every assertion above.
  clean <- .u1_job(parms = "MUE=0.2 THALF=1 NU=1")
  expect_null(.u1_refusal_chunk(clean))
  expect_identical(NROW(clean$untranslated), 0L)
  expect_identical(clean$calls$fit[[3L]][[1L]], as.name("hazard"))
})

test_that("SETG3's entry refusals are raised in the C's own order (#433 review)", {
  # setg3.c:269-284 (src/model/, pin dad7978) checks TAU, then GAMMA, then
  # ALPHA, then ETA, and EACH RETURNS before the next -- and all four return
  # before SETG3_ignore_tau() at :309-323 and before the WEIBULL branch. So a
  # job tripping two of them is refused by the FIRST, and a message naming the
  # later code names a refusal PROC HAZARD never reaches.
  #
  # One case per adjacent pair, plus the entry-vs-WEIBULL case that prompted
  # this: it named SETG3980 while SAS returns SETG3910.
  pairs <- list(
    # TAU before GAMMA
    list(parms = "MUL=0.2 TAU=0 FIXTAU GAMMA=0 FIXGAMMA ETA=1",
         want = "SETG3900", notwant = "SETG3910"),
    # GAMMA before ALPHA
    list(parms = "MUL=0.2 TAU=1 GAMMA=0 FIXGAMMA ALPHA=-1 FIXALPHA ETA=1",
         want = "SETG3910", notwant = "SETG3920"),
    # ALPHA before ETA
    list(parms = "MUL=0.2 TAU=1 GAMMA=2 ALPHA=-1 FIXALPHA ETA=0 FIXETA",
         want = "SETG3920", notwant = "SETG3930"),
    # ETA before the WEIBULL branch
    list(parms = "MUL=0.2 TAU=1 GAMMA=2 ETA=0 FIXETA ALPHA=0 FIXALPHA WEIBULL",
         want = "SETG3930", notwant = "SETG3980"),
    # the reported case: an entry refusal before the FIXGAE2 alpha rule
    list(parms = paste("MUL=0.2 TAU=1 GAMMA=0 FIXGAMMA ETA=1 ALPHA=0",
                       "FIXALPHA FIXGAE2 WEIBULL"),
         want = "SETG3910", notwant = "SETG3980")
  )
  for (p in pairs) {
    job <- .u1_job(parms = p$parms)
    msg <- .u1_msg(job)
    expect_match(msg, p$want, fixed = TRUE, info = p$parms)
    # The point is not only that the right code appears, but that the LATER
    # one does not: flag_refusal() keeps the first reason, so a wrong order
    # shows up as the later code appearing instead.
    expect_no_match(msg, p$notwant, fixed = TRUE, info = p$parms)
  }
})

test_that("an entry refusal is recorded once, with no rewrite after it (#458)", {
  # setg3.c:269-284 (pin dad7978) checks TAU, GAMMA, ALPHA and ETA and
  # RETURNS on the first failure, before the FIXGE2/FIXGAE2 rules at
  # :444-481 and :815-834 can move a shape. With WEIBULL and one constraint
  # flag, the constraint block and the SETG3 trace both recorded the entry
  # refusal, and for TAU the block also recorded a GAMMA or ALPHA rewrite
  # PROC HAZARD never performs. Every entry code, every flag combination,
  # with and without WEIBULL: one SETG3 row, the right code, no rewrite row.
  entries <- c("(SETG3900)" = "TAU=0 FIXTAU GAMMA=1 ETA=1",
               "(SETG3910)" = "TAU=1 GAMMA=0 FIXGAMMA ETA=1",
               "(SETG3920)" = "TAU=1 GAMMA=1 ALPHA=-1 FIXALPHA ETA=1",
               "(SETG3930)" = "TAU=1 GAMMA=1 ETA=0 FIXETA")
  flags <- c("FIXGE2", "FIXGAE2", "FIXGE2 FIXGAE2", "")
  n_cases <- 0L
  for (code in names(entries)) {
    for (fl in flags) {
      for (w in c(" WEIBULL", "")) {
        p <- paste0("MUL=0.2 ", entries[[code]], " ", fl, w)
        job <- .u1_job(parms = p)
        why <- job$untranslated$reason
        codes <- regmatches(why, regexpr("\\(SETG3[0-9]+\\)", why))
        expect_identical(codes, code, info = p)
        # ... and the refusal still reaches the reader as a warning chunk.
        expect_false(is.null(.u1_refusal_chunk(job)), info = p)
        expect_false(any(grepl("moves the late shape", why, fixed = TRUE)),
                     info = p)
        n_cases <- n_cases + 1L
      }
    }
  }
  expect_identical(n_cases, 32L)                 # the grid ran in full

  # The reported job: its emitted phase keeps GAMMA as written.
  job <- .u1_job(parms = "MUL=0.2 TAU=0 FIXTAU GAMMA=1 ETA=1 FIXGE2 WEIBULL")
  expect_identical(NROW(job$untranslated), 1L)
  ph <- job$calls$fit[[3L]]$phases[[2L]]
  expect_identical(ph$gamma, 1)

  # KNOWN NEGATIVE: a job with no entry refusal still reports the rewrite
  # FIXGE2 / FIXGAE2 really performs, and records no refusal.
  for (fl in c("FIXGE2", "FIXGAE2")) {
    p <- paste0("MUL=0.2 TAU=1 FIXTAU GAMMA=1 ETA=1 ", fl, " WEIBULL")
    ok <- .u1_job(parms = p)
    expect_true(any(grepl("moves the late shape", ok$untranslated$reason,
                          fixed = TRUE)), info = p)
    expect_null(.u1_refusal_chunk(ok))
  }
})

test_that("the refusal message's claim about hzr_phase() matches what happens (#433 review)", {
  skip_on_cran()
  # The sentence used to assert that hzr_phase() accepts the shape, from a
  # hand-maintained idea of which codes were "shape" refusals. It was false
  # for FIVE of the seven classes, not the three the text claimed: SAS
  # refuses several of these precisely BECAUSE a shape is out of range, and
  # the same value is out of range for hzr_phase().
  #
  # So the message is now derived by CONSTRUCTING the phase, and this test
  # executes each class's emitted chunks and requires the message and the
  # outcome to agree. No list of codes appears in either, so neither can
  # drift from the other.
  set.seed(3)
  n <- 80
  D <- data.frame(TT = stats::rexp(n, 0.2),
                  DEAD = rep(c(1, 1, 0), length.out = n))
  classes <- c(
    SETG3900 = "MUL=0.1 TAU=0 GAMMA=2 ETA=1 ALPHA=1 FIXTAU",
    SETG3910 = "MUL=0.1 TAU=8 GAMMA=0 ETA=1 ALPHA=1 FIXGAMMA",
    SETG3920 = "MUL=0.1 TAU=8 GAMMA=2 ETA=1 ALPHA=-1 FIXALPHA",
    SETG3930 = "MUL=0.1 TAU=8 GAMMA=2 ETA=0 ALPHA=1 FIXETA",
    SETG3960 = "MUL=0.2 TAU=1 GAMMA=0 ETA=0.25 FIXGE2 WEIBULL",
    SETG3970 = "MUL=0.2 TAU=1 GAMMA=2 ETA=0 WEIBULL",
    SETG3980 = "MUL=0.2 TAU=1 GAMMA=4 ETA=0.25 ALPHA=0 WEIBULL"
  )
  agreed <- 0L
  says_yes <- 0L
  says_no <- 0L
  for (nm in names(classes)) {
    job <- .u1_job(parms = classes[[nm]])
    msg <- .u1_msg(job)
    claims_accepts <- grepl("accepts this shape", msg, fixed = TRUE)
    env <- new.env(parent = environment())
    env$D <- D
    # Since #435 a class hzr_phase() will not build renders too, with the
    # fit bound to NULL, so "completes" is whether a fit came out of it.
    completes <- tryCatch({
      for (k in names(job$calls)) suppressWarnings(eval(job$calls[[k]], env))
      inherits(env$fit, "hazard")
    }, error = function(e) FALSE)
    expect_identical(claims_accepts, completes, info = nm)
    agreed <- agreed + 1L
    if (claims_accepts) says_yes <- says_yes + 1L else says_no <- says_no + 1L
  }
  expect_identical(agreed, length(classes))
  # BOTH outcomes must occur, or an implementation that always said one thing
  # would satisfy every assertion above.
  expect_gt(says_yes, 0L)
  expect_gt(says_no, 0L)
})

test_that("a macro call whose arguments contain spaces stays one operand (#433 review)", {
  # Operands are split on whitespace, so `%FLAGS(A, B)` became `%FLAGS(A,`
  # and `B)`. Only the first looked like a macro; the remainder was judged on
  # its own, giving a job SAS runs a false $untranslated row and a false
  # warning. SAS expands the whole call before PROC HAZARD reads any operand,
  # so it must travel as one token and stay indeterminate.
  one_row <- function(parms) {
    job <- .u1_job(parms = parms)
    job$untranslated
  }
  # The reported two-argument case, and its no-space control.
  u <- one_row("MUE=0.2 THALF=1 NU=1 %FLAGS(A, B)")
  expect_identical(NROW(u), 1L)
  expect_identical(u$construct, "%FLAGS(A, B)")
  u <- one_row("MUE=0.2 THALF=1 NU=1 %FLAGS(A,B)")
  expect_identical(NROW(u), 1L)
  expect_identical(u$construct, "%FLAGS(A,B)")
  # Three arguments, so the joiner is not special-cased to one space.
  u <- one_row("MUE=0.2 THALF=1 NU=1 %F(A, B, C)")
  expect_identical(NROW(u), 1L)
  expect_identical(u$construct, "%F(A, B, C)")

  # OVER-REACH CONTROL, the direction a joiner fails in: an operand AFTER the
  # macro must still be read. Without this the test could not tell a correct
  # join from one that swallowed the rest of the statement.
  job <- .u1_job(parms = "MUE=0.2 THALF=1 %F(A, B) NU=1")
  expect_identical(NROW(job$untranslated), 1L)
  expect_true(any(grepl("nu = 1", deparse(job$calls$fit), fixed = TRUE)))

  # A non-macro token carrying parentheses is NOT joined: it is not a macro,
  # and reading unreadable phase text as a variable is tracked by #440.
  u <- one_row("MUE=0.2 THALF=1 NU=1 LOG(A, B)")
  expect_gt(NROW(u), 1L)
})

test_that("a rejected PROC option gets exactly one applicable row (#433 review)", {
  # check_number() recorded the rejection, then the option's own switch arm
  # continued and added a second row. `CONDITION=5.` said both that PROC
  # HAZARD's lexer rejects the number AND what its optimizer does with the
  # value, although a rejected job never runs. `MAXITER =` also left an
  # operand whose key was the empty string, reported as an unknown option
  # with a blank name.
  rows <- function(proc) {
    .u1_job(proc = proc, parms = "MUE=0.2 THALF=1 NU=1")$untranslated
  }
  for (proc in c(" MAXITER=", " MAXITER =", " CONDITION=5.", " MAXITER=1E5",
                 " CONDITION=")) {
    u <- rows(proc)
    expect_identical(NROW(u), 1L, info = proc)
    # No construct may be blank: that is the dangling half of a spaced
    # assignment, not an option anybody wrote.
    expect_true(all(nzchar(u$construct)), info = proc)
    # And no row may describe what the optimizer does with a value in a job
    # PROC HAZARD does not run.
    expect_false(any(grepl("stops PROC HAZARD's optimizer", u$reason,
                           fixed = TRUE)), info = proc)
  }

  # CONTROLS, so the test cannot pass by suppressing rows generally.
  # An ACCEPTED CONDITION still records its one explanatory row, because
  # hazard() reads no `condition` (#384).
  u <- rows(" CONDITION=14")
  expect_identical(NROW(u), 1L)
  expect_match(u$reason, "stops PROC HAZARD's optimizer", fixed = TRUE)
  # An accepted MAXITER records nothing and reaches the emitted call.
  job <- .u1_job(proc = " MAXITER=250", parms = "MUE=0.2 THALF=1 NU=1")
  expect_identical(NROW(job$untranslated), 0L)
  expect_true(any(grepl("maxit = 250", deparse(job$calls$fit), fixed = TRUE)))
})

test_that("an entry refusal suppresses the 'cannot tell' verdict (#433 review)", {
  # SETG3's entry checks (setg3.c:269-284) each `return` immediately, so the
  # untraced non-WEIBULL dispatch (setg3.c:359-374) is NEVER reached once one
  # of them fires. A job carrying both therefore has exactly one true verdict:
  # PROC HAZARD refuses it at entry. Emitting "cannot tell whether PROC HAZARD
  # refuses this job" alongside "refused before any fit is computed" told the
  # reader both that SAS produces nothing and that we cannot say.
  job <- .u1_job(parms = "MUL=0.2 TAU=0 FIXTAU GAMMA=2 ETA=1 FIXGE2")
  m <- .u1_msg(job)
  # The entry refusal must SURVIVE -- suppressing the contradiction must not
  # suppress the verdict with it.
  expect_match(m, "(SETG3900)", fixed = TRUE)
  expect_match(m, "refused before any fit is computed", fixed = TRUE)
  expect_no_match(m, "cannot tell whether PROC HAZARD refuses", fixed = TRUE)

  # KNOWN NEGATIVE: with no entry refusal, the untraced path must still say
  # it cannot tell. Otherwise the fix has deleted the honest verdict too.
  plain <- .u1_job(parms = "MUL=0.1 TAU=8 ALPHA=2 GAMMA=5 ETA=1 FIXGAE2")
  pm <- .u1_msg(plain)
  expect_match(pm, "cannot tell whether PROC HAZARD refuses", fixed = TRUE)
  expect_no_match(pm, "refused before any fit is computed", fixed = TRUE)
})

test_that("two refusal reasons are separated in the emitted warning (#433 review)", {
  # warning(a, b) pastes its arguments with NO separator, so a job carrying
  # two refusal classes rendered as "...fit the model by hand.This translation
  # cannot emit...". The test helper hid it: it collapses the captured
  # messages itself, and a single warning() call yields ONE message however
  # many pieces were pasted into it.
  job <- .u1_job(parms = "MUE=0.2 THALF=1 NU=1E-3 M=1 FIXMNU1")
  m <- .u1_msg(job)
  expect_no_match(m, "[a-z]\\.[A-Z]")
})

# Every spelling of KEY=VALUE pairs, each `=` with or without a space on
# each side. Shared by the #433 and #431 spacing tests.
.u1_spacings <- function(pairs) {
  grid <- expand.grid(rep(list(c("", " ")), 2L * length(pairs)),
                      stringsAsFactors = FALSE)
  out <- character(nrow(grid))
  for (r in seq_len(nrow(grid))) {
    s <- ""
    for (k in seq_along(pairs)) {
      l <- grid[[2L * k - 1L]][r]
      rgt <- grid[[2L * k]][r]
      s <- paste0(s, if (nzchar(s)) " " else "",
                  pairs[[k]][[1L]], l, "=", rgt, pairs[[k]][[2L]])
    }
    out[[r]] <- s
  }
  unique(out)
}

test_that("operand joining is INVARIANT under spacing (#433 review 2)", {
  # PROC HAZARD's lexer is whitespace-insensitive (hazard_l.l:32, :55), so
  # every spacing of one statement is the same token stream to SAS. Two
  # earlier rounds of this review fixed one spelling each and each time
  # another slipped through, because the set of spellings cannot be
  # enumerated by a fix. Assert the PROPERTY instead: generate every spacing
  # of each statement and require one answer.
  spacings <- .u1_spacings
  statements <- list(
    list(c("DATA", "MAXITER"), c("", "50")),       # the defect: key as value
    list(c("MUE", "0.2"), c("THALF", "0.3")),      # two genuine operands
    list(c("MAXITER", "250")),                     # one genuine operand
    # A MACRO operand. SAS expands `&N` before the lexer runs, so every
    # spelling is one job that RUNS -- but a macro is opaque to the
    # tokeniser, and when the `=` is glued to it (`MAXITER =&N`) the whole
    # `=&N` tested as a macro and was never split. That was the last branch
    # keying on spacing, and it produced a FALSE refusal (#433 review 3).
    list(c("MAXITER", "&N")),
    list(c("DATA", "&LIB")),
    list(c("MUE", "%N(1)"))
  )
  for (st in statements) {
    variants <- spacings(st)
    expect_gt(length(variants), 1L)                # the generator must vary
    joined <- lapply(variants, function(v) {
      .hzr_sas_join_spaced(strsplit(trimws(v), "[ \t]+")[[1L]])
    })
    # ONE answer for all spellings of this statement.
    expect_length(unique(joined), 1L)
  }

  # And the consequence that matters: no spelling may emit a `data` argument
  # that is itself an option. This is the assertion the two spelling-specific
  # tests were each half of.
  for (v in spacings(list(c("DATA", "MAXITER"), c("", "50")))) {
    f <- withr::local_tempfile(fileext = ".sas")
    writeLines(paste0("%HAZARD( PROC HAZARD ", v, "; EVENT DEAD; TIME TT;",
                      " PARMS MUE=0.2 THALF=1 NU=1; );"), f)
    out <- tryCatch(suppressWarnings(hzr_translate_sas(f)), error = function(e) e)
    if (inherits(out, "error")) next          # loud is acceptable
    d <- out$calls$fit[[3L]]$data
    expect_false(is.name(d) && grepl("=", as.character(d), fixed = TRUE),
                 info = v)
    silent <- identical(out$calls$fit[[3L]][[1L]], as.name("hazard")) &&
      NROW(out$untranslated) == 0L &&
      !length(grep("^refusal", names(out$calls)))
    expect_false(silent, info = v)
  }
})

# Every spelling of one TOKEN STREAM: each gap next to an `=` is either empty
# or one space, and every other gap is one space (two names must stay apart).
# Unlike .u1_spacings(), this can spell a stray `=` glued on both sides
# (`MUE=0.2=THALF=0.15`), which is the same token stream to SAS as the spaced
# one (hazard_l.l:32, :55).
.u1_token_spacings <- function(toks) {
  gaps <- which(toks[-length(toks)] == "=" | toks[-1L] == "=")
  grid <- expand.grid(rep(list(c("", " ")), length(gaps)),
                      stringsAsFactors = FALSE)
  out <- character(nrow(grid))
  for (r in seq_len(nrow(grid))) {
    sep <- rep(" ", length(toks) - 1L)
    sep[gaps] <- unlist(grid[r, ], use.names = FALSE)
    out[[r]] <- paste0(toks, c(sep, ""), collapse = "")
  }
  unique(out)
}

test_that("a stray `=` in PARMS does not swallow the next operand (#458)", {
  # PARMS has no error production of its own (hazard_y.y:130-160), so a stray
  # `=` falls to `otherstmt : error` (hazard_y.y:102) and PROC HAZARD rejects
  # the job with a syntax error. Measured on the C binary (4.4.4, synthetic
  # data): `MUE=0.2 = THALF=0.15 ...` and `MUE=0.2==THALF=0.15 ...` both exit
  # "SYNTAX at initprz" while the unspaced control runs.
  #
  # The translator emits the fit anyway, with the refusal (U1). It used to
  # read the stray `=` as a piece of a spaced operand and take THALF=0.15
  # with it as debris, so the emitted fit silently used t_half = 1.
  stray1 <- c("MUE", "=", "0.2", "=", "THALF", "=", "0.15", "NU", "=", "1")
  # `==` is TWO `=` tokens (hazard_l.l:55): a different statement, and it
  # must record two strays, not one.
  stray2 <- c("MUE", "=", "0.2", "=", "=", "THALF", "=", "0.15", "NU", "=",
              "1")
  control <- c("MUE", "=", "0.2", "THALF", "=", "0.15", "NU", "=", "1")
  want_theta <- quote(c(log(0.2), log(0.15), 1, 1))
  cases <- list(list(toks = stray1, n_stray = 1L),
                list(toks = stray2, n_stray = 2L),
                list(toks = control, n_stray = 0L))
  for (cs in cases) {
    variants <- .u1_token_spacings(cs$toks)
    expect_gt(length(variants), 16L)               # the generator must vary
    answers <- lapply(variants, function(v) {
      job <- .u1_job(parms = v)
      stray_rows <- sum(job$untranslated$construct == "=")
      list(theta = job$calls$fit[[3L]]$theta,
           stray_rows = stray_rows,
           refused = !is.null(.u1_refusal_chunk(job)),
           rows = NROW(job$untranslated))
    })
    # ONE answer across every spelling of this token stream.
    expect_length(unique(answers), 1L)
    a <- answers[[1L]]
    # THALF is read, whatever the strays.
    expect_identical(a$theta, want_theta, info = variants[[1L]])
    expect_identical(a$stray_rows, cs$n_stray, info = variants[[1L]])
    # KNOWN NEGATIVE: the control records nothing and refuses nothing; a
    # stray refuses and its row is the ONLY row.
    expect_identical(a$refused, cs$n_stray > 0L, info = variants[[1L]])
    expect_identical(a$rows, cs$n_stray, info = variants[[1L]])
  }
  # The reason a reader sees names the syntax error, not a spaced operand.
  job <- .u1_job(parms = "MUE=0.2 = THALF=0.15 NU=1")
  expect_match(.u1_msg(job), "stray `=`", fixed = TRUE)
})

test_that("an unwrapped PROC HAZARD's DATA= is not a block boundary, in any spacing (#458)", {
  # A PROC HAZARD with no enclosing `%HAZARD(` is bounded at the next DATA
  # step, PROC or RUN. The scanner matched the text `DATA ` anywhere, so the
  # DATA= OPTION written `data = avcs` cut the job off after `PROC HAZARD`
  # and it failed for want of an EVENT it has. SAS's lexer skips whitespace
  # (hazard_l.l:32), so every spelling below is one statement.
  toks <- c("proc", "hazard", "data", "=", "avcs;", "time", "fu_time;",
            "event", "status;", "parms", "mue", "=", "0.1", "nu", "=", "1",
            "m", "=", "1;")
  translate <- function(src) {
    f <- withr::local_tempfile(fileext = ".sas")
    writeLines(src, f)
    tryCatch(suppressWarnings(hzr_translate_sas(f)),
             error = function(e) conditionMessage(e))
  }
  variants <- .u1_token_spacings(toks)
  expect_gt(length(variants), 16L)                 # the generator must vary
  answers <- lapply(variants, function(v) {
    out <- translate(c(v, "run;"))
    if (is.character(out)) out else list(fit = out$calls$fit,
                                         rows = NROW(out$untranslated))
  })
  # ONE answer across every spelling, and it is a translation, not an error.
  expect_length(unique(answers), 1L)
  a <- answers[[1L]]
  expect_false(is.character(a), info = if (is.character(a)) a)
  expect_identical(a$fit[[3L]]$data, as.name("AVCS"))
  expect_identical(a$fit[[3L]]$time, as.name("FU_TIME"))
  expect_identical(a$rows, 0L)

  # KNOWN NEGATIVE: a real DATA step and RUN still end the block, in the
  # spaced spelling, so what follows is not read as PROC HAZARD statements.
  spaced <- "proc hazard data = avcs; time fu_time; event status;"
  for (tail in c("data x; set y; run;", "run; data x; set y;")) {
    txt <- .hzr_sas_normalise(paste(spaced, "parms mue=0.1 nu=1 m=1;", tail))
    b <- .hzr_sas_blocks(txt)
    expect_length(b, 1L)
    expect_match(b[[1L]]$text, "PARMS MUE=0.1", fixed = TRUE, info = tail)
    expect_no_match(b[[1L]]$text, "SET Y", fixed = TRUE, info = tail)
    expect_no_match(b[[1L]]$text, "RUN", fixed = TRUE, info = tail)
  }
})

test_that("a name-valued PROC option with no value is refused (#433 review 2)", {
  # `DATA '=' dsfield` and `OUTHAZ '=' dsfield`, dsfield : NAME | LIBMEM
  # (hazard_y.y:61-62, :80-81). Neither has a form without a name, so an
  # empty value is a syntax error and the job does not run. Only MAXITER and
  # CONDITION had a presence check; OUTHAZ= was dropped silently and the job
  # fitted, and DATA= surfaced as an internal R error naming neither.
  #
  # The option must be LAST to be genuinely valueless. `OUTHAZ= MAXITER=50`
  # is NOT this case: <HZRP>OUTHAZ switches the lexer to DSNM, where MAXITER
  # lexes as a NAME (hazard_l.l:60,80), so SAS reads OUTHAZ=MAXITER and then
  # a stray `=`. An earlier draft of this test asserted that spelling and was
  # wrong about SAS, not about the code.
  for (opt in c("DATA", "OUTHAZ")) {
    f <- withr::local_tempfile(fileext = ".sas")
    writeLines(paste0("%HAZARD( PROC HAZARD DATA=D MAXITER=50 ", opt, "=;",
                      " EVENT DEAD; TIME TT; PARMS MUE=0.2 THALF=1 NU=1; );"), f)
    job <- suppressWarnings(hzr_translate_sas(f))
    expect_false(is.null(.u1_refusal_chunk(job)), info = opt)
    expect_true(any(grepl(opt, job$untranslated$construct, fixed = TRUE)),
                info = opt)
    # An earlier option on the same line is still read: a refusal must not
    # eat the whole statement.
    expect_identical(job$calls$fit[[3L]]$control$maxit, 50, info = opt)
  }
  # KNOWN NEGATIVE: real values refuse nothing.
  f2 <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste0("%HAZARD( PROC HAZARD DATA=D OUTHAZ=H MAXITER=50;",
                    " EVENT DEAD; TIME TT; PARMS MUE=0.2 THALF=1 NU=1; );"), f2)
  clean <- suppressWarnings(hzr_translate_sas(f2))
  expect_null(.u1_refusal_chunk(clean))
})

test_that("a libref with no member is refused, not left empty (#433 review 3)", {
  # `WORK.` is neither NAME nor LIBMEM (hazard_l.l:39-40), so SAS rejects it.
  # The presence check ran BEFORE the WORK. strip, so "WORK." passed it and
  # the strip then left an empty name, surfacing as an internal
  # "attempt to use zero-length variable name" that named neither the option
  # nor the reason.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste0("%HAZARD( PROC HAZARD DATA=WORK. MAXITER=50; EVENT DEAD;",
                    " TIME TT; PARMS MUE=0.2 THALF=1 NU=1; );"), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  # With no dataset there is nothing to fit from, so no fit is emitted rather
  # than one from whatever TT and DEAD the session holds (#497); since #435
  # the fit is NULL under the warning, not a stop().
  expect_true(.u1_null_fit(job))
  expect_match(.u1_msg(job), "hazard_l.l:79-80, :176", fixed = TRUE)
  expect_true(any(grepl("DATA", job$untranslated$construct, fixed = TRUE)))
  # KNOWN NEGATIVE: a real WORK-qualified name still translates, stripped.
  f2 <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste0("%HAZARD( PROC HAZARD DATA=WORK.D MAXITER=50; EVENT DEAD;",
                    " TIME TT; PARMS MUE=0.2 THALF=1 NU=1; );"), f2)
  ok <- suppressWarnings(hzr_translate_sas(f2))
  expect_null(.u1_refusal_chunk(ok))
  expect_identical(ok$calls$fit[[3L]]$data, as.name("D"))
})

test_that("PROC HAZPRED refuses a stray `=` and an empty name (#433 review 3)", {
  # The HAZPRED caller shares the joiner but had neither the stray-`=` block
  # nor the presence check, so `DATA=G = INHAZ=H` recorded a BLANK-keyword
  # "unknown option" row and emitted the prediction calls anyway, for a job
  # SAS rejects.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste0("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT;",
                    " PARMS MUE=0.2 THALF=1 NU=1; );\n",
                    "%HAZPRED( PROC HAZPRED DATA=PGRID = INHAZ=H OUT=P;",
                    " TIME TT; );"), f)
  # A %HAZPRED block is folded into the SAME hzr_sas_job as the %HAZARD one
  # it predicts from, so this is one job, not two.
  hp <- suppressWarnings(hzr_translate_sas(f))
  expect_s3_class(hp, "hzr_sas_job")
  expect_false(any(!nzchar(hp$untranslated$construct)))
  expect_true(any(grepl("stray", hp$untranslated$reason, fixed = TRUE)))
})

# --- #411: a SAS covariate name that begins with an underscore ---

test_that("an underscore-named covariate fits end to end (#411)", {
  skip_on_cran()
  set.seed(7)
  n <- 120
  # check.names = FALSE: the column really is named `_X1`, as the SAS dataset
  # named it. data.frame()'s default would rename it (asserted below).
  D <- data.frame(T = stats::rexp(n, 0.2), E = rep(c(1, 1, 0), length.out = n),
                  AGE = stats::rnorm(n), check.names = FALSE)
  D[["_X1"]] <- stats::rnorm(n)
  expect_true("_X1" %in% names(D))

  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(c("%HAZARD( PROC HAZARD DATA=D; TIME T; EVENT E;",
               " PARMS MUE=0.2 THALF=1 NU=1 M=1 MUC=0.01;",
               " EARLY AGE=0.1, _X1=0.1; );"), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  expect_true(any(grepl("`_X1`", deparse(job$calls$fit), fixed = TRUE)))

  # Execute the emitted chunks, not their text.
  env <- new.env(parent = environment())
  env$D <- D
  for (nm in names(job$calls)) suppressWarnings(eval(job$calls[[nm]], env))
  expect_s3_class(env$fit, "hazard")
  # The covariate is actually IN the model, not merely in the formula text.
  # model.matrix() backquotes a non-syntactic name, so the coefficient is
  # named with the backquotes: assert the name the fit really carries.
  expect_true("phase_1.`_X1`" %in% names(stats::coef(env$fit)))
})

test_that("a renamed underscore column fails loudly, it does not fit a smaller model (#411)", {
  skip_on_cran()
  set.seed(7)
  n <- 120
  # data.frame()'s default check.names = TRUE turns `_X1` into `X_X1`. The
  # danger is a fit that quietly drops the covariate; it must refuse instead.
  D <- data.frame(T = stats::rexp(n, 0.2), E = rep(c(1, 1, 0), length.out = n),
                  AGE = stats::rnorm(n), "_X1" = stats::rnorm(n))
  expect_false("_X1" %in% names(D))
  expect_true("X_X1" %in% names(D))

  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(c("%HAZARD( PROC HAZARD DATA=D; TIME T; EVENT E;",
               " PARMS MUE=0.2 THALF=1 NU=1 M=1 MUC=0.01;",
               " EARLY AGE=0.1, _X1=0.1; );"), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  env <- new.env(parent = environment())
  env$D <- D
  err <- tryCatch({
    for (nm in names(job$calls)) suppressWarnings(eval(job$calls[[nm]], env))
    "no error"
  }, error = conditionMessage)
  expect_match(err, "_X1", fixed = TRUE)
  expect_match(err, "not columns of D", fixed = TRUE)
})

# --- #609 follow-up: the status chunk on a dataset that already carries it ---

# Before R 4.4.0, transform.data.frame() ran data.frame(`_data`) with
# check.names = TRUE whenever a tag it was given already named a column, so
# `_X1` became `X_X1` and the fit stopped with "object '_X1' not found". The
# tag exists whenever the status chunk runs a second time on the same data:
# two PROC HAZARD steps on one DATA=, or the same document run twice. #609's
# check.names = FALSE reached only the branch for new tags. These tests run
# on every R version, but only R < 4.4 can show the defect itself; the
# reconstruction below is the pre-4.4 body (R NEWS 4.4.0, PR#17890), bound
# where the emitted code looks `transform` up.
.transform_pre44 <- function(`_data`, ...) {
  e <- eval(substitute(list(...)), `_data`, parent.frame())
  tags <- names(e)
  inx <- match(tags, names(`_data`))
  matched <- !is.na(inx)
  if (any(matched)) {
    `_data`[inx[matched]] <- e[matched]
    `_data` <- data.frame(`_data`)
  }
  if (!all(matched)) do.call("data.frame", c(list(`_data`), e[!matched])) else `_data`
}

.status_twice <- function(lines, D, parent = .render_parent()) {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(lines, f)
  job <- suppressWarnings(hzr_translate_sas(f))
  env <- new.env(parent = parent)
  env$D <- D
  for (pass in 1:2) {
    for (nm in grep("^status", names(job$calls), value = TRUE)) {
      suppressWarnings(eval(job$calls[[nm]], env))
    }
  }
  list(job = job, D = env$D)
}

.underscore_data <- function(n = 30) {
  D <- data.frame(T = seq_len(n), E = rep(c(1, 0, 0), length.out = n),
                  C3 = rep(c(0, 0, 1), length.out = n),
                  TL = seq_len(n) / 2, AGE = sin(seq_len(n)))
  D[["_X1"]] <- cos(seq_len(n))
  D
}

test_that("a status chunk run twice keeps a non-syntactic column (#609)", {
  lines <- c("%HAZARD( PROC HAZARD DATA=D; TIME T; EVENT E;",
             " PARMS MUE=0.2 THALF=1 NU=1 M=1 MUC=0.01;",
             " EARLY AGE=0.1, _X1=0.1; );")
  D <- .underscore_data()
  # The second pass is the case: .hzr_status already exists.
  out <- .status_twice(lines, D)
  expect_true("_X1" %in% names(out$D))
  expect_false("X_X1" %in% names(out$D))
  expect_identical(out$D[["_X1"]], D[["_X1"]])
  expect_identical(out$D$.hzr_status, as.numeric(D$E > 0))

  # Under the pre-4.4 transform() the emitted chunk must still keep the name.
  pre44 <- new.env(parent = .render_parent())
  pre44$transform <- .transform_pre44
  out <- .status_twice(lines, D, pre44)
  expect_true("_X1" %in% names(out$D))
  expect_false("X_X1" %in% names(out$D))

  # The ICENSOR chunk writes three reserved columns; each is a tag that
  # already exists on the second pass.
  icens <- c("%HAZARD( PROC HAZARD DATA=D; TIME T; EVENT E; ICENSOR C3 = TL;",
             " PARMS MUE=0.2 THALF=1 NU=1 M=1 MUC=0.01;",
             " EARLY AGE=0.1, _X1=0.1; );")
  out <- .status_twice(icens, D, pre44)
  expect_true(all(c("_X1", ".hzr_status", ".hzr_keep", ".hzr_icensor_event") %in%
                    names(out$D)))
  expect_false("X_X1" %in% names(out$D))
  expect_identical(out$D[["_X1"]], D[["_X1"]])
  expect_identical(out$D$.hzr_status, ifelse(D$E > 0, 1, ifelse(D$C3 > 0, 2, 0)))
})

test_that("two PROC HAZARD steps on one DATA= with `_X1` both fit (#609)", {
  skip_on_cran()
  set.seed(7)
  n <- 120
  D <- data.frame(T = stats::rexp(n, 0.2), E = rep(c(1, 1, 0), length.out = n),
                  AGE = stats::rnorm(n))
  D[["_X1"]] <- stats::rnorm(n)
  step <- c("%HAZARD( PROC HAZARD DATA=D; TIME T; EVENT E;",
            " PARMS MUE=0.2 THALF=1 NU=1 M=1 MUC=0.01;",
            " EARLY AGE=0.1, _X1=0.1; );")
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(c(step, step), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  res <- suppressWarnings(render_sim(job, list(D = D)))
  expect_true(res$ok, info = paste(res$results, collapse = "; "))
  fits <- grep("^fit", names(job$calls), value = TRUE)
  expect_length(fits, 2L)
  for (nm in fits) {
    expect_true("phase_1.`_X1`" %in% names(stats::coef(res$env[[nm]])), info = nm)
  }
})

test_that(".hzr_sas_covar_formula() refuses an empty name vector (#411)", {
  # Reduce() over an empty list is NULL and `~NULL` is a hollow formula: a
  # phase fitted with no covariates, and nothing would error.
  expect_error(.hzr_sas_covar_formula(character(0)), "at least one name")
  expect_identical(.hzr_sas_covar_formula("AGE"), quote(~AGE))
})

test_that("a SELECTION name PROC HAZARD accepts is screened, not refused (#459)", {
  # `_X1` and the reserved words are in PROC HAZARD's grammar
  # (hazard_l.l:39) and only R objects to them. #411 refused such a job;
  # #459 measured both of its causes as not live, so it now screens (the
  # screens themselves are executed in the #459 tests below).
  #
  # Text PROC HAZARD REJECTS at parse (`AGE*SEX`, `LOG(AGE)`) is not refused
  # either: it warns, with a row, and is left out of the screen (#440).
  job <- function(early) {
    f <- withr::local_tempfile(fileext = ".sas", .local_envir = parent.frame())
    writeLines(c("%HAZARD( PROC HAZARD DATA=D; TIME T; EVENT E;",
                 " PARMS MUE=0.2 THALF=1 NU=1 M=1;",
                 paste0(" EARLY ", early, ";"),
                 " SELECTION FORWARD SLE=0.3; );"), f)
    suppressWarnings(hzr_translate_sas(f))
  }
  # In the grammar: screened, with no SELECTION row and the pin emitted.
  for (nm in c("_X1", "NA", "TRUE", "FALSE", "NULL")) {
    j <- job(paste0("AGE, ", nm, " /I"))
    expect_identical(j$calls$fit[[3L]][[1L]], as.name("hzr_stepwise"), info = nm)
    expect_identical(j$calls$fit[[3L]]$force_in, call("c", nm), info = nm)
    expect_false("SELECTION" %in% j$untranslated$construct, info = nm)
  }

  # NOT in the grammar: NOT refused. The emitted call is still a screen --
  # no stop is added here.
  for (nm in c("AGE*SEX", "LOG(AGE)")) {
    j <- job(paste0("AGE /I, ", nm))
    expect_identical(j$calls$fit[[3L]][[1L]], as.name("hzr_stepwise"), info = nm)
    expect_false("SELECTION" %in% j$untranslated$construct, info = nm)
  }

  # Control: an ordinary pair still screens.
  expect_identical(job("AGE /I, SEX")$calls$fit[[3L]][[1L]], as.name("hzr_stepwise"))
})


# --- #459: a SELECTION job carrying a name PROC HAZARD accepts is screened ---
# #411 refused such a job, citing two causes. Measured through the translator
# with the refusal lifted (#459): a `/I` pin on `_X1` was DROPPED at the #411
# branch tip 9d30dc3e and HELD at its merge 5c121f03, at a0405a9b and at
# f8808a5e, so #437 (merged first) had fixed it; the score criterion could not
# score `_X1` at a0405a9b and entered it at f8808a5e, so #449 (PR #455) fixed
# the second. The job now runs, and these execute what it emits.
.p459_data <- function() {
  set.seed(459)
  n <- 300
  age <- stats::rnorm(n)
  tt <- stats::rexp(n, 0.2 * exp(1.5 * age))
  cens <- stats::rexp(n, 0.05)
  data.frame(T = pmin(tt, cens), E = as.numeric(tt <= cens), AGE = age)
}
.p459_run <- function(early, selection, col, values) {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(c("%HAZARD( PROC HAZARD DATA=D; TIME T; EVENT E;",
               " PARMS MUE=0.2 THALF=1 NU=1 M=1;",
               paste0(" EARLY ", early, ";"),
               paste0(" SELECTION ", selection, "; );")), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  D <- .p459_data()
  D[[col]] <- values
  # The unusual input really is there: data.frame() would have renamed it.
  stopifnot(col %in% names(D))
  env <- new.env(parent = environment())
  env$D <- D
  utils::capture.output(for (nm in names(job$calls)) {
    suppressWarnings(eval(job$calls[[nm]], env))
  })
  list(job = job, fit = env$fit)
}

test_that("a /I pin on a non-syntactic name holds through the translator (#459)", {
  skip_on_cran()
  set.seed(4591)
  noise <- stats::rnorm(300)
  for (nm in c("_X1", "TRUE")) {
    lab <- paste0("`", nm, "`")
    # Known positive: with no pin, the screen drops the noise column. slstay
    # is tiny because a term STAYS when p <= slstay; AGE (p far below 1e-9)
    # is kept either way.
    free <- .p459_run(paste0("AGE, ", nm), "BACKWARD SLSTAY=0.000000001",
                      nm, noise)
    expect_identical(free$job$calls$fit[[3L]][[1L]], as.name("hzr_stepwise"),
                     info = nm)
    expect_s3_class(free$fit, "hzr_stepwise")
    # PROC HAZARD's MOVE default of 1 is written out (#584), so the one
    # drop freezes the column out.
    expect_identical(free$fit$steps$action, c("drop", "frozen"), info = nm)
    expect_identical(free$fit$steps$variable, c(lab, lab), info = nm)
    expect_false(paste0("phase_1.", lab) %in% names(stats::coef(free$fit)),
                 info = nm)

    # The question: the same job with `/I` keeps it, and the pin resolved.
    held <- .p459_run(paste0("AGE, ", nm, " /I"),
                      "BACKWARD SLSTAY=0.000000001", nm, noise)
    expect_identical(held$job$calls$fit[[3L]]$force_in, call("c", nm),
                     info = nm)
    expect_identical(nrow(held$fit$steps), 0L, info = nm)
    expect_true(paste0("phase_1.", lab) %in% names(stats::coef(held$fit)),
                info = nm)
    expect_identical(held$fit$scope$force_in_resolved, lab, info = nm)
    expect_identical(length(held$fit$scope$unresolved$force_in), 0L, info = nm)
    expect_false(held$fit$criteria$stopped_uncomputable, info = nm)
  }
})

test_that("the score criterion enters a non-syntactic name through the translator (#459)", {
  skip_on_cran()
  set.seed(4592)
  D <- .p459_data()
  # A column carrying signal beyond AGE, so a working score path must enter
  # it. Before #449 (PR #455) the translated screen could not score it and
  # stopped.
  signal <- -(log(D$T) + 1.5 * D$AGE) + stats::rnorm(nrow(D), sd = 0.5)
  run <- .p459_run("AGE /I, _X1", "FORWARD SLENTRY=0.3", "_X1", signal)
  expect_identical(run$job$calls$fit[[3L]][[1L]], as.name("hzr_stepwise"))
  expect_identical(run$fit$steps$action, "enter")
  expect_identical(run$fit$steps$variable, "`_X1`")
  expect_identical(run$fit$criteria$n_uncomputable_scores, 0L)
  expect_false(run$fit$criteria$stopped_uncomputable)
  expect_true("phase_1.`_X1`" %in% names(stats::coef(run$fit)))
})

# --- #440: a phase variable PROC HAZARD cannot lex as a NAME ---------------
# hazard_l.l:39 is `name ([_A-Z][_A-Z0-9]*)` and hazard_y.y:213 is
# `phasevar : NAME`, so `AGE*SEX`, `LOG(AGE)`, `B SEX` and `1AGE` are not
# phase variables: PROC HAZARD rejects the job at parse. On main the parser
# passed each through as a column name, with no row and no warning. Under U1
# such a job now warns, records one row, and emits a fit WITHOUT the operand,
# so the emitted formula and theta agree.
.p440_classes <- c(interaction = "AGE*SEX", call = "LOG(AGE)",
                   spaced = "B SEX", digit = "1AGE")
.p440_job <- function(early, selection = FALSE, env = parent.frame()) {
  f <- withr::local_tempfile(fileext = ".sas", .local_envir = env)
  writeLines(paste0("%HAZARD( PROC HAZARD DATA=D; TIME T; EVENT E;",
                    " PARMS MUE=0.2 THALF=1 NU=1 M=1 MUC=0.01;",
                    " EARLY ", early, ";",
                    if (selection) " SELECTION SLE=0.3 SLS=0.2;",
                    " );"), f)
  w <- character(0)
  withCallingHandlers(job <- hzr_translate_sas(f), warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  })
  job$translate_warnings <- w
  job
}
# The warning the DOCUMENT raises, by evaluating the emitted refusal chunk.
.p440_chunk_warning <- function(job) {
  nm <- grep("^refusal", names(job$calls), value = TRUE)
  if (!length(nm)) return(character(0))
  msgs <- character(0)
  withCallingHandlers(eval(job$calls[[nm[[1L]]]], new.env()),
                      warning = function(x) {
                        msgs <<- c(msgs, conditionMessage(x))
                        invokeRestart("muffleWarning")
                      })
  msgs
}
.p440_rows <- function(job) {
  u <- job$untranslated
  u[grepl("^(not a PROC HAZARD variable name|follows a `[(]`)", u$reason), ,
    drop = FALSE]
}
# Covariate TERMS in the emitted early-phase formula against covariate STARTS
# in the emitted theta (the early block is log_mu, log_t_half, nu, m; the
# constant phase adds log_mu). A formula that expands to more terms than it
# has starts is the defect #440 describes.
.p440_terms_vs_starts <- function(fit_call) {
  ph <- fit_call$phases[[2L]]
  n_terms <- if (is.null(ph$formula)) 0L else
    length(attr(stats::terms(eval(ph$formula)), "term.labels"))
  n_starts <- length(fit_call$theta) - 1L - 4L - 1L
  c(terms = n_terms, starts = n_starts)
}

test_that("a phase variable that is not a PROC HAZARD NAME warns, rows and drops (#440)", {
  base <- .p440_job("AGE=0.1")
  base_sel <- .p440_job("AGE=0.1", selection = TRUE)
  for (cls in names(.p440_classes)) {
    x <- .p440_classes[[cls]]
    for (sel in c(FALSE, TRUE)) {
      info <- paste(cls, if (sel) "with SELECTION" else "plain")
      b <- if (sel) base_sel else base
      job <- .p440_job(paste0("AGE=0.1, ", x, "=0.2"), selection = sel)
      rows <- .p440_rows(job)
      # Exactly one row, naming the construct and the grammar.
      expect_identical(NROW(rows), 1L, info = info)
      expect_identical(rows$construct, x, info = info)
      expect_match(rows$reason, "hazard_l.l:39", fixed = TRUE, info = info)
      expect_match(rows$reason, "hazard_y.y:213", fixed = TRUE, info = info)
      # And nothing else changed: every other row is the baseline's.
      expect_identical(NROW(job$untranslated), NROW(b$untranslated) + 1L,
                       info = info)
      # The translation warns, naming the construct.
      expect_true(any(grepl(x, job$translate_warnings, fixed = TRUE)),
                  info = info)
      # The document warns, naming the construct and the grammar reason,
      # and the warning carries the ROW's own construct and reason, so the
      # two cannot disagree about what was refused.
      w <- .p440_chunk_warning(job)
      expect_length(w, 1L)
      expect_match(w, "PROC HAZARD does not run this job", fixed = TRUE,
                   info = info)
      expect_match(w, paste0(rows$construct, ": ", rows$reason),
                   fixed = TRUE, info = info)
      # The fit is emitted, not a stop, and it is the baseline's model: the
      # operand is gone from the formula AND from theta.
      if (sel) {
        expect_identical(job$calls$fit[[3L]][[1L]], as.name("hzr_stepwise"),
                         info = info)
        expect_identical(job$calls$fit_base, b$calls$fit_base, info = info)
        expect_identical(job$calls$fit, b$calls$fit, info = info)
      } else {
        expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"),
                         info = info)
        expect_identical(job$calls$fit, b$calls$fit, info = info)
        tv <- .p440_terms_vs_starts(job$calls$fit[[3L]])
        expect_identical(tv[["terms"]], tv[["starts"]], info = info)
      }
    }
  }
})

test_that("names PROC HAZARD accepts do not warn (#440 known negatives)", {
  # From hazard_l.l:39, clause by clause: a leading underscore, a bare
  # underscore, digits after the first character, and words that are
  # keywords elsewhere but lex as NAME in the phase-variable state (PHVR has
  # no keyword rules, hazard_l.l:151-152 and :174).
  ok <- .hzr_parse_phase_covars("_X1, _, A1_2, E, I, S, EARLY, PARMS, age")
  expect_identical(ok$names, c("_X1", "_", "A1_2", "E", "I", "S", "EARLY",
                               "PARMS", "age"))
  expect_length(ok$untranslated_construct, 0L)
  expect_length(ok$not_a_name, 0L)
  # `(` returns no token (hazard_l.l:56) and `)` is whitespace (:32), so a
  # last item `LOG()` is the variable LOG, with or without a start value.
  for (s in c("LOG()", "LOG ( ) = 0.2", "LOG)", "LOG((")) {
    p <- .hzr_parse_phase_covars(paste0("AGE, ", s))
    expect_identical(p$names, c("AGE", "LOG"), info = s)
    expect_length(p$not_a_name, 0L)
  }
  expect_identical(.hzr_parse_phase_covars("AGE, LOG()=0.2")$values,
                   c(NA, 0.2))
  # Each clause of the regex, violated.
  bad <- .hzr_parse_phase_covars("AGE, 1AGE, A.B, A-B, A$B, A*B, F(X), B SEX")
  expect_identical(bad$names, "AGE")
  expect_identical(bad$untranslated_construct,
                   c("1AGE", "A.B", "A-B", "A$B", "A*B", "F(X)", "B SEX"))
  expect_length(bad$not_a_name, 7L)
  # Not phase-statement syntax errors of the #340 kind, so they do not stop.
  expect_length(bad$rejected, 0L)

  # End to end: no row, no refusal chunk, no warning.
  for (x in c("AGE=0.1", "AGE=0.1, _X1=0.2")) {
    job <- .p440_job(x)
    expect_identical(NROW(job$untranslated), 0L, info = x)
    expect_length(grep("^refusal", names(job$calls)), 0L)
    expect_length(job$translate_warnings, 0L)
    expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"))
  }
  # `_X1` under SELECTION is screened (#459), and this check adds no row.
  job <- .p440_job("AGE=0.1, _X1=0.2", selection = TRUE)
  expect_identical(NROW(.p440_rows(job)), 0L)
  expect_false("SELECTION" %in% job$untranslated$construct)
  expect_identical(job$calls$fit[[3L]][[1L]], as.name("hzr_stepwise"))
})

test_that("an item with no variable emits no fit (#440, #435)", {
  # `EARLY AGE, =0.2;` errored inside R on main ("attempt to use
  # zero-length variable name"). It is a parse error to PROC HAZARD too: it
  # was the #340 stop, which names the source, and since #435 that reason is
  # a warning over a NULL fit.
  p <- .hzr_parse_phase_covars("AGE, =0.2")
  expect_identical(p$names, "AGE")
  expect_length(p$not_a_name, 0L)
  expect_length(p$rejected, 1L)
  expect_match(p$rejected, "hazard_y.y:210-213", fixed = TRUE)
  job <- .p440_job("AGE, =0.2")
  expect_true(.u1_null_fit(job))
  expect_match(.u1_msg(job), "hazard_y.y:210-213", fixed = TRUE)
})

test_that("a macro reference in a phase statement is not judged (#440)", {
  # SAS expands `&V` before PROC HAZARD's lexer sees it, so whether it is a
  # NAME cannot be known here.
  p <- .hzr_parse_phase_covars("AGE, &V")
  expect_length(p$not_a_name, 0L)
  expect_identical(p$names, c("AGE", "&V"))
})

test_that("the #440 verdict is invariant under spacing", {
  # PROC HAZARD's lexer skips whitespace (hazard_l.l:32), so a space changes
  # the token stream only where it separates two word-rule characters
  # (`B SEX` is two NAMEs, `BSEX` one). Generate every spelling of each
  # token stream: each free gap with and without a space, each required gap
  # with one space or two. This generalises #433's generator, which varies
  # only the gaps around `=`.
  word <- function(t) grepl("^[-._A-Z0-9]+$", t)
  spellings <- function(toks) {
    n <- length(toks) - 1L
    gaps <- lapply(seq_len(n), function(k) {
      if (word(toks[[k]]) && word(toks[[k + 1L]])) c(" ", "  ") else c("", " ")
    })
    grid <- expand.grid(gaps, stringsAsFactors = FALSE)
    apply(grid, 1L, function(g) {
      paste0(c(rbind(toks[-length(toks)], g), toks[[length(toks)]]),
             collapse = "")
    })
  }
  streams <- list(
    c("AGE", "*", "SEX", "=", "0.2"),
    c("LOG", "(", "AGE", ")", "=", "0.2"),
    c("B", "SEX", "=", "0.2"),
    c("1AGE", "=", "0.2")
  )
  for (toks in streams) {
    v <- unique(spellings(toks))
    expect_gt(length(v), 1L)          # the generator must vary
    # Parser level: every spelling, one answer.
    parsed <- lapply(v, function(s) {
      .hzr_parse_phase_covars(paste0("AGE=0.1, ", s))
    })
    expect_length(unique(parsed), 1L)
    expect_length(parsed[[1L]]$not_a_name, 1L)
    # Translation level: rows, calls and the document's warning.
    out <- lapply(v, function(s) {
      job <- .p440_job(paste0("AGE=0.1, ", s))
      list(rows = job$untranslated[, c("construct", "reason")],
           calls = job$calls[names(job$calls) != "data"],
           warning = .p440_chunk_warning(job))
    })
    expect_length(unique(out), 1L)
    expect_length(out[[1L]]$warning, 1L)
  }
})

test_that("the emitted #440 fit runs, with one start per covariate term", {
  skip_on_cran()
  set.seed(440)
  n <- 150
  D <- data.frame(AGE = stats::rnorm(n), SEX = stats::rbinom(n, 1, 0.5))
  D$T <- stats::rexp(n, 0.2)
  D$E <- stats::rbinom(n, 1, 0.7)
  run <- function(job) {
    env <- new.env(parent = environment())
    env$D <- D
    for (k in names(job$calls)) suppressWarnings(eval(job$calls[[k]], env))
    env
  }
  for (cls in names(.p440_classes)) {
    job <- .p440_job(paste0("AGE=0.1, ", .p440_classes[[cls]], "=0.2"))
    env <- run(job)
    fit <- env$fit
    expect_s3_class(fit, "hazard")
    # The fitted parameter vector is exactly as long as the emitted start,
    # and carries one covariate: a formula with more terms than starts
    # cannot reach here.
    expect_identical(length(fit$fit$theta),
                     length(eval(job$calls$fit[[3L]]$theta)), info = cls)
    expect_identical(sum(fit$fit$covariate_counts), 1L, info = cls)
  }
  # The SELECTION jobs emit the baseline's calls (asserted above for every
  # class), so one run of the screen covers them; this one is the #411 case.
  job <- .p440_job("AGE=0.1, AGE*SEX=0.2", selection = TRUE)
  utils::capture.output(env <- suppressMessages(run(job)))
  expect_s3_class(env$fit, "hzr_stepwise")
  expect_false(any(grepl("SEX", unlist(lapply(env$fit$scope, deparse)),
                         fixed = TRUE)))
})

test_that("the phase-name verdict matches the HAZARD binary on a grid (#440)", {
  # The oracle is the C binary itself, not a reading of its lexer: each row
  # records whether PROC HAZARD ran one EARLY statement and which phase
  # variables its listing reports. Provenance (binary version, file date,
  # source checkout) is in the fixture's header; regenerate it with
  # data-raw/phase-name-oracle.R.
  path <- test_path("fixtures", "phase-name-oracle.csv")
  oracle <- utils::read.csv(path, comment.char = "#", stringsAsFactors = FALSE)
  # Coverage before comparison: every verdict class is present, so the test
  # cannot pass over a grid that exercises only one side.
  expect_setequal(unique(oracle$verdict),
                  c("runs", "rejected", "runs_after_reset"))
  expect_gte(nrow(oracle), 20L)
  for (k in seq_len(nrow(oracle))) {
    o <- oracle[k, ]
    job <- .p440_job(o$early)
    rows <- .p440_rows(job)
    w <- .p440_chunk_warning(job)
    fc <- job$calls$fit[[3L]]
    ph <- fc$phases[[2L]]
    emitted <- if (is.null(ph$formula)) character(0) else
      all.vars(eval(ph$formula))
    if (o$verdict == "runs") {
      # SAS runs it: no warning, and the SAME variables in the SAME order.
      expect_identical(NROW(rows), 0L, info = o$early)
      expect_length(w, 0L)
      expect_identical(emitted, strsplit(o$early_vars, " ")[[1L]],
                       info = o$early)
    } else {
      # SAS rejects it (or runs it only because a later `(` cleared the
      # error): warned, recorded, and never an operand SAS did not read.
      expect_gte(NROW(rows), 1L)
      expect_length(w, 1L)
      expect_identical(as.character(fc[[1L]]), "hazard", info = o$early)
      expect_true(all(emitted %in% c("AGE", "SEX", "LOG")), info = o$early)
      if (o$verdict == "runs_after_reset") {
        expect_match(w, "clears its syntax-error flag", fixed = TRUE,
                     info = o$early)
      }
    }
  }
})

# --- #431: a valued bare option, and a one-name statement's operand count ---
# Two PROC HAZARD syntax errors that used to fit silently. Eleven PROC options
# are bare tokens (hazard_y.y:65-75), so a value after one reaches
# `hazardopt : error` (:76); TIME, EVENT, RCENSOR, LCENSOR and WEIGHT take
# exactly one NAME (:106-127), so any other count reaches `otherstmt : error`
# (:102). Either way initprz.c:75-77 stops the job with SYNTAX. The binary
# oracle for both is tests/testthat/fixtures/proc-option-oracle.csv.

.p431_job <- function(text, env = parent.frame()) {
  f <- withr::local_tempfile(fileext = ".sas", .local_envir = env)
  writeLines(paste0("%HAZARD( ", text, " );"), f)
  suppressWarnings(hzr_translate_sas(f))
}
.p431_parms <- "PARMS MUE=0.2 THALF=0.3 NU=1 M=1;"

test_that("a value on a PROC option that takes none warns and fits (#431)", {
  for (opt in c("NOCOV=1", "CONSERVE=YES", "PRINTIT=1", "NOPRINT=0")) {
    key <- sub("=.*$", "", opt)
    job <- .u1_job(proc = paste0(" ", opt),
                   parms = "MUE=0.2 THALF=0.3 NU=1 M=1")
    expect_true(.u1_warns_and_fits(job), info = opt)
    expect_identical(NROW(job$untranslated), 1L, info = opt)
    expect_identical(job$untranslated$construct, opt, info = opt)
    expect_match(.u1_msg(job), paste0(
      "does not run this job: ", opt, ": ", key, " takes no value in PROC ",
      "HAZARD \\(hazard_y.y:65-76\\), so it rejects this job with a syntax ",
      "error"), info = opt)
  }
})

test_that("a one-name statement with other than one operand is refused (#431)", {
  b <- "EVENT DEAD; TIME TT;"
  warn <- c(
    EVENT = paste("PROC HAZARD DATA=D; EVENT DEAD EXTRA; TIME TT;",
                  .p431_parms),
    TIME = paste("PROC HAZARD DATA=D; EVENT DEAD; TIME TT EXTRA;",
                 .p431_parms),
    WEIGHT = paste("PROC HAZARD DATA=D;", b, "WEIGHT EXTRA AGE;", .p431_parms),
    RCENSOR = paste("PROC HAZARD DATA=D;", b, "RCENSOR ZERO AGE;",
                    .p431_parms),
    LCENSOR = paste("PROC HAZARD DATA=D;", b, "LCENSOR ZERO AGE;",
                    .p431_parms),
    WEIGHT = paste("PROC HAZARD DATA=D;", b, "WEIGHT;", .p431_parms),
    RCENSOR = paste("PROC HAZARD DATA=D;", b, "RCENSOR;", .p431_parms),
    LCENSOR = paste("PROC HAZARD DATA=D;", b, "LCENSOR;", .p431_parms)
  )
  for (k in seq_along(warn)) {
    job <- .p431_job(warn[[k]])
    expect_true(.u1_warns_and_fits(job), info = warn[[k]])
    expect_identical(NROW(job$untranslated), 1L, info = warn[[k]])
    expect_match(.u1_msg(job), paste0(
      "does not run this job: .*PROC HAZARD's ", names(warn)[[k]],
      " takes exactly one variable name .*syntax error"), info = warn[[k]])
  }
  # With no operand, TIME and EVENT leave no variable to fit: the fit is
  # NULL under the warning (#435), still with exactly one row.
  stop_jobs <- c(
    EVENT = paste("PROC HAZARD DATA=D; EVENT; TIME TT;", .p431_parms),
    TIME = paste("PROC HAZARD DATA=D; EVENT DEAD; TIME;", .p431_parms)
  )
  for (k in seq_along(stop_jobs)) {
    job <- .p431_job(stop_jobs[[k]])
    expect_true(.u1_null_fit(job), info = stop_jobs[[k]])
    expect_identical(NROW(job$untranslated), 1L, info = stop_jobs[[k]])
    expect_match(.u1_msg(job), paste0(
      "does not run this job: ", names(stop_jobs)[[k]], ": no operand; ",
      "PROC HAZARD's ", names(stop_jobs)[[k]], " takes exactly one"),
      info = stop_jobs[[k]])
  }
  # An empty TIME or EVENT is not fatal when another statement supplies the
  # variable: it warns and fits like the others.
  for (text in c(
    paste("PROC HAZARD DATA=D; EVENT DEAD; TIME TT; TIME;", .p431_parms),
    paste("PROC HAZARD DATA=D; EVENT; ICENSOR C = T0; TIME TT;", .p431_parms)
  )) {
    job <- .p431_job(text)
    expect_true(.u1_warns_and_fits(job), info = text)
    expect_identical(NROW(job$untranslated), 1L, info = text)
  }
  # The fit is on the FIRST operand, and the extra one is not read.
  job <- .p431_job(warn[[1L]])
  used <- c(all.vars(job$calls$status), all.vars(job$calls$fit[[3L]]))
  expect_true("DEAD" %in% used)
  expect_false("EXTRA" %in% used)
  job <- .p431_job(warn[[2L]])
  expect_identical(job$calls$fit[[3L]]$time, as.name("TT"))
})

test_that("the forms PROC HAZARD runs stay quiet (#431 known negatives)", {
  for (text in c(
    paste("PROC HAZARD DATA=D NOCOV; EVENT DEAD; TIME TT;", .p431_parms),
    paste("PROC HAZARD DATA=D; EVENT DEAD; TIME TT;", .p431_parms)
  )) {
    job <- .p431_job(text)
    expect_null(.u1_refusal_chunk(job))
    expect_identical(NROW(job$untranslated), 0L, info = text)
    expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"),
                     info = text)
  }
})

test_that("a valued bare option is refused in every spacing (#431)", {
  variants <- .u1_spacings(list(c("NOCOV", "1")))
  expect_length(variants, 4L)                     # the generator must vary
  constructs <- character(0)
  for (v in variants) {
    job <- .u1_job(proc = paste0(" ", v),
                   parms = "MUE=0.2 THALF=0.3 NU=1 M=1")
    expect_true(.u1_warns_and_fits(job), info = v)
    expect_identical(NROW(job$untranslated), 1L, info = v)
    constructs <- c(constructs, job$untranslated$construct)
  }
  # ONE answer for all spellings.
  expect_identical(unique(constructs), "NOCOV=1")
})

.p431_oracle <- function() {
  # Regenerate with data-raw/proc-option-oracle.R. Its header carries the
  # binary's version and the hazard checkout it was built from.
  path <- test_path("fixtures", "proc-option-oracle.csv")
  utils::read.csv(path, comment.char = "#", stringsAsFactors = FALSE)
}

test_that("the translator's verdict matches the HAZARD binary's (#431)", {
  oracle <- .p431_oracle()
  # Coverage before comparison: every verdict class is present.
  expect_setequal(unique(oracle$verdict),
                  c("runs", "rejected", "runs_after_reset"))
  expect_gte(nrow(oracle), 30L)
  for (k in seq_len(nrow(oracle))) {
    o <- oracle[k, ]
    job <- .p431_job(o$job)
    if (o$verdict == "runs") {
      expect_null(.u1_refusal_chunk(job))
      expect_identical(NROW(job$untranslated), 0L, info = o$job)
      expect_false(.u1_stops(job), info = o$job)
    } else {
      expect_true(.u1_refuses(job), info = o$job)
      expect_identical(NROW(job$untranslated), 1L, info = o$job)
      msg <- .u1_msg(job)
      if (o$verdict == "runs_after_reset") {
        # PROC HAZARD runs these, so the verdict must not say it does not
        # (#461); the refusal is cleared by the later `(`, and says so.
        expect_no_match(msg, "does not run this job", fixed = TRUE,
                        info = o$job)
        expect_match(msg, "clears its syntax-error flag", fixed = TRUE,
                     info = o$job)
      } else {
        expect_match(msg, "does not run this job", fixed = TRUE, info = o$job)
        expect_no_match(msg, "clears its syntax-error flag", fixed = TRUE,
                        info = o$job)
      }
    }
  }
})

test_that("every oracle job's emitted document runs (#431)", {
  skip_on_cran()
  set.seed(431)
  n <- 60
  D <- data.frame(TT = stats::rexp(n, 0.2),
                  DEAD = rep(c(1, 0, 1), length.out = n),
                  EXTRA = rep(c(1, 0), length.out = n),
                  AGE = stats::rnorm(n), ZERO = 0, ONE = 1,
                  LOG = stats::rnorm(n))
  oracle <- .p431_oracle()
  n_fit <- 0L
  for (k in seq_len(nrow(oracle))) {
    job <- .p431_job(oracle$job[[k]])
    env <- new.env()
    env$D <- D
    if (.u1_stops(job)) {
      # No variable to fit: the document warns with the reason and binds
      # the fit to NULL, rendering on past it (#435).
      expect_true(.u1_null_fit(job), info = oracle$job[[k]])
      expect_warning(for (nm in names(job$calls)) {
        eval(job$calls[[nm]], env)
      }, "does not run this job", info = oracle$job[[k]])
      expect_null(env$fit)
      next
    }
    for (nm in names(job$calls)) suppressWarnings(eval(job$calls[[nm]], env))
    expect_s3_class(env$fit, "hazard")
    expect_true(all(is.finite(stats::coef(env$fit))), info = oracle$job[[k]])
    n_fit <- n_fit + 1L
  }
  # Known positive: the loop fitted every row except the two stop routes.
  expect_identical(n_fit, nrow(oracle) - 2L)
})

# --- #461: a later `(` clears PROC HAZARD's syntax-error flag ---------------
# hazard_l.l:56 resets yysynerr at every `(`, so a syntax error raised before
# a later `(` no longer stops the job. The oracle runs every refusal class the
# translator emits alone, with a `(` after it and with one before it, against
# the HAZARD binary on the package's avc (data-raw/paren-reset-oracle.R). Its
# verdict comes from the fatal-exit reason and the fitted markers together.
.p461_oracle <- function() {
  path <- test_path("fixtures", "paren-reset-oracle.csv")
  utils::read.csv(path, comment.char = "#", stringsAsFactors = FALSE)
}

test_that("a job a later `(` lets PROC HAZARD run is not called refused (#461)", {
  oracle <- .p461_oracle()
  # Coverage before comparison: every verdict and every position is present,
  # so the loop cannot pass over a grid that exercises one side only.
  expect_setequal(unique(oracle$verdict), c("fits", "refused", "no_fit"))
  expect_true(all(c("none", "alone", "after", "before", "same") %in%
                    oracle$paren))
  n <- c(clean = 0L, fits = 0L, refused = 0L, no_fit = 0L)
  for (k in seq_len(nrow(oracle))) {
    o <- oracle[k, ]
    job <- .p431_job(o$job)
    if (o$class == "clean") {
      # Known positives: a job SAS fits, translated with nothing to say.
      expect_null(.u1_refusal_chunk(job))
      expect_identical(NROW(job$untranslated), 0L, info = o$job)
      n[["clean"]] <- n[["clean"]] + 1L
      next
    }
    # Every other row still reaches the reader, and keeps its row. A warning
    # chunk rather than .u1_refuses(), whose fit check expects hazard(): a
    # SELECTION job's fit chunk is hzr_stepwise().
    expect_true(!is.null(.u1_refusal_chunk(job)) || .u1_stops(job),
                info = o$job)
    expect_gte(NROW(job$untranslated), 1L)
    msg <- .u1_msg(job)
    if (o$verdict == "fits") {
      # PROC HAZARD runs it: never "does not run", and the reason is named.
      expect_no_match(msg, "does not run this job", fixed = TRUE,
                      info = o$job)
      expect_match(msg, "clears its syntax-error flag", fixed = TRUE,
                   info = o$job)
      expect_match(msg, "cannot emit PROC HAZARD's model", fixed = TRUE,
                   info = o$job)
    } else {
      # Refused, or accepted at parse and stopped before fitting: never the
      # verdict that the syntax error does not stop it.
      expect_no_match(msg, "does not stop this job for the syntax error",
                      fixed = TRUE, info = o$job)
      if (o$verdict == "refused") {
        expect_match(msg, paste("does not run this job",
                                "refused before any fit is computed",
                                "selects no phase", sep = "|"), info = o$job)
      }
    }
    n[[o$verdict]] <- n[[o$verdict]] + 1L
  }
  # Every row was judged, and each branch ran on more than one of them.
  expect_identical(sum(n), nrow(oracle))
  expect_true(all(n >= 3L))
})

test_that("a job a later `(` clears names each cleared construct (#461)", {
  # Four syntax errors of four classes, then a `(`. The binary fits this job
  # on avc (4 of 4 markers, no fatal exit) and refuses it with SYNTAX when
  # the last statement is `EARLY AGE;` instead (measured 2026-09-24).
  msg <- .u1_msg(.p431_job(paste(
    "PROC HAZARD DATA=D NOCOV=1; EVENT DEAD SEX; TIME TT;",
    "PARMS MUE=0.2 THALF=1 NU=ABC; EARLY AGE*SEX; EARLY LOG();")))
  for (what in c("NOCOV=1", "EVENT DEAD SEX", "PARMS NU=ABC",
                 "EARLY AGE*SEX")) {
    expect_match(msg, what, fixed = TRUE, info = what)
  }
  expect_match(msg, "does not stop this job for the syntax error", fixed = TRUE)
  expect_no_match(msg, "does not run", fixed = TRUE)
})

test_that("a cleared phase stop gives AGE=ABC as an example, not as this job (#478 review)", {
  # The cleared #340 stop illustrated the parser's recovery with
  # `EARLY AGE=ABC;` in words that read as a statement about THIS job, so an
  # `AGE/X` job was told the recovery "keeps AGE" after a construct it does
  # not contain.
  for (ph in c("EARLY AGE/X;", "EARLY AGE=ABC;")) {
    msg <- .u1_msg(.p431_job(paste(
      "PROC HAZARD DATA=D; EVENT DEAD; TIME TT; PARMS MUE=0.2 THALF=1 MUL=0.1;",
      ph, "LATE LOG();")))
    expect_match(msg, "cannot emit PROC HAZARD's model", fixed = TRUE, info = ph)
    expect_match(msg, sub(";$", "", ph), fixed = TRUE, info = ph)
    expect_match(msg, "for example, after `EARLY AGE=ABC;`", fixed = TRUE,
                 info = ph)
  }
})

test_that("a `(` inside a macro call does not clear a refusal (#461)", {
  # SAS expands %LOGT() before PROC HAZARD's lexer reads the job, so its `(`
  # may never reach hazard_l.l:56. Not an oracle row: the binary sees only
  # the expansion. The known positive is the same job with LOG().
  macro <- .u1_msg(.p431_job(paste(
    "PROC HAZARD DATA=D; EVENT DEAD; TIME TT;",
    "PARMS MUE=0.2 THALF=1 NU=ABC; EARLY AGE, %LOGT();")))
  expect_match(macro, "does not run this job", fixed = TRUE)
  expect_no_match(macro, "clears its syntax-error flag", fixed = TRUE)
  plain <- .u1_msg(.p431_job(paste(
    "PROC HAZARD DATA=D; EVENT DEAD; TIME TT;",
    "PARMS MUE=0.2 THALF=1 NU=ABC; EARLY AGE, LOG();")))
  expect_match(plain, "clears its syntax-error flag", fixed = TRUE)
})

test_that("an empty phase item or bare PARMS warns and still fits (#461)", {
  skip_on_cran()
  # Each form is refused by the binary with SYNTAX (paren-reset-oracle.csv),
  # but its variables are unambiguous, so the document warns, records the
  # row and fits the model written (the U1 ruling of 2026-09-22), as the
  # #440 path does for `EARLY 1AGE;`.
  set.seed(461)
  n <- 120
  D <- data.frame(TT = stats::rexp(n, 0.2),
                  DEAD = rep(c(1, 0, 1), length.out = n),
                  AGE = stats::rnorm(n), SEX = rep(c(0, 1), length.out = n))
  head <- "PROC HAZARD DATA=D; EVENT DEAD; TIME TT;"
  P <- "PARMS MUE=0.2 THALF=1;"
  cases <- list(
    list(paste(head, P, "EARLY AGE,,SEX;"), c("AGE", "SEX")),
    list(paste(head, P, "EARLY AGE,;"), "AGE"),
    list(paste(head, P, "EARLY ,AGE;"), "AGE"),
    list(paste(head, P, "EARLY AGE; LATE AGE,,SEX;"), "AGE"),
    # With an active late phase the LATE variables are fitted there.
    list(paste(head, "PARMS MUE=0.2 THALF=1 MUL=0.01 TAU=1 GAMMA=1 ETA=1",
               "FIXTAU FIXGAMMA FIXETA; EARLY AGE; LATE AGE,,SEX;"),
         c("phase_1.AGE", "phase_2.AGE", "phase_2.SEX")),
    list(paste(head, P, "EARLY AGE; LATE ;"), "AGE"),
    list(paste(head, P, "PARMS ; EARLY AGE;"), "AGE"))
  n_fit <- 0L
  for (cs in cases) {
    job <- .p431_job(cs[[1L]])
    # The document carries a fit call AND the warning, and lists the row.
    expect_identical(as.character(job$calls$fit[[3L]][[1L]]), "hazard",
                     info = cs[[1L]])
    expect_match(.u1_msg(job), "does not run this job", fixed = TRUE,
                 info = cs[[1L]])
    expect_gte(NROW(job$untranslated), 1L)
    env <- new.env()
    env$D <- D
    w <- character(0)
    withCallingHandlers(
      for (nm in names(job$calls)) eval(job$calls[[nm]], env),
      warning = function(x) {
        w <<- c(w, conditionMessage(x))
        invokeRestart("muffleWarning")
      })
    expect_true(any(grepl("does not run this job", w, fixed = TRUE)),
                info = cs[[1L]])
    expect_s3_class(env$fit, "hazard")
    expect_true(all(is.finite(stats::coef(env$fit))), info = cs[[1L]])
    # The fitted covariates are the ones written, and only those.
    fitted <- names(stats::coef(env$fit))
    for (v in cs[[2L]]) {
      expect_true(any(grepl(v, fitted, fixed = TRUE)), info = cs[[1L]])
    }
    expect_false(any(grepl("SEX", fitted, fixed = TRUE)) &&
                   !any(grepl("SEX", cs[[2L]], fixed = TRUE)), info = cs[[1L]])
    n_fit <- n_fit + 1L
  }
  expect_identical(n_fit, length(cases))
})

test_that("every #461 oracle job's emitted document runs or stops (#461)", {
  skip_on_cran()
  # The data the oracle was measured on.
  a <- avc[stats::complete.cases(avc), ]
  D <- data.frame(TT = a$int_dead, DEAD = a$dead,
                  AGE = as.numeric(scale(a$age)),
                  LOG = as.numeric(scale(a$opmos)), SEX = a$mal)
  oracle <- .p461_oracle()
  oracle <- oracle[oracle$verdict == "fits" & oracle$class != "clean", ]
  n_fit <- 0L
  n_stop <- 0L
  for (k in seq_len(nrow(oracle))) {
    job <- .p431_job(oracle$job[[k]])
    env <- new.env()
    env$D <- D
    if (.u1_halts(job)) {
      # The phase-statement stop keeps its stop, with the cleared verdict.
      expect_error(for (nm in names(job$calls)) {
        suppressWarnings(eval(job$calls[[nm]], env))
      }, "does not stop this job for the syntax error", fixed = TRUE,
      info = oracle$job[[k]])
      n_stop <- n_stop + 1L
      next
    }
    w <- character(0)
    withCallingHandlers(
      for (nm in names(job$calls)) eval(job$calls[[nm]], env),
      warning = function(x) {
        w <<- c(w, conditionMessage(x))
        invokeRestart("muffleWarning")
      })
    # The reader of the rendered document receives the verdict ...
    expect_true(any(grepl("clears its syntax-error flag", w, fixed = TRUE)),
                info = oracle$job[[k]])
    # ... above a fit that ran.
    expect_s3_class(env$fit, "hazard")
    expect_true(all(is.finite(stats::coef(env$fit))), info = oracle$job[[k]])
    n_fit <- n_fit + 1L
  }
  # Known positives: the loop fitted every row but the phase-statement
  # stops (#340). The empty items warn and fit, so they are among the fits.
  stops <- oracle$class == "phase"
  expect_identical(n_stop, sum(stops))
  expect_gte(n_stop, 1L)
  expect_gte(sum(oracle$class == "empty"), 5L)
  expect_identical(n_fit, nrow(oracle) - sum(stops))
})

# --- SETG1: the early phase's refusals, rewrites and no-result case (#424) --
# The oracle is the HAZARD binary itself (data-raw/setg1-oracle.R): each row
# records whether PROC HAZARD refused one early-phase PARMS statement, ran it,
# or produced no result, with the data staged as PROC HAZARD stages it.

.p424_oracle <- function() {
  path <- test_path("fixtures", "setg1-oracle.csv")
  utils::read.csv(path, comment.char = "#", stringsAsFactors = FALSE)
}
# The jobs PROC HAZARD runs only after SETG1 has moved a starting value
# (setg1.c:342-349, :614-617, :686-691, :763-767): one row, no warning.
.p424_moved <- c("thalf_neg_free", "thalf_zero_free", "thalf_half_free",
                 "mnu_zero_free", "nu_zero_fixm")
.p424_class <- function(job) {
  msg <- .u1_msg(job)
  if (grepl("refused before any fit is computed", msg, fixed = TRUE)) {
    "refused"
  } else if (grepl("cannot emit PROC HAZARD's model", msg, fixed = TRUE)) {
    # A different model, which SAS RUNS. Checked before "no result",
    # because this message quotes the row's reason, and a no-result reason
    # routed here would otherwise read as a no-result verdict.
    "runs"
  } else if (grepl("PROC HAZARD may not fit this job", msg, fixed = TRUE)) {
    "may_not_fit"
  } else if (grepl("PROC HAZARD produced no result for this job", msg,
                   fixed = TRUE)) {
    "no_result"
  } else {
    "runs"
  }
}
# The rows a g1flag 4 job carries for the SETG1 rewrites it mirrors (#601):
# M's sign flipped (setg1.c:763-770) and NU fixed at 0 (:631-634, :763-770)
# when NU is free; M moved to 1 for M = 0 (:692-699).
.p424_mirror_rows <- c(g1flag4_mpos = 2L, g1flag4_mpos_fixnu = 1L,
                       g1flag4_mneg = 1L, g1flag4_mzero_fixnu = 1L)
# The row must carry its class as well as the warning (#468 review).
.p424_row_phrase <- c(
  no_result = "PROC HAZARD produced no result for this job",
  may_not_fit = "PROC HAZARD may not fit this job",
  refused = "PROC HAZARD refuses this job: SETG1 raises"
)
.p424_warnings <- function(job) {
  ch <- .u1_refusal_chunk(job)
  if (is.null(ch)) return(character(0))
  msgs <- character(0)
  withCallingHandlers(eval(ch, new.env()), warning = function(x) {
    msgs <<- c(msgs, conditionMessage(x))
    invokeRestart("muffleWarning")
  })
  msgs
}

test_that("the SETG1 verdict matches the HAZARD binary on a grid (#424)", {
  oracle <- .p424_oracle()
  # Coverage before comparison: every class, and the known positive, present.
  expect_setequal(unique(oracle$class),
                  c("runs", "refused", "no_result", "may_not_fit"))
  expect_gte(nrow(oracle), 20L)
  expect_identical(oracle$binary_ref[oracle$id == "known_positive"], "runs")
  # "may_not_fit" is the data-dependent class: no result on one dataset, a
  # fit on the other. "no_result" gave no result on both.
  mnf <- oracle$class == "may_not_fit"
  expect_true(all(oracle$binary_ref[mnf] == "no_result" &
                    oracle$binary_synth[mnf] == "runs"))
  nr <- oracle$class == "no_result"
  expect_true(all(oracle$binary_ref[nr] == "no_result" &
                    oracle$binary_synth[nr] == "no_result"))
  # Known positives for the widened code pattern (#468 review 2). Why these
  # two codes: under the old narrow pattern (SETG1|DLG1|DG1RHO) both of these
  # synthetic failures read "no code at all", which cannot be told apart from
  # a plain non-convergence -- and that is what made the dataset-precedence
  # rule look sound. DTRSFM1120 is a starting-value failure in the transform
  # stage (hzd_early_t2p.c:37); DLG1935 is a G1 domain error in the same
  # switch as DLG1980 (hzd_ln_G1_and_SG1.c:81). Requiring one of each pins
  # that the probe can SEE the difference between the two kinds, not merely
  # that two strings occur. The class stays keyed on the reference data.
  synth_codes <- strsplit(oracle$codes_synth, " ", fixed = TRUE)
  expect_true(any(vapply(synth_codes, function(x) "DTRSFM1120" %in% x, NA)))
  expect_true(any(vapply(synth_codes, function(x) "DLG1935" %in% x, NA)))
  expect_false(any(oracle$codes_synth[oracle$binary_synth == "no_result"] ==
                     "none"))
  # DG1RHO970 whole: the pattern before this one cut it to RHO970 at the
  # digit in "DG1", so this is the code the old pattern broke.
  all_codes <- unlist(strsplit(c(oracle$codes_ref, oracle$codes_synth), " "))
  expect_true("DG1RHO970" %in% all_codes)
  expect_false("RHO970" %in% all_codes)
  # A SETG19xx code is DERIVED from setg1.c, never observed: the binary keeps
  # it in Common.errflg and prints only the generic error, so a refused row
  # records no code and that generic text, on both datasets.
  ref <- oracle$class == "refused"
  expect_gte(sum(ref), 9L)
  expect_identical(oracle$setg1_code_derived[ref],
                   sub("_.*$", "", oracle$id[ref]))
  expect_true(all(oracle$codes_ref[ref] == "none" &
                    oracle$codes_synth[ref] == "none"))
  expect_true(all(oracle$error_text_ref[ref] ==
                    "Fixed parameter violates model constraints." &
                    oracle$error_text_synth[ref] ==
                    "Fixed parameter violates model constraints."))
  n_null <- 0L
  for (k in seq_len(nrow(oracle))) {
    o <- oracle[k, ]
    job <- .u1_job(parms = o$parms)
    expect_identical(.p424_class(job), o$class, info = o$id)
    w <- .p424_warnings(job)
    n_rows <- NROW(job$untranslated)
    # A refusal whose phase hzr_phase() will not build binds the fit to NULL
    # (#435); every other row emits the fit.
    if (.u1_null_fit(job)) {
      expect_identical(o$class, "refused", info = o$id)
      n_null <- n_null + 1L
    } else {
      expect_identical(as.character(job$calls$fit[[3L]][[1L]]), "hazard",
                       info = o$id)
    }
    if (o$class == "runs") {
      expect_length(w, 0L)
      expect_identical(n_rows, if (o$id %in% .p424_moved) 1L else 0L,
                       info = o$id)
    } else {
      # Warned once, and the class recorded in exactly one row. A g1flag 4
      # job also carries a row for each SETG1 rewrite it mirrors (#601).
      extra <- if (o$id %in% names(.p424_mirror_rows)) {
        .p424_mirror_rows[[o$id]]
      } else {
        0L
      }
      reasons <- job$untranslated$reason
      expect_length(w, 1L)
      expect_identical(n_rows, 1L + extra, info = o$id)
      expect_identical(sum(grepl(.p424_row_phrase[[o$class]], reasons,
                                 fixed = TRUE)), 1L, info = o$id)
      expect_identical(sum(startsWith(reasons, "SETG1 replaces") |
                             startsWith(reasons, "SETG1 fixes")),
                       extra, info = o$id)
    }
    if (startsWith(o$id, "SETG")) {
      expect_match(paste(w, collapse = " "),
                   paste0("(", sub("_.*$", "", o$id), ")"), fixed = TRUE,
                   info = o$id)
    }
  }
  # Known positive for the NULL route: some refused rows take it.
  expect_gt(n_null, 0L)
})

test_that("a free non-positive THALF starts at 1, as SETG1 does (#421 item 3)", {
  for (p in c("MUE=0.2 THALF=-1 NU=1 M=1", "MUE=0.2 THALF=0 NU=1 M=1",
              "MUE=0.2 THALF=-.5")) {
    job <- .u1_job(parms = p)
    ph <- job$calls$fit[[3L]]$phases[[2L]]
    expect_identical(ph$t_half, 1, info = p)
    # The theta block is built from the same value: log(1), finite.
    th <- eval(job$calls$fit[[3L]]$theta)
    expect_true(all(is.finite(th)), info = p)
    expect_identical(NROW(job$untranslated), 1L)
    expect_match(job$untranslated$reason, "setg1.c:343-349", fixed = TRUE)
    expect_null(.u1_refusal_chunk(job))
  }
  # Fixed, the same value is SETG1910, and the warning says so.
  job <- .u1_job(parms = "MUE=0.2 THALF=-1 FIXTHALF NU=1 M=1")
  expect_match(.u1_msg(job), "(SETG1910)", fixed = TRUE)
})

test_that("SETG1's g1flag 4 with a free M is no result or may not fit, never another model (#424, #468)", {
  # PROC HAZARD does not fit a different model here: SETG1 selects the
  # limiting positive generic case (setg1.c:631-634, :692-699, :763-770).
  # Calling it not_mirrored would be a false statement about SAS. What the
  # fit then does depends on M, and was measured on two datasets:
  # DLG1980 (M != 0) stopped the fit on one and not on the other, so the
  # claim is qualified; DG1RHO970 (M = 0) stopped it on both.
  may <- c("MUE=0.2 THALF=1 M=1 NU=0", "MUE=0.2 THALF=1 M=1 NU=0 FIXNU",
           "MUE=0.2 THALF=1 M=-1 NU=0", "MUE=0.2 THALF=1 M=-1 NU=0 FIXNU")
  none <- "MUE=0.2 THALF=1 M=0 NU=0 FIXNU"
  msgs <- vapply(c(may, none), function(p) .u1_msg(.u1_job(parms = p)), "")
  for (p in c(may, none)) {
    expect_no_match(msgs[[p]], "cannot emit PROC HAZARD's model", fixed = TRUE,
                    info = p)
    expect_no_match(msgs[[p]], "refused before any fit", fixed = TRUE, info = p)
  }
  for (p in may) {
    expect_match(msgs[[p]], "PROC HAZARD may not fit this job", fixed = TRUE,
                 info = p)
    expect_match(msgs[[p]], "depends on the data", fixed = TRUE, info = p)
    expect_no_match(msgs[[p]], "produced no result", fixed = TRUE, info = p)
  }
  expect_match(msgs[[none]],
               paste("PROC HAZARD produced no result for this job on the",
                     "reference data and on an independent dataset"),
               fixed = TRUE)
  expect_no_match(msgs[[none]], "may not fit", fixed = TRUE)
  # The two classes' warnings are different texts, not one message twice.
  expect_false(identical(sub(" [(]PARMS .*$", "", msgs[[may[[1L]]]]),
                         sub(" [(]PARMS .*$", "", msgs[[none]])))
  # M fixed: SAS runs it, so nothing is said.
  job <- .u1_job(parms = "MUE=0.2 THALF=1 M=-1 NU=0 FIXM FIXNU")
  expect_null(.u1_refusal_chunk(job))
})

test_that("the SETG1 verdict is invariant under spacing (#424)", {
  oracle <- .p424_oracle()
  oracle <- oracle[oracle$class != "runs" | oracle$id %in% .p424_moved, ]
  expect_gte(nrow(oracle), 10L)
  for (k in seq_len(nrow(oracle))) {
    o <- oracle[k, ]
    base <- .u1_job(parms = o$parms)
    for (sp in c(" = ", " =", "= ")) {
      v <- gsub("=", sp, o$parms, fixed = TRUE)
      expect_false(identical(v, o$parms))          # the spelling varies
      job <- .u1_job(parms = v)
      expect_identical(.p424_class(job), o$class, info = v)
      expect_identical(job$untranslated, base$untranslated, info = v)
      expect_identical(.p424_warnings(job), .p424_warnings(base), info = v)
    }
  }
})

test_that("the SETG1 documents render past the warning (#424)", {
  skip_on_cran()
  e <- new.env()
  utils::data("avc", package = "TemporalHazard", envir = e)
  a <- e$avc[stats::complete.cases(e$avc), ]
  D <- data.frame(TT = a$int_dead, DEAD = a$dead)
  oracle <- .p424_oracle()
  # Rows whose operands are ALSO outside what hzr_phase() or the likelihood
  # accepts: the fit halts after the warning, as for SETG3910-3930 above.
  # Since #601 the g1flag 4 rows emit the case SETG1 selects: M = 1 NU = 0
  # FIXNU now starts at M = -1, which the fit evaluates, and M = 0 NU = 0
  # FIXNU at M = 1 with NU fixed at 0, where every start stops on
  # "Decomposition undefined for nu = 0 with m = 1" -- the case PROC HAZARD
  # cannot evaluate either (DG1RHO970 on both datasets).
  #
  # Since #435 the refusals hzr_phase() will not build bind the fit to NULL
  # and render on; the ones it builds still halt, in the fit itself.
  no_fit <- c("SETG1910_neg", "SETG1910_zero", "SETG1940", "SETG1920")
  halts <- c("SETG1950", "SETG1960", "SETG1930", "g1flag4_mzero_fixnu")
  for (id in c(no_fit, halts, "SETG1900", "SETG1901", .p424_moved,
               "g1flag4_mpos", "g1flag4_mneg", "g1flag4_mpos_fixnu")) {
    job <- .u1_job(parms = oracle$parms[oracle$id == id])
    res <- suppressWarnings(render_sim(job, list(D = D)))
    expect_identical(res$ok, !(id %in% halts), info = id)
    expect_identical(identical(job$calls$fit, quote(fit <- NULL)),
                     id %in% no_fit, info = id)
    # The warning chunk itself always ran.
    rn <- grep("^refusal", names(res$results), value = TRUE)
    if (length(rn)) expect_identical(unname(res$results[[rn]]), "ok", info = id)
  }
})

# --- MAXITER=0 evaluates at the start (#496) ---------------------------------
# hazpprc.c:20-22 sets the iteration limit to 0 and hazrd2.c:71-74 then calls
# NOOPTIM(), which prints the log-likelihood at the starting values
# (hazrd2.c:133-145) after Conservation of Events has rescaled them (setcoe(),
# shape.c:52) unless NOCONSERVE is given. The translation used to emit
# `control = list(maxit = 0)`, and hazard() optimised anyway: -198.370 with
# converged = TRUE where the binary prints -295.609. The oracle is the binary
# (data-raw/maxiter-zero-oracle.R).
.p496_data <- function() {
  e <- new.env()
  utils::data("avc", package = "TemporalHazard", envir = e)
  a <- e$avc[stats::complete.cases(e$avc), ]
  D <- data.frame(TT = a$int_dead, DEAD = a$dead,
                  AGE = as.numeric(scale(a$age)))
  D$C3 <- as.numeric(seq_len(nrow(D)) %% 5 == 0 & D$DEAD == 0)
  D$TL <- ifelse(D$C3 > 0, D$TT * 0.5, 0)
  D$W <- ifelse(seq_len(nrow(D)) %% 3 == 0, 2, 1)
  D
}
.p496_job <- function(sas, env = parent.frame()) {
  f <- withr::local_tempfile(fileext = ".sas", .local_envir = env)
  writeLines(paste0("%HAZARD( ", sas, " );"), f)
  suppressWarnings(hzr_translate_sas(f))
}


test_that("MAXITER=0 evaluates the log-likelihood PROC HAZARD prints (#496)", {
  oracle <- utils::read.csv(test_path("fixtures", "maxiter-zero-oracle.csv"),
                            comment.char = "#", stringsAsFactors = FALSE)
  # Row coverage before values: every row the binary ran is compared.
  expect_identical(nrow(oracle), 13L)
  icens <- grepl("ICENSOR", oracle$job, fixed = TRUE)
  expect_identical(sum(icens), 2L)
  D <- .p496_data()
  run <- function(job) {
    res <- suppressWarnings(render_sim(job, list(D = D)))
    expect_true(res$ok, info = paste(res$results, collapse = "; "))
    res$env$fit
  }
  compared <- 0L
  for (k in seq_len(nrow(oracle))) {
    info <- oracle$job[[k]]
    job <- .p496_job(info)
    ev <- run(job)
    # An evaluation, not a fit: nothing was estimated.
    expect_s3_class(ev, "hzr_evaluation")
    expect_false(inherits(ev, "hazard"), info = info)
    # MUE after Conservation of Events, or as given under NOCONSERVE, from
    # the chunk as emitted; the listing prints seven significant digits.
    expect_equal(exp(ev$theta[[1L]]) / oracle$mue[[k]], 1, tolerance = 1e-6,
                 info = info)
    # An ICENSOR job is translated onto objective = "sas" (#543), so the
    # chunk as emitted reproduces the value PROC HAZARD prints.
    if (icens[[k]]) {
      expect_match(paste(deparse(job$calls$fit), collapse = " "),
                   'objective = "sas"', fixed = TRUE)
    }
    # To the last decimal the listing prints (two or three).
    expect_lt(abs(ev$logLik - oracle$loglik[[k]]),
              0.5 * 10^-oracle$loglik_decimals[[k]])
    compared <- compared + 1L
  }
  expect_identical(compared, nrow(oracle))
})

test_that("MAXITER=0 with fewer events than free parameters stops (#496)", {
  # hazrd2.c:68-69 stops a job whose free parameters outnumber its events
  # (C1 + C3, setobs.c:18) before it evaluates anything. This job has six:
  # MUE, THALF, NU, M, AGE and MUC. Measured on the binary: with the first
  # 5 events kept, or none, it prints "Num of parms to estimate is greater
  # than the num of events", with and without NOCONSERVE; with 6 it prints
  # -186.138 under NOCONSERVE. The chunk used to report a log-likelihood for
  # the refused jobs, near 0 with no events (r-reviewer on #496).
  D <- .p496_data()
  keep <- function(k) ifelse(cumsum(D$DEAD) <= k & D$DEAD == 1, 1, 0)
  for (proc in c("", " NOCONSERVE")) {
    for (k in c(0, 5)) {
      Dk <- D
      Dk$DEAD <- keep(k)
      job <- .p496_job(paste0("PROC HAZARD DATA=D MAXITER=0", proc,
                              "; EVENT DEAD; TIME TT; PARMS MUE=0.2 THALF=1",
                              " NU=1 MUC=0.01; EARLY AGE;"))
      res <- suppressWarnings(render_sim(job, list(D = Dk)))
      info <- paste(proc, k)
      expect_false(res$ok, info = info)
      expect_match(res$results[["fit"]], "6 free parameters", fixed = TRUE,
                   info = info)
      expect_null(res$env$fit)
    }
  }
  # The boundary: six events, six free parameters, and PROC HAZARD evaluates.
  D$DEAD <- keep(6)
  job <- .p496_job(paste("PROC HAZARD DATA=D MAXITER=0 NOCONSERVE; EVENT DEAD;",
                         "TIME TT; PARMS MUE=0.2 THALF=1 NU=1 MUC=0.01;",
                         "EARLY AGE;"))
  res <- suppressWarnings(render_sim(job, list(D = D)))
  expect_true(res$ok)
  expect_lt(abs(res$env$fit$logLik - (-186.138)), 5e-4)
  # The count is over the rows PROC HAZARD keeps (Copilot on #539). One of
  # the six events given TIME 0 (readt.c:12-14), or a missing phase
  # variable (readobs.c:128-134), leaves five, and the binary stops (7104).
  six <- which(D$DEAD == 1)[6]
  Dt <- D
  Dt$TT[six] <- 0
  Da <- D
  Da$AGE[six] <- NA
  for (Dx in list(Dt, Da)) {
    res <- suppressWarnings(render_sim(job, list(D = Dx)))
    expect_false(res$ok)
    expect_match(res$results[["fit"]], "only 5 events", fixed = TRUE)
  }
  # Fixed shapes are not counted. With all three early shapes fixed only MUE
  # and MUC are free, and two events suffice; with THALF alone fixed there
  # are four, and two do not (binary: -145.826 and the 7104 termination;
  # the evaluated value differs from R's for the reason in #540).
  fx <- "PARMS MUE=0.2 THALF=0.5 NU=1.5 M=0.5 MUC=0.01"
  D$DEAD <- keep(2)
  for (fix in c(" FIXTHALF FIXNU FIXM;", " FIXTHALF;")) {
    job <- .p496_job(paste0("PROC HAZARD DATA=D MAXITER=0 NOCONSERVE; ",
                            "EVENT DEAD; TIME TT; ", fx, fix))
    res <- suppressWarnings(render_sim(job, list(D = D)))
    expect_identical(res$ok, fix == " FIXTHALF FIXNU FIXM;", info = fix)
  }
  # A model whose likelihood hzr_evaluate() cannot compute at any scaling
  # (a late phase with ALPHA=0, -Inf here; the binary prints -808.527)
  # says that, rather than blaming the events.
  job <- .p496_job(paste("PROC HAZARD DATA=D MAXITER=0; EVENT DEAD; TIME TT;",
                         "PARMS MUE=0.2 THALF=1 NU=1 MUL=0.01 TAU=1 GAMMA=3",
                         "ALPHA=0 ETA=3; EARLY AGE;"))
  res <- suppressWarnings(render_sim(job, list(D = .p496_data())))
  expect_false(res$ok)
  expect_match(res$results[["fit"]], "cannot evaluate", fixed = TRUE)
  # A CoE factor past the search's reach (about exp(300)) stops rather than
  # reporting the likelihood where the search gave up. PROC HAZARD solves
  # the factor in closed form, so this is a limit of the translation. PARMS
  # takes no exponent (hazard_l.l:53), so 1e-140 is written out.
  tiny <- paste0("0.", strrep("0", 139), "1")
  job <- .p496_job(paste0("PROC HAZARD DATA=D MAXITER=0; EVENT DEAD; TIME TT;",
                          " PARMS MUE=", tiny, " THALF=1 NU=1; EARLY AGE;"))
  res <- suppressWarnings(render_sim(job, list(D = .p496_data())))
  expect_false(res$ok)
  expect_match(res$results[["fit"]], "within a factor of exp(300)",
               fixed = TRUE)
})

test_that("MAXITER=0 warns that the chunk is an evaluation and records it (#496)", {
  sas <- paste("PROC HAZARD DATA=D MAXITER=0; EVENT DEAD; TIME TT;",
               "PARMS MUE=0.2 THALF=1 NU=1 MUC=0.01; EARLY AGE;")
  job <- .p496_job(sas)
  expect_identical(job$untranslated$construct, "MAXITER=0")
  # Its call is local(), with no `data` argument, and it still gets the
  # missing-data guard, first (#556).
  expect_identical(names(job$calls)[[1L]], "data")
  expect_error(eval(job$calls$data, new.env(parent = globalenv())),
               "Assign D", fixed = TRUE)
  expect_match(.u1_msg(job), "MAXITER=0", fixed = TRUE)
  expect_match(.u1_msg(job), "hzr_evaluate()", fixed = TRUE)
  # No hazard() fit is left for a later chunk to read as one: there is no
  # `maxit = 0` anywhere, and the only hazard() call builds with fit = FALSE.
  txt <- paste(deparse(job$calls$fit), collapse = " ")
  expect_no_match(txt, "maxit", fixed = TRUE)
  expect_match(txt, "fit = FALSE", fixed = TRUE)
  expect_no_match(txt, "fit = TRUE", fixed = TRUE)
  # Controls: a positive MAXITER is still a fit with that limit, and no row.
  job <- .p496_job(sub("MAXITER=0", "MAXITER=5", sas, fixed = TRUE))
  expect_identical(job$calls$fit[[3L]][[1L]], as.name("hazard"))
  expect_match(paste(deparse(job$calls$fit), collapse = " "), "maxit = 5",
               fixed = TRUE)
  expect_identical(NROW(job$untranslated), 0L)
  # An ICENSOR job's value is PROC HAZARD's objective, not a log-likelihood,
  # and the warning says which (#556).
  expect_match(.u1_msg(.p496_job(sas)), "evaluates the log-likelihood",
               fixed = TRUE)
  ic <- .p496_job(sub("EVENT DEAD;", "EVENT DEAD; ICENSOR C3 = TL;", sas,
                      fixed = TRUE))
  expect_match(.u1_msg(ic), "evaluates the objective", fixed = TRUE)
  expect_no_match(.u1_msg(ic), "log-likelihood", fixed = TRUE)
  # A not-mirrored warning on the same job speaks of an evaluation, not a
  # fit (#542); with MAXITER=5 it keeps the fit wording.
  fx <- sub("NU=1 ", "NU=1 FIXMNU1 ", sas, fixed = TRUE)
  expect_match(.u1_msg(.p496_job(fx)),
               "the evaluation below is of a model PROC HAZARD does not",
               fixed = TRUE)
  expect_no_match(.u1_msg(.p496_job(fx)), "fit below", fixed = TRUE)
  expect_match(.u1_msg(.p496_job(sub("MAXITER=0", "MAXITER=5", fx,
                                     fixed = TRUE))),
               "the fit below stands in", fixed = TRUE)
})

test_that("MAXITER=0 with SELECTION evaluates the start and runs no screen (#496)", {
  sas <- paste("PROC HAZARD DATA=D MAXITER=0; EVENT DEAD; TIME TT;",
               "PARMS MUE=0.2 THALF=1 NU=1 MUC=0.01;",
               "SELECTION SLE=0.2; EARLY AGE, W;")
  job <- .p496_job(sas)
  # A screen over an evaluation would refit every candidate: no stepwise
  # chunk, no screen check, and both constructs are recorded.
  expect_false(any(grepl("hzr_stepwise", unlist(lapply(job$calls, deparse)),
                         fixed = TRUE)))
  expect_false(any(c("fit_base", "screen_check") %in% names(job$calls)))
  expect_true(all(c("MAXITER=0", "SELECTION") %in% job$untranslated$construct))
  expect_match(.u1_msg(job), "SELECTION screen is not run", fixed = TRUE)
  res <- suppressWarnings(render_sim(job, list(D = .p496_data())))
  expect_true(res$ok, info = paste(res$results, collapse = "; "))
  expect_s3_class(res$env$fit, "hzr_evaluation")
  # Control: without MAXITER=0 the same job is screened.
  job <- .p496_job(sub(" MAXITER=0", "", sas, fixed = TRUE))
  expect_true("fit_base" %in% names(job$calls))
})

test_that("a negative MAXITER fits as though it were absent (#496)", {
  # hazpprc.c:23-24: a negative value never reaches the iteration limit, and
  # the binary prints -206.704 for this job with MAXITER=-1, -0.5 or -5.5
  # and without MAXITER alike. hazard(control = list(maxit = -1)) returned
  # the starting values with converged = TRUE.
  rest <- "; EVENT DEAD; TIME TT; PARMS MUE=0.2 THALF=1; EARLY AGE;"
  base <- .p496_job(paste0("PROC HAZARD DATA=D", rest))
  for (m in c(" MAXITER=-1", " MAXITER=-5.5")) {
    job <- .p496_job(paste0("PROC HAZARD DATA=D", m, rest))
    expect_identical(job$calls$fit, base$calls$fit, info = m)
    expect_identical(job$untranslated$construct, trimws(m), info = m)
  }
  expect_identical(NROW(base$untranslated), 0L)
  # A repeated option overwrites the one before it: on the binary,
  # `MAXITER=0 MAXITER=-1` fits (-206.704) and `MAXITER=-1 MAXITER=0`
  # evaluates (-220.995).
  job <- .p496_job(paste0("PROC HAZARD DATA=D MAXITER=0 MAXITER=-1", rest))
  expect_identical(job$calls$fit, base$calls$fit)
  job <- .p496_job(paste0("PROC HAZARD DATA=D MAXITER=-1 MAXITER=0", rest))
  expect_false(identical(job$calls$fit, base$calls$fit))
  expect_true("MAXITER=0" %in% job$untranslated$construct)
})

# --- ICENSOR operand syntax (#495) ------------------------------------------
# ICENSOR is `ICENSOR count = timevar`, two names and nothing else
# (hazard_y.y:115-122), and the ICNS lexer state has no `,` rule
# (hazard_l.l:84, :174-178). Measured on the binary, every shape below exits
# SYNTAX at initprz.c:77 with `PARMS MUC=0.01; CONSTANT AGE;`, and the clean
# `ICENSOR C3 = TL` fits (-635.394). A later `(` clears the flag
# (hazard_l.l:56): with `CONSTANT LOG();` the trailing-comma job fits to
# -609.094, the same value as the clean one. The translation stripped a
# trailing comma and fitted with no warning and no row.
.p495_job <- function(icensor, phase = "CONSTANT AGE;", env = parent.frame()) {
  f <- withr::local_tempfile(fileext = ".sas", .local_envir = env)
  writeLines(paste0("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT; ",
                    "ICENSOR ", icensor, "; PARMS MUC=0.01; ", phase, " );"), f)
  suppressWarnings(hzr_translate_sas(f))
}

test_that("an ICENSOR operand PROC HAZARD cannot parse warns (U1, #495)", {
  for (ic in c("C3=TL,", "C3,=TL", ",C3=TL", "C3=TL,,", "C3=TL AGE",
               "C3 TL", "C3", "C3==TL", "C3=TL,AGE", "C,3=TL",
               # A stray comma outside a macro is met whatever it expands to.
               "C3=&T,", "&C,=TL",
               # A macro call hides nothing outside itself, and a macro after
               # a `(` hides nothing beside it (Copilot on #546).
               "C3=TL, %TRIM(X)", "C3=TL(X,&M)",
               # After a `(` the lexer is in the PROC-line state, where any
               # text sets the flag again (binary: SYNTAX for each).
               "C3=TL(X)", "C3=TL()X", "C3=TL()=", "C3=TL() = 1")) {
    job <- .p495_job(ic)
    expect_false(is.null(.u1_refusal_chunk(job)), info = ic)
    msg <- .u1_msg(job)
    expect_match(msg, "PROC HAZARD does not run this job", fixed = TRUE,
                 info = ic)
    expect_match(msg, "hazard_y.y:115-122", fixed = TRUE, info = ic)
    expect_true(any(startsWith(job$untranslated$construct, "ICENSOR")),
                info = ic)
  }
  # Controls: the grammar's own shape, spaced or not; a macro, which SAS
  # expands before PROC HAZARD reads it; and a `(`, which leaves the ICNS
  # lexer state (the binary fits `C3=TL()` to -635.394, the clean value).
  # `)` is whitespace to the lexer (hazard_l.l:32), and a macro reference
  # joined to a name is one name once SAS resolves it.
  for (ic in c("C3 = TL", "C3=TL", "C3 =TL", "&CNT = TL", "C3=TL()",
               "&&C3 = TL", "C&I = TL&I", "C3 = TL&S",
               # A macro alone after a `(` may expand to nothing, an
               # indirect one included.
               "C3=TL(&M)", "C3=TL(&&M)")) {
    job <- .p495_job(ic)
    expect_null(.u1_refusal_chunk(job), info = ic)
    expect_identical(NROW(job$untranslated), 0L, info = ic)
  }
  # A lone `)` closes the %HAZARD( call, so it is tested in a bare block.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste("PROC HAZARD DATA=D; EVENT DEAD; TIME TT; ICENSOR C3=TL);",
                   "PARMS MUC=0.01; CONSTANT AGE; RUN;"), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  expect_null(.u1_refusal_chunk(job))
  expect_match(paste(deparse(job$calls$fit), collapse = " "), "time_lower",
               fixed = TRUE)
  # The joined reference is carried whole, never cut at the `&` into a
  # different variable (r-reviewer pass 2 on #546).
  txt <- paste(deparse(.p495_job("C3 = TL&S")$calls$fit), collapse = " ")
  expect_match(txt, "`TL&S`", fixed = TRUE)
  txt <- paste(deparse(.p495_job("C&I = TL&I")$calls$fit), collapse = " ")
  expect_match(txt, "`C&I`", fixed = TRUE)
  # A macro that hides the shape entirely leaves no ICENSOR to emit; the
  # job warns that the fit has no interval-censored rows.
  for (ic in c("C3 = %TRIM(TL)", "&ICSTMT")) {
    job <- .p495_job(ic)
    expect_match(.u1_msg(job), "no interval-censored rows", fixed = TRUE,
                 info = ic)
    expect_no_match(paste(deparse(job$calls$fit), collapse = " "),
                    "time_lower", fixed = TRUE)
  }
})

test_that("a stray ICENSOR comma still fits the same model (U1, #495)", {
  e <- new.env()
  utils::data("avc", package = "TemporalHazard", envir = e)
  a <- e$avc[stats::complete.cases(e$avc), ]
  D <- data.frame(TT = a$int_dead, DEAD = a$dead,
                  AGE = as.numeric(scale(a$age)))
  D$C3 <- as.numeric(seq_len(nrow(D)) %% 5 == 0 & D$DEAD == 0)
  D$TL <- ifelse(D$C3 > 0, D$TT * 0.5, 0)
  D$C <- as.numeric(seq_len(nrow(D)) %% 7 == 0 & D$DEAD == 0)
  # The fit takes the names PROC HAZARD's parser reads once its lexer has
  # dropped the errors: the first NAME = NAME. Measured after a clearing `(`
  # (`CONSTANT LOG();`): `C3=TL,AGE` and `C3=TL AGE` fit to -609.094 as
  # `C3 = TL` does, and `C,3=TL` fits to -565.042 as `C = TL` does. Joining
  # names across a comma fitted TLAGE and C3 (r-reviewer on #546).
  fits <- function(ic) {
    res <- suppressWarnings(render_sim(.p495_job(ic), list(D = D)))
    expect_true(res$ok, info = paste(ic, paste(res$results, collapse = "; ")))
    res$env$fit
  }
  clean <- list(C3 = fits("C3 = TL"), C = fits("C = TL"))
  expect_false(identical(clean$C3$fit$theta, clean$C$fit$theta))
  for (cs in list(c("C3=TL,", "C3"), c("C3,=TL", "C3"), c("C3=TL AGE", "C3"),
                  c("C3=TL,AGE", "C3"), c("C,3=TL", "C"), c("C3=TL()", "C3"))) {
    fit <- fits(cs[[1L]])
    expect_identical(fit$fit$theta, clean[[cs[[2L]]]]$fit$theta, info = cs[[1L]])
    # The interval-censored rows are still interval-censored.
    expect_true(any(fit$data$status == 2), info = cs[[1L]])
  }
  # After a later `(` PROC HAZARD fits; the warning says the flag was
  # cleared, not that the job is refused.
  job <- .p495_job("C3=TL,", "CONSTANT LOG();")
  msg <- .u1_msg(job)
  expect_match(msg, "clears its syntax-error flag", fixed = TRUE)
  expect_no_match(msg, "PROC HAZARD does not run this job", fixed = TRUE)
})

# --- ICENSOR fits on PROC HAZARD's objective (#543) --------------------------
# PROC HAZARD accumulates an interval-censored row as
# C3 * log([CF(T) - CF(CT)] / (T - CT)) (setlik.c), which hazard() calls
# objective = "sas". The translation emitted the default interval probability,
# and on the binary's own jobs that moved MUC by up to 21% and the objective
# by up to 291 units. The oracle is the binary over a grid of models,
# interval shares and widths (data-raw/icensor-objective-oracle.R).
# The oracle's data: the same avc-derived frame the generator writes, with
# the degenerate interval bounds of its later rows (see
# data-raw/icensor-objective-oracle.R).
.p543_data <- function(every, width, degenerate) {
  e <- new.env()
  utils::data("avc", package = "TemporalHazard", envir = e)
  a <- e$avc[stats::complete.cases(e$avc), ]
  D <- data.frame(TT = a$int_dead, DEAD = a$dead,
                  AGE = as.numeric(scale(a$age)))
  D$C3 <- as.numeric(seq_len(nrow(D)) %% every == 0 & D$DEAD == 0)
  D$TL <- ifelse(D$C3 > 0, D$TT * (1 - width), 0)
  D$W <- ifelse(seq_len(nrow(D)) %% 3 == 0, 2, 1)
  i <- which(D$C3 > 0)[1:3]
  switch(degenerate,
    none = NULL,
    eq = D$TL[i] <- D$TT[i],
    gt = D$TL[i] <- D$TT[i] * 1.5,
    na = D$TL[i] <- NA,
    neg = D$TL[i] <- -1,
    mixed = D$TL[i] <- c(D$TT[i[1]], D$TT[i[2]] * 1.5, NA))
  D
}

test_that("a translated ICENSOR job reproduces PROC HAZARD's fit (#543)", {
  skip_on_cran()
  oracle <- utils::read.csv(test_path("fixtures", "icensor-objective-oracle.csv"),
                            comment.char = "#", stringsAsFactors = FALSE)
  expect_identical(nrow(oracle), 44L)
  expect_identical(sum(oracle$degenerate != "none"), 20L)
  # Regenerated on a build after ehrlinger/hazard#47 and #57: the
  # all-early-shapes-fixed model (#540) now prints a fit, and the weighted
  # rows carry the WEIGHT likelihood production HAZARD 4.3.0 fits (#840).
  # Every row is compared.
  fitted <- !is.na(oracle$loglik)
  expect_identical(sum(!fitted), 0L)
  expect_identical(sum(oracle$weighted), 10L)
  compared <- 0L
  for (k in which(fitted)) {
    D <- .p543_data(oracle$every[[k]], oracle$width[[k]],
                    oracle$degenerate[[k]])
    expect_identical(sum(D$C3 > 0), oracle$n_interval[[k]])
    info <- paste(oracle$job[[k]], oracle$every[[k]], oracle$width[[k]],
                  oracle$degenerate[[k]])
    f <- withr::local_tempfile(fileext = ".sas")
    writeLines(paste0("%HAZARD( ", oracle$job[[k]], " );"), f)
    job <- suppressWarnings(hzr_translate_sas(f))
    res <- suppressWarnings(render_sim(job, list(D = D)))
    expect_true(res$ok, info = paste(info, paste(res$results, collapse = "; ")))
    fit <- res$env$fit
    expect_identical(fit$spec$objective, "sas", info = info)
    # The listing prints three decimals.
    expect_lt(abs(fit$fit$objective - oracle$loglik[[k]]), 5e-4, label = info)
    th <- fit$fit$theta
    muc <- exp(th[[grep("log_mu$", names(th))[[length(grep("log_mu$",
                                                            names(th)))]]]])
    expect_equal(muc / oracle$muc[[k]], 1, tolerance = 1e-4, info = info)
    if (!is.na(oracle$mue[[k]])) {
      expect_equal(exp(th[[1L]]) / oracle$mue[[k]], 1, tolerance = 1e-4,
                   info = info)
    }
    compared <- compared + 1L
  }
  expect_identical(compared, 44L)
})

test_that("degenerate ICENSOR bounds are resolved as readct.c does, and counted (#543)", {
  # readct.c, on a row with C3 > 0: a missing (:9-11), negative (:12-14) or
  # greater-than-TIME (:15-17) CTIME deletes the row; CTIME == TIME
  # (:18-23) makes it an exact event, C1 = C1 + C3. The status chunk says
  # how many rows each rule touched. Executed, not read.
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT;",
                   "ICENSOR C3 = TL; WEIGHT W; PARMS MUC=0.01;",
                   "CONSTANT AGE; );"), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  status_warning <- function(D) {
    msgs <- character(0)
    env <- new.env(parent = .render_parent())
    env$D <- D
    for (nm in c("data", "status")) {
      withCallingHandlers(eval(job$calls[[nm]], env), warning = function(w) {
        msgs <<- c(msgs, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    }
    list(msgs = msgs, D = env$D)
  }
  D <- .p543_data(5, 0.5, "mixed")
  i <- which(D$C3 > 0)[1:3]
  out <- status_warning(D)
  expect_length(out$msgs, 1L)
  expect_match(out$msgs, ": 1 row with CTIME equal to TIME", fixed = TRUE)
  expect_match(out$msgs, "and 2 rows with CTIME missing", fixed = TRUE)
  expect_match(out$msgs, "readct.c", fixed = TRUE)
  # The recoded row is an exact event, the dropped rows are gone from the
  # fit, and nothing else is.
  expect_identical(out$D$.hzr_status[i[1]], 1)
  expect_identical(out$D$.hzr_keep[i], c(TRUE, FALSE, FALSE))
  expect_identical(sum(!out$D$.hzr_keep), 2L)
  res <- suppressWarnings(render_sim(job, list(D = D)))
  expect_true(res$ok, info = paste(res$results, collapse = "; "))
  expect_identical(length(res$env$fit$data$time), nrow(D) - 2L)
  expect_identical(sum(res$env$fit$data$status == 2), sum(D$C3 > 0) - 3L)
  # The caller's frame keeps its rows even when some are dropped from the
  # fit, and a clean frame warns nothing and keeps every row.
  expect_identical(nrow(res$env$D), nrow(D))
  out <- status_warning(.p543_data(5, 0.5, "none"))
  expect_length(out$msgs, 0L)
  expect_true(all(out$D$.hzr_keep))
  # A missing TIME on an interval row is neither rule: the row is kept for
  # hazard() to reject with its own message (r-reviewer on #543).
  D <- .p543_data(5, 0.5, "none")
  D$TT[which(D$C3 > 0)[1]] <- NA
  out <- status_warning(D)
  expect_length(out$msgs, 0L)
  expect_true(all(out$D$.hzr_keep))
  # The corpus oracle can still read an ICENSOR job's chunks.
  expect_true(is.list(sas_synth_data(job)))
})

test_that("the translated document says the ICENSOR objective is not a log-likelihood (#543)", {
  f <- withr::local_tempfile(fileext = ".sas")
  writeLines(paste("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT;",
                   "ICENSOR C3 = TL; PARMS MUC=0.01; CONSTANT AGE; );"), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  expect_match(paste(deparse(job$calls$fit), collapse = " "),
               'objective = "sas"', fixed = TRUE)
  expect_match(job$notes$fit$title, "not a log-likelihood", fixed = TRUE)
  out <- withr::local_tempdir()
  suppressWarnings(hzr_translate_sas(f, out_dir = out))
  qmd <- readLines(list.files(out, pattern = "[.]qmd$", full.names = TRUE)[[1L]])
  expect_true(any(grepl("not a log-likelihood", qmd, fixed = TRUE)))
  # A SELECTION job's note goes on its base fit, the chunk that calls
  # hazard(); the screen's own note stays on the screen.
  writeLines(paste("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT;",
                   "ICENSOR C3 = TL; PARMS MUC=0.01; SELECTION SLE=0.5;",
                   "CONSTANT AGE, LOG; );"), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  expect_match(job$notes$fit_base$title, "not a log-likelihood", fixed = TRUE)
  expect_match(job$notes$fit$title, "SELECTION", fixed = TRUE)
  # Controls: without ICENSOR there is no note and no objective argument.
  writeLines(paste("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT;",
                   "PARMS MUC=0.01; CONSTANT AGE; );"), f)
  job <- suppressWarnings(hzr_translate_sas(f))
  expect_null(job$notes$fit)
  expect_no_match(paste(deparse(job$calls$fit), collapse = " "), "objective",
                  fixed = TRUE)
})

# --- A macro does not fill an empty phase item (#479) ------------------------
# phasevaropts needs an item on each side of every `,` (hazard_y.y:206-207).
# A macro reference can hide what an item IS, not whether a comma has an item
# beside it, so `EARLY , &X;` has an empty leading item whatever &X expands
# to. Measured on the binary with the macro-free forms: `EARLY , AGE;`,
# `EARLY AGE,, SEX;` and `EARLY AGE, ;` each exit SYNTAX at initprz.c:77,
# and `EARLY AGE;` fits (-206.704). The translation exempted the whole
# statement when any item was a macro, so these fitted with no warning and no
# row.
test_that("a macro does not exempt an empty phase item (#479)", {
  job_for <- function(ph, env = parent.frame()) {
    f <- withr::local_tempfile(fileext = ".sas", .local_envir = env)
    writeLines(paste("%HAZARD( PROC HAZARD DATA=D; EVENT DEAD; TIME TT;",
                     "PARMS MUE=0.2 THALF=1 MUC=0.01;", ph, ");"), f)
    suppressWarnings(hzr_translate_sas(f))
  }
  for (ph in c("EARLY , &X;", "EARLY SEX,, &X;", "EARLY &X, ;",
               "EARLY &X,,AGE;", "CONSTANT SEX,, &X;", "EARLY , %X;",
               "EARLY , %F(A,B);")) {
    job <- job_for(ph)
    expect_false(is.null(.u1_refusal_chunk(job)), info = ph)
    expect_match(.u1_msg(job), "hazard_y.y:206-207", fixed = TRUE, info = ph)
    expect_true(any(grepl(",", job$untranslated$construct, fixed = TRUE) &
                      grepl("206-207", job$untranslated$reason, fixed = TRUE)),
                info = ph)
  }
  # Controls: a macro item, alone or beside a variable, is a whole item, and
  # a macro call's own arguments, empty ones included, are the macro's.
  for (ph in c("EARLY &X;", "EARLY AGE, &X;", "EARLY &X, AGE;",
               "EARLY %F(A,B);", "EARLY %F(A,,B);", "EARLY %F(A, ,B), &X;")) {
    job <- job_for(ph)
    expect_null(.u1_refusal_chunk(job), info = ph)
    expect_false(any(grepl("206-207", job$untranslated$reason, fixed = TRUE)),
                 info = ph)
  }
  # A macro call's arguments may hold their own parentheses; the call still
  # ends at its matching `)`, so its empty argument is not a phase item.
  # A call whose name comes from a macro variable (`%&M(...)`, which SAS
  # rescans to `%F(...)`) is a macro call too (Copilot, #559).
  for (ph in c("EARLY %F(A,(B),,C);", "EARLY %F(A,,(B));",
               "EARLY %F(%G(A,,B),C);", "EARLY %&M(A,,B);",
               "EARLY %F&N(A,,B);", "EARLY %&M.X(A,,B);",
               "EARLY %STR&X(A,,B);", "EARLY %STR (A, B);")) {
    job <- job_for(ph)
    expect_false(any(grepl("206-207", job$untranslated$reason, fixed = TRUE)),
                 info = ph)
  }
  # A quoting function is not a user macro: PROC HAZARD reads its argument
  # as text, so `%STR(A,,B)` reaches the parser as `A,,B` and fails there.
  for (ph in c("EARLY %STR(A,,B);", "EARLY %NRSTR(A,,B);",
               "EARLY A, %STR(,) B;", "EARLY %BQUOTE(A,,B);",
               "EARLY , %&M(A,B);")) {
    job <- job_for(ph)
    expect_true(any(grepl("206-207", job$untranslated$reason, fixed = TRUE)),
                info = ph)
  }
  expect_false(any(grepl("206-207", job_for("EARLY %STR(A,B);")$untranslated$reason,
                         fixed = TRUE)))
  # A later `(` clears the flag, and the warning says so (#461).
  expect_match(.u1_msg(job_for("EARLY , &X; LATE LOG();")),
               "clears its syntax-error flag", fixed = TRUE)
})

test_that("INHAZ= finds an OUTHAZ= spelled with WORK., either way (#688)", {
  resolved <- function(outhaz, inhaz) {
    f <- tempfile(fileext = ".sas")
    on.exit(unlink(f))
    writeLines(c(
      sprintf(paste("%%HAZARD(PROC HAZARD DATA=AVCS OUTHAZ=%s; TIME INT_DEAD;",
                    "EVENT DEAD; PARMS MUE=0.3 THALF=0.2 NU=1 M=1 FIXTHALF FIXNU FIXM;);"),
              outhaz),
      sprintf("%%HAZPRED(PROC HAZPRED DATA=P INHAZ=%s OUT=P; TIME MONTHS; );", inhaz)
    ), f)
    suppressWarnings(hzr_translate_sas(f))$inhaz_resolved
  }
  expect_true(resolved("OA", "OA"))
  expect_true(resolved("WORK.OA", "OA"))
  expect_true(resolved("OA", "WORK.OA"))
  # Another libref names another dataset.
  expect_false(resolved("EX.OA", "OA"))
})
