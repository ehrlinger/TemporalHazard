# SAS parity test for FRACTIONAL (non-integer) observation weights.
# Roadmap 7a / FIXTURE-GAP-LIST B5: confirm SAS PROC HAZARD's WEIGHT
# statement matches hazard(weights = ...) for non-integer weights.
#
# The committed fixtures are HAZARD source builds 4.4.6, whose WEIGHT
# likelihood multiplied the event rows' exposure as well as their log
# hazard: that is case weights, ifelse(dead == 0, 1, ipw), and it is what
# these tests check `weights` against. Production 4.3.0, and the source
# after ehrlinger/hazard#57, multiply the log hazard only; that is
# `event_weights` (#840), checked against 4.3.0's figures at the end of the
# AVC block. Passing ipw straight through `weights` weights the censored
# rows too, a third model whenever ipw is not 1 on them, as it is not in
# avc-weighted.csv.
#
# R-side correctness is already proven without SAS by the additive-split
# and linear-scaling invariants in test-weights.R.  This test adds the
# external SAS confirmation. The fixture is committed (HAZARD 4.4.6, #803),
# so unlike the other parity tests a missing fixture fails rather than skips.
#
# To recapture: run the SAS template in
#   inst/extdata/weights-fixtures/payload/avc-weighted.sas  (via run.sh)
# then convert the listing with
#   source("inst/extdata/weights-fixtures/parse-weighted-lst.R")
# which writes inst/fixtures/weighted-avc-fractional.rds.

# The fixture is committed (#803), so a missing one is a packaging fault,
# not an optional capture: fail rather than turn every parity check into a
# green skip.
.weighted_parity_fixture <- function(name = "avc-fractional") {
  fix <- .hzr_load_weighted_fixture(name) # nolint: object_usage_linter.
  if (is.null(fix)) {
    stop("weighted-", name, ".rds is not installed; it is committed under inst/fixtures/",
         call. = FALSE)
  }
  fix
}

.weighted_parity_tolerance <- list(
  logLik      = 0.5,    # absolute
  coefficient = 0.02    # relative; covariate betas for shared phases
)

# Re-fit the exact SAS specification in R: two-phase early-CDF + constant,
# AGE in both phases, fractional IPW weights, conservation of events on.
# Uses the identical committed avc-weighted.csv that the SAS run imports.
.weighted_parity_run <- function() {
  csv <- system.file("extdata", "weights-fixtures", "payload",
                     "avc-weighted.csv", package = "TemporalHazard")
  if (!nzchar(csv) || !file.exists(csv)) {
    stop("avc-weighted.csv payload not found", call. = FALSE)
  }
  d <- utils::read.csv(csv, stringsAsFactors = FALSE)
  d <- d[stats::complete.cases(d[, c("int_dead", "dead", "age", "ipw")]), ]

  # Multiphase fits with n_starts > 1 perturb the initial values from the
  # ambient RNG.  Seed locally and restore the stream on exit so the test is
  # reproducible and does not leak RNG state into later tests (mirrors
  # test-stepwise-parity.R).
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  } else {
    on.exit(suppressWarnings(rm(".Random.seed", envir = globalenv())),
            add = TRUE)
  }
  set.seed(20260611L)
  suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = d, dist = "multiphase",
    phases = list(
      early    = hzr_phase("cdf", t_half = 0.1512095, nu = 1.438652, m = 1,
                           fixed = "shapes", formula = ~ age),
      constant = hzr_phase("constant", formula = ~ age)),
    weights = ifelse(d$dead == 0, 1, d$ipw), fit = TRUE,
    control = list(n_starts = 3L, maxit = 500L, conserve = TRUE)))
}


test_that("AVC fractional-weight fit: R covariate estimates match SAS", {
  skip_on_cran()
  fix <- .weighted_parity_fixture()

  r_fit  <- .weighted_parity_run()
  r_coef <- coef(r_fit)

  # SAS covariate rows (exclude the intercepts E0 / C0); map each to R's
  # "phase.variable" coefficient name (e.g. "early.age").
  sas <- fix$final$coef
  sas_cov <- sas[!sas$variable %in% c("e0", "c0"), ]

  for (i in seq_len(nrow(sas_cov))) {
    nm <- paste0(sas_cov$phase[i], ".", sas_cov$variable[i])
    expect_true(nm %in% names(r_coef),
                label = paste0("R model has coefficient ", nm))
    expect_equal(unname(r_coef[[nm]]), sas_cov$estimate[i],
                 tolerance = .weighted_parity_tolerance$coefficient,
                 label = paste0(nm, " (R ", round(r_coef[[nm]], 5),
                                " vs SAS ", sas_cov$estimate[i], ")"))
  }
})

test_that("AVC fractional-weight fit: R log-likelihood matches SAS", {
  skip_on_cran()
  fix <- .weighted_parity_fixture()

  r_fit <- .weighted_parity_run()
  expect_equal(r_fit$fit$objective, fix$final$logLik,
               tolerance = .weighted_parity_tolerance$logLik,
               label = paste0("R logLik (", round(r_fit$fit$objective, 3),
                              ") vs SAS logLik (", fix$final$logLik, ")"))
})


# The fixture is HAZARD C-Version 4.4.6, built from ehrlinger/hazard, and R
# reproduces its listing to the printed digits (#803). The tolerances above
# are loose enough to pass a different model; this one is not. The 4.3.0
# binary deployed on lri fits another likelihood (log-likelihood -180.407,
# early AGE -0.00229) and fails every check here. The fit starts from
# hazard()'s defaults: the shapes are fixed by the SAS job, and mu and the
# AGE coefficients are not given.
test_that("AVC fractional-weight fit: R reproduces the HAZARD 4.4.6 listing from default starts", {
  skip_on_cran()
  fix <- .weighted_parity_fixture()
  expect_equal(fix$meta$hazard_c_version, "4.4.6")

  r_fit <- .weighted_parity_run()
  f <- r_fit$fit
  expect_true(f$converged)
  # Half a unit in the listing's third decimal.
  expect_lt(abs(f$objective - fix$final$logLik), 5e-4)

  sas <- fix$final$coef
  nm <- paste0(sas$phase, ".", ifelse(sas$variable %in% c("e0", "c0"), "log_mu", sas$variable))
  expect_equal(nm, c("early.log_mu", "early.age", "constant.log_mu", "constant.age"))
  est <- f$theta[nm]
  se <- sqrt(diag(stats::vcov(r_fit)))[nm]
  # A thousandth of a standard error, and 2e-3 relative on the standard
  # errors, as in test-repeated-events-parity.R.
  expect_lt(max(abs(est - sas$estimate) / sas$std_error), 1e-3)
  expect_lt(max(abs(se / sas$std_error - 1)), 2e-3)
})

# Both payloads, run by a HAZARD build of ehrlinger/hazard d6e7084, which has
# #57's WEIGHT likelihood: the event's log hazard only, that of production
# C-Version 4.3.0 (data-raw/weighted-event-oracle.R). R fits it with
# event_weights. On the AVC job production 4.3.0 itself printed -180.407 and
# early AGE -0.00229, which the build reproduces.
.weighted_event_oracle <- function() {
  tab <- utils::read.csv(testthat::test_path("fixtures",
                                             "weighted-event-oracle.csv"),
                         comment.char = "#", stringsAsFactors = FALSE)
  stopifnot(nrow(tab) == 8L)
  tab$name <- paste0(tolower(tab$phase), ".",
                     ifelse(tab$parameter %in% c("E0", "C0"), "log_mu",
                            tolower(tab$parameter)))
  tab
}

.weighted_event_fit <- function(job) {
  pay <- function(f) {
    system.file("extdata", "weights-fixtures", "payload", f,
                package = "TemporalHazard")
  }
  withr::local_seed(20260611L)
  if (job == "avc-weighted") {
    d <- utils::read.csv(pay("avc-weighted.csv"), stringsAsFactors = FALSE)
    d <- d[stats::complete.cases(d[, c("int_dead", "dead", "age", "ipw")]), ]
    suppressWarnings(hazard(
      survival::Surv(int_dead, dead) ~ 1, data = d, dist = "multiphase",
      phases = list(
        early    = hzr_phase("cdf", t_half = 0.1512095, nu = 1.438652, m = 1,
                             fixed = "shapes", formula = ~ age),
        constant = hzr_phase("constant", formula = ~ age)),
      event_weights = ifelse(d$dead == 0, 1, d$ipw), fit = TRUE,
      control = list(n_starts = 3L, maxit = 500L, conserve = TRUE)))
  } else {
    d <- utils::read.csv(pay("repeat-weighted.csv"), stringsAsFactors = FALSE)
    suppressWarnings(hazard(
      survival::Surv(start, stop, ev) ~ 1, data = d, dist = "multiphase",
      phases = list(
        early    = hzr_phase("cdf", t_half = 0.1512095, nu = 1.438652, m = 1,
                             fixed = "shapes", formula = ~ x),
        constant = hzr_phase("constant", formula = ~ x)),
      event_weights = ifelse(d$ev > 0, d$wt, 1), fit = TRUE,
      control = list(conserve = TRUE)))
  }
}

test_that("event_weights reproduce HAZARD after #57 on both weighted payloads", {
  skip_on_cran()
  tab <- .weighted_event_oracle()
  for (job in c("avc-weighted", "repeat-weighted")) {
    ref <- tab[tab$job == job, ]
    f <- .weighted_event_fit(job)
    expect_true(f$fit$converged, label = job)
    # Half a unit in the listing's third decimal.
    expect_lt(abs(f$fit$objective - ref$loglik[[1L]]), 5e-4)
    est <- f$fit$theta[ref$name]
    expect_false(anyNA(est), label = paste(job, "names"))
    se <- sqrt(diag(stats::vcov(f)))[ref$name]
    expect_lt(max(abs(est - ref$estimate) / ref$std_error), 1e-3)
    expect_lt(max(abs(se / ref$std_error - 1)), 2e-3)
  }
  # Production 4.3.0's own AVC figures, and the 4.4.6 fixture's different
  # likelihood, so the oracle cannot pass by luck.
  avc <- tab[tab$job == "avc-weighted", ]
  expect_equal(avc$loglik[[1L]], -180.407)
  expect_equal(round(avc$estimate[avc$name == "early.age"], 5), -0.00229)
  expect_gt(abs(avc$loglik[[1L]] -
                  .weighted_parity_fixture()$final$logLik), 1)
})

# Weights with repeated events (#804). The payload is simulated
# counting-process data: one row per interval (start, stop] between a
# subject's events, entered with LCENSOR START, so every row subtracts
# H(start). WEIGHT multiplies the event rows only, as above. Captured from
# HAZARD C-Version 4.4.6; the fit starts from hazard()'s defaults.
test_that("Repeated-events fractional-weight fit: R reproduces the HAZARD 4.4.6 listing", {
  skip_on_cran()
  fix <- .weighted_parity_fixture("repeat-fractional")
  expect_equal(fix$meta$hazard_c_version, "4.4.6")

  csv <- system.file("extdata", "weights-fixtures", "payload",
                     "repeat-weighted.csv", package = "TemporalHazard")
  if (!nzchar(csv)) stop("repeat-weighted.csv payload not found", call. = FALSE)
  d <- utils::read.csv(csv, stringsAsFactors = FALSE)
  r_fit <- suppressWarnings(hazard(
    survival::Surv(start, stop, ev) ~ 1, data = d, dist = "multiphase",
    phases = list(
      early    = hzr_phase("cdf", t_half = 0.1512095, nu = 1.438652, m = 1,
                           fixed = "shapes", formula = ~ x),
      constant = hzr_phase("constant", formula = ~ x)),
    weights = ifelse(d$ev > 0, d$wt, 1), fit = TRUE,
    control = list(conserve = TRUE)))

  # Row coverage, against the listing's Initial Summary: 682 rows, 382
  # events, 300 right-censored, 382 with an entry time above 0.
  rd <- r_fit$data
  expect_equal(length(rd$time), 682L)
  expect_equal(sum(rd$status == 1), 382L)
  expect_equal(sum(rd$status == 0), 300L)
  expect_equal(sum(rd$time_lower > 0), 382L)

  f <- r_fit$fit
  expect_true(f$converged)
  expect_lt(abs(f$objective - fix$final$logLik), 5e-4)
  sas <- fix$final$coef
  nm <- paste0(sas$phase, ".", ifelse(sas$variable %in% c("e0", "c0"), "log_mu", sas$variable))
  expect_equal(nm, c("early.log_mu", "early.x", "constant.log_mu", "constant.x"))
  est <- f$theta[nm]
  se <- sqrt(diag(stats::vcov(r_fit)))[nm]
  expect_lt(max(abs(est - sas$estimate) / sas$std_error), 1e-3)
  expect_lt(max(abs(se / sas$std_error - 1)), 2e-3)
})

# Sanity: the loader/validator work on a synthetic fixture (no SAS output
# required).  Mirrors the stepwise fixture-validator tests.
test_that("weighted fixture validator rejects malformed input", {
  bad <- list(meta = list(dataset = "avc"), final = list(logLik = -100))
  expect_error(
    TemporalHazard:::.hzr_validate_weighted_fixture(bad),
    "Invalid weighted parity fixture"
  )
})

test_that("weighted fixture validator accepts a well-formed skeleton", {
  ok <- list(
    meta = list(
      dataset = "avc", dist = "multiphase", weight_var = "ipw",
      weight_kind = "fractional", sas_version = "9.4",
      captured_on = "2026-06-11", proc_hazard = "PROC HAZARD ... WEIGHT IPW"
    ),
    final = list(
      coef = data.frame(
        variable = c("e0", "age", "c0", "age"),
        phase    = c("early", "early", "constant", "constant"),
        estimate = c(-0.97, -0.008, -7.88, 0.0018),
        stringsAsFactors = FALSE
      ),
      logLik = -175.5
    )
  )
  expect_silent(TemporalHazard:::.hzr_validate_weighted_fixture(ok))
})
