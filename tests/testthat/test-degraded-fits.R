# The record on real fits (#242). Every test asserts a guard first -- that the
# fit really is in the state the record is about -- and that no entry fell
# back to "cause not recorded", which exists for paths the reasons miss and
# which no path this package knows about should reach.

weib_data <- function(n = 80) {
  set.seed(7)
  data.frame(t = stats::rweibull(n, 1.4, 3), d = rep(1L, n))
}

# Copied from test-coe-applied.R's coe_fit(): explicit starts, n_starts = 1.
mp_fit <- function(status_pattern, conserve = TRUE, quiet = TRUE) {
  set.seed(42)
  n <- 60
  time <- stats::rexp(n, 0.2) + 0.05
  status <- rep(status_pattern, length.out = n)
  args <- list(time = time, status = status)
  if (any(status == 2)) {
    args$time_lower <- time
    args$time_upper <- ifelse(status == 2, time * 1.5, time)
  }
  run <- function() {
    do.call(hazard, c(args, list(
      phases = list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                    const = hzr_phase("constant")),
      dist = "multiphase", fit = TRUE,
      control = list(conserve = conserve, n_starts = 1)
    )))
  }
  if (quiet) suppressWarnings(run()) else run()
}

test_that("a clean fit records nothing", {
  fit <- hazard(survival::Surv(t, d) ~ 1, data = weib_data(), dist = "weibull",
                fit = TRUE, theta = c(mu = 1, nu = 1))
  expect_true(is.matrix(fit$fit$vcov))             # guard: SEs exist
  expect_null(fit$fit$weak)                        # guard: examined, clean
  expect_identical(fit$degraded, character(0))
  expect_length(fit$degraded_causes, 0L)
})

test_that("an unfitted object records that it was not fitted, and why", {
  dat <- weib_data()
  fit0 <- hazard(time = dat$t, status = dat$d, dist = "weibull", fit = FALSE)
  expect_identical(fit0$degraded,
    # boundary_check joins the list for the same reason the others are on
    # it: an unfitted object has no fitted phase parameters to examine, so
    # the check genuinely did not run and says so (#444).
                     c("fitting", "standard_errors", "weak_direction_check",
                       "boundary_check"))
  expect_identical(fit0$degraded_causes[["fitting"]],
                   "not requested (fit = FALSE)")
  expect_false("cause not recorded" %in% fit0$degraded_causes)
})

test_that("CoE switched off by the user is listed as not requested", {
  skip_on_cran()
  fit <- mp_fit(c(1, 0), conserve = FALSE)
  expect_false(fit$spec$control$conserve_applied)  # guard
  # #735: the limit layer restarts this fixture; a change in that fails here.
  expect_limit(fit, "restarted", "span")
  expect_identical(fit$degraded_causes[["conservation_of_events"]],
                   "not requested (conserve = FALSE)")
  expect_false("cause not recorded" %in% fit$degraded_causes)
})

test_that("interval rows no longer disable CoE, so the record names no cause (#750)", {
  skip_on_cran()
  fit <- mp_fit(c(1, 0, 2))
  expect_false(is.null(fit$fit$theta))             # guard: the fit ran
  expect_true(any(fit$data$status == 2))           # guard: interval rows exist
  expect_true(fit$spec$control$conserve_applied)
  expect_false("conservation_of_events" %in% names(fit$degraded_causes))
  expect_false("cause not recorded" %in% fit$degraded_causes)
})

test_that("no analytic Hessian and no numDeriv: SEs and the weak check are listed", {
  skip_on_cran()
  # Interval rows make the analytic multiphase Hessian decline by design, so
  # the fit needs numDeriv; mocked absent, no Hessian exists at all.
  # conserve = FALSE: since #750 interval rows are conserved, and the
  # conserved fit's variance path records its own cause.
  local_mocked_bindings(.hzr_numderiv_available = function() FALSE)
  fit <- mp_fit(c(1, 0, 2), conserve = FALSE)
  expect_false(is.matrix(fit$fit$vcov))            # guard: SEs really were lost
  expect_identical(
    fit$degraded_causes[c("standard_errors", "weak_direction_check")],
    c(standard_errors = "numDeriv not installed and no analytic Hessian",
      weak_direction_check = "standard errors unavailable"))
  expect_false("cause not recorded" %in% fit$degraded_causes)
})

test_that("summary() carries the record", {
  dat <- weib_data()
  fit0 <- hazard(time = dat$t, status = dat$d, dist = "weibull", fit = FALSE)
  s <- summary(fit0)
  expect_identical(s$degraded, fit0$degraded)
  expect_identical(s$degraded_causes, fit0$degraded_causes)
})

test_that("a failed full-information recompute under CoE is recorded", {
  skip_on_cran()
  # With the analytic Hessian declining and numDeriv absent, both the fit's
  # own vcov and the CoE recompute have no Hessian to work from.
  local_mocked_bindings(
    .hzr_hessian_multiphase = function(...) NULL,
    .hzr_numderiv_available = function() FALSE
  )
  fit <- mp_fit(c(1, 0))
  expect_true(fit$spec$control$conserve_applied)   # guard: the recompute ran
  expect_identical(fit$degraded_causes[["conserved_phase_variance"]],
                   "numDeriv not installed")
  expect_false("cause not recorded" %in% fit$degraded_causes)
})

test_that("a failed CoE recompute reports no SEs, not the search-only ones", {
  skip_on_cran()
  # #652. The search-only vcov holds the conserved log_mu fixed and was taken
  # at its start, so its SEs can be wrong in either direction; on avc one was
  # 0.17 of its full-information value. Fail only the recompute's inversion, which is the
  # one over every estimated parameter: the search's has one fewer.
  ok <- mp_fit(c(1, 0))
  expect_true(ok$spec$control$conserve_applied)    # guard: the recompute ran
  expect_true(is.matrix(ok$fit$vcov))              # guard: it succeeds unmocked
  n_full <- sum(!ok$fit$fixed_mask)
  real_solve <- .hzr_safe_solve
  n_failed <- 0L
  local_mocked_bindings(.hzr_safe_solve = function(H, ...) {
    if (nrow(H) != n_full) return(real_solve(H, ...))
    n_failed <<- n_failed + 1L
    list(vcov = NA, rcond = NA_real_, pd = NA, reason = "Hessian not invertible")
  })
  w <- character(0)
  fit <- withCallingHandlers(mp_fit(c(1, 0), quiet = FALSE), warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  # guard: only the recompute fails. Its unusable Hessian triggers the limit
  # layer (#734), whose grid refits recompute too and fail the same way, so
  # none is clean and the original is kept.
  expect_identical(fit$fit$limit$outcome, "kept")
  # At least once a fit: the second search may ask too, before it moves (#589).
  expect_gte(n_failed, 1L + nrow(fit$fit$limit$grid))
  expect_true(any(grepl("no standard errors are reported", w, fixed = TRUE)))
  expect_false(is.matrix(fit$fit$vcov))
  # Nothing describing the search's Hessian survives beside it: a finite rcond
  # would let the weak-direction check read "examined, nothing found".
  expect_true(is.na(fit$fit$rcond))
  expect_true(is.na(fit$fit$pd))
  expect_true("weak_direction_check" %in% fit$degraded)
  # The conserved log_mu is estimated, as after a successful recompute, so
  # AIC counts the same parameters either way.
  expect_identical(fit$fit$fixed_mask, ok$fit$fixed_mask)
  expect_identical(fit$fit$theta, ok$fit$theta)    # estimates are unaffected
  expect_match(fit$degraded_causes[["standard_errors"]],
               "Conservation-of-Events full-information variance")
  expect_identical(fit$degraded_causes[["conserved_phase_variance"]],
                   "Hessian not invertible")
  expect_false("cause not recorded" %in% fit$degraded_causes)
})

outhaz_fixture <- function() {
  system.file("extdata", "outhaz-fixture.rds", package = "TemporalHazard")
}

test_that("an imported SAS fit records that R did not fit or examine it", {
  obj <- .hzr_outhaz_to_spec(hzr_read_outhaz(outhaz_fixture()), need_vcov = TRUE)
  expect_true(is.matrix(obj$fit$vcov))             # guard: covariance was read
  expect_identical(
    obj$degraded_causes,
    c(fitting = "imported from SAS output; not fitted in R",
    # boundary_check joins for the same reason as the others: an imported fit
    # was never run through R's post-fit checks, so "never examined" stays
    # distinguishable from "examined, nothing found" (#444).
      weak_direction_check = "imported from SAS output; no R Hessian",
      boundary_check = "imported from SAS output; no fitted phases to examine"))
})

test_that("an import read without its covariance also lists standard errors", {
  obj <- .hzr_outhaz_to_spec(hzr_read_outhaz(outhaz_fixture()), need_vcov = FALSE)
  expect_false(is.matrix(obj$fit$vcov))            # guard
  expect_identical(obj$degraded,
                   c("fitting", "standard_errors", "weak_direction_check",
                   "boundary_check"))
  expect_identical(obj$degraded_causes[["standard_errors"]],
                   "covariance not imported")
})

# .hzr_safe_solve() masks a non-positive variance to NA and still returns a
# matrix. These mocks reproduce that on real fits by masking row/column 1 of
# every covariance it returns.
mask_first_variance <- function() {
  real <- .hzr_safe_solve
  function(H, tol = .hzr_rcond_tol) {
    out <- real(H, tol)
    if (is.matrix(out$vcov)) {
      out$vcov[1, ] <- NA_real_
      out$vcov[, 1] <- NA_real_
    }
    out
  }
}

test_that("a masked variance in an existing matrix is listed, naming the parameter", {
  local_mocked_bindings(.hzr_safe_solve = mask_first_variance())
  fit <- hazard(survival::Surv(t, d) ~ 1, data = weib_data(), dist = "weibull",
                fit = TRUE, theta = c(mu = 1, nu = 1))
  expect_true(is.matrix(fit$fit$vcov))             # guard: a matrix, not NA
  cause <- fit$degraded_causes[["standard_errors"]]
  expect_match(cause, "^no finite positive variance for: ")
  # The named parameter is the one the coefficient table shows without an SE.
  named <- sub("^no finite positive variance for: ", "", cause)
  coefs <- summary(fit)$coefficients
  expect_true(is.na(coefs[named, "std_error"]))
  expect_identical(sum(is.na(coefs$std_error)), 1L)
})

test_that("under CoE, a recompute that masks a variance is not reported as none", {
  skip_on_cran()
  local_mocked_bindings(.hzr_safe_solve = mask_first_variance())
  fit <- mp_fit(c(1, 0))
  expect_true(fit$spec$control$conserve_applied)   # guard: the recompute ran
  expect_true(is.matrix(fit$fit$vcov))             # guard: it returned a matrix
  expect_false("conserved_phase_variance" %in% fit$degraded)   # it "succeeded"
  expect_match(fit$degraded_causes[["standard_errors"]],
               "^no finite positive variance for: ")
  expect_false("cause not recorded" %in% fit$degraded_causes)
})

test_that("a recompute Hessian that will not invert names why", {
  skip_on_cran()
  # A non-finite Hessian reaches the recompute as a matrix, so the cause must
  # come from .hzr_safe_solve()'s reason, not from the no-Hessian branch.
  local_mocked_bindings(
    .hzr_hessian_multiphase = function(theta, ...) {
      matrix(NaN, length(theta), length(theta))
    }
  )
  fit <- mp_fit(c(1, 0))
  expect_true(fit$spec$control$conserve_applied)   # guard: the recompute ran
  expect_identical(fit$degraded_causes[["conserved_phase_variance"]],
                   "Hessian has non-finite entries")
  expect_false("cause not recorded" %in% fit$degraded_causes)
})

test_that("a missing numDeriv warns once per fit, not once per start (#688)", {
  skip_on_cran()
  local_mocked_bindings(
    .hzr_hessian_multiphase = function(...) NULL,
    .hzr_numderiv_available = function() FALSE
  )
  dat <- weib_data()
  msgs <- character()
  fit <- withCallingHandlers(
    hazard(time = dat$t, status = dat$d, dist = "multiphase",
           phases = list(hzr_phase("cdf", t_half = 1, nu = 1, m = 1, fixed = "shapes"),
                         hzr_phase("constant")),
           fit = TRUE, control = list(n_starts = 3, conserve = FALSE)),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(nrow(fit$fit$starts), 3L) # the premise: three starts ran
  expect_identical(sum(grepl("fallback is not installed", msgs, fixed = TRUE)), 1L)
})
