# Conservation of Events: recording whether it was actually applied (#146),
# and conserving interval- and left-censored rows as C HAZARD does (#750).
#
# Before #750 CoE was disabled whenever any status fell outside {0, 1}, and
# #146 made that recorded: a caller who passed control = list(conserve = TRUE)
# got a fit carrying conserve = TRUE over a computation that did not run.
# ICENSOR appears on 42-74 blocks per production study, so it fired
# constantly. HAZARD conserves ICENSOR rows (setcoe_obs_loop.c: each C3 row
# is one weighted event, its cumulative hazard taken at the upper bound
# TIME), and so does this package now.

# Explicit starts rather than hzr_phase("cdf")'s defaults: the default start
# does not survive left-censored rows on this fixture ("t_half must be a
# positive scalar" out of the optimizer), which is unrelated to CoE and would
# make the -1 case below fail for the wrong reason. Explicit starts with
# n_starts = 1 is also the house preference -- it removes the optimizer path
# from what the test depends on.
coe_fit <- function(status_pattern, conserve = TRUE,
                    phases = list(
                      early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                      const = hzr_phase("constant")
                    )) {
  set.seed(42)
  n <- 60
  time <- stats::rexp(n, 0.2) + 0.05
  status <- rep(status_pattern, length.out = n)

  # Interval rows (status 2) need bounds; left-censored rows (-1) take their
  # upper bound from `time` and must NOT be given interval-style bounds, or
  # the fit walks onto an invalid shape. Supply the bounds only where the
  # fixture actually has interval rows.
  args <- list(time = time, status = status)
  if (any(status == 2)) {
    args$time_lower <- time
    args$time_upper <- ifelse(status == 2, time * 1.5, time)
  }

  # fit = TRUE is required: hazard() defaults to FALSE, and an unfitted object
  # never reaches the optimizer, so every assertion below would be about a
  # model that was never run. (The test proposed in #146 omitted it, and would
  # have passed against a model that never ran.)
  suppressWarnings(do.call(hazard, c(args, list(
    phases = phases, dist = "multiphase", fit = TRUE,
    control = list(conserve = conserve, n_starts = 1)
  ))))
}

test_that("CoE is applied, and says so, when interval rows are present (#750)", {
  skip_on_cran()
  fit <- coe_fit(c(1, 0, 2))
  # Guard the guard: assert the fit actually ran, or the assertions below are
  # about an unfitted object where every field is absent.
  expect_false(is.null(fit$fit$theta))
  expect_true(any(fit$data$status == 2))
  expect_true(fit$spec$control$conserve)         # what was asked for
  expect_true(fit$spec$control$conserve_applied) # what happened
  expect_true(is.na(fit$spec$control$conserve_disabled_reason))
})

test_that("CoE is applied, and says so, on exact + right-censored data", {
  skip_on_cran()
  # The column has to vary or it reports nothing. Same fixture, same request,
  # only the censoring differs.
  fit <- coe_fit(c(1, 0))
  expect_false(is.null(fit$fit$theta))
  expect_true(fit$spec$control$conserve_applied)
  expect_true(is.na(fit$spec$control$conserve_disabled_reason))
})

test_that("left-censored rows are conserved too, not only interval ones (#750)", {
  skip_on_cran()
  # status -1 is left-censored in this package's coding: an interval from 0,
  # which HAZARD writes as a C3 row with CTIME = 0.
  fit <- coe_fit(c(1, 0, -1))
  expect_false(is.null(fit$fit$theta))
  expect_true(any(fit$data$status == -1))
  expect_true(fit$spec$control$conserve_applied)
  expect_true(is.na(fit$spec$control$conserve_disabled_reason))
})

# The identity C HAZARD conserves, at the returned coefficients: weighted
# events, counting each interval or left-censored row as one, against the
# weighted H(exit) - H(entry), where an interval row exits at its upper bound
# and has no entry. `at = "lower"` evaluates interval rows at their lower
# bound instead, the alternative the test must be able to tell apart.
coe_identity <- function(fit, at = c("upper", "lower")) {
  at <- match.arg(at)
  d <- fit$data
  w <- if (is.null(d$weights)) rep(1, length(d$time)) else d$weights
  exit <- d$time
  bounded <- d$status %in% c(-1, 2)
  if (at == "upper") exit[bounded] <- d$time_upper[bounded]
  H <- function(t) {
    TemporalHazard:::.hzr_multiphase_cumhaz(
      t, fit$fit$theta, fit$fit$phases, fit$fit$covariate_counts,
      fit$fit$x_list
    )
  }
  entry <- TemporalHazard:::.hzr_multiphase_entry(exit, d$status, d$time_lower)
  pred <- sum(w * H(exit))
  if (!is.null(entry)) pred <- pred - sum(w * H(entry))
  c(observed = sum(w[d$status != 0]), predicted = pred)
}

# Data with a real early phase. (On pure exponential data the early phase
# collapses to t_half -> 0, a fit with nothing to conserve.)
coe_mixture <- function() {
  set.seed(1)
  n <- 400
  u <- stats::runif(n)
  tt <- ifelse(u < 0.25, stats::rexp(n, 6), stats::rexp(n, 0.08))
  cz <- stats::runif(n, 1, 12)
  data.frame(t = pmin(tt, cz) + 0.002, e = as.integer(tt <= cz))
}

test_that("interval rows are conserved at their upper bound, as HAZARD does (#750)", {
  skip_on_cran()
  # Three operative deaths, each interval-censored on (0, 1 day].
  d <- coe_mixture()
  d$t[1:3] <- 0
  d$e[1:3] <- 1
  day <- 1 / 365.2425
  d$lo <- ifelse(d$t == 0, 0, d$t)
  d$hi <- ifelse(d$t == 0, day, ifelse(d$e == 1, d$t, NA))
  ph <- list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1),
             const = hzr_phase("constant"))
  fit <- suppressWarnings(hazard(
    survival::Surv(lo, hi, type = "interval2") ~ 1, data = d,
    dist = "multiphase", phases = ph, fit = TRUE,
    control = list(conserve = TRUE, n_starts = 1)
  ))
  expect_identical(sum(fit$data$status == 2), 3L)
  expect_true(fit$spec$control$conserve_applied)

  id <- coe_identity(fit)
  # Every death is counted, the three interval rows among them.
  expect_equal(unname(id[["observed"]]), sum(d$e))
  expect_identical(unname(id[["observed"]]), sum(fit$data$status == 1) + 3)
  expect_equal(id[["predicted"]], id[["observed"]], tolerance = 1e-8)
  # Evaluated at the lower bound instead, the identity does not hold: the
  # check above can tell the two apart.
  low <- coe_identity(fit, at = "lower")
  expect_gt(abs(low[["predicted"]] - low[["observed"]]), 1e-3)
})

test_that("left-censored rows are conserved at their upper bound (#750)", {
  skip_on_cran()
  # The vector interface, where a left-censored row's `time` need not be its
  # upper bound: every fifth event becomes left-censored at twice its time.
  d <- coe_mixture()
  left <- which(d$e == 1)[c(TRUE, FALSE, FALSE, FALSE, FALSE)]
  status <- d$e
  status[left] <- -1
  upper <- d$t
  upper[left] <- 2 * d$t[left]
  fit <- suppressWarnings(hazard(
    time = d$t, status = status, time_lower = ifelse(status == -1, 0, d$t),
    time_upper = upper, dist = "multiphase",
    phases = list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1),
                  const = hzr_phase("constant")),
    fit = TRUE, control = list(conserve = TRUE, n_starts = 1)
  ))
  expect_gt(sum(fit$data$status == -1), 10)
  # The premise: these rows' time is not their upper bound.
  expect_true(all(fit$data$time_upper[fit$data$status == -1] >
                    fit$data$time[fit$data$status == -1]))
  expect_true(fit$spec$control$conserve_applied)
  id <- coe_identity(fit)
  expect_equal(unname(id[["observed"]]), sum(d$e))
  expect_equal(id[["predicted"]], id[["observed"]], tolerance = 1e-8)
  low <- coe_identity(fit, at = "lower")
  expect_gt(abs(low[["predicted"]] - low[["observed"]]), 1e-3)
})

test_that("a caller who declined CoE is distinguished from one who was refused", {
  skip_on_cran()
  # A bare FALSE reads as "you turned it off" to a user who did the opposite.
  # The reason is what separates the two.
  fit <- coe_fit(c(1, 0), conserve = FALSE)
  expect_false(is.null(fit$fit$theta))
  # #735: the limit layer restarts this fixture; a change in that fails here.
  expect_limit(fit, "restarted", "span")
  expect_false(fit$spec$control$conserve_applied)
  expect_identical(fit$spec$control$conserve_disabled_reason, "not_requested")
})

test_that("a single-phase model reports its own reason", {
  skip_on_cran()
  # CoE distributes a conserved event total across phases; with one phase there
  # is nothing to distribute.
  fit <- coe_fit(c(1, 0), phases = list(const = hzr_phase("constant")))
  expect_false(is.null(fit$fit$theta))
  expect_false(fit$spec$control$conserve_applied)
  expect_identical(fit$spec$control$conserve_disabled_reason, "single_phase")
})
