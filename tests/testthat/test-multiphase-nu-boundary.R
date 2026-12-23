# A search blocked by an early-phase nu at its limit of 0 (#787).

skip_on_cran()

# The #778 data: an early cdf phase and a constant phase, with half the events
# interval-censored.
.nu0_data <- function() {
  set.seed(11)
  n <- 400
  early <- stats::rexp(n, 1.5)
  late <- stats::rexp(n, 0.08)
  t <- ifelse(stats::runif(n) < 0.3, early, late)
  cens <- stats::runif(n, 1, 12)
  obs <- pmin(t, cens)
  ev <- as.integer(t <= cens)
  iv <- which(ev == 1)[seq(1, sum(ev), by = 2)]
  lo <- hi <- obs
  lo[iv] <- obs[iv] * 0.3
  hi[iv] <- obs[iv] * 2
  ev[iv] <- 2
  list(lo = lo, hi = hi, st = ev)
}

.nu0_fit <- function(d, conserve, theta = NULL) {
  suppressWarnings(hazard(
    time = d$lo, status = d$st, time_upper = d$hi, dist = "multiphase",
    phases = list(early = hzr_phase("cdf", t_half = 0.3, nu = 1, m = -0.5),
                  const = hzr_phase("constant")),
    theta = theta, fit = TRUE,
    control = list(n_starts = 1, conserve = conserve, limit_restart = FALSE)
  ))
}

test_that("a fit started at a conserved fit's estimates leaves them (#787)", {
  d <- .nu0_data()
  conserved <- .nu0_fit(d, TRUE)
  # The start really has nu at its limit, which is what blocked the search.
  expect_lt(conserved$fit$theta[["early.nu"]], 1e-6)

  free <- .nu0_fit(d, FALSE)
  from_conserved <- .nu0_fit(d, FALSE, unname(conserved$fit$theta))
  expect_true(from_conserved$fit$converged)
  # It stayed 1.42 log-likelihood units short.
  expect_gt(from_conserved$fit$objective, conserved$fit$objective + 1)
  expect_equal(from_conserved$fit$objective, free$fit$objective,
               tolerance = 1e-6)
  expect_match(from_conserved$fit$message, "restarted with a shape near 0 rescaled")

  # Both log_mu scores are at zero: moving either way lowers the likelihood.
  # The score on const.log_mu was 13.9.
  th <- unname(from_conserved$fit$theta)
  ll <- function(theta) hzr_evaluate(free, theta = theta)$logLik
  for (j in c(1L, 5L)) {
    step <- replace(numeric(5), j, 1e-3)
    expect_lt(abs(ll(th + step) - ll(th - step)) / 2e-3, 0.05)
  }
})

test_that(".hzr_small_shape_scale() acts only on a stopped search with a small nu", {
  res <- function(nu, rel = 1e-2, conv = 0L) {
    list(par = c(-1, 0, nu, 1), rel_gradient = rel, convergence = conv)
  }
  s <- c(1, 1, 1, 1)
  expect_identical(.hzr_small_shape_scale(res(-1e-5), 3L, s), c(1, 1, 1e-5, 1))
  expect_null(.hzr_small_shape_scale(res(0.5), 3L, s))
  expect_null(.hzr_small_shape_scale(res(0), 3L, s))
  expect_null(.hzr_small_shape_scale(res(1e-5, rel = 1e-9), 3L, s))
  expect_null(.hzr_small_shape_scale(res(1e-5, rel = NA_real_), 3L, s))
  expect_null(.hzr_small_shape_scale(res(1e-5, conv = 1L), 3L, s))
  expect_null(.hzr_small_shape_scale(res(1e-5), integer(0), s))
  expect_null(.hzr_small_shape_scale(simpleError("x"), 3L, s))
})

test_that("an m at its limit of 0 with nu negative does not stop the search", {
  # Right-censored, with an early phase started at nu = -1. The search stopped
  # at m = 8e-11 with a score of 12 on early.log_mu, converged = TRUE.
  set.seed(14)
  n <- 400
  z <- stats::rnorm(n)
  w <- stats::rnorm(n)
  early <- stats::rexp(n, 1.5)
  late <- stats::rexp(n, 0.08 * exp(0.3 * z))
  t <- ifelse(stats::runif(n) < stats::plogis(-0.9 + 0.4 * z), early, late)
  cens <- stats::runif(n, 1, 12)
  fit <- suppressWarnings(hazard(
    time = pmin(t, cens), status = as.integer(t <= cens), dist = "multiphase",
    phases = list(early = hzr_phase("cdf", t_half = 0.3, nu = -1, m = 1),
                  const = hzr_phase("constant")),
    fit = TRUE,
    control = list(n_starts = 1, conserve = FALSE, limit_restart = FALSE)
  ))
  expect_match(fit$fit$message, "restarted with a shape near 0 rescaled")
  expect_gt(fit$fit$objective, -589.8)
  th <- unname(fit$fit$theta)
  ll <- function(theta) hzr_evaluate(fit, theta = theta)$logLik
  for (j in c(1L, 5L)) {
    step <- replace(numeric(5), j, 1e-3)
    expect_lt(abs(ll(th + step) - ll(th - step)) / 2e-3, 0.05)
  }
})
