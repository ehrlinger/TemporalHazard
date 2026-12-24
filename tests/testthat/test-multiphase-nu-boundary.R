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
  expect_match(from_conserved$fit$message, "restarted with the parameters")
  expect_identical(from_conserved$fit$settled, "improved")

  # Both log_mu scores are at zero: moving either way lowers the likelihood.
  # The score on const.log_mu was 13.9.
  th <- unname(from_conserved$fit$theta)
  ll <- function(theta) hzr_evaluate(free, theta = theta)$logLik
  for (j in c(1L, 5L)) {
    step <- replace(numeric(5), j, 1e-3)
    expect_lt(abs(ll(th + step) - ll(th - step)) / 2e-3, 0.05)
  }
})

test_that("a restart with a covariate and a fixed shape keeps both straight", {
  d <- .nu0_data()
  set.seed(5)
  z <- stats::rnorm(length(d$lo))
  fit <- function(units) {
    suppressWarnings(hazard(
      time = d$lo, status = d$st, time_upper = d$hi,
      data = data.frame(z = z * units), dist = "multiphase",
      phases = list(
        early = hzr_phase("cdf", t_half = 0.3, nu = 1, m = -0.5,
                          fixed = "t_half", formula = ~ 1),
        const = hzr_phase("constant", formula = ~ z)
      ),
      fit = TRUE,
      control = list(n_starts = 1, conserve = FALSE, limit_restart = FALSE)
    ))
  }
  one <- fit(1)
  big <- fit(1000)
  for (f in list(one, big)) {
    expect_match(f$fit$message, "restarted with the parameters")
    # nu was the shape rescaled, and the fixed t_half did not move.
    expect_lt(abs(f$fit$theta[["early.nu"]]), 1e-6)
    expect_equal(f$fit$theta[["early.log_t_half"]], log(0.3))
  }
  expect_equal(big$fit$objective, one$fit$objective, tolerance = 1e-6)
  expect_equal(1000 * big$fit$theta[["const.z"]], one$fit$theta[["const.z"]],
               tolerance = 1e-2)
  # The Hessian is mapped back from both scalings: the covariate's standard
  # error carries its units, and matches a numeric Hessian with nu held.
  se <- function(f) sqrt(diag(vcov(f)))[["const.z"]]
  expect_equal(1000 * se(big), se(one), tolerance = 1e-3)
  skip_if_not_installed("numDeriv")
  th <- unname(one$fit$theta)
  free <- c(1L, 4L, 5L, 6L)
  nll <- function(p) {
    -as.numeric(hzr_evaluate(one, theta = replace(th, free, p))$logLik)
  }
  ref <- sqrt(diag(solve(numDeriv::hessian(nll, th[free]))))
  expect_equal(se(one), ref[[4L]], tolerance = 1e-2)
})

test_that(".hzr_small_nu_scale() acts only on a stopped search with a small nu", {
  res <- function(nu, rel = 1e-2, conv = 0L) {
    list(par = c(-1, 0, nu, 1), unit_gradient = rel, convergence = conv)
  }
  s <- c(1, 1, 1, 1)
  expect_identical(.hzr_small_nu_scale(res(-1e-5), 3L, s), c(1, 1, 1e-5, 1))
  expect_null(.hzr_small_nu_scale(res(0.5), 3L, s))
  expect_null(.hzr_small_nu_scale(res(0), 3L, s))
  expect_null(.hzr_small_nu_scale(res(1e-5, rel = 1e-9), 3L, s))
  expect_null(.hzr_small_nu_scale(res(1e-5, rel = NA_real_), 3L, s))
  expect_null(.hzr_small_nu_scale(res(1e-5, conv = 1L), 3L, s))
  expect_null(.hzr_small_nu_scale(res(1e-5), integer(0), s))
  expect_null(.hzr_small_nu_scale(simpleError("x"), 3L, s))
})

test_that("a search on the nu -> 0 ridge is followed, whatever the rounding", {
  # Stopped at m near 450, 0.09 of log-likelihood short, by the second search
  # alone. The data moved in the 13th digit stand in for another platform.
  set.seed(3)
  n <- 300
  tt <- stats::rexp(n, 0.3) + 0.01
  d <- data.frame(ev = stats::rbinom(n, 1, 0.75), x1 = stats::rnorm(n))
  tt <- tt * exp(-0.8 * d$x1)
  for (i in 0:2) {
    set.seed(100 + i)
    d$tt <- if (i) tt * (1 + stats::rnorm(n) * 1e-13) else tt
    f <- suppressWarnings(hazard(
      time = d$tt, status = d$ev, data = d, dist = "multiphase",
      phases = list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                    const = hzr_phase("constant", formula = ~ x1)),
      fit = TRUE, control = list(limit_restart = FALSE)))
    expect_gt(f$fit$objective, -553.01)
    expect_identical(f$fit$settled, "improved")
  }
})
