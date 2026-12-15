# hzr_cumhaz_starts(): starting values read off the cumulative hazard.

# Event times drawn from H(t) = mu_e * G(t; t_half, 1, 1) + mu_c * t + b * t^2
# by inverting H at an Exp(1) draw, censored at t_max.
sim_cumhaz <- function(n, mu_e, t_half, mu_c, b = 0, t_max = 120, seed = 1) {
  set.seed(seed)
  big_h <- function(t) {
    early <- if (mu_e > 0) mu_e * hzr_decompos(t, t_half, 1, 1)$G else 0
    early + mu_c * t + b * t^2
  }
  e <- stats::rexp(n)
  time <- vapply(e, function(ei) {
    if (big_h(t_max) <= ei) return(t_max)
    stats::uniroot(function(t) big_h(t) - ei, c(1e-8, t_max))$root
  }, numeric(1))
  list(time = time, status = as.numeric(time < t_max))
}

test_that("an early + constant curve is read back near its true scales", {
  d <- sim_cumhaz(2000, mu_e = 0.15, t_half = 0.5, mu_c = 0.004)
  st <- hzr_cumhaz_starts(d$time, d$status)
  expect_false(st$no_early)
  expect_false(st$late_rising)
  expect_equal(st$starts[["mu_early"]], 0.15, tolerance = 0.2)
  expect_equal(st$starts[["mu_constant"]], 0.004, tolerance = 0.3)
  expect_equal(st$starts[["t_half"]], 0.5, tolerance = 0.5)
})

test_that("a constant hazard alone reads as no early phase", {
  d <- sim_cumhaz(2000, mu_e = 0, t_half = 1, mu_c = 0.01)
  st <- hzr_cumhaz_starts(d$time, d$status)
  expect_true(st$no_early)
  expect_true(is.na(st$starts[["mu_early"]]))
  expect_null(st$phases)
  expect_null(st$theta)
  expect_equal(st$starts[["mu_constant"]], 0.01, tolerance = 0.2)
})

test_that("a late rise is flagged and does not tilt the straight edge", {
  d <- sim_cumhaz(2000, mu_e = 0.15, t_half = 0.5, mu_c = 0.002,
                  b = 0.00005)
  st <- hzr_cumhaz_starts(d$time, d$status)
  expect_true(st$late_rising)
  expect_false(st$no_early)
  expect_equal(st$starts[["mu_early"]], 0.15, tolerance = 0.2)
})

test_that("avc reads near the notes' AV canal values and fits from them", {
  data(avc, package = "TemporalHazard", envir = environment())
  avc <- stats::na.omit(avc)
  st <- hzr_cumhaz_starts(avc$int_dead, avc$dead)
  # The notes read MUE ~ 0.22 and a slope ~ 0.0007/month by eye off a 1994
  # printout of the AV canal curve; this is the same cohort, so the reading
  # should land near, not on, those values.
  expect_equal(st$starts[["mu_early"]], 0.22, tolerance = 0.15)
  expect_equal(st$starts[["mu_constant"]], 0.0007, tolerance = 0.5)
  expect_named(st$theta, c("early.log_mu", "early.log_t_half", "early.nu",
                           "early.m", "constant.log_mu"))
  expect_equal(st$theta[["early.log_t_half"]], log(st$starts[["t_half"]]))
  expect_equal(st$phases$early$t_half, st$starts[["t_half"]])
  expect_output(print(st), "edge intercept")
})

test_that("left- and interval-censored rows are refused", {
  expect_error(hzr_cumhaz_starts(c(1, 2, 3), c(1, 2, 0)),
               class = "hzr_cumhaz_starts_censoring")
  expect_error(hzr_cumhaz_starts(c(1, 2, 3), c(1, -1, 0)),
               class = "hzr_cumhaz_starts_censoring")
  expect_error(hzr_cumhaz_starts(c(1, 2, 3), c(1, 3, 0)), "coded 0")
  expect_error(hzr_cumhaz_starts(c(1, 2), c(1, 1)), "at least 4")
})
