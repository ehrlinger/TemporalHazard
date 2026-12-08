# hazard() validates after the rows at time 0 are dropped, and validates
# `phases` before the outside-data check that the drop runs (#608).

.tz_data <- function() {
  set.seed(1)
  n <- 40
  t <- c(0, rexp(n - 1))
  list(t = t, st = c(1, rbinom(n - 1, 1, 0.7)), n = n)
}

.tz_fit <- function(...) {
  withCallingHandlers(
    hazard(..., dist = "weibull", theta = c(0.5, 1), fit = TRUE),
    hzr_time_zero_dropped = function(w) invokeRestart("muffleWarning")
  )
}

test_that("a bound that is NA on a dropped time-0 row does not stop the fit", {
  z <- .tz_data()
  # Before #608 this stopped: the bounds were checked on every row, the
  # dropped one included. PROC HAZARD deletes that row whatever it holds.
  fit <- .tz_fit(time = z$t, status = z$st, time_lower = c(NA, z$t[-1]))
  expect_identical(fit$data$dropped_time_zero, 1L)
  expect_length(fit$data$time, z$n - 1L)
  expect_false(anyNA(fit$data$time_lower))
})

test_that("an NA bound on a kept row is still refused", {
  z <- .tz_data()
  expect_error(
    .tz_fit(time = z$t, status = z$st,
            time_lower = c(0, NA, z$t[-(1:2)])),
    "'time_lower' must be a numeric vector of finite non-negative",
    fixed = TRUE
  )
  # And a negative one, with no row at 0 to drop.
  expect_error(
    .tz_fit(time = z$t[-1], status = z$st[-1],
            time_lower = c(-1, z$t[-(1:2)])),
    "'time_lower' must be a numeric vector", fixed = TRUE
  )
})

test_that("a malformed phases list gets the hzr_phase message", {
  z <- .tz_data()
  d <- data.frame(t = z$t, s = z$st)
  expect_error(
    hazard(survival::Surv(t, s) ~ 1, data = d, dist = "multiphase",
           phases = list(early = 3), fit = FALSE),
    "is not an hzr_phase object", fixed = TRUE
  )
})

test_that("a phase formula a single-distribution fit ignores is not checked", {
  z <- .tz_data()
  d <- data.frame(t = z$t, s = z$st)
  g <- rnorm(z$n)
  fit <- suppressWarnings(hazard(
    survival::Surv(t, s) ~ 1, data = d, dist = "weibull",
    phases = list(early = hzr_phase("cdf", formula = ~ g)),
    theta = c(0.5, 1), fit = TRUE
  ))
  expect_identical(fit$data$dropped_time_zero, 1L)
  # The same formula on a multiphase fit is still refused.
  expect_error(
    suppressWarnings(hazard(
      survival::Surv(t, s) ~ 1, data = d, dist = "multiphase",
      phases = list(early = hzr_phase("cdf", formula = ~ g),
                    const = hzr_phase("constant")),
      fit = FALSE
    )),
    "reads 'g' from outside `data`", fixed = TRUE
  )
})
