# Too slow for the CRAN check time budget; runs on CI and locally.
skip_on_cran()

# The unit-free gradient test (#747) and the second search it asks for (#589).

.ss_fit <- function(k = 1, ...) {
  set.seed(747)
  x <- stats::rnorm(200, 2)
  t <- stats::rexp(200, 0.3 * exp(0.4 * x))
  d <- data.frame(time = pmin(t, 3), status = as.integer(t <= 3), x = k * x)
  hazard(survival::Surv(time, status) ~ x, data = d, dist = "weibull",
         theta = c(0.3, 1, 0), fit = TRUE, ...)
}

test_that("unit_gradient does not depend on a covariate's units (#747)", {
  one <- .ss_fit()
  big <- .ss_fit(1e5)
  gradtl <- .Machine$double.eps^(1 / 3)
  expect_equal(big$fit$objective, one$fit$objective, tolerance = 1e-8)
  expect_lte(one$fit$unit_gradient, gradtl)
  expect_lte(big$fit$unit_gradient, gradtl)
  # The same point, read in both units: only SAS's number moves.
  at <- function(k, b) {
    f <- suppressWarnings(.ss_fit(k))
    d <- f$data
    r <- .hzr_optim_generic(
      logl_fn = .hzr_logl_exponential, gradient_fn = .hzr_gradient_exponential,
      time = d$time, status = d$status, x = d$x, weights = d$weights,
      theta_start = c(-1, b / k), control = list(maxit = 0, reltol = 1e9),
      hessian_fn = function(theta) diag(2)
    )
    r
  }
  a <- at(1, 0.3)
  b <- at(1e5, 0.3)
  skip_if(is.na(a$unit_gradient))
  expect_equal(a$unit_gradient, b$unit_gradient, tolerance = 1e-6)
})

# BFGS and nlm() that stop where they start, so only the second search moves.
.ss_stand_still <- function(env = parent.frame()) {
  testthat::local_mocked_bindings(
    optim = function(par, fn, ...) {
      list(par = par, value = fn(par), counts = c(1L, 1L), convergence = 0L,
           message = NULL)
    }, .package = "TemporalHazard", .env = env)
  testthat::local_mocked_bindings(
    nlm = function(...) stop("no"), .package = "stats", .env = env)
}

# Minimised by hand-made functions of two parameters, so the outcome of the
# second search is known. `ll` is maximised.
.ss_generic <- function(ll, gr, start, ...) {
  .hzr_optim_generic(
    logl_fn = function(theta, ...) ll(theta),
    gradient_fn = function(theta, ...) gr(theta),
    time = 1, status = 1, theta_start = start,
    hessian_fn = function(theta) diag(length(theta)), mark_infeasible = FALSE,
    ...
  )
}

test_that("a slope towards a parameter's limit at 0 is left out", {
  # The first parameter can only shrink towards 0 (its slope there is -5); the
  # second has its maximum at 1. Clamped below 1e-9, as a limit is.
  ll <- function(p) if (p[1] < 1e-9) -Inf else -5 * p[1] - (p[2] - 1)^2
  gr <- function(p) c(-5, -2 * (p[2] - 1))
  with <- .ss_generic(ll, gr, c(1e-8, 1), limit_idx = 1L)
  without <- .ss_generic(ll, gr, c(1e-8, 1))
  expect_gt(without$unit_gradient, 1)
  expect_lt(with$unit_gradient, 1e-6)
  expect_true(is.na(with$settled))
  expect_identical(without$settled, "no better point")
  # SAS's own number is the same either way.
  expect_equal(with$rel_gradient, without$rel_gradient)
})

test_that("a better point at a limit is refused, and the outcome says so", {
  # A curved valley BFGS and nlm() both leave early when they get no
  # iterations, so the second search has something to find.
  ll <- function(p) -100 * (p[2] - p[1]^2)^2 - (1 - p[1])^2
  gr <- function(p) {
    c(400 * p[1] * (p[2] - p[1]^2) + 2 * (1 - p[1]), -200 * (p[2] - p[1]^2))
  }
  stuck <- function(...) {
    testthat::local_mocked_bindings(nlm = function(...) stop("no"),
                                    .package = "stats")
    .ss_generic(ll, gr, c(-1.2, 1), control = list(reltol = 0.9), ...)
  }
  free <- stuck()
  expect_identical(free$settled, "improved")
  expect_match(free$message, "log-likelihood up by")
  expect_equal(free$par, c(1, 1), tolerance = 1e-3)
  held <- stuck(at_limit = function(par) par[1] > 0)
  expect_identical(held$settled, "limit")
  expect_lt(held$value, free$value)
})

test_that("print() gives the outcome, with SAS's number labelled", {
  line <- function(unit, settled = NA_character_) {
    .hzr_format_gradient_test(0.105, NA_integer_, unit_gradient = unit,
                              settled = settled)
  }
  ok <- line(4e-6)
  expect_match(ok[[1L]], "4e-06 per covariate SD (met: at most 6.06e-06)",
               fixed = TRUE)
  expect_match(ok[[2L]], "SAS gradient: relative 0.105", fixed = TRUE)
  expect_match(line(0.1, "no better point")[[1L]], "no better fit found")
  expect_match(line(0.1, "limit")[[1L]], "runs a parameter to a limit")
  expect_match(line(0.1, "improved")[[1L]], "not to this level")
  # A fit saved before the unit-free number has SAS's line alone.
  old <- .hzr_format_gradient_test(0.105, NA_integer_)
  expect_length(old, 1L)
  expect_match(old, "gradient:     relative 0.105", fixed = TRUE)
})

test_that("a pass that climbs on does not cost the pass before it", {
  # Two scripted passes: better and nearer, then better but further.
  ll <- function(p) -(p[1] - 3)^2 / 100
  gr <- function(p) -(p[1] - 3) / 50
  steps <- list(2, 2.5)
  .ss_stand_still()
  testthat::local_mocked_bindings(.hzr_rescaled_search = function(
      objective, gradient, theta, s, maxit, gradtl) {
    if (!length(steps)) return(NULL)
    to <- steps[[1L]]
    steps <<- steps[-1L]
    list(par = to, value = objective(to), counts = c(1L, 1L),
         code = NA_integer_)
  })
  # Kept wherever the second pass goes, since the first is acceptable.
  flat <- function(p) if (p[1] > 2.2) -5 else gr(p)
  f <- .ss_generic(ll, flat, 0)
  expect_identical(f$settled, "improved")
  expect_identical(f$par, 2)
})

test_that("a trivial gain does not cost the standard errors", {
  # The Hessian exists only below 1; a second search past it gains 1e-3.
  ll <- function(p) 1e-3 * p[1]
  # Smaller at 2, so only the size of the gain decides.
  gr <- function(p) 0.1 - 0.04 * p[1]
  gen <- function(gain, ...) {
    .ss_stand_still(environment())
    testthat::local_mocked_bindings(.hzr_rescaled_search = function(
        objective, gradient, theta, s, maxit, gradtl) {
      if (theta >= 2) return(NULL)
      list(par = 2, value = objective(theta) - gain, counts = c(1L, 1L),
           code = NA_integer_)
    })
    .hzr_optim_generic(
      logl_fn = function(theta, ...) ll(theta),
      gradient_fn = function(theta, ...) gr(theta), time = 1, status = 1,
      theta_start = 0, mark_infeasible = FALSE,
      hessian_fn = function(theta) matrix(if (theta < 1) 1 else NaN), ...
    )
  }
  small <- suppressWarnings(gen(0.01))
  expect_identical(small$settled, "limit")
  expect_true(is.matrix(small$vcov))
  # A gain that matters is kept, standard errors or not.
  expect_identical(suppressWarnings(gen(5))$settled, "improved")
  # "Trivial" follows the weights' scale, as the limit check's threshold does
  # (#840): a gain of 5 is 0.05 at unit weights here, and 0.01 is 1.
  expect_identical(suppressWarnings(gen(5, value_scale = 100))$settled, "limit")
  expect_identical(suppressWarnings(gen(0.01, value_scale = 0.01))$settled,
                   "improved")
})

test_that("a pass is compared with the best so far, not with the start", {
  # Each pass is higher; the gradients are 1, 0.01 and 0.05.
  slope <- c("0" = 1, "1" = 0.01, "2" = 0.05)
  .ss_stand_still()
  testthat::local_mocked_bindings(.hzr_rescaled_search = function(
      objective, gradient, theta, s, maxit, gradtl) {
    if (theta >= 2) return(NULL)
    list(par = theta + 1, value = objective(theta + 1), counts = c(1L, 1L),
         code = NA_integer_)
  })
  f <- .ss_generic(function(p) p[1] / 10,
                   function(p) unname(slope[[as.character(p[1])]]), 0)
  expect_identical(f$settled, "improved")
  expect_identical(f$par, 1)
})

test_that("a slope away from a shape of exactly 0 still counts", {
  # The maximum is at 1, so the slope at 0 is not towards the limit.
  .ss_stand_still()
  testthat::local_mocked_bindings(
    .hzr_rescaled_search = function(...) NULL)
  f <- .ss_generic(function(p) -(p[1] - 1)^2, function(p) -2 * (p[1] - 1), 0,
                   limit_idx = 1L)
  expect_equal(f$unit_gradient, 2)
  expect_identical(f$settled, "no better point")
})

test_that("a search is refused at the limits hazard() acts on, and no others", {
  at <- function(type, t_half, nu, m = 1, held = NULL) {
    ph <- list(early = hzr_phase(type, t_half = 1, nu = 1, m = 1))
    th <- c(early.log_mu = 0, early.log_t_half = log(t_half), early.nu = nu,
            early.m = m)
    .hzr_shape_at_limit(th, ph, held, time = c(1, 2, 5, 10))
  }
  expect_false(at("cdf", 3, 1))
  expect_true(at("cdf", 3, 1e-9))
  expect_true(at("cdf", 1e9, 0.1))
  # Below the first time is a limit for a "hazard" phase only.
  expect_true(at("hazard", 0.1, 1))
  expect_false(at("cdf", 0.1, 1))
  # A shape the caller fixed was their choice.
  expect_false(at("cdf", 3, 1e-9, held = "early.nu"))
  expect_true(at("cdf", 3, 1e-9, held = "early.log_t_half"))
  expect_false(at("cdf", 1e9, 0.1, held = "early.log_t_half"))
  expect_false(at("hazard", 0.1, 1, held = "early.log_t_half"))
})

# An early rise at 0.2 on a constant hazard, with the first event recorded as
# left- or interval-censored, so the analytic Hessian declines. The interval
# starts just above 0, which leaves the likelihood that of left censoring: a
# narrow interval put the fit on a ridge where rounding decided where it
# stopped, and the test failed on two of the Linux runners.
.ss_bounded_args <- function(seed, type) {
  set.seed(seed)
  n <- 100
  early <- ifelse(stats::runif(n) < 0.2, abs(0.2 + 0.05 * stats::rnorm(n)), Inf)
  t <- pmin(early, stats::rexp(n, 0.1))
  cens <- stats::runif(n, 1, 10)
  time <- pmin(t, cens)
  status <- as.integer(t <= cens)
  lower <- NULL
  i <- which(status == 1)[which.min(time[status == 1])]
  if (type == "left") {
    status[i] <- -1
  } else {
    status[i] <- 2
    lower <- 0 * time
    lower[i] <- 1e-12 * time[i]
  }
  list(time = time, status = status, time_lower = lower, time_upper = time,
       dist = "multiphase", fit = TRUE,
       phases = list(early = hzr_phase("cdf", t_half = 0.3, nu = 1, m = 1),
                     constant = hzr_phase("constant")),
       control = list(n_starts = 1, conserve = FALSE, limit_restart = FALSE))
}

test_that("left- and interval-censored rows keep the same protection", {
  # The guard asked only the analytic Hessian, which declines such rows, so a
  # gain below 0.01 cost these fits 4 of their 5 standard errors.
  skip_if_not_installed("numDeriv")
  for (case in c("left", "interval")) {
    a <- .ss_bounded_args(113, case)
    expect_identical(sum(a$status == c(left = -1, interval = 2)[[case]]), 1L)
    f <- suppressWarnings(do.call(hazard, a))
    expect_identical(f$fit$settled, "limit", info = case)
    expect_identical(sum(is.finite(diag(vcov(f)))), 5L, info = case)
  }
})

test_that("the numeric Hessian the guard asks has the conserved log_mu free", {
  # Conservation of Events holds log_mu fixed in the search, and the reported
  # vcov() frees it again. A gain of 0.009 cost this fit 4 of its 5.
  skip_if_not_installed("numDeriv")
  a <- .ss_bounded_args(75, "interval")
  i <- which(a$status == 2)
  a$time_lower[i] <- 0.5 * a$time[i]
  a$objective <- "sas"
  a$control$conserve <- TRUE
  f <- suppressWarnings(do.call(hazard, a))
  expect_identical(f$fit$conserve$fixmu_phase, "constant")
  expect_identical(f$fit$settled, "limit")
  expect_identical(sum(is.finite(diag(vcov(f)))), 5L)
})

test_that("the guard falls back to a numeric Hessian in the other models too", {
  # The caller's Hessian declines, as it does for left-censored rows.
  skip_if_not_installed("numDeriv")
  .ss_stand_still()
  testthat::local_mocked_bindings(
    .hzr_rescaled_search = function(objective, gradient, theta, s, maxit,
                                    gradtl) {
      if (theta >= 2) return(NULL)
      list(par = 2, value = objective(theta) - 0.01, counts = c(1L, 1L),
           code = NA_integer_)
    },
    .hzr_numeric_hessian = function(fn, par) matrix(if (par < 1) 1 else NaN))
  for (hook in list(NULL, function(theta) NULL)) {
    f <- suppressWarnings(.hzr_optim_generic(
      logl_fn = function(theta, ...) 1e-3 * theta,
      gradient_fn = function(theta, ...) 0.1 - 0.04 * theta, time = 1,
      status = 1, theta_start = 0, mark_infeasible = FALSE,
      hessian_fn = hook))
    expect_identical(f$settled, "limit")
    expect_true(is.matrix(f$vcov))
  }
})

test_that("a shape at its limit is read in theta, not in the search's units", {
  # The same point and slope, searched in theta and in units of the shape.
  .ss_stand_still()
  testthat::local_mocked_bindings(.hzr_rescaled_search = function(...) NULL)
  at <- function(s) {
    .hzr_optim_generic(
      logl_fn = function(theta, ...) -5 * s * theta,
      gradient_fn = function(theta, ...) -5 * s, time = 1, status = 1,
      theta_start = 1e-6 / s, mark_infeasible = FALSE,
      hessian_fn = function(theta) matrix(1), limit_idx = 1L,
      coord_scale = s, hessian_scale = 1 / s)$unit_gradient
  }
  expect_identical(at(1), 0)
  expect_identical(at(1e-6), 0)
})

test_that("a grid start keeps the sound point its second search left", {
  # Every start's second search climbs to where the Hessian is unusable. The
  # layer turns such starts down, so without the retake the first fit, which
  # is worse and has no standard errors either, was returned. A later pass
  # refused at a limit relabels the improved point "limit".
  skip_if_not_installed("numDeriv")
  a <- .ss_bounded_args(113, "left")
  a$control$limit_restart <- TRUE
  real <- .hzr_limit_capture
  seen <- logical(0)
  label <- NULL
  testthat::local_mocked_bindings(.hzr_limit_capture = function(
      cl, env, inputs = NULL, restart = NULL) {
    out <- real(cl, env, inputs, restart)
    if (!inherits(out$value, "hazard")) return(out)
    unusable <- function(v, by, settled) {
      v$fit$objective <- v$fit$objective + by
      v$fit$settled <- settled
      v$fit$weak <- NA
      v$fit$vcov <- NA
      v$fit$pd <- NA
      v
    }
    if (is.null(restart)) {
      out$value <- unusable(out$value, -5, NA_character_)
    } else {
      seen <<- c(seen, isFALSE(restart$second_search))
      if (!isFALSE(restart$second_search)) {
        out$value <- unusable(out$value, 1, label)
      }
    }
    out
  })
  for (label in c("improved", "limit")) {
    seen <- logical(0)
    f <- suppressWarnings(do.call(hazard, a))
    expect_true(any(seen), info = label)
    expect_identical(f$fit$limit$outcome, "restarted", info = label)
    # The better point it was turned down for is on the record.
    expect_identical(f$fit$settled, "limit", info = label)
    expect_identical(sum(is.finite(diag(vcov(f)))), 5L, info = label)
    expect_false("second_search" %in% names(f$spec$control), info = label)
  }
})

test_that("the layer's switch turns the second search off, without a warning", {
  a <- .ss_bounded_args(3, "left")
  seen <- list()
  real <- .hzr_optim_generic
  testthat::local_mocked_bindings(.hzr_optim_generic = function(...) {
    out <- real(...)
    seen[[length(seen) + 1L]] <<- out$settled
    out
  })
  run <- function(on) {
    seen <<- list()
    got <- .hzr_limit_capture(
      quote(do.call(hazard, a)), environment(),
      restart = list(theta = NULL, control = a$control, second_search = on))
    expect_s3_class(got$value, "hazard")
    messages <- vapply(got$warnings, conditionMessage, "")
    expect_false(any(grepl("second_search", messages)))
    unlist(seen)
  }
  environment(run)$a <- a
  expect_true("improved" %in% run(TRUE))
  expect_true(all(is.na(run(FALSE))))
})
