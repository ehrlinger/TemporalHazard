# The nu -> 0, m -> Inf ridge check (#779). Report-only: it never refits.
# Real fits, so skipped on CRAN.
skip_on_cran()

# The #779 data.
ridge_data <- function() {
  withr::local_seed(11)
  n <- 400
  early <- rexp(n, 1.5)
  late <- rexp(n, 0.08)
  u <- runif(n) < 0.3
  t <- ifelse(u, early, late)
  cens <- runif(n, 1, 12)
  obs <- pmin(t, cens)
  ev <- as.integer(t <= cens)
  iv <- which(ev == 1)[seq(1, sum(ev), by = 2)]
  lo <- obs
  hi <- obs
  lo[iv] <- obs[iv] * 0.3
  hi[iv] <- obs[iv] * 2
  st <- ev
  st[iv] <- 2
  data.frame(lo = lo, hi = hi, st = st)
}

test_that("the #779 fit is on the ridge, reported and not refitted", {
  d <- ridge_data()
  ph <- list(early = hzr_phase("cdf", t_half = 0.3, nu = 1, m = 0.5),
             const = hzr_phase("constant"))
  fit <- suppressWarnings(hazard(
    time = d$lo, status = d$st, time_upper = d$hi, dist = "multiphase",
    phases = ph, fit = TRUE, control = list(n_starts = 1, conserve = FALSE)))
  th <- fit$fit$theta
  # The premise: the issue's fit, far out on the ridge.
  expect_gt(th[["early.m"]], 100)
  expect_lt(th[["early.nu"]], 0.01)
  r <- fit$fit$limit_ridge
  expect_length(r, 1L)
  expect_identical(r[[1L]]$phase, "early")
  expect_identical(r[[1L]]$outcome, "flat")
  expect_lt(abs(r[[1L]]$change), .hzr_limit_span_tau)
  # Report-only: the check is the only difference from the fit without it.
  expect_identical(r[[1L]]$m, th[["early.m"]])
  out <- paste(utils::capture.output(print(fit)), collapse = "\n")
  expect_match(out, "Ridge: early is on nu -> 0 with m -> Inf", fixed = TRUE)
  expect_match(out, "the z-tests for m and nu do not apply", fixed = TRUE)
  expect_no_match(out, "not checked: nu -> 0", fixed = TRUE)
  s <- summary(fit)
  expect_identical(s$limit_ridge, r)
  sout <- paste(utils::capture.output(print(s)), collapse = "\n")
  expect_match(sout, "Ridge: early is on nu -> 0 with m -> Inf", fixed = TRUE)
})

test_that("a fit to data drawn with m = 1, nu = 0.5 is examined and clean", {
  withr::local_seed(5)
  n <- 600
  grid <- seq(1e-4, 30, length.out = 30000)
  h <- 1.2 * hzr_decompos(grid, 1, 0.5, 1)$G + 0.05 * grid
  tt <- stats::approx(h, grid, xout = rexp(n), rule = 2)$y
  cens <- runif(n, 2, 15)
  fit <- suppressWarnings(hazard(
    time = pmin(tt, cens), status = as.integer(tt <= cens),
    dist = "multiphase", fit = TRUE, control = list(n_starts = 1),
    phases = list(early = hzr_phase("cdf", t_half = 1, nu = 1, m = 1),
                  const = hzr_phase("constant"))))
  # The premise: an interior fit, with m and nu both well inside.
  expect_lt(fit$fit$theta[["early.m"]], 5)
  expect_gt(fit$fit$theta[["early.nu"]], 0.1)
  expect_true("limit_ridge" %in% names(fit$fit))
  expect_null(fit$fit$limit_ridge)
  out <- paste(utils::capture.output(print(fit)), collapse = "\n")
  expect_match(out, "Limit check: none found\n", fixed = TRUE)
  expect_no_match(out, "Ridge:", fixed = TRUE)
})

test_that("an m < 0 fit is examined, and fixed shapes are not candidates", {
  d <- ridge_data()
  ph <- list(early = hzr_phase("cdf", t_half = 0.3, nu = 1, m = -0.5),
             const = hzr_phase("constant"))
  # No limit restart: whether this fit's Hessian is usable depends on the
  # platform, and where it is not, a grid start with m > 0 fits better by 3.7
  # and replaces it, as on Windows.
  neg <- suppressWarnings(hazard(
    time = d$lo, status = d$st, time_upper = d$hi, dist = "multiphase",
    phases = ph, fit = TRUE,
    control = list(n_starts = 1, conserve = FALSE, limit_restart = FALSE)))
  expect_lt(neg$fit$theta[["early.m"]], 0)
  expect_true("limit_ridge" %in% names(neg$fit))
  expect_null(neg$fit$limit_ridge)
  ph$early <- hzr_phase("cdf", t_half = 0.3, nu = 1, m = 0.5,
                        fixed = "shapes")
  fx <- suppressWarnings(hazard(
    time = d$lo, status = d$st, time_upper = d$hi, dist = "multiphase",
    phases = ph, fit = TRUE, control = list(n_starts = 1, conserve = FALSE)))
  expect_null(fx$fit$limit_ridge)
  # One of the two fixed is enough: the ridge needs both to move.
  ph$early <- hzr_phase("cdf", t_half = 0.3, nu = 1, m = 0.5, fixed = "m")
  fm <- suppressWarnings(hazard(
    time = d$lo, status = d$st, time_upper = d$hi, dist = "multiphase",
    phases = ph, fit = TRUE, control = list(n_starts = 1, conserve = FALSE)))
  expect_null(fm$fit$limit_ridge)
})

test_that("the check only reports: the fit is the one without it", {
  d <- ridge_data()
  ph <- list(early = hzr_phase("cdf", t_half = 0.3, nu = 1, m = 0.5),
             const = hzr_phase("constant"))
  go <- function() {
    suppressWarnings(hazard(
      time = d$lo, status = d$st, time_upper = d$hi, dist = "multiphase",
      phases = ph, fit = TRUE, control = list(n_starts = 1, conserve = FALSE)))
  }
  with_check <- go()
  expect_identical(with_check$fit$limit_ridge[[1L]]$outcome, "flat")
  local_mocked_bindings(.hzr_limit_ridge = function(...) "not run")
  without <- go()
  expect_identical(without$fit$limit_ridge, "not run")
  a <- with_check$fit
  b <- without$fit
  a$limit_ridge <- NULL
  b$limit_ridge <- NULL
  expect_identical(a, b)
})

test_that("rescaled weights give the same verdict (#779 review)", {
  d <- ridge_data()
  n <- nrow(d)
  ph <- list(early = hzr_phase("cdf", t_half = 0.3, nu = 1, m = 0.5),
             const = hzr_phase("constant"))
  fit <- suppressWarnings(hazard(
    time = d$lo, status = d$st, time_upper = d$hi, weights = rep(1 / n, n),
    dist = "multiphase", phases = ph, fit = TRUE,
    control = list(n_starts = 1, conserve = FALSE)))
  r <- fit$fit$limit_ridge
  expect_identical(r[[1L]]$outcome, "flat")
  expect_lt(abs(r[[1L]]$change), .hzr_limit_span_tau)
  # An interior fit stays clean at weights summing to 1: unscaled, its move
  # along cost 0.17, under the threshold, and read as a ridge.
  withr::local_seed(5)
  m <- 600
  grid <- seq(1e-4, 30, length.out = 30000)
  h <- 1.2 * hzr_decompos(grid, 1, 0.5, 1)$G + 0.05 * grid
  tt <- stats::approx(h, grid, xout = rexp(m), rule = 2)$y
  cens <- runif(m, 2, 15)
  inner <- suppressWarnings(hazard(
    time = pmin(tt, cens), status = as.integer(tt <= cens),
    weights = rep(1 / m, m), dist = "multiphase", fit = TRUE,
    control = list(n_starts = 1),
    phases = list(early = hzr_phase("cdf", t_half = 1, nu = 1, m = 1),
                  const = hzr_phase("constant"))))
  expect_lt(inner$fit$theta[["early.m"]], 5)
  expect_null(inner$fit$limit_ridge)
})

test_that("a phase the data do not see is not reported on the ridge", {
  withr::local_seed(5)
  n <- 600
  grid <- seq(1e-4, 30, length.out = 30000)
  h <- 1.2 * hzr_decompos(grid, 1, 0.5, 1)$G + 0.05 * grid
  tt <- stats::approx(h, grid, xout = rexp(n), rule = 2)$y
  cens <- runif(n, 2, 15)
  fit <- suppressWarnings(hazard(
    time = pmin(tt, cens), status = as.integer(tt <= cens),
    dist = "multiphase", fit = TRUE, control = list(n_starts = 1),
    phases = list(early = hzr_phase("cdf", t_half = 1, nu = 1, m = 1),
                  const = hzr_phase("constant"))))
  expect_null(.hzr_limit_ridge(fit))
  # Its scale planted at exp(-40): every move is free, along the ridge and
  # across it, so nothing says it is a ridge.
  fit$fit$theta[["early.log_mu"]] <- -40
  expect_null(.hzr_limit_ridge(fit))
})

test_that("an unfitted or non-multiphase object reads NA, not run", {
  obj <- hazard(time = c(1, 2, 3), status = c(1, 0, 1), dist = "multiphase",
    phases = list(early = hzr_phase("cdf"), constant = hzr_phase("constant")),
    fit = FALSE)
  expect_true(.hzr_is_na_scalar(obj$fit$limit_ridge))
  wb <- hazard(time = c(1, 2, 3, 4), status = c(1, 0, 1, 1),
               dist = "weibull", fit = FALSE)
  expect_true(.hzr_is_na_scalar(wb$fit$limit_ridge))
})
