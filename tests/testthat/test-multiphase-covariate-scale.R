skip_on_cran()
# Too slow for the CRAN check time budget; runs on CI and locally. See
# "Where the check's time actually goes" in AGENTS.md.

# Rescaling a covariate only rescales its coefficient, so the maximum
# log-likelihood cannot move (#416). A multiphase fit with a fixed parameter
# runs a Nelder-Mead warm-up first; on the raw parameters, its first simplex
# steps are about 0.1 in every coordinate, which for a covariate in units of
# 1e5 is a move of 1e4 in the linear predictor. The warm-up then settled near
# a lower local maximum, BFGS and the nlm() continuation could not leave it,
# and the fit came back converged = TRUE 0.24 short, with a warning that
# blamed `late.alpha` for a flat direction.

scale_fixture <- function(seed, s) {
  set.seed(seed)
  n <- 600
  x <- stats::rnorm(n)
  tt <- stats::rweibull(n, shape = 1.5, scale = 5 * exp(-0.5 * x / 1.5))
  cens <- stats::runif(n, 2, 12)
  data.frame(time = pmin(tt, cens), status = as.integer(tt <= cens),
             z = s * x)
}

scale_fit <- function(d) {
  warned <- character()
  fit <- withCallingHandlers(
    hazard(survival::Surv(time, status) ~ z, data = d, dist = "multiphase",
           phases = list(late = hzr_phase("g3", tau = 5, gamma = 1.5,
                                          alpha = 0.5, eta = 1,
                                          fixed = "eta", formula = ~ z)),
           fit = TRUE),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, warned = warned)
}

test_that("a covariate's units do not change the multiphase maximum (#416)", {
  for (seed in 3:4) {
    unit <- scale_fit(scale_fixture(seed, 1))
    big  <- scale_fit(scale_fixture(seed, 1e5))
    th_u <- unit$fit$fit$theta
    th_b <- big$fit$fit$theta

    # Premise: a fixed parameter, so the Nelder-Mead warm-up is the path
    # under test, and both fits report convergence.
    expect_true(isTRUE(unit$fit$fit$converged))
    expect_true(isTRUE(big$fit$fit$converged))

    # The maximum itself. Before the fix the 1e5 fit was 0.062 (seed 3) and
    # 0.242 (seed 4) lower.
    expect_lt(abs(big$fit$fit$objective - unit$fit$fit$objective), 1e-4)

    # The same estimates: the baseline unchanged, the coefficient divided by
    # the scale. Seed 4's stuck fit had log_mu -2.63 against -5.15.
    base <- c("late.log_mu", "late.log_tau", "late.gamma", "late.alpha")
    expect_equal(unname(th_b[base]), unname(th_u[base]), tolerance = 1e-3)
    expect_equal(unname(th_b[["late.z"]] * 1e5 / th_u[["late.z"]]), 1,
                 tolerance = 1e-3)

    # And no flat direction blamed on alpha.
    expect_false(any(grepl("late.alpha", big$warned, fixed = TRUE)))

    # The covariance comes back in theta: the coefficient's standard error
    # scales as the coefficient does.
    se_u <- sqrt(diag(stats::vcov(unit$fit)))
    se_b <- sqrt(diag(stats::vcov(big$fit)))
    expect_equal(unname(se_b[["late.z"]] * 1e5 / se_u[["late.z"]]), 1,
                 tolerance = 1e-3)
    expect_equal(unname(se_b[base]), unname(se_u[base]), tolerance = 1e-3)
  }
})

test_that("SAS's gradient test is computed in theta on either search", {
  # A search in u = theta / s reports the test SAS applies to theta, so the
  # polish decision and fit$fit$rel_gradient do not depend on which search
  # found the fit. The test itself depends on units, as SAS's does: it scales
  # each component by max(|theta|, 1), so for z in units of 1e5 the
  # coefficient's |theta| is floored at 1 while its gradient is 1e5 times
  # larger. At this optimum it reads 0.105 in theta and about 4e-6 in u.
  d <- scale_fixture(3, 1e5)
  seen <- NULL
  orig <- .hzr_optim_generic
  local_mocked_bindings(.hzr_optim_generic = function(...) {
    if (is.null(seen)) seen <<- list(...)
    orig(...)
  })
  fit <- scale_fit(d)$fit
  # Premise: the standardised search was kept.
  expect_identical(fit$fit$starts$coords[fit$fit$starts$best], "standardised")
  # The optimizer sees the free parameters only (eta is fixed).
  th <- fit$fit$theta[!as.logical(fit$fit$fixed_mask)]
  g <- seen$gradient_fn(th, seen$time, seen$status, seen$time_lower,
                        seen$time_upper, seen$x, weights = seen$weights,
                        sanitize = FALSE)
  expect_true(all(is.finite(g)))
  ll <- fit$fit$objective
  in_theta <- max(abs(g) * pmax(abs(th), 1)) / max(abs(ll), 1)
  expect_equal(fit$fit$rel_gradient, in_theta, tolerance = 1e-6)
  # The known positive: computed in u = theta / s, with s = 1 / sd(z) for
  # the coefficient and d/du = s * d/dtheta, the same point reads otherwise.
  s <- ifelse(names(th) == "late.z", 1 / sqrt(mean((d$z - mean(d$z))^2)), 1)
  in_u <- max(abs(g * s) * pmax(abs(th / s), 1)) / max(abs(ll), 1)
  expect_gt(in_theta / in_u, 100)
})

test_that("an error in the search not kept is still said (#416)", {
  # Each start is searched twice. When one errors and the other does not,
  # the start is usable, and the error is a defect the kept search hides.
  d <- scale_fixture(3, 1)
  orig <- .hzr_optim_generic
  local_mocked_bindings(.hzr_optim_generic = function(...) {
    if (!is.null(list(...)$coord_scale)) stop("planted u-search error")
    orig(...)
  })
  w <- testthat::capture_warnings(fit <- hazard(
    survival::Surv(time, status) ~ z, data = d, dist = "multiphase",
    phases = list(late = hzr_phase("g3", tau = 5, gamma = 1.5, alpha = 0.5,
                                   eta = 1, fixed = "eta", formula = ~ z)),
    fit = TRUE, control = list(n_starts = 1L)))
  expect_identical(fit$fit$starts$coords, "raw")
  hit <- grepl("one of the start's two searches", w, fixed = TRUE)
  expect_identical(sum(hit), 1L)
  expect_match(w[hit], "planted u-search error", fixed = TRUE)
})
