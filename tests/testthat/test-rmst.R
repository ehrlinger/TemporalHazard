# hzr_rmst(): area under the fitted survival curve, with its standard error
# (#572).

.rmst_data <- function() {
  withr::local_seed(572)
  x <- rep(0:1, 100)
  t <- stats::rexp(200, 0.1 * exp(0.7 * x))
  data.frame(t = pmin(t, 15), d = as.integer(t < 15), x = x,
             w = rep(1:2, each = 100), one = 1)
}

.rmst_exp <- function(...) {
  hazard(survival::Surv(t, d) ~ x, data = .rmst_data(), dist = "exponential",
         theta = c(log(0.1), 0), fit = TRUE, ...)
}

test_that("an exponential fit gives the closed-form area and its SE", {
  skip_if_not_installed("numDeriv")
  fit <- .rmst_exp()
  tau <- 10
  area <- function(th) {
    r <- exp(c(th[1], th[1] + th[2]))
    a <- (1 - exp(-r * tau)) / r
    c(a, a[2] - a[1])
  }
  got <- hzr_rmst(fit, tau, newdata = data.frame(x = 0:1), contrast = c(2, 1))
  th <- fit$fit$theta
  expect_equal(got$fit, area(th), tolerance = 1e-9)
  G <- numDeriv::jacobian(area, th)
  expect_equal(got$se.fit, sqrt(diag(G %*% fit$fit$vcov %*% t(G))),
               tolerance = 1e-6)
  expect_identical(got$profile, c("1", "2", "2 - 1"))
  expect_identical(got$tau, rep(10, 3))
  expect_equal(got$upper - got$fit, stats::qnorm(0.975) * got$se.fit)
  wide <- hzr_rmst(fit, tau, newdata = data.frame(x = 0:1), level = 0.99)
  expect_true(all(wide$lower < got$lower[1:2]))
})

test_that("a multiphase area and SE match an independent calculation", {
  skip_on_cran()
  data(avc, package = "TemporalHazard")
  avc <- stats::na.omit(avc)
  fit <- suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = avc, dist = "multiphase",
    phases = list(early = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                                    fixed = "shapes", formula = ~ mal),
                  constant = hzr_phase("constant")),
    fit = TRUE, control = list(n_starts = 1, conserve = FALSE)
  ))
  nd <- data.frame(mal = 0:1)
  got <- hzr_rmst(fit, 60, newdata = nd, contrast = c(2, 1))
  expect_true(all(is.finite(got$se.fit)))
  # The area again, by integrate() split at the steep start.
  area <- function(obj) {
    vapply(0:1, function(m) {
      s <- function(t) {
        stats::predict(obj, newdata = data.frame(time = t, mal = m),
                       type = "survival")
      }
      sum(mapply(function(a, b) stats::integrate(s, a, b, rel.tol = 1e-9)$value,
                 c(0, 0.05, 0.5, 5), c(0.05, 0.5, 5, 60)))
    }, 0)
  }
  a <- area(fit)
  expect_equal(got$fit, c(a, a[2] - a[1]), tolerance = 1e-6)
  # The gradient again, by moving each free parameter.
  free <- which(diag(fit$fit$vcov) > 0)
  G <- vapply(free, function(j) {
    moved <- function(h) {
      obj <- fit
      obj$fit$theta[[j]] <- obj$fit$theta[[j]] + h
      area(obj)
    }
    (moved(1e-4) - moved(-1e-4)) / 2e-4
  }, numeric(2))
  G <- rbind(G, G[2, ] - G[1, ])
  V <- fit$fit$vcov[free, free]
  expect_equal(got$se.fit, unname(sqrt(diag(G %*% V %*% t(G)))),
               tolerance = 1e-4)
  # The covariance between times matters here, so dropping it would show.
  rule <- .hzr_rmst_nodes(function(t) matrix(exp(-t), 1), 60)
  pr <- stats::predict(fit, newdata = data.frame(time = rule$t, mal = 0),
                       type = "survival", se.fit = TRUE)
  expect_lt(sqrt(sum((rule$w * pr$se.fit)^2)), 0.9 * got$se.fit[1])
})

test_that("a step in the curve is integrated to where it falls", {
  step <- function(t) rbind(ifelse(t < 1 / 3, 1, 0.25), exp(-t))
  rule <- .hzr_rmst_nodes(step, 2)
  expect_equal(as.numeric(step(rule$t) %*% rule$w),
               c(1 / 3 + 0.25 * 5 / 3, 1 - exp(-2)), tolerance = 1e-8)
})

test_that("a weighted fit gets the area and no standard error", {
  fit <- .rmst_exp(weights = w)
  expect_warning(got <- hzr_rmst(fit, 10, newdata = data.frame(x = 0)),
                 "no robust variance")
  expect_true(is.finite(got$fit))
  expect_true(all(is.na(got[c("se.fit", "lower", "upper")])))
  # Weights of 1 are no weights.
  expect_no_warning(one <- hzr_rmst(.rmst_exp(weights = one), 10,
                                    newdata = data.frame(x = 0)))
  expect_true(is.finite(one$se.fit))
})

test_that("tau past the follow-up warns, and bad arguments are refused", {
  fit <- .rmst_exp()
  nd <- data.frame(x = 0:1)
  expect_warning(hzr_rmst(fit, 40, nd), "past the last observed time")
  expect_error(hzr_rmst(fit, -1, nd), "'tau'")
  expect_error(hzr_rmst(fit, c(5, 10), nd), "'tau'")
  expect_error(hzr_rmst(fit, 10, cbind(nd, time = 1)), "'time' column")
  expect_error(hzr_rmst(fit, 10, nd, contrast = c(1, 3)), "it has 2 rows")
  expect_error(hzr_rmst(fit, 10, nd, contrast = c(1, 1)), "different")
  expect_error(hzr_rmst(1, 10), "hazard\\(\\) fit")
  # predict()'s own warning is given once, not once per refinement.
  expect_length(testthat::capture_warnings(hzr_rmst(fit, 10)), 1L)
})

test_that("a fall before the first node is not missed", {
  # Every node of the first panels sees 0, so the panels agree with each other.
  for (rate in c(1e5, 1e7)) {
    rule <- .hzr_rmst_nodes(function(t) matrix(exp(-rate * t), 1), 1)
    expect_lt(abs(sum(exp(-rate * rule$t) * rule$w) - 1 / rate), 1e-10)
  }
  # The same at the far end.
  late <- function(t) matrix(ifelse(t < 1 - 1e-4, 1, 0), 1)
  rule <- .hzr_rmst_nodes(late, 1)
  expect_lt(abs(sum(late(rule$t) * rule$w) - (1 - 1e-4)), 1e-8)
})

test_that("event weights other than 1 are refused", {
  set.seed(866)
  t <- stats::rexp(100, 0.2)
  d <- data.frame(time = pmin(t, 8), status = as.integer(t <= 8))
  fit <- function(ew) {
    hazard(survival::Surv(time, status) ~ 1, data = d, dist = "multiphase",
           phases = list(constant = hzr_phase("constant")), event_weights = ew,
           fit = TRUE)
  }
  expect_error(hzr_rmst(fit(rep(2, 100)), 5), "not the probability")
  # A censored row's event weight is never read, and 0 makes a row censored.
  same <- fit(ifelse(d$status == 1, 1, 7))
  expect_true(is.finite(hzr_rmst(same, 5)$fit))
  none <- fit(replace(rep(1, 100), which(d$status == 1)[1], 0))
  expect_true(is.finite(hzr_rmst(none, 5)$fit))
})
