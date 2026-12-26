# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# Multiphase entry time: `time_lower` on status 0/1 rows (issue #253) -------
#
# On a status 0 or 1 row, `time_lower` is the counting-process entry time only
# when 0 < time_lower < time. `time_lower == time` means no entry: that is the
# mixed-interval layout, where exact and right-censored rows carry
# time_lower = time and only status-2 rows carry a real interval lower bound.
# This is the rule dist = "weibull" has always applied. The multiphase path
# used to subtract H(time_lower) whenever `time_lower` was supplied, so
# time_lower = time made every row enter as it left: on avc the fit reported
# converged with a log-likelihood of +47915.76 against -211.4677 without it.

.mp_case <- function() {
  d <- stats::na.omit(avc)
  ph <- list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 0),
             constant = hzr_phase("constant"))
  list(
    time = d$int_dead, status = d$dead, phases = ph,
    phases_v = .hzr_validate_phases(ph),
    theta = c(log(0.35), log(0.19), 1.44, 1, log(0.03)),
    counts = c(early = 0L, constant = 0L),
    x_list = list(early = NULL, constant = NULL)
  )
}

.mp_logl <- function(k, theta, time_lower, status = k$status,
                     time_upper = NULL) {
  .hzr_logl_multiphase(theta, time = k$time, status = status,
                       time_lower = time_lower, time_upper = time_upper,
                       phases = k$phases_v, covariate_counts = k$counts,
                       x_list = k$x_list)
}

# Some rows genuine entries, some time_lower = time, the rest 0.
.mp_mixed <- function(k) {
  n <- length(k$time)
  tl <- rep(0, n)
  genuine <- seq(1, n, by = 3)
  at_exit <- seq(2, n, by = 3)
  tl[genuine] <- k$time[genuine] / 2
  tl[at_exit] <- k$time[at_exit]
  ref <- tl
  ref[at_exit] <- 0
  # The layout must actually contain all three kinds, or the test compares
  # nothing.
  stopifnot(any(tl > 0 & tl < k$time), any(tl == k$time & tl > 0),
            any(tl == 0))
  list(tl = tl, ref = ref)
}

test_that("(a) a fit with time_lower = time equals the fit with no time_lower", {
  k <- .mp_case()
  f0 <- .hzr_optim_multiphase(k$time, k$status, phases = k$phases)
  f1 <- .hzr_optim_multiphase(k$time, k$status, time_lower = k$time,
                              phases = k$phases)
  expect_lt(f1$value, 0)
  expect_equal(f1$value, f0$value, tolerance = 1e-6)
  expect_equal(unname(f1$par), unname(f0$par), tolerance = 1e-4)
  expect_equal(f0$value, -211.4677, tolerance = 1e-6)
})

test_that("(b) at fixed theta, time_lower = time gives the NULL logl exactly", {
  k <- .mp_case()
  ll_null <- .mp_logl(k, k$theta, NULL)
  expect_true(is.finite(ll_null))
  expect_identical(.mp_logl(k, k$theta, k$time), ll_null)
})

test_that("(c) mixed layout: time_lower = time rows read as entry 0", {
  k <- .mp_case()
  m <- .mp_mixed(k)
  ll_ref <- .mp_logl(k, k$theta, m$ref)
  expect_true(is.finite(ll_ref))
  expect_identical(.mp_logl(k, k$theta, m$tl), ll_ref)
  # And the genuine entries are still entries: the reference is not the
  # no-entry logl.
  expect_false(isTRUE(all.equal(ll_ref, .mp_logl(k, k$theta, NULL))))

  # The CoE adjustment conserves on the same entry-time scale. The constant
  # phase is the one that can absorb the discrepancy at this theta; with the
  # early phase CoE declines and returns theta unchanged, which would compare
  # nothing.
  fix_pos <- 5L
  total <- sum(k$status == 1)
  coe <- function(tl) {
    .hzr_conserve_events(k$theta, "constant", fix_pos, k$time, k$status,
                         k$phases_v, k$counts, k$x_list, total,
                         time_lower = tl)
  }
  adjusted <- coe(m$ref)
  expect_false(isTRUE(all.equal(adjusted[fix_pos], k$theta[fix_pos])))
  expect_identical(coe(m$tl), adjusted)
})

test_that("(d) a status-2 row carries no entry subtraction", {
  k <- .mp_case()
  th <- k$theta
  status <- c(1, 0, 2)
  time <- c(1.0, 2.0, 1.5)
  lower <- c(0.4, 0.5, 0.8)
  upper <- c(1.0, 2.0, 1.5)
  kk <- list(time = time, phases_v = k$phases_v, counts = k$counts,
             x_list = k$x_list)
  ll <- .mp_logl(kk, th, lower, status = status, time_upper = upper)
  H <- function(t) {
    .hzr_multiphase_cumhaz(t, th, k$phases_v, k$counts, k$x_list)
  }
  h1 <- .hzr_multiphase_hazard(1.0, th, k$phases_v, k$counts, k$x_list)
  hand <- (log(h1) - (H(1.0) - H(0.4))) - (H(2.0) - H(0.5)) +
    log(exp(-H(0.8)) - exp(-H(1.5)))
  expect_equal(ll, hand, tolerance = 1e-12)
})

test_that("(e) gradient and Hessian match numDeriv on the mixed layout", {
  skip_if_not_installed("numDeriv")
  k <- .mp_case()
  m <- .mp_mixed(k)
  for (nm in c("mixed", "at exit")) {
    tl <- if (nm == "mixed") m$tl else k$time
    f <- function(p) .mp_logl(k, p, tl)
    g <- .hzr_gradient_multiphase(k$theta, time = k$time, status = k$status,
                                  time_lower = tl, phases = k$phases_v,
                                  covariate_counts = k$counts,
                                  x_list = k$x_list)
    expect_equal(g, numDeriv::grad(f, k$theta), tolerance = 1e-5, info = nm)
    hs <- .hzr_hessian_multiphase(k$theta, time = k$time, status = k$status,
                                  time_lower = tl, phases = k$phases_v,
                                  covariate_counts = k$counts,
                                  x_list = k$x_list)
    expect_false(is.null(hs), info = nm)
    expect_equal(unname(hs), numDeriv::hessian(function(p) -f(p), k$theta),
                 tolerance = 1e-4, info = nm)
    # The analytic derivatives also agree with the reference layout's.
    if (nm == "mixed") {
      expect_equal(g, .hzr_gradient_multiphase(
        k$theta, time = k$time, status = k$status, time_lower = m$ref,
        phases = k$phases_v, covariate_counts = k$counts, x_list = k$x_list),
        tolerance = 1e-12)
    }
  }
})

test_that("(f) genuine left truncation is unchanged", {
  # Every entry here is 0 < time_lower < time, so it reads as an entry under
  # both the old rule and #253's. The anchors below were computed on 9fd3dba,
  # the commit before the #253 fix, and re-checked identical on c0d4cfd, on
  # main (76d3e99) and on the merge. The gradient and Hessian are pinned at
  # m = 0.5, not at m = 0: log L has a kink in m at 0 (slopes +/-3.9557), so
  # a derivative there depends on the finite-difference stencil (#251, #260
  # made it one-sided). numDeriv checks each derivative independently.
  set.seed(1)
  n <- 60
  time <- stats::rexp(n, 0.5) + 0.2
  status <- stats::rbinom(n, 1, 0.7)
  entry <- time * stats::runif(n, 0.1, 0.8)
  stopifnot(all(entry > 0 & entry < time))
  ph <- list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 0),
             constant = hzr_phase("constant"))
  k <- list(time = time, phases_v = .hzr_validate_phases(ph),
            counts = c(early = 0L, constant = 0L),
            x_list = list(early = NULL, constant = NULL))
  ll <- function(th) .mp_logl(k, th, entry, status = status)

  # The log-likelihood is well defined at m = 0.
  th0 <- c(log(0.3), log(1), 1, 0, log(0.1))
  expect_equal(ll(th0), -95.187915824810, tolerance = 1e-12)

  th <- c(log(0.3), log(1), 1, 0.5, log(0.1))
  g <- .hzr_gradient_multiphase(th, time, status, time_lower = entry,
                                phases = k$phases_v,
                                covariate_counts = k$counts,
                                x_list = k$x_list)
  expect_equal(g, c(12.238301562562, 1.483456049285, -9.365029543009,
                    -3.310708925120, 24.591058283363), tolerance = 1e-10)
  # numDeriv is a Suggests; the pins above and below run without it.
  has_numderiv <- requireNamespace("numDeriv", quietly = TRUE)
  if (has_numderiv) {
    expect_equal(g, numDeriv::grad(ll, th), tolerance = 1e-6)
  }
  hs <- .hzr_hessian_multiphase(th, time, status, time_lower = entry,
                                phases = k$phases_v,
                                covariate_counts = k$counts,
                                x_list = k$x_list)
  # Entries in the shape parameters carry finite-difference error, and on CI
  # they differ from these macOS values by up to 1.8e-7 relative (Ubuntu), so
  # each entry is compared relatively at 1e-5. An entry-time change moves
  # them by order 1. No pinned entry is near 0.
  hs_pin <- c(
    -5.284353813771, -1.801259348636, 6.218739881821, 3.866407104660,
    1.467275795528, -7.003725435493, 1.041266887820, 2.387702552874,
    0.144978579487, -0.987020763633, 8.920178183938, 1.818804685909,
    -6.336448265620, -1.983477842486, -2.385362400030)
  expect_lt(max(abs(hs[upper.tri(hs, diag = TRUE)] / hs_pin - 1)), 1e-5)
  if (has_numderiv) {
    expect_equal(unname(hs), numDeriv::hessian(function(p) -ll(p), th),
                 tolerance = 1e-4)
  }

  ft <- suppressWarnings(
    .hzr_optim_multiphase(time, status, time_lower = entry, phases = ph))
  # Optimizer end points are pinned loosely: BFGS can stop at slightly
  # different points on the five CI platforms.
  expect_equal(ft$value, -61.048341005835724, tolerance = 1e-6)
  # log_mu, log_t_half, nu and log_mu: m sits at ~6e-10, where a relative
  # comparison is meaningless, so it is checked on its own absolute scale.
  # The second search (#589) moves the others by up to 1e-4 at an equal
  # log-likelihood; an entry-time change moves them by far more.
  expect_equal(unname(ft$par[c(1, 2, 3, 5)]),
               c(-0.87430560608249352, -0.42697704500116312,
                 0.40509325865065615, -0.50755433855562759),
               tolerance = 1e-3)
  expect_lt(abs(ft$par[4]), 1e-6)
})

# An entry at exactly 0 is no entry, at every shape (#753) -------------------
#
# Every row without an entry is evaluated at time 0, and the code relied on
# H(0) = 0 to make that a no-op. The decomposition clamps 0 to
# .Machine$double.xmin, which is 0 to working precision for an ordinary shape
# but not for an extreme one: with nu near 50, G depends on t only through
# t^(1/nu), and G(double.xmin) is about 0.16. A fit reached this shape (the
# #750 reprex). Each row given time_lower = 0 then subtracted H(0) from the
# log-likelihood, silently.

.g0_case <- function() {
  set.seed(3)
  n <- 60
  time <- stats::rexp(n, 0.3) + 0.01
  list(
    time = time, status = rep(c(1, 0, 0), length.out = n),
    phases = list(early = hzr_phase("cdf", t_half = 1, nu = 1, m = 1),
                  const = hzr_phase("constant")),
    # log_mu, log(t_half), nu, m of the early phase; log_mu of the constant.
    theta = c(log(0.01), -78.729892, 52.584841, 10.592188, log(0.1)),
    counts = c(early = 0L, const = 0L),
    x_list = list(early = NULL, const = NULL)
  )
}

test_that("(g) H(0) is 0 at an extreme shape, where G(double.xmin) is not (#753)", {
  k <- .g0_case()
  # The premise: the decomposition at its clamped time is far from 0 here.
  expect_gt(hzr_decompos(0, t_half = exp(k$theta[2]), nu = k$theta[3],
                         m = k$theta[4])$G, 0.1)
  H <- .hzr_multiphase_cumhaz(c(0, 1), k$theta, k$phases, k$counts, k$x_list,
                              per_phase = TRUE)
  expect_identical(H$total[1], 0)
  expect_identical(H$early[1], 0)
  expect_gt(H$total[2], 0)
})

test_that("(h) time_lower = 0 gives the no-entry logl at an extreme shape (#753)", {
  k <- .g0_case()
  ll <- function(lo) {
    .hzr_logl_multiphase(k$theta, k$time, k$status, time_lower = lo,
                         phases = k$phases, covariate_counts = k$counts,
                         x_list = k$x_list)
  }
  none <- ll(NULL)
  expect_true(is.finite(none))
  expect_identical(ll(rep(0, length(k$time))), none)
})

test_that("(i) the gradient at an extreme shape differentiates that logl (#753)", {
  skip_if_not_installed("numDeriv")
  k <- .g0_case()
  # One genuine entry, so the gradient's start-time terms run; every other
  # row enters at 0.
  lo <- rep(0, length(k$time))
  lo[2] <- k$time[2] / 2
  f <- function(p) {
    .hzr_logl_multiphase(p, k$time, k$status, time_lower = lo,
                         phases = k$phases, covariate_counts = k$counts,
                         x_list = k$x_list)
  }
  # The reference never evaluates anything at time 0: the no-entry logl plus
  # row 2's own +H(entry) term (row 2 is right-censored).
  expect_identical(k$status[2], 0)
  ref <- function(p) {
    .hzr_logl_multiphase(p, k$time, k$status, phases = k$phases,
                         covariate_counts = k$counts, x_list = k$x_list) +
      .hzr_multiphase_cumhaz(lo[2], p, k$phases, k$counts, k$x_list)
  }
  expect_equal(f(k$theta), ref(k$theta), tolerance = 1e-12)
  g <- .hzr_gradient_multiphase(k$theta, k$time, k$status, time_lower = lo,
                                phases = k$phases, covariate_counts = k$counts,
                                x_list = k$x_list)
  num <- numDeriv::grad(ref, k$theta, method.args = list(d = 1e-4))
  expect_lt(max(abs(g - num) / pmax(1, abs(num))), 1e-6)
})

test_that("(j) the Hessian's start terms come only from rows with an entry (#753)", {
  k <- .g0_case()
  lo <- rep(0, length(k$time))
  lo[2] <- k$time[2] / 2
  hz <- function(idx, l) {
    .hzr_hessian_multiphase(k$theta, k$time[idx], k$status[idx],
                            time_lower = l, phases = k$phases,
                            covariate_counts = k$counts, x_list = k$x_list)
  }
  all_rows <- seq_along(k$time)
  # The start terms add row by row. Rows entering at 0 add nothing, so the
  # full data's start terms are row 2's alone. (numDeriv is no reference at
  # this shape: its Hessian of H is itself off by about 20%.)
  h_all <- hz(all_rows, NULL)
  full <- hz(all_rows, lo) - h_all
  one <- hz(2L, lo[2]) - hz(2L, NULL)
  expect_gt(max(abs(one)), 0.01)
  # Summing over rows rounds at eps times the Hessians' size, so the bound
  # scales with them; an absolute 1e-12 failed on Windows (#767).
  expect_lt(max(abs(full - one)), 64 * .Machine$double.eps * max(abs(h_all)))
})

test_that("(k) a g3 phase also enters at 0 with nothing subtracted (#753)", {
  skip_if_not_installed("numDeriv")
  # G3 at its clamped time is not 0 at an extreme shape either.
  expect_gt(hzr_decompos_g3(0, tau = 1e-30, gamma = 0.02, alpha = 1,
                            eta = 1)$G3, 1e-6)
  k <- .g0_case()
  k$phases <- list(late = hzr_phase("g3", tau = 1, gamma = 1, alpha = 1,
                                    eta = 1),
                   const = hzr_phase("constant"))
  # log_mu, log(tau), gamma, alpha, eta of the g3 phase; log_mu of the
  # constant.
  k$theta <- c(0, log(1e-30), 0.02, 1, 1, log(0.1))
  k$counts <- c(late = 0L, const = 0L)
  k$x_list <- list(late = NULL, const = NULL)
  args <- list(status = k$status, phases = k$phases,
               covariate_counts = k$counts, x_list = k$x_list)
  ll <- function(p, lo, idx = seq_along(k$time)) {
    .hzr_logl_multiphase(p, k$time[idx], k$status[idx], time_lower = lo,
                         phases = k$phases, covariate_counts = k$counts,
                         x_list = k$x_list)
  }
  expect_identical(ll(k$theta, rep(0, length(k$time))), ll(k$theta, NULL))

  lo <- rep(0, length(k$time))
  lo[2] <- k$time[2] / 2
  ref <- function(p) {
    ll(p, NULL) +
      .hzr_multiphase_cumhaz(lo[2], p, k$phases, k$counts, k$x_list)
  }
  g <- .hzr_gradient_multiphase(k$theta, k$time, k$status, time_lower = lo,
                                phases = k$phases, covariate_counts = k$counts,
                                x_list = k$x_list)
  num <- numDeriv::grad(ref, k$theta, method.args = list(d = 1e-4))
  expect_lt(max(abs(g - num) / pmax(1, abs(num))), 1e-6)

  hz <- function(idx, l) {
    .hzr_hessian_multiphase(k$theta, k$time[idx], k$status[idx],
                            time_lower = l, phases = k$phases,
                            covariate_counts = k$counts, x_list = k$x_list)
  }
  all_rows <- seq_along(k$time)
  h_all <- hz(all_rows, NULL)
  full <- hz(all_rows, lo) - h_all
  one <- hz(2L, lo[2]) - hz(2L, NULL)
  expect_gt(max(abs(one)), 0.01)
  # Relative, as in (j): this Hessian is about 1e6, where an absolute 1e-12
  # is below double precision (#767).
  expect_lt(max(abs(full - one)), 64 * .Machine$double.eps * max(abs(h_all)))
})

test_that("(l) predict()'s Jacobian at time 0 is 0, as its H is (#753)", {
  skip_if_not_installed("numDeriv")
  k <- .g0_case()
  t <- c(0, 1)
  J <- .hzr_predict_jacobian_multiphase(k$theta, t, k$phases, k$counts,
                                        k$x_list, length(k$theta))
  # The Jacobian differentiates the cumulative hazard predict() reports.
  num <- numDeriv::jacobian(function(p) {
    .hzr_multiphase_cumhaz(t, p, k$phases, k$counts, k$x_list)
  }, k$theta, method.args = list(d = 1e-4))
  expect_identical(unname(J[1, ]), rep(0, length(k$theta)))
  expect_gt(max(abs(J[2, ])), 0)
  expect_lt(max(abs(J - num) / pmax(1, abs(num))), 1e-6)
})
