# Multiphase fits and a stepwise run: too slow for the CRAN check budget.
skip_on_cran()

# hzr_score_candidates() and hzr_stepwise()$step_tables: SAS PROC HAZARD's
# "Summary of Variables not in the Model (Based on Q Statistics)" and
# "Summary of Variables in the Model".

.sc_ctl <- list(n_starts = 1L, maxit = 500L)

# Early (shapes fixed) + constant phases, `age` in the early phase.
.sc_base <- function() {
  data("avc", package = "TemporalHazard", envir = environment())
  set.seed(1L)
  fit0 <- hazard(
    Surv(int_dead, dead) ~ 1, data = avc, dist = "multiphase",
    phases = list(
      early    = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1,
                           fixed = "shapes"),
      constant = hzr_phase("constant")),
    fit = TRUE, control = .sc_ctl)
  fit <- .hzr_refit_with_scope(fit0, action = "add", var = "age",
                               phase = "early", data = avc,
                               control = .sc_ctl)
  list(fit = fit, data = avc)
}

# One Newton step of the EXTENDED model's log-likelihood from (theta_hat, 0),
# by numerical derivatives of a likelihood built from the refit's own design.
# Nothing here goes through the score code's expansion of the candidate.
.sc_newton <- function(base, var, phase, data) {
  ext <- .hzr_refit_with_scope(base, action = "add", var = var,
                               phase = phase, data = data, control = .sc_ctl)
  nm <- names(ext$fit$theta)
  par0 <- stats::setNames(rep(0, length(nm)), nm)
  par0[names(base$fit$theta)] <- base$fit$theta
  free <- !ext$fit$fixed_mask
  d <- ext$data
  ll <- function(p) {
    th <- par0
    th[free] <- p
    .hzr_logl_multiphase(
      th, time = d$time, status = d$status, time_lower = d$time_lower,
      time_upper = d$time_upper, x = d$x, weights = d$weights,
      phases = ext$fit$phases, covariate_counts = ext$fit$covariate_counts,
      x_list = ext$fit$x_list)
  }
  g <- numDeriv::grad(ll, par0[free])
  info <- -numDeriv::hessian(ll, par0[free])
  b <- which(nm[free] == paste0(phase, ".", var))
  stopifnot(length(b) == 1L)
  step <- solve(info, g)[b]
  se <- sqrt(solve(info)[b, b])
  c(estimate = step, std_error = se, z_stat = step / se)
}

test_that("estimate, se and z are one Newton step from beta = 0", {
  skip_if_not_installed("numDeriv")
  o <- .sc_base()
  tab <- hzr_score_candidates(
    o$fit, scope = list(early = ~ mal + com_iv, constant = ~ mal + opmos),
    data = o$data)

  for (cell in list(c("mal", "constant"), c("opmos", "constant"),
                    c("com_iv", "early"))) {
    row <- tab[tab$variable == cell[1] & tab$phase == cell[2], ]
    expect_identical(nrow(row), 1L)
    hand <- .sc_newton(o$fit, cell[1], cell[2], o$data)
    expect_equal(row$estimate, hand[["estimate"]], tolerance = 1e-3)
    expect_equal(row$std_error, hand[["std_error"]], tolerance = 1e-3)
    expect_equal(row$z_stat, hand[["z_stat"]], tolerance = 1e-3)
  }
  # The columns hang together: Q = z^2, p is Q's on 1 df, and se is positive
  # while z carries the estimate's sign, as SAS prints them.
  expect_equal(tab$q_stat, tab$z_stat^2)
  expect_equal(tab$p_value, stats::pchisq(tab$q_stat, 1, lower.tail = FALSE))
  expect_true(all(tab$std_error > 0))
  expect_identical(sign(tab$z_stat), sign(tab$estimate))
  # Not a constant: the four candidates were scored separately.
  expect_identical(length(unique(tab$z_stat)), 4L)
})

test_that("rows follow scope, phase by phase, and skip what a phase holds", {
  o <- .sc_base()
  tab <- hzr_score_candidates(
    o$fit, scope = list(early = ~ mal + age + com_iv, constant = ~ opmos),
    data = o$data)
  # `age` is in the early phase already, so it is not offered there.
  expect_identical(tab$phase, c("early", "early", "constant"))
  expect_identical(tab$variable, c("mal", "com_iv", "opmos"))
  expect_named(tab, c("phase", "variable", "estimate", "std_error", "z_stat",
                      "p_value", "q_stat", "reason"))
  # A phase left out is not scored.
  only <- hzr_score_candidates(o$fit, scope = list(constant = ~ mal),
                               data = o$data)
  expect_identical(only$phase, "constant")
})

test_that("a candidate that cannot be scored keeps its row and its reason", {
  o <- .sc_base()
  d <- o$data
  d$flat <- 1
  d$age_copy <- d$age
  tab <- hzr_score_candidates(
    o$fit, scope = list(early = ~ flat + age_copy + mal), data = d)
  expect_identical(tab$variable, c("flat", "age_copy", "mal"))
  expect_identical(tab$reason, c("constant", "collinear", NA))
  expect_true(all(is.na(tab$z_stat[1:2])))
  expect_true(all(is.na(tab$estimate[1:2])))
  expect_false(is.na(tab$z_stat[3]))
})

test_that("a diverging coefficient keeps its estimate and warns", {
  skip_if_not_installed("numDeriv")
  o <- .sc_base()
  d <- o$data
  set.seed(99L)
  d$agee <- d$age + stats::rnorm(nrow(d), sd = 0.01)
  # Moved off its optimum, as a failed refit leaves a model: the implied
  # coefficient of a near-copy of `age` runs far past 50 (#134).
  broken <- o$fit
  broken$fit$theta[1] <- broken$fit$theta[1] + 0.25
  expect_warning(
    tab <- hzr_score_candidates(broken, scope = list(early = ~ agee + mal),
                                data = d),
    class = "hzr_score_strong_unscored")
  row <- tab[tab$variable == "agee", ]
  expect_identical(row$reason, "coefficient_diverging")
  expect_gt(abs(row$estimate), 50)
  expect_true(is.na(row$std_error) && is.na(row$z_stat) && is.na(row$p_value))
})

test_that("no candidate gives a zero-row table of the same shape", {
  o <- .sc_base()
  tab <- hzr_score_candidates(o$fit, scope = list(early = ~ age),
                              data = o$data)
  expect_identical(nrow(tab), 0L)
  expect_named(tab, c("phase", "variable", "estimate", "std_error", "z_stat",
                      "p_value", "q_stat", "reason"))
})

test_that("a single-distribution model is scored, phase NA", {
  data("avc", package = "TemporalHazard", envir = environment())
  d <- stats::na.omit(avc)
  fit <- hazard(survival::Surv(int_dead, dead) ~ age, data = d,
                dist = "weibull", fit = TRUE,
                theta = c(mu = 0.01, nu = 0.5, 0))
  tab <- hzr_score_candidates(fit, scope = ~ mal + com_iv, data = d)
  expect_identical(tab$variable, c("mal", "com_iv"))
  expect_true(all(is.na(tab$phase)))
  # The score's one step agrees in sign with the refit and the two z's are
  # close for a modest effect.
  ref <- hazard(survival::Surv(int_dead, dead) ~ age + mal, data = d,
                dist = "weibull", fit = TRUE,
                theta = c(mu = 0.01, nu = 0.5, 0, 0))
  s <- summary(ref)$coefficients
  wald_z <- s[nrow(s), "z_stat"]
  expect_identical(sign(tab$z_stat[1]), sign(wald_z))
  expect_equal(tab$z_stat[1], wald_z, tolerance = 0.15)
})

test_that("refuses an unconverged fit and a missing data frame", {
  o <- .sc_base()
  bad <- o$fit
  bad$fit$converged <- FALSE
  expect_error(hzr_score_candidates(bad, data = o$data), "converged")
  expect_error(hzr_score_candidates(o$fit), "data frame")
})

test_that("hzr_stepwise() keeps both tables for every step", {
  skip_if_not_installed("numDeriv")
  o <- .sc_base()
  scope <- list(early = ~ mal + com_iv + opmos,
                constant = ~ mal + com_iv + opmos)
  sw <- suppressWarnings(hzr_stepwise(
    o$fit, scope = scope, data = o$data, direction = "forward",
    criterion = "score", slentry = 0.05, trace = FALSE, control = .sc_ctl))
  tabs <- sw$step_tables
  n_steps <- nrow(sw$steps)
  expect_gt(n_steps, 0L)
  expect_identical(names(tabs), as.character(0:n_steps))
  expect_identical(tabs[["0"]]$action, "base")
  expect_identical(vapply(tabs[-1], `[[`, "", "variable"), sw$steps$variable,
                   ignore_attr = TRUE)

  # Step 0's not-in-model table is hzr_score_candidates() on the base model.
  direct <- hzr_score_candidates(o$fit, scope = scope, data = o$data)
  nim0 <- tabs[["0"]]$not_in_model
  expect_identical(nrow(nim0), 6L)
  expect_equal(nim0[, c("phase", "variable", "estimate", "std_error",
                        "z_stat", "p_value")],
               direct[, c("phase", "variable", "estimate", "std_error",
                          "z_stat", "p_value")])
  # The candidate that entered at step 1 is that table's smallest p-value.
  scored <- nim0[!is.na(nim0$p_value), ]
  best <- scored[which.min(scored$p_value), ]
  expect_identical(c(best$variable, best$phase),
                   c(sw$steps$variable[1], sw$steps$phase[1]))
  # ... and it is not offered again at the next step, in that phase.
  nim1 <- tabs[["1"]]$not_in_model
  expect_false(any(nim1$variable == best$variable & nim1$phase == best$phase))

  # The final model's in-model table is its estimated parameters: fixed
  # shapes are left out, the entered coefficients are in.
  last <- tabs[[length(tabs)]]$in_model
  free <- names(sw$fit$theta)[!sw$fit$fixed_mask]
  expect_identical(last$parameter, free)
  expect_equal(last$estimate, unname(sw$fit$theta[free]))
  expect_true(all(last$std_error > 0))
  expect_true(all(c("early", "constant") %in% last$phase))
})

test_that("under criterion = 'wald' each row carries its refit's estimate", {
  # A single-distribution theta is named by its starting values, and the
  # entered coefficient by position (`beta2`): a lookup by name found
  # nothing and left every estimate NA beside a real z (#304's shape).
  data("avc", package = "TemporalHazard", envir = environment())
  d <- stats::na.omit(avc)
  base <- hazard(survival::Surv(int_dead, dead) ~ age, data = d,
                 dist = "weibull", fit = TRUE,
                 theta = c(mu = 0.01, nu = 0.5, age = 0))
  sw <- suppressWarnings(hzr_stepwise(
    base, scope = ~ mal + com_iv, data = d, direction = "forward",
    criterion = "wald", slentry = 1e-12, trace = FALSE))
  nim <- sw$step_tables[["0"]]$not_in_model
  expect_identical(nim$variable, c("mal", "com_iv"))
  ref <- hazard(survival::Surv(int_dead, dead) ~ age + mal, data = d,
                dist = "weibull", fit = TRUE,
                theta = c(mu = 0.01, nu = 0.5, age = 0, mal = 0))
  s <- summary(ref)$coefficients
  expect_equal(nim$estimate[1], s[nrow(s), "estimate"], tolerance = 1e-4)
  expect_equal(nim$std_error[1], s[nrow(s), "std_error"], tolerance = 1e-4)
  expect_true(all(is.finite(nim$estimate) & is.finite(nim$std_error)))
  expect_equal(nim$z_stat, nim$estimate / nim$std_error)
})

test_that("a step with no candidate left gives a zero-row table, not NULL", {
  data("avc", package = "TemporalHazard", envir = environment())
  d <- stats::na.omit(avc)
  base <- hazard(survival::Surv(int_dead, dead) ~ age, data = d,
                 dist = "weibull", fit = TRUE,
                 theta = c(mu = 0.01, nu = 0.5, age = 0))
  sw <- suppressWarnings(hzr_stepwise(
    base, scope = ~ mal, data = d, direction = "forward",
    criterion = "score", slentry = 0.99, trace = FALSE))
  expect_identical(sw$steps$variable, "mal")
  last <- sw$step_tables[["1"]]$not_in_model
  expect_false(is.null(last))
  expect_identical(nrow(last), 0L)
})
