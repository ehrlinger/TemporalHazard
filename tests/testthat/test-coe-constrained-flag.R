# A conserved multiphase fit with interval- or left-censored rows under
# objective = "likelihood" is constrained below the likelihood's maximum,
# and is flagged (#778, #754). Since #778 such data are not conserved by
# default, so every fit here that tests the flag asks for conserve = TRUE.
# Real fits, so skipped on CRAN.
skip_on_cran()

# The #778 data, with the early phase's shapes fixed to keep the fits quick.
coe_iv_data <- function() {
  set.seed(11)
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

coe_iv_phases <- list(
  early = hzr_phase("cdf", t_half = 0.3, nu = 1, m = 0.5, fixed = "shapes"),
  const = hzr_phase("constant"))

# Fit, keeping the hzr_coe_constrained warnings and muffling the rest.
coe_iv_fit <- function(d, ..., control = list()) {
  seen <- 0L
  fit <- withCallingHandlers(
    hazard(time = d$lo, status = d$st, time_upper = d$hi,
           dist = "multiphase", phases = coe_iv_phases, fit = TRUE,
           control = utils::modifyList(list(n_starts = 1L, conserve = TRUE),
                                       control), ...),
    warning = function(w) {
      if (inherits(w, "hzr_coe_constrained")) seen <<- seen + 1L
      invokeRestart("muffleWarning")
    })
  list(fit = fit, warned = seen)
}

test_that("a conserved likelihood fit with interval rows is flagged", {
  d <- coe_iv_data()
  expect_identical(sum(d$st == 2), 113L)
  con <- coe_iv_fit(d)
  mle <- coe_iv_fit(d, control = list(conserve = FALSE))
  sas <- coe_iv_fit(d, objective = "sas")

  # The premise: conserved, and below the unconserved maximum by more than
  # optimizer noise. Without it the flag would be a claim about nothing.
  expect_true(con$fit$spec$control$conserve_applied)
  expect_true(con$fit$fit$converged)
  expect_true(mle$fit$fit$converged)
  expect_gt(mle$fit$fit$objective - con$fit$fit$objective, 0.5)

  expect_true(con$fit$fit$conserve_constrained)
  expect_identical(con$warned, 1L)
  # The alternatives: no flag, no warning.
  expect_false(mle$fit$fit$conserve_constrained)
  expect_identical(mle$warned, 0L)
  expect_true(sas$fit$spec$control$conserve_applied)
  expect_false(sas$fit$fit$conserve_constrained)
  expect_identical(sas$warned, 0L)

  # print() and summary() say so, and name both alternatives; the other
  # fits print no such line.
  for (out in list(utils::capture.output(print(con$fit)),
                   utils::capture.output(print(summary(con$fit))))) {
    out <- paste(out, collapse = "\n")
    expect_match(out, "Conservation of Events: constrained", fixed = TRUE)
    expect_match(out, "control = list(conserve = FALSE)", fixed = TRUE)
    expect_match(out, "objective = \"sas\"", fixed = TRUE)
  }
  expect_true(summary(con$fit)$conserve_constrained)
  for (f in list(mle$fit, sas$fit)) {
    expect_no_match(paste(utils::capture.output(print(f)), collapse = "\n"),
                    "Conservation of Events: constrained", fixed = TRUE)
    expect_false(summary(f)$conserve_constrained)
  }
})

test_that("the warning names the alternatives", {
  w <- tryCatch(warning(.hzr_coe_constrained_condition()),
                warning = function(w) w)
  expect_s3_class(w, "hzr_coe_constrained")
  expect_match(conditionMessage(w), "control = list(conserve = FALSE)",
               fixed = TRUE)
  expect_match(conditionMessage(w), "objective = \"sas\"", fixed = TRUE)
  expect_null(.hzr_coe_constrained_line(FALSE))
  expect_null(.hzr_coe_constrained_line(NULL))
})

test_that("right-censored data and weight-0 interval rows are not flagged", {
  d <- coe_iv_data()
  # Every interval row read as an exact event: nothing to constrain.
  d_exact <- transform(d, st = ifelse(st == 2, 1, st), lo = hi)
  ex <- coe_iv_fit(d_exact)
  expect_true(ex$fit$spec$control$conserve_applied)
  expect_false(ex$fit$fit$conserve_constrained)
  expect_identical(ex$warned, 0L)
  # Interval rows present but all at weight 0: they do not enter the fit.
  w <- ifelse(d$st == 2, 0, 1)
  zw <- coe_iv_fit(d, weights = w)
  expect_true(zw$fit$spec$control$conserve_applied)
  expect_false(zw$fit$fit$conserve_constrained)
  expect_identical(zw$warned, 0L)
})

test_that("left-censored rows: flagged, and objective = 'sas' not offered", {
  d <- coe_iv_data()
  # Half the interval rows read as left-censored at their upper bound.
  iv <- which(d$st == 2)
  left <- iv[seq(1, length(iv), by = 2)]
  d$st[left] <- -1
  d$lo[left] <- d$hi[left]
  expect_identical(sum(d$st == -1), 57L)
  msgs <- character(0)
  fit <- withCallingHandlers(
    hazard(time = d$lo, status = d$st, time_upper = d$hi,
           dist = "multiphase", phases = coe_iv_phases, fit = TRUE,
           control = list(n_starts = 1L, conserve = TRUE)),
    warning = function(w) {
      if (inherits(w, "hzr_coe_constrained")) {
        msgs <<- c(msgs, conditionMessage(w))
      }
      invokeRestart("muffleWarning")
    })
  expect_true(fit$fit$conserve_constrained)
  expect_true(fit$fit$conserve_constrained_left)
  expect_length(msgs, 1L)
  expect_match(msgs, "does not accept the left-censored rows", fixed = TRUE)
  expect_no_match(msgs, "to conserve exactly, as SAS/C", fixed = TRUE)
  out <- paste(utils::capture.output(print(fit)), collapse = "\n")
  expect_match(out, "objective = \"sas\" refuses left rows", fixed = TRUE)
  # The interval-only fit offers it.
  expect_false(coe_iv_fit(coe_iv_data())$fit$fit$conserve_constrained_left)
  # Left rows at weight 0 do not constrain the fit, but objective = "sas"
  # still refuses them, so it is not offered either.
  zl <- coe_iv_fit(d, weights = ifelse(d$st == -1, 0, 1))
  expect_true(zl$fit$fit$conserve_constrained)
  expect_true(zl$fit$fit$conserve_constrained_left)
  expect_identical(zl$warned, 1L)
  expect_error(
    suppressWarnings(hazard(
      time = d$lo, status = d$st, time_upper = d$hi,
      weights = ifelse(d$st == -1, 0, 1), dist = "multiphase",
      phases = coe_iv_phases, fit = FALSE, objective = "sas")),
    "left")
})

test_that("hzr_stepwise() warns once on a constrained base", {
  set.seed(3)
  n <- 200
  d <- data.frame(time = rexp(n, 0.2), status = rbinom(n, 1, 0.8),
                  x = rnorm(n))
  fit <- suppressWarnings(hazard(
    survival::Surv(time, status) ~ 1, data = d, dist = "multiphase",
    phases = list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1,
                                    fixed = "shapes"),
                  const = hzr_phase("constant")),
    fit = TRUE, control = list(n_starts = 1L)))
  # Right-censored data: not constrained, so the flag is set by hand. Only
  # the check at the top of hzr_stepwise() is under test; the deliberately
  # invalid scope stops the screen right after it.
  expect_false(fit$fit$conserve_constrained)
  screen <- function(f, criterion) {
    msgs <- character(0)
    tryCatch(withCallingHandlers(
      hzr_stepwise(f, scope = ~ x, data = d, criterion = criterion,
                   max_steps = 1L, trace = FALSE),
      hzr_coe_constrained = function(w) {
        msgs <<- c(msgs, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) NULL)
    msgs
  }
  expect_length(screen(fit, "score"), 0L)
  fit$fit$conserve_constrained <- TRUE
  score <- screen(fit, "score")
  expect_length(score, 1L)
  expect_match(score, "score statistic also carries", fixed = TRUE)
  wald <- screen(fit, "wald")
  expect_length(wald, 1L)
  expect_match(wald, "Every fit in this screen is constrained", fixed = TRUE)
  expect_match(wald, "control = list(conserve = FALSE)", fixed = TRUE)
})

test_that("a refit's own constrained warning is dropped, others kept", {
  r <- .hzr_refit_capture({
    warning(.hzr_coe_constrained_condition())
    warning("kept")
    1
  })
  expect_identical(r$value, 1)
  expect_length(r$warnings, 1L)
  expect_identical(conditionMessage(r$warnings[[1L]]), "kept")
})
