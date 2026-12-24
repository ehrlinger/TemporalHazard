# A single-distribution fit started where the likelihood is not defined
# (#486). The optimizer clamps a non-finite objective to 1e10, so from such a
# start it stops at once with convergence 0, and the fit read as converged
# with log-likelihood -1e10 and the start for estimates. Each family below
# reproduced that on main; each sane start is the known positive.

infeasible_486 <- list(
  exponential = 800,
  weibull     = c(1e10, 1e10),
  lognormal   = c(0, -800),
  # beta overflows. c(0, 8), past the old cutoff, is evaluated since #535.
  loglogistic = c(0, 800)
)
sane_486 <- list(
  exponential = -3,
  weibull     = c(0.1, 1),
  lognormal   = c(1, 0.5),
  loglogistic = c(-1, 1)
)

fit_486 <- function(dist, theta) {
  data(avc, package = "TemporalHazard", envir = environment())
  classes <- character()
  fit <- withCallingHandlers(
    hazard(survival::Surv(int_dead, dead) ~ 1, data = avc, dist = dist,
           theta = theta, fit = TRUE),
    warning = function(w) {
      classes <<- c(classes, class(w)[1L])
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, classes = classes,
       printed = utils::capture.output(print(fit)),
       summarised = utils::capture.output(print(summary(fit))))
}

expect_infeasible_486 <- function(dist) {
  res <- fit_486(dist, infeasible_486[[dist]])
  f <- res$fit
  expect_identical(f$fit$converged, FALSE)
  expect_identical(f$fit$objective, NA_real_)
  expect_identical(sum(res$classes == "hzr_infeasible_start"), 1L)
  # print() shows no log-likelihood line without an objective; the record
  # names the cause. summary() shows the convergence flag.
  expect_match(res$printed,
               "standard_errors: the optimizer ended where the likelihood is not defined",
               fixed = TRUE, all = FALSE)
  expect_match(res$summarised, "converged:\\s+FALSE", all = FALSE)
  # print() says so too, with the cause (#513); it showed neither line.
  expect_match(res$printed,
               paste0("^  converged: +FALSE: the optimizer ended where the ",
                      "likelihood is not defined \\(the starting values are ",
                      "infeasible\\)$"),
               all = FALSE)
  shown <- c(res$printed, res$summarised)
  expect_false(any(grepl("log-lik", shown, fixed = TRUE)))
  expect_false(any(grepl("-1e+10", shown, fixed = TRUE)))
}

expect_sane_486 <- function(dist) {
  res <- fit_486(dist, sane_486[[dist]])
  expect_identical(res$fit$fit$converged, TRUE)
  expect_true(is.finite(res$fit$fit$objective))
  expect_lt(abs(res$fit$fit$objective), 1e10)
  expect_identical(sum(res$classes == "hzr_infeasible_start"), 0L)
  # The probe reads real output: a converged fit prints both lines.
  expect_match(res$summarised, "converged:\\s+TRUE", all = FALSE)
  expect_match(res$printed, "log-lik:", fixed = TRUE, all = FALSE)
}

test_that("an exponential fit started at the clamp is not converged (#486)", {
  expect_infeasible_486("exponential")
  expect_sane_486("exponential")
})

test_that("a weibull fit started at the clamp is not converged (#486)", {
  expect_infeasible_486("weibull")
  expect_sane_486("weibull")
})

test_that("a lognormal fit started at the clamp is not converged (#486)", {
  expect_infeasible_486("lognormal")
  expect_sane_486("lognormal")
})

test_that("a loglogistic fit started at the clamp is not converged (#486)", {
  expect_infeasible_486("loglogistic")
  expect_sane_486("loglogistic")
  # A start past the old cutoff now fits, and to the same maximum (#535).
  far <- fit_486("loglogistic", c(0, 8))$fit
  expect_true(far$fit$converged)
  expect_equal(far$fit$objective,
               fit_486("loglogistic", sane_486$loglogistic)$fit$fit$objective)
})

test_that("a multiphase start at the clamp is still recorded as infeasible (#486)", {
  # The multiphase path opts out of the single-distribution marking: it asks
  # the likelihood itself and records the start in `starts`, and with one
  # start and none usable it stops, naming why.
  data(avc, package = "TemporalHazard", envir = environment())
  expect_error(
    suppressWarnings(hazard(
      survival::Surv(int_dead, dead) ~ 1, data = avc, dist = "multiphase",
      phases = list(constant = hzr_phase("constant")),
      theta = 800, fit = TRUE, control = list(n_starts = 1L)
    )),
    "1 ended where the likelihood is not defined, 0 returned a non-finite",
    fixed = TRUE
  )
})

test_that("predict() on an infeasible fit warns that it predicts from non-estimates (#513)", {
  # It returned survival 0 and cumulative hazard Inf from the starting
  # values, with no warning of its own. It warns, as a fit = FALSE model
  # does, and still returns the values: the policy predict() already has for
  # parameters that are not estimates.
  data(avc, package = "TemporalHazard", envir = environment())
  nd <- data.frame(time = c(1, 5))
  for (dist in c("exponential", "weibull")) {
    bad <- fit_486(dist, infeasible_486[[dist]])$fit
    expect_identical(bad$fit$converged, FALSE)
    classes <- character()
    surv <- withCallingHandlers(
      predict(bad, newdata = nd, type = "survival"),
      warning = function(w) {
        classes <<- c(classes, class(w)[1L])
        invokeRestart("muffleWarning")
      }
    )
    expect_identical(classes, "hzr_infeasible_prediction")
    expect_length(surv, nrow(nd))
    # The message carries the fit's own reason.
    expect_warning(predict(bad, newdata = nd, type = "cumulative_hazard"),
                   "(the starting values are infeasible). These predictions",
                   fixed = TRUE, class = "hzr_infeasible_prediction")
    # The known positive: a converged fit predicts without it.
    good <- fit_486(dist, sane_486[[dist]])$fit
    expect_no_warning(predict(good, newdata = nd, type = "survival"))
    # Not converged but with an objective (an iteration limit, say) is a
    # fit that stopped early, not one without a likelihood: no warning.
    early <- good
    early$fit$converged <- FALSE
    expect_no_warning(predict(early, newdata = nd, type = "survival"))
  }
})

test_that("print() and predict() name a cause for an object that recorded none (#513)", {
  # An object without the recorded reason still says why it has no
  # objective, in #486's words.
  bad <- fit_486("exponential", infeasible_486[["exponential"]])$fit
  bad$fit$rel_gradient_reason <- NULL
  expect_match(utils::capture.output(print(bad)),
               "^  converged: +FALSE: the optimizer ended where the likelihood is not defined$",
               all = FALSE)
  expect_warning(predict(bad, newdata = data.frame(time = 1),
                         type = "survival"),
                 "did not converge: the optimizer ended where the likelihood is not defined. These",
                 fixed = TRUE, class = "hzr_infeasible_prediction")
})

test_that("hzr_gof() and hzr_deciles() warn once on an infeasible fit (#513)", {
  # Each calls predict() more than once, and each call warned: the user read
  # the same warning twice.
  bad <- fit_486("exponential", infeasible_486[["exponential"]])$fit
  infeasible_warnings <- function(expr) {
    n <- 0L
    withCallingHandlers(expr, hzr_infeasible_prediction = function(w) {
      n <<- n + 1L
      invokeRestart("muffleWarning")
    })
    n
  }
  expect_identical(infeasible_warnings(hzr_gof(bad)), 1L)
  expect_identical(infeasible_warnings(hzr_deciles(bad, time = 5)), 1L)
  # The known positive: a converged fit warns not at all.
  good <- fit_486("exponential", sane_486[["exponential"]])$fit
  expect_identical(infeasible_warnings(hzr_gof(good)), 0L)
  expect_identical(infeasible_warnings(hzr_deciles(good, time = 5)), 0L)
})

test_that(".hzr_infeasible_once() muffles only repeats of its own class (#513)", {
  infeasible <- warningCondition("infeasible",
                                 class = "hzr_infeasible_prediction")
  seen <- character()
  withCallingHandlers(
    .hzr_infeasible_once({
      warning(infeasible)
      warning(infeasible)
      warning("another warning")
      warning(infeasible)
    }),
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(seen, c("infeasible", "another warning"))
})
