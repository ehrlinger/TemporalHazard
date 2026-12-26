# Slow under R CMD check; runs on CI and locally.
skip_on_cran()

# A replicate in which one phase has no events keeps the other phases'
# estimates (#662).

.vanish_fit <- function() {
  data(omc, package = "TemporalHazard", envir = environment())
  d <- omc[omc$int_dead > 0 & stats::complete.cases(omc[c("int_dead", "dead")]), ]
  suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = d, dist = "multiphase",
    phases = list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1,
                                    fixed = "shapes"),
                  constant = hzr_phase("constant")),
    fit = TRUE, control = list(n_starts = 1)
  ))
}

test_that("a vanished phase costs its own estimates, not the replicate", {
  fit <- .vanish_fit()
  # The early phase holds under one event, so many resamples lose it.
  msgs <- testthat::capture_warnings(b <- hzr_bootstrap(fit, n_boot = 40, seed = 662))
  k <- b$n_vanished_replicates
  expect_gt(k, 3L)
  expect_identical(b$vanished_phases, c(early = k))
  expect_true(any(grepl(paste0("`early` in ", k), msgs, fixed = TRUE)))
  n_of <- stats::setNames(b$summary$n, b$summary$parameter)
  expect_identical(n_of[["constant.log_mu"]], b$n_success)
  expect_identical(n_of[["early.log_mu"]], b$n_success - k)
  # No estimate of a vanished phase is pooled.
  early <- b$replicates$estimate[b$replicates$parameter == "early.log_mu"]
  expect_gt(min(early), -15)
  # The kept estimates moved from resample to resample.
  const <- b$replicates$estimate[b$replicates$parameter == "constant.log_mu"]
  expect_length(unique(const), b$n_success)
  expect_match(paste(utils::capture.output(print(b)), collapse = "\n"),
               paste0("missing a phase's estimates: ", k, " of"), fixed = TRUE)
})

test_that("the rest of the model is still checked without the phase", {
  fit <- .vanish_fit()
  expect_identical(.hzr_vanished_phases(fit), character(0))
  gone <- fit
  gone$fit$theta[["early.log_mu"]] <- -30
  expect_identical(.hzr_vanished_phases(gone), "early")
  # Every phase gone leaves nothing to keep.
  none <- gone
  none$fit$theta[["constant.log_mu"]] <- -60
  expect_identical(.hzr_vanished_phases(none), character(0))
  # Held out, the early phase no longer makes the likelihood flat ...
  only <- suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = fit$data$frame %||% omc,
    dist = "exponential", theta = -5, fit = TRUE))
  gone$fit$theta[["constant.log_mu"]] <- only$fit$theta[[1L]]
  expect_true(.hzr_monotone_likelihood(gone))
  expect_false(.hzr_monotone_likelihood(gone, without = "early"))
  # ... but a constant phase that is also flat still does.
  gone$fit$theta[["constant.log_mu"]] <- -60
  expect_true(.hzr_monotone_likelihood(gone, without = "early"))
})

test_that("only follow-up after a delayed entry counts as a phase's events", {
  # The early phase is over by 5, and every row enters at 10.
  set.seed(662)
  d <- data.frame(start = 10, time = 10 + stats::rexp(80, 0.2), dead = 1)
  fit <- hazard(
    survival::Surv(start, time, dead) ~ 1, data = d, dist = "multiphase",
    phases = list(early = hzr_phase("cdf", t_half = 0.5, nu = 0.1, m = 1,
                                    fixed = "shapes"),
                  constant = hzr_phase("constant")),
    theta = c(log(0.5), log(0.5), 0.1, 1, log(0.2)))
  expect_identical(.hzr_vanished_phases(fit), "early")
  # The known negative: the same rows followed from 0.
  fit$data$time_lower <- NULL
  expect_identical(.hzr_vanished_phases(fit), character(0))
})

test_that("a phase lost from every replicate keeps its rows, with n = 0", {
  fit <- .vanish_fit()
  testthat::local_mocked_bindings(
    .hzr_monotone_likelihood = function(fit_obj, ..., without = NULL) {
      is.null(without)
    },
    .hzr_vanished_phases = function(...) "early")
  b <- suppressWarnings(hzr_bootstrap(fit, n_boot = 3, seed = 1))
  early <- b$summary[startsWith(b$summary$parameter, "early."), ]
  expect_setequal(early$parameter, grep("^early", names(fit$fit$theta),
                                        value = TRUE))
  expect_true(all(early$n == 0))
  expect_true(all(is.na(early$mean)))
  expect_identical(b$summary$n[b$summary$parameter == "constant.log_mu"], 3L)
  expect_output(print(b), "early.log_mu")
})
