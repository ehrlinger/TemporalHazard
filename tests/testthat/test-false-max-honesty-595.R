# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# 1.4.2 batch 1 (#595, #606, #599): results that read as checked when they
# were not. Each test asserts that the computation varied, or that the
# record exists, rather than only that the call returned.

test_that("a tiny Weibull mu that moved across replicates is not called identical (#599)", {
  # mu about 1e-170: representable, but its square underflows, so sd() read
  # 0 for replicates that moved and the bootstrap called them identical.
  set.seed(3)
  n <- 150
  d <- data.frame(time = stats::rexp(n) * 1e170,
                  dead = stats::rbinom(n, 1, 0.8))
  fit <- suppressWarnings(hazard(survival::Surv(time, dead) ~ 1, data = d,
                                 dist = "weibull",
                                 theta = c(mu = 1e-170, nu = 1), fit = TRUE))
  # The premise: mu is in the range where sd() underflows.
  expect_lt(fit$fit$theta[["mu"]], 1e-154)
  ws <- character()
  bs <- withCallingHandlers(
    hzr_bootstrap(fit, n_boot = 6, seed = 1),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  mu <- bs$replicates$estimate[bs$replicates$parameter == "mu"]
  expect_length(mu, 6L)
  # The replicates did move: compare them, not a summary of them.
  expect_gt(length(unique(mu)), 1L)
  expect_false(any(grepl("identical in", ws, fixed = TRUE)))
  s <- bs$summary[bs$summary$parameter == "mu", ]
  # Against an sd computed on a rescaled copy, where nothing underflows.
  expect_gt(s$sd, 0)
  expect_equal(s$sd * 1e170, stats::sd(mu * 1e170))
})

# The known positive, replicates that did not move still warning, is
# test-bootstrap-zero-variance.R.

test_that("a stepwise candidate's false-maximum warning names it and is recorded (#595, #606)", {
  obj <- .fit_driver_base()
  real_refit <- .hzr_refit_with_scope
  testthat::local_mocked_bindings(
    .hzr_refit_with_scope = function(current, action, var, ...) {
      out <- real_refit(current, action = action, var = var, ...)
      if (identical(action, "add") && identical(var, "x3")) {
        warning(warningCondition("The fit may not be a maximum: test",
                                 class = "hzr_possible_false_maximum"))
      }
      out
    },
    .package = "TemporalHazard"
  )
  ws <- list()
  res <- withCallingHandlers(
    hzr_stepwise(obj$fit, scope = ~ x1 + x2 + x3 + x4, data = obj$data,
                 direction = "forward", criterion = "wald", trace = FALSE),
    warning = function(w) {
      ws[[length(ws) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  pfm <- Filter(function(w) inherits(w, "hzr_possible_false_maximum"), ws)
  expect_gt(length(pfm), 0L)
  # Each one names the candidate, and none is left anonymous.
  for (w in pfm) {
    expect_match(conditionMessage(w), "^Stepwise candidate x3: ")
  }
  expect_identical(res$criteria$possible_false_max_candidates, "x3")
})

test_that("a screen with no false maximum records none", {
  obj <- .fit_driver_base()
  res <- suppressWarnings(
    hzr_stepwise(obj$fit, scope = ~ x1 + x2, data = obj$data,
                 direction = "forward", criterion = "wald", trace = FALSE)
  )
  expect_identical(res$criteria$possible_false_max_candidates, character())
})

test_that("a continuation that ran and was not kept is printed (#595)", {
  kept <- .hzr_format_gradient_test(0.01, 2L, polish_unkept = NA_character_)
  expect_match(kept, "nlm code 2)", fixed = TRUE)
  expect_false(grepl("continued with nlm()", kept, fixed = TRUE))
  unkept <- .hzr_format_gradient_test(
    0.01, NA_integer_,
    polish_unkept = "found no better point (nlm code 3)"
  )
  expect_match(unkept,
               "not met; continued with nlm(), which found no better point (nlm code 3))",
               fixed = TRUE)
  # A fit saved before the field existed prints as before.
  old <- .hzr_format_gradient_test(0.01, NA_integer_)
  expect_identical(old, paste0("  gradient:     relative 0.01 (SAS/C ",
                               "requires <= ",
                               signif(.Machine$double.eps^(1 / 3), 3),
                               "; not met)"))
})

test_that("a multiphase screen records NA, not an empty 'none found'", {
  obj <- .fit_driver_base()
  d <- obj$data
  mp <- suppressWarnings(hazard(
    survival::Surv(time, status) ~ 1, data = d, dist = "multiphase",
    phases = list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1,
                                    fixed = "shapes"),
                  constant = hzr_phase("constant")),
    fit = TRUE, control = list(n_starts = 1L)))
  res <- suppressWarnings(
    hzr_stepwise(mp, scope = list(constant = ~ x1), data = d, direction = "forward",
                 criterion = "wald", trace = FALSE, max_steps = 1)
  )
  expect_identical(res$criteria$possible_false_max_candidates, NA_character_)
})
