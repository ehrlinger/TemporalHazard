# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# hzr_bootstrap() counted seven kinds of flagged replicate only in warning()
# text (#606). Under suppressWarnings(), in a knitted chunk, or from a saved
# .rds, a bootstrap with every replicate flagged could not be told from a
# clean one. The counts are now stored on the result. The tests that trigger
# each count assert its field beside its warning; this file asserts the
# property the issue is about: the record outlives the warning.

.flag_fields <- c(
  "n_unrep_scale_replicates", "n_possible_false_max_replicates",
  "n_gradient_fail_replicates", "n_refit_failed_replicates",
  "n_refit_stopped_replicates", "n_wald_untested_replicates",
  "n_declined_replicates", "n_flagged_replicates"
)

.flag_base <- function() {
  set.seed(7)
  df <- data.frame(time = stats::rexp(80, 0.4),
                   status = rep(c(1, 1, 0), length.out = 80),
                   z = stats::rnorm(80))
  hazard(survival::Surv(time, status) ~ z, data = df, dist = "exponential",
         theta = c(log_rate = 0, z = 0), fit = TRUE)
}

test_that("a clean bootstrap stores every flag count as 0L, in both modes", {
  base <- .flag_base()
  bs <- hzr_bootstrap(base, n_boot = 3L, seed = 1L)
  expect_identical(bs$n_success, 3L)                        # the premise
  for (f in .flag_fields) expect_identical(bs[[f]], 0L, label = f)

  set.seed(11)
  z <- stats::rnorm(150)
  t <- stats::rexp(150, 0.3 * exp(0.9 * z))
  df <- data.frame(time = pmin(t, 6), status = as.integer(t <= 6), z = z)
  b0 <- hazard(survival::Surv(time, status) ~ 1, data = df,
               dist = "exponential", theta = c(log_rate = 0), fit = TRUE)
  sel <- hzr_bootstrap(b0, n_boot = 3L, seed = 2L, scope = ~ z,
                       direction = "forward", criterion = "wald")
  expect_identical(sel$mode, "select")                      # the premise
  for (f in .flag_fields) expect_identical(sel[[f]], 0L, label = f)
})

test_that("a flagged count survives suppressWarnings() and a saved .rds (#606)", {
  base <- .flag_base()
  real <- .hzr_optim_exponential
  testthat::local_mocked_bindings(.hzr_optim_exponential = function(...) {
    r <- real(...)
    r$polish_code <- 2L          # meets the #531 rule by construction
    r$rel_gradient <- 1e-2
    r$unit_gradient <- r$rel_gradient
    r$convergence <- 0L
    r
  })
  bs <- suppressWarnings(hzr_bootstrap(base, n_boot = 4L, seed = 3L))
  expect_identical(bs$n_success, 4L)
  expect_identical(bs$n_possible_false_max_replicates, 4L)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(bs, path)
  expect_identical(readRDS(path)$n_possible_false_max_replicates, 4L)

  # print() says so: the issue's probe read "4 successful, 0 failed" alone.
  out <- capture.output(print(bs))
  expect_true(any(grepl(
    "Flagged replicates (pooled with the others): 4 of 4 successful",
    out, fixed = TRUE)))
  expect_true(any(grepl("^  4: possible false maximum$", out)))
  expect_false(any(grepl("gradient test", out, fixed = TRUE)))
})

test_that("print() shows the flag line at none, and on a result with no fields", {
  bs <- hzr_bootstrap(.flag_base(), n_boot = 3L, seed = 1L)
  out <- capture.output(print(bs))
  expect_true(any(grepl(
    "Flagged replicates (pooled with the others): none", out, fixed = TRUE)))
  # A result saved by an earlier version carries none of the fields.
  old <- bs
  old[.flag_fields] <- NULL
  expect_false(any(.flag_fields %in% names(old)))           # the premise
  out_old <- capture.output(print(old))
  # Unknown, not clean: the warnings such a result drew were never stored.
  expect_true(any(grepl(
    "Flagged replicates (pooled with the others): not recorded",
    out_old, fixed = TRUE)))
  expect_false(any(grepl("others): none", out_old, fixed = TRUE)))
})

# A stub optimizer: the real fit, its stop overridden per call by `code_for`.
.flag_stub <- function(code_for) {
  real <- .hzr_optim_exponential
  calls <- new.env()
  calls$k <- 0L
  function(...) {
    r <- real(...)
    calls$k <- calls$k + 1L
    code <- code_for(calls$k, length(r$par))
    if (!is.na(code)) {
      r$polish_code <- code
      r$rel_gradient <- 1e-2
      r$unit_gradient <- r$rel_gradient
      r$convergence <- 0L
    }
    r
  }
}

test_that("flags in different replicates add up in the union, not the max", {
  # Odd calls meet the #531 rule (code 2), even calls fail the gradient
  # test (code 4): each replicate is one fit, so two replicates of each.
  testthat::local_mocked_bindings(.hzr_optim_exponential = .flag_stub(
    function(k, p) if (k %% 2L == 1L) 2L else 4L))
  bs <- suppressWarnings(hzr_bootstrap(.flag_base(), n_boot = 4L,
                                       seed = 3L))
  expect_identical(bs$n_success, 4L)
  expect_identical(bs$n_possible_false_max_replicates, 2L)  # the premise
  expect_identical(bs$n_gradient_fail_replicates, 2L)
  expect_identical(bs$n_flagged_replicates, 4L)              # not max = 2
  out <- capture.output(print(bs))
  expect_true(any(grepl("Flagged replicates (pooled with the others): 4 of 4",
                        out, fixed = TRUE)))
})

test_that("two flags in the same replicate count it once, not twice", {
  # Select mode: the intercept-only base refit fails the gradient test
  # (code 4) and the final fit, carrying z, meets the #531 rule (code 2), so
  # every replicate meets both conditions.
  set.seed(11)
  z <- stats::rnorm(150)
  t <- stats::rexp(150, 0.3 * exp(0.9 * z))
  df <- data.frame(time = pmin(t, 6), status = as.integer(t <= 6), z = z)
  b0 <- hazard(survival::Surv(time, status) ~ 1, data = df,
               dist = "exponential", theta = c(log_rate = 0), fit = TRUE)
  testthat::local_mocked_bindings(.hzr_optim_exponential = .flag_stub(
    function(k, p) if (p == 1L) 4L else 2L))
  bs <- suppressWarnings(hzr_bootstrap(b0, n_boot = 3L, seed = 2L,
                                       scope = ~ z, direction = "forward",
                                       criterion = "wald"))
  n_ok <- bs$n_success
  expect_identical(n_ok, 3L)
  expect_identical(bs$n_gradient_fail_replicates, n_ok)       # the premise
  expect_identical(bs$n_possible_false_max_replicates, n_ok)
  expect_identical(bs$n_flagged_replicates, n_ok)             # not sum = 6
})

test_that("print() names a count stored before #606, and calls max a floor", {
  bs <- hzr_bootstrap(.flag_base(), n_boot = 3L, seed = 1L)
  bs$n_nonmonotone_replicates <- 2L
  bs$n_flagged_replicates <- 2L
  out <- capture.output(print(bs))
  expect_true(any(grepl("^  2: a forward step lowered the log-likelihood$",
                        out)))
  # An older result: no union stored, so the largest count is a floor.
  bs$n_flagged_replicates <- NULL
  out_old <- capture.output(print(bs))
  expect_true(any(grepl(
    "Flagged replicates (pooled with the others): at least 2 of 3 successful",
    out_old, fixed = TRUE)))
})
