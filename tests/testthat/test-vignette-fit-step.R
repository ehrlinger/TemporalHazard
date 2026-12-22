# The clinical-analysis-walkthrough vignette loads a stored stepwise fit and
# a stored multivariable fit instead of refitting them (CRAN check time).
# This refits the vignette's own code and compares, so a fit the code no
# longer produces fails here rather than shipping in a vignette. Regenerate
# with data-raw/vignette-fit-step.R and data-raw/vignette-fit-mv.R.
skip_on_cran()

test_that("the vignette's stored stepwise fit matches a refit", {
  skip_if_not_installed("knitr")
  # covr installs from the source tree without building vignettes, and runs
  # the tests from that installed copy, so neither path below holds the
  # .qmd. Skip there only: anywhere else a missing .qmd is a failure.
  skip_if(identical(Sys.getenv("R_COVR"), "true"),
          "vignette source is not installed under covr")
  name <- "clinical-analysis-walkthrough.qmd"
  qmd <- c(
    system.file("doc", name, package = "TemporalHazard"),
    test_path("..", "..", "vignettes", name)
  )
  qmd <- qmd[nzchar(qmd) & file.exists(qmd)]
  expect_gt(length(qmd), 0L)
  stored_path <- system.file("extdata", "vignette-fit-step.rds",
                             package = "TemporalHazard")
  expect_true(nzchar(stored_path))
  stored <- readRDS(stored_path)

  # The vignette's chunks print (str() of the data and so on); keep that out
  # of the test log.
  utils::capture.output(refit <- suppressWarnings(
    run_vignette_through(qmd[1], "stepwise-forward")$fit_step
  ))

  # The selection the vignette's prose describes, step for step.
  cols <- c("step_num", "action", "variable", "phase")
  expect_gt(nrow(refit$steps), 0L)
  expect_identical(refit$steps[, cols], stored$steps[, cols])
  # Every column of the steps table, since the vignette prints it: AIC,
  # statistics, logLik and counts as well as the identifiers.
  expect_identical(names(refit$steps), names(stored$steps))
  expect_equal(refit$steps, stored$steps, tolerance = 1e-4)
  # What print(fit_step) shows, and what the AIC comparison chunk reads.
  expect_identical(utils::capture.output(print(refit)),
                   utils::capture.output(print(stored)))
  expect_identical(refit$fit$fixed_mask, stored$fit$fixed_mask)
  expect_equal(refit$fit$objective, stored$fit$objective, tolerance = 1e-6)
  expect_equal(unname(refit$fit$theta), unname(stored$fit$theta),
               tolerance = 1e-4)
})

test_that("the vignette's stored multivariable fit matches a refit", {
  skip_if_not_installed("knitr")
  skip_if(identical(Sys.getenv("R_COVR"), "true"),
          "vignette source is not installed under covr")
  name <- "clinical-analysis-walkthrough.qmd"
  qmd <- c(
    system.file("doc", name, package = "TemporalHazard"),
    test_path("..", "..", "vignettes", name)
  )
  qmd <- qmd[nzchar(qmd) & file.exists(qmd)]
  expect_gt(length(qmd), 0L)
  stored_path <- system.file("extdata", "vignette-fit-mv.rds",
                             package = "TemporalHazard")
  expect_true(nzchar(stored_path))
  stored <- readRDS(stored_path)

  utils::capture.output(refit <- suppressWarnings(
    run_vignette_through(qmd[1], "multivariable-fit")$fit_mv
  ))

  # What summary(fit_mv), the AIC comparison and the predict(),
  # hzr_deciles() and hzr_gof() chunks read.
  expect_true(isTRUE(refit$fit$converged))
  expect_identical(refit$fit$fixed_mask, stored$fit$fixed_mask)
  expect_equal(refit$fit$objective, stored$fit$objective, tolerance = 1e-6)
  expect_equal(unname(refit$fit$theta), unname(stored$fit$theta),
               tolerance = 1e-4)
  co_new <- summary(refit)$coefficients
  co_old <- summary(stored)$coefficients
  expect_identical(dimnames(co_new), dimnames(co_old))
  # A tail p-value magnifies the platform's rounding: on some CI runners z
  # agrees to 3e-5 where p differs by up to 2.5e-3 of itself. So compare each
  # p-value as the |z| it stands for, at the same tolerance.
  co_new$p_value <- -stats::qnorm(co_new$p_value / 2)
  co_old$p_value <- -stats::qnorm(co_old$p_value / 2)
  expect_equal(co_new, co_old, tolerance = 1e-4)
})
