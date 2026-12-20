# tests/testthat/test-gof-print-subset.R
# A row subset of an hzr_gof table (#842). `[.data.frame` keeps the class,
# so head(gof) printed the whole table's totals and none of its rows, and
# where the "summary" attribute was lost, print() failed. A subset is now a
# plain data frame, and print.hzr_gof() copes with a missing summary.

test_that("print() of head(hzr_gof) shows the rows, not an error", {
  data(avc, package = "TemporalHazard")
  avc <- na.omit(avc)
  fit <- hazard(
    survival::Surv(int_dead, dead) ~ 1,
    data  = avc,
    dist  = "weibull",
    theta = c(mu = 0.01, nu = 0.5),
    fit   = TRUE
  )
  gof <- hzr_gof(fit)
  sub <- head(gof, 3)
  expect_identical(class(sub), "data.frame")
  expect_null(attr(sub, "summary"))
  expect_identical(sub$time, gof$time[1:3])

  # The rows print, not the whole table's totals.
  out <- capture.output(print(sub))
  expect_true(any(grepl("cum_expected", out, fixed = TRUE)))
  expect_false(any(grepl("Total observed", out, fixed = TRUE)))

  # An hzr_gof whose summary was lost some other way prints its rows too.
  bare <- gof[1:3, ]
  class(bare) <- c("hzr_gof", "data.frame")
  out <- capture.output(res <- print(bare))
  expect_identical(res, bare)
  expect_true(any(grepl("cum_expected", out, fixed = TRUE)))
  expect_false(any(grepl("Total observed", out, fixed = TRUE)))

  # The full table still prints its totals.
  full <- capture.output(print(gof))
  expect_true(any(grepl("Total observed events:", full, fixed = TRUE)))
})
