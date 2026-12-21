# tests/testthat/test-stepwise-slstay-default.R
# hzr_stepwise()'s slstay default follows PROC HAZARD (stmtprc.c:143-149):
# 0.2 for a forward stepwise screen, 0.05 for a backward one. SLENTRY is 0.3
# either way. Before this, the default was 0.20 in every direction.

test_that("the SLSTAY default depends on the direction, as in PROC HAZARD", {
  expect_identical(.hzr_slstay_default("both"), 0.20)
  expect_identical(.hzr_slstay_default("forward"), 0.20)
  expect_identical(.hzr_slstay_default("backward"), 0.05)
  expect_identical(formals(hzr_stepwise)$slentry, 0.30)
  expect_null(formals(hzr_stepwise)$slstay)
})

test_that("hzr_stepwise() records the default it applied", {
  skip_on_cran()
  obj <- .fit_overfitted()
  bw <- hzr_stepwise(obj$fit, data = obj$data, direction = "backward",
                     criterion = "wald", trace = FALSE)
  expect_identical(bw$criteria$slstay, 0.05)
  expect_identical(bw$criteria$slentry, 0.30)

  # An explicit value still wins.
  bw2 <- hzr_stepwise(obj$fit, data = obj$data, direction = "backward",
                      criterion = "wald", slstay = 0.2, trace = FALSE)
  expect_identical(bw2$criteria$slstay, 0.2)
})
