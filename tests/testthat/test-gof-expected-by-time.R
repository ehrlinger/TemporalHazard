# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# tests/testthat/test-gof-expected-by-time.R
# The hzr_gof() help (#841): cum_expected counts a patient only once they
# leave follow-up, so it trails cum_observed through follow-up. The expected
# count by time t, sum_i H_i(min(t, T_i)), counts the patients still at risk
# too. The two meet at the last time, and only there.

test_that("expected deaths by time meets cum_expected only at the end", {
  data(avc, package = "TemporalHazard")
  avc <- na.omit(avc)
  fit <- hazard(
    survival::Surv(int_dead, dead) ~ age + mal,
    data  = avc,
    dist  = "weibull",
    theta = c(mu = 0.01, nu = 0.5, beta_age = 0, beta_mal = 0),
    fit   = TRUE
  )
  gof <- hzr_gof(fit)
  nd <- avc[, c("age", "mal")]
  expected_by_time <- vapply(gof$time, function(t) {
    nd$time <- pmin(t, avc$int_dead)
    sum(predict(fit, newdata = nd, type = "cumulative_hazard"))
  }, numeric(1))

  n <- nrow(gof)
  expect_equal(expected_by_time[n], gof$cum_expected[n], tolerance = 1e-8)
  # Before the end the at-risk patients add to it, so it is strictly larger
  # wherever anyone is still in follow-up after the row's time.
  still_at_risk <- vapply(gof$time, function(t) any(avc$int_dead > t),
                          logical(1))
  expect_true(any(still_at_risk))
  expect_true(all(expected_by_time[still_at_risk] >
                    gof$cum_expected[still_at_risk]))
})
