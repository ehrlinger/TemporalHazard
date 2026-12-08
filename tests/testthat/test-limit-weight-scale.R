# The span and ridge checks read objective changes per unit of weight, so
# weights rescaled to sum to 1 give the verdict unit weights give (#791).

test_that("the weight scale is the mean positive weight", {
  expect_identical(.hzr_limit_weight_scale(list(time = 1:4, weights = NULL)), 1)
  expect_identical(
    .hzr_limit_weight_scale(list(time = 1:4, weights = c(2, 4, 0, NA))), 3)
  expect_identical(
    .hzr_limit_weight_scale(list(time = 1:4, weights = rep(0.25, 4))), 0.25)
})

test_that("the span check's threshold scales with the weights (#791)", {
  skip_on_cran()
  withr::local_seed(11)
  n <- 400
  t <- ifelse(runif(n) < 0.3, rexp(n, 1.5), rexp(n, 0.08))
  cens <- runif(n, 1, 12)
  obs <- pmin(t, cens)
  st <- as.integer(t <= cens)
  # m < 0 makes the phase a span candidate wherever t_half sits.
  ph <- list(early = hzr_phase("cdf", t_half = 0.3, nu = 1, m = -0.5),
             const = hzr_phase("constant"))
  fit_w <- function(w) {
    suppressWarnings(hazard(
      time = obs, status = st, weights = w, dist = "multiphase", phases = ph,
      fit = TRUE, control = list(n_starts = 1, conserve = FALSE,
                                 limit_restart = FALSE)))
  }
  unit <- fit_w(NULL)
  normed <- fit_w(rep(1 / n, n))
  expect_lt(unit$fit$theta[["early.m"]], 0)
  expect_lt(normed$fit$theta[["early.m"]], 0)
  # Each move costs `cost` on the objective's own scale; everything else in
  # the check is real.
  span_at <- function(fit, cost) {
    local_mocked_bindings(
      .hzr_limit_span_move = function(th, pk, type, to, free, ut, ll) {
        ll(th) - cost
      })
    .hzr_limit_span(fit)
  }
  # 0.05 per unit of weight is flat; 10 is not. Unit weights:
  expect_identical(span_at(unit, 0.05)[[1L]]$limit, .hzr_limit_span_limit)
  expect_null(span_at(unit, 10))
  # Weights summing to 1: the same costs per unit of weight are 1/n as large
  # on the objective, and give the same verdicts. Unscaled, 10 / n = 0.025
  # read as flat.
  expect_identical(span_at(normed, 0.05 / n)[[1L]]$limit,
                   .hzr_limit_span_limit)
  expect_null(span_at(normed, 10 / n))
})
