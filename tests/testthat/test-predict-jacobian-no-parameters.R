# predict(se.fit = TRUE)'s "jacobian" attribute when the prediction depends
# on no parameter (#770). The relative hazard and linear predictor of a
# Weibull fit with no covariate in use are exactly 1 and 0: J then has no
# columns. That is the right answer, not a hollow one, as long as the
# attribute still reproduces the reported se.fit. Every fit here is a real
# optimisation, so the file is skipped on CRAN.
skip_on_cran()

nopar_toy <- function(seed = 770, n = 200) {
  set.seed(seed)
  x <- rnorm(n)
  data.frame(time = rweibull(n, 1.5, 3 * exp(-0.3 * x)),
             status = rbinom(n, 1, 0.8), x = x)
}

# The reported se.fit, rebuilt from the attribute alone: the sandwich
# sqrt(diag(J V J')) row by row. A zero-column J gives 0.
se_from_attr <- function(res) {
  j <- hzr_jacobian(res)
  unname(sqrt(pmax(rowSums((j$J %*% j$vcov) * j$J), 0)))
}

nd <- data.frame(time = c(0.5, 1, 2, 5), x = c(-1, 0.5, 1, 2))
types <- c("survival", "cumulative_hazard", "hazard", "linear_predictor")

test_that("intercept-only Weibull: the attribute reproduces se.fit (#770)", {
  fit <- hazard(survival::Surv(time, status) ~ 1, data = nopar_toy(),
                dist = "weibull", theta = c(0.3, 1), fit = TRUE)
  for (type in types) {
    res <- predict(fit, newdata = nd["time"], type = type, se.fit = TRUE)
    j <- hzr_jacobian(res)
    expect_equal(nrow(j$J), nrow(nd), info = type)
    expect_equal(res$se.fit, se_from_attr(res), tolerance = 1e-10,
                 info = type)
    if (type %in% c("survival", "cumulative_hazard")) {
      # The shapes are used: two columns, and standard errors that vary.
      expect_identical(j$names, c("log(mu)", "nu"), info = type)
      expect_true(all(res$se.fit > 0), info = type)
      expect_gt(stats::sd(res$se.fit), 0, label = type)
    } else {
      # No parameter is used: an exact prediction, and an empty J that says
      # so in every component rather than a NULL `names`.
      expect_identical(dim(j$J), c(nrow(nd), 0L), info = type)
      expect_identical(dim(j$vcov), c(0L, 0L), info = type)
      expect_identical(j$names, character(0), info = type)
      expect_identical(res$se.fit, rep(0, nrow(nd)), info = type)
      expect_identical(res$fit,
                       rep(if (type == "hazard") 1 else 0, nrow(nd)),
                       info = type)
    }
  }
})

test_that("a covariate fit: columns follow the covariate in newdata (#770)", {
  fit <- hazard(survival::Surv(time, status) ~ x, data = nopar_toy(),
                dist = "weibull", theta = c(0.3, 1, 0), fit = TRUE)
  for (type in types) {
    res <- predict(fit, newdata = nd, type = type, se.fit = TRUE)
    expect_equal(res$se.fit, se_from_attr(res), tolerance = 1e-10,
                 info = type)
    expect_true(all(res$se.fit > 0), info = type)
    # Zero in every row of newdata: the relative hazard uses nothing.
    res0 <- predict(fit, newdata = transform(nd, x = 0), type = type,
                    se.fit = TRUE)
    expect_equal(res0$se.fit, se_from_attr(res0), tolerance = 1e-10,
                 info = type)
    j0 <- hzr_jacobian(res0)
    n_col <- ncol(j0$J)
    if (type %in% c("hazard", "linear_predictor")) {
      expect_identical(n_col, 0L, info = type)
      expect_identical(j0$names, character(0), info = type)
    } else {
      expect_identical(n_col, 2L, info = type)
    }
  }
})

test_that("a result saved with NULL names reads character(0) (#770)", {
  fit <- hazard(survival::Surv(time, status) ~ 1, data = nopar_toy(),
                dist = "weibull", theta = c(0.3, 1), fit = TRUE)
  res <- predict(fit, newdata = nd["time"], type = "hazard", se.fit = TRUE)
  old <- attr(res, "jacobian")
  old["names"] <- list(NULL)
  attr(res, "jacobian") <- old
  expect_null(attr(res, "jacobian")$names)
  expect_identical(hzr_jacobian(res)$names, character(0))
})
