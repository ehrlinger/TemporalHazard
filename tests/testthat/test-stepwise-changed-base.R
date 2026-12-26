# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# hzr_stepwise() refits the base model's formulas by evaluating them again. A
# constant or helper that has changed since the fit made every candidate an
# extension of another base model, and the difference was credited to the
# candidate (#865).

data("avc", package = "TemporalHazard", envir = environment())
avc_865 <- stats::na.omit(avc)

screen_865 <- function(fit, ..., data = avc_865, direction = "forward") {
  suppressWarnings(hzr_stepwise(fit, data = data, direction = direction,
                                trace = FALSE, ...))
}

test_that("a changed constant in the base formula is refused", {
  # A formula made before the call reads `k` where it was made. (One written
  # in the call has a copy of `k` taken with it, except at top level.)
  form <- survival::Surv(int_dead, dead) ~ I(status > k)
  # Both ways round: the new cutoff fits better in one and worse in the other.
  for (cut in list(c(3, 2), c(2, 3))) {
    k <- cut[[1L]]
    fit <- hazard(form, data = avc_865, dist = "weibull",
                  theta = c(0.3, 1, 0), fit = TRUE)
    direct <- hazard(survival::Surv(int_dead, dead) ~ I(status > k) + mal,
                     data = avc_865, dist = "weibull",
                     theta = c(0.3, 1, 0, 0), fit = TRUE)
    for (criterion in c("wald", "aic", "score")) {
      sw <- screen_865(fit, scope = ~ mal, criterion = criterion)
      expect_equal(sw$steps$variable, "mal")
      expect_equal(sw$fit$objective, direct$fit$objective, tolerance = 1e-6)
      # The step is measured from the model passed in.
      expect_equal(sw$steps$delta_logLik,
                   sw$steps$logLik - fit$fit$objective)
    }
    k <- cut[[2L]]
    for (criterion in c("wald", "aic", "score")) {
      expect_error(screen_865(fit, scope = ~ mal, criterion = criterion),
                   "the model formula no longer gives")
    }
    # A backward screen refits the base's formula too.
    expect_error(screen_865(fit, criterion = "wald", direction = "backward"),
                 "the model formula no longer gives")
  }
})

test_that("a changed constant in a phase formula is refused", {
  cutoff <- 50
  phase_form <- ~ I(age > cutoff)
  phases <- list(early    = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                                      fixed = "shapes", formula = phase_form),
                 constant = hzr_phase("constant"))
  mp <- suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = avc_865, dist = "multiphase",
    phases = phases, fit = TRUE, control = list(n_starts = 1L)))
  # `data` may be a list on the vector interface, here with a row at time 0,
  # which the fit drops.
  zero <- rbind(avc_865[1L, ], avc_865)
  zero$int_dead[1L] <- 0
  vf <- lapply(list(avc_865, zero), function(d) {
    suppressWarnings(hazard(
      time = int_dead, status = dead, data = as.list(d), dist = "multiphase",
      phases = phases, fit = TRUE, control = list(n_starts = 1L)))
  })
  expect_false(is.data.frame(vf[[1L]]$data$frame))
  step <- function(fit) {
    screen_865(fit, scope = list(early = ~ mal), criterion = "wald")
  }
  fits <- c(list(mp), vf)
  for (fit in fits) expect_equal(step(fit)$steps$variable, "mal")
  cutoff <- 150
  for (fit in fits) {
    expect_error(step(fit), "the formula of phase 'early' no longer gives")
  }
})

test_that("a global term no phase uses may change", {
  k <- 3
  form <- survival::Surv(int_dead, dead) ~ I(status > k)
  mp <- suppressWarnings(hazard(
    form, data = avc_865, dist = "multiphase",
    phases = list(early    = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                                       fixed = "shapes", formula = ~ age),
                  constant = hzr_phase("constant", formula = ~ 1)),
    fit = TRUE, control = list(n_starts = 1L)))
  step <- function() {
    screen_865(mp, scope = list(early = ~ mal), criterion = "wald")$steps
  }
  boot <- function() {
    suppressWarnings(hzr_bootstrap(mp, n_boot = 2, seed = 1))$replicates
  }
  before <- list(step(), boot())
  k <- 2
  expect_equal(list(step(), boot()), before)
})

test_that("other data, and names only `scope` reads, are not refused", {
  k <- 3
  form <- survival::Surv(int_dead, dead) ~ I(status > k)
  fit <- hazard(form, data = avc_865, dist = "weibull",
                theta = c(0.3, 1, 0), fit = TRUE)
  # Columns added after the fit, and other rows, are read as before: the check
  # is of the formula, on the fit's own data.
  more <- transform(avc_865, derived = age > 60)
  expect_equal(screen_865(fit, scope = ~ derived, data = more,
                          criterion = "wald")$steps$variable, "derived")
  expect_equal(unique(screen_865(fit, scope = ~ mal, criterion = "wald",
                                 data = avc_865[seq_len(250), ])$steps$n_rows),
               250L)

  # A name only the scope reads has its present value.
  lim <- 60
  sw <- function() {
    screen_865(fit, scope = ~ I(age > lim), criterion = "wald",
               slentry = 0.9999)$fit$objective
  }
  at_60 <- sw()
  lim <- 120
  expect_false(isTRUE(all.equal(sw(), at_60)))
})
