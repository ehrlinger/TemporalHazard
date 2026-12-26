# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# tests/testthat/test-bootstrap-data-columns.R
# hzr_bootstrap() resamples the rows of the fit's `data`. A formula variable
# that is not a column of `data` was never resampled, so each replicate paired
# the original vector with resampled rows: a wrong interval, with every
# replicate reported as a success and no warning (#278). It is now refused.

avc_278 <- na.omit(avc[, c("int_dead", "dead", "age", "mal")])

weibull_278 <- function(formula, theta = c(0.3, 1, 0)) {
  hazard(formula, data = avc_278, dist = "weibull", theta = theta,
         fit = TRUE)
}

test_that("a function-local covariate is refused, not bootstrapped", {
  # The 40-replicate case from the #273 review: 40 successes, an interval
  # that excluded its own estimate, and no warning.
  local_fit <- function() {
    zz <- avc_278$age
    weibull_278(survival::Surv(int_dead, dead) ~ zz)
  }
  fit <- local_fit()
  expect_true(fit$fit$converged)
  expect_error(hzr_bootstrap(fit, n_boot = 40, seed = 1),
               "uses 'zz', which is not a column.*Add it to `data`")
})

test_that("a workspace covariate is refused, and only it is named", {
  assign("zz_ws_278", avc_278$age, envir = globalenv())
  withr::defer(rm("zz_ws_278", envir = globalenv()))
  fit <- weibull_278(survival::Surv(int_dead, dead) ~ zz_ws_278 + mal,
                     theta = c(0.3, 1, 0, 0))
  expect_error(hzr_bootstrap(fit, n_boot = 5, seed = 1),
               "uses 'zz_ws_278', which is not a column")
})

test_that("a phase-formula covariate outside `data` is refused", {
  local_mp <- function() {
    zz <- avc_278$age
    hazard(survival::Surv(int_dead, dead) ~ 1, data = avc_278,
           dist = "multiphase",
           phases = list(
             early    = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                                  fixed = "m", formula = ~ zz + mal),
             constant = hzr_phase("constant")
           ),
           fit = TRUE, control = list(n_starts = 1L, conserve = FALSE))
  }
  expect_error(hzr_bootstrap(suppressWarnings(local_mp()), n_boot = 2,
                             seed = 1),
               "uses 'zz', which is not a column")
})

test_that("a response variable outside `data` is refused", {
  # The times held fixed while `dead` and `age` were resampled. A workspace
  # variable: the Surv() term is evaluated with `data` in front of the
  # search path, so a function-local one does not reach the fit at all.
  assign("tt_ws_278", avc_278$int_dead, envir = globalenv())
  withr::defer(rm("tt_ws_278", envir = globalenv()))
  fit <- weibull_278(survival::Surv(tt_ws_278, dead) ~ age)
  expect_error(hzr_bootstrap(fit, n_boot = 5, seed = 1),
               "uses 'tt_ws_278', which is not a column")
})

test_that("the response is checked where the fit evaluates it", {
  # The Surv() term is evaluated in `data`, then the formula's environment
  # (#447), so the per-row local is what the fit used, and the same-named
  # global constant must not hide it from the screen. A screen that looked
  # where the parser used to, past the formula's environment, would find
  # the constant, call it a constant, and bootstrap the local without resampling it.
  assign("tt_g_278", 5, envir = globalenv())
  withr::defer(rm("tt_g_278", envir = globalenv()))
  shadowed <- function() {
    tt_g_278 <- avc_278$int_dead
    weibull_278(survival::Surv(tt_g_278, dead) ~ age)
  }
  fit <- shadowed()
  expect_equal(fit$data$time, avc_278$int_dead)
  expect_error(hzr_bootstrap(fit, n_boot = 3, seed = 1),
               "uses 'tt_g_278', which is not a column")
})

test_that("a select-mode scope variable outside `data` is refused", {
  # Candidate refits resolve a scope's variables where the base model's
  # formula was written, so `zz` here does reach the refits.
  local_base <- function() {
    zz <- avc_278$age # nolint: object_usage_linter.
    weibull_278(survival::Surv(int_dead, dead) ~ 1, theta = c(0.3, 1))
  }
  base <- local_base()
  for (sc in list(~ zz + mal, "zz", "log(zz)")) {
    expect_error(hzr_bootstrap(base, n_boot = 5, seed = 1, scope = sc,
                               criterion = "wald"),
                 "uses 'zz', which is not a column")
  }
})

test_that("a multiphase scope is checked where its phase refit reads it", {
  # A phase's scope is refit into that phase's own formula, so a per-row
  # vector written beside the phase formula reaches the refit even though
  # the base formula cannot see it. A phase with no formula gets a fresh
  # one whose lookups reach the search path.
  mk_phases <- function() {
    zz <- avc_278$age + sin(seq_len(nrow(avc_278))) # nolint: object_usage_linter.
    list(
      early    = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                           fixed = "m", formula = ~ mal),
      constant = hzr_phase("constant")
    )
  }
  base <- suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = avc_278, dist = "multiphase",
    phases = mk_phases(), fit = TRUE,
    control = list(n_starts = 1L, conserve = FALSE)
  ))
  expect_error(
    hzr_bootstrap(base, n_boot = 3, seed = 1, scope = list(early = ~ zz),
                  criterion = "wald", slentry = 0.99),
    "uses 'zz', which is not a column"
  )
  assign("zz_mp_278", avc_278$age, envir = globalenv())
  withr::defer(rm("zz_mp_278", envir = globalenv()))
  expect_error(
    hzr_bootstrap(base, n_boot = 3, seed = 1,
                  scope = list(constant = ~ zz_mp_278),
                  criterion = "wald", slentry = 0.99),
    "uses 'zz_mp_278', which is not a column"
  )
})

test_that("a scope variable only the scope's own frame can see is refused", {
  # The refit cannot resolve `zl`, so the screen could never test it: after
  # one warning up front, it silently dropped out of every replicate's
  # candidates.
  mk_scope <- function() {
    zl <- avc_278$age # nolint: object_usage_linter.
    ~ zl + mal
  }
  base <- weibull_278(survival::Surv(int_dead, dead) ~ 1, theta = c(0.3, 1))
  expect_error(hzr_bootstrap(base, n_boot = 3, seed = 1, scope = mk_scope(),
                             criterion = "wald"),
               "uses 'zl', which is not a column")

  # The same for a phase with no formula of its own.
  mp <- suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = avc_278, dist = "multiphase",
    phases = list(
      early    = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                           fixed = "m"),
      constant = hzr_phase("constant")
    ),
    fit = TRUE, control = list(n_starts = 1L, conserve = FALSE)
  ))
  mk_mscope <- function() {
    zl <- avc_278$age # nolint: object_usage_linter.
    list(constant = ~ zl)
  }
  expect_error(hzr_bootstrap(mp, n_boot = 2, seed = 1, scope = mk_mscope(),
                             criterion = "wald", slentry = 0.99),
               "uses 'zl', which is not a column")
})

test_that("a vector-interface fit with a direct `x` is refused", {
  # `x` was re-evaluated unresampled in every replicate: 20 of 20 succeeded,
  # and the interval for `age` excluded its own estimate.
  fit <- hazard(data = avc_278, time = int_dead, status = dead,
                x = as.matrix(avc_278["age"]), dist = "weibull",
                theta = c(0.3, 1, 0), fit = TRUE)
  # Refused before seeding, so the caller's random number stream is left
  # alone.
  set.seed(42)
  before <- .Random.seed
  expect_error(hzr_bootstrap(fit, n_boot = 3, seed = 1),
               "passed directly as `x`")
  expect_identical(.Random.seed, before)

  # Select mode too: the base refits reused the original `x` and the
  # candidate refits dropped it, so the `age` terms vanished from every
  # replicate while all of them reported success.
  mp <- suppressWarnings(hazard(
    data = avc_278, time = int_dead, status = dead,
    x = as.matrix(avc_278["age"]), dist = "multiphase",
    phases = list(
      early    = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                           fixed = "m"),
      constant = hzr_phase("constant")
    ),
    fit = TRUE, control = list(n_starts = 1L, conserve = FALSE)
  ))
  expect_error(hzr_bootstrap(mp, n_boot = 3, seed = 1,
                             scope = list(early = ~ mal),
                             criterion = "wald", slentry = 0.99),
               "passed directly as `x`")
})

test_that("constants outside `data` are not refused", {
  # One value, or a few, is the same in every replicate by design: only a
  # per-row vector is data the resample would miss.
  cutoff <- 60
  kn <- c(40, 60)
  fits <- list(
    weibull_278(survival::Surv(int_dead, dead) ~ I(age * pi)),
    weibull_278(survival::Surv(int_dead, dead) ~ I(age > cutoff)),
    weibull_278(survival::Surv(int_dead, dead) ~ splines::ns(age, knots = kn),
                theta = c(0.3, 1, 0, 0, 0))
  )
  for (fit in fits) {
    b <- suppressWarnings(hzr_bootstrap(fit, n_boot = 4, seed = 1))
    expect_equal(b$n_success, 4)
  }
})

test_that("a bootstrap over columns of `data` still runs and varies", {
  # `log(age)` reads the column `age`: the check works on the variables of
  # the terms, not on the term labels.
  fit <- weibull_278(survival::Surv(int_dead, dead) ~ log(age) + mal,
                     theta = c(0.3, 1, 0, 0))
  b <- suppressWarnings(hzr_bootstrap(fit, n_boot = 10, seed = 1))
  expect_equal(b$n_success, 10)
  expect_equal(b$n_failed, 0)
  row <- b$summary[b$summary$parameter == "log(age)", ]
  expect_equal(nrow(row), 1L)
  expect_gt(row$sd, 0)
})

# #721: the screen above reads the names in each formula and skips any name
# that holds a function, so a helper that closes over a per-row vector got
# through. Every replicate reported success while the vector stayed in its
# original order. The terms are now also evaluated on the rows in two orders,
# and a term whose values do not follow their rows is refused.

test_that("a right-hand-side helper closing over a per-row vector is refused", {
  rhs_closure <- function() {
    zvec <- avc_278$age
    z <- function(x) x + zvec
    weibull_278(survival::Surv(int_dead, dead) ~ z(mal))
  }
  fit <- rhs_closure()
  expect_true(fit$fit$converged)
  expect_error(hzr_bootstrap(fit, n_boot = 5, seed = 1),
               "'z\\(mal\\)', which does not follow the rows of `data`")
})

test_that("a response helper closing over a per-row vector is refused", {
  resp_closure <- function() {
    capvec <- rep(c(1e6, 0.5), length.out = nrow(avc_278))
    cap <- function(x) pmin(x, capvec)
    weibull_278(survival::Surv(cap(int_dead), dead) ~ age,
                theta = c(0.3, 1, 0))
  }
  # The response sees the formula's environment (#447), so `cap()` is
  # found and the fit runs.
  fit <- resp_closure()
  expect_true(fit$fit$converged)
  expect_error(hzr_bootstrap(fit, n_boot = 5, seed = 1),
               "Surv\\(cap\\(int_dead\\), dead\\)'.*does not follow the rows")
})

test_that("a phase-formula helper closing over a per-row vector is refused", {
  local_mp <- function() {
    zvec <- avc_278$age
    z <- function(x) x + zvec
    hazard(survival::Surv(int_dead, dead) ~ 1, data = avc_278,
           dist = "multiphase",
           phases = list(
             early    = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                                  fixed = "m", formula = ~ z(mal)),
             constant = hzr_phase("constant")
           ),
           fit = TRUE, control = list(n_starts = 1L, conserve = FALSE))
  }
  expect_error(hzr_bootstrap(suppressWarnings(local_mp()), n_boot = 2,
                             seed = 1),
               "'z\\(mal\\)', which does not follow the rows of `data`")
})

test_that("helpers that only transform their own rows still bootstrap", {
  # The false-refusal side of #721: a top-level helper closes over the
  # global environment, which holds the data itself, and must not be read
  # as carrying per-row data. Row-set terms (scale) follow their rows too.
  assign("lg_721", function(x) log(x), envir = globalenv())
  withr::defer(rm("lg_721", envir = globalenv()))
  fit <- weibull_278(survival::Surv(int_dead, dead) ~ lg_721(age) +
                       scale(mal),
                     theta = c(0.3, 1, 0, 0))
  bs <- suppressWarnings(hzr_bootstrap(fit, n_boot = 4, seed = 1))
  expect_equal(bs$n_success, 4)
  expect_equal(bs$n_failed, 0)
  # The replicates must differ, not just succeed.
  row <- bs$summary[bs$summary$parameter == "lg_721(age)", ]
  expect_equal(nrow(row), 1L)
  expect_gt(row$sd, 0)
})

test_that("a per-row vector reached through an object member is refused", {
  # The second #721 shape: the formula names `cfg`, which is a list and
  # does not hold one value per row, so the name check passed it.
  member_fit <- function() {
    cfg <- list(z = avc_278$age)
    weibull_278(survival::Surv(int_dead, dead) ~ cfg$z)
  }
  fit <- member_fit()
  expect_true(fit$fit$converged)
  expect_error(hzr_bootstrap(fit, n_boot = 5, seed = 1),
               "'cfg\\$z', which does not follow the rows of `data`")
})

test_that("a scope helper is checked where the refit reads it (#721)", {
  # The scope formula is written at top level, but the refit evaluates it
  # in the stored formula's environment, where the closure lives. Checking
  # it only in its own frame found nothing to evaluate and passed it.
  local_base <- function() {
    zvec <- avc_278$age
    z <- function(x) x + zvec # nolint: object_usage_linter.
    # Through the wrapper, the stored formula keeps this frame as its
    # environment, so the refit finds `z` here and would run silently.
    weibull_278(survival::Surv(int_dead, dead) ~ 1, theta = c(0.3, 1))
  }
  base <- local_base()
  expect_error(
    hzr_bootstrap(base, n_boot = 3, seed = 1, scope = ~ z(mal) + mal,
                  criterion = "wald", slentry = 0.99),
    "'z\\(mal\\)', which does not follow the rows of `data`"
  )
  expect_error(
    hzr_bootstrap(base, n_boot = 3, seed = 1, scope = "z(mal)",
                  criterion = "wald", slentry = 0.99),
    "'z\\(mal\\)', which does not follow the rows of `data`"
  )
})

test_that("a multiphase scope helper is checked in the phase's frame (#721)", {
  mk_phases <- function() {
    zvec <- avc_278$age
    z <- function(x) x + zvec # nolint: object_usage_linter.
    list(
      early    = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                           fixed = "m", formula = ~ mal),
      constant = hzr_phase("constant")
    )
  }
  base <- suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = avc_278, dist = "multiphase",
    phases = mk_phases(), fit = TRUE,
    control = list(n_starts = 1L, conserve = FALSE)
  ))
  expect_error(
    hzr_bootstrap(base, n_boot = 3, seed = 1, scope = list(early = ~ z(age)),
                  criterion = "wald", slentry = 0.99),
    "'z\\(age\\)', which does not follow the rows of `data`"
  )
})

test_that("a bare Surv() response helper is probed without survival attached", {
  # The fit binds `Surv` itself, so a bare `Surv()` works with survival not
  # attached; the probe has to find it the same way, or the response is
  # skipped and its helper's vector is never checked. A test's own frame
  # inherits from the package namespace, which imports `Surv`, so the fit is
  # built in a frame rooted at the global environment, as a user's is. Under
  # devtools::load_all() the attached package exports its imports and `Surv`
  # is visible there anyway, so this runs under R CMD check and CI.
  user <- new.env(parent = globalenv())
  skip_if(exists("Surv", envir = user),
          "`Surv` is visible from the global environment")
  user$avc_278 <- avc_278
  user$hazard <- hazard
  fit <- local({
    capvec <- rep(c(1e6, 0.5), length.out = nrow(avc_278))
    cap <- function(x) pmin(x, capvec) # nolint: object_usage_linter.
    hazard(Surv(cap(int_dead), dead) ~ age, data = avc_278,
           dist = "weibull", theta = c(0.3, 1, 0), fit = TRUE)
  }, envir = user)
  expect_true(fit$fit$converged)
  expect_error(hzr_bootstrap(fit, n_boot = 3, seed = 1),
               "Surv\\(cap\\(int_dead\\), dead\\)'.*does not follow the rows")
})

test_that("a character scope naming a column is not probed as an expression", {
  # hzr_stepwise() resolves a character scope by lookup: a string that is
  # exactly a column names that column, even one called `cumsum(age)`.
  d <- avc_278
  d[["cumsum(age)"]] <- d$age
  fit <- hazard(survival::Surv(int_dead, dead) ~ 1, data = d,
                dist = "weibull", theta = c(0.3, 1), fit = TRUE)
  bs <- suppressWarnings(hzr_bootstrap(fit, n_boot = 3, seed = 1,
                                       scope = "cumsum(age)",
                                       criterion = "wald", slentry = 0.99))
  expect_equal(bs$n_success, 3)
})

# hazard() looks a name in its `weights`, `time` or `status` argument up in
# `data` first. The replicates named their resampled vectors `boot_weights`,
# `boot_time` and so on, so a column of that name replaced the resample, with
# every replicate reported as a success.

test_that("a column named like a resampled vector does not replace it", {
  d <- avc_278
  d$wt <- rep(c(1, 2, 3), length.out = nrow(d))
  d_named <- d
  d_named$boot_weights <- rev(d$wt) + 5
  d_named$boot_time <- rev(d$int_dead) * 3 + 1
  d_named$boot_status <- 1 - d$dead
  reps <- function(fit, ...) {
    b <- suppressWarnings(hzr_bootstrap(fit, n_boot = 3, seed = 11, ...))
    expect_equal(b$n_success, 3)
    b$replicates
  }

  formula_fit <- function(data) {
    hazard(survival::Surv(int_dead, dead) ~ 1, data = data, weights = wt,
           dist = "weibull", theta = c(0.3, 1), fit = TRUE)
  }
  vector_fit <- function(data) {
    hazard(data = data, time = int_dead, status = dead, weights = wt,
           dist = "weibull", theta = c(0.3, 1), fit = TRUE)
  }
  for (fit in list(formula_fit, vector_fit)) {
    plain <- reps(fit(d))
    # The replicates differ, so an equal result is not three equal fits.
    expect_gt(stats::sd(plain$estimate[plain$parameter ==
                                         plain$parameter[[1L]]]), 0)
    expect_equal(reps(fit(d_named)), plain)
  }

  # Select mode refits the base through a call of its own.
  sel <- function(data) {
    reps(formula_fit(data), scope = ~ age, criterion = "wald", slentry = 0.99)
  }
  expect_equal(sel(d_named), sel(d))
  sel_vector <- function(data) {
    fit <- suppressWarnings(hazard(
      data = data, time = int_dead, status = dead, weights = wt,
      dist = "multiphase",
      phases = list(
        early    = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                             fixed = "shapes"),
        constant = hzr_phase("constant")
      ),
      fit = TRUE, control = list(n_starts = 1L, conserve = FALSE)))
    reps(fit, scope = list(early = ~ age), criterion = "wald", slentry = 0.99)
  }
  expect_equal(sel_vector(d_named), sel_vector(d))
})

test_that("the resampled data does not hide an object called boot_data", {
  # The replicates bound the resampled data as `boot_data` where the call's
  # own symbols are looked up, so a user's object of that name was replaced.
  named <- function() {
    boot_data <- list(age = 60)
    weibull_278(survival::Surv(int_dead, dead) ~ I(age / boot_data$age[1]))
  }
  other <- function() {
    bd <- list(age = 60)
    weibull_278(survival::Surv(int_dead, dead) ~ I(age / bd$age[1]))
  }
  est <- function(fit) {
    b <- suppressWarnings(hzr_bootstrap(fit, n_boot = 3, seed = 11))
    expect_equal(b$n_success, 3)
    b$replicates$estimate
  }
  expect_equal(est(named()), est(other()))
  start <- function() {
    boot_data <- list(s = c(0.3, 1))
    hazard(survival::Surv(int_dead, dead) ~ 1, data = avc_278,
           dist = "weibull", theta = boot_data$s, fit = TRUE)
  }
  expect_length(est(start()), 6L)
})

# An unweighted fit stores NULL weights, which the bootstrap read as "saved
# before weights were stored", so it looked the call's `weights = w` up again
# and used whatever `w` had become.

test_that("a fit whose `weights` was NULL stays unweighted", {
  wt <- rep(c(1, 20), length.out = nrow(avc_278))
  est <- function(fit, ...) {
    b <- suppressWarnings(hzr_bootstrap(fit, n_boot = 3, seed = 11, ...))
    expect_equal(b$n_success, 3)
    b$replicates$estimate
  }
  sel <- list(scope = ~ age, criterion = "wald", slentry = 0.99)
  plain_fit <- weibull_278(survival::Surv(int_dead, dead) ~ 1,
                           theta = c(0.3, 1))
  plain <- est(plain_fit)
  plain_sel <- do.call(est, c(list(plain_fit), sel))
  wrapped <- function(w_null = NULL) {
    hazard(survival::Surv(int_dead, dead) ~ 1, data = avc_278,
           weights = w_null, dist = "weibull", theta = c(0.3, 1), fit = TRUE)
  }
  fit <- wrapped()
  expect_null(fit$data$weights)

  # No `w_null` where the bootstrap is called: this stopped, "not found".
  expect_equal(est(fit), plain)

  # An unrelated one where the bootstrap is called.
  from_caller <- function(...) {
    w_null <- wt # nolint: object_usage_linter.
    b <- suppressWarnings(hzr_bootstrap(fit, n_boot = 3, seed = 11, ...))
    b$replicates$estimate
  }
  expect_equal(from_caller(), plain)

  # Reassigned where the fit was made, which is where a replicate's call
  # looks its names up.
  assign("w_null", wt, envir = fit$call_env)
  expect_equal(est(fit), plain)
  expect_equal(do.call(est, c(list(fit), sel)), plain_sel)

  # The weights would have changed the answer, so the matches above say
  # they were not used.
  weighted <- hazard(survival::Surv(int_dead, dead) ~ 1, data = avc_278,
                     weights = wt, dist = "weibull", theta = c(0.3, 1),
                     fit = TRUE)
  expect_false(isTRUE(all.equal(est(weighted), plain)))
})

test_that("a fit whose `event_weights` was NULL stays without them", {
  ew <- ifelse(avc_278$dead == 1, rep(c(1, 20), length.out = nrow(avc_278)), 1)
  mp <- function(ew_null = NULL) {
    suppressWarnings(hazard(
      survival::Surv(int_dead, dead) ~ 1, data = avc_278,
      event_weights = ew_null, dist = "multiphase",
      phases = list(
        early    = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                             fixed = "shapes"),
        constant = hzr_phase("constant")
      ),
      fit = TRUE, control = list(n_starts = 1L, conserve = FALSE)))
  }
  est <- function(fit) {
    b <- suppressWarnings(hzr_bootstrap(fit, n_boot = 3, seed = 11))
    expect_equal(b$n_success, 3)
    b$replicates$estimate
  }
  fit <- mp()
  plain <- est(fit)
  assign("ew_null", ew, envir = fit$call_env)
  expect_equal(est(fit), plain)
  expect_false(isTRUE(all.equal(est(mp(ew)), plain)))
})

test_that("replicates do not change the fit or each other", {
  # The refits ran in the fit's own environment, so an argument that assigns
  # to a variable it reads moved the start of every later replicate, and the
  # same seed gave another answer the second time.
  make <- function() {
    k <- 1
    hazard(survival::Surv(int_dead, dead) ~ 1, data = avc_278,
           dist = "weibull", theta = {
             k <- k * 1.5
             c(0.3 * k, 1)
           }, fit = TRUE)
  }
  fit <- make()
  k0 <- fit$call_env$k
  for (extra in list(list(), list(scope = ~ age, criterion = "wald",
                                  slentry = 0.99))) {
    run <- function() {
      suppressWarnings(do.call(hzr_bootstrap, c(
        list(fit, n_boot = 3, seed = 11), extra)))
    }
    first <- run()
    expect_equal(fit$call_env$k, k0)
    expect_equal(first$n_success, 3)
    expect_identical(run()$replicates, first$replicates)
  }
})

# A fit made at top level: the call and everything it names sit in
# globalenv(), under names no other test uses. `names` is a list of values,
# `call` an unevaluated hazard() call.
at_top_level <- function(names, call, env = parent.frame()) {
  names$tl_data <- avc_278
  list2env(names, envir = globalenv())
  withr::defer(rm(list = names(names), envir = globalenv()), envir = env)
  suppressWarnings(eval(call, globalenv()))
}

test_that("reusing a name after a top-level fit does not change the model", {
  est <- function(fit, ...) {
    b <- suppressWarnings(hzr_bootstrap(fit, n_boot = 3, seed = 11, ...))
    expect_equal(b$n_success, 3)
    b$replicates[c("parameter", "estimate")]
  }
  reuse <- function(...) list2env(list(...), envir = globalenv())
  shapes <- function(t_half) {
    list(early    = hzr_phase("cdf", t_half = t_half, nu = 1.4, m = 1,
                              fixed = "shapes"),
         constant = hzr_phase("constant"))
  }

  mp <- quote(TemporalHazard::hazard(
    survival::Surv(int_dead, dead) ~ 1, data = tl_data, dist = tl_dist,
    phases = tl_phases, fit = TRUE, control = list(n_starts = 1L)))
  fit <- at_top_level(list(tl_dist = "multiphase", tl_phases = shapes(0.15)),
                      mp)
  before <- est(fit)
  sel <- list(scope = list(early = ~ age), criterion = "wald", slentry = 0.99)
  before_sel <- do.call(est, c(list(fit), sel))
  reuse(tl_phases = shapes(3))
  expect_equal(est(fit), before)
  expect_equal(do.call(est, c(list(fit), sel)), before_sel)
  # The other phases give another answer, so the matches above say they were
  # not used.
  other <- suppressWarnings(eval(mp, globalenv()))
  expect_false(isTRUE(all.equal(est(other), before)))
  reuse(tl_dist = "weibull")
  expect_equal(est(fit), before)

  # The formula, by name; its coefficient was reported under the old label.
  wb <- at_top_level(
    list(tl_form = survival::Surv(int_dead, dead) ~ age,
         tl_start = c(0.3, 1, 0, 0), tl_windows = 5),
    quote(TemporalHazard::hazard(tl_form, data = tl_data, dist = "weibull",
                                 theta = tl_start, time_windows = tl_windows,
                                 fit = TRUE)))
  before <- est(wb)
  reuse(tl_form = survival::Surv(int_dead, dead) ~ mal, tl_start = 1,
        tl_windows = 50)
  expect_equal(est(wb), before)

  # Only the names the fit does not store are copied: not `data`.
  expect_setequal(ls(wb$call_env), "tl_form")
})

test_that("starting values given as an expression are the fit's own", {
  # `theta = tl_st$theta` was read again for each replicate, so reusing
  # `tl_st` started every replicate somewhere else, with no warning.
  est <- function(fit, ...) {
    b <- suppressWarnings(hzr_bootstrap(fit, n_boot = 3, seed = 11, ...))
    expect_equal(b$n_success, 3)
    b$replicates[c("parameter", "estimate")]
  }
  first <- c(-1.5, log(0.15), 1.4, 1, -7.5)
  far <- c(-6, log(50), 3, 2, -1)
  mp <- quote(TemporalHazard::hazard(
    survival::Surv(int_dead, dead) ~ 1, data = tl_data, dist = "multiphase",
    phases = list(early = TemporalHazard::hzr_phase("cdf", t_half = 0.15,
                                                    nu = 1.4, m = 1),
                  constant = TemporalHazard::hzr_phase("constant")),
    theta = tl_st$theta, fit = TRUE,
    control = list(n_starts = 1L, limit_restart = FALSE)))
  fit <- at_top_level(list(tl_st = list(theta = first),
                           tl_st2 = list(theta = c(0.3, 1))), mp)
  expect_identical(fit$spec$theta_start, first)
  before <- est(fit)
  assign("tl_st", list(theta = far), envir = globalenv())
  # The new start does lead somewhere else, so the match below says it was
  # not used.
  other <- suppressWarnings(eval(mp, globalenv()))
  expect_gt(abs(other$fit$objective - fit$fit$objective), 0.01)
  expect_equal(est(fit), before)
  # Gone altogether, each replicate used to fail.
  assign("tl_st", NULL, envir = globalenv())
  expect_equal(est(fit), before)

  # A single distribution, and the base refit of a selection.
  wb <- eval(quote(TemporalHazard::hazard(
    survival::Surv(int_dead, dead) ~ 1, data = tl_data, dist = "weibull",
    theta = tl_st2$theta, fit = TRUE)), globalenv())
  sel <- list(scope = ~ age, criterion = "wald", slentry = 0.99)
  before <- est(wb)
  before_sel <- do.call(est, c(list(wb), sel))
  assign("tl_st2", list(theta = c(NA, 1)), envir = globalenv())
  expect_equal(est(wb), before)
  expect_equal(do.call(est, c(list(wb), sel)), before_sel)
})

test_that("a fit keeps the starting values it was given, restarted or not", {
  start <- c(0.3, 1)
  wb <- hazard(survival::Surv(int_dead, dead) ~ 1, data = avc_278,
               dist = "weibull", theta = start, fit = TRUE)
  expect_identical(wb$spec$theta_start, start)
  none <- suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = avc_278, dist = "multiphase",
    phases = list(constant = hzr_phase("constant")), fit = TRUE))
  expect_true("theta_start" %in% names(none$spec))
  expect_null(none$spec$theta_start)
})

test_that("a `scope` reads a reused name as it is now", {
  # The helper still builds the fitted design, but treats `status` in another
  # way. A copy of the old one, kept with the fit, would screen the old term.
  data("avc", package = "TemporalHazard", envir = environment())
  avc <- stats::na.omit(avc)
  fit <- at_top_level(
    list(tl_avc = avc, tl_high = function(x) x > stats::median(x)),
    quote(TemporalHazard::hazard(
      survival::Surv(int_dead, dead) ~ tl_high(age), data = tl_avc,
      dist = "weibull", theta = c(0.3, 1, 0), fit = TRUE)))
  now <- function(x) if (max(x) < 10) x >= 2 else x > stats::median(x)
  expect_false(all(now(avc$status) ==
                     (avc$status > stats::median(avc$status))))
  assign("tl_high", now, envir = globalenv())
  sw <- suppressWarnings(hzr_stepwise(
    fit, scope = ~ tl_high(status), data = avc, criterion = "wald",
    direction = "forward", slentry = 0.999, slstay = 0.9999, trace = FALSE))
  direct <- hazard(
    survival::Surv(int_dead, dead) ~ now(age) + now(status), data = avc,
    dist = "weibull", theta = c(0.3, 1, 0, 0), fit = TRUE)
  expect_length(sw$fit$theta, 4L)
  expect_equal(sw$fit$objective, direct$fit$objective, tolerance = 1e-6)
})

test_that("a formula that no longer builds the fitted design is refused", {
  boot <- function(fit) {
    suppressWarnings(hzr_bootstrap(fit, n_boot = 3, seed = 11))
  }
  # Inside a formula object, or a phase, a constant is read when it is used.
  cutoff <- 50
  form <- survival::Surv(int_dead, dead) ~ I(age > cutoff)
  wb <- hazard(form, data = avc_278, dist = "weibull", theta = c(0.3, 1, 0),
               fit = TRUE)
  phase_form <- ~ I(age > cutoff)
  # A row missing in one phase is dropped from both designs.
  gaps <- avc_278
  gaps$gappy <- gaps$mal
  gaps$gappy[4] <- NA
  mp <- suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = gaps, dist = "multiphase",
    phases = list(early    = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                                       fixed = "shapes",
                                       formula = phase_form),
                  constant = hzr_phase("constant", formula = ~ gappy)),
    fit = TRUE, control = list(n_starts = 1L)))
  days <- 1
  resp <- survival::Surv(int_dead * days, dead) ~ 1
  rs <- hazard(resp, data = avc_278, dist = "weibull", theta = c(0.3, 1),
               fit = TRUE)
  surv <- function(t, d) survival::Surv(t, d)
  make_Surv <- function(t, d) surv(t, d)
  en <- hazard(make_Surv(int_dead, dead) ~ 1, data = avc_278,
               dist = "weibull", theta = c(0.3, 1), fit = TRUE)
  expect_equal(boot(wb)$n_success, 3)
  expect_gt(boot(mp)$n_success, 0)
  expect_equal(boot(rs)$n_success, 3)
  expect_equal(boot(en)$n_success, 3)

  cutoff <- 150
  days <- 30
  surv <- function(t, d) survival::Surv(t / 2, t, d)
  expect_error(boot(wb), "the model formula no longer gives")
  expect_error(boot(mp), "the formula of phase 'early' no longer gives")
  expect_error(boot(rs), "the model formula no longer gives")
  # Only the entry times are new: time, status and design are the same.
  expect_error(boot(en), "the model formula no longer gives")

  # The rows used still match, but one the fit dropped would come back.
  filler <- NA
  fill <- suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = gaps, dist = "multiphase",
    phases = list(early    = hzr_phase("cdf", t_half = 0.15, nu = 1.4, m = 1,
                                       fixed = "shapes"),
                  constant = hzr_phase(
                    "constant",
                    formula = ~ ifelse(is.na(gappy), filler, gappy))),
    fit = TRUE, control = list(n_starts = 1L)))
  expect_gt(boot(fill)$n_success, 0)
  filler <- 0
  expect_error(boot(fill), "a phase formula no longer gives")

  # A fit saved by an earlier version did not keep the formula it was given
  # by name, so another one may now hold that name.
  form <- survival::Surv(int_dead, dead) ~ 1
  old <- hazard(form, data = avc_278, dist = "weibull", theta = c(0.3, 1),
                fit = TRUE)
  assign("form", survival::Surv(int_dead, dead) ~ age, envir = old$call_env)
  expect_error(boot(old), "the model formula no longer gives")
})

test_that("a fit saved without `call_env` is checked as it is refitted", {
  # Its names are looked up where the bootstrap is called. The check read
  # them somewhere else, so it could pass one model and refit another.
  limit <- 50
  fit <- hazard(survival::Surv(int_dead, dead) ~ I(age > limit),
                data = avc_278, dist = "weibull", theta = c(0.3, 1, 0),
                fit = TRUE)
  boot <- function(fit, limit) {
    b <- suppressWarnings(hzr_bootstrap(fit, n_boot = 3, seed = 11))
    expect_equal(b$n_success, 3)
    b$replicates$estimate
  }
  before <- boot(fit, 50)
  fit$call_env <- NULL
  expect_equal(boot(fit, 50), before)
  expect_error(boot(fit, 150), "the model formula no longer gives")
})
