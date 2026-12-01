skip_on_cran()
# Too slow for the CRAN check time budget; runs on CI and locally. See
# "Where the check's time actually goes" in AGENTS.md.

# A parameter named in hzr_phase(fixed = ) is held at a value, and with
# `theta` supplied there were two: the phase's and theta's. The fit held
# theta's and never read the phase's, so editing the value in the phase
# changed nothing, with no warning (#743). A fixed value that `theta`
# contradicts now stops the fit, naming the parameter and both values.

fixed_data <- function() {
  set.seed(1)
  n <- 300
  data.frame(time = stats::rweibull(n, 1.5, 5),
             status = stats::rbinom(n, 1, 0.8))
}

fixed_fit <- function(phases, theta, d = fixed_data()) {
  hazard(time = d$time, status = d$status, dist = "multiphase",
         phases = phases, theta = theta, fit = TRUE,
         control = list(n_starts = 1L, conserve = FALSE))
}

g3_fixed_eta <- function(eta = 1) {
  list(late = hzr_phase("g3", tau = 5, gamma = 1.5, alpha = 0.5, eta = eta,
                        fixed = "eta"))
}
# late.log_mu, late.log_tau, late.gamma, late.alpha, late.eta
g3_theta <- function(eta = 1) c(log(0.1), log(5), 1.5, 0.5, eta)

test_that("a theta that contradicts a fixed value stops, naming both (#743)", {
  err <- expect_error(
    suppressWarnings(fixed_fit(g3_fixed_eta(1), g3_theta(1.242))),
    class = "hzr_fixed_theta_conflict"
  )
  msg <- conditionMessage(err)
  expect_match(msg, "late.eta", fixed = TRUE)
  expect_match(msg, "1.242", fixed = TRUE)
  expect_match(msg, "hzr_phase()", fixed = TRUE)
  expect_identical(err$parameters, "late.eta")
})

test_that("a theta that agrees fits, and holds the phase's value", {
  fit <- suppressWarnings(fixed_fit(g3_fixed_eta(1.242), g3_theta(1.242)))
  expect_identical(unname(fit$fit$theta[["late.eta"]]), 1.242)
})

test_that("a free parameter's theta is a start, and may differ from its phase", {
  # alpha is free here: theta's 0.8 against the phase's 0.5 is a start value.
  th <- g3_theta(1)
  th[4] <- 0.8
  expect_no_error(suppressWarnings(fixed_fit(g3_fixed_eta(1), th)))
})

test_that("every disagreeing fixed parameter is named, with its natural value", {
  # The issue's shape: a cdf phase with fixed shapes. log_t_half is reported
  # with t_half beside it, the value the user wrote in hzr_phase().
  ph <- list(early = hzr_phase("cdf", t_half = 1, nu = 1, m = 1,
                               fixed = "shapes"),
             constant = hzr_phase("constant"))
  th <- c(log(0.48), log(0.2036), -1.17, 0, log(0.1))
  err <- expect_error(suppressWarnings(fixed_fit(ph, th)),
                      class = "hzr_fixed_theta_conflict")
  expect_identical(err$parameters,
                   c("early.log_t_half", "early.nu", "early.m"))
  expect_match(conditionMessage(err), "t_half = 0.2036", fixed = TRUE)
})

test_that("a constrained (derived) shape is not refused", {
  # Its theta value is replaced by the one its rule derives, with a warning
  # of its own; that is not a fixed value, and #743 does not apply.
  ph <- list(late = hzr_phase("g3", tau = 5, gamma = 2, eta = 1,
                              constraint = "alpha_gamma_eta"))
  th <- c(log(0.1), log(5), 2, 9, 1)
  w <- testthat::capture_warnings(fit <- fixed_fit(ph, th))
  expect_s3_class(fit, "hazard")
  expect_true(any(grepl("the value its phase's constraint derives", w,
                        fixed = TRUE)))
})

test_that("a refit from a fit's own estimates is not refused", {
  # hzr_bootstrap(), hzr_stepwise() and the limit restart refit from the
  # fitted theta with the fit's own phases.
  ph <- g3_fixed_eta(1.242)
  fit <- suppressWarnings(fixed_fit(ph, g3_theta(1.242)))
  expect_no_error(suppressWarnings(fixed_fit(ph, fit$fit$theta)))
})

test_that("a refit after the alpha = 1 hold is not refused", {
  # With alpha fixed at 1, PROC HAZARD's hold (#415) rewrites tau's slot of
  # the working theta and fixes it. The user's phases are what the fit
  # stores, so a refit from the fitted theta must still agree with them.
  ph <- list(late = hzr_phase("g3", tau = 5, gamma = 1.5, alpha = 1, eta = 1,
                              fixed = c("alpha", "tau")))
  fit <- suppressWarnings(fixed_fit(ph, c(log(0.1), log(5), 1.5, 1, 1)))
  expect_s3_class(fit, "hazard")
  expect_no_error(suppressWarnings(fixed_fit(ph, fit$fit$theta)))
})

test_that("under the alpha = 1 hold a real conflict is still refused", {
  # The known positive for the test above: comparing after the hold must not
  # wave through a theta whose fixed alpha differs from its phase's.
  ph <- list(late = hzr_phase("g3", tau = 5, gamma = 1.5, alpha = 1, eta = 1,
                              fixed = c("alpha", "tau")))
  err <- expect_error(
    suppressWarnings(fixed_fit(ph, c(log(0.1), log(5), 1.5, 0.5, 1))),
    class = "hzr_fixed_theta_conflict")
  expect_identical(err$parameters, "late.alpha")
})

test_that("under the hold a conflict names the raw parameter that differs", {
  # With alpha fixed at 1 only gamma * eta is a parameter, so the comparison
  # is made on the product. The message still names what the user wrote:
  # eta 4.5 against 3, not a held gamma shown equal on both sides.
  ph <- list(late = hzr_phase("g3", tau = 5, gamma = 2, alpha = 1, eta = 3,
                              fixed = c("alpha", "gamma", "eta")))
  err <- expect_error(
    suppressWarnings(fixed_fit(ph, c(log(0.1), log(5), 2, 1, 4.5))),
    class = "hzr_fixed_theta_conflict")
  expect_identical(err$parameters, "late.eta")
  msg <- conditionMessage(err)
  expect_match(msg, "late.eta: theta 4.5, hzr_phase() 3", fixed = TRUE)
  expect_match(msg, "gamma * eta is a parameter; theta 9, hzr_phase() 6",
               fixed = TRUE)
})

test_that("a missing value in a fixed slot is a conflict", {
  # hazard() refuses a non-finite theta before this check is reached; the
  # check must still not wave one through for a caller that skips that.
  ph <- list(early = hzr_phase("cdf", t_half = 1, nu = 1, m = 1,
                               fixed = "shapes"),
             constant = hzr_phase("constant"))
  th <- c(log(0.48), 0, NA, 1, log(0.1))
  expect_error(suppressWarnings(fixed_fit(ph, th)), "finite")
  check <- function(theta, phases) {
    phases <- .hzr_validate_phases(phases)
    counts <- stats::setNames(rep(0L, length(phases)), names(phases))
    names(theta) <- unlist(.hzr_theta_names_list(
      phases, lapply(phases, function(p) character())))
    .hzr_check_fixed_theta(theta, phases, counts)
  }
  err <- expect_error(check(th, ph), class = "hzr_fixed_theta_conflict")
  expect_identical(err$parameters, "early.nu")
  # A fixed alpha, which also decides whether the hold applies.
  ph <- list(late = hzr_phase("g3", tau = 5, gamma = 2, alpha = 0.5, eta = 3,
                              fixed = "alpha"))
  err <- expect_error(check(c(log(0.1), log(5), 2, NA, 3), ph),
                      class = "hzr_fixed_theta_conflict")
  expect_identical(err$parameters, "late.alpha")
})

test_that("a value within the tolerance is held at the phase's value", {
  # Agreeing to 1e-8 is agreeing; the value held is the phase's, exactly.
  fit <- suppressWarnings(fixed_fit(g3_fixed_eta(1.242),
                                    g3_theta(1.242 + 1e-10)))
  expect_identical(unname(fit$fit$theta[["late.eta"]]), 1.242)
})

test_that("the hold is decided phase by phase", {
  # Phase a carries a fit's own held theta (tau folded into mu, log_tau 0),
  # which agrees with its phase after the hold. Phase b's fixed alpha is a
  # real conflict, and it alone is named: it does not switch phase a back to
  # a raw comparison that would call a's log_tau a conflict too.
  ph <- list(
    a = hzr_phase("g3", tau = 5, gamma = 1.5, alpha = 1, eta = 1,
                  fixed = c("alpha", "tau")),
    b = hzr_phase("g3", tau = 2, gamma = 1, alpha = 0.5, eta = 1,
                  fixed = "alpha"))
  th <- c(log(0.1) - 1.5 * log(5), 0, 1.5, 1, 1,
          log(0.05), log(2), 1, 0.7, 1)
  err <- expect_error(suppressWarnings(fixed_fit(ph, th)),
                      class = "hzr_fixed_theta_conflict")
  expect_identical(err$parameters, "b.alpha")
})
