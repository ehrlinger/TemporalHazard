# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# A supplied multiphase `theta` must have one entry per parameter: each
# phase's log_mu and shape slots, then one coefficient per column of the
# design the phase uses (its own `formula`, or the global one it inherits).
# The only check compared the length with the global design's column count,
# and only as a lower bound, so a longer `theta` fitted with the extra
# entries carried along, and a shorter one failed inside the fit with
# "'names' attribute [13] must be the same length as the vector [11]" (#408).

theta_len_data <- function() {
  withr::local_seed(11)
  n <- 200
  d <- data.frame(f1 = factor(sample(c("a", "b", "c"), n, TRUE)),
                  # Centred: at a mean of 50, early.log_mu and early.age
                  # were confounded (correlation -0.998), noise in a length
                  # test.
                  age = stats::rnorm(n))
  d$time <- stats::rexp(n, 0.3)
  d$dead <- stats::rbinom(n, 1, 0.7)
  d
}

theta_len_phases <- function(own_formula = NULL) {
  list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1, fixed = "m",
                         formula = own_formula),
       constant = hzr_phase("constant"))
}

theta_len_fit <- function(theta, phases = theta_len_phases(), fit = TRUE) {
  hazard(survival::Surv(time, dead) ~ f1, data = theta_len_data(),
         dist = "multiphase", phases = phases, theta = theta, fit = fit,
         control = list(n_starts = 1L, conserve = FALSE))
}

# Both phases inherit `~ f1` (columns f1b, f1c): early takes log_mu,
# log_t_half, nu, m and two coefficients (6), constant takes log_mu and two
# coefficients (3), so the model takes 9.
theta_ok <- c(0, log(0.5), 1, 1, 0, 0, log(0.3), 0, 0)

test_that("a multiphase theta of the right length fits (#408)", {
  fit <- suppressWarnings(theta_len_fit(theta_ok))
  expect_length(fit$fit$theta, 9L)
  expect_true(is.finite(fit$fit$objective))
  # #735: the limit layer restarts this fixture; a change in that fails here.
  expect_limit(fit, "restarted", "weak_na")
})

test_that("a longer multiphase theta stops, naming both lengths (#408)", {
  expect_error(theta_len_fit(c(theta_ok, 0, 0)),
               "'theta' has 11 entries, but this model takes 9 \\(early 6, constant 3\\)")
})

test_that("a shorter multiphase theta stops with the same message (#408)", {
  # Was "'names' attribute [9] must be the same length as the vector [7]",
  # raised from inside the fit.
  expect_error(theta_len_fit(theta_ok[1:7]),
               "'theta' has 7 entries, but this model takes 9 \\(early 6, constant 3\\)")
})

test_that("a phase with its own formula is counted from that formula (#408)", {
  # early: log_mu, log_t_half, nu, m, age (5); constant inherits ~ f1 (3).
  ph <- theta_len_phases(~ age)
  own_ok <- c(0, log(0.5), 1, 1, 0, log(0.3), 0, 0)
  fit <- suppressWarnings(theta_len_fit(own_ok, phases = ph))
  expect_length(fit$fit$theta, 8L)
  # #735: the limit layer restarts this fixture; a change in that fails here.
  expect_limit(fit, "restarted", "weak_na")
  # The old design's length for this model (the inherited count, 9) is one
  # too many here, so counting every phase from the global design would
  # pass this and fail the fit above.
  expect_error(theta_len_fit(c(own_ok, 0), phases = ph),
               "'theta' has 9 entries, but this model takes 8 \\(early 5, constant 3\\)")
})

test_that("an unfitted multiphase model still carries theta as supplied (#408)", {
  # fit = FALSE returns theta itself, so the caller sees what was passed;
  # the stop is for a fit, where extra entries would corrupt the result.
  obj <- theta_len_fit(c(theta_ok, 0, 0), fit = FALSE)
  expect_identical(obj$fit$theta, c(theta_ok, 0, 0))
})

test_that("an unfitted model is not held to the global design's width (#558)", {
  # Both phases have their own formula and take 6 entries; the global design
  # has 7 columns. The bound against those columns refused this theta.
  d <- theta_len_data()
  for (k in 1:5) d[[paste0("v", k)]] <- stats::rnorm(nrow(d))
  ph <- list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1,
                               formula = ~ 1),
             constant = hzr_phase("constant", formula = ~ age))
  th <- c(0, log(0.5), 1, 1, log(0.3), 0)
  obj <- hazard(survival::Surv(time, dead) ~ f1 + v1 + v2 + v3 + v4 + v5,
                data = d, dist = "multiphase", phases = ph, theta = th,
                fit = FALSE)
  expect_identical(ncol(obj$data$x), 7L)
  expect_identical(obj$fit$theta, th)
})

test_that("no theta still means the fit builds its own starts (#408)", {
  # Shapes fixed: free, this fixture's nu runs to the step limit from the
  # default start and hazard() refuses (#683). The starts are still built
  # for every slot, fixed or free, so the length is the same 9.
  ph <- list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1,
                               fixed = "shapes"),
             constant = hzr_phase("constant"))
  fit <- suppressWarnings(theta_len_fit(NULL, phases = ph))
  expect_null(fit$fit$limit)
  expect_length(fit$fit$theta, 9L)
})

test_that("the length message counts fixed shapes, as the check does (#408)", {
  # Every early shape fixed: the phase still takes all three shape slots, so
  # the model takes 9, and a message saying "free shapes" would have led the
  # reader to count 6 (early 3, constant 3).
  ph <- list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1,
                               fixed = "shapes"),
             constant = hzr_phase("constant"))
  err <- tryCatch(theta_len_fit(c(theta_ok, 0), phases = ph),
                  error = function(e) conditionMessage(e))
  expect_match(err, "'theta' has 10 entries, but this model takes 9 \\(early 6, constant 3\\)")
  expect_match(err, "shape parameters whether fixed or free", fixed = TRUE)
  expect_no_match(err, "free shapes", fixed = TRUE)
  # A g3 phase takes four shape slots: log_mu, log_tau, gamma, alpha, eta,
  # then the two inherited f1 coefficients.
  ph_g3 <- list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1,
                                  fixed = "m"),
                late = hzr_phase("g3"))
  expect_error(theta_len_fit(c(theta_ok[1:6], rep(0, 8)), phases = ph_g3),
               "'theta' has 14 entries, but this model takes 13 \\(early 6, late 7\\)")
})
