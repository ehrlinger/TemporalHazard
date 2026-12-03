# Under objective = "sas" an interval-censored row contributes PROC HAZARD's
# interval-mean-hazard term, so the maximised value is not a log-likelihood.
# print(), summary() and the stepwise trace called it one (#544, #556): a
# reader comparing it with another model's log-likelihood, or taking an LR
# or AIC from it, got a finite, plausible and wrong number.

sas_label_data <- function(n = 120, intervals = TRUE) {
  withr::local_seed(544)
  st <- rep(if (intervals) c(1, 0, 2) else c(1, 0, 0), length.out = n)
  lo <- seq(0.10, 2.40, length.out = n)
  up <- lo + seq(0.20, 4.00, length.out = n)
  tt <- ifelse(st == 2, up, lo + 0.4)
  data.frame(tt = tt, st = st, lo = ifelse(st == 2, lo, 0),
             x = stats::rbinom(n, 1, 0.5))
}

sas_label_fit <- function(d, objective) {
  suppressWarnings(hazard(
    time = d$tt, status = d$st, time_lower = d$lo, time_upper = d$tt,
    dist = "multiphase", objective = objective, fit = TRUE, data = d,
    phases = list(early = hzr_phase("cdf", t_half = 0.8, nu = 0.4, m = -0.6),
                  constant = hzr_phase("constant")),
    control = list(n_starts = 1)))
}

printed <- function(x) paste(utils::capture.output(print(x)), collapse = "\n")

test_that("a SAS objective is not printed or summarised as a log-likelihood (#544)", {
  skip_on_cran()
  d <- sas_label_data()
  fs <- sas_label_fit(d, "sas")
  fl <- sas_label_fit(d, "likelihood")
  # The premise: the two objectives differ on these data, and the SAS value
  # is not the log-likelihood at its own estimates.
  ll_at_sas <- as.numeric(hzr_evaluate(fl, coef(fs))$logLik)
  expect_gt(abs(fs$fit$objective - ll_at_sas), 1)

  out <- printed(fs)
  expect_match(out, "SAS objective:", fixed = TRUE)
  expect_false(grepl("log-lik:", out, fixed = TRUE))

  s <- summary(fs)
  expect_identical(s$log_lik, NA_real_)
  expect_identical(s$objective, "sas")
  expect_identical(s$objective_value, fs$fit$objective)
  out_s <- printed(s)
  expect_match(out_s, "SAS objective:", fixed = TRUE)
  expect_false(grepl("log-lik:", out_s, fixed = TRUE))

  # Known positive: the likelihood fit keeps its label and its value.
  expect_match(printed(fl), "log-lik:", fixed = TRUE)
  sl <- summary(fl)
  expect_identical(sl$log_lik, fl$fit$objective)
  expect_identical(sl$objective, "likelihood")
  expect_match(printed(sl), "log-lik:", fixed = TRUE)
})

test_that("without interval-censored rows the SAS objective is the log-likelihood (#544)", {
  skip_on_cran()
  d <- sas_label_data(intervals = FALSE)
  fs <- sas_label_fit(d, "sas")
  fl <- sas_label_fit(d, "likelihood")
  expect_equal(fs$fit$objective, fl$fit$objective, tolerance = 1e-8)
  expect_match(printed(fs), "log-lik:", fixed = TRUE)
  expect_identical(summary(fs)$log_lik, fs$fit$objective)
  # #735: the limit layer restarts this fixture; a change in that fails here.
  expect_limit(fs, "restarted", "weak_na")
  expect_limit(fl, "restarted", "weak_na")
})

test_that("interval rows the fit did not read do not change the label (#544)", {
  skip_on_cran()
  # Every interval row given weight 0: the fitted SAS objective reads none of
  # them, so it is the log-likelihood and keeps that label.
  d <- sas_label_data()
  w <- ifelse(d$st == 2, 0, 1)
  fit <- suppressWarnings(hazard(
    time = d$tt, status = d$st, time_lower = d$lo, time_upper = d$tt,
    weights = w, dist = "multiphase", objective = "sas", fit = TRUE,
    phases = list(early = hzr_phase("cdf", t_half = 0.8, nu = 0.4, m = -0.6),
                  constant = hzr_phase("constant")),
    control = list(n_starts = 1)))
  expect_true(any(fit$data$status == 2))
  expect_match(printed(fit), "log-lik:", fixed = TRUE)
  expect_identical(summary(fit)$log_lik, fit$fit$objective)
})

test_that("interval rows a phase design dropped do not change the label (#544)", {
  skip_on_cran()
  # A phase covariate missing on every interval row: the multiphase design
  # drops those rows (fit$fit$rows_used), so the SAS objective reads none.
  d <- sas_label_data()
  # Seeded: unseeded, the draw (and with it the fit) depended on the tests
  # that ran before this one (#739).
  withr::local_seed(5440)
  d$z <- ifelse(d$st == 2, NA, stats::rnorm(nrow(d)))
  fit <- suppressWarnings(hazard(
    time = d$tt, status = d$st, time_lower = d$lo, time_upper = d$tt,
    data = d, dist = "multiphase", objective = "sas", fit = TRUE,
    phases = list(early = hzr_phase("cdf", t_half = 0.8, nu = 0.4, m = -0.6,
                                    formula = ~ z),
                  constant = hzr_phase("constant")),
    control = list(n_starts = 1)))
  # The premise: the rows are stored, and the fit did not read them.
  expect_true(any(fit$data$status == 2))
  expect_false(any(fit$fit$rows_used[fit$data$status == 2]))
  # #735: the limit layer examines this fixture and never refuses it. Its
  # verdict moved with the unseeded draw above (restarted or kept, on a flat
  # direction, an unusable Hessian or a flat span) and is not measured on
  # CI since, so only the weak-only family is pinned.
  expect_limit(fit, c("restarted", "kept"), c("weak", "weak_na", "span"))
  expect_match(printed(fit), "log-lik:", fixed = TRUE)
  expect_identical(summary(fit)$log_lik, fit$fit$objective)
})

test_that("an AIC screen warns once a step restores interval rows (#544)", {
  skip_on_cran()
  # The base fit drops every interval row through a phase covariate missing
  # on them, so it reads none; dropping that covariate restores them.
  d <- sas_label_data()
  withr::local_seed(1)
  # Seeded: unseeded, the draw (and with it the fit) depended on the tests
  # that ran before this one (#739).
  withr::local_seed(5440)
  d$z <- ifelse(d$st == 2, NA, stats::rnorm(nrow(d)))
  base <- suppressWarnings(hazard(
    time = d$tt, status = d$st, time_lower = d$lo, time_upper = d$tt,
    data = d, dist = "multiphase", objective = "sas", fit = TRUE,
    phases = list(early = hzr_phase("cdf", t_half = 0.8, nu = 0.4, m = -0.6,
                                    fixed = "shapes", formula = ~ z),
                  constant = hzr_phase("constant")),
    control = list(n_starts = 1)))
  expect_false(.hzr_objective_not_loglik(base))
  classes <- character()
  sw <- withCallingHandlers(
    suppressMessages(hzr_stepwise(base, data = d,
                                  direction = "backward", criterion = "aic",
                                  trace = FALSE)),
    warning = function(w) {
      classes <<- c(classes, class(w)[1L])
      invokeRestart("muffleWarning")
    })
  # The premise: the screen dropped z, so the final model reads them.
  expect_true("drop" %in% sw$steps$action)
  expect_true(.hzr_objective_not_loglik(sw))
  expect_identical(sum(classes == "hzr_stepwise_sas_objective"), 1L)
})

test_that("summary()'s new fields come last (#544)", {
  skip_on_cran()
  s <- summary(sas_label_fit(sas_label_data(), "sas"))
  n <- length(names(s))
  expect_identical(names(s)[c(n - 1L, n)], c("objective", "objective_value"))
})

test_that("the formula interface's interval rows are seen too (#544)", {
  skip_on_cran()
  d <- sas_label_data()
  d$lo2 <- ifelse(d$st == 2, d$lo, d$tt)
  d$hi2 <- ifelse(d$st == 0, Inf, d$tt)
  fit <- suppressWarnings(hazard(
    survival::Surv(lo2, hi2, type = "interval2") ~ 1, data = d,
    dist = "multiphase", objective = "sas", fit = TRUE,
    phases = list(early = hzr_phase("cdf", t_half = 0.8, nu = 0.4, m = -0.6),
                  constant = hzr_phase("constant")),
    control = list(n_starts = 1)))
  # The premise: Surv's interval code (3) was stored as this package's 2.
  expect_equal(as.numeric(fit$data$status), d$st)
  expect_match(printed(fit), "SAS objective:", fixed = TRUE)
  expect_identical(summary(fit)$log_lik, NA_real_)
})

test_that("an AIC screen on a SAS objective says it is not an AIC (#544)", {
  skip_on_cran()
  d <- sas_label_data()
  fs <- sas_label_fit(d, "sas")
  classes <- character()
  withCallingHandlers(
    suppressMessages(hzr_stepwise(fs, scope = list(constant = ~ x), data = d,
                                  criterion = "aic", trace = FALSE)),
    warning = function(w) {
      classes <<- c(classes, class(w)[1L])
      invokeRestart("muffleWarning")
    })
  expect_identical(sum(classes == "hzr_stepwise_sas_objective"), 1L)
  # Known positive: a Wald screen on the same fit does not warn so.
  expect_no_warning(
    withCallingHandlers(
      suppressMessages(hzr_stepwise(fs, scope = list(constant = ~ x),
                                    data = d, criterion = "wald",
                                    trace = FALSE)),
      warning = function(w) {
        if (!inherits(w, "hzr_stepwise_sas_objective")) {
          invokeRestart("muffleWarning")
        }
      }),
    class = "hzr_stepwise_sas_objective")
})

test_that("the stepwise trace labels a SAS objective as one (#556)", {
  skip_on_cran()
  d <- sas_label_data()
  fs <- sas_label_fit(d, "sas")
  sw <- suppressWarnings(suppressMessages(hzr_stepwise(
    fs, scope = list(constant = ~ x), data = d, criterion = "wald",
    trace = FALSE)))
  trace <- paste(sw$trace_msg, collapse = "\n")
  expect_match(trace, "SAS objective = ", fixed = TRUE)
  expect_false(grepl("logLik = ", trace, fixed = TRUE))
})

# #563: the messages that compare or name the objective -------------------
#
# The leftovers of #544. Each message below called an `objective = "sas"`
# value a log-likelihood. The fixture is avc with every third death made
# interval-censored, so the SAS objective is not a log-likelihood, and it is
# healthy enough that `status` enters `early` on a Wald test.

sas_563_data <- function() {
  data("avc", package = "TemporalHazard", envir = environment())
  d <- avc[stats::complete.cases(avc), ]
  ev <- which(d$dead == 1)
  iv <- ev[seq(1, length(ev), by = 3)]
  d$st <- d$dead
  d$st[iv] <- 2
  d$lo <- 0
  d$lo[iv] <- d$int_dead[iv] * 0.5
  d
}

sas_563_fit <- function(d, objective, fit = TRUE) {
  suppressWarnings(hazard(
    time = d$int_dead, status = d$st, time_lower = d$lo,
    time_upper = d$int_dead, data = d, dist = "multiphase",
    objective = objective, fit = fit,
    phases = list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1,
                                    fixed = "shapes"),
                  constant = hzr_phase("constant")),
    control = list(n_starts = 1L)))
}

# Every warning's message, in order, with the run's value.
sas_563_warnings <- function(expr) {
  msgs <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    msgs <<- c(msgs, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, msgs = msgs)
}

# A forward step's entered model, marked as ending `below` units under the
# model it was entered from.
sas_563_mock_fell <- function(below, env = parent.frame()) {
  orig <- .hzr_stepwise_forward_step
  local_mocked_bindings(
    .hzr_stepwise_forward_step = function(...) {
      out <- orig(...)
      if (isTRUE(out$accepted)) {
        out$fit$fit$objective <- out$fit$fit$objective - below
      }
      out
    },
    .env = env
  )
}

test_that("a forward step that lowers a SAS objective says so (#563)", {
  skip_on_cran()
  d <- sas_563_data()
  run <- function(fit) {
    sas_563_warnings(hzr_stepwise(
      fit, scope = list(early = ~ status), data = d, direction = "forward",
      criterion = "wald", slentry = 0.5, trace = FALSE, max_steps = 1L,
      control = list(n_starts = 1L)))
  }
  # The genuine step gains about 19 units; 100 puts it well below its base.
  sas_563_mock_fell(100)

  fs <- sas_563_fit(d, "sas")
  expect_true(.hzr_objective_not_loglik(fs))
  out <- run(fs)
  expect_identical(out$value$criteria$n_nonmonotone_entries, 1L)
  fell <- grep("FELL", out$msgs, fixed = TRUE, value = TRUE)
  expect_length(fell, 1L)
  expect_match(fell, "entered status (early) and the SAS objective FELL",
               fixed = TRUE)
  expect_match(fell, "`$steps$delta_logLik`, which holds the change in the SAS objective.",
               fixed = TRUE)
  expect_false(grepl("log-likelihood", fell, fixed = TRUE))

  # Known positive: a likelihood fit keeps its wording.
  out_l <- run(sas_563_fit(d, "likelihood"))
  fell_l <- grep("FELL", out_l$msgs, fixed = TRUE, value = TRUE)
  expect_length(fell_l, 1L)
  expect_match(fell_l, "and the log-likelihood FELL", fixed = TRUE)
  expect_match(fell_l, "See `$steps$delta_logLik`.", fixed = TRUE)
})

test_that("the AIC refusal of an unfitted base names a SAS objective (#563)", {
  skip_on_cran()
  d <- sas_563_data()
  refuse <- function(fit) {
    tryCatch(suppressWarnings(hzr_stepwise(
      fit, scope = list(early = ~ status), data = d, criterion = "aic",
      trace = FALSE)), error = conditionMessage)
  }
  fs <- sas_563_fit(d, "sas", fit = FALSE)
  expect_true(.hzr_objective_not_loglik(fs))
  msg <- refuse(fs)
  expect_match(msg, "delta AIC is measured against its SAS objective.",
               fixed = TRUE)
  expect_match(refuse(sas_563_fit(d, "likelihood", fit = FALSE)),
               "delta AIC is measured against its log-likelihood.",
               fixed = TRUE)
})

# An AIC candidate whose refit ends below its base is declined untested
# (#490). A real refit no longer does (#551), so the status refit is marked
# 11 units below its base; everything downstream of it is real.
sas_563_mock_below <- function(env = parent.frame()) {
  orig <- .hzr_refit_with_scope
  local_mocked_bindings(
    .hzr_refit_with_scope = function(current, action = c("add", "drop"), var,
                                     phase = NULL, data, ...) {
      r <- orig(current, action = action, var = var, phase = phase,
                data = data, ...)
      if (identical(action, "add") && identical(var, "status")) {
        r$fit$objective <- current$fit$objective - 11
      }
      r
    },
    .env = env
  )
}

test_that("a declined AIC entry's reason names a SAS objective (#563)", {
  skip_on_cran()
  d <- sas_563_data()
  sas_563_mock_below()
  screen <- function(fit, scope) {
    sas_563_warnings(hzr_stepwise(
      fit, scope = scope, data = d, direction = "forward", criterion = "aic",
      trace = FALSE, control = list(n_starts = 1L)))$msgs
  }
  fs <- sas_563_fit(d, "sas")
  fl <- sas_563_fit(d, "likelihood")
  below <- "the candidate's refit ended with a SAS objective below the current model's"

  # Only candidate: the screen stops, and the reasons are tallied.
  stop_msg <- grep("stopped because no remaining candidate",
                   screen(fs, list(early = ~ status)), fixed = TRUE,
                   value = TRUE)
  expect_length(stop_msg, 1L)
  expect_match(stop_msg, paste0("Causes: 1 x ", below), fixed = TRUE)
  expect_false(grepl("log-likelihood", stop_msg, fixed = TRUE))

  # With a second candidate scored, the screen completes and says it declined.
  declined <- grep("declined 1 candidate entry without testing",
                   screen(fs, list(early = ~ status, constant = ~ age)),
                   fixed = TRUE, value = TRUE)
  expect_length(declined, 1L)
  expect_match(declined, below, fixed = TRUE)
  expect_false(grepl("log-likelihood", declined, fixed = TRUE))

  # Known positive.
  stop_l <- grep("stopped because no remaining candidate",
                 screen(fl, list(early = ~ status)), fixed = TRUE,
                 value = TRUE)
  expect_match(stop_l, "ended with a log-likelihood below", fixed = TRUE)
})

test_that("a declined AIC entry on different rows names a SAS objective (#563)", {
  skip_on_cran()
  d <- sas_563_data()
  # A missing covariate on rows the base fitted: a multiphase refit drops
  # them, so the candidate sums fewer rows than its base (#488).
  d$age[which(d$st == 0)[1:5]] <- NA
  fs <- sas_563_fit(d, "sas")
  expect_true(.hzr_objective_not_loglik(fs))
  msgs <- sas_563_warnings(hzr_stepwise(
    fs, scope = list(early = ~ age + status), data = d, direction = "forward",
    criterion = "aic", trace = FALSE, max_steps = 1L,
    control = list(n_starts = 1L)))$msgs
  rows <- grep("summed fewer rows", msgs, fixed = TRUE, value = TRUE)
  expect_length(rows, 1L)
  expect_match(rows, "the candidate's SAS objective summed fewer rows",
               fixed = TRUE)
})

test_that("hzr_bootstrap() names a SAS objective a forward step lowered (#563)", {
  skip_on_cran()
  d <- sas_563_data()
  sas_563_mock_fell(100)
  boot <- function(fit) {
    sas_563_warnings(hzr_bootstrap(
      fit, n_boot = 2L, seed = 1L, scope = list(early = ~ status),
      direction = "forward", criterion = "wald", slentry = 0.5,
      max_steps = 1L))
  }
  out <- boot(sas_563_fit(d, "sas"))
  b <- out$value
  # The premise: both replicates succeeded and both stepped down.
  expect_identical(b$n_success, 2L)
  expect_identical(b$n_nonmonotone_replicates, 2L)
  expect_identical(b$objective_name, "SAS objective")
  lower <- grep("had a forward step LOWER", out$msgs, fixed = TRUE,
                value = TRUE)
  expect_length(lower, 1L)
  expect_match(lower, "LOWER the SAS objective. Entered", fixed = TRUE)
  printed_b <- utils::capture.output(print(b))
  expect_true(any(printed_b == "  2: a forward step lowered the SAS objective"))
  expect_false(any(grepl("log-likelihood", printed_b, fixed = TRUE)))

  # Known positive.
  out_l <- boot(sas_563_fit(d, "likelihood"))
  expect_identical(out_l$value$objective_name, "log-likelihood")
  expect_match(grep("had a forward step LOWER", out_l$msgs, fixed = TRUE,
                    value = TRUE),
               "LOWER the log-likelihood. Entered", fixed = TRUE)
  expect_true(any(utils::capture.output(print(out_l$value)) ==
                    "  2: a forward step lowered the log-likelihood"))
})

test_that("hzr_bootstrap()'s untested-candidate reasons name a SAS objective (#563)", {
  skip_on_cran()
  d <- sas_563_data()
  sas_563_mock_below()
  msgs <- sas_563_warnings(hzr_bootstrap(
    sas_563_fit(d, "sas"), n_boot = 2L, seed = 1L,
    scope = list(early = ~ status), direction = "forward",
    criterion = "aic"))$msgs
  causes <- grep("Causes:", msgs, fixed = TRUE, value = TRUE)
  expect_gt(length(causes), 0L)
  expect_true(all(grepl("ended with a SAS objective below", causes,
                        fixed = TRUE)))
  expect_false(any(grepl("ended with a log-likelihood", msgs, fixed = TRUE)))
})

test_that("a message comparing two fits names a SAS objective if either is one (#563)", {
  skip_on_cran()
  # hzr_stepwise() names its reason texts from the base fit and the final
  # model: a run whose final model reads no interval row still declined
  # candidates against SAS-objective models earlier on.
  d <- sas_563_data()
  fs <- sas_563_fit(d, "sas", fit = FALSE)
  fl <- sas_563_fit(d, "likelihood", fit = FALSE)
  expect_identical(.hzr_objective_name(fs, fl), "SAS objective")
  expect_identical(.hzr_objective_name(fl, fs), "SAS objective")
  expect_identical(.hzr_objective_name(fl, fl), "log-likelihood")
  expect_identical(.hzr_objective_name(fs), "SAS objective")
})
