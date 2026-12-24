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

# sas_label_fit() without suppressWarnings(), for a test that reads them.
sas_label_fit_raw <- function(d, objective) {
  hazard(
    time = d$tt, status = d$st, time_lower = d$lo, time_upper = d$tt,
    dist = "multiphase", objective = objective, fit = TRUE, data = d,
    phases = list(early = hzr_phase("cdf", t_half = 0.8, nu = 0.4, m = -0.6),
                  constant = hzr_phase("constant")),
    control = list(n_starts = 1))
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
  # #735: the limit layer examines this fixture. The first search stops at
  # -99.0 with nu at 0, and the layer restarts it at -84.8 on a flat
  # direction. That the fit left -99 is what is pinned.
  expect_limit(fs, c("restarted", "kept"), c("weak_na", "weak", "span"))
  expect_limit(fl, c("restarted", "kept"), c("weak_na", "weak", "span"))
  expect_gt(fl$fit$objective, -86)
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
  # The #778 flags and the #779 ridge check were added after them, last
  # again.
  expect_identical(names(s)[seq(n - 4L, n)],
                   c("objective", "objective_value", "conserve_constrained",
                     "conserve_constrained_left", "limit_ridge"))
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
  declined <- grep("declined 1 candidate entry, counted once at each step, without testing",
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

# The optimizer's post-fit checks run before a `hazard` object exists, so
# they name the objective from the rows (#563): a span of interval rows read
# under objective = "sas" makes it the SAS objective.
sas_detail_data <- function() {
  withr::local_seed(21)
  n <- 300
  x1 <- stats::rnorm(n)
  early <- stats::runif(n) < 0.15
  tt <- ifelse(early, stats::rexp(n, 8), stats::rexp(n, 0.2 * exp(2.5 * x1)))
  cens <- stats::runif(n, 2, 15)
  tt <- pmin(tt, cens) + 0.001
  st <- as.numeric(tt <= cens)
  iv <- which(st == 1)[1:20]
  st[iv] <- 2
  lo <- tt
  up <- tt
  lo[iv] <- tt[iv] * 0.8
  up[iv] <- tt[iv] * 1.2
  data.frame(up = up, st = st, lo = lo)
}

sas_detail_fit <- function(d, objective, phases, control = list()) {
  w <- character()
  fit <- withCallingHandlers(
    hazard(time = d$up, status = d$st, time_lower = d$lo, time_upper = d$up,
           dist = "multiphase", objective = objective, phases = phases,
           fit = TRUE, control = control),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
  list(fit = fit, warnings = w)
}

test_that("a phase collapsed to a step names a SAS objective (#563)", {
  skip_on_cran()
  d <- sas_detail_data()
  ut <- sort(unique(c(d$up, d$lo)))
  # A step held fixed between two observed times: the limit layer leaves a
  # fixed shape alone, so the record reaches $boundary and the warning.
  phases <- list(early = hzr_phase("cdf", t_half = (ut[150] + ut[151]) / 2,
                                   nu = 1e-16, m = 1,
                                   fixed = c("t_half", "nu", "m")),
                 const = hzr_phase("constant"))
  detail <- function(objective) {
    r <- sas_detail_fit(d, objective, phases)
    rec <- Filter(function(b) identical(b$mechanism, "phase_discontinuity"),
                  r$fit$fit$boundary)
    expect_length(rec, 1L)
    expect_length(grep(rec[[1L]]$detail, r$warnings, fixed = TRUE), 1L)
    rec[[1L]]$detail
  }
  sas <- detail("sas")
  expect_match(sas, "so the SAS objective is discontinuous", fixed = TRUE)
  expect_false(grepl("log-likelihood", sas, fixed = TRUE))
  expect_match(detail("likelihood"), "so the log-likelihood is discontinuous",
               fixed = TRUE)
})

test_that("a span move that gains names a SAS objective (#563)", {
  skip_on_cran()
  d <- sas_detail_data()
  r <- sas_detail_fit(
    d, "sas",
    list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
         const = hzr_phase("constant")),
    control = list(limit_restart = FALSE))
  expect_identical(.hzr_objective_name(r$fit), "SAS objective")
  # As the #734 test of the likelihood wording: t_half moved past the data
  # and a move planted to gain, so the record is the gain one.
  far <- r$fit
  far$fit$theta[["early.log_t_half"]] <- log(max(d$up)) + 1
  local_mocked_bindings(
    .hzr_limit_span_move = function(th, pk, type, to, free, ut, ll) ll(th) + 5)
  gained <- .hzr_limit_span(far)
  expect_length(gained, 1L)
  expect_match(.hzr_limit_describe(gained),
               "early.t_half: a span move that raises the SAS objective",
               fixed = TRUE)
  expect_false(grepl("log-likelihood", gained[[1L]]$limit, fixed = TRUE))
})

test_that("an unevaluable conserved point names a SAS objective (#563)", {
  skip_on_cran()
  d <- sas_detail_data()
  phases <- list(early = hzr_phase("cdf", t_half = 0.2, nu = 1, m = 1),
                 const = hzr_phase("constant"))
  real_conserve <- .hzr_conserve_events
  real_logl <- .hzr_logl_multiphase
  top <- .hzr_optim_multiphase
  # After the final conservation step the very next likelihood evaluation is
  # the recompute at the conserved estimates, and it is made to fail once.
  # .hzr_optim_multiphase() calls it itself twice: at the start values,
  # then at the optimum. Only the second arms.
  armed <- FALSE
  top_calls <- 0L
  local_mocked_bindings(
    .hzr_conserve_events = function(...) {
      if (identical(sys.function(-1), top)) {
        top_calls <<- top_calls + 1L
        if (top_calls == 2L) armed <<- TRUE
      }
      real_conserve(...)
    },
    .hzr_logl_multiphase = function(...) {
      if (armed) {
        armed <<- FALSE
        return(NA_real_)
      }
      real_logl(...)
    })
  said <- function(objective) {
    top_calls <<- 0L
    # conserve = TRUE: since #778 the "likelihood" fit of these interval rows
    # does not conserve by default, and this is about a conserved point.
    r <- sas_detail_fit(d, objective, phases,
                        control = list(limit_restart = FALSE,
                                       conserve = TRUE))
    hit <- grep("could not be evaluated at the conserved", r$warnings,
                fixed = TRUE, value = TRUE)
    expect_length(hit, 1L)
    expect_identical(top_calls, 2L)
    hit
  }
  sas <- said("sas")
  expect_match(sas, "^The SAS objective could not be evaluated")
  expect_match(said("likelihood"), "^The log-likelihood could not be evaluated")
})

test_that("a CoE fit short of its boundary names a SAS objective (#563)", {
  skip_on_cran()
  data(avc, package = "TemporalHazard", envir = environment())
  avc <- avc[!is.na(avc$int_dead), ]
  st <- avc$dead
  iv <- which(st == 1)[seq(1, 60, by = 3)]
  st[iv] <- 2
  d <- data.frame(up = avc$int_dead, st = st, lo = avc$int_dead)
  d$lo[iv] <- d$up[iv] * 0.9
  d$up[iv] <- d$up[iv] * 1.1
  # #261's stall point, as test-coe-no-events-left.R pins it: the optimizer
  # runs, then its estimates are replaced, and everything after it is real.
  stall <- c(-1.38267369320279, -1.63637720507834, 1.82219933970156,
             0.631796526964141, -10.6990572711889, -14.7979393759282,
             1.16243431065041, 1.84633913620587, 0.0639971149827021,
             0.117921229256013)
  orig <- .hzr_optim_generic
  local_mocked_bindings(.hzr_optim_generic = function(...) {
    a <- list(...)
    r <- orig(...)
    r$par[] <- stall[-5L]
    r$value <- -a$logl_fn(r$par, a$time, a$status, a$time_lower,
                          a$time_upper, a$x, weights = a$weights)
    r$convergence <- 0L
    r
  })
  phases <- list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1),
                 constant = hzr_phase("constant"),
                 late = hzr_phase("g3", tau = 1, gamma = 3, alpha = 1,
                                  eta = 1))
  # No limit restart: the record is made before that layer runs, and the
  # restart's grid costs about a minute here.
  r <- sas_detail_fit(d, "sas", phases,
                      control = list(n_starts = 1, limit_restart = FALSE))
  rec <- Filter(function(b) identical(b$mechanism, "coe_no_events_left"),
                r$fit$fit$boundary)
  expect_length(rec, 1L)
  expect_match(rec[[1L]]$detail,
               "leave, but the SAS objective is", fixed = TRUE)
  expect_false(grepl("log-likelihood", rec[[1L]]$detail, fixed = TRUE))
  expect_length(grep(rec[[1L]]$detail, r$warnings, fixed = TRUE), 1L)
})

test_that("the g3 corner check never reads an interval row, so names no SAS objective (#563)", {
  skip_on_cran()
  # Its detail says log-likelihood unconditionally. That is right only
  # because the check scores nothing when a row is not right-censored or an
  # event; this pins that guard against a known positive on the same fit.
  withr::local_seed(16)
  e <- stats::rexp(300)
  t <- ifelse(e <= 0.7, sqrt(e / 0.7), (e / 0.7)^0.25)
  d <- list(time = pmin(t, 20), status = as.numeric(t <= 20))
  fit <- suppressWarnings(hazard(
    time = d$time, status = d$status, dist = "multiphase", fit = TRUE,
    phases = list(late = hzr_phase("g3", tau = 1.5, gamma = 4, alpha = 0.5,
                                   fixed = "alpha", constraint = "eta_gamma")),
    control = list(n_starts = 1L)))
  value <- fit$fit$objective
  scored <- 0L
  sweep <- function(status) {
    scored <<- 0L
    .hzr_g3_corner_supremum(
      coef(fit), value, TRUE, function(p) {
        scored <<- scored + 1L
        value + 1
      },
      .hzr_validate_phases(fit$spec$phases), c(late = 0L), list(late = NULL),
      d$time, status, NULL, rep(1, length(d$time)))
  }
  # Known positive: right-censored and event rows only, so it scores.
  expect_length(sweep(d$status), 1L)
  expect_gt(scored, 0L)
  # One interval row and it scores nothing.
  st <- d$status
  st[[which(st == 1)[[1L]]]] <- 2
  expect_length(sweep(st), 0L)
  expect_identical(scored, 0L)
})

test_that("an objective past the optimizer's penalty is named in print() and summary() (#563)", {
  skip_on_cran()
  d <- sas_detail_data()
  # A constant phase has no infeasible region, so a heavily weighted fit
  # converges at a genuine objective below -1e10 instead of running onto
  # the penalty; the gradient test then declines, and says why.
  phases <- list(const = hzr_phase("constant"))
  said <- function(objective) {
    f0 <- suppressWarnings(hazard(
      time = d$up, status = d$st, time_lower = d$lo, time_upper = d$up,
      dist = "multiphase", objective = objective, phases = phases, fit = TRUE,
      control = list(limit_restart = FALSE)))
    fit <- suppressWarnings(hazard(
      theta = coef(f0), time = d$up, status = d$st, time_lower = d$lo,
      time_upper = d$up, weights = rep(3e7, nrow(d)), dist = "multiphase",
      objective = objective, phases = phases, fit = TRUE,
      control = list(limit_restart = FALSE, n_starts = 1)))
    # The premise: a converged fit whose objective is past the penalty.
    expect_true(isTRUE(fit$fit$converged))
    expect_lt(fit$fit$objective, -1e10)
    out <- strsplit(c(printed(fit), printed(summary(fit))), "\n")
    hit <- grep("past the optimizer's penalty", unlist(out), fixed = TRUE,
                value = TRUE)
    expect_length(hit, 2L)
    hit
  }
  sas <- said("sas")
  expect_match(sas, "evaluated at the estimates: the SAS objective at the",
               fixed = TRUE)
  expect_false(any(grepl("log-likelihood", sas, fixed = TRUE)))
  expect_match(said("likelihood"),
               "evaluated at the estimates: the log-likelihood at the",
               fixed = TRUE)
})

test_that("the multiphase path never reaches the optimizer's other likelihood messages (#563)", {
  skip_on_cran()
  # .hzr_optim_generic()'s infeasible-start warnings (mark_infeasible) and
  # its finite-difference score reason (gradient_exact = FALSE) still say
  # log-likelihood. Only a multiphase fit takes objective = "sas", and it
  # turns both branches off; this pins that.
  seen <- list()
  real <- .hzr_optim_generic
  local_mocked_bindings(.hzr_optim_generic = function(...) {
    a <- list(...)
    seen[[length(seen) + 1L]] <<- a[c("mark_infeasible", "gradient_exact",
                                      "objective_name")]
    real(...)
  })
  d <- sas_label_data()
  sas_label_fit(d, "sas")
  expect_gt(length(seen), 0L)
  for (s in seen) {
    expect_identical(s$mark_infeasible, FALSE)
    expect_identical(s$gradient_exact, TRUE)
    expect_identical(s$objective_name, "SAS objective")
  }
})

test_that("a polish that found no maximum names a SAS objective (#563)", {
  skip_on_cran()
  # The optimizer's return is the real one with the polish's result
  # overridden, as in test-sas-gradient-check.R, so everything else hazard()
  # reads from it is genuine.
  d <- sas_label_data()
  real <- .hzr_optim_multiphase
  local_mocked_bindings(.hzr_optim_multiphase = function(...) {
    r <- real(...)
    r$polish_code <- 5L
    r$rel_gradient <- 1e-2
    r$unit_gradient <- 1e-2
    r$convergence <- 0L
    r
  })
  said <- function(objective) {
    msgs <- character(0)
    withCallingHandlers(
      sas_label_fit_raw(d, objective),
      warning = function(w) {
        msgs <<- c(msgs, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    grep("kept rising", msgs, fixed = TRUE, value = TRUE)
  }
  sas <- said("sas")
  expect_length(sas, 1L)
  expect_match(sas, "The SAS objective kept rising", fixed = TRUE)
  expect_false(grepl("likelihood", sas, fixed = TRUE))
  lik <- said("likelihood")
  expect_length(lik, 1L)
  expect_match(lik, "The log-likelihood kept rising", fixed = TRUE)
})

test_that("a SAS polish with every interval row at weight 0 says log-likelihood (#563)", {
  skip_on_cran()
  # Weight-0 rows do not enter the fit, so with no positive-weight interval
  # row the SAS objective is the log-likelihood, and the code-5 warning must
  # say so. Pins the row filtering at that call site (#781 follow-up).
  d <- sas_label_data()
  w <- ifelse(d$st == 2, 0, 1)
  expect_gt(sum(d$st == 2 & w == 0), 0L)
  expect_identical(sum(d$st == 2 & w > 0), 0L)
  real <- .hzr_optim_multiphase
  local_mocked_bindings(.hzr_optim_multiphase = function(...) {
    r <- real(...)
    r$polish_code <- 5L
    r$rel_gradient <- 1e-2
    r$unit_gradient <- 1e-2
    r$convergence <- 0L
    r
  })
  said <- function(weights) {
    msgs <- character(0)
    withCallingHandlers(
      hazard(
        time = d$tt, status = d$st, time_lower = d$lo, time_upper = d$tt,
        weights = weights, dist = "multiphase", objective = "sas",
        fit = TRUE, data = d,
        phases = list(early = hzr_phase("cdf", t_half = 0.8, nu = 0.4,
                                        m = -0.6),
                      constant = hzr_phase("constant")),
        control = list(n_starts = 1)),
      warning = function(w) {
        msgs <<- c(msgs, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    grep("kept rising", msgs, fixed = TRUE, value = TRUE)
  }
  zw <- said(w)
  expect_length(zw, 1L)
  expect_match(zw, "The log-likelihood kept rising", fixed = TRUE)
  expect_false(grepl("SAS objective", zw, fixed = TRUE))
  # One interval row back at weight 1 makes it a SAS objective again.
  w1 <- w
  w1[which(d$st == 2)[1L]] <- 1
  one <- said(w1)
  expect_length(one, 1L)
  expect_match(one, "The SAS objective kept rising", fixed = TRUE)
})

test_that("predicting from a fit stuck off its objective names a SAS objective (#563)", {
  skip_on_cran()
  # A fit that ended where its objective is undefined: converged FALSE, no
  # objective. Set on a real fit so the rows the label reads are genuine.
  stuck <- function(objective) {
    fit <- sas_label_fit(sas_label_data(), objective)
    fit$fit$converged <- FALSE
    fit$fit$objective <- NA_real_
    fit
  }
  msg <- function(fit) {
    w <- expect_warning(predict(fit, type = "survival"),
                        class = "hzr_infeasible_prediction")
    conditionMessage(w)
  }
  sas_fit <- stuck("sas")
  sas <- msg(sas_fit)
  expect_match(sas, "where the SAS objective is not defined", fixed = TRUE)
  expect_match(sas, "at which the SAS objective is finite", fixed = TRUE)
  expect_false(grepl("likelihood", sas, fixed = TRUE))
  lik_fit <- stuck("likelihood")
  lik <- msg(lik_fit)
  expect_match(lik, "where the likelihood is not defined", fixed = TRUE)
  expect_match(lik, "at which the log-likelihood is finite", fixed = TRUE)
  # print() gives the same reason on its converged line.
  conv_line <- function(fit) {
    grep("converged:", strsplit(printed(fit), "\n")[[1]], value = TRUE)
  }
  expect_match(conv_line(sas_fit), "where the SAS objective is not defined",
               fixed = TRUE)
  expect_match(conv_line(lik_fit), "where the likelihood is not defined",
               fixed = TRUE)
})

test_that("a multiphase fit with no usable start names a SAS objective (#563)", {
  skip_on_cran()
  # Every start returns parameters where the objective cannot be evaluated,
  # so each is classed infeasible and the fit stops, counting them.
  real <- .hzr_optim_generic
  local_mocked_bindings(.hzr_optim_generic = function(...) {
    r <- real(...)
    r$par[] <- NaN
    r
  })
  d <- sas_label_data()
  # The real optimizer warns about the Hessian at its own optimum before the
  # mock discards it; those warnings are not what this test reads.
  err <- function(objective) {
    e <- expect_error(suppressWarnings(sas_label_fit_raw(d, objective)),
                      "produced no usable fit")
    conditionMessage(e)
  }
  sas <- err("sas")
  # The premise: the starts were classed infeasible, not errored.
  expect_match(sas, "0 errored, 1 ended where", fixed = TRUE)
  expect_match(sas, "ended where the SAS objective is not defined",
               fixed = TRUE)
  expect_false(grepl("likelihood", sas, fixed = TRUE))
  expect_match(err("likelihood"),
               "ended where the likelihood is not defined", fixed = TRUE)
})
