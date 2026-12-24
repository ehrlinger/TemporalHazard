# tests/testthat/test-event-weights.R
# `event_weights` (#840): PROC HAZARD's WEIGHT. They multiply an event's log
# hazard, and the interval density under objective = "sas"; the exposure
# (cumulative hazard) keeps `weights`. Production HAZARD 4.3.0 fits this, and
# the C source does since ehrlinger/hazard#57.
#
# Every path test below uses event weights that vary by row, so a path that
# dropped the argument (and fitted with unit event weights) gives a different
# answer, and the test fails.

skip_on_cran()  # about 5 s in CRAN mode; AGENTS.md's limit is 1 s

ew_phases <- function() {
  list(
    early = hzr_phase("cdf", t_half = 0.4, nu = 1, m = 0,
                      fixed = c("nu", "m")),
    const = hzr_phase("constant")
  )
}

ew_data <- function(seed = 840, n = 150) {
  set.seed(seed)
  x <- rnorm(n)
  t <- rexp(n, 0.3 * exp(0.4 * x)) + 0.01
  status <- ifelse(t < 3, 1, 0)
  t <- pmin(t, 3 + runif(n))
  data.frame(time = t, status = status, x = x,
             w = round(runif(n, 0.5, 2), 2),
             ew = round(runif(n, 0.2, 4), 2))
}

ew_fit <- function(d, ..., control = list(n_starts = 1L)) {
  suppressWarnings(hazard(
    survival::Surv(time, status) ~ x, data = d, dist = "multiphase",
    phases = ew_phases(), fit = TRUE, control = control, ...
  ))
}

# ---------------------------------------------------------------------------
# The two production probes (constant hazard, closed form)
# ---------------------------------------------------------------------------

const_fit <- function(time, status, event_weights, weights = NULL,
                      lower = NULL, objective = "likelihood") {
  hazard(time = time, status = status, time_lower = lower,
         time_upper = if (!is.null(lower)) time,
         weights = weights, event_weights = event_weights,
         dist = "multiphase", phases = list(c = hzr_phase("constant")),
         fit = TRUE, objective = objective,
         control = list(conserve = FALSE))
}

test_that("an exact-event probe matches production HAZARD 4.3.0", {
  # J56 X1, run on HAZARD 4.3.0 on 2026-12-20: ln(muC) -0.693147,
  # SE 0.4472136, LL -8.46574. Closed form: mu = sum(ew * d) / sum(t).
  f <- const_fit(c(1, 2, 3, 4), c(1, 1, 0, 0), c(2, 3, 0.5, 0.5))
  expect_equal(unname(f$fit$theta[1]), log(5 / 10), tolerance = 1e-6)
  expect_equal(f$fit$objective, -8.46574, tolerance = 1e-6)
  expect_equal(sqrt(f$fit$vcov[1, 1]), 0.4472136, tolerance = 1e-6)
})

test_that("an interval probe under objective = 'sas' matches production", {
  # J56 X3: ln(muC) -1.02962, SE 0.4472136, LL -10.1481.
  f <- const_fit(c(2, 4, 3, 5), c(2, 2, 0, 0), c(2, 3, 0.5, 0.5),
                 lower = c(1, 3, 0, 0), objective = "sas")
  expect_equal(unname(f$fit$theta[1]), log(5 / 14), tolerance = 1e-6)
  expect_equal(f$fit$objective, -10.1481, tolerance = 1e-5)
  expect_equal(sqrt(f$fit$vcov[1, 1]), 0.4472136, tolerance = 1e-6)
})

test_that("event weights and case weights are different estimands", {
  # Same rows as the exact probe. Case weights give sum(w d) / sum(w t).
  t <- c(1, 2, 3, 4)
  s <- c(1, 1, 0, 0)
  w <- c(2, 3, 0.5, 0.5)
  ev <- const_fit(t, s, event_weights = w)
  cw <- const_fit(t, s, event_weights = NULL, weights = w)
  expect_equal(unname(cw$fit$theta[1]), log(5 / 11.5), tolerance = 1e-6)
  expect_gt(abs(ev$fit$theta[1] - cw$fit$theta[1]), 0.1)
  # And the two compose: weights scale both terms, event_weights the event.
  both <- const_fit(t, s, event_weights = w, weights = c(1, 2, 1, 2))
  expect_equal(unname(both$fit$theta[1]),
               log((1 * 2 + 2 * 3) / (1 + 4 + 3 + 8)), tolerance = 1e-6)
})

# ---------------------------------------------------------------------------
# Refusals
# ---------------------------------------------------------------------------

test_that("event_weights are refused where there is no event term", {
  t <- c(1, 2, 3, 4)
  expect_error(
    hazard(time = t, status = c(1, 1, 0, 0), event_weights = c(1, 2, 1, 1),
           dist = "weibull", theta = c(0.3, 1), fit = TRUE),
    "only for dist = \"multiphase\""
  )
  expect_error(
    hazard(time = t, status = c(1, -1, 0, 0), time_upper = t,
           event_weights = c(1, 2, 1, 1), dist = "multiphase",
           phases = list(c = hzr_phase("constant")), fit = TRUE),
    "left-censored"
  )
  expect_error(
    const_fit(c(2, 4, 3, 5), c(2, 2, 0, 0), c(2, 3, 1, 1),
              lower = c(1, 3, 0, 0), objective = "likelihood"),
    "need objective = \"sas\""
  )
  expect_error(const_fit(t, c(1, 1, 0, 0), c(1, -1, 1, 1)), "non-negative")
  expect_error(const_fit(t, c(1, 1, 0, 0), c(1, NA, 1, 1)), "non-negative")
  expect_error(const_fit(t, c(1, 1, 0, 0), c(1, 1, 1)), "length 4")
})

test_that("the internal likelihood refuses rather than ignores them", {
  # A caller that bypasses hazard()'s check must not get case weights back.
  expect_error(
    .hzr_logl_interval(1, 2, 1, 2, weights = 1, objective = "likelihood",
                       event_weights = 2),
    "need objective = \"sas\""
  )
})

# ---------------------------------------------------------------------------
# Derivatives
# ---------------------------------------------------------------------------

test_that("the analytic gradient and Hessian match numerical derivatives", {
  skip_if_not_installed("numDeriv")
  d <- ew_data(n = 80)
  # Entry times on some rows, so the start-time terms are exercised too.
  d$entry <- ifelse(seq_len(nrow(d)) %% 4 == 0, d$time * 0.3, 0)
  f <- hazard(survival::Surv(entry, time, status) ~ x, data = d,
              dist = "multiphase", phases = ew_phases(), fit = FALSE,
              weights = w, event_weights = ew)
  p <- .hzr_evaluate_prepare(f)
  th <- c(log(0.4), log(0.5), 1, 0, 0.2, log(0.2), -0.3)
  ll <- function(theta) {
    .hzr_logl_multiphase(theta, p$time, p$status, time_lower = p$time_lower,
                         time_upper = p$time_upper, x = p$x,
                         weights = p$weights, event_weights = p$event_weights,
                         phases = p$phases,
                         covariate_counts = p$covariate_counts,
                         x_list = p$x_list)
  }
  g <- .hzr_gradient_multiphase(th, p$time, p$status,
                                time_lower = p$time_lower,
                                time_upper = p$time_upper, x = p$x,
                                weights = p$weights,
                                event_weights = p$event_weights,
                                phases = p$phases,
                                covariate_counts = p$covariate_counts,
                                x_list = p$x_list)
  free <- c(1, 2, 5, 6, 7)
  g_num <- numDeriv::grad(ll, th)
  expect_equal(g[free], g_num[free], tolerance = 1e-5)
  h <- .hzr_hessian_multiphase(th, p$time, p$status,
                               time_lower = p$time_lower,
                               time_upper = p$time_upper, x = p$x,
                               weights = p$weights,
                               event_weights = p$event_weights,
                               phases = p$phases,
                               covariate_counts = p$covariate_counts,
                               x_list = p$x_list)
  h_num <- numDeriv::hessian(function(t) -ll(t), th)
  expect_equal(unname(h[free, free]), h_num[free, free], tolerance = 1e-4)
  # The derivative check can fail: the same gradient without the event
  # weights is a different vector.
  g_case <- .hzr_gradient_multiphase(th, p$time, p$status,
                                     time_lower = p$time_lower,
                                     time_upper = p$time_upper, x = p$x,
                                     weights = p$weights, phases = p$phases,
                                     covariate_counts = p$covariate_counts,
                                     x_list = p$x_list)
  expect_gt(max(abs(g_case[free] - g_num[free])), 1)
})

test_that("the interval gradient under 'sas' matches a numerical one", {
  skip_if_not_installed("numDeriv")
  d <- ew_data(n = 80)
  st <- d$status
  st[1:20] <- ifelse(st[1:20] == 1, 2, st[1:20])
  lo <- ifelse(st == 2, d$time * 0.5, 0)
  f <- hazard(time = d$time, status = st, time_lower = lo,
              time_upper = d$time, x = cbind(x = d$x), weights = d$w,
              event_weights = d$ew, dist = "multiphase",
              phases = ew_phases(), objective = "sas", fit = FALSE)
  p <- .hzr_evaluate_prepare(f)
  th <- c(log(0.4), log(0.5), 1, 0, 0.2, log(0.2), -0.3)
  args <- list(time = p$time, status = p$status, time_lower = p$time_lower,
               time_upper = p$time_upper, x = p$x, weights = p$weights,
               event_weights = p$event_weights, phases = p$phases,
               covariate_counts = p$covariate_counts, x_list = p$x_list,
               objective = "sas")
  ll <- function(theta) do.call(.hzr_logl_multiphase, c(list(theta), args))
  g <- do.call(.hzr_gradient_multiphase, c(list(th), args))
  free <- c(1, 2, 5, 6, 7)
  expect_equal(g[free], numDeriv::grad(ll, th)[free], tolerance = 1e-4)
})

# ---------------------------------------------------------------------------
# Conservation of Events
# ---------------------------------------------------------------------------

test_that("CoE conserves event-weighted events and reaches the same optimum", {
  d <- ew_data()
  coe <- ew_fit(d, weights = w, event_weights = ew,
                control = list(n_starts = 1L, conserve = TRUE))
  free <- ew_fit(d, weights = w, event_weights = ew,
                 control = list(n_starts = 1L, conserve = FALSE))
  expect_true(coe$spec$control$conserve_applied)
  expect_false(free$spec$control$conserve_applied)
  expect_equal(coe$fit$objective, free$fit$objective, tolerance = 1e-6)
  # At the optimum: sum(w * H) = sum(w * ew * d), the score equation of a
  # common log_mu shift.
  h <- predict(coe, type = "cumulative_hazard")
  expect_equal(sum(d$w * h), sum(d$w * d$ew * d$status), tolerance = 1e-6)
  # With unit event weights it would conserve a different count.
  expect_gt(abs(sum(d$w * d$status) - sum(d$w * d$ew * d$status)), 10)
})

# ---------------------------------------------------------------------------
# NULL leaves a fit unchanged; unit event weights are the case-weight fit
# ---------------------------------------------------------------------------

test_that("unit event weights give the same fit as none", {
  d <- ew_data()
  a <- ew_fit(d, weights = w)
  b <- ew_fit(d, weights = w, event_weights = rep(1, nrow(d)))
  expect_equal(b$fit$theta, a$fit$theta, tolerance = 1e-7)
  expect_equal(b$fit$objective, a$fit$objective, tolerance = 1e-9)
  expect_null(a$data$event_weights)
})

# ---------------------------------------------------------------------------
# Every path that rebuilds or resamples a fit carries them
# ---------------------------------------------------------------------------

test_that("the formula and vector interfaces fit the same model", {
  d <- ew_data()
  f <- ew_fit(d, weights = w, event_weights = ew)
  v <- suppressWarnings(hazard(
    time = d$time, status = d$status, x = cbind(x = d$x), weights = d$w,
    event_weights = d$ew, dist = "multiphase", phases = ew_phases(),
    fit = TRUE, control = list(n_starts = 1L)))
  expect_equal(unname(v$fit$theta), unname(f$fit$theta), tolerance = 1e-6)
  # A column name on the formula path is looked up in `data`.
  expect_equal(f$data$event_weights, d$ew)
})

test_that("rows dropped before the fit drop their event weights too", {
  d <- ew_data()
  d0 <- rbind(d[1, ], d)
  d0$time[1] <- 0
  d0$status[1] <- 0
  d0$ew[1] <- 1000
  dropped <- ew_fit(d0, weights = w, event_weights = ew)
  ref <- ew_fit(d, weights = w, event_weights = ew)
  expect_equal(dropped$fit$theta, ref$fit$theta, tolerance = 1e-7)
  expect_equal(dropped$data$event_weights, d$ew)
})

test_that("hzr_evaluate() scores with the event weights", {
  d <- ew_data()
  f <- ew_fit(d, weights = w, event_weights = ew)
  expect_equal(hzr_evaluate(f, theta = f$fit$theta)$logLik, f$fit$objective,
               tolerance = 1e-9)
})

test_that("hzr_bootstrap() resamples the event weights with the rows", {
  d <- ew_data()
  f <- ew_fit(d, weights = w, event_weights = ew,
              control = list(n_starts = 1L, conserve = FALSE))
  b <- suppressWarnings(hzr_bootstrap(f, n_boot = 1L, seed = 11))
  set.seed(11)
  idx <- .hzr_bootstrap_index(nrow(d), 1, NULL)
  ref <- ew_fit(d[idx, ], weights = w, event_weights = ew,
                control = list(n_starts = 1L, conserve = FALSE))
  rep1 <- b$replicates[b$replicates$replicate == 1L, ]
  expect_equal(rep1$estimate[match(c("early.log_mu", "const.log_mu"),
                                   rep1$parameter)],
               unname(ref$fit$theta[c("early.log_mu", "const.log_mu")]),
               tolerance = 1e-6)
})

test_that("hzr_stepwise() refits candidates with the event weights", {
  d <- ew_data()
  base <- suppressWarnings(hazard(
    survival::Surv(time, status) ~ 1, data = d, dist = "multiphase",
    phases = ew_phases(), fit = TRUE, weights = w, event_weights = ew,
    control = list(n_starts = 1L)))
  sw <- suppressWarnings(hzr_stepwise(
    base, scope = list(early = ~ x, const = ~ x), data = d,
    criterion = "aic", max_steps = 1L, trace = FALSE))
  # The stepwise result is the final fit itself.
  final <- sw
  expect_false(is.null(final$fit$theta))
  # A step was taken, or the refit was never exercised.
  expect_false(identical(final$spec$phases, base$spec$phases))
  expect_equal(final$data$event_weights, d$ew)
  # The selected model, fitted directly with the event weights.
  direct <- suppressWarnings(hazard(
    survival::Surv(time, status) ~ 1, data = d, dist = "multiphase",
    phases = final$spec$phases, fit = TRUE, weights = w, event_weights = ew,
    control = list(n_starts = 1L)))
  expect_equal(final$fit$objective, direct$fit$objective, tolerance = 1e-6)
})

test_that("hzr_deciles() and hzr_gof() count event-weighted events", {
  d <- ew_data()
  f <- ew_fit(d, weights = w, event_weights = ew)
  dec <- hzr_deciles(f, time = 2)
  observed <- sum(d$w * d$ew * d$status)
  expect_equal(sum(dec$events), observed, tolerance = 1e-8)
  # The chi-square does not depend on the units of the event weights.
  d10 <- transform(d, ew = 10 * ew)
  dec10 <- hzr_deciles(ew_fit(d10, weights = w, event_weights = ew), time = 2)
  expect_equal(dec10$chi_sq, dec$chi_sq, tolerance = 1e-4)
  # Without the event weights the count would be far off.
  expect_gt(abs(sum(d$w * d$status) - observed), 10)
  gof <- hzr_gof(f)
  expect_equal(max(gof$cum_observed), observed, tolerance = 1e-8)
})

test_that("the deciles chi-square ignores the units of a translated WEIGHT", {
  # The translator's form: WEIGHT on event rows, a placeholder 1 elsewhere.
  # Rescaling WEIGHT must not move the p-values (#840 review).
  d <- ew_data()
  tr <- function(k) {
    f <- ew_fit(transform(d, ev = ifelse(status == 1, k * ew, 1)),
                weights = w, event_weights = ev)
    hzr_deciles(f, time = 2)$chi_sq
  }
  expect_equal(tr(10), tr(1), tolerance = 1e-4)
  # A constant event weight gives the unweighted chi-square.
  c3 <- hzr_deciles(ew_fit(transform(d, ev = 3), weights = w,
                           event_weights = ev), time = 2)$chi_sq
  c0 <- hzr_deciles(ew_fit(d, weights = w), time = 2)$chi_sq
  expect_equal(c3, c0, tolerance = 1e-4)
})

test_that("hzr_deciles(status = ) cannot make an event of a censored row", {
  d <- ew_data()
  f <- ew_fit(d, weights = w, event_weights = ew)
  st <- d$status
  expect_silent(hzr_deciles(f, time = 2, status = st))
  st[which(st == 0)[1:3]] <- 1
  expect_error(hzr_deciles(f, time = 2, status = st),
               "makes an event of 3 row")
})

test_that("print.hzr_gof() reads E/O below one weighted event", {
  d <- ew_data()
  f <- ew_fit(transform(d, ev = ifelse(status == 1, ew / 1000, 1)),
              weights = w, event_weights = ev)
  g <- hzr_gof(f)
  s <- attr(g, "summary")
  expect_lt(s$total_observed, 1)
  out <- utils::capture.output(print(g))
  line <- grep("Conservation ratio", out, value = TRUE)
  ratio <- as.numeric(sub(".*: *", "", line))
  expect_equal(ratio, s$total_expected / s$total_observed, tolerance = 1e-3)
})

test_that("summary() says a fit has event weights", {
  d <- ew_data()
  out <- utils::capture.output(print(summary(
    ew_fit(d, weights = w, event_weights = ew))))
  expect_true(any(grepl("event weights: yes", out, fixed = TRUE)))
  out0 <- utils::capture.output(print(summary(ew_fit(d, weights = w))))
  expect_false(any(grepl("event weights", out0, fixed = TRUE)))
})

test_that("event weights that sum to 0 over the events are refused", {
  d <- ew_data()
  expect_error(ew_fit(transform(d, ev = ifelse(status == 1, 0, 2)),
                      event_weights = ev),
               "sum to 0 over the event")
})

test_that("the event-weight scale reads only rows with an event term", {
  st <- c(1, 0, 2, 0)
  expect_equal(.hzr_event_weight_scale(NULL, st), 1)
  expect_equal(.hzr_event_weight_scale(c(4, 100, 2, 100), st), 3)
  expect_equal(.hzr_event_weight_scale(c(4, 100, 2, 100), st,
                                       weights = c(3, 1, 1, 1)), 3.5)
})

# ---------------------------------------------------------------------------
# The translator: WEIGHT goes to event_weights
# ---------------------------------------------------------------------------

translate_text <- function(txt) {
  f <- tempfile(fileext = ".sas")
  writeLines(txt, f)
  suppressWarnings(hzr_translate_sas(f))
}

test_that("a WEIGHT job's emitted code fits the production probe", {
  job <- translate_text(paste(
    "%HAZARD(PROC HAZARD DATA=PROBE; TIME T; EVENT EV; WEIGHT W;",
    "PARMS MUC=0.3;);"))
  fit_call <- job$calls$fit[[3]]
  expect_identical(fit_call$weights, quote(ifelse(EV > 0, EV, 1)))
  expect_identical(fit_call$event_weights, quote(ifelse(EV > 0, W, 1)))
  probe <- data.frame(T = c(1, 2, 3, 4), EV = c(1, 1, 0, 0),
                      W = c(2, 3, 0.5, 0.5))
  r <- render_sim(job, list(PROBE = probe))
  expect_true(r$ok, info = paste(r$results, collapse = "\n"))
  expect_equal(unname(r$env$fit$fit$theta[1]), -0.693147, tolerance = 1e-6)
  expect_equal(r$env$fit$fit$objective, -8.46574, tolerance = 1e-6)
})

test_that("a missing or negative WEIGHT stops the job, censored rows too", {
  # readwt.c deletes such a row whatever its status; event_weights never
  # reads WEIGHT on a right-censored row, so only the guard can see it.
  got <- .hzr_censor_spec(list(EVENT = "EV", TIME = "T", WEIGHT = "W"))
  ok <- list(EV = c(1, 0), T = c(1, 2), W = c(2, 0))
  expect_equal(eval(got$status_expr, ok), c(1, 0))
  expect_error(eval(got$status_expr, list(EV = c(1, 0), T = c(1, 2),
                                          W = c(2, NA))),
               "WEIGHT variable \\(W\\) is missing or negative")
  expect_error(eval(got$status_expr, list(EV = c(1, 0), T = c(1, 2),
                                          W = c(2, -1))),
               "readwt.c")
  # The chunk checks that the installed hazard() takes event_weights.
  expect_match(paste(deparse(got$status_expr), collapse = " "),
               "event_weights.*formals\\(TemporalHazard::hazard\\)")
})

test_that("a job without WEIGHT emits no event_weights", {
  job <- translate_text(paste(
    "%HAZARD(PROC HAZARD DATA=PROBE; TIME T; EVENT EV; PARMS MUC=0.3;);"))
  fit_call <- job$calls$fit[[3]]
  expect_identical(fit_call[[1]], quote(hazard))
  expect_null(fit_call$event_weights)
  expect_identical(fit_call$weights, quote(ifelse(EV > 0, EV, 1)))
})

# The committed regression jobs in ehrlinger/hazard (tests/hzr.J56.X1 to X5),
# run through production HAZARD 4.3.0 on 2026-12-20.
j56_dir <- function() {
  repo <- Sys.getenv("HAZARD_REPO", "~/Documents/GitHub/hazard")
  dir <- file.path(path.expand(repo), "tests")
  if (!file.exists(file.path(dir, "hzr.J56.X5.sas"))) {
    testthat::skip("ehrlinger/hazard tests/hzr.J56.* fixtures not found")
  }
  dir
}

run_j56 <- function(ix) {
  dir <- j56_dir()
  txt <- paste(readLines(file.path(dir, sprintf("hzr.J56.%s.sas", ix))),
               collapse = "\n")
  proc <- regmatches(txt, regexpr("PROC HAZARD.*\\)", txt))
  proc <- sub("\\)\\s*$", "", proc)
  ds <- sub(".*DATA=([A-Za-z0-9_]+).*", "\\1", proc)
  job <- translate_text(paste0("%HAZARD(", proc, ");"))
  d <- as.data.frame(haven::read_xpt(
    file.path(dir, sprintf("hzr.J56.%s.dta", ix))))
  r <- render_sim(job, stats::setNames(list(d), ds))
  expect_true(r$ok, info = paste(r$results, collapse = "\n"))
  r$env$fit
}

test_that("J56 X1 to X4 reproduce production HAZARD 4.3.0", {
  skip_on_cran()
  skip_if_not_installed("haven")
  ref <- list(X1 = c(-0.693147, 0.4472136, -8.46574),
              X2 = c(-1.60944, 0.7071068, -5.21888),
              X3 = c(-1.02962, 0.4472136, -10.1481),
              X4 = c(-1.94591, 0.7071068, -5.89182))
  for (ix in names(ref)) {
    f <- run_j56(ix)
    got <- c(unname(f$fit$theta[1]), sqrt(f$fit$vcov[1, 1]), f$fit$objective)
    expect_equal(got, ref[[ix]], tolerance = 1e-5, label = ix)
  }
})

test_that("J56 X5 reproduces production HAZARD 4.3.0", {
  skip_on_cran()
  skip_if_not_installed("haven")
  f <- run_j56("X5")
  free <- !is.na(diag(f$fit$vcov))
  # Listing: E0 -0.65079, X1 -0.0639161, C0 -2.00142, X1 0.6335982.
  est <- c(-0.65079, -0.0639161, -2.00142, 0.6335982)
  se <- c(0.1654135, 0.2533777, 0.1397632, 0.1787572)
  expect_equal(f$fit$objective, -624.357, tolerance = 1e-6)
  # The likelihood is flat to 1e-8 between R's estimates and SAS's, so the
  # estimates are compared to within a ten-thousandth of their standard
  # errors, not digit by digit.
  expect_lt(max(abs(unname(f$fit$theta[free]) - est) / se), 1e-4)
  expect_equal(unname(sqrt(diag(f$fit$vcov))[free]), se, tolerance = 2e-5)
  th <- f$fit$theta
  th[free] <- est
  expect_equal(hzr_evaluate(f, theta = th)$logLik, f$fit$objective,
               tolerance = 1e-9)
})

# ---------------------------------------------------------------------------
# Paths the #853 review found unguarded: each test below fails when its path
# drops the event weights (checked by mutation).
# ---------------------------------------------------------------------------

test_that("hzr_bootstrap(scope = ) selects on the resample with event weights", {
  d <- ew_data()
  # A vector, not a column of `data`: only the bootstrap's own resampling of
  # the event weights can line it up with the resampled rows.
  base <- suppressWarnings(hazard(
    survival::Surv(time, status) ~ 1, data = d, dist = "multiphase",
    phases = ew_phases(), fit = TRUE, weights = w, event_weights = d$ew,
    control = list(n_starts = 1L, conserve = FALSE)))
  b <- suppressWarnings(hzr_bootstrap(
    base, n_boot = 1L, seed = 11, scope = list(const = ~ x),
    criterion = "aic"))
  set.seed(11)
  idx <- .hzr_bootstrap_index(nrow(d), 1, NULL)
  r <- d[idx, ]
  base_r <- suppressWarnings(hazard(
    survival::Surv(time, status) ~ 1, data = r, dist = "multiphase",
    phases = ew_phases(), fit = TRUE, weights = w, event_weights = ew,
    control = list(n_starts = 1L, conserve = FALSE)))
  sw <- suppressWarnings(hzr_stepwise(
    base_r, scope = list(const = ~ x), data = r, criterion = "aic",
    trace = FALSE))
  rep1 <- b$replicates[b$replicates$replicate == 1L, ]
  got <- rep1$estimate[match("const.log_mu", rep1$parameter)]
  expect_false(is.na(got))
  expect_equal(got, unname(sw$fit$theta[["const.log_mu"]]), tolerance = 1e-5)
})

test_that("the score statistic uses the event weights", {
  # One constant phase: the score test of x has a closed form.
  d <- ew_data()
  f <- suppressWarnings(hazard(
    survival::Surv(time, status) ~ 1, data = d, dist = "multiphase",
    phases = list(c = hzr_phase("constant")), fit = TRUE, weights = w,
    event_weights = ew, control = list(n_starts = 1L)))
  a <- f$fit$theta[["c.log_mu"]]
  m <- d$w * exp(a) * d$time
  u <- sum(d$w * d$x * (d$ew * d$status) - m * d$x)
  v <- sum(m * d$x^2) - sum(m * d$x)^2 / sum(m)
  q <- .hzr_score_q(f, "x", phase = "c", data = d)
  expect_equal(q$stat, u^2 / v, tolerance = 1e-6)
  # Without the event weights the statistic is far from it.
  u0 <- sum(d$w * d$x * (d$status - exp(a) * d$time))
  expect_gt(abs(u0^2 / v - u^2 / v), 0.5)
})

test_that("the limit checks evaluate the likelihood with the event weights", {
  d <- ew_data()
  f <- ew_fit(d, weights = w, event_weights = ew)
  real <- .hzr_logl_multiphase
  seen <- numeric(0)
  testthat::local_mocked_bindings(.hzr_logl_multiphase = function(...) {
    v <- real(...)
    seen <<- c(seen, v)
    v
  })
  # Each check starts at the fit, where its likelihood must be the fit's.
  .hzr_limit_span(f)
  expect_gt(length(seen), 0L)
  expect_equal(seen[[1L]], f$fit$objective, tolerance = 1e-9)
  # The ridge check examines only a cdf phase with nu and m free and
  # positive. Free fits here end with m below 0, so start it from a point
  # where both are positive and read its first evaluation there.
  g <- suppressWarnings(hazard(
    survival::Surv(time, status) ~ 1, data = d, dist = "multiphase",
    phases = list(early = hzr_phase("cdf", t_half = 0.4, nu = 1, m = 1),
                  const = hzr_phase("constant")),
    fit = TRUE, weights = w, event_weights = ew,
    control = list(n_starts = 1L)))
  g$fit$theta[c("early.nu", "early.m")] <- c(1, 0.5)
  want <- as.numeric(hzr_evaluate(g, g$fit$theta)$logLik)
  seen <- numeric(0)
  .hzr_limit_ridge(g)
  expect_gt(length(seen), 0L)
  expect_equal(seen[[1L]], want, tolerance = 1e-9)
})

test_that("the G3 corner record searches with the event weights", {
  withr::local_seed(16)
  e <- stats::rexp(300)
  t <- ifelse(e <= 0.7, sqrt(e / 0.7), (e / 0.7)^0.25)
  d <- data.frame(time = pmin(t, 20), status = as.numeric(t <= 20))
  d$ew <- ifelse(d$status == 1, rep(c(1, 3), length.out = 300), 1)
  fit <- suppressWarnings(hazard(
    time = d$time, status = d$status, event_weights = d$ew,
    dist = "multiphase", fit = TRUE,
    phases = list(late = hzr_phase("g3", tau = 1.5, gamma = 4, alpha = 0.5,
                                   fixed = "alpha", constraint = "eta_gamma")),
    control = list(n_starts = 1L)))
  rec <- Filter(function(r) identical(r$mechanism, "g3_corner_supremum"),
                if (is.list(fit$fit$boundary)) fit$fit$boundary else list())
  expect_length(rec, 1L)
  cert <- rec[[1L]]$certificate_theta
  ll <- function(p) as.numeric(hzr_evaluate(fit, p)$logLik)
  expect_equal(ll(cert), rec[[1L]]$certificate_loglik, tolerance = 1e-8)
  # The search profiles log_mu out of the event-weighted likelihood, so the
  # certificate is at its maximum in log_mu.
  h <- 1e-4
  up <- cert
  dn <- cert
  up[["late.log_mu"]] <- up[["late.log_mu"]] + h
  dn[["late.log_mu"]] <- dn[["late.log_mu"]] - h
  expect_lt(abs((ll(up) - ll(dn)) / (2 * h)), 1e-2)
})

test_that("the monotone-likelihood tolerance follows the event weights' units", {
  d <- ew_data()
  f <- ew_fit(d, weights = w, event_weights = ew)
  expect_false(.hzr_monotone_likelihood(f))
  # A scale so large that every fall along a ray is inside the tolerance:
  # the verdict reads it, or this could not change.
  testthat::local_mocked_bindings(.hzr_event_weight_scale = function(...) 1e12)
  expect_true(.hzr_monotone_likelihood(f))
})

test_that("the emitted WEIGHT chunk stops on a hazard() without event_weights", {
  got <- .hzr_censor_spec(list(EVENT = "EV", TIME = "T", WEIGHT = "W"))
  old_hazard <- function(formula, data, ..., weights = NULL) NULL
  swap <- function(e) {
    if (is.call(e)) {
      if (identical(e, quote(TemporalHazard::hazard))) {
        return(quote(old_hazard))
      }
      return(as.call(lapply(as.list(e), swap)))
    }
    e
  }
  expr <- swap(got$status_expr)
  expect_false(identical(expr, got$status_expr))
  env <- list2env(list(EV = c(1, 0), T = c(1, 2), W = c(2, 1),
                       old_hazard = old_hazard))
  expect_error(eval(expr, env), "has no such argument")
  # And passes with the real one.
  expect_equal(eval(got$status_expr, list(EV = c(1, 0), T = c(1, 2),
                                          W = c(2, 1))), c(1, 0))
})

# ---------------------------------------------------------------------------
# Copilot's review of #853, posted after the merge
# ---------------------------------------------------------------------------

test_that("hzr_deciles() refuses a status that leaves no weighted event", {
  d <- ew_data()
  f <- ew_fit(d, weights = w, event_weights = ew)
  # It used to return NA in every group and an overall chi-square of 0.
  expect_error(hzr_deciles(f, time = 2, status = rep(0, nrow(d))),
               "no event with a positive event weight")
})

test_that("a column named boot_event_weights does not replace the resample's", {
  d <- ew_data()
  d_named <- transform(d, boot_event_weights = rev(ew) + 5)
  fit <- function(data) {
    suppressWarnings(hazard(
      survival::Surv(time, status) ~ 1, data = data, dist = "multiphase",
      phases = ew_phases(), fit = TRUE, weights = w, event_weights = d$ew,
      control = list(n_starts = 1L, conserve = FALSE)))
  }
  plain <- fit(d)
  named <- fit(d_named)
  boot <- function(f, ...) {
    suppressWarnings(hzr_bootstrap(f, n_boot = 2L, seed = 11, ...))$replicates
  }
  refit <- boot(plain)
  expect_gt(nrow(refit), 0L)
  expect_equal(boot(named), refit)
  select <- boot(plain, scope = list(const = ~ x), criterion = "aic")
  expect_gt(nrow(select), 0L)
  expect_equal(boot(named, scope = list(const = ~ x), criterion = "aic"),
               select)
})

test_that("the G3 corner threshold follows the event weights' units", {
  withr::local_seed(16)
  e <- stats::rexp(300)
  t <- ifelse(e <= 0.7, sqrt(e / 0.7), (e / 0.7)^0.25)
  status <- as.numeric(t <= 20)
  time <- pmin(t, 20)
  ew <- ifelse(status == 1, rep(c(1, 3), length.out = 300), 1)
  fit <- suppressWarnings(hazard(
    time = time, status = status, event_weights = ew,
    dist = "multiphase", fit = TRUE,
    phases = list(late = hzr_phase("g3", tau = 1.5, gamma = 4, alpha = 0.5,
                                   fixed = "alpha", constraint = "eta_gamma")),
    control = list(n_starts = 1L)))
  # The same fit with the event weights in units of 1 / k: log_mu moves by
  # log(k), nothing else does, and every gain is k times as large.
  gain <- function(k) {
    theta <- fit$fit$theta
    theta[["late.log_mu"]] <- theta[["late.log_mu"]] + log(k)
    p <- .hzr_evaluate_prepare(fit)
    ll <- function(th) {
      .hzr_logl_multiphase(unname(th), p$time, p$status,
                           time_lower = p$time_lower,
                           time_upper = p$time_upper, x = p$x,
                           weights = p$weights,
                           event_weights = k * p$event_weights,
                           phases = p$phases,
                           covariate_counts = p$covariate_counts,
                           x_list = p$x_list)
    }
    rec <- .hzr_g3_corner_supremum(
      theta, ll(theta), TRUE, ll, p$phases, p$covariate_counts, p$x_list,
      p$time, p$status, p$time_lower, p$weights,
      event_weights = k * p$event_weights)
    if (length(rec)) rec[[1L]]$gain else NA_real_
  }
  one <- gain(1)
  small <- gain(1e-4)
  # The small-unit gain is under the threshold for unit weights.
  expect_lt(1e-4 * one, 0.01)
  expect_equal(small, 1e-4 * one, tolerance = 1e-3)
})

test_that("an event of weight 0 adds only its exposure in a saturated tail", {
  # The early phase alone, finished long before the last row, whose hazard
  # underflows to 0 there. With event weight 0 that row is a censored one.
  phases <- list(early = hzr_phase("cdf", t_half = 0.4, nu = 0.01, m = 0))
  time <- c(0.399, 0.4, 0.405, 1e5)
  th <- c(0.2, log(0.4), 0.01, 0)
  args <- function(status, ew) {
    list(th, time = time, status = status, event_weights = ew,
         phases = phases, covariate_counts = c(early = 0L),
         x_list = list(early = NULL))
  }
  zero <- args(c(1, 1, 1, 1), c(2, 1, 3, 0))
  cens <- args(c(1, 1, 1, 0), c(2, 1, 3, 1))
  expect_identical(
    .hzr_multiphase_hazard(time, th, phases, c(early = 0L),
                           list(early = NULL))[[4L]], 0)
  ll <- do.call(.hzr_logl_multiphase, zero)
  expect_true(is.finite(ll))
  expect_equal(ll, do.call(.hzr_logl_multiphase, cens), tolerance = 1e-12)
  g <- do.call(.hzr_gradient_multiphase, c(zero, sanitize = FALSE))
  expect_false(anyNA(g))
  expect_equal(g, do.call(.hzr_gradient_multiphase,
                          c(cens, sanitize = FALSE)), tolerance = 1e-12)
  h <- do.call(.hzr_hessian_multiphase, zero)
  expect_false(anyNA(h))
  expect_equal(h, do.call(.hzr_hessian_multiphase, cens), tolerance = 1e-12)
  # A weighted event there is still infeasible.
  expect_identical(
    do.call(.hzr_logl_multiphase, args(c(1, 1, 1, 1), c(2, 1, 3, 1))), -Inf)
})

test_that("an interval of event weight 0 adds only its exposure", {
  # The second row's cumulative hazards round to the same value.
  zero <- .hzr_logl_interval(c(0.1, 2), c(0.3, 2), c(1, 8), c(2, 9),
                             weights = c(1, 3), objective = "sas",
                             event_weights = c(2, 0))
  expect_equal(zero, 2 * log(0.3 - 0.1) - 0.3 - 3 * 2, tolerance = 1e-12)
  expect_identical(
    .hzr_logl_interval(c(0.1, 2), c(0.3, 2), c(1, 8), c(2, 9),
                       weights = c(1, 3), objective = "sas",
                       event_weights = c(2, 1)), -Inf)
})

test_that("losing every weighted event to missing covariates is refused", {
  d <- ew_data()
  # Only the first event carries weight, and its covariate is missing.
  first <- which(d$status == 1)[[1L]]
  d$ew <- as.numeric(seq_len(nrow(d)) == first)
  phases <- list(early = ew_phases()$early,
                 const = hzr_phase("constant", formula = ~ x))
  fit <- function(d) {
    suppressWarnings(hazard(
      survival::Surv(time, status) ~ 1, data = d, dist = "multiphase",
      phases = phases, fit = TRUE, event_weights = ew,
      control = list(n_starts = 1L)))
  }
  d$x[[first]] <- NA
  expect_error(fit(d), "left after dropping rows with a missing covariate")
})

test_that("an event of weight 0 leaves the checks' scale as a censored row does", {
  # The scale averaged over the zero-weight events, so one weighted event in
  # ten read 0.1 where the same likelihood coded with censored rows read 1.
  expect_equal(.hzr_event_weight_scale(c(4, 0, 2, 0), c(1, 1, 1, 2)), 3)
  expect_equal(.hzr_event_weight_scale(c(4, 8), c(1, 1), c(1, 0)), 4)

  # Only the first 40 rows carry an event, coded two ways with one likelihood.
  fits <- function(seed) {
    set.seed(seed)
    n <- 400
    u <- stats::runif(n)
    t <- ifelse(stats::runif(n) < 0.4, 0.3 * u / (1 - u), stats::rexp(n, 0.05))
    cen <- stats::runif(n, 2, 10)
    s <- as.numeric(t <= cen)
    tm <- pmin(t, cen) + 1e-3
    z <- seq_len(n) <= 40
    one <- function(status, ew) {
      suppressWarnings(hazard(
        time = tm, status = status, event_weights = ew, dist = "multiphase",
        phases = list(e = hzr_phase("cdf", t_half = 0.3, nu = 0.5, m = 1),
                      c = hzr_phase("constant")),
        fit = TRUE, control = list(n_starts = 1L)))
    }
    list(zero = one(s, as.numeric(z)), cens = one(ifelse(z, s, 0), rep(1, n)))
  }
  # Seed 4: the ridge finding was lost. Seed 7: the restart went elsewhere.
  ridge <- fits(4)
  expect_type(ridge$cens$fit$limit_ridge, "list")
  expect_gt(length(ridge$cens$fit$limit_ridge), 0)
  expect_equal(ridge$zero$fit$limit_ridge, ridge$cens$fit$limit_ridge)
  moved <- fits(7)
  expect_equal(moved$zero$fit$objective, moved$cens$fit$objective)
  # A flat direction: reordering the rows alone moves theta by about 2e-4.
  expect_equal(moved$zero$fit$theta, moved$cens$fit$theta, tolerance = 1e-2)
})
