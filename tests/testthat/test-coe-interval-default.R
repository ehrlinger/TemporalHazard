# Conservation of Events is off by default under objective = "likelihood"
# when an interval- or left-censored row carries weight (#778): there it
# constrains the fit below the likelihood's maximum. It stays on under
# "sas", where it is the score equation, and conserve = TRUE still forces
# it. Real fits, so skipped on CRAN.
skip_on_cran()

.ivd_data <- function() {
  set.seed(11)
  n <- 400
  t <- ifelse(runif(n) < 0.3, rexp(n, 1.5), rexp(n, 0.08))
  cens <- runif(n, 1, 12)
  obs <- pmin(t, cens)
  ev <- as.integer(t <= cens)
  iv <- which(ev == 1)[seq(1, sum(ev), by = 2)]
  lo <- obs
  hi <- obs
  lo[iv] <- obs[iv] * 0.3
  hi[iv] <- obs[iv] * 2
  st <- ev
  st[iv] <- 2
  data.frame(lo = lo, hi = hi, st = st)
}

.ivd_phases <- list(
  early = hzr_phase("cdf", t_half = 0.3, nu = 1, m = 0.5, fixed = "shapes"),
  const = hzr_phase("constant")
)

.ivd_fit <- function(d, ..., control = list(), weights = NULL) {
  suppressWarnings(hazard(
    time = d$lo, status = d$st, time_upper = d$hi, weights = weights,
    dist = "multiphase", phases = .ivd_phases, fit = TRUE,
    control = utils::modifyList(list(n_starts = 1L), control), ...
  ))
}

.ivd_coe <- function(fit) {
  fit$spec$control[c("conserve_applied", "conserve_disabled_reason")]
}

test_that("the default under likelihood with interval rows is the maximum", {
  d <- .ivd_data()
  def <- .ivd_fit(d)
  off <- .ivd_fit(d, control = list(conserve = FALSE))
  on <- .ivd_fit(d, control = list(conserve = TRUE))

  expect_identical(.ivd_coe(def), list(conserve_applied = FALSE,
                                       conserve_disabled_reason =
                                         "interval_likelihood"))
  # The request is recorded as given: nothing, so not FALSE.
  expect_null(def$spec$control$conserve)
  expect_false(def$fit$conserve_constrained)
  # The same fit as conserve = FALSE, and above the forced conserved one by
  # more than optimizer noise, or the default would be a claim about nothing.
  expect_equal(def$fit$theta, off$fit$theta, tolerance = 1e-8)
  # Named for the data, not for who chose, so a refit that pins the default
  # with conserve = FALSE reads the same as the fit it pins.
  expect_identical(.ivd_coe(off)$conserve_disabled_reason,
                   "interval_likelihood")
  expect_true(on$spec$control$conserve_applied)
  expect_true(on$fit$conserve_constrained)
  expect_gt(def$fit$objective - on$fit$objective, 0.5)
})

test_that("objective = 'sas' still conserves by default", {
  sas <- .ivd_fit(.ivd_data(), objective = "sas")
  expect_true(sas$spec$control$conserve_applied)
  expect_false(sas$fit$conserve_constrained)
})

test_that("exact and right-censored data still conserve by default", {
  d <- .ivd_data()
  d$st[d$st == 2] <- 1L
  d$lo <- d$hi
  fit <- .ivd_fit(d)
  expect_true(fit$spec$control$conserve_applied)
})

test_that("interval rows of zero weight do not turn the default off", {
  d <- .ivd_data()
  w <- ifelse(d$st == 2, 0, 1)
  fit <- .ivd_fit(d, weights = w)
  expect_true(fit$spec$control$conserve_applied)
  # One weighted interval row is enough.
  w[which(d$st == 2)[1L]] <- 1
  fit <- .ivd_fit(d, weights = w)
  expect_identical(fit$spec$control$conserve_disabled_reason,
                   "interval_likelihood")
})

test_that("the default is named among the fit's degraded causes", {
  def <- .ivd_fit(.ivd_data())
  expect_match(def$degraded_causes[["conservation_of_events"]],
               "the default (conserve = TRUE to force it)", fixed = TRUE)
})

test_that("left-censored rows alone turn the default off", {
  d <- .ivd_data()
  iv <- which(d$st == 2)
  d$st[iv] <- -1L
  d$lo[iv] <- d$hi[iv]
  fit <- .ivd_fit(d)
  expect_false(any(fit$data$status == 2))
  expect_true(any(fit$data$status == -1))
  expect_identical(fit$spec$control$conserve_disabled_reason,
                   "interval_likelihood")
})

test_that("a stepwise candidate that drops the interval rows is not conserved", {
  # The rows a fit reads decide the default, and a candidate whose phase
  # covariate is missing on every interval row drops them. Without the pin
  # that candidate was conserved while the base was not: a different
  # estimator entered as an ordinary step.
  d <- .ivd_data()
  set.seed(5)
  d$z <- rnorm(nrow(d))
  d$z[d$st == 2] <- NA
  base <- .ivd_fit(d)
  expect_identical(base$spec$control$conserve_disabled_reason,
                   "interval_likelihood")
  ctl <- .hzr_inherit_control(list(), base)$control
  expect_false(ctl$conserve)
  # And the direct refit that would have switched, for the premise.
  cand <- suppressWarnings(hazard(
    time = d$lo, status = d$st, time_upper = d$hi, dist = "multiphase",
    phases = list(early = hzr_phase("cdf", t_half = 0.3, nu = 1, m = 0.5,
                                    fixed = "shapes", formula = ~ z),
                  const = hzr_phase("constant")),
    data = d, fit = TRUE, control = list(n_starts = 1L)
  ))
  expect_true(cand$spec$control$conserve_applied)
})

test_that("a fit saved before #778 that conserved interval rows keeps CoE", {
  # Its control has conserve = NULL and conserve_applied = TRUE. A refit
  # under today's default would drop CoE and compare a different estimator.
  fit <- .ivd_fit(.ivd_data(), control = list(conserve = TRUE))
  fit$spec$control$conserve <- NULL
  expect_true(.hzr_pin_conserve(fit))
  # A fit with no interval rows needs no pin: its refits resolve the same.
  d <- .ivd_data()
  d$st[d$st == 2] <- 1L
  d$lo <- d$hi
  expect_null(.hzr_pin_conserve(.ivd_fit(d)))
  # Nor does one whose user chose.
  expect_null(.hzr_pin_conserve(.ivd_fit(.ivd_data(),
                                         control = list(conserve = FALSE))))
})

test_that("bootstrap replicates keep the original fit's choice", {
  # Two interval rows in 400: about one resample in seven draws neither, and
  # with a data-following default those replicates would be conserved.
  d <- .ivd_data()
  keep <- which(d$st == 2)[1:2]
  d$st[d$st == 2] <- 1L
  d$lo[d$st == 1] <- d$hi[d$st == 1]
  d$st[keep] <- 2L
  d$lo[keep] <- d$hi[keep] * 0.3
  # Called here, not through .ivd_fit(): hzr_bootstrap() re-evaluates the
  # stored call's arguments, so they must name objects in this frame.
  fit <- suppressWarnings(hazard(
    time = d$lo, status = d$st, time_upper = d$hi, dist = "multiphase",
    phases = .ivd_phases, fit = TRUE, control = list(n_starts = 1L)
  ))
  expect_identical(fit$spec$control$conserve_disabled_reason,
                   "interval_likelihood")

  # The tracer runs in the fitter's frame, so it records into an
  # environment it is handed rather than assigning to a test variable.
  rec <- new.env()
  rec$seen <- list()
  rec$add <- function(x) rec$seen[[length(rec$seen) + 1L]] <- x
  trace(".hzr_optim_multiphase", tracer = bquote(
    .(rec$add)(list(conserve = control$conserve, n_iv = sum(status == 2)))
  ), where = asNamespace("TemporalHazard"), print = FALSE)
  on.exit(untrace(".hzr_optim_multiphase",
                  where = asNamespace("TemporalHazard")), add = TRUE)
  set.seed(3)
  suppressWarnings(hzr_bootstrap(fit, n_boot = 20L, verbose = FALSE))
  seen <- rec$seen
  n_iv <- vapply(seen, function(s) as.numeric(s$n_iv), numeric(1))
  expect_length(seen, 20L)
  # The premise: some replicate drew no interval row.
  expect_true(any(n_iv == 0))
  expect_true(all(vapply(seen, function(s) isFALSE(s$conserve), logical(1))))
})
