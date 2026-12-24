# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# The score criterion reads each candidate from `data` by position and scores
# it against the fit's stored rows. Only the row COUNT was checked, so the
# same rows in another order scored every candidate against the wrong
# observations and entered a different variable, with no warning (#487).
#
# Each test asserts what the user reads: the variable entered, or the error.

ro_avc <- function() {
  data(avc, package = "TemporalHazard", envir = environment())
  stats::na.omit(avc)
}

ro_weibull <- function(d) {
  suppressWarnings(hazard(survival::Surv(int_dead, dead) ~ age, data = d,
                          dist = "weibull", theta = c(0.5, 1, 0), fit = TRUE))
}

ro_multiphase <- function(d) {
  suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = d, dist = "multiphase",
    phases = list(
      early    = hzr_phase("cdf", t_half = 0.1512095, nu = 1.438652, m = 1,
                           fixed = "shapes"),
      constant = hzr_phase("constant")
    ),
    fit = TRUE
  ))
}

ro_screen <- function(fit, data, scope, max_steps = 1L, slentry = 0.30) {
  suppressWarnings(hzr_stepwise(fit, scope = scope, data = data,
                                direction = "forward", criterion = "score",
                                slentry = slentry, max_steps = max_steps,
                                trace = FALSE))
}

ro_scope <- ~ com_iv + opmos + mal + nyha + inc_surg + orifice
ro_refusal <- "does not hold the rows the model was fitted on"

test_that("a frame sorted by time is refused, not screened (#487)", {
  d <- ro_avc()
  fit <- ro_weibull(d)
  srt <- d[order(d$int_dead), ]
  # Known positive: the same rows, in a different order.
  expect_identical(nrow(srt), nrow(d))
  expect_false(identical(srt$int_dead, d$int_dead))
  expect_equal(srt[order(as.integer(rownames(srt))), ], d,
               ignore_attr = TRUE)

  # The original order enters com_iv; before #487 the sorted frame entered
  # mal (Q = 1.92, p = 0.17) instead.
  expect_identical(ro_screen(fit, d, ro_scope)$steps$variable, "com_iv")
  expect_error(ro_screen(fit, srt, ro_scope), ro_refusal)
  # The message names the columns that moved, so the reader can see why.
  expect_error(ro_screen(fit, srt, ro_scope), "columns `study`, `status`")
})

test_that("a shuffled frame is refused on a multiphase constant phase (#487)", {
  skip_on_cran() # a multiphase fit plus a screen
  d <- ro_avc()
  base <- ro_multiphase(d)
  set.seed(487)
  perm <- sample(nrow(d))
  sh <- d[perm, ]
  expect_equal(sh[order(perm), ], d, ignore_attr = TRUE)
  expect_true(all(perm != seq_along(perm)))

  sc <- list(early = NULL,
             constant = ~ age + com_iv + opmos + mal + nyha + inc_surg)
  # Original order enters opmos; before #487 the shuffled frame entered
  # com_iv (Q = 4.04) with no warning.
  expect_identical(ro_screen(base, d, sc)$steps$variable, "opmos")
  expect_error(ro_screen(base, sh, sc), ro_refusal)
})

test_that("a column only `data` has is a candidate, not a mismatch (#487)", {
  # A candidate derived after the fit is absent from the fit's frame. It
  # cannot be compared, and must not be read as a reordering.
  d <- ro_avc()
  fit <- ro_weibull(d)
  d2 <- d
  d2$com_iv_x2 <- 2 * d$com_iv
  expect_false("com_iv_x2" %in% names(fit$data$frame))
  expect_identical(
    ro_screen(fit, d2, ~ com_iv_x2 + opmos + mal)$steps$variable,
    "com_iv_x2"
  )
})

test_that("an aligned frame still screens past the first step (#487)", {
  skip_on_cran() # a multiphase fit plus a three-step screen
  # Every accepted step refits; the next step then checks `data` against the
  # REFIT's stored frame, which must agree with it too.
  d <- ro_avc()
  base <- ro_multiphase(d)
  sc <- list(early = NULL,
             constant = ~ age + com_iv + opmos + mal + nyha + inc_surg)
  sw <- ro_screen(base, d, sc, max_steps = 3L, slentry = 0.99)
  expect_identical(sw$steps$variable, c("opmos", "inc_surg", "mal"))
})

test_that("rows hazard() dropped at time 0 do not read as a reordering (#487)", {
  # The fit's frame is the frame after the time-0 drop (#374, #476), so it is
  # shorter than the frame the caller holds; hzr_stepwise() trims that frame
  # first, and the check must then pass.
  d <- ro_avc()
  d$int_dead[c(3L, 40L)] <- 0
  fit <- ro_weibull(d)
  expect_identical(fit$data$dropped_time_zero, 2L)
  trimmed <- d[-c(3L, 40L), ]
  expect_identical(
    ro_screen(fit, d, ro_scope)$steps$variable,
    ro_screen(fit, trimmed, ro_scope)$steps$variable
  )
  expect_identical(ro_screen(fit, d, ro_scope)$steps$variable, "com_iv")
})

# A screen that counts the unverified-order warnings it raises and muffles
# the rest. ro_screen() suppresses every warning, so it cannot see them.
ro_screen_w <- function(fit, data, scope) {
  n <- 0L
  sw <- withCallingHandlers(
    hzr_stepwise(fit, scope = scope, data = data, direction = "forward",
                 criterion = "score", max_steps = 1L, trace = FALSE),
    hzr_score_rows_unverified = function(w) {
      n <<- n + 1L
      invokeRestart("muffleWarning")
    },
    warning = function(w) invokeRestart("muffleWarning")
  )
  list(sw = sw, n_unverified = n)
}

# Run `code` and keep what each multiphase refit's two starts returned (#551):
# the fit, or the error, that .hzr_refit_best_start() chose between. The
# refit keeps only the winner and the two objectives, so a refused start is
# otherwise visible only as an NA objective.
ro_refit_starts <- function(code) {
  seen <- list()
  best_start <- .hzr_refit_best_start
  local_mocked_bindings(.hzr_refit_best_start = function(warm, default) {
    seen[[length(seen) + 1L]] <<- list(warm = warm$value,
                                       default = default$value)
    best_start(warm, default)
  })
  value <- force(code)
  list(value = value, starts = seen)
}

test_that("a lookup-only `data` of another length is checked by time (#487)", {
  skip_on_cran() # a multiphase fit plus four screens
  # On the vector interface `data` may serve only to look names up, and is
  # then stored at its own length, so it is not the fit's rows and cannot be
  # compared with the screen's `data`. The fit's event times can.
  set.seed(3)
  n <- 300
  D <- data.frame(tt = stats::rexp(n, 0.3) + 0.01,
                  ev = stats::rbinom(n, 1, 0.75),
                  x1 = stats::rnorm(n), x2 = stats::rnorm(n))
  D$tt <- D$tt * exp(-0.8 * D$x1)
  fit <- suppressWarnings(hazard(
    time = D$tt, status = D$ev, data = D[1:5, ], dist = "multiphase",
    phases = list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                  const = hzr_phase("constant")),
    fit = TRUE
  ))
  expect_identical(nrow(fit$data$frame), 5L)
  sc <- list(early = NULL, const = ~ x1 + x2)
  set.seed(4)
  sh <- D[sample(nrow(D)), ]
  expect_false(identical(sh$tt, D$tt))

  # `tt` holds the fit's times in order: checked, and screened silently.
  cap <- ro_refit_starts(ro_screen_w(fit, D, sc))
  r <- cap$value
  expect_identical(r$sw$steps$variable, "x1")
  # x1 enters on its Wald-fallback refit, and that refit's better start is
  # the default one. On macOS the warm start converges at early.t_half e^395,
  # a rise past the data, and the limit layer refuses it; on Linux R-devel it
  # takes another path. Either way the drifted fit is never returned. #551,
  # a warm start stopping at a lower optimum, is shown on its own fixture
  # below.
  expect_length(cap$starts, 1L)
  warm <- cap$starts[[1L]]$warm
  hard <- c("phase_discontinuity", "unbounded_phase", "phase_beyond_data")
  if (inherits(warm, "hzr_limit_refusal")) {
    # The hard reason leads. On the ridge a weak note can follow it: Windows
    # R 4.5.3 added "early.nu: a flat direction (not identified)" on the
    # 2026-12-14 release check and not on 2026-12-13's, with the same R code
    # and packages.
    expect_match(.hzr_limit_reason(warm),
                 "^limit: early\\.t_half ran to Inf \\(the rise lies past the data\\)(;|$)")
  } else {
    expect_s3_class(warm, "hazard")
    src <- vapply(.hzr_limit_trigger(warm, unusable = FALSE), `[[`, "", "source")
    expect_false(any(src %in% hard))
  }
  # The default start sits on a ridge where platforms differ. On macOS its
  # Hessian is unusable, so the limit layer tries the grid (#734), and either
  # a start clear of a limit replaces it or none is better and it is kept. On
  # Linux its Hessian is usable, so no grid is tried and `limit` is NULL.
  # Every outcome is right as long as the fit returned is no worse than
  # before #787, -553.0639, and is the best of the starts tried.
  default <- cap$starts[[1L]]$default
  dflt <- default$fit
  expect_gt(dflt$objective, -553.0645)
  if (is.null(dflt$limit)) {
    expect_length(.hzr_limit_trigger(default), 0L)
  } else {
    expect_in(dflt$limit$outcome, c("restarted", "kept"))
    g <- dflt$limit$grid
    expect_identical(nrow(g), 9L)
    clean <- is.finite(g$objective) & !g$triggered
    if (!any(clean)) expect_identical(dflt$limit$outcome, "kept")
    # A grid start within the limit layer's 1e-6 relative tie is not taken.
    expect_true(all(g$objective[clean] <=
                      dflt$objective + 1e-6 * abs(dflt$objective)))
  }
  expect_identical(r$sw$fit$refit_start, "default")
  obj <- r$sw$fit$refit_objectives
  expect_true(is.na(obj[["warm"]]) || obj[["default"]] > obj[["warm"]])
  expect_equal(obj[["default"]], dflt$objective)
  expect_identical(r$n_unverified, 0L)
  # The same rows shuffled: `tt` holds the times out of order, so refused.
  expect_error(ro_screen(fit, sh, sc), "column `tt` holds the fit's event")

  # Without `tt` nothing can be checked, and the reader is told, once.
  r <- ro_screen_w(fit, D[, -1L], sc)
  expect_identical(r$sw$steps$variable, "x1")
  expect_identical(r$n_unverified, 1L)
  expect_identical(ro_screen_w(fit, sh[, -1L], sc)$n_unverified, 1L)
  # The warning says why; the screen's other warnings are muffled outside it.
  suppressWarnings(expect_warning(
    hzr_stepwise(fit, scope = sc, data = sh[, -1L], direction = "forward",
                 criterion = "score", max_steps = 1L, trace = FALSE),
    "has 5 rows, not the fit's 300",
    class = "hzr_score_rows_unverified"
  ))
})

test_that("a warm refit that stops lower, at no limit, loses (#551)", {
  skip_on_cran() # a multiphase fit plus a screen
  # The warm start is the base fit with x1 at 0, so it cannot end below the
  # base; it can still end below the default start, in another basin. Here
  # it does by 2.1 log-likelihood units, and both fits are interior, so the
  # default wins on #551's rule and not by the limit layer.
  # 15% of the times come from an early hazard (mean 0.125), so the early
  # phase is there to identify; x1 acts on the constant phase. Without x1 the
  # base's early t_half lies past the data (log t_half 13.8, nu 11.7; the
  # limit layer records nothing), and the warm refit from it stops in a slow,
  # long-tailed early phase; the default refit finds the early hazard itself
  # (t_half 0.11).
  set.seed(21)
  n <- 300
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  early <- stats::runif(n) < 0.15
  tt <- ifelse(early, stats::rexp(n, 8), stats::rexp(n, 0.2 * exp(2.5 * x1)))
  cens <- stats::runif(n, 2, 15)
  D <- data.frame(tt = pmin(tt, cens) + 0.001, ev = as.numeric(tt <= cens),
                  x1 = x1, x2 = x2)
  base <- suppressWarnings(hazard(
    time = D$tt, status = D$ev, data = D, dist = "multiphase",
    phases = list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                  const = hzr_phase("constant")),
    fit = TRUE
  ))
  expect_gt(base$fit$theta[["early.log_t_half"]], log(max(D$tt)))
  cap <- ro_refit_starts(
    ro_screen(base, D, list(early = NULL, const = ~ x1 + x2))
  )
  sw <- cap$value
  expect_identical(sw$steps$variable, "x1")
  expect_length(cap$starts, 1L)
  warm <- cap$starts[[1L]]$warm
  default <- cap$starts[[1L]]$default
  # Both starts returned clean converged fits: the comparison is #551's.
  expect_s3_class(warm, "hazard")
  expect_s3_class(default, "hazard")
  expect_null(warm$fit$limit)
  expect_null(default$fit$limit)
  expect_true(warm$fit$converged)
  expect_true(default$fit$converged)
  # Both are interior, not merely silent detectors (#683 review): early nu
  # clear of 0 (the nu -> 0 step), every log_mu clear of a vanished phase,
  # and t_half inside the observed times. Fitted: warm nu 2.59, t_half 0.23;
  # default nu 0.157, t_half 0.11; log_mu between -1.9 and -1.5.
  for (f in list(warm, default)) {
    th <- f$fit$theta
    expect_gt(abs(th[["early.nu"]]), 0.05)
    expect_gt(min(th[c("early.log_mu", "const.log_mu")]), -10)
    expect_gt(th[["early.log_t_half"]], log(min(D$tt)))
    expect_lt(th[["early.log_t_half"]], log(max(D$tt)))
  }

  obj <- sw$fit$refit_objectives
  expect_identical(obj, c(warm = warm$fit$objective,
                          default = default$fit$objective))
  expect_identical(sw$fit$refit_start, "default")
  expect_gt(obj[["default"]], obj[["warm"]])
  expect_gt(obj[["default"]] - obj[["warm"]], 1)
  expect_equal(obj, c(warm = -250.275133758, default = -248.164185365),
               tolerance = 1e-6)
})

test_that("a vector fit without `data =` is not screened silently (#487)", {
  skip_on_cran() # a multiphase fit plus three screens
  # The reviewer's repro: no stored frame at all, so a shuffled avc entered
  # com_iv (Q = 4.04, p = 0.044) where the original enters opmos (Q = 8.13),
  # with no error or warning.
  d <- ro_avc()
  fit <- suppressWarnings(hazard(
    time = d$int_dead, status = d$dead, dist = "multiphase",
    phases = list(
      early    = hzr_phase("cdf", t_half = 0.1512095, nu = 1.438652, m = 1,
                           fixed = "shapes"),
      constant = hzr_phase("constant")
    ),
    fit = TRUE
  ))
  expect_null(fit$data$frame)
  sc <- list(early = NULL,
             constant = ~ age + com_iv + opmos + mal + nyha + inc_surg)
  set.seed(487)
  sh <- d[sample(nrow(d)), ]
  expect_false(identical(sh$int_dead, d$int_dead))

  # avc's times have ties (270 distinct in 305), so `int_dead` in order
  # cannot prove the rows within a tie are in order. `dead` holds the fit's
  # status in order too, and those are all the per-row inputs this fit has,
  # so the order is verified and the screen runs unwarned (#515).
  expect_lt(length(unique(d$int_dead)), nrow(d))
  r <- ro_screen_w(fit, d, sc)
  expect_identical(r$sw$steps$variable, "opmos")
  expect_identical(r$n_unverified, 0L)
  expect_error(ro_screen(fit, sh, sc), "column `int_dead` holds the fit's")
  # The Wald criterion refits on the vector interface, whose response is the
  # fit's stored vectors, so it misread the shuffle the same way (com_iv for
  # opmos); it is checked too.
  expect_error(
    suppressWarnings(hzr_stepwise(fit, scope = sc, data = sh,
                                  direction = "forward", criterion = "wald",
                                  max_steps = 1L, trace = FALSE)),
    "column `int_dead` holds the fit's"
  )

  no_time <- setdiff(names(d), "int_dead")
  expect_identical(ro_screen_w(fit, sh[, no_time], sc)$n_unverified, 1L)
})

test_that("a vector fit WITH `data =` is checked under Wald and AIC (#487)", {
  skip_on_cran() # two multiphase fits plus eight screens
  # The fit stores `data` as its frame, at the fit's length, so the time
  # check defers to the frame comparison. The score test ran that; the Wald
  # and AIC screens never reach it, and their vector-interface refits pair
  # the stored response with `data` read by position: a shuffle entered
  # com_iv (Wald p = 0.098) where the original enters opmos (p = 0.021).
  d <- ro_avc()
  phases <- list(
    early    = hzr_phase("cdf", t_half = 0.1512095, nu = 1.438652, m = 1,
                         fixed = "shapes"),
    constant = hzr_phase("constant")
  )
  fv <- suppressWarnings(hazard(time = d$int_dead, status = d$dead, data = d,
                                dist = "multiphase", phases = phases,
                                fit = TRUE))
  expect_identical(nrow(fv$data$frame), nrow(d))
  expect_null(fv$call$formula)
  sc <- list(early = NULL, constant = ~ age + com_iv + opmos + mal + inc_surg)
  set.seed(487)
  sh <- d[sample(nrow(d)), ]
  expect_false(identical(sh$int_dead, d$int_dead))
  screen <- function(fit, data, cr) {
    suppressWarnings(hzr_stepwise(fit, scope = sc, data = data,
                                  direction = "forward", criterion = cr,
                                  max_steps = 1L, trace = FALSE))
  }
  for (cr in c("wald", "aic")) {
    expect_identical(screen(fv, d, cr)$steps$variable, "opmos")
    expect_error(screen(fv, sh, cr), ro_refusal)
  }

  # An unweighted formula fit refits from `data` alone, response and all, so
  # a shuffle is self-consistent there and still enters opmos, unrefused.
  ff <- suppressWarnings(hazard(survival::Surv(int_dead, dead) ~ 1, data = d,
                                dist = "multiphase", phases = phases,
                                fit = TRUE))
  expect_null(ff$data$weights)
  for (cr in c("wald", "aic")) {
    expect_identical(screen(ff, sh, cr)$steps$variable, "opmos")
  }
})

test_that("a weighted formula fit is checked under Wald and AIC (#487)", {
  skip_on_cran() # a multiphase fit plus five screens
  # A formula refit rebuilds its response from `data`, but takes the base
  # fit's stored `weights`, in the fit's row order. A shuffle then weighted
  # the wrong rows: Wald entered opmos (p = 0.0019) where the original
  # enters inc_surg (p = 0.0025), and AIC entered nothing, unrefused.
  d <- ro_avc()
  w <- ifelse(d$opmos > stats::median(d$opmos), 3, 1)
  fw <- suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = d, weights = w,
    dist = "multiphase",
    phases = list(
      early    = hzr_phase("cdf", t_half = 0.1512095, nu = 1.438652, m = 1,
                           fixed = "shapes"),
      constant = hzr_phase("constant")
    ),
    fit = TRUE
  ))
  expect_false(is.null(fw$call$formula))
  expect_identical(length(fw$data$weights), nrow(d))
  sc <- list(early = NULL, constant = ~ age + com_iv + opmos + mal + inc_surg)
  set.seed(487)
  sh <- d[sample(nrow(d)), ]
  expect_false(identical(sh$int_dead, d$int_dead))
  screen <- function(data, cr) {
    suppressWarnings(hzr_stepwise(fw, scope = sc, data = data,
                                  direction = "forward", criterion = cr,
                                  max_steps = 1L, trace = FALSE))
  }
  expect_identical(screen(d, "wald")$steps$variable, "inc_surg")
  for (cr in c("wald", "aic")) {
    expect_error(screen(sh, cr), ro_refusal)
  }
})

test_that("tied event times do not vouch for row order (#487)", {
  skip_on_cran() # a multiphase fit plus four screens
  # With ties in the fit's times, a column holding them in order says nothing
  # about the order of rows WITHIN a tie: such a shuffle leaves the column
  # identical. It moved 292 rows here and took the screen from com_iv to
  # opmos, silently. The fit's status and weights are now checked as well
  # (#515).
  d <- ro_avc()
  d$tt <- ceiling(d$int_dead / 12)
  w <- ifelse(d$opmos > stats::median(d$opmos), 3, 1)
  fit <- suppressWarnings(hazard(
    time = d$tt, status = d$dead, weights = w, dist = "multiphase",
    phases = list(
      early    = hzr_phase("cdf", t_half = 0.1512095, nu = 1.438652, m = 1,
                           fixed = "shapes"),
      constant = hzr_phase("constant")
    ),
    fit = TRUE
  ))
  expect_null(fit$data$frame)
  expect_identical(length(unique(fit$data$time)), 14L)
  set.seed(487)
  perm <- seq_len(nrow(d))
  for (g in unique(d$tt)) {
    p <- which(d$tt == g)
    perm[p] <- p[sample.int(length(p))]
  }
  sh <- d[perm, ]
  # Known positive: `tt` is untouched, yet most rows moved.
  expect_identical(sh$tt, d$tt)
  expect_gt(sum(perm != seq_along(perm)), 250L)

  sc <- list(early = NULL, constant = ~ age + com_iv + opmos + mal + inc_surg)
  no_time <- setdiff(names(d), "int_dead")
  # In order, `data` holds the times and status but not the weights, which
  # differ between tied rows: still unverified, and warned about.
  expect_identical(ro_screen_w(fit, d[, no_time], sc)$n_unverified, 1L)
  suppressWarnings(expect_warning(
    hzr_stepwise(fit, scope = sc, data = d[, no_time], direction = "forward",
                 criterion = "wald", max_steps = 1L, trace = FALSE),
    "those times have ties",
    class = "hzr_score_rows_unverified"
  ))
  # The shuffle moved status with the rows: refused under both criteria.
  expect_error(ro_screen(fit, sh[, no_time], sc),
               "column `dead` holds the fit's status")
  expect_error(
    suppressWarnings(hzr_stepwise(fit, scope = sc, data = sh[, no_time],
                                  direction = "forward", criterion = "wald",
                                  max_steps = 1L, trace = FALSE)),
    ro_refusal
  )
})

test_that("a `data` sharing no column with the fit's frame is unverified (#487)", {
  skip_on_cran() # a multiphase fit plus four screens
  # Only derived candidates, none of them in the stored frame: nothing can
  # be compared, and that is not a proof of order. A shuffle entered cv2
  # where the original enters op2, under score and Wald, silently.
  d <- ro_avc()
  fv <- suppressWarnings(hazard(
    time = d$int_dead, status = d$dead, data = d, dist = "multiphase",
    phases = list(
      early    = hzr_phase("cdf", t_half = 0.1512095, nu = 1.438652, m = 1,
                           fixed = "shapes"),
      constant = hzr_phase("constant")
    ),
    fit = TRUE
  ))
  der <- data.frame(cv2 = 2 * d$com_iv, op2 = 2 * d$opmos, mal2 = 2 * d$mal)
  expect_length(intersect(names(der), names(fv$data$frame)), 0L)
  set.seed(487)
  shuffled <- der[sample(nrow(der)), , drop = FALSE]
  sc <- list(early = NULL, constant = ~ cv2 + op2 + mal2)
  for (cr in c("score", "wald")) {
    n <- 0L
    withCallingHandlers(
      hzr_stepwise(fv, scope = sc, data = shuffled, direction = "forward",
                   criterion = cr, max_steps = 1L, trace = FALSE),
      hzr_score_rows_unverified = function(w) {
        n <<- n + 1L
        invokeRestart("muffleWarning")
      },
      warning = function(w) invokeRestart("muffleWarning")
    )
    expect_identical(n, 1L)
  }
  suppressWarnings(expect_warning(
    hzr_stepwise(fv, scope = sc, data = shuffled, direction = "forward",
                 criterion = "score", max_steps = 1L, trace = FALSE),
    "shares no column with the data frame stored with the fit",
    class = "hzr_score_rows_unverified"
  ))
})

test_that("duplicate rows in the shared columns do not vouch for order (#487)", {
  skip_on_cran() # two multiphase fits plus five screens
  # The frame given to hazard() holds only mal and inc_surg: 11 distinct
  # rows in 305. Rows shuffled within those groups leave every shared column
  # identical, while the derived candidates move with them.
  d <- ro_avc()
  phases <- list(
    early    = hzr_phase("cdf", t_half = 0.1512095, nu = 1.438652, m = 1,
                         fixed = "shapes"),
    constant = hzr_phase("constant")
  )
  small <- d[c("mal", "inc_surg")]
  fv <- suppressWarnings(hazard(time = d$int_dead, status = d$dead,
                                data = small, dist = "multiphase",
                                phases = phases, fit = TRUE))
  expect_identical(nrow(fv$data$frame), nrow(d))
  expect_gt(anyDuplicated(fv$data$frame), 0L)
  scr <- cbind(small, cv2 = 2 * d$com_iv, op2 = 2 * d$opmos)
  set.seed(487)
  key <- interaction(small$mal, small$inc_surg, drop = TRUE)
  perm <- seq_len(nrow(d))
  for (g in levels(key)) {
    p <- which(key == g)
    perm[p] <- p[sample.int(length(p))]
  }
  sh <- scr[perm, ]
  # Known positive: the shared columns are untouched, the candidates moved.
  expect_equal(sh[c("mal", "inc_surg")], small, ignore_attr = TRUE)
  expect_false(identical(sh$cv2, scr$cv2))
  sc <- list(early = NULL, constant = ~ cv2 + op2)
  for (cr in c("score", "wald")) {
    n <- 0L
    withCallingHandlers(
      hzr_stepwise(fv, scope = sc, data = sh, direction = "forward",
                   criterion = cr, max_steps = 1L, trace = FALSE),
      hzr_score_rows_unverified = function(w) {
        n <<- n + 1L
        invokeRestart("muffleWarning")
      },
      warning = function(w) invokeRestart("muffleWarning")
    )
    expect_identical(n, 1L)
  }
  suppressWarnings(expect_warning(
    hzr_stepwise(fv, scope = sc, data = sh, direction = "forward",
                 criterion = "score", max_steps = 1L, trace = FALSE),
    "have duplicate rows",
    class = "hzr_score_rows_unverified"
  ))

  # An unweighted formula fit: its refits rebuild everything from `data`, so
  # only the score test reads the stored rows by position. Under score the
  # duplicates send the check to the fit's own inputs: `tt` and `dead` are
  # all of them, both in order, so rows that could still swap are identical
  # in everything the fit reads, and it is verified (#515). Under Wald
  # order cannot matter.
  f4 <- data.frame(tt = ceiling(d$int_dead / 12), dead = d$dead,
                   mal = d$mal, inc_surg = d$inc_surg)
  ff <- suppressWarnings(hazard(survival::Surv(tt, dead) ~ 1, data = f4,
                                dist = "multiphase", phases = phases,
                                fit = TRUE))
  expect_null(ff$data$weights)
  expect_gt(anyDuplicated(ff$data$frame), 0L)
  f4x <- cbind(f4, cv2 = 2 * d$com_iv, op2 = 2 * d$opmos)
  expect_identical(ro_screen_w(ff, f4x, sc)$n_unverified, 0L)
  n <- 0L
  withCallingHandlers(
    hzr_stepwise(ff, scope = sc, data = f4x, direction = "forward",
                 criterion = "wald", max_steps = 1L, trace = FALSE),
    hzr_score_rows_unverified = function(w) {
      n <<- n + 1L
      invokeRestart("muffleWarning")
    },
    warning = function(w) invokeRestart("muffleWarning")
  )
  expect_identical(n, 0L)

  # With no duplicate rows (all of avc), an in-order screen runs unwarned.
  full <- suppressWarnings(hazard(time = d$int_dead, status = d$dead,
                                  data = d, dist = "multiphase",
                                  phases = phases, fit = TRUE))
  expect_identical(anyDuplicated(full$data$frame), 0L)
  r <- ro_screen_w(full, cbind(d, cv2 = 2 * d$com_iv, op2 = 2 * d$opmos), sc)
  expect_identical(r$sw$steps$variable, "op2")
  expect_identical(r$n_unverified, 0L)
})

test_that("a derived column does not stop the time-0 rows being trimmed (#487)", {
  # hzr_stepwise() trims the rows hazard() dropped at time 0 only when
  # `data` provably is the frame hazard() was given. Comparing whole frames
  # read a candidate added after the fit as a different frame, left the
  # rows in, and the screen then stopped on the row count.
  d <- ro_avc()
  d$int_dead[c(3L, 40L)] <- 0
  fit <- ro_weibull(d)
  expect_identical(fit$data$dropped_time_zero, 2L)
  d$cv2 <- 2 * d$com_iv
  expect_identical(
    ro_screen(fit, d, ~ cv2 + opmos + mal)$steps$variable, "cv2"
  )
  # A frame missing one of the fit's columns is not that frame: not trimmed,
  # so the row-count refusal still names the mismatch.
  expect_error(ro_screen(fit, d[, setdiff(names(d), "study")], ~ cv2 + opmos),
               "has 305 rows but the fitted model used 303")
})

test_that("the bootstrap select mode screens each replicate unrefused (#487)", {
  skip_on_cran() # a bootstrap of stepwise screens
  # hzr_bootstrap() refits the base on each resample and screens that same
  # resample, so its frames agree by construction and must not be refused.
  d <- ro_avc()
  fit <- ro_weibull(d)
  bs <- suppressWarnings(hzr_bootstrap(fit, n_boot = 3, seed = 1,
                                       scope = ~ com_iv + opmos + mal,
                                       criterion = "score"))
  expect_identical(bs$n_failed, 0L)
  expect_identical(bs$n_success, 3L)
  # com_iv enters every replicate, each at its own estimate: three screens
  # on three resamples, not one result repeated.
  hit <- bs$replicates$parameter == "com_iv"
  expect_equal(bs$replicates$replicate[hit], 1:3)
  expect_identical(length(unique(bs$replicates$estimate[hit])), 3L)
})
