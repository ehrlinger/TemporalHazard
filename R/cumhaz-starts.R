# cumhaz-starts.R -- starting values read off the cumulative hazard
#
# The PROC HAZARD "systematic method" reads a two-phase model's starts
# off the nonparametric cumulative hazard before any fit:
#
#   MUE   (early scale)   where a straight edge laid along the later,
#                         roughly linear part of the curve meets the
#                         vertical axis;
#   THALF (early t_half)  the time at which the early part reaches MUE / 2;
#   MUC   (constant)      the slope of that straight edge.
#
# hzr_cumhaz_starts() makes that reading a least-squares fit to the Nelson
# estimate, so it is the same every time. Two simpler rules were tried and
# dropped: a broken line on an even time grid missed CABGKUL's small early
# phase, and the same on a log-time grid read AVC's early rise as the
# straight edge. It only proposes starts: it never fits a model.

#' Read multiphase starting values off the cumulative hazard
#'
#' @description
#' Reads starting values for an early-plus-constant multiphase model off the
#' Nelson cumulative hazard, as the PROC HAZARD fitting procedure reads them
#' by eye: the early phase's scale where a straight edge along the later
#' part of the curve meets the vertical axis, the constant phase's scale from
#' that edge's slope, and the early `t_half` where the early part of the
#' curve reaches half its scale.
#'
#' The result is a proposal, not an estimate. Pass its `phases` and `theta`
#' to [hazard()] as a starting point, and read the flags before you do.
#'
#' @details
#' An early `"cdf"` phase with `nu = 1` and `m = 1` has a cumulative hazard
#' `mu_e * G(t)` that rises to `mu_e` and reaches half of it at `t_half`.
#' Added to a constant phase of rate `mu_c`, the total settles onto the
#' straight line `mu_e + mu_c * t` once the early phase has run its course.
#' So the curve is read as
#'
#' `H(t) = mu_e * G(t; t_half) + mu_c * t + b * t^2`,
#'
#' where the last term is a bend that takes up a late phase still rising, so
#' that it does not tilt the straight edge. For each of 120 trial values of
#' `t_half`, spaced evenly in log time from the first event time to half the
#' last, the three scales are a least-squares fit to the curve at its event
#' times, kept non-negative by dropping the line or the bend when either
#' would be negative. The trial with the smallest squared error is the
#' reading.
#'
#' The curve is read only while at least `tail_share` of the rows are still
#' at risk, because its tail rests on a few patients.
#'
#' Two flags say when the proposal does not fit the curve:
#'
#' * `no_early` is `TRUE` when the early scale is below `early_min_share`
#'   of the cumulative hazard at the end of the window. There is then no
#'   early phase worth reading, and `phases` and `theta` are `NULL`. Fit a
#'   single Weibull, or a late phase alone with every shape free, to see the
#'   hazard's shape.
#' * `late_rising` is `TRUE` when, by the end of the window, the bend adds
#'   more than half as much cumulative hazard as the straight edge does. A
#'   late phase is likely; consider adding a `"g3"` phase with a small scale.
#'
#' The Nelson estimator needs exact event times, so interval- and
#' left-censored rows (status `2` and `-1`) are refused.
#'
#' @param time Numeric vector of follow-up times.
#' @param status Numeric vector of status codes: `1` for an event and `0` for
#'   a right-censored row.
#' @param weight Optional numeric vector of case weights, passed to
#'   [hzr_nelson()].
#' @param tail_share Event times after fewer than this share of the rows
#'   remain at risk are not read. Default 0.1, so the last tenth of the
#'   risk set, where the curve rests on a few patients, is ignored.
#' @param early_min_share Smallest early scale, as a share of the cumulative
#'   hazard at the end of the window, that counts as an early phase.
#'   Default 0.05.
#'
#' @return An object of class `hzr_cumhaz_starts`, a list with:
#'   \describe{
#'     \item{`starts`}{Named numeric vector: `mu_early`, `t_half` and
#'       `mu_constant` on the natural scale. An entry the curve does not
#'       support is `NA`.}
#'     \item{`bend`}{The coefficient `b` of the `t^2` term.}
#'     \item{`no_early`, `late_rising`}{Logical flags; see Details.}
#'     \item{`phases`}{A named list, `early` and `constant`, of
#'       [hzr_phase()] objects, or `NULL` when `no_early` is `TRUE`.}
#'     \item{`theta`}{Named starting vector for those phases, on the scale
#'       [hazard()] estimates on, or `NULL` with `phases`.}
#'     \item{`curve`}{Data frame of the event times read (`time`), the
#'       Nelson `cumhaz`, the straight edge `line` (`mu_e + mu_c * t`) and
#'       the whole reading `fitted`, for plotting.}
#'   }
#'
#' @seealso [hzr_nelson()] for the curve, [hzr_phase()] and [hazard()] for
#'   the fit, and `vignette("fitting-hazard-models")` for reading starting
#'   values by eye.
#'
#' @examples
#' data(avc)
#' avc <- na.omit(avc)
#' st <- hzr_cumhaz_starts(avc$int_dead, avc$dead)
#' st
#'
#' \donttest{
#' fit <- hazard(
#'   survival::Surv(int_dead, dead) ~ 1, data = avc,
#'   dist = "multiphase", phases = st$phases, theta = st$theta,
#'   fit = TRUE
#' )
#' fit
#' }
#' @export
hzr_cumhaz_starts <- function(time, status, weight = NULL, tail_share = 0.1,
                              early_min_share = 0.05) {
  if (!is.numeric(time) || !is.numeric(status)) {
    stop("'time' and 'status' must be numeric vectors.", call. = FALSE)
  }
  if (length(time) != length(status)) {
    stop("'time' and 'status' must have the same length.", call. = FALSE)
  }
  if (any(status %in% c(-1, 2))) {
    stop(structure(
      class = c("hzr_cumhaz_starts_censoring", "error", "condition"),
      list(message = paste0(
        "hzr_cumhaz_starts() reads the Nelson cumulative hazard, which needs ",
        "exact event times; 'status' has left- (-1) or interval-censored (2) ",
        "rows."
      ), call = NULL)
    ))
  }
  if (!all(status %in% c(0, 1))) {
    stop("'status' must be coded 0 (censored) or 1 (event).", call. = FALSE)
  }
  stopifnot(
    "tail_share must be a number in [0, 1)" =
      is.numeric(tail_share) && length(tail_share) == 1L &&
      tail_share >= 0 && tail_share < 1,
    "early_min_share must be a number in [0, 1)" =
      is.numeric(early_min_share) && length(early_min_share) == 1L &&
      early_min_share >= 0 && early_min_share < 1
  )

  nel <- hzr_nelson(time, status, weight = weight)
  # The tail of the curve rests on a handful of patients and is not read
  # (the notes: the KM tail underestimates). Keep event times while at
  # least tail_share of the rows are still at risk.
  keep <- nel$n_risk >= tail_share * length(time)
  tt <- nel$time[keep]
  hh <- nel$cumhaz[keep]
  n <- length(tt)
  if (n < 4L || sum(tt > 0) < 2L || tt[n] <= 0) {
    stop("hzr_cumhaz_starts() needs at least 4 event times before fewer ",
         "than tail_share of the rows remain at risk; the data have ", n,
         ".", call. = FALSE)
  }

  # Profile least squares. With the early shapes at nu = 1 and m = 1, the
  # curve is read as mu_e * G(t; t_half) + mu_c * t + b * t^2: the early
  # phase's own S-curve, the straight edge, and a bend for a late phase that
  # is still rising. For each trial t_half the three scales are linear, so
  # each is a least-squares fit; every scale is kept non-negative by trying
  # the fits without the line or the bend.
  t_first <- min(tt[tt > 0])
  trial_t_half <- exp(seq(log(t_first), log(tt[n] / 2), length.out = 120L))
  subsets <- list(c(TRUE, TRUE, TRUE), c(TRUE, TRUE, FALSE),
                  c(TRUE, FALSE, TRUE), c(TRUE, FALSE, FALSE))
  best <- list(sse = Inf)
  for (th in trial_t_half) {
    X <- cbind(hzr_decompos(tt, t_half = th, nu = 1, m = 1)$G, tt, tt^2)
    for (use in subsets) {
      f <- stats::lm.fit(X[, use, drop = FALSE], hh)
      cf <- f$coefficients
      if (anyNA(cf) || any(cf < 0)) next
      sse <- sum(f$residuals^2)
      if (sse < best$sse) {
        full <- numeric(3)
        full[use] <- cf
        best <- list(sse = sse, t_half = th, coef = full)
      }
    }
  }
  if (!is.finite(best$sse)) {
    best <- list(t_half = NA_real_, coef = c(0, 0, 0))
  }
  intercept <- best$coef[1L]
  slope <- best$coef[2L]
  bend <- best$coef[3L]
  t_end <- tt[n]
  # Rising: by the end of the window the bend adds more than half as much
  # cumulative hazard as the straight edge does.
  late_rising <- bend > 0 && bend * t_end^2 > 0.5 * slope * t_end

  no_early <- intercept < early_min_share * hh[n]
  mu_constant <- if (slope > 0) slope else NA_real_
  mu_early <- if (no_early) NA_real_ else intercept
  t_half <- if (no_early) NA_real_ else best$t_half

  phases <- NULL
  theta <- NULL
  if (!no_early && !is.na(mu_constant) && !is.na(t_half)) {
    phases <- list(
      early = hzr_phase("cdf", t_half = t_half, nu = 1, m = 1),
      constant = hzr_phase("constant")
    )
    theta <- c(
      early.log_mu = log(mu_early), early.log_t_half = log(t_half),
      early.nu = 1, early.m = 1,
      constant.log_mu = log(mu_constant)
    )
  }

  structure(
    list(
      starts = c(mu_early = mu_early, t_half = t_half,
                 mu_constant = mu_constant),
      bend = bend,
      no_early = no_early,
      late_rising = late_rising,
      phases = phases,
      theta = theta,
      curve = data.frame(
        time = tt, cumhaz = hh, line = intercept + slope * tt,
        fitted = if (is.na(best$t_half)) NA_real_ else
          intercept * hzr_decompos(tt, best$t_half, 1, 1)$G +
          slope * tt + bend * tt^2
      )
    ),
    class = "hzr_cumhaz_starts"
  )
}

#' @rdname hzr_cumhaz_starts
#' @param x An `hzr_cumhaz_starts` object.
#' @param digits Significant digits to print.
#' @param ... Ignored.
#' @export
print.hzr_cumhaz_starts <- function(x, digits = 4, ...) {
  cat("Starting values read off the cumulative hazard\n")
  cat("  early mu    (edge intercept): ",
      format(x$starts[["mu_early"]], digits = digits), "\n", sep = "")
  cat("  early t_half                : ",
      format(x$starts[["t_half"]], digits = digits), "\n", sep = "")
  cat("  constant mu (edge slope)    : ",
      format(x$starts[["mu_constant"]], digits = digits), "\n", sep = "")
  if (isTRUE(x$no_early)) {
    cat("  No early phase: the edge meets the axis near zero.\n")
  }
  if (isTRUE(x$late_rising)) {
    cat("  Late rate still rising: consider a late phase.\n")
  }
  if (is.null(x$phases)) {
    cat("  No early + constant starts proposed.\n")
  }
  invisible(x)
}
