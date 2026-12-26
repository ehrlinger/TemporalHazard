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
#' `t_half`, spaced evenly in log time from the first event time to a quarter
#' of the window, the three scales are a least-squares fit to the curve at its
#' event times. Every subset of the three terms is tried, and only fits with
#' no negative scale are kept. The fit with the smallest squared error is the
#' reading. `t_half` stops at a quarter of the window because further out a
#' slow S-curve is close enough to a straight line to pass a constant hazard
#' off as an early phase.
#'
#' The curve is read only while at least `tail_share` of the rows are still
#' at risk, because its tail rests on a few patients.
#'
#' Three flags say when the proposal does not fit the curve:
#'
#' * `no_early` is `TRUE` when the early scale is zero, or below
#'   `early_min_share` of the cumulative hazard at the end of the window, or when the
#'   S-curve fits only with `t_half` at the top of its range. There is then
#'   no early phase worth reading. Fit a single Weibull, or a late phase
#'   alone with every shape free, to see the hazard's shape.
#' * `late_rising` is `TRUE` when, by the end of the window, the bend adds
#'   at least as much cumulative hazard as the constant phase does
#'   (`mu_c * t` at the end of the window, without the edge's intercept,
#'   which belongs to the early phase), and it removes at least half of the
#'   squared error left without it. A late
#'   phase is likely; consider adding a `"g3"` phase with a small scale.
#'   The bend is a quadratic and a real late phase need not be, so when this
#'   flag is set the constant scale can read low, by a factor of two or more
#'   in simulation. The early reading holds up better.
#' * `constant_low` is `TRUE` when the bend adds at least a quarter as much
#'   cumulative hazard by the end of the window as the constant phase does
#'   (`bend_share >= 0.25`), with or without `late_rising`. The edge's slope
#'   is the rate at the start of the window, and a bend that size pulls it
#'   below the rate an early-plus-constant fit finds. When `late_rising` is
#'   `FALSE`, `mu_constant_mean`, the constant rate that carries the same
#'   cumulative hazard as line and bend together by the end of the window
#'   (`mu_c + b * t_end`), is the better guide if there is no late phase.
#'   On simulated early-plus-constant data with no late phase, the flag
#'   fires on about one draw in five at n = 300 to 500, and on those draws
#'   the edge's slope usually reads low and `mu_constant_mean` usually reads
#'   closer to the truth. A late phase too weak to set `late_rising` inflates
#'   the mean too: in simulation it read about 25% to 75% high, more with a
#'   stronger late phase, where the edge's slope read at most 20% low.
#'   When `late_rising` is also `TRUE`, do not use `mu_constant_mean`: it
#'   carries the late phase's hazard too and reads high (about twice the
#'   true constant rate in simulation). Add a late phase instead, and start
#'   the constant phase no higher than the edge's slope.
#'
#' When `phases` and `theta` are `NULL`, `reason` says why: no early phase,
#' or a straight edge with no positive slope. The latter happens when times
#' are coarse (early deaths recorded at time 0, say) or the read window is
#' short.
#'
#' The Nelson estimator needs exact event times, so interval- and
#' left-censored rows (status `2` and `-1`) are refused.
#'
#' @param time Numeric vector of follow-up times, or a [survival::Surv()]
#'   object, in which case `status` is left out.
#' @param status Numeric or logical vector of status codes: `1` for an event
#'   and `0` for a right-censored row.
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
#'     \item{`bend_share`}{The bend's cumulative hazard at the end of the
#'       window as a share of the constant phase's, `b * t_end / mu_c`; `NA`
#'       without a constant phase.}
#'     \item{`mu_constant_mean`}{`mu_c + b * t_end`, the mean rate of line
#'       and bend over the window; `NA` without a constant phase.}
#'     \item{`no_early`, `late_rising`, `constant_low`}{Logical flags; see
#'       Details.}
#'     \item{`phases`}{A named list, `early` and `constant`, of
#'       [hzr_phase()] objects, or `NULL`.}
#'     \item{`theta`}{Named starting vector for those phases, on the scale
#'       [hazard()] estimates on, or `NULL` with `phases`. Pass both:
#'       `phases` alone starts the scales from defaults.}
#'     \item{`reason`}{Why `phases` is `NULL`, or `NA`.}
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
hzr_cumhaz_starts <- function(time, status, tail_share = 0.1,
                              early_min_share = 0.05) {
  if (inherits(time, "Surv")) {
    if (!missing(status)) {
      stop("Give either a Surv object as 'time', or 'time' and 'status'; ",
           "not both.", call. = FALSE)
    }
    if (!attr(time, "type") %in% c("right", "left", "interval")) {
      stop("hzr_cumhaz_starts() reads right-censored data; a Surv object ",
           "of type '", attr(time, "type"), "' (entry times) is not read.",
           call. = FALSE)
    }
    resp <- .hzr_surv_response(time)
    time <- resp$time
    status <- resp$status
  }
  if (is.logical(status)) status <- as.numeric(status)
  if (!is.numeric(time) || !is.numeric(status)) {
    stop("'time' and 'status' must be numeric vectors.", call. = FALSE)
  }
  if (length(time) != length(status)) {
    stop("'time' and 'status' must have the same length.", call. = FALSE)
  }
  if (anyNA(time) || anyNA(status)) {
    stop("'time' and 'status' must have no missing values.", call. = FALSE)
  }
  if (any(!is.finite(time)) || any(time < 0)) {
    stop("'time' must be finite and not negative.", call. = FALSE)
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

  nel <- hzr_nelson(time, status)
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
  t_end <- tt[n]
  # An early phase is early: t_half is tried only up to a quarter of the
  # window. Further out, a slow S-curve is close enough to a straight line
  # to pass a constant hazard off as an early phase.
  trial_t_half <- exp(seq(log(t_first), log(t_end / 4), length.out = 120L))
  fit_scales <- function(th, use) {
    g <- if (is.na(th)) 0 else hzr_decompos(tt, t_half = th, nu = 1, m = 1)$G
    X <- cbind(g, tt, tt^2)
    f <- stats::lm.fit(X[, use, drop = FALSE], hh)
    cf <- f$coefficients
    if (anyNA(cf) || any(cf < 0)) return(NULL)
    full <- numeric(3)
    full[use] <- cf
    list(sse = sum(f$residuals^2), t_half = th, coef = full)
  }
  best_over_t_half <- function(subsets) {
    best <- list(sse = Inf, t_half = NA_real_, coef = c(0, 0, 0))
    for (use in subsets) {
      # A fit without the S-curve does not depend on t_half.
      for (th in if (use[1L]) trial_t_half else NA_real_) {
        r <- fit_scales(th, use)
        if (!is.null(r) && r$sse < best$sse) best <- r
      }
    }
    best
  }
  # Every subset of the three terms that keeps the scales non-negative;
  # those without the S-curve are the reading with no early phase.
  all_subsets <- list(c(TRUE, TRUE, TRUE), c(TRUE, TRUE, FALSE),
                      c(TRUE, FALSE, TRUE), c(TRUE, FALSE, FALSE),
                      c(FALSE, TRUE, TRUE), c(FALSE, TRUE, FALSE),
                      c(FALSE, FALSE, TRUE))
  best <- best_over_t_half(all_subsets)
  intercept <- best$coef[1L]
  slope <- best$coef[2L]
  bend <- best$coef[3L]

  # Rising: the bend must earn its place. By the end of the window it adds
  # at least as much cumulative hazard as the constant phase does
  # (mu_c * t_end; the edge's intercept is the early phase and is left out),
  # and it takes away at least half of the squared error left without it.
  late_rising <- FALSE
  if (bend > 0) {
    no_bend <- best_over_t_half(all_subsets[!vapply(all_subsets, `[`,
                                                     logical(1), 3L)])
    late_rising <- bend * t_end^2 >= slope * t_end &&
      best$sse <= 0.5 * no_bend$sse
  }

  # No early phase: the S-curve carries nothing, or almost nothing, or it only
  # fits by running t_half to the top of its range, which is a line in
  # disguise. A zero scale is no phase whatever early_min_share says, so
  # early_min_share = 0 cannot let one through; "zero" is relative to the
  # curve's height, so a scale of rounding noise (1e-16 on an exactly
  # linear curve) is zero too.
  at_top <- isTRUE(best$t_half >= trial_t_half[114L])
  zero_scale <- sqrt(.Machine$double.eps) * hh[n]
  no_early <- intercept <= zero_scale ||
    intercept < early_min_share * hh[n] || at_top
  mu_constant <- if (slope > 0) slope else NA_real_
  mu_early <- if (no_early) NA_real_ else intercept
  t_half <- if (no_early) NA_real_ else best$t_half

  phases <- NULL
  theta <- NULL
  reason <- if (no_early) {
    "no early phase: the S-curve carries almost nothing, or fits only as a line"
  } else if (is.na(mu_constant)) {
    "no constant phase: the straight edge has no positive slope"
  } else if (is.na(t_half)) {
    "the early phase could not be read"
  } else {
    NA_character_
  }
  if (is.na(reason)) {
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

  # The edge's slope is the rate where the window starts. A bend pulls it
  # below the rate a two-phase fit finds (#845), so report the bend's share
  # and the mean rate of line and bend over the window, and flag a share of
  # a quarter or more.
  bend_share <- if (is.na(mu_constant)) NA_real_ else bend * t_end / mu_constant
  mu_constant_mean <- if (is.na(mu_constant)) NA_real_ else
    mu_constant + bend * t_end
  constant_low <- isTRUE(bend_share >= 0.25)

  structure(
    list(
      starts = c(mu_early = mu_early, t_half = t_half,
                 mu_constant = mu_constant),
      bend = bend,
      bend_share = bend_share,
      mu_constant_mean = mu_constant_mean,
      no_early = no_early,
      late_rising = late_rising,
      constant_low = constant_low,
      phases = phases,
      theta = theta,
      reason = reason,
      curve = data.frame(
        time = tt, cumhaz = hh, line = intercept + slope * tt,
        fitted = slope * tt + bend * tt^2 +
          if (is.na(best$t_half)) 0 else
            intercept * hzr_decompos(tt, best$t_half, 1, 1)$G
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
  # Each note is one sentence, wrapped to the console width here rather than
  # broken by hand, so a narrower width cannot leave a stray fragment.
  note <- function(...) {
    cat(strwrap(paste0(...), width = getOption("width"), indent = 2L,
                exdent = 4L), sep = "\n")
  }
  cat("Starting values read off the cumulative hazard\n")
  cat("  early mu    (edge intercept): ",
      format(x$starts[["mu_early"]], digits = digits), "\n", sep = "")
  cat("  early t_half                : ",
      format(x$starts[["t_half"]], digits = digits), "\n", sep = "")
  cat("  constant mu (edge slope)    : ",
      format(x$starts[["mu_constant"]], digits = digits), "\n", sep = "")
  if (isTRUE(x$no_early)) {
    note("No early phase: the edge meets the axis near zero.")
  }
  if (isTRUE(x$late_rising)) {
    note("Late rate still rising: consider a late phase.")
  }
  if (isTRUE(x$constant_low)) {
    low <- paste0("Constant mu may read low: the bend adds ",
                  format(round(100 * x$bend_share)),
                  "% as much hazard as the edge's slope")
    if (isTRUE(x$late_rising)) {
      # The mean rate also carries the late phase's hazard, so it reads
      # high; it is no guide to the constant phase here.
      note(low, ". The mean rate over the window includes the late rise, ",
           "so it is no guide to the constant phase: add a late phase ",
           "instead.")
    } else {
      note(low, "; the mean rate over the window is ",
           format(x$mu_constant_mean, digits = digits),
           ", a better guide only if there is no late phase.")
    }
  }
  if (is.null(x$phases)) {
    note("No early + constant starts proposed: ", x$reason, ".")
  }
  invisible(x)
}
