# diagnostics.R -- Model validation and goodness-of-fit utilities
#
# Implements SAS HAZARD macro equivalents for calibration and validation.

#' @importFrom stats predict
NULL

#' Decile-of-risk calibration
#'
#' Partition observations into groups (default 10) by predicted risk and
#' compare observed vs. expected event counts in each group.  Good
#' calibration means the two track each other across the risk spectrum.
#'
#' This reproduces the SAS `deciles.hazard.sas` macro. **All** subjects are
#' ranked by predicted survival at the horizon `time` and split into equal-sized
#' risk groups. Within each group the **expected** event count is the sum of
#' each subject's predicted cumulative hazard at its *own* follow-up time, and
#' the **observed** count is its number of events; under conservation of events
#' the group totals sum to the total observed events. A subject with an entry
#' time (`time_lower` on a left-truncated fit) is at risk only after it, so it
#' contributes its cumulative hazard at exit minus its value at entry. For a
#' weighted fit both counts carry the case weights, since such a fit conserves
#' weighted events. Both follow [hzr_gof()]. The horizon therefore only
#' stratifies subjects into risk groups; it does not restrict or exclude any
#' subject, and the expected/observed totals are independent of it.
#'
#' A multiphase fit that dropped the rows where a phase covariate was missing
#' is refused with an error, as [hzr_gof()] refuses it: its design matrices
#' hold fewer rows than there are subjects, so no subject's predicted
#' cumulative hazard can be formed. Refit it on complete cases.
#'
#' @param object A fitted `hazard` object (with `fit = TRUE`).
#' @param time Numeric scalar: the horizon at which predicted survival is used
#'   to **rank subjects into risk groups** (e.g. `time = 12` ranks by 12-month
#'   predicted survival). It does not restrict the event/expected counts, which
#'   are accumulated over each subject's full follow-up.
#' @param groups Integer: number of risk groups (default 10 for deciles).
#' @param status Optional numeric vector of event indicators (1 = event,
#'   0 = censored).
#'   If `NULL` (default), extracted from the fitted object's stored data.
#'   For a fit with `event_weights`, a `status` that makes an event of a row
#'   the fit stored as censored is refused: that row's event weight is a
#'   placeholder, not an event size. So is one that leaves no event with a
#'   positive event weight, which leaves the test no variance to use.
#' @param event_time Optional numeric vector of observed event/censoring
#'   times.  If `NULL` (default), extracted from the fitted object. On a
#'   left-truncated row each must exceed the row's entry time, or the call
#'   stops.
#'
#' @return A data frame with one row per risk group and columns:
#' \describe{
#'   \item{group}{Integer group label (1 = lowest risk, ranked by predicted
#'     survival at \code{time}).}
#'   \item{n}{Number of observations in the group.}
#'   \item{events}{Observed event count in the group (all events over
#'     follow-up), weighted by the case weights for a weighted fit.}
#'   \item{expected}{Expected event count: the sum of each subject's predicted
#'     cumulative hazard at its own follow-up time, minus its value at its entry
#'     time when it has one, weighted by the case weights for a weighted
#'     fit.}
#'   \item{observed_rate}{Observed event rate (events / n; for a weighted
#'     fit, events per unit of case weight).}
#'   \item{expected_rate}{Expected event rate (expected / n; for a weighted
#'     fit, per unit of case weight).}
#'   \item{chi_sq}{Chi-square contribution: (events - expected)^2 /
#'     expected. For a weighted fit the denominator is the Poisson variance
#'     of the weighted count, the sum of each subject's squared weight times
#'     its cumulative hazard, so the statistic does not change when every
#'     weight is multiplied by the same constant. With `event_weights`
#'     (see [hazard()]) the weighted count is compound Poisson, and that
#'     variance is multiplied by \eqn{\phi = \sum w e^2 d / \sum w e d}
#'     over the event rows (\eqn{e} the event weight, \eqn{d} the event
#'     indicator), so the statistic does not depend on the event weights'
#'     units either. One \eqn{\phi} serves every group: the test assumes
#'     event size is unrelated to risk group. When it is related, the test
#'     can err either way: it rejects a correct model too seldom if larger
#'     events go with higher risk, and too often if they go with lower risk.}
#'   \item{p_value}{Upper-tail p-value from the chi-square test for
#'     this group (1 df).}
#'   \item{mean_survival}{Mean predicted survival probability at the horizon
#'     in the group.}
#'   \item{mean_cumhaz}{Mean predicted cumulative hazard at follow-up in the
#'     group: unweighted, and without the entry-time correction, so for a
#'     left-truncated or weighted fit it is not `expected / n`.}
#' }
#'
#' An attribute `"overall"` is attached with the overall chi-square
#' statistic, degrees of freedom, and p-value. Its `total_events` is the
#' weighted event total, a double even for an unweighted fit, where it is a
#' whole number.
#'
#' @examples
#' data(avc)
#' avc <- na.omit(avc)
#' fit <- hazard(
#'   survival::Surv(int_dead, dead) ~ age + mal,
#'   data  = avc,
#'   dist  = "weibull",
#'   theta = c(mu = 0.01, nu = 0.5, beta_age = 0, beta_mal = 0),
#'   fit   = TRUE
#' )
#' cal <- hzr_deciles(fit, time = 120)
#' print(cal)
#'
#' @seealso [predict.hazard()] for the prediction types used internally.
#' @export
hzr_deciles <- function(object, time, groups = 10L,
                        status = NULL, event_time = NULL) {
  .hzr_infeasible_once(.hzr_deciles_body(object, time, groups,
                                         status, event_time))
}

.hzr_deciles_body <- function(object, time, groups, status, event_time) {
  if (!inherits(object, "hazard")) {
    stop("'object' must be a fitted hazard object.", call. = FALSE)
  }

  if (is.null(object$fit$theta) ||
      (is.logical(object$fit$converged) && is.na(object$fit$converged))) {
    stop("'object' has no fitted parameters. Refit with fit = TRUE.",
         call. = FALSE)
  }
  if (!is.numeric(time) || length(time) != 1L || time <= 0) {
    stop("'time' must be a single positive number.", call. = FALSE)
  }
  groups <- as.integer(groups)
  if (groups < 2L) {
    stop("'groups' must be at least 2.", call. = FALSE)
  }


  # --- Extract observed data ------------------------------------------------
  if (is.null(status)) {
    status <- object$data$status
  }
  if (is.null(event_time)) {
    event_time <- object$data$time
  }
  n_obs <- length(status)
  if (length(event_time) != n_obs) {
    stop("'status' and 'event_time' must have the same length.",
         call. = FALSE)
  }
  if (any(!is.finite(event_time)) || any(event_time < 0)) {
    stop("'event_time' must be finite and non-negative.", call. = FALSE)
  }
  if (any(!is.finite(status)) || any(!status %in% c(0, 1))) {
    stop("'status' must be coded as 0/1 with finite values.", call. = FALSE)
  }

  n_model <- length(object$data$time)
  if (n_obs != n_model) {
    stop("'status'/'event_time' lengths must match the fitted data length (",
         n_model, ").", call. = FALSE)
  }
  # A stored right-censored row's event weight is a placeholder, not the
  # size of an event (#840), so it cannot be read as one.
  ew_stored <- object$data$event_weights
  if (!is.null(ew_stored)) {
    recoded <- which(status == 1 & object$data$status == 0)
    if (length(recoded)) {
      stop("'status' makes an event of ", length(recoded), " row(s) the ",
           "fit stored as censored, and the fit has 'event_weights', whose ",
           "value on a censored row is not an event size. Refit with the ",
           "event status and weights you mean to test.", call. = FALSE)
    }
  }
  # A left-truncated row's expected count is H(event_time) - H(entry), so an
  # event_time at or below entry has no defined count (#656). A row is
  # truncated as the likelihood reads it, by its stored exit time, so a
  # time_lower equal to that time is no entry.
  entry <- object$data$time_lower
  if (!is.null(entry)) {
    early <- which(entry > 0 & entry < object$data$time &
                     object$data$status %in% c(0, 1) & event_time <= entry)
    if (length(early) > 0) {
      stop("'event_time' must exceed the entry time on left-truncated rows; ",
           length(early), " row(s) do not, the first being row ", early[1],
           " (event_time ", format(event_time[early[1]]), ", entry ",
           format(entry[early[1]]), ").", call. = FALSE)
    }
  }

  .hzr_refuse_short_phase_design(object, "hzr_deciles()")

  # --- Per-observation predicted cumulative hazard --------------------------
  # SAS %DECILES method (Blackstone/Naftel HAZARD): the "expected events" in a
  # group are the sum of predicted cumulative hazard at each subject's OWN
  # follow-up time, so the total expected equals the observed event count under
  # conservation of events.  Risk grouping is by predicted survival at the
  # calibration horizon `time`; the horizon only stratifies subjects into risk
  # groups -- it does not restrict the event or expected counts, and all
  # subjects are included.
  cumhaz_at <- function(times, horizon = FALSE) {
    if (identical(object$spec$dist, "multiphase")) {
      # predict() without newdata evaluates the stored per-phase designs at
      # the stored times, so hand it `times`. With time_windows, a phase that
      # took the global x stores it expanded at each subject's EXIT time;
      # read at the horizon, that applied the exit window's coefficient to
      # the horizon (#629). For the horizon, expand data$x at `times`
      # instead, as hzr_gof() does, deciding which phases inherit by the same
      # helper. A caller's `event_time` is expanded the same way: keeping
      # the exit-time design charged a row whose event_time fell in another
      # window that window's coefficient. Only the stored exit times keep the
      # stored design, the one the likelihood and .hzr_cumhaz_at_entry() use.
      at <- object
      at$data$time <- times
      if (!is.null(object$spec$time_windows) &&
            (horizon || .hzr_times_moved(object, times))) {
        at$fit$x_list <- .hzr_windowed_x_list(object, times)
      }
      stats::predict(at, type = "cumulative_hazard")
    } else if (!is.null(object$data$x) && ncol(object$data$x) > 0) {
      nd <- as.data.frame(object$data$x)
      nd$time <- times
      # Fitted design rows: take them as they are, never rebuild (#272).
      attr(nd, "hzr_design_columns") <- TRUE
      stats::predict(object, newdata = nd, type = "cumulative_hazard")
    } else {
      stats::predict(object, newdata = data.frame(time = times),
                     type = "cumulative_hazard")
    }
  }

  cumhaz_fu    <- cumhaz_at(event_time)        # H at each subject's exit
  cumhaz_hor   <- cumhaz_at(rep(time, n_obs),  # risk grouping at the horizon
                            horizon = TRUE)
  survival_hor <- exp(-cumhaz_hor)
  # A left-truncated subject is at risk only from its entry time, and a
  # weighted fit conserves weighted events, sum(w * H) = sum(w * d). Both
  # tallies follow hzr_gof(), or a correctly specified fit read as
  # miscalibrated here (#491).
  weights <- object$data$weights
  if (is.null(weights)) weights <- rep(1, n_obs)
  dcumhaz    <- cumhaz_fu - .hzr_cumhaz_at_entry(object, event_time)
  # Event weights (#840) weight the observed events only, as the fit's
  # Conservation of Events does: sum(w * H) = sum(w * ew * d).
  w_event <- if (is.null(object$data$event_weights)) {
    weights
  } else {
    weights * object$data$event_weights
  }
  expected_i <- weights * dcumhaz
  observed   <- w_event * as.numeric(status == 1)
  # The chi-square divides by the Poisson variance of the weighted count,
  # sum(w^2 * dH), not by E: (O - E)^2 / E grows with the weights' scale, so
  # rescaling them would move the p-value without changing the fit. With unit
  # weights the two are the same. Under event weights the count is
  # compound Poisson: events of magnitude ew arrive at rate dH / ew, so the
  # variance is w^2 * dH * E[ew^2] / E[ew]. A right-censored row's event
  # weight has no meaning (the translator writes 1 there), so the ratio is
  # estimated once from the event rows, phi = sum(w ew^2 d) / sum(w ew d),
  # assuming event sizes do not depend on the decile. phi is 1 without event
  # weights, and scales with them, so the chi-square is free of their units
  # (#840).
  phi_of <- function(rows) {
    if (is.null(object$data$event_weights)) return(1)
    ew <- object$data$event_weights
    r <- rows[status[rows] == 1]
    p <- sum((weights * ew^2)[r]) / sum((weights * ew)[r])
    if (isTRUE(is.finite(p) && p > 0)) p else NA_real_
  }
  # One phi for all groups. A phi per group (from that group's events) was
  # tried and rejected by simulation (#853): with about 20 events a group
  # its noise over-rejected a correct model, 6.3% and 11.7% at the 5% level
  # (sizes independent of, and rising with, a covariate), where one phi gave
  # 4.3% and 0.3%. So the test assumes event size is unrelated to the risk
  # group. When it is not, the test can err either way: in simulation it
  # rejected a correct model 0.3% of the time with sizes rising with risk, and
  # 7.7% with sizes falling steeply (13% in the three lowest-risk groups).
  phi_all <- phi_of(seq_len(n_obs))
  if (is.na(phi_all)) {
    # Every group's chi-square would be NA and the overall one an empty sum, 0.
    stop("'status' leaves no event with a positive event weight, so the ",
         "variance of the event-weighted count cannot be estimated and there ",
         "is no chi-square to report.", call. = FALSE)
  }
  variance_i <- weights^2 * dcumhaz * phi_all
  n_included   <- n_obs
  n_excluded   <- 0L

  if (groups > n_obs) {
    stop("'groups' must be <= number of observations (", n_obs, ").",
         call. = FALSE)
  }

  # --- Rank into equal-sized groups by predicted risk at the horizon --------
  # Rank by cumulative hazard at the horizon, ascending, so group 1 = lowest
  # risk (highest predicted survival).  This is the same partition SAS PROC
  # RANK GROUPS= produces on predicted survival, with the opposite label order
  # (SAS _DECILE_ 0 = highest risk).  Equal-count bins via PROC RANK's floor
  # rule.  Ties are broken by order of appearance ("first") so that an
  # intercept-only model (all predictions identical) still yields equal-sized
  # groups rather than collapsing into one; for models with distinct
  # predictions the tie rule is irrelevant.
  ranks <- rank(cumhaz_hor, ties.method = "first")
  group <- as.integer(floor(groups * (ranks - 1) / n_obs)) + 1L
  group[group > groups] <- groups

  # --- Aggregate by group ---------------------------------------------------
  result <- data.frame(
    group = seq_len(groups),
    n = integer(groups),
    events = numeric(groups),
    expected = numeric(groups),
    observed_rate = numeric(groups),
    expected_rate = numeric(groups),
    chi_sq = numeric(groups),
    p_value = numeric(groups),
    mean_survival = numeric(groups),
    mean_cumhaz = numeric(groups)
  )

  for (g in seq_len(groups)) {
    idx <- which(group == g)
    ng <- length(idx)
    obs_events <- sum(observed[idx])
    exp_events <- sum(expected_i[idx])
    var_events <- sum(variance_i[idx])
    # Rates per unit of weight, so they do not scale with the weights either;
    # with unit weights this is the head count.
    wg <- sum(weights[idx])

    result$n[g] <- ng
    result$events[g] <- obs_events
    result$expected[g] <- exp_events
    result$observed_rate[g] <- if (wg > 0) obs_events / wg else NA_real_
    result$expected_rate[g] <- if (wg > 0) exp_events / wg else NA_real_
    result$mean_survival[g] <- if (ng > 0) mean(survival_hor[idx]) else NA_real_
    result$mean_cumhaz[g] <- if (ng > 0) mean(cumhaz_fu[idx]) else NA_real_

    # Per-group chi-square: (O - E)^2 / V, V = E for unit weights
    if (exp_events > 0) {
      result$chi_sq[g] <- (obs_events - exp_events)^2 / var_events
      # Upper-tail p-value from chi-square with 1 df
      result$p_value[g] <- stats::pchisq(result$chi_sq[g], df = 1,
                                          lower.tail = FALSE)
    } else {
      result$chi_sq[g] <- NA_real_
      result$p_value[g] <- NA_real_
    }
  }

  # --- Overall chi-square ---------------------------------------------------
  # Only groups with a positive expected count contribute (a zero-expected
  # group has an undefined (O-E)^2/E term and NA chi_sq). Clamp df at 0 so
  # degenerate inputs (<=1 contributing group) never yield a negative df.
  valid <- result$expected > 0 & !is.na(result$chi_sq)
  overall_chi_sq <- sum(result$chi_sq[valid])
  overall_df <- max(0L, sum(valid) - 1L)
  overall_p <- if (overall_df > 0) {
    stats::pchisq(overall_chi_sq, df = overall_df, lower.tail = FALSE)
  } else {
    NA_real_
  }

  attr(result, "overall") <- list(
    chi_sq = overall_chi_sq,
    df = overall_df,
    p_value = overall_p,
    time = time,
    groups = groups,
    total_events = sum(observed),
    total_expected = sum(expected_i),
    n_included = n_included,
    n_excluded = n_excluded
  )

  class(result) <- c("hzr_deciles", "data.frame")
  result
}

#' Each subject's cumulative hazard at its counting-process entry time
#'
#' A subject with a genuine entry time (a status 0/1 row with
#' `0 < time_lower < time` at the stored time, as the likelihood reads it) is
#' at risk only after it, so its expected events
#' are H(exit) - H(entry), the quantity a maximum likelihood fit conserves.
#' Shared by hzr_gof() and hzr_deciles() so the two cannot disagree (#491).
#'
#' predict() without newdata evaluates the stored design (x, or the per-phase
#' x_list for multiphase) at the stored time, for either interface; swapping
#' the stored time for the entry time gives H(entry) the same way.
#'
#' @param object A fitted `hazard` object.
#' @param exit_time Numeric vector of exit times, one per stored row.
#' @return Numeric vector, one per row: H(entry), or 0 for a row with no
#'   entry time.
#' @keywords internal
#' @noRd
.hzr_cumhaz_at_entry <- function(object, exit_time) {
  n <- length(exit_time)
  entry <- object$data$time_lower
  # Only on a stored status 0/1 row is time_lower an entry time: on a left- or
  # interval-censored row it bounds the event time instead. hzr_gof() refuses
  # such rows, but hzr_deciles() takes a caller's `status` in their place.
  # Truncation is read against the stored time, not exit_time: a caller's
  # later event_time must not turn time_lower == time into an entry (#656).
  # hzr_deciles() refuses an exit_time at or below a genuine entry.
  has_entry <- if (is.null(entry)) {
    rep(FALSE, n)
  } else {
    entry > 0 & entry < object$data$time & object$data$status %in% c(0, 1)
  }
  h_entry <- rep(0, n)
  if (any(has_entry)) {
    at_entry <- object
    at_entry$data$time <- ifelse(has_entry, entry, exit_time)
    tw <- object$spec$time_windows
    if (!identical(object$spec$dist, "multiphase") && !is.null(tw) &&
          !is.null(object$data$x) && ncol(object$data$x) > 0) {
      # The likelihood takes H(entry) with each row's design expanded at its
      # exit time. predict() would re-expand at the entry time, so hand it
      # the exit-time design, already expanded, and no windows.
      at_entry$data$x <- .hzr_expand_time_varying_design(
        x = object$data$x, time = exit_time, time_windows = tw)
      at_entry$spec$time_windows <- NULL
    }
    # Multiphase likewise: H(entry) takes the design expanded at the exit
    # time, so a caller's exit_time in another window must rebuild it, as
    # hzr_deciles() rebuilds H(exit). Keeping the stored x_list mixed two
    # windows' coefficients and could give negative expected counts.
    if (.hzr_times_moved(object, exit_time)) {
      at_entry$fit$x_list <- .hzr_windowed_x_list(object, exit_time)
    }
    h_entry[has_entry] <-
      stats::predict(at_entry, type = "cumulative_hazard")[has_entry]
  }
  h_entry
}

# TRUE when a multiphase time_windows fit is asked about times other than its
# stored exit times, so its stored per-phase designs (expanded at those exit
# times) no longer apply.
.hzr_times_moved <- function(object, times) {
  identical(object$spec$dist, "multiphase") &&
    !is.null(object$spec$time_windows) &&
    !identical(as.numeric(times), as.numeric(object$data$time))
}

# The per-phase designs of a multiphase time_windows fit, with each phase that
# took the global x re-expanded at `times`; a phase's own formula keeps its
# design (#629, #658).
.hzr_windowed_x_list <- function(object, times) {
  lapply(stats::setNames(nm = names(object$fit$x_list)), function(nm) {
    m <- object$fit$x_list[[nm]]
    if (is.null(m) || ncol(m) == 0 ||
          !.hzr_phase_inherits_global(object, nm)) {
      return(m)
    }
    .hzr_expand_time_varying_design(
      x = object$data$x, time = times,
      time_windows = object$spec$time_windows
    )
  })
}

#' Print method for hzr_deciles
#'
#' @param x An `hzr_deciles` object.
#' @param digits Number of decimal places for formatting.
#' @param ... Additional arguments (ignored).
#' @return The object \code{x} of class \code{c("hzr_deciles", "data.frame")},
#'   invisibly. The data frame has one row per risk group and columns:
#'   \code{group} (integer group index, 1 = lowest risk),
#'   \code{n} (group size),
#'   \code{events} (observed event count; weighted for a weighted fit),
#'   \code{expected} (expected event count from model predictions, net of
#'   any entry time, and weighted as \code{events} is),
#'   \code{observed_rate}, \code{expected_rate} (events / n; per unit of
#'   case weight for a weighted fit, and \code{NA} for a group whose weights
#'   sum to 0),
#'   \code{chi_sq} (per-group (O-E)^2/V contribution, where V is the Poisson
#'   variance of the weighted count, equal to E for an unweighted fit),
#'   \code{p_value} (1-df chi-square upper-tail p),
#'   \code{mean_survival}, \code{mean_cumhaz} (mean predicted values in group).
#'   An \code{"overall"} attribute contains the omnibus chi-square test
#'   (fields: \code{chi_sq}, \code{df}, \code{p_value}, \code{time},
#'   \code{groups}, \code{total_events}, \code{total_expected},
#'   \code{n_included}, \code{n_excluded}).
#' @export
print.hzr_deciles <- function(x, digits = 3, ...) {
  ov <- attr(x, "overall")
  cat("Decile-of-risk calibration (risk grouped at time =", ov$time, ")\n")
  if (!is.null(ov$n_included)) {
    cat(ov$n_included, "subjects, all included.\n")
  }
  # A weighted total is not a whole number; a count prints as before.
  cat(ov$groups, "groups,", round(ov$total_events, digits), "observed events,",
      signif(ov$total_expected, digits), "expected\n\n")

  # Format for display
  display <- x
  display$events <- round(display$events, digits)
  display$expected <- signif(display$expected, digits)
  display$observed_rate <- signif(display$observed_rate, digits)
  display$expected_rate <- signif(display$expected_rate, digits)
  display$chi_sq <- signif(display$chi_sq, digits)
  display$p_value <- signif(display$p_value, digits)
  display$mean_survival <- signif(display$mean_survival, digits)
  display$mean_cumhaz <- signif(display$mean_cumhaz, digits)
  class(display) <- "data.frame"
  print(display, row.names = FALSE)

  cat("\nOverall: chi-sq =", signif(ov$chi_sq, digits),
      "on", ov$df, "df, p =",
      format.pval(ov$p_value, digits = digits), "\n")

  invisible(x)
}


# =========================================================================
# hzr_gof -- Observed vs. expected goodness-of-fit
# =========================================================================

#' Pass one infeasible-fit prediction warning, muffle the rest
#'
#' `hzr_deciles()` and `hzr_gof()` call `predict()` more than once, and on a
#' fit with no objective each call warned, so the user read the same
#' `hzr_infeasible_prediction` two or more times (#513). The first passes on
#' to the caller's handlers unchanged; later ones of that class are muffled.
#' Every other warning passes.
#'
#' @param expr The diagnostic's body.
#' @return The value of `expr`.
#' @keywords internal
#' @noRd
.hzr_infeasible_once <- function(expr) {
  seen <- FALSE
  withCallingHandlers(expr, hzr_infeasible_prediction = function(w) {
    if (seen) invokeRestart("muffleWarning")
    seen <<- TRUE
  })
}

#' Refuse a multiphase fit whose phase designs are shorter than its data
#'
#' A multiphase fit drops rows with a missing phase covariate from that
#' phase's design matrix but keeps every row's time and status. A
#' per-subject prediction would then recycle the shorter design across the
#' subjects, so hzr_gof() and hzr_deciles() refuse rather than tally over it.
#' One check, shared, so the two cannot drift.
#'
#' @param object A fitted `hazard` object.
#' @param caller The calling function's name, for the message.
#' @return `NULL`, invisibly; called for its error.
#' @keywords internal
#' @noRd
.hzr_refuse_short_phase_design <- function(object, caller) {
  if (!identical(object$spec$dist, "multiphase")) return(invisible(NULL))
  n_total <- length(object$data$time)
  short <- vapply(object$fit$x_list, function(m) {
    !is.null(m) && NROW(m) != n_total
  }, logical(1))
  if (any(short)) {
    stop(caller, " needs one design row per subject, but the fit dropped ",
         "the rows where any covariate was missing, from every phase: ",
         ngettext(sum(short), "phase ", "phases "),
         paste0("'", names(short)[short], "'", collapse = ", "),
         ngettext(sum(short), " has", " have"),
         " fewer rows than the data. Refit on complete cases, dropping ",
         "those rows from every input (data, or time, status and x).",
         call. = FALSE)
  }
  invisible(NULL)
}

#' Goodness-of-fit: observed vs. predicted events
#'
#' Compare a fitted hazard model with the data two ways: its survival curve
#' against the nonparametric Kaplan-Meier estimate, and the number of events
#' it expects against the number observed, tallied over follow-up.  This is
#' the R equivalent of the SAS `hazplot.sas` macro and implements the
#' conservation-of-events diagnostic.
#'
#' The diagnostic is for right-censored data: every stored status must be 0
#' (censored) or 1 (event).  A fit with any left-censored (status -1) or
#' interval-censored (status 2) row is refused with an error.  So is a
#' multiphase fit that dropped the rows where a covariate was missing: its
#' design matrices then hold fewer rows than there are patients, so no
#' patient-by-patient tally can be formed.  Refit it on complete cases.
#'
#' At each time point the function computes:
#' \itemize{
#'   \item The Kaplan-Meier survival and cumulative hazard.
#'   \item The parametric survival and cumulative hazard from the fitted
#'     model at the covariate means (and per-phase components for
#'     multiphase models).  This is the curve to plot against the
#'     Kaplan-Meier estimate.
#'   \item Cumulative observed events vs. cumulative expected events.  Each
#'     patient's expected count is their own cumulative hazard, from their
#'     own covariates, at the end of their follow-up, less their cumulative
#'     hazard at entry when the fit is left truncated (`time_lower` on a
#'     status 0 or 1 row).  These are summed over the patients leaving
#'     follow-up at each time.
#'   \item The running residual (expected minus observed).
#' }
#'
#' The conservation-of-events principle says a model fit by maximum
#' likelihood predicts as many events as were observed: add up every
#' patient's cumulative hazard over their follow-up and you get the event
#' count back.  The final residual is then zero and the printed
#' "Conservation ratio (E/O)" is 1.  A multiphase fit with Conservation of
#' Events applied (`control = list(conserve = TRUE)`, the default unless
#' interval- or left-censored rows are fitted under
#' `objective = "likelihood"`) meets the identity by construction.  Weibull and exponential fits meet it at the
#' exact maximum, so at a converged fit E/O sits close to 1, off only by how
#' far short of the maximum the optimizer stopped.  The log-logistic and
#' log-normal models carry no such identity, and for them E/O is a check of
#' calibration in total.
#'
#' Only the totals compare.  Before the last time, `cum_expected` is not the
#' number of events the model expects by that time: it counts a patient only
#' once they leave follow-up, so the patients still at risk add nothing to
#' it.  It therefore trails `cum_observed` through follow-up and meets it only
#' at the end, however well the model fits.  The expected number of events by
#' time \eqn{t} is, for an unweighted fit without entry times,
#' \eqn{\sum_i H_i(\min(t, T_i))} over every patient, those still at risk
#' included, where \eqn{T_i} is patient \eqn{i}'s exit time; the examples
#' compute it with [predict.hazard()].  With case weights \eqn{w_i} or entry
#' times \eqn{E_i} it is
#' \eqn{\sum_i w_i \{H_i(\min(t, T_i)) - H_i(\min(t, E_i))\}}.  That is the curve to plot
#' against `cum_observed`.
#'
#' The parametric curve is a different quantity.  For a model with
#' covariates it belongs to one "mean patient" with average covariates, and
#' the mean patient's cumulative hazard is not the average of the patients'
#' cumulative hazards, so `par_cumhaz` does not enter the expected count.
#' For an intercept-only model every patient shares that curve.  Without
#' entry times each patient's expected count is the curve at their exit time;
#' with entry times it is the curve's rise from entry to exit, so the two
#' differ.  The means are those of the design-matrix columns, taken phase by
#' phase for a multiphase fit, whether its covariates enter globally, through
#' the phase formulas or both, so a factor enters as the proportion of
#' patients in each level.
#' With `time_windows`, a phase built on the global covariates carries their
#' means in the window that contains each time; a phase formula's own columns
#' keep their plain means.
#'
#' For a weighted fit both tallies carry the case weights: observed events
#' are \eqn{\sum_i w_i d_i} and expected events \eqn{\sum_i w_i H_i}, the
#' form in which a weighted fit conserves events.  The `n_risk`, `n_event`,
#' `n_censor` and Kaplan-Meier columns are unweighted.
#'
#' Each patient is placed at the Kaplan-Meier time [survival::survfit()]
#' gives them, which merges exit times closer together than its tolerance.
#' When that merging would shrink a start/stop interval to zero length,
#' nothing is merged: the curve and the tallies both use the raw times.
#' On the default grid every patient lands on a grid point, and `hzr_gof()`
#' warns if one cannot be placed.  With a custom `time_grid`, a patient is
#' counted in both tallies only if that time, or failing it their own
#' follow-up time, falls on a grid point.  A grid such as `seq()` over the
#' follow-up holds few exit times, so `hzr_gof()` warns with the number left
#' out, and the totals, residual and E/O then describe only the patients
#' counted.  Include the exit times in `time_grid` to count everyone.
#'
#' @param object A fitted `hazard` object (with `fit = TRUE`).
#' @param time_grid Optional numeric vector of time points at which to
#'   evaluate the parametric model.
#'   If `NULL` (default), uses the distinct Kaplan-Meier times of the
#'   fitted data: the event and censoring times, with any closer together
#'   than [survival::survfit()]'s tolerance merged into one.
#'   A supplied grid must hold finite, non-negative times.  It is sorted
#'   and exact repeats dropped, because the cumulative columns accumulate in
#'   time order.
#'
#' @return A data frame with one row per time point and columns:
#' \describe{
#'   \item{time}{Evaluation time.}
#'   \item{n_risk}{Number at risk at this time: subjects still in
#'     follow-up. A subject with an entry time is at risk only after it.}
#'   \item{n_event}{Number of events at this time.}
#'   \item{n_censor}{Number censored at this time.}
#'   \item{km_surv}{Kaplan-Meier survival estimate, using the
#'     counting-process risk set when the fit has entry times.}
#'   \item{km_cumhaz}{Kaplan-Meier cumulative hazard
#'     (\eqn{-\log(\text{km\_surv})}), `Inf` where survival is 0.}
#'   \item{par_surv}{Parametric survival from the fitted model, at the
#'     covariate means for a model with covariates.  For plotting against
#'     \code{km_surv}; not used for \code{cum_expected}.}
#'   \item{par_cumhaz}{Parametric cumulative hazard, at the covariate
#'     means for a model with covariates.  For plotting; not used for
#'     \code{cum_expected}.}
#'   \item{cum_observed}{Cumulative observed events to this time, weighted
#'     by the case weights for a weighted fit.  With a custom
#'     \code{time_grid}, only the patients whose exit is a grid point up to
#'     this time are counted (see Details).}
#'   \item{cum_expected}{Cumulative expected events: over the patients
#'     leaving follow-up by this time (with a custom \code{time_grid}, the
#'     same patients as \code{cum_observed}), the sum of each patient's own
#'     cumulative hazard at exit minus that at entry, weighted by the case
#'     weights for a weighted fit.  With \code{time_windows}, both cumulative
#'     hazards use the patient's covariate window at exit, as the likelihood
#'     does.  Patients still at risk are not counted, so before the last
#'     time this is not the expected number of events by that time (see
#'     Details).}
#'   \item{residual}{Expected minus observed
#'     (\code{cum_expected - cum_observed}).}
#' }
#'
#' For multiphase models, additional columns are appended for each
#' phase: \code{par_cumhaz_<phase>}, also at the covariate means.
#'
#' An attribute `"summary"` is attached with scalar diagnostics:
#' total observed events, total expected events, the final residual, and
#' `n_tallied`, the number of patients the two tallies cover, out of `n`.
#'
#' @examples
#' data(avc)
#' avc <- na.omit(avc)
#' fit <- hazard(
#'   survival::Surv(int_dead, dead) ~ age + mal,
#'   data  = avc,
#'   dist  = "weibull",
#'   theta = c(mu = 0.01, nu = 0.5, beta_age = 0, beta_mal = 0),
#'   fit   = TRUE
#' )
#' gof <- hzr_gof(fit)
#' print(gof)
#'
#' # Expected events are summed per patient.  This fit has no entry times,
#' # so the total is the sum of each patient's own cumulative hazard at
#' # their follow-up time:
#' nd <- avc[, c("age", "mal")]
#' nd$time <- avc$int_dead
#' c(hzr_gof = attr(gof, "summary")$total_expected,
#'   predict = sum(predict(fit, newdata = nd, type = "cumulative_hazard")))
#'
#' # cum_expected counts a patient only when they leave follow-up, so it
#' # trails cum_observed until the end.  The deaths the model expects by
#' # time t also count the patients still at risk: each patient's own
#' # cumulative hazard at the earlier of t and their follow-up time.
#' expected_by_time <- vapply(gof$time, function(t) {
#'   nd$time <- pmin(t, avc$int_dead)
#'   sum(predict(fit, newdata = nd, type = "cumulative_hazard"))
#' }, numeric(1))
#'
#' # Plot observed vs expected deaths over time
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   library(ggplot2)
#'   ggplot(cbind(gof, expected_by_time), aes(x = time)) +
#'     geom_line(aes(y = cum_observed), colour = "#D55E00") +
#'     geom_line(aes(y = expected_by_time), colour = "#0072B2") +
#'     labs(x = "Time", y = "Cumulative events") +
#'     theme_minimal()
#' }
#'
#' @seealso [hzr_deciles()] for decile-of-risk calibration,
#'   [predict.hazard()] for prediction types.
#' @export
hzr_gof <- function(object, time_grid = NULL) {
  .hzr_infeasible_once(.hzr_gof_body(object, time_grid))
}

.hzr_gof_body <- function(object, time_grid) {
  if (!inherits(object, "hazard")) {
    stop("'object' must be a fitted hazard object.", call. = FALSE)
  }
  if (is.null(object$fit$theta) ||
      (is.logical(object$fit$converged) && is.na(object$fit$converged))) {
    stop("'object' has no fitted parameters. Refit with fit = TRUE.",
         call. = FALSE)
  }

  # --- Extract observed data ------------------------------------------------
  obs_time   <- object$data$time
  obs_status <- object$data$status
  n_total    <- length(obs_time)

  if (length(obs_status) != n_total) {
    stop("Stored 'time' and 'status' vectors must have the same length.",
         call. = FALSE)
  }
  if (any(!is.finite(obs_time)) || any(obs_time < 0)) {
    stop("Stored event/censoring times must be finite and non-negative.",
         call. = FALSE)
  }
  if (any(!is.finite(obs_status)) || any(!obs_status %in% c(0, 1))) {
    stop("Stored status must be coded as 0/1 with finite values.",
         call. = FALSE)
  }

  # --- Kaplan-Meier via survival::survfit -----------------------------------
  # Same entry rule as the expected count below: a subject with a genuine
  # entry time (0 < time_lower < time) is not at risk before it, so the
  # product-limit estimate and n_risk use the counting-process risk set.
  km_entry <- object$data$time_lower
  km_entry <- if (is.null(km_entry)) {
    rep(0, n_total)
  } else {
    ifelse(km_entry > 0 & km_entry < obs_time, km_entry, 0)
  }
  km_y <- if (any(km_entry > 0)) {
    survival::Surv(km_entry, obs_time, obs_status)
  } else {
    survival::Surv(obs_time, obs_status)
  }
  # survfit() applies timefix: exit times closer together than its tolerance
  # are merged into one Kaplan-Meier time. The per-subject tallies below
  # place each subject by those same adjusted times, or a
  # subject merged onto a neighbour's time matches no grid point and drops
  # out of both tallies (#286). Expected events still use the raw times,
  # which are what the likelihood fits.
  # aeqSurv() stops when that rounding collapses a start/stop interval that
  # hazard() accepted (start < stop), such as one 1e-16 long from
  # floating-point noise (#825). Then neither the curve nor the tallies
  # merge anything: both use the raw times, so they still agree.
  km_adj <- tryCatch(survival::aeqSurv(km_y), error = function(e) NULL)
  timefix <- !is.null(km_adj)
  if (!timefix) km_adj <- km_y
  km_adj <- unclass(km_adj)
  km_fit <- survival::survfit(km_y ~ 1, timefix = timefix)
  counting <- ncol(km_adj) == 3
  tally_exit <- km_adj[, if (counting) "stop" else "time"]
  tally_exit[is.na(tally_exit)] <- obs_time[is.na(tally_exit)]

  # survfit output: time, n.risk, n.event, n.censor, surv
  km_times   <- km_fit$time
  km_n_event <- km_fit$n.event
  km_n_censor <- km_fit$n.censor
  km_surv    <- km_fit$surv

  # --- Decide time grid -----------------------------------------------------
  default_grid <- is.null(time_grid)
  if (is.null(time_grid)) {
    time_grid <- km_times
  } else {
    if (!is.numeric(time_grid) || length(time_grid) == 0 ||
        any(!is.finite(time_grid)) || any(time_grid < 0)) {
      stop("'time_grid' must be a non-empty numeric vector of finite, ",
           "non-negative times.", call. = FALSE)
    }
    # The cumulative columns accumulate in grid order, so the grid must run
    # forward in time, once.
    time_grid <- sort(unique(time_grid))
  }

  # --- Parametric curve at each time point (for the KM overlay) -------------
  # This curve is for plotting only; expected events are per subject below.
  is_multiphase <- (object$spec$dist == "multiphase")
  has_phase_x <- is_multiphase && any(vapply(
    object$fit$x_list, function(m) !is.null(m) && ncol(m) > 0, logical(1)
  ))

  .hzr_refuse_short_phase_design(object, "hzr_gof()")

  curve_obj <- object
  if (has_phase_x) {
    # A multiphase fit stores each phase's own design matrix: the phase
    # formula's columns, or data$x for a phase without one. A newdata built
    # from data$x lacks the phase-formula variables, and a time-only newdata
    # puts every covariate at 0. Put each phase's design matrix at its column
    # means and the stored times at the grid; predict() without newdata then
    # evaluates that stored design.
    # With time_windows, a phase that took the global x carries data$x
    # expanded into one column per window, each on only in its own window.
    # Its column means would switch every window on at once, so expand the
    # means of data$x by the grid times instead. Such a phase is known by the
    # fit's own record of which designs came from a phase formula, not by
    # whether a formula was written (the fit ignores one it cannot evaluate,
    # without `data`) nor by column names (a phase formula's columns can share
    # the expanded names). A fit from before that record falls back to its
    # stored design, names and values (#658).
    # Which phases inherit is decided by .hzr_phase_inherits_global(), which
    # predict(newdata = ) calls too, so the two cannot disagree.
    time_windows <- object$spec$time_windows
    x_bar <- function(m) {
      matrix(colMeans(m), nrow = length(time_grid), ncol = ncol(m),
             byrow = TRUE, dimnames = list(NULL, colnames(m)))
    }
    curve_obj$data$time <- time_grid
    curve_obj$fit$x_list <- lapply(
      stats::setNames(nm = names(object$fit$x_list)), function(nm) {
        m <- object$fit$x_list[[nm]]
        if (is.null(m) || ncol(m) == 0) return(m)
        if (!is.null(time_windows) && .hzr_phase_inherits_global(object, nm)) {
          return(.hzr_expand_time_varying_design(
            x = x_bar(object$data$x), time = time_grid,
            time_windows = time_windows
          ))
        }
        x_bar(m)
      }
    )
    nd <- NULL
  } else if (!is.null(object$data$x) && ncol(object$data$x) > 0) {
    # For covariate models, evaluate at covariate means (baseline patient)
    x_means <- colMeans(object$data$x)
    nd <- as.data.frame(t(x_means))
    nd <- nd[rep(1, length(time_grid)), , drop = FALSE]
    nd$time <- time_grid
    # Design-column means (mean(age^2), not mean(age)^2): take them as they
    # are, never rebuild them from the formula (#272).
    attr(nd, "hzr_design_columns") <- TRUE
  } else {
    nd <- data.frame(time = time_grid)
  }

  par_cumhaz <- stats::predict(curve_obj, newdata = nd, type = "cumulative_hazard")

  # Phase decomposition for multiphase models
  phase_cumhaz <- NULL
  if (is_multiphase) {
    decomp <- stats::predict(curve_obj, newdata = nd, type = "cumulative_hazard",
                      decompose = TRUE)
    # decomp is a data frame: time, total, then one column per phase. Select
    # by phase name, as predict() does, not by excluding the other columns.
    phase_cols <- names(object$fit$phases)
    if (is.null(phase_cols)) phase_cols <- names(object$spec$phases)
    phase_cumhaz <- as.data.frame(decomp[, phase_cols, drop = FALSE])
  }

  par_surv <- exp(-par_cumhaz)

  # --- Interpolate KM at the time grid --------------------------------------
  # A right-continuous step function, 1 before the first Kaplan-Meier time.
  # approx() with a (0, 1) sentinel prepended duplicated x = 0 when a time was
  # exactly 0, and then averaged the two values there.
  km_surv_at_grid <- stats::stepfun(km_times, c(1, km_surv))(time_grid)
  km_cumhaz_at_grid <- -log(km_surv_at_grid)

  # The risk set at each grid time, counted directly. A subject followed from
  # 0 is at risk at t while t <= exit; one with an entry time only while
  # entry < t <= exit. That is survfit's n.risk at its own times, and it stays
  # right between them, where carrying survfit's count forward had kept
  # subjects who had left and missed ones who had entered. Count every
  # subject with exit >= t, less the late entrants not yet in (entry >= t,
  # whose exit is later still).
  n_at_or_after <- function(v, t) {
    length(v) - findInterval(t, sort(v), left.open = TRUE)
  }
  # A grid time within time_tol of a Kaplan-Meier time is counted at that
  # time, the rule grid_index() applies to the event tallies below, so n_risk
  # agrees with n_event and n_censor there. seq(0.1, 1, by = 0.1)[3] is
  # 0.30000000000000004, and an exact count at it drops the exits at 0.3.
  # The tolerance is relative above 1: 100 * eps is under one ulp above 128,
  # so an absolute one matched nothing at times in days or months.
  time_tol <- .Machine$double.eps * 100
  # An exact match comes first: with timefix off (#825) two Kaplan-Meier
  # times can lie closer together than time_tol, and each keeps its own.
  risk_time <- vapply(time_grid, function(g) {
    if (g %in% km_times) return(g)
    k <- which(abs(km_times - g) < time_tol * max(1, abs(g)))
    if (length(k) > 0) km_times[k[1]] else g
  }, numeric(1))
  km_n_risk_grid <- n_at_or_after(obs_time, risk_time) -
    n_at_or_after(km_entry[km_entry > 0], risk_time)
  # For event counts, sum events at matching times; 0 otherwise
  # A time belongs to the grid point equal to it, else to the first within
  # this tolerance, or to none.
  # Counts, observed events and expected events all use this one rule, so for
  # a custom time_grid the two tallies cover the same subjects.
  grid_index <- function(t) {
    exact <- match(t, time_grid)
    if (!is.na(exact)) return(exact)
    match_idx <- which(abs(time_grid - t) < time_tol * max(1, abs(t)))
    if (length(match_idx) > 0) match_idx[1] else NA_integer_
  }
  km_n_event_grid <- rep(0, length(time_grid))
  km_n_censor_grid <- rep(0, length(time_grid))
  for (i in seq_along(km_times)) {
    g <- grid_index(km_times[i])
    if (!is.na(g)) {
      # Added, not assigned: with timefix off (#825) several Kaplan-Meier
      # times can match one custom grid point.
      km_n_event_grid[g] <- km_n_event_grid[g] + km_n_event[i]
      km_n_censor_grid[g] <- km_n_censor_grid[g] + km_n_censor[i]
    }
  }

  # --- Conservation of Events accounting ------------------------------------
  # Each subject's expected events are its own cumulative hazard at exit, less
  # its cumulative hazard at the counting-process entry time (time_lower on a
  # status 0/1 row with 0 < time_lower < time), the quantity a maximum
  # likelihood fit conserves. The covariate-mean curve above cannot stand in
  # for it: the mean patient's H is not the mean of the patients' H (#254).
  #
  # predict() without newdata evaluates the stored design (x, or the
  # per-phase x_list for multiphase) at the stored time, for either interface.
  # Swapping the stored time for the entry time gives H(entry) the same way.
  obs_weights <- object$data$weights
  if (is.null(obs_weights)) obs_weights <- rep(1, n_total)

  h_exit <- stats::predict(object, type = "cumulative_hazard")
  if (length(h_exit) != n_total) {
    stop("predict() returned ", length(h_exit), " cumulative hazards for ",
         n_total, " subjects.", call. = FALSE)
  }
  h_entry <- .hzr_cumhaz_at_entry(object, obs_time)

  # A weighted fit conserves weighted events, sum(w * H) = sum(w * d), so both
  # tallies carry the case weights.
  # Event weights (#840) weight the observed side only, as the fit's
  # Conservation of Events does.
  subject_expected <- obs_weights * (h_exit - h_entry)
  subject_observed <- obs_weights * obs_status
  if (!is.null(object$data$event_weights)) {
    subject_observed <- subject_observed * object$data$event_weights
  }

  # Each subject is placed by its timefix-adjusted exit time, which is a
  # Kaplan-Meier time, or by its raw time when a custom grid holds the raw
  # value instead.
  grid_of <- function(t) {
    u <- unique(t)
    vapply(u, grid_index, integer(1))[match(t, u)]
  }
  subject_grid <- grid_of(tally_exit)
  off <- is.na(subject_grid)
  subject_grid[off] <- grid_of(obs_time[off])
  on_grid <- !is.na(subject_grid)
  # A subject with case weight 0 adds nothing to either tally, so leaving it
  # out loses nothing and it counts as covered.
  covered <- on_grid | obs_weights == 0
  # On the default grid every subject should land on its Kaplan-Meier time;
  # say so rather than drop anyone from the tallies silently. A custom grid
  # tallies only the subjects whose exit it holds, which from a seq() grid can
  # be almost none, and the totals and E/O then describe that subset (#492).
  if (!all(covered)) {
    warning("hzr_gof(): ", sum(!covered), " of ", n_total, " subjects did ",
            if (default_grid) {
              "not match a Kaplan-Meier time"
            } else {
              "not exit at a time_grid point"
            },
            " and are left out of cum_observed and cum_expected.",
            if (!default_grid) {
              " To tally every subject, include their exit times in time_grid."
            },
            call. = FALSE)
  }
  interval_observed <- rep(0, length(time_grid))
  interval_expected <- rep(0, length(time_grid))
  if (any(on_grid)) {
    agg <- rowsum(cbind(subject_observed, subject_expected)[on_grid, ,
                                                            drop = FALSE],
                  subject_grid[on_grid])
    g <- as.integer(rownames(agg))
    interval_observed[g] <- agg[, 1]
    interval_expected[g] <- agg[, 2]
  }

  cum_observed <- cumsum(interval_observed)
  cum_expected <- cumsum(interval_expected)
  residual <- cum_expected - cum_observed

  # --- Assemble result ------------------------------------------------------
  result <- data.frame(
    time         = time_grid,
    n_risk       = km_n_risk_grid,
    n_event      = km_n_event_grid,
    n_censor     = km_n_censor_grid,
    km_surv      = km_surv_at_grid,
    km_cumhaz    = km_cumhaz_at_grid,
    par_surv     = par_surv,
    par_cumhaz   = par_cumhaz,
    cum_observed = cum_observed,
    cum_expected = cum_expected,
    residual     = residual
  )

  # Add phase columns for multiphase
  if (!is.null(phase_cumhaz)) {
    for (ph in names(phase_cumhaz)) {
      result[[paste0("par_cumhaz_", ph)]] <- phase_cumhaz[[ph]]
    }
  }

  # Summary diagnostics
  attr(result, "summary") <- list(
    total_observed = cum_observed[length(cum_observed)],
    total_expected = cum_expected[length(cum_expected)],
    final_residual = residual[length(residual)],
    dist = object$spec$dist,
    n = n_total,
    n_tallied = sum(covered)
  )

  class(result) <- c("hzr_gof", "data.frame")
  result
}

#' Print method for hzr_gof
#'
#' The totals describe the whole table, so a subset of it, such as
#' `head(gof)` or `gof[gof$time < 12, ]`, is returned as a plain data frame
#' and prints its rows (#842).
#'
#' @param x An `hzr_gof` object.
#' @param digits Number of decimal places for formatting.
#' @param ... Additional arguments (ignored).
#' @return The object \code{x} of class \code{c("hzr_gof", "data.frame")},
#'   invisibly. The data frame has one row per time point and columns:
#'   \code{time}, \code{n_risk}, \code{n_event}, \code{n_censor},
#'   \code{km_surv} (Kaplan-Meier survival), \code{km_cumhaz},
#'   \code{par_surv} (parametric survival), \code{par_cumhaz},
#'   \code{cum_observed} (cumulative observed events),
#'   \code{cum_expected} (cumulative expected events from model),
#'   \code{residual} (cum_expected - cum_observed).
#'   Multiphase models additionally include \code{par_cumhaz_<phase>} columns
#'   for per-phase cumulative hazard contributions.
#'   A \code{"summary"} attribute contains scalar diagnostics:
#'   \code{total_observed}, \code{total_expected}, \code{final_residual},
#'   \code{dist}, \code{n}, \code{n_tallied}.  When \code{n_tallied} is below
#'   \code{n}, the printed totals cover only those subjects, and a note
#'   says so.
#' @export
print.hzr_gof <- function(x, digits = 3, ...) {
  s <- attr(x, "summary")
  # `[.data.frame` keeps the class and the "summary" attribute on a row
  # subset and drops the attribute on a column subset. `[.hzr_gof` makes
  # both a plain data frame; an hzr_gof that lost its summary some other way
  # has no totals to report, so print its rows (#842).
  if (is.null(s)) {
    print(as.data.frame(x), digits = digits)
    return(invisible(x))
  }
  cat("Goodness-of-fit: observed vs. expected events\n")
  cat("Distribution:", s$dist, " | n =", s$n, "\n\n")
  cat("Total observed events:", s$total_observed, "\n")
  cat("Total expected events:", round(s$total_expected, digits), "\n")
  cat("Final residual (E - O):", round(s$final_residual, digits), "\n")
  cat("Conservation ratio (E/O):",
      if (s$total_observed > 0) {
        round(s$total_expected / s$total_observed, digits)
      } else {
        NA
      }, "\n")
  # An object built before n_tallied was recorded has no such field.
  if (!is.null(s$n_tallied) && s$n_tallied < s$n) {
    cat("Note: these totals cover ", s$n_tallied, " of ", s$n, " subjects; ",
        "the rest could not be placed on the time grid.\n", sep = "")
  }
  cat("\nUse plot columns: time, km_surv, par_surv, cum_observed,",
      "cum_expected, residual\n")
  invisible(x)
}

#' @rdname print.hzr_gof
#' @export
`[.hzr_gof` <- function(x, ...) {
  out <- NextMethod()
  # `[.data.frame` keeps the class and the "summary" attribute on a row
  # subset, which then printed the whole table's totals and none of its rows,
  # and drops the attribute on a column subset, which then failed (#842).
  if (is.data.frame(out)) {
    attr(out, "summary") <- NULL
    class(out) <- setdiff(class(out), "hzr_gof")
  }
  out
}


# =========================================================================
# hzr_kaplan -- Kaplan-Meier with exact logit confidence limits
# =========================================================================

#' Kaplan-Meier survival with exact logit confidence limits
#'
#' Compute the product-limit (Kaplan-Meier) survival estimate with
#' logit-transformed confidence limits that respect the \eqn{[0, 1]}
#' boundary.
#' This is the R equivalent of the SAS `kaplan.sas` macro.
#'
#' The standard Greenwood confidence interval can exceed \eqn{[0, 1]} in the
#' tails. The logit-transformed interval avoids this by working on the
#' log-odds scale:
#'
#' \deqn{
#'   \text{CL}_{\text{lower}} = S / \bigl(S + (1-S)\,
#'   \exp(z_\alpha\,\text{SI})\bigr)
#' }
#' \deqn{
#'   \text{CL}_{\text{upper}} = S / \bigl(S + (1-S)\,
#'   \exp(-z_\alpha\,\text{SI})\bigr)
#' }
#'
#' where \eqn{\text{SI} = \sqrt{V_P - 1} / (1 - S)}, \eqn{V_P} is the
#' cumulative Greenwood variance product, and \eqn{z_\alpha} is the
#' normal quantile for the requested confidence level.
#'
#' @param time Numeric vector of follow-up times.
#' @param status Numeric event indicator (1 = event, 0 = censored).
#' @param conf_level Confidence level for the interval (default 0.95).
#'   The SAS default of 0.68268948 corresponds to a 1-SD interval.
#' @param event_only Logical; if `TRUE` (default), only return rows at
#'   event times (where `n_event > 0`).
#'   If `FALSE`, return rows at all times reported by
#'   `survival::survfit()` (events and censoring times).
#'
#' @return A data frame with one row per time point and columns:
#' \describe{
#'   \item{time}{Event/censoring time.}
#'   \item{n_risk}{Number at risk at start of interval.}
#'   \item{n_event}{Number of events at this time.}
#'   \item{n_censor}{Number censored at this time.}
#'   \item{survival}{Kaplan-Meier survival estimate.}
#'   \item{std_err}{Standard error of survival (Greenwood).}
#'   \item{cl_lower}{Lower confidence limit (logit-transformed).}
#'   \item{cl_upper}{Upper confidence limit (logit-transformed).}
#'   \item{cumhaz}{Cumulative hazard \eqn{= -\log(S)}, `Inf` where
#'     survival is 0.}
#'   \item{hazard}{Interval hazard rate
#'     \eqn{= \log(S_{t-1} / S_t) / \Delta t}.}
#'   \item{density}{Probability density estimate
#'     \eqn{= (S_{t-1} - S_t) / \Delta t}.}
#'   \item{life}{Restricted mean survival time (area under curve to
#'     this time).}
#' }
#'
#' @examples
#' data(cabgkul)
#' km <- hzr_kaplan(cabgkul$int_dead, cabgkul$dead)
#' head(km)
#'
#' \donttest{
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   library(ggplot2)
#'   ggplot(km, aes(time)) +
#'     geom_step(aes(y = survival * 100)) +
#'     geom_ribbon(aes(ymin = cl_lower * 100, ymax = cl_upper * 100),
#'                 stat = "identity", alpha = 0.2) +
#'     labs(x = "Months", y = "Survival (%)") +
#'     theme_minimal()
#' }
#' }
#'
#' @references
#' Kaplan EL, Meier P (1958). Nonparametric estimation from incomplete
#' observations. *J Am Stat Assoc* 53(282):457--481.
#' \doi{10.1080/01621459.1958.10501452}
#'
#' Greenwood M (1926). The natural duration of cancer. *Reports on Public
#' Health and Medical Subjects* 33:1--26.
#' @seealso [hzr_gof()] for parametric vs. nonparametric comparison.
#' @export
hzr_kaplan <- function(time, status, conf_level = 0.95,
                       event_only = TRUE) {
  if (!is.numeric(time) || !is.numeric(status)) {
    stop("'time' and 'status' must be numeric vectors.", call. = FALSE)
  }
  if (length(time) != length(status)) {
    stop("'time' and 'status' must have the same length.", call. = FALSE)
  }
  if (conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be between 0 and 1.", call. = FALSE)
  }

  z_alpha <- stats::qnorm(0.5 + 0.5 * conf_level)

  # Use survival::survfit for the core KM computation
  km_fit <- survival::survfit(survival::Surv(time, status) ~ 1)

  n_times <- length(km_fit$time)

  # --- Build output vectors at each event/censoring time --------------------
  km_time    <- km_fit$time
  km_n_risk  <- km_fit$n.risk
  km_n_event <- km_fit$n.event
  km_n_censor <- km_fit$n.censor
  km_surv    <- km_fit$surv

  # --- Greenwood variance product and exact logit CL -----------------------
  # VAR_PROD = prod_i [1/(n_i - d_i) - 1/n_i + 1] for all event times
  # The product is cumulative: each time contributes a multiplicative factor.
  var_prod <- rep(1.0, n_times)
  for (i in seq_len(n_times)) {
    ni <- km_n_risk[i]
    di <- km_n_event[i]
    if (ni > 0 && (ni - di) > 0 && di > 0) {
      factor_i <- 1.0 / (ni - di) - 1.0 / ni + 1.0
      if (i == 1L) {
        var_prod[i] <- factor_i
      } else {
        var_prod[i] <- var_prod[i - 1L] * factor_i
      }
    } else if (i > 1L) {
      var_prod[i] <- var_prod[i - 1L]
    }
  }

  # Standard error (Greenwood)
  var_exact <- km_surv^2 * pmax(var_prod - 1, 0)
  std_err <- sqrt(var_exact)

  # Logit-transformed confidence limits (SAS SI_EXACT formula)
  si_exact <- rep(0.0, n_times)
  idx_valid <- km_surv < 1 & km_surv > 0
  si_exact[idx_valid] <- sqrt(pmax(var_prod[idx_valid] - 1, 0)) /
    (1 - km_surv[idx_valid])

  cl_lower <- km_surv / (km_surv + (1 - km_surv) *
                            exp(z_alpha * si_exact))
  cl_upper <- km_surv / (km_surv + (1 - km_surv) *
                            exp(-z_alpha * si_exact))

  # Edge cases: if S = 1 or S = 0, CL = S

  cl_lower[km_surv >= 1] <- 1
  cl_upper[km_surv >= 1] <- 1
  cl_lower[km_surv <= 0] <- 0
  cl_upper[km_surv <= 0] <- 0

  # --- Cumulative hazard -----------------------------------------------------
  cumhaz <- -log(km_surv)

  # --- Interval hazard and density ------------------------------------------
  lag_surv <- c(1, km_surv[-n_times])
  lag_time <- c(0, km_time[-n_times])
  delta_t <- km_time - lag_time

  hazard <- rep(NA_real_, n_times)
  density <- rep(NA_real_, n_times)
  idx_haz <- km_n_event > 0 & delta_t > 0 & km_surv > 0
  hazard[idx_haz] <- log(lag_surv[idx_haz] / km_surv[idx_haz]) /
    delta_t[idx_haz]
  density[idx_haz] <- (lag_surv[idx_haz] - km_surv[idx_haz]) /
    delta_t[idx_haz]

  # --- Restricted mean survival (life integral) -----------------------------
  # KM survival is a right-continuous step function.  RMST is accumulated
  # as the sum of rectangle areas: each interval contributes dt * S(t-1).
  life <- rep(0, n_times)
  lag_life <- 0
  for (i in seq_len(n_times)) {
    life[i] <- lag_life + delta_t[i] * lag_surv[i]
    lag_life <- life[i]
  }

  # --- Assemble result ------------------------------------------------------
  result <- data.frame(
    time      = km_time,
    n_risk    = km_n_risk,
    n_event   = km_n_event,
    n_censor  = km_n_censor,
    survival  = km_surv,
    std_err   = std_err,
    cl_lower  = cl_lower,
    cl_upper  = cl_upper,
    cumhaz    = cumhaz,
    hazard    = hazard,
    density   = density,
    life      = life
  )

  if (event_only) {
    result <- result[result$n_event > 0, , drop = FALSE]
    rownames(result) <- NULL
  }

  class(result) <- c("hzr_kaplan", "data.frame")
  result
}

#' Print method for hzr_kaplan
#'
#' @param x An `hzr_kaplan` object.
#' @param digits Number of decimal places for formatting.
#' @param n Maximum rows to print (default 20).
#' @param ... Additional arguments (ignored).
#' @return The object \code{x} of class \code{c("hzr_kaplan", "data.frame")},
#'   invisibly. The data frame has one row per event time (or all times when
#'   \code{event_only = FALSE}) and columns:
#'   \code{time} (follow-up time),
#'   \code{n_risk} (number at risk),
#'   \code{n_event} (events in interval),
#'   \code{n_censor} (censored observations in interval),
#'   \code{survival} (Kaplan-Meier survival estimate),
#'   \code{std_err} (Greenwood standard error of survival),
#'   \code{cl_lower}, \code{cl_upper} (logit-transformed confidence limits
#'   on the survival scale),
#'   \code{cumhaz} (cumulative hazard, -log(survival)),
#'   \code{hazard} (interval hazard estimate),
#'   \code{density} (estimated event density),
#'   \code{life} (life-table life expectancy contribution).
#' @export
print.hzr_kaplan <- function(x, digits = 4, n = 20, ...) {
  cat("Kaplan-Meier estimate with logit confidence limits\n")
  total_events <- sum(x$n_event)
  cat("Events:", total_events, " | Time points:", nrow(x), "\n")
  if (nrow(x) > 0) {
    cat("Survival range:",
        round(min(x$survival), digits), "to",
        round(max(x$survival), digits), "\n")
    cat("RMST at last event:", round(x$life[nrow(x)], digits), "\n\n")
  }
  display <- x
  display$survival <- round(display$survival, digits)
  display$std_err <- round(display$std_err, digits)
  display$cl_lower <- round(display$cl_lower, digits)
  display$cl_upper <- round(display$cl_upper, digits)
  display$cumhaz <- round(display$cumhaz, digits)
  display$hazard <- round(display$hazard, digits)
  display$density <- round(display$density, digits)
  display$life <- round(display$life, digits)
  class(display) <- "data.frame"
  if (nrow(display) > n) {
    print(utils::head(display, n), row.names = FALSE)
    cat("... (", nrow(display) - n, " more rows)\n")
  } else {
    print(display, row.names = FALSE)
  }
  invisible(x)
}


# =========================================================================
# hzr_calibrate -- Variable calibration (logit / Gompertz / Cox transform)
# =========================================================================

#' Calibrate a continuous variable against an outcome
#'
#' Group a continuous covariate into quantile bins, compute the event
#' probability (or hazard rate) per bin, and apply a link transform
#' (logit, Gompertz, or Cox).
#' This is the R equivalent of the SAS `logit.sas` and `logitgr.sas`
#' macros.
#'
#' Use this function before model entry to assess whether the covariate
#' relationship with the outcome is approximately linear on the link
#' scale. If the transformed probabilities are roughly linear against
#' the group means, the covariate can enter the model untransformed.
#' Curvature suggests a transformation (log, quadratic) may improve fit.
#'
#' @param x Numeric vector: the continuous covariate to calibrate.
#' @param event Numeric vector: event indicator (1 = event, 0 = no event).
#' @param groups Integer: number of quantile bins (default 10).
#' @param by Optional factor or character vector for stratified calibration
#'   (SAS `logitgr.sas` functionality). If provided, calibration is
#'   computed within each stratum. Default `NULL` (no stratification).
#' @param link Character: transform to apply to event probabilities.
#'   One of `"logit"` (default), `"gompertz"` (complementary log-log),
#'   or `"cox"`.
#' @param time Optional numeric vector: follow-up time, required when
#'   `link = "cox"`. The Cox link computes
#'   \eqn{\log(\text{events} / \sum \text{time})} (constant hazard rate).
#'
#' @return A data frame with one row per group (or per group-by-stratum
#'   combination) and columns:
#' \describe{
#'   \item{group}{Integer group label.}
#'   \item{by}{Stratum level (only present when `by` is provided).}
#'   \item{n}{Number of observations in the group.}
#'   \item{events}{Number of events.}
#'   \item{mean}{Mean of `x` within the group.}
#'   \item{min}{Minimum of `x` within the group.}
#'   \item{max}{Maximum of `x` within the group.}
#'   \item{prob}{Event probability (events / n), or for Cox link:
#'     events / sum(time).}
#'   \item{link_value}{Transformed probability on the chosen link scale.}
#' }
#'
#' @examples
#' data(avc)
#' avc <- na.omit(avc)
#'
#' # Logit calibration of age
#' cal <- hzr_calibrate(avc$age, avc$dead, groups = 10)
#' print(cal)
#'
#' \donttest{
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   library(ggplot2)
#'   ggplot(cal, aes(mean, link_value)) +
#'     geom_point(size = 3) +
#'     geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
#'                 linetype = "dashed") +
#'     labs(x = "Age at repair (months)", y = "Logit(P(death))") +
#'     theme_minimal()
#' }
#' }
#'
#' @seealso [hzr_deciles()] for model-based calibration after fitting.
#' @export
hzr_calibrate <- function(x, event, groups = 10L, by = NULL,
                          link = c("logit", "gompertz", "cox"),
                          time = NULL) {
  link <- match.arg(link)

  if (!is.numeric(x) || !is.numeric(event)) {
    stop("'x' and 'event' must be numeric vectors.", call. = FALSE)
  }
  if (length(x) != length(event)) {
    stop("'x' and 'event' must have the same length.", call. = FALSE)
  }
  groups <- as.integer(groups)
  if (groups < 2L) {
    stop("'groups' must be at least 2.", call. = FALSE)
  }
  if (link == "cox" && is.null(time)) {
    stop("'time' is required when link = 'cox'.", call. = FALSE)
  }
  if (!is.null(time) && length(time) != length(x)) {
    stop("'time' must have the same length as 'x'.", call. = FALSE)
  }

  # --- Assign quantile groups -----------------------------------------------
  ranks <- rank(x, ties.method = "first")
  n <- length(x)
  group <- as.integer(cut(ranks,
                          breaks = seq(0, n, length.out = groups + 1L),
                          include.lowest = TRUE,
                          labels = seq_len(groups)))

  # --- Build data frame for aggregation ------------------------------------
  df <- data.frame(x = x, event = event, group = group)
  if (!is.null(time)) df$time <- time
  if (!is.null(by)) df$by <- by

  # --- Aggregation function -------------------------------------------------
  .calibrate_group <- function(d) {
    ng <- nrow(d)
    ev <- sum(d$event)
    if (link == "cox") {
      prob <- if (sum(d$time) > 0) ev / sum(d$time) else NA_real_
    } else {
      prob <- if (ng > 0) ev / ng else NA_real_
    }

    # Apply link transform
    link_val <- if (is.na(prob) || prob <= 0 || prob >= 1) {
      NA_real_
    } else if (link == "logit") {
      log(prob / (1 - prob))
    } else if (link == "gompertz") {
      log(-log(1 - prob))
    } else {
      # Cox: prob is already events/time (hazard rate)
      if (prob > 0) log(prob) else NA_real_
    }

    data.frame(
      n      = ng,
      events = ev,
      mean   = mean(d$x),
      min    = min(d$x),
      max    = max(d$x),
      prob   = prob,
      link_value = link_val
    )
  }

  # --- Aggregate by group (and optionally by stratum) -----------------------
  if (is.null(by)) {
    result_list <- lapply(split(df, df$group), .calibrate_group)
    result <- do.call(rbind, result_list)
    result$group <- as.integer(rownames(result))
    rownames(result) <- NULL
    result <- result[order(result$group),
                     c("group", "n", "events", "mean", "min", "max",
                       "prob", "link_value")]
  } else {
    splits <- split(df, list(df$by, df$group))
    result_list <- lapply(splits, function(d) {
      if (nrow(d) == 0) return(NULL)
      r <- .calibrate_group(d)
      r$by <- d$by[1]
      r$group <- d$group[1]
      r
    })
    result <- do.call(rbind, Filter(Negate(is.null), result_list))
    rownames(result) <- NULL
    result <- result[order(result$by, result$group),
                     c("group", "by", "n", "events", "mean", "min", "max",
                       "prob", "link_value")]
  }

  attr(result, "link") <- link
  attr(result, "groups") <- groups
  class(result) <- c("hzr_calibrate", "data.frame")
  result
}

#' Print method for hzr_calibrate
#'
#' @param x An `hzr_calibrate` object.
#' @param digits Number of decimal places for formatting.
#' @param ... Additional arguments (ignored).
#' @return The object \code{x} of class \code{c("hzr_calibrate", "data.frame")},
#'   invisibly. The data frame has one row per quantile group and columns:
#'   \code{group} (group index),
#'   \code{n} (group size),
#'   \code{events} (event count),
#'   \code{mean}, \code{min}, \code{max} (covariate summary within group),
#'   \code{prob} (observed event probability),
#'   \code{link_value} (transformed probability on the link scale).
#'   When stratified via the \code{by} argument, a \code{by} column is also
#'   present. Attributes: \code{"link"} (the transform applied,
#'   e.g. \code{"logit"}) and \code{"groups"} (number of quantile bins).
#' @export
print.hzr_calibrate <- function(x, digits = 3, ...) {
  lnk <- attr(x, "link")
  grp <- attr(x, "groups")
  cat("Variable calibration (", lnk, " link, ", grp, " groups)\n",
      sep = "")
  if ("by" %in% names(x)) {
    cat("Stratified by:", paste(unique(x$by), collapse = ", "), "\n")
  }
  cat("\n")
  display <- x
  display$mean <- round(display$mean, digits)
  display$min <- round(display$min, digits)
  display$max <- round(display$max, digits)
  display$prob <- round(display$prob, digits)
  display$link_value <- round(display$link_value, digits)
  class(display) <- "data.frame"
  print(display, row.names = FALSE)
  invisible(x)
}


# =========================================================================
# hzr_nelson -- Wayne Nelson cumulative hazard estimator
# =========================================================================

#' Wayne Nelson cumulative hazard estimator with lognormal confidence limits
#'
#' Compute the Nelson-Aalen cumulative hazard estimate with lognormal
#' confidence limits. Supports weighted events for severity-adjusted
#' analyses of repeated/recurrent events.
#' This is the R equivalent of the SAS `nelsonl.sas` macro.
#'
#' Unlike `survival::survfit()` which uses the Breslow estimator with
#' Greenwood variance, this function uses the Wayne Nelson estimator
#' with lognormal confidence limits that are always non-negative.
#'
#' @param time Numeric vector of follow-up times.
#' @param event Numeric event indicator (1 = event, 0 = censored).
#' @param weight Optional numeric vector of event weights (default 1).
#'   Weights are applied only to events (censored observations contribute
#'   zero weight). Use for severity-weighted repeated events.
#' @param conf_level Confidence level for the interval (default 0.95).
#'   SAS `%NELSONT` defaults to `CLEVEL = 0.68268948`, a 1-SD (68.3%)
#'   interval, so a band reproduced at this function's default is about 1.96
#'   times wider than the SAS one. Pass `conf_level = 2 * stats::pnorm(1) - 1`
#'   to match. Same convention as [hzr_kaplan()].
#'
#' @return A data frame with one row per unique event time and columns:
#' \describe{
#'   \item{time}{Event time.}
#'   \item{n_risk}{Number at risk.}
#'   \item{n_event}{Number of events at this time.}
#'   \item{weight_sum}{Sum of event weights at this time.}
#'   \item{cumhaz}{Nelson cumulative hazard estimate.}
#'   \item{std_err}{Standard error.}
#'   \item{cl_lower}{Lower lognormal confidence limit.}
#'   \item{cl_upper}{Upper lognormal confidence limit.}
#'   \item{hazard}{Interval hazard rate.}
#'   \item{cum_events}{Cumulative (weighted) event count.}
#' }
#'
#' @examples
#' data(cabgkul)
#' nel <- hzr_nelson(cabgkul$int_dead, cabgkul$dead)
#' head(nel)
#'
#' @references
#' Nelson W (1972). Theory and applications of hazard plotting for censored
#' failure data. *Technometrics* 14(4):945--966.
#' \doi{10.1080/00401706.1972.10488991}
#'
#' Aalen O (1978). Nonparametric inference for a family of counting processes.
#' *Ann Statist* 6(4):701--726. \doi{10.1214/aos/1176344247}
#' @seealso [hzr_kaplan()] for survival estimation.
#' @export
hzr_nelson <- function(time, event, weight = NULL, conf_level = 0.95) {
  if (!is.numeric(time) || !is.numeric(event)) {
    stop("'time' and 'event' must be numeric vectors.", call. = FALSE)
  }
  n <- length(time)
  if (length(event) != n) {
    stop("'time' and 'event' must have the same length.", call. = FALSE)
  }
  if (is.null(weight)) weight <- rep(1, n)
  if (length(weight) != n) {
    stop("'weight' must have the same length as 'time'.", call. = FALSE)
  }
  if (conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be between 0 and 1.", call. = FALSE)
  }

  z_alpha <- stats::qnorm(0.5 + 0.5 * conf_level)

  # Effective weight: weight * event (censored get 0)
  e_wght <- weight * event

  # Sort by time

  ord <- order(time)
  time_s <- time[ord]
  event_s <- event[ord]
  e_wght_s <- e_wght[ord]

  # Collapse to unique times
  u_times <- sort(unique(time_s[event_s == 1]))
  if (length(u_times) == 0) {
    out <- data.frame(time = numeric(0), n_risk = numeric(0),
                      n_event = numeric(0), weight_sum = numeric(0),
                      cumhaz = numeric(0), std_err = numeric(0),
                      cl_lower = numeric(0), cl_upper = numeric(0),
                      hazard = numeric(0), cum_events = numeric(0))
    class(out) <- c("hzr_nelson", "data.frame")
    return(out)
  }

  out_n <- length(u_times)
  n_risk <- numeric(out_n)
  n_event_out <- numeric(out_n)
  weight_sum <- numeric(out_n)
  cumhaz <- numeric(out_n)

  # Single pass: compute cumhaz, variance, and lognormal CL together
  std_err <- numeric(out_n)
  cl_lower <- numeric(out_n)
  cl_upper <- numeric(out_n)

  run_i_nrisk <- 0
  run_it <- 0
  cum_dist <- 0

  for (k in seq_along(u_times)) {
    t_k <- u_times[k]
    n_risk[k] <- sum(time_s >= t_k)
    at_time <- time_s == t_k & event_s == 1
    n_event_out[k] <- sum(at_time)
    weight_sum[k] <- sum(e_wght_s[at_time])

    # Nelson estimator: dist = sum(weight) / n_risk
    dist_k <- if (n_risk[k] > 0) weight_sum[k] / n_risk[k] else 0
    cum_dist <- cum_dist + dist_k
    cumhaz[k] <- cum_dist

    # Variance and lognormal CL (running accumulators)
    if (n_risk[k] > 0) run_i_nrisk <- run_i_nrisk + 1 / n_risk[k]
    run_it <- run_it + n_event_out[k]

    if (run_it > 0 && cum_dist > 0) {
      var_cef <- run_i_nrisk * cum_dist / run_it
      std_err[k] <- sqrt(var_cef)

      sigma2 <- log(run_i_nrisk / (run_it * cum_dist) + 1)
      sigma <- sqrt(sigma2)
      mu_ln <- log(cum_dist) - sigma2 / 2

      cl_upper[k] <- exp(mu_ln + z_alpha * sigma)
      cl_lower[k] <- exp(mu_ln - z_alpha * sigma)
    }
  }

  # Interval hazard
  lag_cumhaz <- c(0, cumhaz[-out_n])
  lag_time <- c(0, u_times[-out_n])
  delta_t <- u_times - lag_time
  hazard <- rep(NA_real_, out_n)
  idx <- delta_t > 0
  hazard[idx] <- (cumhaz[idx] - lag_cumhaz[idx]) / delta_t[idx]

  result <- data.frame(
    time       = u_times,
    n_risk     = n_risk,
    n_event    = n_event_out,
    weight_sum = weight_sum,
    cumhaz     = cumhaz,
    std_err    = std_err,
    cl_lower   = cl_lower,
    cl_upper   = cl_upper,
    hazard     = hazard,
    cum_events = cumsum(n_event_out)
  )

  class(result) <- c("hzr_nelson", "data.frame")
  result
}

#' @rdname hzr_nelson
#' @param x An `hzr_nelson` object.
#' @param digits Number of decimal places for formatting.
#' @param ... Additional arguments (ignored).
#' @export
print.hzr_nelson <- function(x, digits = 4, ...) {
  cat("Nelson cumulative hazard estimate with lognormal CL\n")
  cat("Events:", sum(x$n_event), " | Time points:", nrow(x), "\n\n")
  display <- x
  for (col in c("cumhaz", "std_err", "cl_lower", "cl_upper", "hazard")) {
    display[[col]] <- round(display[[col]], digits)
  }
  class(display) <- "data.frame"
  print(utils::head(display, 20), row.names = FALSE)
  if (nrow(display) > 20) cat("... (", nrow(display) - 20, " more rows)\n")
  invisible(x)
}


# =========================================================================
# hzr_bootstrap -- Bootstrap inference for hazard models
# =========================================================================

#' Resolve parameter names for a bootstrap replicate's fitted theta
#'
#' Shape parameters are already named in `theta`; covariate betas often
#' come through with empty names. Covariate coefficients occupy the last
#' `ncol(x)` positions of theta; fill any blanks within that block from
#' the design matrix column names by relative index, so downstream pivots
#' (e.g. `reshape(wide)`) get a distinct column per covariate, even when
#' some betas are already named and others are not.
#'
#' @param fit_obj A fitted `hazard`-like object (has `$fit$theta` and
#'   `$data$x`).
#' @return Character vector of resolved parameter names, same length as
#'   `fit_obj$fit$theta`.
#' @keywords internal
#' @noRd

.hzr_bootstrap_param_names <- function(fit_obj) {
  theta <- fit_obj$fit$theta
  param_names <- names(theta)
  if (is.null(param_names)) {
    param_names <- character(length(theta))
  }
  if (!is.null(fit_obj$data$x)) {
    x_names <- colnames(fit_obj$data$x)
    p <- ncol(fit_obj$data$x)
    n_theta <- length(param_names)
    if (!is.null(x_names) && p > 0L && n_theta >= p) {
      cov_idx <- seq.int(n_theta - p + 1L, n_theta)
      blank_in_block <- !nzchar(param_names[cov_idx])
      param_names[cov_idx[blank_in_block]] <- x_names[blank_in_block]
    }
  }
  still_blank <- !nzchar(param_names)
  if (any(still_blank)) {
    param_names[still_blank] <- paste0("param_", which(still_blank))
  }
  param_names
}

#' Whether a fit's likelihood is flat or still rising past its estimate
#'
#' Under separation (say, no events at one level of a factor) the maximum is
#' at infinity. The optimizer stops where the slope has fallen below its
#' tolerance and reports `converged = TRUE` with a small gradient, so every
#' convergence test passes (#654). At a genuine maximum the log-likelihood
#' falls along any ray out of the estimate. Three kinds of ray are tried,
#' each in both senses where its sign is not given:
#'
#' * each free coefficient, stepped away from zero far enough to move the
#'   linear predictor (the log hazard, or log time for the lognormal and
#'   log-logistic) by up to `step`, so the test does not depend on the
#'   covariate's units, and at least `n_sd` standard errors (from the
#'   curvature below) so one extreme row cannot shrink the step to nothing;
#' * with a finite `vcov`, the direction of largest variance over every free
#'   parameter, stepped `n_sd` standard deviations but no further than a
#'   coefficient's ray would go, because rounding in that direction grows
#'   with the step;
#' * without one, which at separation is the usual case, the flattest
#'   direction of a central-difference Hessian of the log-likelihood, as far
#'   as a coefficient's ray.
#'
#' The last two catch a separation along a combination: no events at a
#' factor's reference level sends the intercept to -Inf and the other levels'
#' coefficients to +Inf, flat only together. The Weibull `mu`, a positive
#' rate, is stepped as `log(mu)`, where that run is linear. A multiphase
#' phase's `log_mu` also counts as a coefficient on a column of ones, since
#' a phase with no events of its own sends it to -Inf alone.
#'
#' A ray along which the log-likelihood does not fall by more than `tol` is
#' reported. So is a rank-deficient design, checked first and exactly: a
#' column of zeros (a factor level absent from a resample) or one that is a
#' combination of others. Its estimates are not determined by the data.
#'
#' A conserved `log_mu` is free in `fixed_mask` since #652, so the rays step
#' it like any other free parameter rather than re-deriving it by
#' Conservation of Events. A ray therefore leaves the conserved fit's
#' constraint, and it can also run flat where a phase has been switched off
#' (`log_mu` near -Inf).
#'
#' @param fit_obj A fitted `hazard` object.
#' @param step Largest change in any row's linear predictor along a
#'   coefficient's ray.
#' @param n_sd Standard errors or deviations to step.
#' @param tol Fall in the log-likelihood below which a ray counts as flat.
#' @param without Names of multiphase phases to leave out: their parameters
#'   are held, so the verdict is on the others (#662).
#' @return `TRUE` or `FALSE`.
#' @keywords internal
#' @noRd
.hzr_monotone_likelihood <- function(fit_obj, step = 10, n_sd = 3,
                                     tol = 1e-4, without = character(0)) {
  theta <- unname(fit_obj$fit$theta)
  prepared <- .hzr_evaluate_prepare(fit_obj)
  if (length(theta) != prepared$n_par) {
    return(FALSE)
  }
  multiphase <- identical(fit_obj$spec$dist, "multiphase")
  # The rays run in phi, where the Weibull mu is log(mu).
  log_mu <- identical(fit_obj$spec$dist, "weibull")
  if (log_mu && !isTRUE(theta[1L] > 0)) {
    return(FALSE)
  }
  phi <- theta
  if (log_mu) phi[1L] <- log(theta[1L])
  ll_phi <- function(f) {
    if (log_mu) f[1L] <- exp(f[1L])
    .hzr_logl_at_raw(fit_obj, f, prepared)
  }
  # The log-likelihood, and every fall along a ray, scales with the weights,
  # while the maximum does not move: `tol` is per unit of mean weight, so
  # rescaling every weight leaves the verdict as it was.
  w <- prepared$weights
  if (length(w) && all(is.finite(w)) && mean(w) > 0) {
    tol <- tol * mean(w)
  }
  # And with the event weights' units (#840).
  tol <- tol * .hzr_event_weight_scale(prepared$event_weights,
                                       prepared$status, w)
  ll0 <- ll_phi(phi)
  if (!isTRUE(is.finite(ll0))) {
    # Every finite ray would read as no worse.
    return(FALSE)
  }
  fixed <- as.logical(fit_obj$fit$fixed_mask)
  if (length(fixed) != length(theta)) {
    fixed <- rep(FALSE, length(theta))
  }
  free <- !fixed %in% TRUE
  if (length(without)) {
    free[unlist(.hzr_split_theta(seq_along(theta), prepared$phases,
                                 prepared$covariate_counts)[without])] <- FALSE
  }
  if (!any(free)) {
    return(FALSE)
  }
  fi <- which(free)

  # The coefficients, and each multiphase phase's log_mu: positions in phi
  # and design columns.
  n <- length(prepared$time)
  if (multiphase) {
    pos <- .hzr_split_theta(seq_along(theta), prepared$phases,
                            prepared$covariate_counts)
    idx <- unlist(lapply(names(pos), function(nm) {
      c(pos[[nm]][1L],
        utils::tail(pos[[nm]], prepared$covariate_counts[[nm]]))
    }))
    block <- rep(names(pos), vapply(names(pos), function(nm) {
      1L + as.integer(prepared$covariate_counts[[nm]])
    }, integer(1)))
    design <- do.call(cbind, lapply(names(pos), function(nm) {
      m <- prepared$x_list[[nm]]
      cbind(1, if (is.null(m)) matrix(0, n, 0L) else m)
    }))
  } else {
    k <- if (is.null(prepared$x)) 0L else ncol(prepared$x)
    idx <- utils::tail(seq_along(theta), k)
    design <- if (k) prepared$x else matrix(0, n, 0L)
    block <- rep("x", k)
  }

  # A rank-deficient design is exactly flat along its null direction, which
  # no ray finds reliably: a column of zeros (a factor level absent from a
  # resample) leaves its coefficient where it started, and an exact
  # combination of columns is found only to rounding. Each multiphase phase
  # is its own block; a single distribution's intercept is a column of ones.
  # Checked before fixed_mask is applied: a user cannot fix a log_mu or a
  # coefficient. Since #652 a conserved log_mu is free there too, so only an
  # object saved before #652 marks one fixed, and it is still a parameter
  # the data determine, which Conservation of Events re-solves.
  for (b in split(seq_len(ncol(design)), block)[setdiff(unique(block), without)]) {
    m <- design[, b, drop = FALSE]
    if (!multiphase && free[1L]) m <- cbind(1, m)
    if (qr(m)$rank < ncol(m)) {
      return(TRUE)
    }
  }

  keep <- free[idx]
  idx <- idx[keep]
  design <- design[, keep, drop = FALSE]
  # The whole linear predictor, intercept included: along a combined
  # direction an offset covariate's move nearly cancels the intercept's, and
  # sizing on the covariate alone shrinks the step to nothing. The Weibull
  # log(mu) enters as nu * log(mu); the other families' intercepts add.
  w_int <- if (log_mu) theta[2L] else 1
  reach_len <- function(dir) {
    lp <- if (length(idx)) design %*% dir[idx] else 0
    if (!multiphase && free[1L]) lp <- lp + w_int * dir[1L]
    reach <- max(abs(lp))
    if (is.finite(reach) && reach > 0) step / reach else NA_real_
  }

  # Curvature of -logL over the free parameters on the phi scale: the
  # inverse of vcov (by the delta method for the Weibull log(mu)), or a
  # central-difference Hessian when vcov is not finite, which at separation
  # is the usual case: inverting the Hessian is what fails.
  v <- fit_obj$fit$vcov
  v_ok <- is.matrix(v) && nrow(v) == length(theta) &&
    all(is.finite(v[free, free]))
  if (v_ok) {
    if (log_mu) {
      jac <- c(1 / theta[1L], rep(1, length(theta) - 1L))
      v <- v * outer(jac, jac)
    }
    v <- v[free, free, drop = FALSE]
    curv <- tryCatch(solve(v), error = function(e) NULL)
  } else {
    # A coefficient's difference step moves no row's linear predictor by
    # more than 1e-3: one extreme row would otherwise overflow exp().
    h <- 1e-4 * pmax(1, abs(phi[fi]))
    col <- match(fi, idx)
    for (j in which(!is.na(col))) {
      s <- max(abs(design[, col[j]]))
      if (is.finite(s) && s > 0) h[j] <- min(h[j], 1e-3 / s)
    }
    unit <- function(j, size) {
      d <- numeric(length(phi))
      d[fi[j]] <- size
      d
    }
    curv <- matrix(0, length(fi), length(fi))
    for (j in seq_along(fi)) {
      for (l in seq_len(j)) {
        a <- unit(j, h[j])
        b <- unit(l, h[l])
        curv[j, l] <- curv[l, j] <- -(
          ll_phi(phi + a + b) - ll_phi(phi + a - b) -
            ll_phi(phi - a + b) + ll_phi(phi - a - b)
        ) / (4 * h[j] * h[l])
      }
    }
  }
  if (!is.null(curv) && !all(is.finite(curv))) {
    curv <- NULL
  }
  curv_along <- function(dir) {
    if (is.null(curv)) NA_real_ else drop(dir[fi] %*% curv %*% dir[fi])
  }

  flat_along <- function(dir, len, below = tol) {
    if (!is.finite(len) || len <= 0) {
      return(FALSE)
    }
    any(vapply(c(1, -1), function(s) {
      ll <- ll_phi(phi + s * len * dir)
      isTRUE(is.finite(ll) && ll0 - ll < below)
    }, logical(1)))
  }

  for (i in idx) {
    if (phi[i] == 0) next
    dir <- sign(phi[i]) * (seq_along(phi) == i)
    len <- reach_len(dir)
    c_i <- curv_along(dir)
    if (isTRUE(c_i > 0)) {
      len <- max(len, n_sd / sqrt(c_i), na.rm = TRUE)
    }
    if (flat_along(dir, len)) {
      return(TRUE)
    }
  }

  # The direction of largest variance, or of least curvature, at most
  # n_sd standard deviations and no further than a coefficient's ray:
  # rounding in that direction grows with the step.
  dir <- numeric(length(phi))
  if (v_ok) {
    ev <- eigen(v, symmetric = TRUE)
    if (!(ev$values[1L] > 0)) {
      return(FALSE)
    }
    dir[fi] <- ev$vectors[, 1L]
    sd_dir <- sqrt(ev$values[1L])
  } else {
    if (is.null(curv)) {
      return(FALSE)
    }
    ev <- eigen(curv, symmetric = TRUE)
    dir[fi] <- ev$vectors[, length(fi)]
    c_min <- ev$values[length(fi)]
    sd_dir <- if (c_min > 0) 1 / sqrt(c_min) else Inf
  }
  len <- min(n_sd * sd_dir, reach_len(dir), na.rm = TRUE)
  # One extreme row sets the reach, so the step can fall to a small fraction
  # of a standard deviation, where a genuine maximum falls by less than `tol`
  # too: x = -9999 on one censored row gave a step of 1e-3 against a
  # standard deviation of 0.086, and a fall of 6.7e-5 (#662). That is the
  # fall the curvature predicts, 0.5 * (len / sd)^2, so the ray is flat only
  # if it falls by less than half of that as well. Along a separation the
  # ray falls far less than the curvature predicts, or rises, so the flat
  # verdict stands: pushed 10 units deeper by hand, both senses of the
  # reference-level fixture fell about 20 times less than the threshold.
  # The prediction and the fall both scale with the weights. The prediction
  # comes from the fit's own vcov only: the finite-difference Hessian's
  # smallest eigenvalue is rounding noise along a flat direction, zero on
  # one platform and a small positive number on another, and a prediction
  # read from it is noise too. Without vcov, or at zero curvature, `tol`
  # alone decides, as before #662.
  expect <- 0.5 * (len / sd_dir)^2
  if (!v_ok || !is.finite(sd_dir)) {
    return(flat_along(dir, len))
  }
  # A larger outlier shrinks the step until even the predicted fall is lost
  # to rounding: x = -1e10 gave a step of 1e-9 and a prediction of 2.5e-17
  # against a log-likelihood of -200. Such a ray cannot tell a maximum from
  # a flat run, so it does not report one. The coefficient rays, which have
  # a floor of n_sd standard errors, have already been read.
  if (expect < 1024 * .Machine$double.eps * abs(ll0)) {
    return(FALSE)
  }
  flat_along(dir, len, min(tol, expect / 2))
}

#' The phases of a multiphase fit that contribute no events
#'
#' A phase the data do not support sends its `log_mu` to -Inf (#662). Read as
#' its expected events over the fitted rows, which does not depend on the
#' units of time or of a covariate: under 1e-3 of an event, per unit of mean
#' weight.
#' @param fit_obj A fitted `hazard` object.
#' @return The phases' names, never all of them; `character(0)` for a fit of
#'   one distribution.
#' @noRd
.hzr_vanished_phases <- function(fit_obj) {
  if (!identical(fit_obj$spec$dist, "multiphase")) return(character(0))
  d <- .hzr_evaluate_prepare(fit_obj)
  # As Conservation of Events counts them: at the interval's upper bound, less
  # what had accrued at a delayed entry.
  cumhaz <- function(t) {
    .hzr_multiphase_cumhaz(t, fit_obj$fit$theta, d$phases, d$covariate_counts,
                           d$x_list, per_phase = TRUE)
  }
  h <- cumhaz(.hzr_coe_time(d$time, d$status, d$time_upper))
  entry <- .hzr_multiphase_entry(d$time, d$status, d$time_lower)
  h0 <- if (any(entry > 0)) cumhaz(entry)
  w <- d$weights %||% rep(1, length(d$time))
  events <- vapply(names(d$phases), function(nm) {
    before <- if (is.null(h0)) 0 else ifelse(entry > 0, h0[[nm]], 0)
    sum(w * (h[[nm]] - before)) / mean(w)
  }, 0)
  gone <- names(events)[events < 1e-3 & is.finite(events)]
  if (length(gone) == length(events)) character(0) else gone
}

#' Why a bootstrap refit's return value is not a fit, if it is not
#'
#' `hzr_bootstrap()` reads `$fit$objective` and `$fit$theta` off each
#' replicate's refit. `$` on an atomic vector is an error, and a list without
#' `fit` reads as a missing objective, so both are named here instead (#333,
#' #343). `hazard()` never returns either; a stored call rewritten to another
#' function can.
#'
#' @param x The refit's return value.
#' @return `NULL`, or a character scalar naming what `x` is.
#' @keywords internal
#' @noRd
.hzr_bootstrap_not_a_fit <- function(x) {
  # The reason is a key hzr_bootstrap() tallies, so the article is chosen by
  # the class's first letter rather than dropped: every existing key ("a
  # numeric", "a list", "a data.frame") stays as it was, and only a
  # vowel-initial class ("an integer") changes (ledger item 2).
  cls <- class(x)[1L]
  a <- if (grepl("^[aeiouAEIOU]", cls)) "an " else "a "
  if (!is.list(x)) {
    return(paste0("refit returned ", a, cls, ", not a fit object"))
  }
  if (!is.list(x$fit)) {
    return(paste0("refit returned ", a, cls,
                  " with no `fit`, not a fit object"))
  }
  NULL
}

#' Formulas of a fit that no longer build the design it was fitted on
#'
#' Rebuilds the response, the global design and each phase's own design on
#' the fit's data and compares them with the ones the fit stored. A part that
#' cannot be compared is passed over: one the fit did not store, one whose
#' formula stops (every refit then fails, and says why), and, for a fit
#' saved without the rows it used, a phase design with another number of rows.
#'
#' @param object A fitted `hazard` object.
#' @param stored Its resolved global formula, or `NULL` for a vector fit.
#' @param data The fit's data frame, or the list it was given.
#' @return Character vector describing the formulas that differ.
#' @keywords internal
#' @noRd
.hzr_changed_design <- function(object, stored, data) {
  quietly <- function(expr) {
    tryCatch(suppressWarnings(expr), error = function(e) NULL)
  }
  differs <- function(now, then) {
    !isTRUE(all.equal(unname(now), unname(then), check.attributes = FALSE)) ||
      !identical(colnames(now), colnames(then))
  }
  changed <- character()
  parsed <- if (!is.null(stored)) quietly(.hzr_parse_formula(stored, data))
  if (!is.null(parsed)) {
    parts <- c("time", "status", "time_lower", "time_upper", "x")
    # A stored NULL is a model without covariates or entry times, not a
    # missing record.
    parts <- intersect(parts, names(object$data))
    # With a formula in every phase, the global covariates are in no phase.
    if (identical(object$spec$dist, "multiphase") &&
          !any(vapply(object$spec$phases, function(ph) is.null(ph$formula),
                      logical(1)))) {
      parts <- setdiff(parts, "x")
    }
    if (any(vapply(parts, function(a) {
      differs(parsed[[a]], object$data[[a]])
    }, logical(1)))) {
      changed <- "the model formula"
    }
  }
  phases <- Filter(function(ph) inherits(ph$formula, "formula"),
                   object$spec$phases)
  # The rows the fit used: one missing a value in any phase is dropped.
  used <- object$fit$rows_used
  # hazard() also takes `data` as a list, which has no nrow().
  n_rows <- nrow(data) %||% length(object$data$time)
  missing_now <- logical(n_rows)
  for (nm in names(phases)) {
    then <- object$fit$x_list[[nm]]
    now <- quietly(.hzr_formula_design(phases[[nm]]$formula, data)$x)
    if (is.null(now)) {
      # Not every phase can be read, so nor can the rows they drop together.
      missing_now[] <- TRUE
      next
    }
    complete <- stats::complete.cases(now)
    missing_now <- missing_now | !complete
    if (is.null(then)) next
    now <- now[if (length(used) == nrow(now)) used else complete, ,
               drop = FALSE]
    if (nrow(now) == nrow(then) && differs(now, then)) {
      changed <- c(changed, paste0("the formula of phase '", nm, "'"))
    }
  }
  # A row dropped for a missing value that is no longer missing would come
  # back in a refit, though the rows compared above still match.
  if (length(changed) == 0L && length(used) == n_rows &&
        any(!used & !missing_now)) {
    changed <- "a phase formula"
  }
  changed
}

# What .hzr_changed_design() found, as the start of an error message.
.hzr_changed_design_message <- function(changed) {
  paste0("evaluated on the data the fit kept, ",
         paste(changed, collapse = " and "), " no longer ",
         if (length(changed) == 1L) "gives" else "give",
         " the values the model was fitted to. Something it reads, such as ",
         "a cutoff, a helper function or `options(\"contrasts\")`, has ",
         "changed since the fit; or it gives new values each time, as a term ",
         "with `jitter()` does and a column of `data` would not; or an ",
         "earlier version of this package read the formula differently.")
}

# hzr_bootstrap(id =) as one value per row of the fit's `data` (or, without
# a `data` frame, per stored row). A character scalar names a column of
# `data`; anything else is the identifier vector itself (#667).
.hzr_bootstrap_resolve_id <- function(id, orig_data, n_obs) {
  if (is.null(id)) return(NULL)
  if (is.character(id) && length(id) == 1L && n_obs != 1L) {
    if (is.null(orig_data)) {
      stop("hzr_bootstrap(id = \"", id, "\") names a column, but this fit ",
           "stores no `data` frame to look it up in. Pass the identifier ",
           "vector itself, one value per row.", call. = FALSE)
    }
    if (!id %in% names(orig_data)) {
      stop("hzr_bootstrap(id = \"", id, "\"): no column '", id, "' in the ",
           "fit's `data`.", call. = FALSE)
    }
    id <- orig_data[[id]]
  }
  if (length(id) != n_obs) {
    stop("hzr_bootstrap(id =) needs one value per row of the data stored on ",
         "the fit (", n_obs, "), not ", length(id), ". That leaves out rows ",
         "at time 0 but keeps rows with a missing covariate, so pass the ",
         "column name, id = \"<column>\", which is looked up in the stored ",
         "rows.", call. = FALSE)
  }
  if (anyNA(id)) {
    stop("hzr_bootstrap(id =) has ", sum(is.na(id)), " missing value(s); ",
         "every row must name its patient.", call. = FALSE)
  }
  id
}

# One replicate's row index. With `id`, draws patients with replacement and
# keeps every row of each one drawn, as SAS %HAZBOOT does under `_TVC=1`
# (bootstrap.hazard.sas): a patient drawn k times contributes k copies of each
# of its rows, and `fraction` counts patients. Without `id`, rows are drawn.
.hzr_bootstrap_index <- function(n_obs, fraction, id = NULL) {
  if (is.null(id)) {
    return(sample.int(n_obs, size = max(1L, as.integer(n_obs * fraction)),
                      replace = TRUE))
  }
  # Group on the ids present, by exact value. split(, id) would count a
  # factor's unused levels as patients that contribute no rows, so the number
  # drawn varied by replicate, and it compares numeric ids as 15-digit text.
  rows_of <- split(seq_len(n_obs), match(id, unique(id)))
  n_id <- length(rows_of)
  drawn <- sample.int(n_id, size = max(1L, as.integer(n_id * fraction)),
                      replace = TRUE)
  unlist(rows_of[drawn], use.names = FALSE)
}

# Does a fit's stored data carry genuine counting-process entry times, the
# sign that its rows may be patient segments rather than patients? `fd` is
# `object$data`: `time`, `status` (-1 left, 0 right, 1 event, 2 interval) and
# `time_lower`, which is NULL when none was given.
.hzr_bootstrap_has_entry <- function(fd) {
  if (is.null(fd$time_lower)) return(FALSE)
  # hazard()'s genuine-entry rule: on status 0/1 rows, 0 < time_lower < time.
  # On status 2 rows time_lower is an interval bound, not an entry.
  any(fd$status %in% c(0, 1) & fd$time_lower > 0 & fd$time_lower < fd$time,
      na.rm = TRUE)
}

#' Bootstrap resampling for hazard model coefficients
#'
#' Resample data with replacement, refit the hazard model on each
#' replicate, and accumulate coefficient distributions. Returns a tidy
#' data frame of per-replicate estimates with summary statistics.
#' This is the R equivalent of the SAS `bootstrap.hazard.sas` macro.
#'
#' When `scope` is supplied, each replicate instead runs a fresh
#' [hzr_stepwise()] selection on the resampled data, starting from a refit
#' of `object`'s own model there, instead of refitting `object`'s exact
#' formula. The shapes are fixed in that refit only where `object` fixes
#' them. This is the R equivalent of the SAS `%HAZBOOT` macro: fit the
#' hazard shape with no covariates, fix it with `hzr_phase(..., fixed =
#' "shapes")`, and pass that fit as `object`; the screen then counts how
#' often each candidate covariate enters the model. `summary$pct` then reports the selection
#' frequency across replicates, and `summary$mean`/`sd`/`ci_*` describe the
#' coefficient distribution conditional on selection.
#'
#' A replicate in which any fit (the base refit, a stepwise refit or the final
#' fit) may not be a maximum, by the rule [hazard()] warns on with class
#' `"hzr_possible_false_maximum"`, is counted, and `hzr_bootstrap()` warns
#' once with that count. Such replicates are kept in the pooled results.
#' Two more kinds of replicate are counted, warned about once and kept in the
#' same way: one whose base refit or final fit stopped on `nlm()` code 4 or 5
#' and failed the relative-gradient test, and, in selection mode, one whose
#' screen had a candidate refit fail, so that candidate was never tested.
#'
#' Every replicate refits the model `object` was fitted with: its stored
#' `phases`, `dist`, `time_windows`, `objective` and starting values, and the
#' formula it was given, even if you have since reused a variable that held
#' one of them. If
#' something a formula reads, such as `cutoff` in `age > cutoff`, has changed
#' so that the formula no longer builds the design `object` was fitted to,
#' `hzr_bootstrap()` stops and names the formula. A fit saved by version 1.4.2
#' or earlier did not keep its starting values. If a fit made at top level was
#' given them by name or as an expression, such as `theta = th` or
#' `theta = st$theta`, each replicate reads `th` or `st` again, so refit the
#' model or leave that variable unchanged.
#'
#' @param object A fitted `hazard` object (with `fit = TRUE`).
#' @param n_boot Integer: number of bootstrap replicates (default 200).
#' @param fraction Numeric in (0, 1]: fraction of data to sample per
#'   replicate (default 1.0 for full bootstrap; < 1 for bagging).
#' @param seed Optional integer random seed for reproducibility. When
#'   supplied, the call runs `set.seed(seed)` and resamples from there, so
#'   the same seed gives the same replicates. This sets the session's
#'   random number stream, as `set.seed()` would: after the call it
#'   continues from where the bootstrap's draws left it, not from where it
#'   was before. To keep a stream of your own, save `.Random.seed` before
#'   the call and restore it after, or use `withr::with_preserve_seed()`.
#'   Pass `NULL` (the default) to resample from the caller's current
#'   stream instead, which the bootstrap then advances as it draws.
#' @param verbose Logical; if `TRUE`, display a text progress bar over the
#'   `n_boot` replicates (via [utils::txtProgressBar()]).
#' @param scope **Experimental.** Candidate variable scope for embedded
#'   stepwise selection during each bootstrap replicate. The argument and the
#'   shape of the object it returns may change in a future release; see the
#'   "Selection mode is experimental" section below. `NULL` (default)
#'   preserves the
#'   original fixed-formula bootstrap: every replicate refits `object`'s
#'   exact model, and `summary$pct` is ~100 unless replicates fail or a
#'   phase vanishes in some. When supplied (a
#'   one-sided formula, character vector, or, for multiphase fits, a
#'   named list of one-sided formulas keyed by phase, matching
#'   [hzr_stepwise()]'s `scope`; a two-sided formula is an error), each
#'   replicate runs a fresh
#'   [hzr_stepwise()] selection instead; see Details.
#' @param criterion Entry / retention rule passed through to
#'   [hzr_stepwise()] on each replicate when `scope` is supplied; with
#'   `scope = NULL`, a value other than the default is an error. One of
#'   `"score"` (default), `"wald"`, or `"aic"`.
#'   `"score"` reproduces C/SAS HAZARD's `SELECTION` statistic and needs no
#'   per-candidate refit, which is what makes a bootstrap screen over many
#'   candidates tractable. Following SAS, the variance used during
#'   *selection* is approximate (shaping-parameter covariances are ignored);
#'   final-model standard errors are unaffected. For single-distribution
#'   fits, `"score"` computes the observed information numerically via the
#'   suggested \pkg{numDeriv} package and errors if it is not installed; a
#'   multiphase fit uses the analytic Hessian instead, and needs
#'   \pkg{numDeriv} only when any row is left- or interval-censored, where
#'   the analytic Hessian declines.
#'   See [hzr_stepwise()].
#' @param direction,slentry,slstay,max_steps,max_move,force_in,force_out
#'   Passed through to [hzr_stepwise()] on each replicate when `scope` is
#'   supplied. With `scope = NULL` nothing reads them, so a value other than
#'   the default is an error; the default's own value is accepted, whether or
#'   not it was passed, so that a wrapper forwarding its defaults still
#'   works.
#'   `direction = "backward"` with a non-empty `scope` is an error too: a
#'   backward screen does not read `scope`. For a backward screen on each
#'   replicate, pass an empty scope such as `~ 1`. See [hzr_stepwise()] for
#'   definitions and defaults.
#' @param id Optional patient identifier, for data with more than one row per
#'   patient, such as time-varying covariates in counting-process form
#'   (`Surv(start, stop, event)` or `time_lower =`). Either the name of a
#'   column of the fit's `data`, or a vector with one value per row of the
#'   data stored on the fit. Prefer the column name: the stored data leave out
#'   rows at time 0 but keep rows with a missing covariate, which the fit did
#'   not use, so a vector built from the original data, or from the rows the
#'   fit used, can be the wrong length. When
#'   given, each replicate draws patients with replacement and keeps every row
#'   of each patient drawn, so a patient drawn twice contributes all of its
#'   rows twice, and `fraction` counts patients rather than rows. This is SAS
#'   `%HAZBOOT` with `_TVC=1, _IDVAR=`. The default, `NULL`, resamples rows,
#'   which treats each row as a patient: it splits a patient's segments across
#'   replicates when they are not. A fit with entry times and no `id` draws a
#'   warning saying so, because the rows may not be patients; with one row per
#'   patient (plain left truncation), the warning can be ignored.
#' @param ... Additional arguments forwarded to [hzr_stepwise()] (e.g.
#'   `control = list(maxit = 500)`, which every `dist` reads) when `scope`
#'   is supplied. Only `control` and an `objective` equal to the fit's are
#'   forwarded. `trace` is accepted and ignored, since each replicate's screen
#'   runs quietly; use `verbose` for progress. Any other name is an error, and
#'   so is any `...` argument without `scope`.
#'
#' @section Selection mode is experimental:
#'
#' Everything reached through `scope` (the selection arguments, and the
#' `summary$pct` selection frequencies they produce) is new and should be
#' treated as unstable. The fixed-formula bootstrap (`scope = NULL`) is not
#' affected and has been stable since 0.9.3.
#'
#' Two reasons to expect change. The first is that the design is still being
#' read off real runs rather than settled in advance: production screens have
#' already moved the defaults once and turned up several ways a screen could
#' report success while selecting nothing.
#'
#' The second is scale, and it is the one to plan around. A screen over a
#' large candidate pool runs for hours, and this function writes nothing
#' until its final replicate, so a run that dies late loses everything. There
#' is no built-in way to split one screen across processes and combine the
#' parts. If you are running at that scale, drive `hzr_bootstrap()` in chunks
#' from your own script and pool the replicates yourself: deriving each
#' chunk's seed from its chunk number, offsetting replicate ids so a variable
#' selected in two chunks is not counted once, and recomputing frequencies
#' from the pooled replicates rather than averaging across chunks. Whatever
#' eventually covers that inside the package may well change this function's
#' interface.
#'
#' @return A list with class `"hzr_bootstrap"` containing:
#' \describe{
#'   \item{replicates}{Data frame with columns `replicate`, `parameter`,
#'     `estimate` and `restarted`, one row per parameter per successful
#'     replicate. `restarted` is `TRUE` on every row of a replicate whose fit
#'     ran a shape parameter to a limit and was rescued by a restart, so its
#'     estimates are the restart's.}
#'   \item{summary}{Data frame with columns `parameter`, `n`, `pct`,
#'     `mean`, `sd`, `min`, `max`, `ci_lower`, `ci_upper`, one row per
#'     parameter. In `mode = "select"`, `pct` is the selection frequency
#'     and the other statistics are conditional on selection. A free
#'     parameter whose `sd` is 0, to within rounding, across two or more
#'     replicates draws a warning naming it: the replicates did not
#'     re-estimate it. Parameters the fit holds fixed are exempt: those held
#'     by `hzr_phase(fixed = )` and shapes a constraint derives. A conserved
#'     `log_mu` is not exempt: it is re-solved in every replicate.}
#'   \item{n_success}{Number of successfully converged replicates.}
#'   \item{n_failed}{Number of replicates that failed: the refit stopped with
#'     an error, returned something other than a fit, returned a non-finite
#'     objective or one at the optimizer's -1e10 sentinel (which stands in for
#'     a likelihood that could not be evaluated), did not converge,
#'     returned a finite objective but no parameter estimates, or reported
#'     convergence on a likelihood that is flat or still rising past its
#'     estimate. A single-distribution refit that ends where the likelihood
#'     is not defined reports no objective, so it
#'     fails as a non-finite objective, not at the sentinel (#486).}
#'   \item{failure_reasons}{Named integer vector counting why replicates
#'     failed, most common first: the refit's error message (or
#'     `"error with an empty message"`), except that a refit `hazard()`
#'     refused because a shape parameter ran to a limit is counted under one
#'     short reason such as `"limit: early.nu ran to 0"`,
#'     `"refit returned a <class>, not a fit object"` (`"an <class>"` when the
#'     class begins with a vowel; or `"... with no \code{fit}, not a fit
#'     object"`), `"refit returned no parameter
#'     estimates"`, or
#'     `"non-finite objective (did not converge)"` (the reason for a
#'     single-distribution refit that ends where the likelihood is not
#'     defined, #486), or
#'     `"objective at the optimizer's -1e10 sentinel (no log-likelihood)"`
#'     (a refit whose reported objective is still the sentinel), or
#'     `"refit did not converge (converged = FALSE)"` (a refit that reports
#'     `converged = FALSE`, including one stopped on a score that is not
#'     finite, #518), or
#'     `"likelihood flat or still rising past the estimate (not a unique finite maximum)"` (a
#'     refit that reports convergence where stepping its estimates further
#'     out, along a coefficient or the direction its standard errors or
#'     Hessian say is flattest, does not lower the log-likelihood. Under
#'     separation in the resample an estimate is at infinity; with
#'     collinear columns the estimates are finite but not determined; and a
#'     refit can also stop short of a finite maximum, with the
#'     log-likelihood still rising where it stopped (#662). Such
#'     replicates also draw a warning naming their count, #654), or, in
#'     select mode,
#'     `"base refit did not converge"` (a base refit with a non-finite
#'     objective) or `"base refit did not converge (converged = FALSE)"` (a
#'     base refit that reports `converged = FALSE`: the screen measures its
#'     candidates against the base, so the replicate is not screened).
#'     It sums to `n_failed`, and
#'     is an empty named integer vector, never `NULL`, when none failed. When
#'     every replicate fails, `hzr_bootstrap()` also warns, naming the most
#'     common reason.}
#'   \item{n_restarted}{Number of successful replicates whose first fit ran a
#'     shape parameter to a limit and was refitted from a grid of other
#'     starts, the restart winning. Such a replicate counts as a success. With
#'     a `scope`, a replicate also counts when the refit of its base model was
#'     restarted, since every candidate was measured against it. It is
#'     reported for every multiphase fit, including when it is 0, and is `NA`
#'     for any other model, which has no limit check.}
#'   \item{restart_reasons}{Named integer vector counting the restarted
#'     replicates by the limit that triggered the restart, for example
#'     `"limit: early.nu ran to 0"`, most common first. It sums to
#'     `n_restarted`, and is an empty named integer vector when none were
#'     restarted.}
#'   \item{n_vanished_replicates, vanished_phases}{The number of successful
#'     replicates in which a phase of a multiphase fit had no events left
#'     to fit, and a named integer vector counting them by phase. Such a phase's
#'     estimates are not determined, so the replicate gives none for it and
#'     keeps those of the other phases. The `n` of that phase's rows in
#'     `summary` is then below `n_success`, and their statistics describe
#'     only the resamples in which the phase was found; a phase lost from all
#'     of them has rows with `n` 0 and `NA` statistics. Refit mode only: in
#'     select mode such a replicate fails.}
#'   \item{n_uncomputable_replicates}{Select mode only: number of otherwise
#'     successful replicates whose screen stopped because no remaining
#'     candidate could be tested (its score statistic, or for a removal its
#'     Wald statistic, could not be computed), rather than because no
#'     candidate met `slentry` or `slstay`. A non-zero count means every
#'     reported selection frequency is biased: a candidate such a replicate
#'     could not test for entry counts as not selected, and one it could not
#'     test for removal as selected. A replicate that went on after deciding
#'     a variable without a Wald test (`wald_no_variance`) is not counted
#'     here unless it also stopped, and gets a warning of its own either way.
#'     Always `0` in refit mode.}
#'   \item{uncomputable_reasons}{Select mode only: named integer vector
#'     counting *why* candidate scores were unavailable, summed over every
#'     replicate. `information_indefinite` is the one to read first: it marks
#'     candidates whose effect is too large for the score test's approximation
#'     at zero, typically strong variables. Those are refit and Wald-tested
#'     automatically, so a candidate reaching this count is one whose refit
#'     also failed and which therefore went untested, understating its
#'     selection frequency. `rows_differ` (under `criterion = "aic"`) and
#'     `loglik_below_base` (under any criterion) mark entries a replicate
#'     declined without comparing them. Such an entry counts as not
#'     selected unless a later step of the same replicate tested and entered
#'     it, so these can
#'     understate a selection frequency; a warning gives how many replicates
#'     completed after declining one. The tally counts attempts, not
#'     distinct candidates. Empty in refit mode.}
#'   \item{n_nonmonotone_replicates}{Select mode only: number of otherwise
#'     successful replicates in which a forward step *lowered* the
#'     log-likelihood, or the SAS objective (see `objective_name`).
#'     Entered models are nested, so this cannot occur at the
#'     optimum; such a replicate continued from a refit that did not converge,
#'     and its later selections are pooled on the same footing as any other.
#'     Always `0` in refit mode.}
#'   \item{n_wald_fallback_replicates, n_wald_fallbacks}{Select mode only:
#'     the number of otherwise successful replicates that entered at least one
#'     variable on a Wald test instead of the score statistic, and the total
#'     number of such entries across all replicates. The score criterion
#'     declines a candidate whose observed information is indefinite at
#'     `beta = 0` (which happens when the effect is *large*), so those
#'     candidates are refit and Wald-tested rather than dropped. A high count
#'     means much of the selection was decided by a different criterion from
#'     the one requested, which matters most here: these entries drive the
#'     pooled selection frequencies on the same footing as every other.
#'     Always `0` in refit mode.}
#'   \item{n_unrep_scale_replicates}{Number of successful replicates that
#'     reported a Weibull scale `mu` that cannot be represented (`Inf`, `0`
#'     or a subnormal number), so the summary of `mu` is not usable. `0` for
#'     any other distribution.}
#'   \item{n_possible_false_max_replicates}{Number of successful replicates
#'     with a fit, the base fit or a refit, that reported convergence with a
#'     relative gradient above 1e-3, where a fit can stop well below its best
#'     log-likelihood. Their estimates are pooled with the others.}
#'   \item{n_gradient_fail_replicates}{Number of successful replicates with a
#'     fit that stopped on `nlm()` code 4 or 5 and failed the
#'     relative-gradient test, so its estimates may not be at the maximum.
#'     Pooled with the others.}
#'   \item{n_refit_failed_replicates, n_refit_stopped_replicates}{Select mode
#'     only: the number of successful replicates whose screen had a candidate
#'     refit fail, so that candidate was never tested, and how many of those
#'     screens stopped on it. Always `0` in refit mode.}
#'   \item{n_wald_untested_replicates}{Select mode only: number of successful
#'     replicates that decided a variable without a Wald test, because its
#'     variance was unavailable. Always `0` in refit mode.}
#'   \item{n_declined_replicates}{Select mode only: number of successful
#'     replicates that completed after declining a candidate entry without
#'     testing it, so its selection frequency may be understated. Always `0`
#'     in refit mode.}
#'   \item{n_flagged_replicates}{Number of successful replicates that meet
#'     at least one of the conditions counted by
#'     `n_unrep_scale_replicates`, `n_possible_false_max_replicates`,
#'     `n_gradient_fail_replicates`, `n_uncomputable_replicates`,
#'     `n_refit_failed_replicates`, `n_wald_untested_replicates`,
#'     `n_declined_replicates` or `n_nonmonotone_replicates`, each replicate
#'     counted once. A replicate can meet several, so this is not their sum.
#'     `print()` reports it.}
#'   \item{mode}{`"refit"` (fixed-formula bootstrap) or `"select"`
#'     (embedded stepwise selection).}
#'   \item{objective_name}{`"log-likelihood"`, or `"SAS objective"` when
#'     `object` was fitted with `objective = "sas"` and reads an
#'     interval-censored row, where the maximized value is not a
#'     log-likelihood. The messages and `print()` name it.}
#'   \item{scope}{Only present when `mode == "select"`: the candidate
#'     scope used.}
#'   \item{unresolved}{Only present when `mode == "select"`: the
#'     `$scope$unresolved` record of the up-front [hzr_stepwise()] screen on
#'     the original data, the names in `force_in`, `force_out` and a
#'     character `scope` that matched nothing and were ignored. `print()`
#'     shows a line when any is non-empty.}
#' }
#' Each `n_*_replicates` count also draws a warning when it is above 0. The
#' fields keep that record when the warning is suppressed or the result is
#' saved.
#'
#' @examples
#' # A quick run: ten resamples of a two-covariate Weibull fit.
#' data(avc)
#' avc <- na.omit(avc)
#' fit <- hazard(
#'   survival::Surv(int_dead, dead) ~ age + mal,
#'   data  = avc,
#'   dist  = "weibull",
#'   theta = c(mu = 0.01, nu = 0.5, 0, 0),
#'   fit   = TRUE
#' )
#' bs_small <- hzr_bootstrap(fit, n_boot = 10, seed = 123)
#' print(bs_small)
#'
#' \donttest{
#' # More resamples give more stable intervals.
#' bs <- hzr_bootstrap(fit, n_boot = 50, seed = 123)
#' print(bs)
#'
#' # Embedded stepwise selection: screen candidate covariates for how
#' # often they enter the model across resamples (R equivalent of SAS
#' # %HAZBOOT).
#' base <- hazard(
#'   survival::Surv(int_dead, dead) ~ 1,
#'   data  = avc,
#'   dist  = "weibull",
#'   theta = c(mu = 0.01, nu = 0.5),
#'   fit   = TRUE
#' )
#' bs_sel <- hzr_bootstrap(base, n_boot = 20, seed = 123,
#'                          scope = ~ age + mal,
#'                          slentry = 0.3, slstay = 0.2)
#' print(bs_sel)
#' }
#'
#' @seealso [hazard()] for model fitting, [vcov.hazard()] for
#'   Hessian-based standard errors, [hzr_stepwise()] for the selection
#'   procedure used when `scope` is supplied.
#' @export
hzr_bootstrap <- function(object, n_boot = 200L, fraction = 1.0,
                           seed = NULL, verbose = FALSE,
                           scope = NULL,
                           direction = c("both", "forward", "backward"),
                           criterion = c("score", "wald", "aic"),
                           slentry = 0.30, slstay = NULL,
                           max_steps = 50L, max_move = 4L,
                           force_in = character(), force_out = character(),
                           id = NULL, ...) {
  if (!inherits(object, "hazard")) {
    stop("'object' must be a fitted hazard object.", call. = FALSE)
  }
  if (is.null(object$fit$theta) ||
      (is.logical(object$fit$converged) && is.na(object$fit$converged))) {
    stop("'object' has no fitted parameters. Refit with fit = TRUE.",
         call. = FALSE)
  }
  # Each replicate refits from the same starting values, so a fit that did
  # not converge is likely to be reproduced, and its own estimates are not
  # a maximum to resample around (#518).
  if (isFALSE(object$fit$converged)) {
    warning("hzr_bootstrap(): the fit being bootstrapped did not converge, ",
            "so its estimates are not a maximum of the likelihood and its ",
            "replicates refit from the same starting values. Replicates ",
            "that do not converge are counted as failures.", call. = FALSE)
  }

  n_boot <- as.integer(n_boot)
  if (n_boot < 1L) stop("'n_boot' must be at least 1.", call. = FALSE)
  if (fraction <= 0 || fraction > 1) {
    stop("'fraction' must be in (0, 1].", call. = FALSE)
  }

  direction <- match.arg(direction)
  criterion <- match.arg(criterion)
  select_mode <- !is.null(scope)
  # Selection arguments whose value differs from the default. Without `scope`
  # none of them is read, so a default passed on by a wrapper asks for
  # nothing; any other value is a selection setting that would be ignored.
  # Compared AFTER match.arg, so a wrapper forwarding the whole
  # c("both", "forward", "backward") choices vector counts as the default: it
  # is not a caller asking for a direction.
  given <- c(
    direction = direction != "both",
    criterion = criterion != "score",
    # as.numeric() so a 50L and a 50 compare equal; a caller passing the
    # default's value, however typed, is asking for nothing.
    slentry   = !identical(as.numeric(slentry), 0.30),
    slstay    = !is.null(slstay) &&
      !identical(as.numeric(slstay), .hzr_slstay_default(direction)),
    max_steps = !identical(as.numeric(max_steps), 50),
    max_move  = !identical(as.numeric(max_move), 4),
    force_in  = length(force_in) > 0L,
    force_out = length(force_out) > 0L
  )
  given <- names(given)[given]
  # Before seeding, so a refused call leaves the random number stream alone.
  .hzr_refuse_unhonoured_scope(scope, direction, caller = "hzr_bootstrap")
  # Without `scope` there is no screen, so a selection argument would be
  # silently ignored and every term reported at pct = 100 (#343).
  if (!select_mode && length(given)) {
    named <- paste0("`", given, "`", collapse = ", ")
    stop("hzr_bootstrap(): ", named,
         if (length(given) > 1L) " only take" else " only takes",
         " effect in a selection screen, which needs `scope`. Either pass ",
         "`scope` to screen on each replicate, or omit ", named, " to refit ",
         "the fit's exact model on each replicate.", call. = FALSE)
  }

  # `...` exists only to forward stepwise-control arguments (e.g. `control=`)
  # to hzr_stepwise() in select-mode; fixed-refit mode (scope = NULL) has no
  # use for it. Without this check, a mistyped argument (e.g. `verbsoe =
  # TRUE`) would silently be accepted and ignored instead of erroring, as it
  # did before `...` was added for `scope=`.
  extra_args <- list(...)
  if (!select_mode && length(extra_args) > 0) {
    stop("Unused argument(s) in '...': ",
         paste(names(extra_args), collapse = ", "),
         ". '...' is only forwarded to hzr_stepwise() when 'scope' is set.",
         call. = FALSE)
  }
  # Checked here, before seeding, so a refusal leaves the caller's random
  # number stream alone and names hzr_bootstrap() (#386).
  extra_args <- .hzr_check_forwarded_dots(extra_args, "hzr_bootstrap",
                                          own = names(formals(hzr_bootstrap)),
                                          fit = object, extra = "trace")
  # `control` is NOT validated here (#410). The up-front screen below runs
  # hzr_stepwise() on the real data, which validates it once, and every
  # replicate's screen runs under suppressWarnings(). Validating here as well
  # was measured to change nothing, at 3 and at 10 replicates. The test "a
  # bootstrap warns once, not once per replicate" pins the count from either
  # side, so if the replicates ever stop being muffled it fails here.

  # hzr_stepwise() is always called below with trace = FALSE (per-step
  # stepwise output would be too noisy across n_boot replicates; `verbose`
  # controls bootstrap-level progress instead). Strip `trace` from `...`
  # first so a caller-supplied `trace=` doesn't collide with it ("formal
  # argument matched by multiple actual arguments").
  extra_args$trace <- NULL

  # Reconstruct the call components
  cl <- object$call
  # The same reason as `data` below: `control` in the call is an expression,
  # and a variable it names may have changed or gone since the fit. Use the
  # evaluated control the fit stored, without the two results hazard() added.
  if ("control" %in% names(cl) && is.list(object$spec$control)) {
    cl$control <- object$spec$control[setdiff(
      names(object$spec$control), c("conserve_applied", "conserve_disabled_reason")
    )]
  }
  # So may the variables that name the model. At top level nothing keeps the
  # value a name held at the fit, so with `ph` reused for another model every
  # replicate fitted that one. Use what the fit stored; a stored NULL is an
  # argument the fit did not use, and drops out of the call.
  for (a in intersect(c("dist", "phases", "time_windows", "objective"),
                      intersect(names(cl), names(object$spec)))) {
    cl[[a]] <- object$spec[[a]]
  }
  # And the starting values: `theta = st$theta` read `st` again. A fit saved
  # before they were stored still does.
  if ("theta_start" %in% names(object$spec)) {
    cl$theta <- object$spec$theta_start
  }
  # CoE's default follows the data (#778): off when any interval- or
  # left-censored row carries weight under objective = "likelihood". A
  # resample that happens to draw none of those rows would turn it back on,
  # mixing two estimators across replicates, and a fit saved before #778
  # would be replicated without the conservation it applied. Pin the
  # original fit's choice.
  pin <- .hzr_pin_conserve(object)
  if (!is.null(pin)) {
    ctl <- if (is.list(cl$control)) cl$control else list()
    ctl$conserve <- pin
    cl$control <- ctl
  }
  # Prefer the evaluated `data` argument stored on the fitted object
  # (`object$data$frame` -- the data frame passed to hazard(), not a
  # model.frame() result): it is guaranteed available and needs no caller-frame
  # lookup. Re-evaluating `cl$data` in `parent.frame()` is fragile -- the
  # original `data` symbol may no longer be in scope (e.g. the fit was built
  # inside a helper that has returned) -- so fall back to it only for objects
  # fitted before the frame was stored on `object$data`.
  orig_data <- if (!is.null(object$data$frame)) {
    object$data$frame
  } else {
    eval(cl$data, envir = parent.frame())
  }
  # A per-row variable that is not a column of `data` is never resampled:
  # each replicate paired the original vector with resampled rows, so the
  # interval was wrong while every replicate reported success (#278). Refuse
  # it, naming the variables. They come from the terms of the global formula
  # (response included), the phase formulas and a select-mode `scope`, so
  # `log(age)` reads the column `age`. A name outside `data` that does not
  # hold one value per row -- `pi`, a cutoff, a knots vector -- is a constant,
  # rightly the same in every replicate, and is left alone.
  if (is.data.frame(orig_data)) {
    per_row <- function(v, env) {
      val <- get0(v, envir = env, inherits = TRUE)
      !is.null(val) && !is.function(val) && NROW(val) == nrow(orig_data)
    }
    outside_in <- function(vars, env) {
      vars <- setdiff(vars, c(names(orig_data), "."))
      vars[vapply(vars, per_row, logical(1), env = env)]
    }
    call_env <- object$call_env %||% parent.frame()
    # Resolved where the replicates resolve the rest of the call, which for a
    # fit saved without `call_env` is the caller's frame.
    stored <- .hzr_stored_formula(object, "`object`", envir = call_env)
    # Candidate refits build their formulas in the stored formula's
    # environment (.hzr_formula_update()), so covariates and `scope`
    # variables resolve there. So does the Surv() term: .hzr_parse_formula()
    # evaluates it in `data`, then the formula's environment, falling back to
    # this package's namespace for a formula without one (#447).
    base_env <- if (is.null(stored)) call_env else environment(stored)
    scope_vars <- if (inherits(scope, "formula")) {
      all.vars(scope)
    } else if (is.character(scope) && length(scope) > 0L) {
      all.vars(stats::reformulate(scope))
    }
    phase_formulas <- Filter(function(f) inherits(f, "formula"),
                             lapply(object$spec$phases, function(ph) {
                               ph$formula
                             }))
    outside <- c(
      if (length(stored) == 3L) {
        outside_in(all.vars(stored[[2L]]),
                   environment(stored) %||% environment(.hzr_parse_formula))
      },
      if (!is.null(stored)) {
        outside_in(all.vars(stats::delete.response(
          # The stored frame keeps a "" column as passed; terms() fails on
          # it for a two-sided formula (#470).
          stats::terms(stored, data = .hzr_drop_empty_names(orig_data))
        )), base_env %||% call_env)
      },
      unlist(lapply(phase_formulas, function(f) {
        outside_in(all.vars(f), environment(f) %||% call_env)
      })),
      outside_in(scope_vars, base_env %||% call_env),
      # A scope variable that only the scope formula's own frame can see
      # never reaches the refit, so the screen could not test it: that was
      # reported once, up front, then silently absent from every replicate.
      # It is refused too.
      if (inherits(scope, "formula")) {
        outside_in(scope_vars, environment(scope) %||% call_env)
      },
      # A multiphase scope is refit through .hzr_phase_update_formula(): into
      # the phase's own formula, keeping its environment, or, for a phase
      # without one, into the inherited global terms in the stored formula's
      # environment (#284), or, with no global terms, into a fresh formula
      # whose lookups reach this package's namespace and the search path.
      # Each phase's scope is checked in every one of those places.
      if (is.list(scope)) {
        unlist(lapply(names(scope), function(p) {
          sc <- scope[[p]]
          if (!inherits(sc, "formula")) return(character())
          pf <- object$spec$phases[[p]]$formula
          c(outside_in(all.vars(sc), if (is.null(pf)) {
            environment(.hzr_parse_formula)
          } else {
            environment(pf)
          }),
          if (is.null(pf)) outside_in(all.vars(sc), base_env %||% call_env),
          outside_in(all.vars(sc), environment(sc) %||% call_env))
        }))
      }
    )
    outside <- unique(outside)
    if (length(outside) > 0L) {
      one <- length(outside) == 1L
      stop("hzr_bootstrap() resamples the rows of the fit's `data`, but the ",
           "model uses ", paste0("'", outside, "'", collapse = ", "),
           if (one) ", which is not a column" else ", which are not columns",
           " of it. Each replicate would hold ", if (one) "it" else "them",
           " fixed, and the interval would be wrong. Add ",
           if (one) "it" else "them", " to `data` and refit.", call. = FALSE)
    }
    # The check above reads names and skips any that hold a function, so a
    # helper closing over a per-row vector, `z <- function(x) x + zvec`, got
    # through: every replicate succeeded with `zvec` in its original order
    # (#721). Read the same terms by behaviour instead: evaluated on the rows
    # rotated by one, a term that follows its rows gives each row its own
    # value, and one that reads an outside per-row vector does not. A helper
    # that only transforms its argument, `log()`, `scale()`, `poly()`, passes
    # whatever its environment can reach. See .hzr_position_bound_columns()
    # for what this cannot see.
    if (nrow(orig_data) >= 2L) {
      with_env <- function(f, env) {
        if (is.null(environment(f))) environment(f) <- env
        f
      }
      at_envs <- function(f, envs) {
        lapply(Filter(Negate(is.null), envs), function(e) {
          environment(f) <- e
          f
        })
      }
      follow_forms <- c(
        if (length(stored) == 3L) {
          # .hzr_parse_formula() supplies `Surv` itself, so a bare `Surv()`
          # fits with survival not attached; supply it here too, or the
          # response cannot be evaluated and is passed unchecked.
          resp_env <- new.env(parent = environment(stored) %||%
                                environment(.hzr_parse_formula))
          assign("Surv", survival::Surv, envir = resp_env)
          list(stats::as.formula(call("~", stored[[2L]]), env = resp_env))
        },
        if (!is.null(stored)) list(with_env(stored, base_env %||% call_env)),
        lapply(phase_formulas, with_env, env = call_env),
        # A scope is checked in every environment its refit can read it
        # from, as the name check above does: a scope formula keeps the
        # frame it was written in, but the refit evaluates its terms in the
        # stored formula's environment or the phase's own.
        if (inherits(scope, "formula")) {
          at_envs(scope, list(base_env %||% call_env,
                              environment(scope) %||% call_env))
        } else if (is.character(scope) && length(scope) > 0L) {
          # hzr_stepwise() resolves a character scope by lookup: a string
          # that is exactly a column names that column (.hzr_resolve_names()),
          # which follows its rows. Only the rest are read as terms.
          terms_scope <- setdiff(scope, names(orig_data))
          if (length(terms_scope) > 0L) {
            at_envs(stats::reformulate(terms_scope),
                    list(base_env %||% call_env))
          }
        },
        if (is.list(scope)) {
          unlist(lapply(names(scope), function(p) {
            sc <- scope[[p]]
            if (!inherits(sc, "formula")) return(list())
            pf <- object$spec$phases[[p]]$formula
            at_envs(sc, c(
              if (is.null(pf)) {
                list(environment(.hzr_parse_formula), base_env %||% call_env)
              } else {
                list(environment(pf))
              },
              list(environment(sc) %||% call_env)
            ))
          }), recursive = FALSE)
        }
      )
      unfollowed <- .hzr_position_bound_columns(
        follow_forms, orig_data,
        keep = c(FALSE, rep(TRUE, nrow(orig_data) - 1L))
      )
      if (length(unfollowed) > 0L) {
        one <- length(unfollowed) == 1L
        stop("hzr_bootstrap() resamples the rows of the fit's `data`, but ",
             "the model's ", paste0("'", unfollowed, "'", collapse = ", "),
             if (one) ", which does not" else ", which do not",
             " follow the rows of `data`: evaluated on the same rows in ",
             "another order, ", if (one) "it does" else "they do",
             " not give each row its own value. A helper that reads a ",
             "per-row vector from outside `data` does this. Each replicate ",
             "would hold that vector fixed, and the interval would be wrong. ",
             "Add the vector to `data`, pass it to the helper as an ",
             "argument, and refit.", call. = FALSE)
      }
    }

    # A formula reads its constants and helpers by name, so `cutoff` in
    # `~ I(age > cutoff)` may hold another value than it did at the fit. The
    # fit kept the design it was estimated on: every replicate must build
    # that one.
    changed <- .hzr_changed_design(object, stored, orig_data)
    if (length(changed) > 0L) {
      stop("hzr_bootstrap(): ", .hzr_changed_design_message(changed),
           " The replicates would be of another model. Restore what changed, ",
           "or refit, and bootstrap that.", call. = FALSE)
    }
    # The formula just checked is the one the replicates use.
    if (!is.null(stored)) cl$formula <- stored
  }

  # A design matrix passed directly as `x` on the vector interface is never
  # resampled. A fixed refit re-evaluated it without resampling in every
  # replicate, pairing resampled outcomes with the original design; a
  # select-mode refit reused it for the base model and dropped it from the
  # candidates. Every replicate reported success either way, so it is
  # refused.
  vector_interface <- !.hzr_is_formula_fit(
    object, !is.null(cl$formula) || is.null(cl$time)
  )
  # A replicate re-evaluates the call, so a vector fit's `formula = fml` would
  # read `fml` again, and at top level it may have been rebound since (#432).
  if (vector_interface) cl$formula <- NULL
  if (vector_interface && !is.null(cl$x)) {
    stop("hzr_bootstrap(): this fit's design matrix was passed directly as ",
         "`x`, which replicates cannot resample with the rows: each would ",
         "pair resampled outcomes with the original design. Refit with the ",
         "formula interface (Surv(...) ~ ..., data = ...) and bootstrap ",
         "that.", call. = FALSE)
  }

  # Replicates resample the rows of `data`, so it must have rows. hazard()
  # also accepts a list, whose nrow() is NULL: the row count below then
  # compared against nothing and named the vectors 'NA'.
  if (!is.null(orig_data) && !is.data.frame(orig_data)) {
    stop("hzr_bootstrap() resamples the rows of the fit's `data =`, which ",
         "must be a data frame, and this fit's `data` is a ",
         class(orig_data)[1L],
         ". Refit with `data = as.data.frame(...)` and bootstrap that.",
         call. = FALSE)
  }

  # A multiphase fit saved before #299 can carry a phase formula it ignored.
  # Its stored call cannot be refit: every replicate failed, and the result
  # held no replicates and no error. Refused as hzr_stepwise() refuses it, with
  # only that check: the stepping-only refusals do not apply to a refit of the
  # exact call.
  ignored <- .hzr_ignored_phase_formula(object)
  if (!is.null(ignored)) {
    stop("hzr_bootstrap(): cannot resample this fit: ", ignored, ".",
         call. = FALSE)
  }

  # A select-mode screen draws its candidate columns from the fit's `data`. A
  # vector fit made without `data =` has none, so its candidates would be read
  # from the environment and never resampled with the rows.
  if (select_mode && vector_interface && is.null(orig_data)) {
    stop("hzr_bootstrap(): `scope` selection draws its candidate columns ",
         "from the fit's `data =`, and this vector-interface fit was made ",
         "without one, so the candidates could not be resampled with the ",
         "rows. Refit with `data =` and bootstrap that.", call. = FALSE)
  }

  # Validated here, before anything else can fail on it, and applied just
  # before the replicate loop (#653). Validated as control$start_seed is (.hzr_optim_multiphase()): set.seed()
  # truncates 1.7 to 1 and takes the first of c(1, 2), so either would
  # silently repeat seed 1, and an NA or out-of-range value failed with a
  # message that did not name `seed`.
  if (!is.null(seed)) {
    if (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed) ||
        seed != trunc(seed) || abs(seed) > .Machine$integer.max) {
      stop("`seed` must be NULL or a single whole number no larger in ",
           "magnitude than ", .Machine$integer.max, ".", call. = FALSE)
    }
  }

  # A vector fit made without `data =` has no frame to count rows in, and
  # nrow(NULL) is NULL: every such fit was refused, naming its vectors 'NA'
  # (#259, #312). Its stored `time` holds one value per row.
  n_obs <- if (vector_interface && is.null(orig_data)) {
    length(object$data$time)
  } else {
    nrow(orig_data)
  }
  # A call can name a formula that was NULL when it ran (a wrapper forwarding
  # `formula = fml`). A fit saved before hazard() recorded its interface
  # (#432) is then not recognised as the vector fit it is, and with no `data`
  # frame either there are no rows to count, and
  # sample.int() stopped with "length(n) == 1L is not TRUE" (#343).
  if (!is.numeric(n_obs) || length(n_obs) != 1L) {
    stop("hzr_bootstrap() cannot count the rows to resample: this fit ",
         "stores no `data` frame, and its call names a `formula` (",
         paste(deparse(cl$formula), collapse = " "), ") rather than the ",
         "`time` and `status` vectors it was fitted from. Refit with ",
         "`data =`, or call hazard() with `time =` and `status =` and no ",
         "`formula`, and bootstrap that.", call. = FALSE)
  }
  boot_id <- .hzr_bootstrap_resolve_id(id, orig_data, n_obs)
  if (is.null(boot_id) && .hzr_bootstrap_has_entry(object$data)) {
    warning("hzr_bootstrap(): this fit has entry times (time_lower), so its ",
            "rows may be segments of patients rather than patients. Rows are ",
            "resampled, which splits a patient's segments across replicates. ",
            "For time-varying covariates or repeated events, pass the patient ",
            "identifier as `id =`; with one row per patient, ignore this.",
            call. = FALSE)
  }

  # Observation weights, if any, must be resampled in lockstep with the data.
  # Prefer the weights already evaluated and stored on the fitted object: they
  # are guaranteed aligned with the original rows and need no caller-frame
  # lookup. Re-evaluating `cl$weights` in `parent.frame()` is fragile -- the
  # original symbol/expression may no longer be in scope, or may now resolve to
  # a different value -- so fall back to it only for objects fitted before
  # weights were stored on `object$data`. A stored NULL is an unweighted fit,
  # not a missing record. Each replicate's call is then given the resampled
  # values.
  orig_weights <- if ("weights" %in% names(object$data)) {
    object$data$weights
  } else if (!is.null(cl$weights)) {
    eval(cl$weights, envir = parent.frame())
  } else {
    NULL
  }
  # Event weights (#840) are only ever stored, never re-evaluated: they did
  # not exist before `object$data` carried them.
  orig_event_weights <- object$data$event_weights
  # A fit without them can still name them in its call (`weights = w`, `w`
  # NULL). Left there, each replicate would look the name up again and use
  # whatever it holds now.
  if (is.null(orig_weights)) cl$weights <- NULL
  if (is.null(orig_event_weights)) cl$event_weights <- NULL

  # Select-mode: fail loud on a structurally invalid scope (wrong type, an
  # unnamed list for a multiphase fit, an unknown phase name) up front, by
  # running one stepwise search against the untouched data, instead of
  # surfacing it n_boot replicates later. This does NOT catch a merely
  # nonexistent column name -- hzr_stepwise() itself converts that into a
  # per-candidate warning() rather than an error (see
  # inst/dev/BOOTSTRAP-SELECTION-DESIGN.md, "Error handling").
  if (select_mode) {
    # Muffle only .hzr_safe_solve()'s numerical post-fit warnings
    # (ill-conditioned / non-invertible / non-positive-definite Hessian,
    # non-positive variance) -- the per-fit noise this screen aggregates
    # over, which would otherwise fire on the real-data selected model here.
    # Identify them by their originating call, not message text, so all of
    # them are caught (including messages without the word "Hessian") while
    # unrelated warnings still surface: a mistyped scope column
    # ("candidate refit failed for ..."), the optimizer's
    # non-conformant-Hessian note, and all errors -- so a bad scope is caught
    # once, up front.
    #
    # The weak-identification (ridge) warning deliberately passes through.
    # It is raised with call. = FALSE, so conditionCall(w) is NULL and the
    # grepl() below cannot match it -- but the pass-through is intended, not
    # merely a side effect of that: a ridge in the real-data selected model
    # says the selection itself rests on parameters the data do not pin down,
    # which is exactly what this up-front screen exists to surface. It fires
    # once here; the replicates are suppressWarnings()-wrapped, so there is no
    # flood. Raising it with call. = TRUE would start muffling it silently,
    # so if that call. ever changes, add the ridge warning to the list this
    # handler lets through by name.
    upfront_screen <- withCallingHandlers(
      do.call(hzr_stepwise, c(
        list(
          object, scope = scope, data = orig_data,
          direction = direction, criterion = criterion,
          slentry = slentry, slstay = slstay,
          max_steps = max_steps, max_move = max_move,
          force_in = force_in, force_out = force_out,
          trace = FALSE
        ),
        extra_args
      )),
      warning = function(w) {
        if (any(grepl("hzr_safe_solve", deparse(conditionCall(w)),
                      fixed = TRUE))) {
          invokeRestart("muffleWarning")
        }
      }
    )
  }

  # VECTOR-INTERFACE FITS.
  #
  # hazard() accepts either a formula plus `data`, or bare `time`/`status`
  # vectors. Resampling `data` alone is enough for the formula interface, but
  # NOT for the vector one: the stored call holds `time = d$col` as an
  # *expression*, so each replicate re-evaluates it against the ORIGINAL data
  # and returns the original fit. That produced n_success = n_boot, n_failed
  # = 0, no warning, and n_boot identical replicates -- a bootstrap summary
  # that looks complete and contains nothing.
  #
  # The evaluated vectors are already stored on the object, so they can be
  # resampled by the same index and rewired the same way `data` and `weights`
  # are. `x` is not among them: a design matrix passed directly is refused
  # above, before seeding. For a fit made without `data =` they are all there
  # is to resample.
  vec_args <- c("time", "status", "time_lower", "time_upper")
  vec_orig <- if (vector_interface) {
    stats::setNames(lapply(vec_args, function(a) object$data[[a]]), vec_args)
  } else {
    NULL
  }
  if (vector_interface) {
    # EVERY vector argument the call actually passed must have a stored,
    # correctly-sized copy. Rewiring only some of them is worse than rewiring
    # none: the rewired arguments follow the resample while the rest still
    # evaluate against the original data, so row i's time gets paired with
    # row j's status or interval bound. That is silent corruption producing
    # plausible numbers, not an error.
    # A Surv passed as `status` supplies its bounds without naming them in
    # the call (#226), so a stored bound counts as passed too. Leaving it out
    # refits every replicate with no censoring bounds at all.
    passed <- vec_args[vapply(vec_args, function(a) {
      !is.null(cl[[a]]) || !is.null(object$data[[a]])
    }, logical(1))]
    # An absent vector and a wrong-sized one need different remedies, and
    # only an absent one may be called "not stored": counting rows from a
    # missing `time` would otherwise report every vector missing.
    absent <- passed[vapply(vec_orig[passed], is.null, logical(1))]
    if (length(absent)) {
      stop("hzr_bootstrap(): this fit was built with the vector interface, ",
           "but the evaluated vector(s) ",
           paste0("`", absent, "`", collapse = ", "),
           " are not stored on the object, so replicates cannot be resampled ",
           "consistently. The object predates storing them: refit it and ",
           "bootstrap the new fit.", call. = FALSE)
    }
    # Without `data =`, n_obs is length(time) and hazard() refuses vectors of
    # unequal length, so a mismatch here needs a `data` with other rows.
    wrong_len <- passed[lengths(vec_orig[passed]) != n_obs]
    if (length(wrong_len)) {
      stop("hzr_bootstrap(): the vector(s) ",
           paste0("`", wrong_len, "` (", lengths(vec_orig[wrong_len]), ")",
                  collapse = ", "),
           " passed to this vector-interface fit do not have one value per ",
           "row of its `data =` (", n_obs, " rows), so replicates cannot ",
           "resample them by the same index. Refit with a `data =` that has ",
           "one row per observation, or without `data =`, and bootstrap ",
           "that.", call. = FALSE)
    }
    vec_orig <- vec_orig[passed]
  }

  # Parameter names from the fitted model. In fixed-refit mode every
  # replicate shares the same theta layout, so names are resolved once, up
  # front. In select-mode, each replicate can select a different variable
  # set, so names are resolved per replicate inside the loop instead.
  param_names <- if (!select_mode) .hzr_bootstrap_param_names(object) else NULL

  # Replicate calls carry the resampled rows as values. Every other argument
  # the user passed by symbol (theta, phases, control) only exists in the
  # environment the call was written in, so they are evaluated in an empty
  # child of it: an argument that assigns with `<-` then changes neither the
  # fit nor the next replicate. Falls back to parent.frame() for objects
  # fitted before call_env was stored.
  eval_env <- object$call_env %||% parent.frame()

  # Run on the original after every refusal above, so those name what is
  # wrong with the fit, and before any replicate, so an error inside the
  # check ends the run here rather than late in a long one (#654).
  if (!isFALSE(object$fit$converged) && .hzr_monotone_likelihood(object)) {
    warning("hzr_bootstrap(): the likelihood of the fit being bootstrapped ",
            "is flat or still rising past its estimate, although the fit ",
            "reports convergence: an estimate is at infinity (as under ",
            "separation), not determined by the data (as with collinear ",
            "columns), or short of a maximum the optimizer stopped before. ",
            "Replicates like it are dropped as failures, and most ",
            "may be.", call. = FALSE)
  }

  # Accumulate results
  rep_list <- vector("list", n_boot)
  n_success <- 0L
  n_failed <- 0L
  # Why each failed replicate failed, counted by reason. The replicates catch
  # their errors so one bad resample cannot end the run, and they used to drop
  # the message with it: a run could fail every replicate and say only that
  # they failed. Named integer(0), never NULL, when nothing fails.
  failure_reasons <- stats::setNames(integer(0), character(0))
  # Replicates the limit layer rescued: a grid start beat a fit that had run
  # to a limit. They are successes, so without this tally a run where many
  # were rescued reads like a clean one (#683).
  n_restarted <- 0L
  # Replicates kept without the estimates of a phase that vanished (#662).
  n_vanished_reps <- 0L
  vanished_phases <- integer(0)
  restart_reasons <- stats::setNames(integer(0), character(0))
  monotone_reason <- paste("likelihood flat or still rising past the",
                           "estimate (not a unique finite maximum)")
  # Parameters held by `fixed =` in any replicate: identical across replicates
  # by design, so the zero-variance check below must not name them (#373).
  fixed_names <- character()
  # Replicates whose stepwise screen stopped because no candidate's score
  # could be computed.  Each replicate runs under suppressWarnings(), so the
  # step-level warning never reaches the user here; the count has to be read
  # off the returned objects and reported in aggregate.
  n_uncomputable_reps <- 0L
  n_wald_untested_reps <- 0L
  # Weibull replicates whose scale mu came back as Inf, 0 or a subnormal
  # number (#566). hazard() warns for each, but replicates run quietly, so
  # the count is read off the estimates and reported once.
  n_unrep_scale_reps <- 0L
  # Replicates that meet the possible-false-maximum rule (#531). hazard()
  # warns for each, but replicates run quietly, so the count is read off
  # each replicate's own fit and reported once. Their estimates are pooled.
  n_possible_false_max_reps <- 0L
  # Replicates with a fit that stopped on nlm() code 4 or 5 and failed the
  # relative-gradient test. hazard() warns for that stop with an unclassed
  # warning, which the replicate's suppressWarnings() muffles, and the rule
  # above leaves codes 4 and 5 out because hazard() already warns for them,
  # so these were pooled with no count at all. Read off the fit's own state
  # (.hzr_failed_gradient_stop()), not the warning text: the base refit and
  # the final fit in select mode, the fit in refit mode. Flagged and pooled,
  # as the possible-false-maximum replicates are, since hazard() leaves
  # `converged` TRUE for these stops too.
  n_gradient_fail_reps <- 0L
  # Select-mode replicates whose screen had a candidate refit fail: that
  # candidate was never tested, so it counts as not selected (or, for a
  # removal, as kept). hzr_stepwise() warns about it, but not from inside a
  # replicate. Flagged and pooled rather than counted as failed, as a screen
  # that stopped on an uncomputable score is: the replicate's fit is sound,
  # and it is its selection that is incomplete, which the warning says.
  n_refit_failed_reps <- 0L
  n_refit_stopped_reps <- 0L
  # Every fit in a replicate -- the base refit and each stepwise refit in
  # select mode, not only the final fit -- raises hazard()'s classed warning
  # when it meets the rule, whatever path it took. Caught here INSIDE the
  # replicate's suppressWarnings(), which would otherwise muffle it first: a
  # calling handler further in is asked before one further out.
  pfm_state <- new.env(parent = emptyenv())
  pfm_flag <- function(w) {
    pfm_state$seen <- TRUE
    invokeRestart("muffleWarning")
  }
  # Reasons are merged from EVERY select-mode replicate, not only the ones
  # that stopped. A replicate that finished having silently passed over a
  # candidate it could not score is the case a stopped-replicate count cannot
  # see, and each replicate runs under suppressWarnings() so its own warning
  # never reaches the user.
  uncomputable_reasons <- stats::setNames(integer(0), character(0))
  # Replicates whose selection path went BACKWARDS. Each still contributes its
  # selected variables to the pooled frequencies, indistinguishable from a
  # replicate that converged, and every replicate runs under
  # suppressWarnings() so the step-level warning cannot reach the user.
  n_nonmonotone_reps <- 0L
  # Completed replicates whose screen declined an entry it could not
  # compare: a refit on other rows (#488), one that ended below its base
  # (#490, #538), or a candidate with NA on a resampled row, which has no
  # score (#686). hzr_stepwise() warns about each, but not from inside a
  # replicate, and the candidate is pooled as not selected.
  declined_codes <- c("rows_differ", "loglik_below_base", "missing_values")
  n_declined_reps <- 0L
  declined_reasons <- stats::setNames(integer(0), character(0))
  # Replicates in which the score criterion declined a candidate it could not
  # score and the Wald fallback tested it instead. The fallback is a different
  # criterion, so a run where it fired everywhere selected on Wald while
  # reporting `criterion = "score"` -- and the bootstrap is where a wholesale
  # substitution distorts most, since it drives the selection frequencies.
  # Each replicate runs under suppressWarnings(), so nothing else can surface
  # this.
  n_wald_fallback_reps <- 0L
  n_wald_fallbacks <- 0L
  # Successful replicates meeting at least one of the flag counts above,
  # counted once each (#606): the counts overlap, so no sum or max of them
  # gives this number.
  n_flagged_reps <- 0L

  # Progress bar over replicates (verbose only). Closed after the loop.
  pb <- if (verbose) utils::txtProgressBar(min = 0, max = n_boot, style = 3)
  if (verbose) on.exit(close(pb), add = TRUE)

  # Seeded here, after every refusal and the up-front screen, so a call that
  # stops before resampling leaves the caller's random number stream alone. A
  # plain set.seed() with no restore (#653): restoring the caller's stream
  # (#611) meant writing .Random.seed into .GlobalEnv, which CRAN policy
  # forbids, and the documentation says `seed =` sets the session's stream.
  # Nothing above draws from the stream: the screen's multi-start fits draw
  # their offsets from an internal seed and restore the stream. The one
  # exception is the #721 term probe, which evaluates each term and so draws
  # for a random term such as `jitter(age)`; such a term is always refused,
  # so a refused call can have advanced the stream. Restoring it would mean
  # writing .Random.seed, which this function does not do (#653).
  if (!is.null(seed)) set.seed(seed)

  for (b in seq_len(n_boot)) {
    # Resample with replacement: rows, or whole patients under `id =`
    idx <- .hzr_bootstrap_index(n_obs, fraction, boot_id)
    boot_data <- orig_data[idx, , drop = FALSE]
    # The other per-row arguments follow the same index. All of them go in the
    # call as values, not names: hazard() looks a name up in `data` first, so
    # a column called boot_weights or boot_time would replace the resample,
    # and a name bound for the call would hide the user's object of that name.
    boot_weights <- orig_weights[idx]
    boot_event_weights <- orig_event_weights[idx]
    boot_vec <- lapply(vec_orig, function(v) v[idx])

    # Per-replicate fits routinely hit ill-conditioned Hessians and other
    # numerical warnings on individual resamples; these are not individually
    # actionable (the bootstrap aggregates over replicates) and would swamp
    # the console over n_boot fits. Suppress them here -- structural problems
    # (e.g. a mistyped `scope` column) still surface once from the up-front
    # validation call above, and hard failures are caught below and counted.
    pfm_state$seen <- FALSE
    pfm_state$base_fit <- NULL
    if (select_mode) {
      # Refit the base model (its shapes fixed only where `object` fixes
      # them) on the resampled data first, so
      # the stepwise search's entry/retention tests compare candidates
      # against a base likelihood computed on the SAME resampled data --
      # then run a fresh stepwise selection from that base.
      boot_fit <- tryCatch(
        suppressWarnings(withCallingHandlers({
          cl_base <- cl
          cl_base$data <- boot_data
          if (!is.null(orig_weights)) cl_base$weights <- boot_weights
          if (!is.null(orig_event_weights)) {
            cl_base$event_weights <- boot_event_weights
          }
          for (a in names(boot_vec)) {
            cl_base[[a]] <- boot_vec[[a]]
          }
          cl_base$fit <- TRUE
          base_boot <- eval(cl_base, envir = new.env(parent = eval_env))
          pfm_state$base_fit <- base_boot
          # The same reason refit mode records below, rather than whatever
          # `$` on a non-list says, or a missing objective's "did not
          # converge".
          not_a_fit <- .hzr_bootstrap_not_a_fit(base_boot)
          if (!is.null(not_a_fit)) stop(not_a_fit)
          if (!is.finite(base_boot$fit$objective)) {
            stop("base refit did not converge")
          }
          # The screen measures every candidate against this base, so a base
          # that stopped short is a failed replicate, as a final fit that
          # did not converge is below (#518). Under AIC each candidate
          # finished the climb the base did not, and was credited with it.
          # Under a forward Wald screen, which tolerates such a base, a
          # replicate that entered nothing returned the base as its final
          # fit and failed below while one that entered something passed,
          # so the survivors were biased towards selection.
          if (isFALSE(base_boot$fit$converged)) {
            stop("base refit did not converge (converged = FALSE)")
          }
          do.call(hzr_stepwise, c(
            list(
              base_boot, scope = scope, data = boot_data,
              direction = direction, criterion = criterion,
              slentry = slentry, slstay = slstay,
              max_steps = max_steps, max_move = max_move,
              force_in = force_in, force_out = force_out,
              trace = FALSE
            ),
            extra_args
          ))
        }, hzr_possible_false_maximum = pfm_flag)),
        # Keep the condition: its message is the replicate's failure reason.
        error = function(e) e
      )
    } else {
      # Refit using the same call but with resampled data (and weights, if any)
      boot_fit <- tryCatch(
        suppressWarnings(withCallingHandlers({
          cl_boot <- cl
          cl_boot$data <- boot_data
          if (!is.null(orig_weights)) cl_boot$weights <- boot_weights
          if (!is.null(orig_event_weights)) {
            cl_boot$event_weights <- boot_event_weights
          }
          for (a in names(boot_vec)) {
            cl_boot[[a]] <- boot_vec[[a]]
          }
          cl_boot$fit <- TRUE
          eval(cl_boot, envir = new.env(parent = eval_env))
        }, hzr_possible_false_maximum = pfm_flag)),
        # Keep the condition: its message is the replicate's failure reason.
        error = function(e) e
      )
    }

    # A replicate fails when its refit stopped with an error, or ran and came
    # back with a non-finite objective. isTRUE() also counts a missing
    # objective as non-finite, where `&&` would have met if (NA).
    gone <- character(0)
    failure <- if (inherits(boot_fit, "error")) {
      # A reason is a name in the tally, and R cannot index by the name "":
      # a bare stop() would drop out, and the tally would stop summing to
      # n_failed.
      # A limit refusal's long message would be a unique key per replicate;
      # it is tallied under its one short reason (#683).
      if (inherits(boot_fit, "hzr_limit_refusal")) {
        .hzr_limit_reason(boot_fit)
      } else {
        msg <- conditionMessage(boot_fit)
        if (nzchar(msg)) msg else "error with an empty message"
      }
    } else if (!is.null(.hzr_bootstrap_not_a_fit(boot_fit))) {
      # Read outside the tryCatch() above: `$` on an atomic vector ended the
      # whole run.
      .hzr_bootstrap_not_a_fit(boot_fit)
    } else if (!isTRUE(is.finite(boot_fit$fit$objective))) {
      "non-finite objective (did not converge)"
    } else if (boot_fit$fit$objective == -1e10) {
      # The optimizer and the multiphase likelihood clamp a non-finite
      # objective to 1e10, so a fit that never had a likelihood reports
      # objective = -1e10: finite, and counted as a success before (#373).
      "objective at the optimizer's -1e10 sentinel (no log-likelihood)"
    } else if (isFALSE(boot_fit$fit$converged)) {
      # Replicates run with their warnings muffled, so a refit that did not
      # converge -- including one stopped on a zeroed score (#518) -- was
      # counted as a success and its estimates pooled.
      "refit did not converge (converged = FALSE)"
    } else if (!is.numeric(boot_fit$fit$theta) ||
                 length(boot_fit$fit$theta) == 0L) {
      # A success with no estimates ended the run building its replicate row.
      "refit returned no parameter estimates"
    } else {
      # Separation in the resample: the estimate is where the optimizer gave
      # up on a likelihood still rising, and it passes every convergence
      # test. Pooled, it inflated the sd and the interval (#654). Like the
      # refit, the check fails only its own replicate, and quietly.
      mono <- tryCatch(suppressWarnings(.hzr_monotone_likelihood(boot_fit)),
                       error = function(e) e)
      # A phase with no events in the resample is flat in its own parameters
      # only. If the rest is at a maximum, the replicate is kept without that
      # phase's estimates (#662). Not under selection, where a missing
      # variable would count as not selected.
      if (isTRUE(mono) && !select_mode) {
        gone <- tryCatch(suppressWarnings(.hzr_vanished_phases(boot_fit)),
                         error = function(e) character(0))
        if (length(gone)) {
          mono <- tryCatch(
            suppressWarnings(.hzr_monotone_likelihood(boot_fit, without = gone)),
            error = function(e) e
          )
        }
      }
      if (inherits(mono, "error")) {
        paste("likelihood check failed:", conditionMessage(mono))
      } else if (isTRUE(mono)) {
        monotone_reason
      }
    }
    if (is.null(failure)) {
      n_success <- n_success + 1L
      lim <- boot_fit$fit$limit
      restarted <- is.list(lim) && identical(lim$outcome, "restarted")
      # In select mode the base refit is a fit of its own, and the screen
      # measured every candidate against it: a replicate whose base was
      # rescued is restarted, whatever its final fit did (#736).
      if (!restarted && select_mode) {
        lim <- pfm_state$base_fit$fit$limit
        restarted <- is.list(lim) && identical(lim$outcome, "restarted")
      }
      if (restarted) {
        n_restarted <- n_restarted + 1L
        restart_reasons <- .hzr_merge_reasons(
          restart_reasons,
          stats::setNames(1L, paste0("limit: ",
                                     .hzr_limit_describe(lim$trigger))))
      }
      # Every count below that marks a replicate as flagged, summed before
      # and after, so a replicate meeting several conditions is one flagged
      # replicate (#606). The Wald-fallback count is left out: it records
      # which criterion decided an entry, not a defect in the replicate.
      flag_total <- function() {
        n_unrep_scale_reps + n_possible_false_max_reps + n_gradient_fail_reps +
          n_uncomputable_reps + n_refit_failed_reps + n_wald_untested_reps +
          n_declined_reps + n_nonmonotone_reps
      }
      flags_before <- flag_total()
      if (identical(object$spec$dist, "weibull")) {
        mu_rep <- boot_fit$fit$theta[[1L]]
        if (.hzr_unrepresentable(mu_rep) || mu_rep == 0) {
          n_unrep_scale_reps <- n_unrep_scale_reps + 1L
        }
      }
      if (isTRUE(pfm_state$seen)) {
        n_possible_false_max_reps <- n_possible_false_max_reps + 1L
      }
      if (.hzr_failed_gradient_stop(boot_fit$fit) ||
            (is.list(pfm_state$base_fit) &&
               .hzr_failed_gradient_stop(pfm_state$base_fit$fit))) {
        n_gradient_fail_reps <- n_gradient_fail_reps + 1L
      }
      if (select_mode) {
        if (isTRUE(boot_fit$criteria$stopped_uncomputable)) {
          n_uncomputable_reps <- n_uncomputable_reps + 1L
        }
        if (length(boot_fit$criteria$refit_failures) > 0L) {
          n_refit_failed_reps <- n_refit_failed_reps + 1L
          if (isTRUE(boot_fit$criteria$stopped_refit_failed)) {
            n_refit_stopped_reps <- n_refit_stopped_reps + 1L
          }
        }
        # Replicates run quietly, so the screen's own warning about a
        # variable decided without a Wald test never reaches the user (#389).
        # Counted apart from a stop: a replicate can keep a variable untested
        # and later stop for want of a test on the other half.
        if (length(c(boot_fit$criteria$wald_untested_removals,
                     boot_fit$criteria$wald_untested_entries)) > 0L) {
          n_wald_untested_reps <- n_wald_untested_reps + 1L
        }
        uncomputable_reasons <- .hzr_merge_reasons(
          uncomputable_reasons, boot_fit$criteria$uncomputable_reasons
        )
        rep_reasons <- boot_fit$criteria$uncomputable_reasons
        rep_declined <- rep_reasons[names(rep_reasons) %in% declined_codes]
        if (!isTRUE(boot_fit$criteria$stopped_uncomputable) &&
              sum(rep_declined) > 0L) {
          n_declined_reps <- n_declined_reps + 1L
          # Tallied from these replicates only, so the warning's causes
          # describe the replicates its count names.
          declined_reasons <- .hzr_merge_reasons(declined_reasons,
                                                 rep_declined)
        }
        if (isTRUE((boot_fit$criteria$n_nonmonotone_entries %||% 0L) > 0L)) {
          n_nonmonotone_reps <- n_nonmonotone_reps + 1L
        }
        # Entries DECIDED by a Wald test, read off the accepted steps. The
        # screen's own `n_wald_fallbacks` counts every candidate it refitted
        # and tested, entered or not, and a step whose information cannot be
        # formed refits all of its candidates: counting those reported an
        # entry on a Wald test in a replicate that declined them all (#570).
        # Under the score criterion only: with `criterion = "wald"` every
        # entry is a Wald z by design, and none of them is a fallback.
        rep_steps <- boot_fit$steps
        n_fb <- if (is.data.frame(rep_steps) && nrow(rep_steps)) {
          sum(tolower(rep_steps$action) == "enter" &
                rep_steps$criterion %in% "score" &
                rep_steps$stat_type %in% "wald_z")
        } else {
          0L
        }
        if (n_fb > 0L) {
          n_wald_fallback_reps <- n_wald_fallback_reps + 1L
          n_wald_fallbacks <- n_wald_fallbacks + n_fb
        }
      }
      if (flag_total() > flags_before) {
        n_flagged_reps <- n_flagged_reps + 1L
      }
      theta_b <- boot_fit$fit$theta
      names_b <- if (select_mode) {
        .hzr_bootstrap_param_names(boot_fit)
      } else {
        param_names[seq_along(theta_b)]
      }
      # fixed_mask is NULL when nothing is fixed (every single-distribution
      # fit); otherwise it is aligned with theta. It also marks shapes a
      # constraint derives, which are exempt too; a conserved log_mu is
      # estimated, and re-solved per replicate, so it is not marked (#652).
      fixed_names <- union(fixed_names,
                           names_b[as.logical(boot_fit$fit$fixed_mask)])
      if (length(gone)) {
        vanished_phases <- .hzr_merge_reasons(
          vanished_phases, stats::setNames(rep(1L, length(gone)), gone))
        n_vanished_reps <- n_vanished_reps + 1L
        ph <- boot_fit$fit$phases
        kept <- -unlist(.hzr_split_theta(seq_along(theta_b), ph,
                                         boot_fit$fit$covariate_counts)[gone])
        theta_b <- theta_b[kept]
        names_b <- names_b[kept]
      }
      rep_list[[b]] <- data.frame(
        replicate = b,
        parameter = names_b,
        estimate  = as.numeric(theta_b),
        restarted = restarted,
        stringsAsFactors = FALSE
      )
    } else {
      n_failed <- n_failed + 1L
      failure_reasons <- .hzr_merge_reasons(
        failure_reasons, stats::setNames(1L, failure)
      )
    }

    if (verbose) utils::setTxtProgressBar(pb, b)
  }

  # Combine replicates
  replicates <- do.call(rbind, Filter(Negate(is.null), rep_list))
  if (is.null(replicates)) {
    replicates <- data.frame(replicate = integer(0),
                              parameter = character(0),
                              estimate = numeric(0),
                              restarted = logical(0),
                              stringsAsFactors = FALSE)
  }
  rownames(replicates) <- NULL

  # Summary statistics per parameter
  if (nrow(replicates) > 0) {
    summary_list <- lapply(split(replicates, replicates$parameter), function(d) {
      data.frame(
        parameter = d$parameter[1],
        n         = nrow(d),
        pct       = 100 * nrow(d) / n_boot,
        mean      = mean(d$estimate),
        # Scaled first: a Weibull mu below about 1e-154 squares to 0 inside
        # sd(), which then read 0 for replicates that moved (#599).
        sd        = {
          s <- max(abs(d$estimate))
          if (is.finite(s) && s > 0) stats::sd(d$estimate / s) * s else
            stats::sd(d$estimate)
        },
        min       = min(d$estimate),
        max       = max(d$estimate),
        ci_lower  = stats::quantile(d$estimate, 0.025),
        ci_upper  = stats::quantile(d$estimate, 0.975),
        stringsAsFactors = FALSE
      )
    })
    summary_df <- do.call(rbind, summary_list)
    rownames(summary_df) <- NULL
    if (select_mode) {
      # No single canonical variable order across replicates (different
      # replicates select different sets) -- rank by selection frequency,
      # most-selected first, ties broken alphabetically.
      summary_df <- summary_df[order(-summary_df$pct, summary_df$parameter), ]
    } else {
      # A phase that vanished in every replicate still has its rows, with
      # n = 0, so it cannot be missed.
      none <- setdiff(param_names, summary_df$parameter)
      if (length(none) && n_vanished_reps > 0L) {
        summary_df <- rbind(summary_df, data.frame(
          parameter = none, n = 0L, pct = 0, mean = NA_real_, sd = NA_real_,
          min = NA_real_, max = NA_real_, ci_lower = NA_real_,
          ci_upper = NA_real_, stringsAsFactors = FALSE))
      }
      # Sort by parameter order in the original model
      idx_order <- match(summary_df$parameter, param_names)
      summary_df <- summary_df[order(idx_order), ]
    }
  } else {
    summary_df <- data.frame(parameter = character(0), n = integer(0),
                              pct = numeric(0), mean = numeric(0),
                              sd = numeric(0), min = numeric(0),
                              max = numeric(0), ci_lower = numeric(0),
                              ci_upper = numeric(0),
                              stringsAsFactors = FALSE)
  }

  # A parameter the data inform moves between resamples, so a free parameter
  # that did not move across the replicates that estimated it was not
  # re-estimated (#373). AGENTS.md prescribes asserting that a free parameter
  # varies; this is that assertion. "Did not move" is relative to its size:
  # identical replicates can differ in the last bits, so sd was 1e-14 around
  # a mean of 50 for a fit started at theta = 50. A parameter estimated only
  # once has no spread to read, and is skipped.
  # The spread is read as the range, not the sd: a Weibull mu that is tiny
  # but representable, below about 1e-154, squares to 0 inside sd(), which
  # then reads 0 for replicates that did move (#599). The range takes no
  # square, and is relative to the largest replicate, as sd was to the mean.
  spread_flat <- vapply(summary_df$parameter, function(p) {
    est <- replicates$estimate[replicates$parameter == p]
    # A non-finite replicate (an overflowed Weibull mu, which the
    # unrepresentable-scale count reports) has no spread to read: Inf <= Inf
    # would call it flat, so it is skipped, as sd()'s NaN skipped it before.
    length(est) > 1L && all(is.finite(est)) && isTRUE(
      diff(range(est)) <= sqrt(.Machine$double.eps) * max(abs(est)))
  }, logical(1))
  flat <- summary_df$parameter[
    spread_flat & !summary_df$parameter %in% fixed_names
  ]
  if (length(flat)) {
    n_flat <- summary_df$n[match(flat, summary_df$parameter)]
    plural <- length(flat) > 1L
    warning("hzr_bootstrap(): free parameter", if (plural) "s", " ",
            paste0("`", flat, "`", collapse = ", "),
            if (plural) " were" else " was", " identical in ",
            if (all(n_flat == n_success)) {
              paste0("all ", n_success, " successful replicates")
            } else {
              paste0("every replicate that estimated ",
                     if (plural) "them" else "it")
            },
            " (sd = 0: no spread to within rounding). A parameter the data inform ",
            "moves between resamples, so the replicates did not re-estimate ",
            if (plural) "these" else "it", ", or the data do not inform ",
            if (plural) "them" else "it", ", and the summary's sd and ",
            "interval carry no sampling variation",
            if (select_mode) {
              paste0(", and the selection frequencies from these replicates ",
                     "are not evidence either")
            },
            ". One cause is a fit that never left its starting values.",
            call. = FALSE)
  }

  # A selection frequency is the whole deliverable of a select-mode run, so a
  # screen that never selected anything is the result being empty rather than
  # a quiet edge case.  It cannot be read off the object either: the base
  # model's own parameters appear in every replicate by construction, so they
  # fill the summary at pct = 100 and the table looks like a set of perfectly
  # reliable variables.
  if (select_mode && n_success > 0L) {
    # Named by the helper that names the replicates' parameters: coef() of a
    # single-distribution fit has no names, so against it every base
    # parameter counted as selected and this never fired.
    selected <- setdiff(unique(replicates$parameter),
                        .hzr_bootstrap_param_names(object))
    if (length(selected) == 0L) {
      warning("Bootstrap selection selected no covariate in any of the ",
              n_success, " successful replicates. The summary holds only the ",
              "base model's parameters, each at pct = 100. Common causes: ",
              "`slentry` stricter than intended; a `scope` naming columns ",
              "absent from the data; or a base fit whose stored call cannot ",
              "be rewritten for the refit.", call. = FALSE)
    }
  }

  # These codes all mean "no criterion tested this candidate", so all belong
  # in the warning below. They differ in mechanism: a reason the score
  # criterion refits for (.hzr_score_fallback_reasons) still on a row means
  # the rescuing refit errored or did not converge, and fallback_no_variance
  # means it converged but yielded no standard error to test with. The set is
  # read, not written out: replicates run under suppressWarnings(), so a
  # reason missing here leaves its failed rescue with no trace but a count
  # (#570).
  n_indefinite <- sum(unname(uncomputable_reasons[
    c(.hzr_score_fallback_reasons, "fallback_no_variance")]), na.rm = TRUE)

  if (n_uncomputable_reps > 0L) {
    warning(n_uncomputable_reps, " of ", n_success, " successful replicates ",
            "stopped because no remaining candidate could be tested -- each ",
            "was declined before a test, its refit failed, or its test ",
            "statistic could not be computed -- rather than because no ",
            "candidate met `slentry` ",
            "or `slstay`. Every reported selection frequency is biased by ",
            "them: a candidate they could not test for entry counts as not ",
            "selected, and one they could not test for removal as selected. ",
            "The causes listed are pooled over every successful replicate, ",
            "not only those that stopped.",
            .hzr_format_reasons(uncomputable_reasons,
                                .hzr_objective_name(object)),
            call. = FALSE)
  } else if (n_indefinite > 0L) {
    # No replicate stopped, so the branch above stays quiet. Under
    # `criterion = "score"` such a candidate is refit and Wald-tested, so
    # reaching this count means the refit failed and it went untested after
    # all -- and these are typically the strong ones, which depresses exactly
    # the selection frequencies a screen exists to measure.
    warning(n_indefinite, " candidate test(s) across ", n_success,
            " replicates, counted once at each step that tried one, were ",
            "done by NEITHER criterion: the score ",
            "statistic could not be computed, and the Wald refit that would ",
            "have rescued them either failed to converge (the candidate ",
            "keeps the score's reason, such as `information_indefinite` or ",
            "`nuisance_singular`) or converged without a usable ",
            "variance to test with (`fallback_no_variance`). Under ",
            "`information_indefinite` or `coefficient_diverging` these are ",
            "often STRONG candidates, since a large effect is what drives ",
            "them, so their selection frequencies are understated rather ",
            "than merely noisy. Under `nuisance_singular` the score failed ",
            "at the replicate's current model, so it says nothing about the ",
            "candidate's strength, though the failed refit may still be the ",
            "candidate's own. See ",
            "`$uncomputable_reasons` for which mechanism.", call. = FALSE)
  }

  if (n_unrep_scale_reps > 0L) {
    warning(n_unrep_scale_reps, " of ", n_success, " successful replicates ",
            "reported a Weibull scale mu that cannot be represented (Inf, 0 ",
            "or a subnormal number), so the summary of mu is not usable; the ",
            "other parameters' estimates are unaffected",
            if (select_mode) {
              paste0(" (a screen whose candidate refits failed is reported ",
                     "separately)")
            },
            ". A covariate far from zero is the usual cause: centre or ",
            "rescale the covariates and refit.",
            call. = FALSE)
  }

  if (n_possible_false_max_reps > 0L) {
    warning(warningCondition(paste0(
      n_possible_false_max_reps, " of ", n_success, " successful replicates ",
      "had a fit that may not be at a maximum, in the base fit or a refit: ",
      "it converged with a relative gradient above 1e-3, where a fit can ",
      "stop far below its best log-likelihood (#531). Their estimates, and ",
      "in a stepwise screen their selections, are pooled with the others. ",
      "Check the base fit from other starting values, or centre or rescale ",
      "the covariates."),
      class = "hzr_possible_false_maximum"))
  }

  if (n_gradient_fail_reps > 0L) {
    warning(n_gradient_fail_reps, " of ", n_success, " successful replicates ",
            "had a fit that stopped on nlm() code 4 or 5 and failed the ",
            "relative-gradient test SAS/C HAZARD requires, in the base fit or ",
            "the final fit: its estimates may not be at the maximum. They are ",
            "pooled with the others. Raise control$maxit, or centre or ",
            "rescale the covariates.", call. = FALSE)
  }

  if (n_refit_failed_reps > 0L) {
    warning(n_refit_failed_reps, " of ", n_success, " successful replicates ",
            "had a candidate refit fail in the stepwise screen (",
            n_refit_stopped_reps, " stopped on it), so that candidate was ",
            "never tested: it counts as not selected, or for a removal as ",
            "kept, and the selection frequencies are biased by it. Run ",
            "hzr_stepwise() on the base fit to see the refit's error.",
            call. = FALSE)
  }

  if (n_wald_untested_reps > 0L) {
    warning(n_wald_untested_reps, " of ", n_success, " successful replicates ",
            "decided a variable without a Wald test: a removal it could not ",
            "test left the variable in, and an entry it could not test left ",
            "it out, each counted as if tested. Cause: ",
            .hzr_score_reason_text("wald_no_variance"), ". See ",
            "`$uncomputable_reasons`.", call. = FALSE)
  }

  if (n_nonmonotone_reps > 0L) {
    warning(n_nonmonotone_reps, " of ", n_success, " successful replicates ",
            "had a forward step LOWER the ", .hzr_objective_name(object),
            ". Entered models are ",
            "nested, so that cannot happen at the optimum -- those replicates ",
            "continued from a refit that did not converge, and the variables ",
            "they selected afterwards are in the pooled frequencies on the ",
            "same footing as everything else. See ",
            "`$n_nonmonotone_replicates`.", call. = FALSE)
  }

  if (n_declined_reps > 0L) {
    warning(n_declined_reps, " of ", n_success, " successful replicates ",
            "completed after declining a candidate entry without testing it, ",
            "so unless a later step tested and entered it, it counts as not ",
            "selected and its selection frequency may be understated.",
            .hzr_format_reasons(declined_reasons, .hzr_objective_name(object)),
            " See `$uncomputable_reasons`.",
            call. = FALSE)
  }

  if (n_wald_fallback_reps > 0L) {
    warning(n_wald_fallback_reps, " of ", n_success, " successful replicates ",
            "entered at least one variable on a Wald test rather than on the ",
            "score statistic (", n_wald_fallbacks, " candidate(s) in total), ",
            "because the score could not test them. Those entries were ",
            "decided by a different criterion from the rest of the run, and ",
            "they are in the pooled frequencies on the same footing as ",
            "everything else. See `$n_wald_fallbacks`.", call. = FALSE)
  }

  if (n_vanished_reps > 0L) {
    warning("hzr_bootstrap(): in ", n_vanished_reps, " of ", n_success,
            " successful replicates a phase had no events left to fit (",
            paste0("`", names(vanished_phases), "` in ", vanished_phases,
                   collapse = ", "),
            "). Those replicates keep the other phases' estimates and give ",
            "none for that phase, so its rows of the summary describe only ",
            "the resamples in which it was found, as their `n` shows. A ",
            "phase that vanishes often is weakly supported by the data.",
            call. = FALSE)
  }

  n_monotone <- unname(failure_reasons[monotone_reason])
  if (n_success > 0L && isTRUE(n_monotone > 0L)) {
    warning("hzr_bootstrap(): ", n_monotone, " of ", n_boot, " replicates ",
            "were dropped because their likelihood was flat or still ",
            "rising past the estimate: an estimate at infinity, as under ",
            "separation in the resample, one the data do not determine, ",
            "or a refit that stopped short of its maximum. ",
            "The summary is over the ", n_success, " that remain, so it is ",
            "conditional on a resample in which the model is identified: it ",
            "understates the uncertainty of the parameters involved, and ",
            "dropping whole replicates moves the others' intervals too.",
            if (n_monotone >= 0.2 * n_boot) {
              paste0(" With ", round(100 * n_monotone / n_boot), "% of ",
                     "replicates dropped, treat the summary as unreliable: ",
                     "in a large share of resamples the model is not ",
                     "identified or the refit stopped short. Check the ",
                     "fit's convergence and try other starts; if the ",
                     "likelihood is still flat, simplify the model, or fit ",
                     "fewer covariates in the phase with few events.")
            },
            " See `$failure_reasons`.", call. = FALSE)
  }

  # Every replicate failed. The result holds no replicates and an empty
  # summary, and said so only in its counts. Partial failure is not warned
  # about here; its reasons are still in `failure_reasons`.
  if (n_success == 0L) {
    warning("hzr_bootstrap(): no replicate succeeded out of n_boot = ",
            n_boot, ". The most common failure (", failure_reasons[[1L]],
            " of ", n_failed, "): ", names(failure_reasons)[1L],
            ". See `$failure_reasons` for every reason.", call. = FALSE)
  }

  result <- list(
    replicates = replicates,
    summary    = summary_df,
    n_success  = n_success,
    n_failed   = n_failed,
    failure_reasons = failure_reasons,
    n_restarted = if (identical(object$spec$dist, "multiphase")) {
      n_restarted
    } else {
      NA_integer_
    },
    restart_reasons = restart_reasons,
    n_vanished_replicates     = n_vanished_reps,
    vanished_phases           = vanished_phases,
    n_uncomputable_replicates = n_uncomputable_reps,
    uncomputable_reasons      = uncomputable_reasons,
    n_nonmonotone_replicates  = n_nonmonotone_reps,
    n_wald_fallback_replicates = n_wald_fallback_reps,
    n_wald_fallbacks          = n_wald_fallbacks,
    # Each of these was reported only by a warning, so a saved result or one
    # returned under suppressWarnings() carried no record of it (#606).
    n_unrep_scale_replicates        = n_unrep_scale_reps,
    n_possible_false_max_replicates = n_possible_false_max_reps,
    n_gradient_fail_replicates      = n_gradient_fail_reps,
    n_refit_failed_replicates       = n_refit_failed_reps,
    n_refit_stopped_replicates      = n_refit_stopped_reps,
    n_wald_untested_replicates      = n_wald_untested_reps,
    n_declined_replicates           = n_declined_reps,
    n_flagged_replicates            = n_flagged_reps,
    mode      = if (select_mode) "select" else "refit",
    # What print() calls the objective a forward step lowered (#563).
    objective_name = .hzr_objective_name(object)
  )
  if (select_mode) {
    result$scope <- scope
    # Carried from the up-front screen: the replicate screens run
    # muffled, so this is the only record of names ignored (#442).
    result$unresolved <- upfront_screen$scope$unresolved
  }
  class(result) <- "hzr_bootstrap"
  result
}

#' @rdname hzr_bootstrap
#' @param x An `hzr_bootstrap` object.
#' @param digits Number of decimal places for formatting.
#' @export
print.hzr_bootstrap <- function(x, digits = 4, ...) {
  cat("Bootstrap inference for hazard model\n")
  mode <- x$mode %||% "refit"
  cat("Mode:", if (identical(mode, "select")) {
    "embedded stepwise selection"
  } else {
    "fixed refit"
  }, "\n")
  cat("Replicates:", x$n_success, "successful,", x$n_failed, "failed\n")
  # Shown even at 0 for a multiphase fit: a line printed only on bad news
  # cannot be told from one its author forgot. NA marks a fit with no limit
  # layer, where the line would mean nothing.
  if (!is.null(x$n_restarted) && !is.na(x$n_restarted)) {
    cat("Restarted replicates:", x$n_restarted, "of", x$n_success,
        "successful\n")
  }
  if (isTRUE(x$n_vanished_replicates > 0L)) {
    cat("Replicates missing a phase's estimates: ", x$n_vanished_replicates,
        " of ", x$n_success, " successful (",
        paste0(names(x$vanished_phases), " in ", x$vanished_phases,
               collapse = ", "), ")\n", sep = "")
  }
  # Flagged replicates (#606): pooled as successes, so the line above alone
  # reads as clean. Shown even when none is flagged, as n_restarted is: a
  # line printed only on bad news cannot be told from a version that never
  # counted. Refit-mode results carry the select-only counts as 0L.
  # n_refit_stopped_replicates is a subset of n_refit_failed_replicates.
  flag_labels <- c(
    n_possible_false_max_replicates = "possible false maximum",
    n_gradient_fail_replicates      = "stopped on a failed gradient test",
    n_unrep_scale_replicates        = "Weibull mu not representable",
    n_nonmonotone_replicates        = paste("a forward step lowered the",
                                            x$objective_name %||%
                                              "log-likelihood"),
    n_uncomputable_replicates       = "screen stopped: no candidate testable",
    n_refit_failed_replicates       = "a candidate refit failed",
    n_wald_untested_replicates      = "a variable decided without a Wald test",
    n_declined_replicates           = "a candidate entry declined untested"
  )
  # A result saved by an earlier version lacks some or all of these fields.
  flags <- vapply(names(flag_labels), function(f) {
    as.integer(x[[f]] %||% 0L)
  }, integer(1))
  # The counts overlap, so only the stored union is exact. A result saved by
  # an earlier version has no union, and most counts were never stored, so
  # zero there is not "none": the largest stored count is a lower bound,
  # and with none above zero the answer is unknown.
  n_flagged <- x$n_flagged_replicates
  cat("Flagged replicates (pooled with the others): ",
      if (is.null(n_flagged)) {
        if (any(flags > 0L)) {
          paste0("at least ", max(flags), " of ", x$n_success, " successful")
        } else {
          "not recorded (result saved by an earlier version)"
        }
      } else if (n_flagged > 0L) {
        paste0(n_flagged, " of ", x$n_success, " successful")
      } else {
        "none"
      }, "\n", sep = "")
  for (f in names(flags)[flags > 0L]) {
    cat("  ", flags[[f]], ": ", flag_labels[[f]], "\n", sep = "")
  }
  for (arg in names(x$unresolved)) {
    if (length(x$unresolved[[arg]]) > 0L) {
      cat("Unresolved `", arg, "`, ignored: ",
          paste(encodeString(x$unresolved[[arg]], quote = "\""),
                collapse = ", "), "\n", sep = "")
    }
  }
  cat("\n")
  if (nrow(x$summary) > 0) {
    display <- x$summary
    for (col in c("pct", "mean", "sd", "min", "max",
                   "ci_lower", "ci_upper")) {
      display[[col]] <- round(display[[col]], digits)
    }
    print(display, row.names = FALSE)
  }
  invisible(x)
}


# =========================================================================
# hzr_competing_risks -- Cumulative incidence with Greenwood variance
# =========================================================================

#' Competing risks cumulative incidence
#'
#' Compute cumulative incidence functions for multiple competing event
#' types using the Aalen-Johansen estimator with Greenwood variance.
#' This is the R equivalent of the SAS `markov.sas` macro.
#'
#' Unlike the naive 1 - KM estimator (which overestimates incidence when
#' competing risks exist), this provides the correct marginal cumulative
#' incidence for each event type.
#'
#' @note This estimator is **unweighted**: every observation contributes a
#'   unit count to the at-risk and event tallies. There is no `weights`
#'   argument, so case or inverse-probability weights are not yet supported
#'   for competing-risks incidence (unlike [hazard()], which accepts
#'   `weights`). Pre-expand weighted rows to individual records if an
#'   approximate weighted estimate is needed.
#'
#' @param time Numeric vector of follow-up times.
#' @param event Integer vector of event type indicators:
#'   0 = censored, 1 = event type 1, 2 = event type 2, etc.
#'
#' @return A data frame with one row per unique event time and columns:
#' \describe{
#'   \item{time}{Event time.}
#'   \item{n_risk}{Number at risk.}
#'   \item{n_event_1, n_event_2, ...}{Events of each type at this time.}
#'   \item{n_censor}{Number censored at this time.}
#'   \item{surv}{Overall event-free survival (freedom from all events).}
#'   \item{incid_1, incid_2, ...}{Cumulative incidence for each event type.}
#'   \item{se_surv}{Standard error of overall survival.}
#'   \item{se_1, se_2, ...}{Standard error of each cumulative incidence.}
#' }
#'
#' @examples
#' data(valves)
#' valves_cc <- na.omit(valves)
#' # Combine death and PVE into a competing risks event variable
#' # 0 = censored, 1 = death, 2 = PVE
#' event_cr <- ifelse(valves_cc$dead == 1, 1L,
#'                    ifelse(valves_cc$pve == 1, 2L, 0L))
#' time_cr <- pmin(valves_cc$int_dead, valves_cc$int_pve)
#' cr <- hzr_competing_risks(time_cr, event_cr)
#' head(cr)
#'
#' @references
#' Aalen O, Johansen S (1978). An empirical transition matrix for
#' non-homogeneous Markov chains based on censored observations.
#' *Scand J Statist* 5(3):141--150.
#'
#' Kalbfleisch JD, Prentice RL (1980). *The Statistical Analysis of Failure
#' Time Data.* Wiley, New York.
#' @seealso [hzr_kaplan()] for single-event survival estimation.
#' @export
hzr_competing_risks <- function(time, event) {
  if (!is.numeric(time) || !is.numeric(event)) {
    stop("'time' and 'event' must be numeric vectors.", call. = FALSE)
  }
  if (length(time) != length(event)) {
    stop("'time' and 'event' must have the same length.", call. = FALSE)
  }

  event_types <- sort(setdiff(unique(event), 0))
  n_types <- length(event_types)
  if (n_types == 0) {
    stop("No events found (all observations are censored).", call. = FALSE)
  }

  # Sort by time
  ord <- order(time)
  time_s <- time[ord]
  event_s <- event[ord]
  n_total <- length(time_s)

  # Unique event times (where at least one event occurred)
  u_times <- sort(unique(time_s[event_s > 0]))
  out_n <- length(u_times)

  # Initialize output
  n_risk <- numeric(out_n)
  n_censor_out <- numeric(out_n)
  n_event_mat <- matrix(0, nrow = out_n, ncol = n_types)
  colnames(n_event_mat) <- paste0("n_event_", event_types)

  # Cumulative incidence vectors
  surv <- numeric(out_n)
  incid <- matrix(0, nrow = out_n, ncol = n_types)
  colnames(incid) <- paste0("incid_", event_types)

  # Variance (diagonal of Greenwood matrix -- simplified)
  var_surv <- numeric(out_n)
  var_incid <- matrix(0, nrow = out_n, ncol = n_types)

  prev_surv <- 1.0
  prev_incid <- rep(0, n_types)
  prev_var_surv <- 0
  prev_var_incid <- rep(0, n_types)
  at_risk <- n_total

  for (k in seq_along(u_times)) {
    t_k <- u_times[k]

    # Censored before this time (between previous event time and t_k)
    prev_t <- if (k == 1) 0 else u_times[k - 1]
    censored_between <- sum(event_s == 0 & time_s > prev_t & time_s < t_k)
    at_risk <- at_risk - censored_between

    n_risk[k] <- at_risk

    # Events and censored AT this time
    at_time <- time_s == t_k
    for (j in seq_along(event_types)) {
      n_event_mat[k, j] <- sum(event_s == event_types[j] & at_time)
    }
    n_censor_out[k] <- sum(event_s == 0 & at_time)
    total_events_k <- sum(n_event_mat[k, ])

    # Aalen-Johansen update
    if (at_risk > 0) {
      # Transition probabilities
      d_total <- total_events_k / at_risk
      surv[k] <- prev_surv * (1 - d_total)

      for (j in seq_along(event_types)) {
        d_j <- n_event_mat[k, j] / at_risk
        incid[k, j] <- prev_incid[j] + prev_surv * d_j
      }

      # Greenwood variance update (simplified diagonal)
      if (at_risk > total_events_k && at_risk > 0) {
        greenwood_term <- total_events_k / (at_risk * (at_risk - total_events_k))
        var_surv[k] <- surv[k]^2 *
          (prev_var_surv / max(prev_surv^2, .Machine$double.xmin) +
             greenwood_term)

        for (j in seq_along(event_types)) {
          d_j <- n_event_mat[k, j] / at_risk
          var_incid[k, j] <- prev_var_incid[j] +
            prev_surv^2 * d_j * (1 - d_j) / at_risk
        }
      } else {
        var_surv[k] <- prev_var_surv
        var_incid[k, ] <- prev_var_incid
      }
    } else {
      surv[k] <- prev_surv
      incid[k, ] <- prev_incid
      var_surv[k] <- prev_var_surv
      var_incid[k, ] <- prev_var_incid
    }

    # Decrease at-risk by events + censored AT this time
    at_risk <- at_risk - total_events_k - n_censor_out[k]

    prev_surv <- surv[k]
    prev_incid <- incid[k, ]
    prev_var_surv <- var_surv[k]
    prev_var_incid <- var_incid[k, ]
  }

  # Assemble result
  result <- data.frame(
    time     = u_times,
    n_risk   = n_risk,
    n_event_mat,
    n_censor = n_censor_out,
    surv     = surv,
    incid,
    se_surv  = sqrt(pmax(var_surv, 0)),
    stringsAsFactors = FALSE
  )

  # Add SE columns for each event type
  for (j in seq_along(event_types)) {
    result[[paste0("se_", event_types[j])]] <-
      sqrt(pmax(var_incid[, j], 0))
  }

  class(result) <- c("hzr_competing_risks", "data.frame")
  result
}

#' @rdname hzr_competing_risks
#' @param x An `hzr_competing_risks` object.
#' @param digits Number of decimal places for formatting.
#' @param ... Additional arguments (ignored).
#' @export
print.hzr_competing_risks <- function(x, digits = 4, ...) {
  incid_cols <- grep("^incid_", names(x), value = TRUE)
  cat("Competing risks cumulative incidence\n")
  cat("Event types:", length(incid_cols), " | Time points:", nrow(x), "\n")
  if (nrow(x) > 0) {
    cat("Final survival:", round(x$surv[nrow(x)], digits), "\n")
    for (col in incid_cols) {
      cat("Final", col, ":", round(x[[col]][nrow(x)], digits), "\n")
    }
  }
  cat("\n")
  display <- x
  for (col in c("surv", incid_cols, "se_surv",
                 grep("^se_\\d", names(x), value = TRUE))) {
    if (col %in% names(display)) {
      display[[col]] <- round(display[[col]], digits)
    }
  }
  class(display) <- "data.frame"
  print(utils::head(display, 15), row.names = FALSE)
  if (nrow(display) > 15) cat("... (", nrow(display) - 15, " more rows)\n")
  invisible(x)
}

#' Whether a fit stopped on nlm() code 4 or 5 and failed the gradient test
#'
#' The condition on which `hazard()` warns that the optimizer reported
#' convergence but the estimates fail the relative-gradient test. That
#' warning is unclassed, so `hzr_bootstrap()` reads the fit's state instead.
#' Keep in step with the test in `hazard()`.
#' @param fit_state A fit's `$fit` list.
#' @return `TRUE` or `FALSE`.
#' @noRd
.hzr_failed_gradient_stop <- function(fit_state) {
  isTRUE(fit_state$converged) &&
    isTRUE(fit_state$polish_code %in% c(4L, 5L)) &&
    !isTRUE(.hzr_unit_gradient(fit_state) <= .Machine$double.eps^(1 / 3))
}
