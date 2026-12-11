# score-candidates.R -- Score (Q) statistics for every candidate left out of a
# fitted model: SAS PROC HAZARD's "Summary of Variables not in the Model
# (Based on Q Statistics)", on its own.

#' Score statistics for the variables not in a fitted model
#'
#' Scores every candidate variable against a fitted model without refitting
#' it, and returns one row per phase and candidate. This is the table SAS
#' `PROC HAZARD` prints as "Summary of Variables not in the Model (Based on Q
#' Statistics)". SAS prints it at every step of a forward selection, and on
#' its own for a model fitted with `SELECTION FORWARD ... MAXSTEPS=0`: the
#' variables marked `/I` forced in, then every variable left out scored
#' against them, which is how an analyst checks a finished model for
#' anything it missed.
#'
#' @details
#' For a candidate \eqn{x} entered in a phase, let \eqn{u} be the score
#' (the derivative of the log-likelihood) for its coefficient at the fitted
#' model with that coefficient at 0, and \eqn{v} its observed information
#' adjusted for the model's free parameters. The columns are:
#'
#' * `estimate`, \eqn{u / v}: one Newton step from 0, the coefficient the
#'   candidate would take if it entered, to a first approximation;
#' * `std_error`, \eqn{1 / \sqrt{v}};
#' * `z_stat`, `estimate / std_error`, whose square is the score statistic
#'   \eqn{Q = u^2 / v};
#' * `p_value`, the two-sided p-value of `z_stat`, which is that of \eqn{Q}
#'   on 1 degree of freedom.
#'
#' These are the formulas of SAS's `dqstat.c`, so on the same model and data
#' the two agree to optimizer tolerance. The fitted model is not refitted
#' for any candidate, which is what makes a screen of a few hundred
#' candidates fast.
#'
#' A candidate that could not be scored keeps its row. Its statistics
#' are `NA` and `reason` says why. Read `reason` before treating such a row
#' as an uninteresting candidate:
#'
#' * `information_indefinite` and `coefficient_diverging` mean the
#'   approximation at 0 broke down. That
#'   is what a large effect looks like, so these rows are often the
#'   strongest candidates on offer. SAS declines the same
#'   candidates: its `****` flag is `coefficient_diverging`, and as there,
#'   `estimate` is kept for it while the rest is `NA`. [hzr_stepwise()]
#'   refits such candidates and tests them by Wald instead; to assess one
#'   here, refit the model with it entered.
#' * `information_nonpositive` means the candidate's own observed
#'   information at 0 was not positive, before any adjustment for the model.
#'   The usual cause is in the data: interval- or left-censored rows, whose
#'   difference-of-survival terms can bend the curvature the wrong way, most
#'   often on a multiphase fit. It says nothing about the candidate's
#'   strength either way. [hzr_stepwise()] refits such candidates and tests
#'   them by Wald instead; to assess one here, refit the model with it
#'   entered.
#' * `nuisance_singular` means the fitted model's own information could not
#'   be inverted, so no candidate could be scored against it.
#' * `collinear` (SAS's `**` flag), `constant`, `missing_values`,
#'   `non_numeric`, `not_single_column`, `duplicate_column` and
#'   `not_expandable` describe the candidate's column, and no refit would
#'   make it testable.
#' * `no_information` and `nonfinite` mean the score or information could
#'   not be computed for the extended model.
#'
#' A warning names how many rows carry one of the first four reasons.
#'
#' Not reproduced: SAS's "Moves Remaining" column, which counts a
#' variable's remaining moves within a stepwise run and means nothing for a
#' model scored on its own.
#'
#' @param fit A fitted, converged `hazard` object.
#' @param scope Which candidates to score, as in [hzr_stepwise()]. `NULL`
#'   (the default) scores every column of `data` that could enter, other
#'   than the response, in every phase. A fit made with `time =` and
#'   `status =` names no response, so its response columns are found by
#'   value: a column equal to the fitted times row for row, or whose values
#'   map one-to-one onto the fitted status, is left out. For a
#'   single-distribution model, a
#'   one-sided formula (`~ age + mal`) or a character vector of names. For a
#'   multiphase model, a named list of one-sided formulas keyed by phase,
#'   such as `list(early = ~ age + mal, late = ~ age)`; a phase left out, or
#'   given `NULL`, is not scored. A variable already in a phase is not
#'   scored in that phase.
#' @param data The data frame `fit` was fitted on, with the candidate
#'   columns added, in the same row order. Candidates are read from it
#'   position by position, so a sorted or filtered copy is refused.
#'
#' @return A data frame with one row per phase and candidate, in the order
#'   of `scope`, and columns `phase` (`NA` for a single-distribution model),
#'   `variable`, `estimate`, `std_error`, `z_stat`, `p_value`, `q_stat` (the
#'   score statistic, `z_stat^2`) and `reason` (`NA` for a scored row,
#'   otherwise one of the codes in Details). A zero-row data frame with the
#'   same columns when there is no candidate.
#'
#' @seealso [hzr_stepwise()], whose `$step_tables` holds this table for each
#'   step of a selection.
#'
#' @examples
#' data(avc)
#' avc <- na.omit(avc)
#' fit <- hazard(survival::Surv(int_dead, dead) ~ age,
#'               data = avc, dist = "weibull", fit = TRUE,
#'               theta = c(mu = 0.01, nu = 0.5, 0))
#' hzr_score_candidates(fit, scope = ~ mal + com_iv + opmos, data = avc)
#'
#' @export
hzr_score_candidates <- function(fit, scope = NULL, data) {
  if (!inherits(fit, "hazard")) {
    stop("`fit` must be a `hazard` object.", call. = FALSE)
  }
  if (!isTRUE(fit$fit$converged) || length(fit$fit$theta) == 0L) {
    stop("`fit` must be a converged fit with estimated coefficients: the ",
         "score statistics are evaluated at its estimates.", call. = FALSE)
  }
  if (missing(data) || !is.data.frame(data)) {
    stop("`data` must be a data frame (the frame `fit` was fitted on, with ",
         "the candidate columns).", call. = FALSE)
  }
  data <- .hzr_align_time_zero(fit, data)
  .hzr_check_data_row_order(fit, data, score = TRUE)

  cands <- .hzr_stepwise_candidates(fit, scope = scope, data = data)
  if (length(cands) == 0L) {
    return(.hzr_score_table_out(NULL))
  }
  # Inverted once and reused for every candidate.
  nuisance <- .hzr_score_nuisance(fit)
  rows <- .hzr_score_candidate_rows(fit, cands, data, nuisance,
                                    screen = TRUE)

  # Not information_nonpositive: that is the candidate's own information,
  # not positive before any adjustment, usually from interval- or
  # left-censored rows (score-test.R), and no sign of a large effect
  # (#814 review). It warns on its own below.
  strong <- rows$reason %in% c("information_indefinite",
                               "coefficient_diverging")
  if (any(strong)) {
    warning(warningCondition(paste0(
      sum(strong), " candidate(s) could not be scored because the score ",
      "test's approximation at a coefficient of 0 broke down, which is what ",
      "a large effect looks like: ",
      paste(utils::head(.hzr_score_token(rows[strong, ]), 10L),
            collapse = ", "),
      if (sum(strong) > 10L) ", ..." else "",
      ". They are often the strongest candidates, not the weakest. Refit ",
      "the model with one entered to test it, or see `reason`."
    ), class = "hzr_score_strong_unscored"))
  }
  nonpos <- rows$reason %in% "information_nonpositive"
  if (any(nonpos)) {
    warning(warningCondition(paste0(
      sum(nonpos), " candidate(s) could not be scored because their own ",
      "observed information at a coefficient of 0 was not positive: ",
      paste(utils::head(.hzr_score_token(rows[nonpos, ]), 10L),
            collapse = ", "),
      if (sum(nonpos) > 10L) ", ..." else "",
      ". The usual cause is interval- or left-censored rows, and it says ",
      "nothing about the candidate's strength. Refit the model with one ",
      "entered to test it, or see `reason`."
    ), class = "hzr_score_information_nonpositive"))
  }
  if (any(rows$reason %in% "nuisance_singular")) {
    warning(warningCondition(paste0(
      "No candidate could be scored: the fitted model's information matrix ",
      "could not be inverted, so there is nothing to adjust the scores for. ",
      "Check that `fit` is at a maximum (its `rcond` and `pd`)."
    ), class = "hzr_score_nuisance_singular"))
  }
  .hzr_score_table_out(rows)
}

#' `"var"` or `"var@phase"` tokens for rows of a score table
#' @keywords internal
#' @noRd
.hzr_score_token <- function(rows) {
  ifelse(is.na(rows$phase), rows$variable,
         paste0(rows$variable, "@", rows$phase))
}

#' The public shape of a score table
#'
#' @param rows `.hzr_score_candidate_rows()` output, or `NULL` for none.
#' @keywords internal
#' @noRd
.hzr_score_table_out <- function(rows) {
  if (is.null(rows)) {
    return(data.frame(
      phase = character(), variable = character(), estimate = numeric(),
      std_error = numeric(), z_stat = numeric(), p_value = numeric(),
      q_stat = numeric(), reason = character(), stringsAsFactors = FALSE
    ))
  }
  data.frame(
    phase     = rows$phase,
    variable  = rows$variable,
    estimate  = rows$estimate,
    std_error = rows$std_error,
    z_stat    = rows$z_stat,
    p_value   = rows$p_value,
    q_stat    = rows$stat,
    reason    = rows$reason,
    stringsAsFactors = FALSE
  )
}
