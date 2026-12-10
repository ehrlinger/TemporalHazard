# stepwise-step.R -- Per-step drivers for hzr_stepwise()
#
# Step 8.4-8.5 of STEPWISE-DESIGN.md.  One forward step or one backward
# step, driven by the unified `.hzr_candidate_score()` wrapper.  Higher
# level control (two-way loop, MOVE cap, force_in, max_steps) lives in
# the hzr_stepwise() driver to be built in sec.8.6.

# ---------------------------------------------------------------------------
# Candidate enumeration
# ---------------------------------------------------------------------------

#' The columns of `data` that hold the response
#'
#' A default scope offers every column of `data` except the response. A
#' formula fit names the response on its left-hand side. A vector-interface
#' fit stores the vectors and no names, and its default scope used to score
#' the time and status columns as the two strongest candidates. Those are
#' found by value, row for row; the callers align `data` to the fitted rows
#' first.
#'
#' A time column matches a stored time vector on every row where it is not
#' `NA`, so an upper bound left `NA` on event rows still matches. A status
#' column matches when its values map one-to-one onto the stored codes: the
#' fit stores this package's coding, and a `Surv()` status (#226), or a 0/1
#' column for a left-censored fit, is the same response in another coding.
#' A covariate that copies the response this way is dropped with it, which
#' is the outcome it would leak.
#'
#' @return Character vector of column names, possibly empty.
#' @keywords internal
#' @noRd
.hzr_response_vars <- function(fit, data) {
  f <- .hzr_stored_formula(fit)
  if (!is.null(f)) return(all.vars(f[[2L]]))
  times <- Filter(Negate(is.null),
                  fit$data[c("time", "time_lower", "time_upper")])
  status <- fit$data$status
  same_time <- function(col) {
    ok <- !is.na(col)
    any(vapply(times, function(r) {
      length(r) == length(col) && sum(ok) * 2L >= length(col) &&
        isTRUE(all.equal(as.numeric(col[ok]), as.numeric(r[ok]),
                         check.attributes = FALSE))
    }, logical(1)))
  }
  same_status <- function(col) {
    if (length(status) != length(col) || anyNA(col) ||
          length(unique(status)) < 2L) {
      return(FALSE)
    }
    pairs <- unique(paste(as.numeric(col), status))
    length(pairs) == length(unique(col)) &&
      length(pairs) == length(unique(status))
  }
  hit <- vapply(data, function(col) {
    (is.numeric(col) || is.logical(col)) &&
      (same_time(col) || same_status(col))
  }, logical(1))
  names(data)[hit]
}

#' Normalise a user-supplied scope into a flat list of (var, phase) pairs
#'
#' Drops variables already in the model, variables in `force_out`, and
#' candidates whose phase is not present in a multiphase fit.
#'
#' @param fit The current fit.
#' @param scope One of: NULL (data-driven; infer from `data`), a
#'   one-sided formula (single-dist), or a named list of one-sided
#'   formulas keyed by phase (multiphase).
#' @param data Data frame to derive candidates from when `scope = NULL`.
#' @param force_out Term labels to exclude: RESOLVED identities, as
#'   `.hzr_resolve_names()` returns them, not the user's strings.
#'   hzr_stepwise() resolves once, at entry (#442).  For a multiphase fit a
#'   `"label@phase"` token excludes the term from that phase only (#584).
#'
#' @return A list of `list(var = <chr>, phase = <chr or NULL>, id = <chr>)`.
#'   `var` is the spelling the refit and the score read; `id` is the term
#'   label every comparison uses.
#'
#' @keywords internal
#' @noRd
.hzr_stepwise_candidates <- function(fit, scope = NULL, data,
                                      force_out = character()) {
  dist <- fit$spec$dist

  if (dist == "multiphase") {
    phase_names <- names(fit$spec$phases)
    current_per_phase <- .hzr_scope_current_vars(fit)
    column_of <- character() # term label -> column name, default scope only

    if (is.null(scope)) {
      # Default: all data-frame vars (excluding Surv components and
      # force_out) are candidates for every phase.
      data_vars <- setdiff(colnames(data), .hzr_response_vars(fit, data))
      data_ids <- .hzr_column_label(data_vars)
      data_vars <- data_vars[!data_ids %in% force_out &
                               !.hzr_is_label_placeholder(data_ids)]
      data_vars <- .hzr_modellable_vars(data, data_vars)
      # Written as term labels, never pasted names: a pasted `age ` read back
      # as `age`, and `_X1` did not parse (#449). The column name stays the
      # candidate's spelling, which the score reads from `data`.
      column_of <- stats::setNames(data_vars, .hzr_column_label(data_vars))
      scope <- setNames(
        lapply(phase_names, function(p) {
          rhs_syms <- names(column_of)
          # Return as a one-sided formula for symmetry with the
          # user-supplied case.
          if (length(rhs_syms) == 0L) return(NULL)
          stats::as.formula(paste("~", paste(rhs_syms, collapse = " + ")))
        }),
        phase_names
      )
    } else {
      if (!is.list(scope) || is.null(names(scope))) {
        stop("`scope` for multiphase fits must be a named list keyed by phase.",
             call. = FALSE)
      }
      unknown <- setdiff(names(scope), phase_names)
      if (length(unknown) > 0L) {
        stop("Unknown phase(s) in scope: ",
             paste(sQuote(unknown), collapse = ", "),
             call. = FALSE)
      }
      # Only the single-distribution scope takes a character vector; here one
      # used to fail in the term reader with a message naming neither
      # `scope` nor the phase (#328).
      for (p in names(scope)) {
        sc <- scope[[p]]
        if (!is.null(sc) && !inherits(sc, "formula")) {
          stop("`scope$", p, "` must be a one-sided formula such as ",
               "`~ age + mal`, or NULL, not ",
               # The class follows a fixed article: "not a integer" was the
               # interpolated form (ledger item 2).
               if (is.character(sc)) "a character vector" else
                 paste0("an object of class ", class(sc)[1L]),
               ". A multiphase `scope` is a named list of formulas keyed by ",
               "phase.", call. = FALSE)
        }
      }
    }

    candidates <- list()
    for (p in names(scope)) {
      sc <- scope[[p]]
      if (is.null(sc)) next
      terms_p <- .hzr_formula_rhs_terms(sc)
      eligible <- setdiff(terms_p, c(current_per_phase[[p]], force_out))
      # hzr_stepwise() keeps a variable out of one phase by a "var@phase"
      # token: one frozen out of it, or just dropped from it (#584).
      # (paste0() of an empty vector still returns "@phase", so test the
      # length first.)
      if (length(eligible)) {
        eligible <- eligible[!paste0(eligible, "@", p) %in% force_out]
      }
      for (v in eligible) {
        spelling <- if (v %in% names(column_of)) column_of[[v]] else v
        candidates[[length(candidates) + 1L]] <-
          list(var = spelling, phase = p, id = v)
      }
    }
    return(candidates)
  }

  # Single-distribution
  if (is.null(scope)) {
    data_vars <- setdiff(colnames(data), .hzr_response_vars(fit, data))
    data_ids  <- .hzr_column_label(data_vars)
    keep <- !data_ids %in% force_out & !.hzr_is_label_placeholder(data_ids)
    data_vars <- data_vars[keep]
    data_ids  <- data_ids[keep]
    keep <- data_vars %in% .hzr_modellable_vars(data, data_vars)
    data_vars <- data_vars[keep]
    data_ids  <- data_ids[keep]
  } else {
    if (inherits(scope, "formula")) {
      data_vars <- .hzr_formula_rhs_terms(scope)
      data_ids  <- data_vars
    } else if (is.character(scope)) {
      # A character scope never passes through terms(), so an offset in it
      # reached a refit and failed there with a message that did not say why.
      scope_f <- tryCatch(stats::reformulate(scope), error = function(e) NULL)
      if (!is.null(scope_f)) .hzr_refuse_offset(scope_f, "`scope`")
      # Each name keeps the spelling the user gave, which the refit and the
      # score read, and is COMPARED by the term it resolves to (#437, #442).
      # hzr_stepwise() has already dropped, with a warning, any that resolve
      # to nothing, so this warns only for a direct internal call.
      resolved  <- .hzr_resolve_names(scope, data, arg = "`scope`",
                                      self_label = TRUE)
      data_vars <- resolved$spelling
      data_ids  <- resolved$id
    } else {
      stop("`scope` must be NULL, a one-sided formula, or a character vector.",
           call. = FALSE)
    }
  }

  # By identity, never by spelling. De-duplicated as `setdiff()` did: a
  # scope naming a variable twice offers it once, under its first spelling.
  current_vars <- .hzr_scope_current_vars(fit)
  keep <- !duplicated(data_ids) &
    !data_ids %in% c(force_out, current_vars) &
    !.hzr_is_label_placeholder(data_ids)
  Map(function(v, id) list(var = v, phase = NULL, id = id),
      data_vars[keep], data_ids[keep], USE.NAMES = FALSE)
}


# ---------------------------------------------------------------------------
# Forward step
# ---------------------------------------------------------------------------

#' Execute one forward step of stepwise selection
#'
#' Under `"wald"` / `"aic"`, refits the current model with each candidate
#' (variable, phase) appended and scores each via
#' `.hzr_candidate_score(mode = "entry")`.  Under `"score"` there is no
#' candidate refit at all: each candidate is scored by `.hzr_score_q()` with
#' its coefficient pinned at zero.  The reduced-model nuisance block is
#' inverted ONCE per step by `.hzr_score_nuisance()` and reused for every
#' candidate; that reuse is what removes the optimizer from the loop, and
#' letting `.hzr_score_q()` recompute it per candidate would silently give
#' most of the speedup back.  The best candidate is accepted if its score
#' clears the entry threshold.
#'
#' Divergent candidate refits emit a `warning()` naming the failing
#' `(variable, phase)` pair and are excluded from the selection, per
#' the sec.2 Q5 decision in STEPWISE-DESIGN.md.  The score path has no refit
#' to diverge, so it reports no refit failures.
#'
#' @param current Fitted `hazard` object that is the starting point.
#' @param scope Scope specification (see `.hzr_stepwise_candidates`).
#' @param data Data frame for refits.  Must be row-aligned with the fit
#'   under `criterion = "score"`, which reads candidate columns from it.
#' @param criterion One of `"score"`, `"wald"`, or `"aic"`.
#' @param slentry Entry threshold for the score / Wald criteria (ignored when
#'   `criterion = "aic"`; the entry rule there is dAIC < 0).
#' @param force_out Term labels that may never be considered as candidates,
#'   resolved (see `.hzr_stepwise_candidates()`).
#' @param ... Forwarded to `.hzr_refit_with_scope()` (and thence to
#'   `hazard()`), e.g. `control = list(...)`.
#'
#' @return A list with:
#' \describe{
#'   \item{accepted}{Logical; did any candidate enter this step?}
#'   \item{fit}{If accepted, the new fit.  Otherwise `current` echoed.}
#'   \item{variable}{Variable that entered, or `NA_character_`.}
#'   \item{phase}{Phase entered, or `NA_character_` (single-dist).}
#'   \item{score}{Winning score (p or dAIC), or `NA_real_`.}
#'   \item{p_value}{Winning p-value.}
#'   \item{delta_aic}{Winning dAIC.}
#'   \item{stat, stat_type, df}{Test statistic of the winner, what it is
#'     (`"score_q"`, `"wald_z"` or `"wald_chisq"`), and its df.}
#'   \item{all_scores}{Tibble-like data frame of every candidate
#'     considered and its score.}
#'   \item{refit_failures}{Character vector of `"var@phase"` tokens for
#'     candidates whose refit diverged.}
#'   \item{refit_failure_reasons}{Why each of those refits failed: the
#'     refit's error message, or that it did not converge. Named by the same
#'     tokens, in the same order.}
#' }
#'
#' @keywords internal
#' @noRd
.hzr_stepwise_forward_step <- function(current, scope = NULL, data,
                                        criterion = c("score", "wald", "aic"),
                                        slentry   = 0.30,
                                        force_out = character(),
                                        ...) {
  criterion <- match.arg(criterion)
  if (!inherits(current, "hazard")) {
    stop("`current` must be a fitted `hazard` object.", call. = FALSE)
  }

  cands <- .hzr_stepwise_candidates(current, scope = scope, data = data,
                                     force_out = force_out)

  null_result <- function() {
    list(
      accepted  = FALSE,
      fit       = current,
      variable  = NA_character_,
      phase     = NA_character_,
      score     = NA_real_,
      p_value   = NA_real_,
      delta_aic = NA_real_,
      stat      = NA_real_,
      stat_type = NA_character_,
      df        = NA_integer_,
      all_scores = data.frame(
        variable  = character(),
        phase     = character(),
        score     = numeric(),
        p_value   = numeric(),
        delta_aic = numeric(),
        stat      = numeric(),
        stat_type = character(),
        df        = integer(),
        estimate  = numeric(),
        std_error = numeric(),
        z_stat    = numeric(),
        stringsAsFactors = FALSE
      ),
      n_uncomputable = 0L,
      uncomputable_reasons = stats::setNames(integer(0), character(0)),
      refit_failures = character(),
      refit_failure_reasons = character()
    )
  }

  if (length(cands) == 0L) {
    return(null_result())
  }

  rows     <- vector("list", length(cands))
  # Why a converged candidate went unscored, when the scorer says (#488).
  score_reasons <- rep(NA_character_, length(cands))
  failures <- character()
  failure_reasons <- character()

  if (criterion == "score") {
    return(.hzr_stepwise_forward_step_score(
      current = current, cands = cands, data = data,
      slentry = slentry, null_result = null_result, ...
    ))
  }

  for (i in seq_along(cands)) {
    cand <- cands[[i]]
    failure_token <- if (is.null(cand$phase)) {
      cand$var
    } else {
      paste0(cand$var, "@", cand$phase)
    }
    candidate_fit <- tryCatch(
      .hzr_name_false_maximum(.hzr_refit_with_scope(
        current, action = "add",
        var = .hzr_candidate_term(cand), phase = cand$phase,
        data = data, ...
      ), failure_token),
      error = function(e) e
    )

    # Coefficient name of the newly-entered variable in the candidate fit,
    # resolved by the column the refit added rather than by `var`, which
    # another term's column can carry (a factor dummy named `flag` beside a
    # logical `flag`, whose own column is `flagTRUE`). It refuses a refit
    # that added no column, or more than one, and that refusal is this
    # candidate's failure, caught here like the refit's own: outside the
    # catch it ended the whole screen under wald and aic (#442).
    coef_name <- NULL
    if (!inherits(candidate_fit, "error") &&
          !isFALSE(candidate_fit$fit$converged)) {
      coef_name <- tryCatch(
        .hzr_candidate_coef_name(candidate_fit, cand$var, cand$phase,
                                 current = current),
        error = function(e) e
      )
      if (inherits(coef_name, "error")) candidate_fit <- coef_name
    }

    if (inherits(candidate_fit, "error") ||
          isFALSE(candidate_fit$fit$converged)) {
      reason <- .hzr_refit_failure_reason(candidate_fit)
      warning("Stepwise forward: candidate refit failed for ",
              failure_token, ": ", reason, call. = FALSE)
      failures <- c(failures, failure_token)
      failure_reasons <- c(failure_reasons,
                           stats::setNames(reason, failure_token))
      rows[[i]] <- data.frame(
        variable  = cand$var,
        phase     = cand$phase %||% NA_character_,
        score     = NA_real_,
        p_value   = NA_real_,
        delta_aic = NA_real_,
        stat      = NA_real_,
        stat_type = NA_character_,
        df        = NA_integer_,
        reason    = NA_character_,
        estimate  = NA_real_,
        std_error = NA_real_,
        z_stat    = NA_real_,
        stringsAsFactors = FALSE
      )
      next
    }

    s <- .hzr_candidate_score(
      criterion = criterion, mode = "entry",
      current = current, candidate = candidate_fit,
      names = coef_name
    )
    score_reasons[i] <- s$reason %||% NA_character_
    # The refit's own estimate of the entered coefficient, withheld with the
    # test when the refit ended below the current model (#538).
    est <- if (!identical(s$reason, "loglik_below_base")) {
      .hzr_coef_estimate_se(candidate_fit, coef_name)
    } else {
      c(estimate = NA_real_, std_error = NA_real_)
    }

    rows[[i]] <- data.frame(
      variable  = cand$var,
      phase     = cand$phase %||% NA_character_,
      score     = s$score,
      p_value   = s$p_value,
      delta_aic = s$delta_aic,
      stat      = s$stat,
      stat_type = s$stat_type,
      df        = s$df,
      # Why the row went unscored, when the scorer knows: read by
      # hzr_stepwise() so a refused Wald entry is not also reported as one
      # left untested for want of a variance (#538).
      reason    = s$reason %||% NA_character_,
      estimate  = est[["estimate"]],
      std_error = est[["std_error"]],
      z_stat    = if (identical(s$stat_type, "wald_z")) s$stat else NA_real_,
      stringsAsFactors = FALSE
    )
    # Cache the fit on the row so we can recover it for the winner
    attr(rows[[i]], "fit") <- candidate_fit
  }

  all_scores <- do.call(rbind, rows)
  all_scores$id <- vapply(cands, .hzr_candidate_term, character(1))
  # Strip the per-row fit attributes from the combined frame but keep
  # them in a parallel list keyed by row for winner lookup.
  candidate_fits <- lapply(rows, function(r) attr(r, "fit"))

  # A candidate whose refit converged but whose Wald p-value is NA was not
  # tested: the refit has no usable variance for the entered coefficient.
  # It stays out of the model exactly as if it had missed `slentry`, so count
  # it, as the backward step counts an untested removal (#389).  A failed
  # refit also scores NA, but is reported as a refit failure.  Under AIC the
  # score needs no variance, so an NA there is a non-finite objective, unless
  # the candidate was refused for being fitted on other rows (#488). Under
  # either criterion a refit that ended below the current model's
  # log-likelihood is refused with its own reason (#490, #538).
  refit_ok <- vapply(candidate_fits, inherits, logical(1L), what = "hazard")
  unscored <- is.na(all_scores$score) & refit_ok
  n_uncomputable <- sum(unscored)
  default_reason <- if (criterion == "wald") "wald_no_variance" else "nonfinite"
  uncomputable_reasons <- .hzr_tally_reasons(ifelse(
    is.na(score_reasons[unscored]), default_reason, score_reasons[unscored]
  ))

  valid <- which(!is.na(all_scores$score))
  if (length(valid) == 0L) {
    out <- null_result()
    out$all_scores <- all_scores
    out$n_uncomputable <- n_uncomputable
    out$uncomputable_reasons <- uncomputable_reasons
    out$refit_failures <- failures
    out$refit_failure_reasons <- failure_reasons
    if (n_uncomputable > 0L) out$stop_reason <- "scores_uncomputable"
    return(out)
  }

  best_idx <- valid[which.min(all_scores$score[valid])]
  best     <- all_scores[best_idx, ]

  threshold_met <- if (criterion == "wald") {
    best$score < slentry
  } else {
    best$score < 0
  }

  if (!threshold_met) {
    out <- null_result()
    out$all_scores <- all_scores
    out$n_uncomputable <- n_uncomputable
    out$uncomputable_reasons <- uncomputable_reasons
    out$refit_failures <- failures
    out$refit_failure_reasons <- failure_reasons
    return(out)
  }

  list(
    accepted  = TRUE,
    fit       = candidate_fits[[best_idx]],
    variable  = best$variable,
    id        = cands[[best_idx]]$id %||% best$variable,
    phase     = best$phase,
    score     = best$score,
    p_value   = best$p_value,
    delta_aic = best$delta_aic,
    stat      = best$stat,
    stat_type = best$stat_type,
    df        = best$df,
    all_scores = all_scores,
    n_uncomputable = n_uncomputable,
    uncomputable_reasons = uncomputable_reasons,
    refit_failures = failures,
    refit_failure_reasons = failure_reasons
  )
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

#' Score every candidate against the current model, one row each
#'
#' The loop shared by the score criterion's forward step and
#' [hzr_score_candidates()]. No candidate is refitted and no row is dropped:
#' a candidate the score test could not evaluate keeps its row, with `NA`
#' statistics and `reason` saying why.
#'
#' @param cands List of candidates from `.hzr_stepwise_candidates()`.
#' @param nuisance `.hzr_score_nuisance(current)`, inverted once by the caller
#'   and reused for every candidate.
#' @param screen `TRUE` from [hzr_score_candidates()]; see
#'   `.hzr_score_check_numeric()`.
#' @return Data frame with one row per candidate: `variable`, `phase`,
#'   `score`, `p_value`, `delta_aic`, `stat`, `stat_type`, `df`, `reason`,
#'   `estimate`, `std_error`, `z_stat` and `id`.
#' @keywords internal
#' @noRd
.hzr_score_candidate_rows <- function(current, cands, data, nuisance,
                                      screen = FALSE) {
  rows <- vector("list", length(cands))
  for (i in seq_along(cands)) {
    cand <- cands[[i]]
    # Read by the column the candidate resolved to, never by its spelling or
    # label (#438, #449); NA when it is no column, which the score declines.
    col <- .hzr_candidate_column(cand, data)
    .hzr_score_check_numeric(data, cand$var, cand$phase, col = col,
                             screen = screen)

    s_q <- .hzr_score_q(current, col, phase = cand$phase, data = data,
                        term = .hzr_candidate_term(cand),
                        nuisance = nuisance)
    s <- .hzr_candidate_score(
      criterion = "score", mode = "entry",
      current = current, score = s_q,
      names = cand$var
    )

    rows[[i]] <- data.frame(
      variable  = cand$var,
      phase     = cand$phase %||% NA_character_,
      score     = s$score,
      p_value   = s$p_value,
      delta_aic = s$delta_aic,
      stat      = s$stat,
      stat_type = s$stat_type,
      df        = s$df,
      reason    = s_q$reason %||% NA_character_,
      estimate  = s_q$estimate %||% NA_real_,
      std_error = s_q$se %||% NA_real_,
      z_stat    = s_q$z %||% NA_real_,
      stringsAsFactors = FALSE
    )
  }
  all_scores <- do.call(rbind, rows)
  all_scores$id <- vapply(cands, .hzr_candidate_term, character(1))
  all_scores
}

#' A fitted coefficient and its standard error, by name
#'
#' Resolved by `.hzr_wald_p()`, which names a single-distribution fit's
#' coefficients by position (`beta<k>`) rather than by whatever names its
#' starting values carried (#304); a lookup in `names(theta)` misses them, or
#' finds a shape that shares a covariate's name.
#'
#' @return Named numeric `c(estimate, std_error)`; `NA` where the fit has no
#'   such coefficient or no usable variance for it.
#' @keywords internal
#' @noRd
.hzr_coef_estimate_se <- function(fit, name) {
  na <- c(estimate = NA_real_, std_error = NA_real_)
  if (!is.character(name) || length(name) != 1L) return(na)
  w <- tryCatch(.hzr_wald_p(fit, name), error = function(e) NULL)
  if (is.null(w) || length(w$estimate) != 1L) return(na)
  est <- w$estimate
  # A one-coefficient Wald stat is z = estimate / se.
  se <- if (is.finite(est) && is.finite(w$stat) && w$stat != 0) {
    est / w$stat
  } else {
    NA_real_
  }
  c(estimate = est, std_error = se)
}

#' Score-criterion body of the forward step
#'
#' Split out of `.hzr_stepwise_forward_step()` to keep the refit-based and
#' refit-free paths readable side by side.  Returns the same list shape.
#'
#' The winner is refit ONCE, after the decision, mirroring the backward
#' step, which has always worked this way.
#'
#' @param cands List of `list(var, phase)` pairs to score.
#' @param null_result Zero-arg constructor for the "nothing entered" result,
#'   supplied by the caller so both paths return an identical shape.
#'
#' @keywords internal
#' @noRd
.hzr_stepwise_forward_step_score <- function(current, cands, data, slentry,
                                             null_result, ...) {
  # The entire speedup: the reduced-model information does not depend on any
  # candidate, so invert its nuisance block once and hand it to every
  # candidate.  Letting .hzr_score_q() default `nuisance` to NULL would
  # re-invert it per candidate and give most of the benefit back silently.
  nuisance <- .hzr_score_nuisance(current)
  all_scores <- .hzr_score_candidate_rows(current, cands, data, nuisance)

  # --- Wald fallback for candidates the score could not test (#130) --------
  # Q is SAS's exactly (src/vars/q1.c), and so is its blind spot: the observed
  # information at beta = 0 goes indefinite precisely when the candidate's
  # effect is LARGE, so the criterion declines candidates in proportion to how
  # predictive they are. Refit those few and test them by Wald rather than
  # dropping the screen's best variables. Only the reasons a refit can
  # actually rescue qualify -- see .hzr_score_fallback_reasons.
  all_scores$fallback <- FALSE
  fallback_failures <- character()
  fallback_reasons  <- character()
  # Keep each fallback's refit, keyed by row, the way the Wald path keeps its
  # candidate fits. The acceptance step below refits the winner with exactly
  # the same arguments, so without this a rescued candidate that goes on to
  # win is fitted twice -- against a criterion whose whole advantage is that
  # it does not refit per candidate.
  fallback_fits <- vector("list", nrow(all_scores))
  for (i in which(is.na(all_scores$score) &
                    all_scores$reason %in% .hzr_score_fallback_reasons)) {
    cand_phase <- if (is.na(all_scores$phase[i])) NULL else all_scores$phase[i]
    fallback_token <- if (is.null(cand_phase)) {
      all_scores$variable[i]
    } else {
      paste0(all_scores$variable[i], "@", cand_phase)
    }
    refit <- tryCatch(
      .hzr_name_false_maximum(
        .hzr_refit_with_scope(current, action = "add",
                              var = .hzr_candidate_term(cands[[i]]),
                              phase = cand_phase, data = data, ...),
        fallback_token),
      error = function(e) e
    )
    # The coefficient-name refusal (no column added, or several) is this
    # candidate's failure too, caught as the Wald path catches it (#442).
    fallback_coef <- NULL
    if (!is.null(refit) && !inherits(refit, "error") &&
          !isFALSE(refit$fit$converged)) {
      fallback_coef <- tryCatch(
        .hzr_candidate_coef_name(refit, all_scores$variable[i], cand_phase,
                                 current = current),
        error = function(e) e
      )
      if (inherits(fallback_coef, "error")) refit <- fallback_coef
    }
    # A refit that fails or does not converge leaves the row NA with its
    # original reason, so it still counts as uncomputable below rather than
    # quietly becoming a candidate with no score.  Record and warn as every
    # other refit failure in the package does: without this the row is
    # byte-identical to one that was never refit at all, and the only signal
    # left is an uncomputable_reasons count that now means the opposite.
    if (is.null(refit) || inherits(refit, "error") ||
          isFALSE(refit$fit$converged)) {
      reason <- .hzr_refit_failure_reason(refit)
      warning("Stepwise forward: Wald-fallback refit failed for ",
              fallback_token, ": ", reason, call. = FALSE)
      fallback_failures <- c(fallback_failures, fallback_token)
      fallback_reasons  <- c(fallback_reasons,
                             stats::setNames(reason, fallback_token))
      next
    }
    w <- .hzr_candidate_score(
      criterion = "wald", mode = "entry", current = current, candidate = refit,
      names = fallback_coef
    )
    if (is.na(w$score) && identical(w$reason, "loglik_below_base")) {
      # The refit ended below the current model, which it contains, so it did
      # not converge and its Wald test is not one (#538). It is not the
      # variance failure below, and is not reported as that.
      all_scores$reason[i] <- "loglik_below_base"
      # Not an optimum, so no estimate; nor the score's, which described
      # the reason this row no longer carries.
      all_scores[i, c("estimate", "std_error", "z_stat")] <- NA_real_
      next
    }
    if (is.na(w$score)) {
      # The refit CONVERGED -- it returned a point estimate -- but its Hessian
      # was not invertible, so there is no standard error and .hzr_wald_p()
      # cannot compute a test (it returns NA for "no vcov or non-finite SE").
      #
      # A bare `next` here recorded nothing at all. The row kept the SCORE's
      # reason, which describes the first of two independent failures and says
      # nothing about the second, and no counter moved -- so a strong
      # candidate that neither criterion could test vanished, and the screen
      # rendered as an honest "nothing met slentry". That indistinguishability
      # is the defect #159 and #130 were both about.
      all_scores$reason[i] <- "fallback_no_variance"
      # The refit's point estimate, which exists; no standard error or z.
      all_scores$estimate[i]  <- .hzr_coef_estimate_se(
        refit, fallback_coef)[["estimate"]]
      all_scores$std_error[i] <- NA_real_
      all_scores$z_stat[i]    <- NA_real_
      next
    }
    fallback_fits[[i]]     <- refit
    # The row's estimate is now the refit's, not the score's one-step
    # approximation, and its z is the Wald z: `fallback` says which.
    est <- .hzr_coef_estimate_se(refit, fallback_coef)
    all_scores$estimate[i]  <- est[["estimate"]]
    all_scores$std_error[i] <- est[["std_error"]]
    all_scores$z_stat[i]    <- if (identical(w$stat_type, "wald_z")) {
      w$stat
    } else {
      NA_real_
    }
    all_scores$score[i]    <- w$score
    all_scores$p_value[i]  <- w$p_value
    all_scores$stat[i]     <- w$stat
    # `stat` is now a Wald z where every other row on this screen carries a
    # score Q. Leaving stat_type saying "score_q" would make a reader who
    # recomputes pchisq(stat, df) wrong by dozens of orders of magnitude.
    all_scores$stat_type[i] <- w$stat_type
    all_scores$df[i]       <- w$df
    all_scores$fallback[i] <- TRUE
    all_scores$reason[i]   <- NA_character_
  }
  n_wald_fallbacks <- sum(all_scores$fallback)

  valid <- which(!is.na(all_scores$score))

  # A candidate whose Q could not be computed scores NA and drops out of
  # `valid` silently.  Count them so the caller can tell a screen that finished
  # from one that could not run: both otherwise return the same empty step.
  #
  # Carry the REASONS up as well as the count.  The causes are not one thing:
  # a collinear column should be dropped, while an indefinite information
  # matrix usually marks a candidate whose effect is too large for the score
  # test at 0 -- a strong candidate, not a degenerate one.  A bare count
  # invites exactly the wrong reading of the second case.
  n_uncomputable <- sum(is.na(all_scores$score))
  uncomputable_reasons <- .hzr_tally_reasons(
    all_scores$reason[is.na(all_scores$score)]
  )

  if (length(valid) == 0L) {
    out <- null_result()
    out$all_scores     <- all_scores
    out$n_uncomputable <- n_uncomputable
    out$uncomputable_reasons <- uncomputable_reasons
    out$n_wald_fallbacks <- n_wald_fallbacks
    out$refit_failures <- fallback_failures
    out$refit_failure_reasons <- fallback_reasons
    out$stop_reason    <- if (n_uncomputable > 0L) {
      "scores_uncomputable"
    } else {
      "no_candidates"
    }
    return(out)
  }

  best_idx <- valid[which.min(all_scores$score[valid])]
  best     <- all_scores[best_idx, ]

  if (!(best$score < slentry)) {
    out <- null_result()
    out$all_scores     <- all_scores
    out$n_uncomputable <- n_uncomputable
    out$uncomputable_reasons <- uncomputable_reasons
    out$n_wald_fallbacks <- n_wald_fallbacks
    out$refit_failures <- fallback_failures
    out$refit_failure_reasons <- fallback_reasons
    out$stop_reason    <- "no_candidate_met_slentry"
    return(out)
  }

  best_phase <- if (is.na(best$phase)) NULL else best$phase
  # A rescued winner was already fitted, with identical arguments, in the
  # fallback loop above. Reuse it rather than paying for the same fit twice.
  refitted <- fallback_fits[[best_idx]]
  failure_token <- if (is.na(best$phase)) {
    best$variable
  } else {
    paste0(best$variable, "@", best$phase)
  }
  if (is.null(refitted)) {
    refitted <- tryCatch(
      .hzr_name_false_maximum(.hzr_refit_with_scope(
        current, action = "add", var = .hzr_candidate_term(cands[[best_idx]]),
        phase = best_phase, data = data, ...
      ), failure_token),
      error = function(e) e
    )
  }

  if (inherits(refitted, "error") || isFALSE(refitted$fit$converged)) {
    # The candidate won on Q but the model that would realise it will not fit.
    # Entering it anyway would put a non-converged fit into the chain.
    reason <- .hzr_refit_failure_reason(refitted)
    warning("Stepwise forward: post-entry refit failed for ",
            failure_token, ": ", reason, call. = FALSE)
    out <- null_result()
    out$all_scores     <- all_scores
    out$refit_failures <- c(fallback_failures, failure_token)
    out$refit_failure_reasons <- c(fallback_reasons,
                                   stats::setNames(reason, failure_token))
    out$n_uncomputable <- n_uncomputable
    out$uncomputable_reasons <- uncomputable_reasons
    out$n_wald_fallbacks <- n_wald_fallbacks
    out$stop_reason    <- "refit_failed"
    return(out)
  }

  list(
    accepted  = TRUE,
    fit       = refitted,
    variable  = best$variable,
    id        = cands[[best_idx]]$id %||% best$variable,
    phase     = best$phase,
    score     = best$score,
    p_value   = best$p_value,
    delta_aic = best$delta_aic,
    stat      = best$stat,
    stat_type = best$stat_type,
    df        = best$df,
    all_scores = all_scores,
    refit_failures = fallback_failures,
    refit_failure_reasons = fallback_reasons,
    n_uncomputable = n_uncomputable,
    uncomputable_reasons = uncomputable_reasons,
    n_wald_fallbacks = n_wald_fallbacks,
    stop_reason    = "accepted"
  )
}


#' Why a stepwise refit failed, for its warning and `refit_failure_reasons`
#'
#' The refit sites catch the error so one bad candidate cannot end the screen.
#' Catching it used to discard the message too, so a refit that hazard()
#' refused by name (a duplicated design column, a variable missing from
#' `data`) was reported as "refit failed for <var>" and nothing more.
#'
#' @param refit What the refit's `tryCatch()` returned.
#' @return A one-line character string.
#' @noRd
.hzr_refit_failure_reason <- function(refit) {
  if (inherits(refit, "hzr_limit_refusal")) {
    return(.hzr_limit_reason(refit))
  }
  if (inherits(refit, "error")) {
    return(conditionMessage(refit))
  }
  if (is.null(refit)) {
    return("the refit returned no fit")
  }
  "the refit did not converge"
}


#' Reject a candidate the score path cannot expand into a single column
#'
#' `.hzr_score_q()` returns a silent `NA` for a non-numeric or absent
#' candidate, which under `criterion = "score"` would mean the variable
#' never enters the selected model, with no error and no warning.  The Wald path
#' surfaces both cases loudly: a factor
#' candidate fails in `.hzr_candidate_coef_name()` (cannot find its expanded
#' coefficient by name), and a candidate missing from `data` fails inside
#' `.hzr_refit_with_scope()`'s refit, which emits the
#' "candidate refit failed for ..." warning. Matching that here keeps the
#' two criteria in agreement about what is selectable.
#'
#' A column absent from `data` warns (matching the Wald refit-failure
#' warning's severity) and is left to the caller's normal `NA` handling;
#' the run continues past it. A present-but-non-numeric column still
#' errors, unchanged.
#'
#' `screen = TRUE` is [hzr_score_candidates()], which reports every candidate
#' as a row: a non-numeric column gets its `non_numeric` row instead of
#' stopping the screen, and the warnings name the screen, which has no
#' `criterion` to suggest.
#'
#' @keywords internal
#' @noRd
.hzr_score_check_numeric <- function(data, var, phase, col = var,
                                     screen = FALSE) {
  who <- if (screen) "hzr_score_candidates(): candidate " else
    "Stepwise forward: candidate "
  if (is.na(col)) {
    # The candidate resolved to a term that is no column: an interaction or
    # a transform. A column spelled the same, when there is one, is another
    # variable, so "not found in `data`" would be false (#449).
    where <- if (is.null(phase)) "" else paste0(" in phase ", sQuote(phase))
    warning(
      who, sQuote(var), where, " is not a single ",
      "column of `data`, which is all the score criterion can test",
      if (var %in% names(data)) {
        paste0(" (the column named ", sQuote(var), " is a different ",
               "variable, written `` `", var, "` `` in a formula)")
      },
      if (screen) {
        "; its row is left unscored. Refit with the term entered to test it."
      } else {
        "; skipping. `criterion = \"wald\"` refits it instead."
      },
      call. = FALSE
    )
    return(invisible(NULL))
  }
  xcand <- data[[col]]
  if (is.null(xcand)) {
    where <- if (is.null(phase)) "" else paste0(" in phase ", sQuote(phase))
    warning(
      who, sQuote(var), where, " not found in `data`; ",
      if (screen) "its row is left unscored." else "skipping.",
      call. = FALSE
    )
    return(invisible(NULL))
  }
  if (screen || !is.null(.hzr_candidate_numeric(xcand))) {
    return(invisible(NULL))
  }
  where <- if (is.null(phase)) "" else paste0(" in phase ", sQuote(phase))
  stop(
    "Stepwise forward: candidate ", sQuote(var), where, " is not numeric (",
    class(xcand)[1L], "). The score criterion tests the column as it stands ",
    "and cannot expand it. `criterion = \"wald\"` refits once per candidate, ",
    "so it does handle a term that expands to a single design-matrix column ",
    "-- a two-level factor or character column. For anything wider, expand it ",
    "into numeric main effects (e.g. a contrast matrix) and retry.",
    call. = FALSE
  )
}


# ---------------------------------------------------------------------------
# Backward step
# ---------------------------------------------------------------------------

#' Enumerate the currently-in-model (variable, phase) pairs eligible
#' for a drop test.
#'
#' Force-in variables are *included* in the returned list so their
#' scores appear in the trace (sec.2 Q4 of STEPWISE-DESIGN.md), NA for a term
#' with several coefficients, which has no one score; the
#' forward/backward driver filters them out of the argmax pool via the
#' `force_in` flag on each row.
#'
#' @keywords internal
#' @noRd
.hzr_stepwise_drop_candidates <- function(fit) {
  dist <- fit$spec$dist
  if (dist == "multiphase") {
    per_phase <- .hzr_scope_current_vars(fit)
    out <- list()
    for (p in names(per_phase)) {
      for (v in per_phase[[p]]) {
        out[[length(out) + 1L]] <- list(var = v, phase = p)
      }
    }
    return(out)
  }
  vars <- .hzr_scope_current_vars(fit)
  lapply(vars, function(v) list(var = v, phase = NULL))
}


#' Execute one backward step of stepwise selection
#'
#' For each currently-in-model variable, scores drop via
#' `.hzr_candidate_score(mode = "drop")`.  Force-in variables are
#' scored and reported but excluded from the drop decision.
#'
#' Unlike the forward step there is no per-candidate refit: the Wald
#' statistic and its AIC approximation both operate on the current
#' model's vcov.  A single refit fires only after the drop decision
#' via `.hzr_refit_with_scope()`.
#'
#' @param current Fitted `hazard` object.
#' @param data Data frame used to rebuild the dropped model.
#' @param criterion Either `"wald"` or `"aic"`.
#' @param slstay Retention threshold for the Wald criterion (ignored
#'   when `criterion = "aic"`; the drop rule there is dAIC_drop < 0).
#' @param force_in Term labels that may never be dropped: RESOLVED
#'   identities, as `.hzr_resolve_names()` returns them. hzr_stepwise()
#'   resolves the user's strings once, at entry (#442).
#' @param ... Forwarded to `.hzr_refit_with_scope()` for the post-drop
#'   refit.
#'
#' @return A list with the same top-level shape as
#'   `.hzr_stepwise_forward_step()`, except:
#'   * `all_scores` gains a logical `force_in` column.
#'   * The action this represents is a drop, so `accepted = TRUE` means
#'     the variable was removed from the model.
#'   * `refit_failures` and `refit_failure_reasons` carry one more case than
#'     the forward step's: a drop this step REFUSED because it leaves the
#'     design no smaller (an interaction whose main effect has gone is
#'     recoded), so the "reduced" model is the model it started from (#320).
#'     A multiphase drop is judged on the converged refit.  A
#'     single-distribution drop is judged on its reduced design, before any
#'     refit, WHEN that design can be built: the fit stores a formula and
#'     the mutated formula parses against `data` (#323).  Otherwise the
#'     refit runs and reports the failure itself: a vector-interface fit
#'     has no formula to mutate, and such a base is refused by
#'     `hzr_stepwise()` before any step, while a design that cannot be
#'     built (an unusable factor, say) fails in the refit with its own
#'     message.  The reason then says the drop removes no
#'     column, and `accepted` is `FALSE` with the current fit returned.
#'   * `n_uncomputable` and `uncomputable_reasons` count the candidates
#'     this step could not TEST: not forced in, with an `NA` score because
#'     the current model has no usable variance for the coefficient (#389).
#'     `stop_reason` is `"scores_uncomputable"` when that left no candidate
#'     to decide on, so the caller can tell it from nothing meeting
#'     `slstay`.
#'
#' @keywords internal
#' @noRd
.hzr_stepwise_backward_step <- function(current, data,
                                         criterion = c("wald", "aic"),
                                         slstay    = 0.20,
                                         force_in  = character(),
                                         ...) {
  criterion <- match.arg(criterion)
  if (!inherits(current, "hazard")) {
    stop("`current` must be a fitted `hazard` object.", call. = FALSE)
  }

  cands <- .hzr_stepwise_drop_candidates(current)

  empty_scores <- data.frame(
    variable  = character(),
    phase     = character(),
    force_in  = logical(),
    score     = numeric(),
    p_value   = numeric(),
    delta_aic = numeric(),
    stat      = numeric(),
    stat_type = character(),
    df        = integer(),
    stringsAsFactors = FALSE
  )

  # Read by null_result() when it is called, so a result built after the
  # scores carries their count.
  n_uncomputable <- 0L
  uncomputable_reasons <- stats::setNames(integer(0), character(0))

  null_result <- function(all_scores = empty_scores) {
    list(
      accepted  = FALSE,
      fit       = current,
      variable  = NA_character_,
      phase     = NA_character_,
      score     = NA_real_,
      p_value   = NA_real_,
      delta_aic = NA_real_,
      stat      = NA_real_,
      stat_type = NA_character_,
      df        = NA_integer_,
      all_scores     = all_scores,
      n_uncomputable = n_uncomputable,
      uncomputable_reasons = uncomputable_reasons,
      refit_failures = character(),
      refit_failure_reasons = character()
    )
  }

  if (length(cands) == 0L) {
    return(null_result())
  }

  rows <- vector("list", length(cands))
  for (i in seq_along(cands)) {
    cand <- cands[[i]]
    # Resolved by the variable's term in the stored design, not by name: a
    # factor `fla` with level `g` owns a column named `flag`, while a logical
    # `flag` owns `flagTRUE` (#315).  The design is rebuilt from the data the
    # fit was built on, so a `data` whose column types differ cannot skew it.
    forced <- cand$var %in% force_in
    coef_name <- tryCatch(
      .hzr_candidate_coef_name(current, cand$var, cand$phase),
      # A forced-in factor owns several coefficients and has no one score.
      # It is never a removal candidate, so its row reads NA and the screen
      # goes on; for any other candidate this is the refusal it reads as.
      hzr_multi_coef = function(e) if (forced) NULL else stop(e)
    )

    s <- if (is.null(coef_name)) {
      list(score = NA_real_, p_value = NA_real_, delta_aic = NA_real_,
           stat = NA_real_, stat_type = NA_character_, df = NA_integer_)
    } else {
      .hzr_candidate_score(
        criterion = criterion, mode = "drop",
        current = current, names = coef_name
      )
    }

    rows[[i]] <- data.frame(
      variable  = cand$var,
      phase     = cand$phase %||% NA_character_,
      force_in  = forced, # both are term labels
      score     = s$score,
      p_value   = s$p_value,
      delta_aic = s$delta_aic,
      stat      = s$stat,
      stat_type = s$stat_type,
      df        = s$df,
      stringsAsFactors = FALSE
    )
  }
  all_scores <- do.call(rbind, rows)

  # A removal candidate with an NA score was not tested: the current model
  # has no usable variance for its coefficient (an interval-censored
  # multiphase fit without numDeriv has none at all).  It stays in the model
  # exactly as if it had met `slstay`, so count it, as the forward step
  # counts an entry it could not score (#389).  A forced-in variable is never
  # a removal candidate, so its missing test costs nothing.
  n_uncomputable <- sum(!all_scores$force_in & is.na(all_scores$score))
  uncomputable_reasons <- .hzr_tally_reasons(
    rep("wald_no_variance", n_uncomputable)
  )

  eligible <- which(!all_scores$force_in & !is.na(all_scores$score))
  if (length(eligible) == 0L) {
    out <- null_result(all_scores)
    if (n_uncomputable > 0L) out$stop_reason <- "scores_uncomputable"
    return(out)
  }

  best_idx <- eligible[which.min(all_scores$score[eligible])]
  best     <- all_scores[best_idx, ]

  threshold_met <- if (criterion == "wald") {
    best$score < (1 - slstay)          # i.e. p > slstay
  } else {
    best$score < 0                     # dAIC_drop < 0
  }

  if (!threshold_met) {
    return(null_result(all_scores))
  }

  failure_token <- if (is.na(best$phase)) {
    best$variable
  } else {
    paste0(best$variable, "@", best$phase)
  }

  # A drop must remove a column.  Under treatment contrasts an interaction
  # whose main effect has gone is coded with a full set of dummies, so
  # dropping `z` from `~ z + z:f` turns `z, z:fb` into `z:fa, z:fb`: the same
  # column space and the same likelihood, a "reduced" model that is the model
  # it started from (#320).  Accepting it recorded a drop whose p-value
  # described a variable the fit still carries.  The forward step refuses the
  # mirror of this, a candidate that adds no column
  # (`.hzr_entered_coef_name()`, #306).
  refuse_no_column <- function(old_cols, new_cols) {
    reason <- paste0(
      "removes no column: the reduced design (",
      paste(sQuote(new_cols), collapse = ", "),
      ") has no fewer columns than the current one (",
      paste(sQuote(old_cols), collapse = ", "),
      "), so the model is not reduced"
    )
    warning("Stepwise backward: dropping ", failure_token, " ", reason, ".",
            call. = FALSE)
    out <- null_result(all_scores)
    out$refit_failures <- failure_token
    out$refit_failure_reasons <- stats::setNames(reason, failure_token)
    out
  }

  # A single-distribution refit warm-starts from `theta_old[-drop_idx]`, one
  # element shorter than the design a drop that removes no column leaves, so
  # that refit fails to conform and would report the arithmetic rather than
  # the cause (#323).  Its reduced design is therefore decided here, before
  # refitting, from the same formula parse `hazard()` uses.  Both designs are
  # built on `data`, so a factor level absent from it cannot pass for a
  # removed column.  A design that cannot be built is left to the refit,
  # which reports why.
  if (is.na(best$phase) &&
        .hzr_is_formula_fit(current, !is.null(current$call$formula))) {
    # Quietly: the current formula's warnings surfaced when the base was
    # fitted, and the reduced formula's warnings surface in the refit if the
    # drop goes ahead. Parsing both here doubled every parse-time warning
    # (#343).
    designs <- tryCatch(suppressWarnings({
      old_formula <- .hzr_stored_formula(current, "`current`")
      new_formula <- .hzr_formula_update(old_formula, "drop", best$variable)
      list(old = colnames(.hzr_parse_formula(old_formula, data)$x),
           new = colnames(.hzr_parse_formula(new_formula, data)$x))
    }), error = function(e) NULL)
    if (!is.null(designs) && length(designs$new) >= length(designs$old)) {
      return(refuse_no_column(designs$old, designs$new))
    }
  }

  refitted <- tryCatch(
    .hzr_refit_with_scope(
      current, action = "drop",
      var = best$variable,
      phase = if (is.na(best$phase)) NULL else best$phase,
      data = data, ...
    ),
    error = function(e) e
  )

  if (inherits(refitted, "error") || isFALSE(refitted$fit$converged)) {
    reason <- .hzr_refit_failure_reason(refitted)
    warning("Stepwise backward: post-drop refit failed for ",
            failure_token, ": ", reason, call. = FALSE)
    out <- null_result(all_scores)
    out$refit_failures <- failure_token
    out$refit_failure_reasons <- stats::setNames(reason, failure_token)
    return(out)
  }

  # The same check on the multiphase path, where the refit conforms and its
  # phase design is read off the result.
  if (!is.na(best$phase)) {
    old_cols <- colnames(current$fit$x_list[[best$phase]])
    new_cols <- colnames(refitted$fit$x_list[[best$phase]])
    if (is.null(old_cols)) {
      stop("Internal: phase ", sQuote(best$phase), " has no design columns, ",
           "so a drop from it cannot be checked.", call. = FALSE)
    }
    if (length(new_cols) >= length(old_cols)) {
      return(refuse_no_column(old_cols, new_cols))
    }
  }

  list(
    accepted  = TRUE,
    fit       = refitted,
    variable  = best$variable,
    id        = cands[[best_idx]]$id %||% best$variable,
    phase     = best$phase,
    score     = best$score,
    p_value   = best$p_value,
    delta_aic = best$delta_aic,
    stat      = best$stat,
    stat_type = best$stat_type,
    df        = best$df,
    all_scores     = all_scores,
    n_uncomputable = n_uncomputable,
    uncomputable_reasons = uncomputable_reasons,
    refit_failures = character(),
    refit_failure_reasons = character()
  )
}


# Classed, so a forced-in factor's screen can tell this refusal from any other.
.hzr_stop_multi_coef <- function(...) {
  stop(structure(
    class = c("hzr_multi_coef", "error", "condition"),
    list(message = paste0(...), call = NULL)
  ))
}

#' Name under which a newly-entered variable appears in coef(fit)
#'
#' Canonical naming differs between fit kinds:
#'   multiphase: phase-prefixed formula names (e.g. `"early.age"`).
#'   single-dist: positional `"betaN"` from `.hzr_parameter_names()`,
#'     where N is the index in `colnames(fit$data$x)` of the column `var`'s
#'     term builds (or of the column named `var`, for a fit with no stored
#'     design).
#'
#' This matches the naming `summary.hazard()` prints and the canonical
#' name `.hzr_wald_p()` uses for coefficient lookup.
#'
#' Stepwise v1 is scoped to main-effect terms only.  Multi-column
#' expansions (factors with > 2 levels, splines, interactions)
#' trigger an error so the caller can rebuild their formula with the
#' expansion baked in rather than silently scoring just one coefficient.
#'
#' @param current For a forward step, the fit `fit` was refit from.  The
#'   candidate is then resolved by the column the refit added, not by name.
#' @param data Data frame the fit's stored design is rebuilt against to
#'   resolve `var` by its term (`.hzr_term_coef_name()`).  Only a fit with no
#'   stored design falls back to looking `var` up by name.
#'
#' @keywords internal
#' @noRd
.hzr_candidate_coef_name <- function(fit, var, phase, current = NULL,
                                     data = fit$data$frame) {
  if (!is.null(current)) {
    return(.hzr_entered_coef_name(fit, current, var, phase))
  }
  by_term <- .hzr_term_coef_name(fit, var, phase, data)
  if (!is.null(by_term)) {
    return(by_term)
  }
  # No stored design (the `time =` / `x =` interface, or a fit saved before
  # the design was kept): the bare name is all there is to go on.
  if (fit$spec$dist == "multiphase") {
    target <- paste0(phase, ".", var)
    coef_names <- names(stats::coef(fit))
    if (!is.null(coef_names) && !target %in% coef_names) {
      expanded <- grep(
        paste0("^", .hzr_regex_escape(target)),
        coef_names, value = TRUE
      )
      if (length(expanded) > 1L) {
        .hzr_stop_multi_coef(
          "Variable ", sQuote(var), " in phase ", sQuote(phase),
          " expands to multiple coefficients (",
          paste(sQuote(expanded), collapse = ", "),
          ").  Stepwise v1 supports main-effect terms only; ",
          "rebuild your candidate as pre-expanded main effects and retry."
        )
      }
      # A single expansion is the term under another name -- a logical becomes
      # `varTRUE`, a two-level factor `varb`. The name model.matrix() gave it is
      # the one the coefficient vector carries, so return that rather than the
      # name we guessed.
      if (length(expanded) == 1L) {
        return(expanded)
      }
    }
    return(target)
  }
  xcols <- colnames(fit$data$x)
  idx <- which(xcols == var)
  if (length(idx) == 0L) {
    # Check for a multi-column expansion masquerading as one variable.
    prefix_hits <- grep(paste0("^", .hzr_regex_escape(var)), xcols)
    if (length(prefix_hits) > 1L) {
      .hzr_stop_multi_coef(
        "Variable ", sQuote(var),
        " expands to multiple coefficients (",
        paste(sQuote(xcols[prefix_hits]), collapse = ", "),
        ").  Stepwise v1 supports main-effect terms only; ",
        "rebuild your candidate as an already-expanded set of ",
        "main effects (e.g. a numeric contrast matrix) and retry."
      )
    }
    stop("Variable ", sQuote(var),
         " not found in the design matrix.",
         call. = FALSE)
  }
  if (length(idx) > 1L) {
    stop("Variable ", sQuote(var),
         " matches multiple design-matrix columns -- ",
         "stepwise v1 supports main-effect terms only.",
         call. = FALSE)
  }
  paste0("beta", idx)
}


#' Name of an in-model variable's coefficient, found by its term
#'
#' A drop has no refit to compare columns against, so the variable is found
#' through the design the fit stored: rebuilt against `data`, the model
#' matrix's `assign` attribute maps each column to its term, and `var` is a
#' term label.  Looking `var` up among the column names instead finds another
#' term's column when that column carries the name: a logical `flag` becomes
#' `flagTRUE`, while a factor `fla` with level `g` owns `flag` (#315).
#'
#' @return The coefficient name (`beta<k>` for a single distribution,
#'   `<phase>.<column>` for multiphase), or `NULL` when the fit stored no
#'   design, which leaves only the name lookup.
#'
#' @keywords internal
#' @noRd
.hzr_term_coef_name <- function(fit, var, phase, data) {
  multiphase <- fit$spec$dist == "multiphase"
  if (multiphase) {
    design <- if (.hzr_phase_inherits_global(fit, phase)) {
      fit$data$x_design
    } else {
      fit$fit$x_design[[phase]]
    }
    cols <- colnames(fit$fit$x_list[[phase]])
  } else {
    design <- fit$data$x_design
    cols <- colnames(fit$data$x)
  }
  if (is.null(design) || is.null(data)) {
    return(NULL)
  }
  where <- if (multiphase) paste0(" in phase ", sQuote(phase)) else ""

  mf <- stats::model.frame(design$terms, data = data, xlev = design$xlevels,
                           na.action = stats::na.pass)
  mm <- stats::model.matrix(design$terms, data = mf,
                            contrasts.arg = design$contrasts)
  # Column names are unique within a design (.hzr_refuse_duplicate_columns()),
  # so the stored columns can be found in the rebuild by name.  The stored
  # set lacks the intercept, and under `time_windows` it is window-expanded.
  pos <- match(cols, colnames(mm))
  if (length(cols) == 0L || anyNA(pos)) {
    stop("Cannot map variable ", sQuote(var), where, " to its coefficient: ",
         "the fit's design columns (", paste(sQuote(cols), collapse = ", "),
         ") are not those its stored formula builds (",
         paste(sQuote(colnames(mm)), collapse = ", "), ").",
         call. = FALSE)
  }
  term <- match(var, attr(design$terms, "term.labels"))
  if (is.na(term)) {
    stop("Variable ", sQuote(var), where, " is not a term of the fitted ",
         "model's formula.", call. = FALSE)
  }
  idx <- which(attr(mm, "assign")[pos] == term)
  if (length(idx) > 1L) {
    .hzr_stop_multi_coef(
      "Variable ", sQuote(var), where,
      " expands to multiple coefficients (",
      paste(sQuote(cols[idx]), collapse = ", "),
      ").  Stepwise v1 supports main-effect terms only; ",
      "rebuild your candidate as pre-expanded main effects and retry."
    )
  }
  if (length(idx) == 0L) {
    stop("Variable ", sQuote(var), where, " has no column in the fitted ",
         "model's design, so its coefficient cannot be identified.",
         call. = FALSE)
  }
  if (multiphase) paste0(phase, ".", cols[idx]) else paste0("beta", idx)
}


#' Name of the coefficient a forward step's refit added
#'
#' The refit's design differs from the current fit's by the candidate's
#' column, so the difference names it, whatever `model.matrix()` called it.
#' Looking the candidate up by its bare name finds the wrong column when
#' another term's column carries that name: a logical `flag` becomes
#' `flagTRUE`, while a factor `fla` with level `g` owns `flag`.  The score
#' path places its pinned zero by the same difference
#' (`.hzr_score_expand_multiphase()`).
#'
#' @keywords internal
#' @noRd
.hzr_entered_coef_name <- function(fit, current, var, phase) {
  multiphase <- fit$spec$dist == "multiphase"
  design_cols <- function(f) {
    colnames(if (multiphase) f$fit$x_list[[phase]] else f$data$x)
  }
  new_cols <- design_cols(fit)
  old_cols <- design_cols(current)
  added <- which(!new_cols %in% old_cols)
  where <- if (multiphase) paste0(" in phase ", sQuote(phase)) else ""
  if (length(added) > 1L) {
    .hzr_stop_multi_coef(
      "Variable ", sQuote(var), where,
      " expands to multiple coefficients (",
      paste(sQuote(new_cols[added]), collapse = ", "),
      ").  Stepwise v1 supports main-effect terms only; ",
      "rebuild your candidate as pre-expanded main effects and retry."
    )
  }
  # A refit that added no column at all is said so first; the message below
  # would list the same design twice (#442).
  if (length(added) == 0L) {
    stop("Variable ", sQuote(var), where,
         " added no design-matrix column the current fit lacks, so its ",
         "coefficient cannot be identified.",
         call. = FALSE)
  }
  # One new NAME is not one new column: `z` added to `~ z:f` turns
  # `z:fa, z:fb` into `z, z:fb`, the same column space and likelihood.  The
  # score path requires the count to rise by one for the same reason.
  if (length(new_cols) != length(old_cols) + 1L) {
    stop(
      "Variable ", sQuote(var), where, " does not add a column to the model: ",
      "the refit's design (", paste(sQuote(new_cols), collapse = ", "),
      ") reparameterises the current one (",
      paste(sQuote(old_cols), collapse = ", "),
      "), so there is no coefficient of its own to test.",
      call. = FALSE
    )
  }
  if (multiphase) paste0(phase, ".", new_cols[added]) else paste0("beta", added)
}


#' Escape a character vector for literal use in a regular expression
#'
#' @keywords internal
#' @noRd
.hzr_regex_escape <- function(x) {
  gsub("([.\\\\|*+?^$(){}\\[\\]])", "\\\\\\1", x, perl = TRUE)
}


#' %||%: NULL-coalesce for lazy defaults
#' @keywords internal
#' @noRd
`%||%` <- function(a, b) if (is.null(a)) b else a


# A candidate refit that stops where it may not be a maximum (#531) warns
# from hazard(), which cannot know it is a stepwise candidate, so a screen's
# user could not tell which candidate it was (#595, #606). The warning is
# raised again naming the candidate, with the same class, so
# hzr_bootstrap() still counts it, and with the token as a field, which
# hzr_stepwise() collects into `possible_false_max_candidates`.
.hzr_name_false_maximum <- function(expr, token) {
  withCallingHandlers(expr, hzr_possible_false_maximum = function(w) {
    warning(warningCondition(
      paste0("Stepwise candidate ", token, ": ", conditionMessage(w)),
      class = "hzr_possible_false_maximum", call = NULL,
      token = token
    ))
    invokeRestart("muffleWarning")
  })
}
