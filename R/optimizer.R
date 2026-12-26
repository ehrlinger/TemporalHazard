#' @importFrom stats optim
#' @keywords internal
NULL

# optimizer.R -- Generic parametric hazard optimizer
#
# Consolidates the common optimization pattern shared across all distributions.
# Each distribution provides its own log-likelihood and gradient functions;
# this module handles the objective wrapping, optim() call, and post-fit
# Hessian/vcov computation.

# numDeriv is a Suggests. Wrapped so tests can simulate an install without it:
# requireNamespace() is base R and cannot be mocked directly.
.hzr_numderiv_available <- function() {
  requireNamespace("numDeriv", quietly = TRUE)
}

# Central differences of an objective, for when the analytic gradient is not
# the objective's own (Conservation of Events). A point on the 1e10 clamp makes
# that component NA rather than a number that looks measured. Components in
# `sign_bounded` -- the multiphase shape m -- never straddle 0, where the cdf
# and hazard families meet in a cusp (#251), and follow the rule of
# .hzr_phase_derivatives(): one-sided second order forward from m >= 0; from
# m < 0 a step capped at 1% of |m|, one-sided backward if it would still reach
# 0. The floor on that step is 1e-8, not the decomposition's 1e-10: these
# differences are of the whole log-likelihood, whose rounding error relative
# to |f| is about eps / h, and at 1e-10 that is already near SAS's gradtl.
.hzr_fd_gradient <- function(objective, theta, sign_bounded = integer(0)) {
  n <- length(theta)
  h <- .Machine$double.eps^(1 / 3) * pmax(abs(theta), 1)
  side <- numeric(n)
  for (i in intersect(sign_bounded, seq_len(n))) {
    x <- theta[i]
    if (x < 0) h[i] <- min(h[i], max(0.01 * abs(x), 1e-8))
    side[i] <- if (x >= 0 && x - h[i] < 0) {
      1
    } else if (x < 0 && x + h[i] >= 0) {
      -1
    } else {
      0
    }
  }
  # The centre point is needed only by a one-sided stencil; evaluate it once.
  f0 <- if (any(side != 0)) objective(theta) else NA_real_
  at <- function(i, step) {
    z <- theta
    z[i] <- theta[i] + step
    objective(z)
  }
  vapply(seq_len(n), function(i) {
    if (side[i] == 0) {
      up <- at(i, h[i])
      down <- at(i, -h[i])
      if (up >= 1e10 || down >= 1e10) return(NA_real_)
      return((up - down) / (2 * h[i]))
    }
    near <- at(i, side[i] * h[i])
    far <- at(i, 2 * side[i] * h[i])
    if (f0 >= 1e10 || near >= 1e10 || far >= 1e10) return(NA_real_)
    side[i] * (-3 * f0 + 4 * near - far) / (2 * h[i])
  }, numeric(1))
}

#' Standard deviation with the weights summing to the denominator
#' @noRd
.hzr_weighted_sd <- function(col, w = NULL) {
  if (is.null(w)) w <- rep(1, length(col))
  m <- sum(w * col) / sum(w)
  sqrt(sum(w * (col - m)^2) / sum(w))
}

#' Each parameter's standard error with the others held, for a restart
#'
#' @param gradient Gradient of the objective being minimised.
#' @param theta Where the search stopped.
#' @param unit_scale The size of an ordinary change in each parameter, used
#'   where the curvature is not positive.
#' @param limit_idx Parameters with a limit at 0, stepped in units of
#'   themselves so that the search does not leave the feasible region (#787).
#' @return A positive scale for each parameter.
#' @noRd
.hzr_curvature_scale <- function(gradient, theta, unit_scale, limit_idx) {
  size <- pmax(abs(theta), unit_scale)
  near0 <- limit_idx[theta[limit_idx] != 0]
  size[near0] <- abs(theta[near0])
  s <- vapply(seq_along(theta), function(j) {
    h <- 1e-4 * size[j]
    up <- replace(theta, j, theta[j] + h)
    dn <- replace(theta, j, theta[j] - h)
    curv <- (gradient(up)[j] - gradient(dn)[j]) / (2 * h)
    if (is.finite(curv) && curv > 0) 1 / sqrt(curv) else unit_scale[j]
  }, numeric(1))
  s[near0] <- pmin(s[near0], abs(theta[near0]))
  s
}

#' One BFGS and nlm() search in coordinates scaled by `s`
#'
#' @return List of `par`, `value`, `counts` and `code`, or `NULL` when both
#'   searches failed.
#' @noRd
.hzr_rescaled_search <- function(objective, gradient, theta, s, maxit,
                                 gradtl) {
  f <- function(u) objective(s * u)
  g <- function(u) s * gradient(s * u)
  bfgs <- tryCatch(
    suppressWarnings(stats::optim(theta / s, f, g, method = "BFGS",
                                  control = list(maxit = maxit,
                                                 reltol = 1e-12))),
    error = function(e) NULL
  )
  if (is.null(bfgs) || !is.finite(bfgs$value)) return(NULL)
  out <- list(par = s * bfgs$par, value = bfgs$value, counts = bfgs$counts,
              code = NA_integer_)
  nl <- tryCatch(
    suppressWarnings(stats::nlm(
      function(u) structure(f(u), gradient = g(u)), bfgs$par,
      gradtol = gradtl, steptol = .Machine$double.eps^(2 / 3),
      iterlim = maxit, check.analyticals = FALSE)),
    error = function(e) NULL
  )
  if (!is.null(nl) && is.finite(nl$minimum) && nl$minimum < out$value) {
    out$par <- s * nl$estimate
    out$value <- nl$minimum
    out$code <- as.integer(nl$code)
  }
  out
}

#' Generic optimizer for parametric hazard likelihoods
#'
#' Maximises a log-likelihood by minimising its negation via \code{stats::optim}.
#' Handles constrained (L-BFGS-B) and unconstrained (BFGS) optimization,
#' post-fit Hessian computation, and vcov extraction.
#'
#' @param logl_fn Function(theta, time, status, time_lower, time_upper, x, ...)
#'   returning the scalar log-likelihood.  Must accept \code{return_gradient}
#'   argument (not used here directly, but the function signature must allow it).
#' @param gradient_fn Function(theta, time, status, time_lower, time_upper, x, ...)
#'   returning the score vector (gradient of the log-likelihood, NOT negated).
#' @param time Numeric vector of follow-up times.
#' @param status Numeric vector of event/censoring indicators.
#' @param time_lower Optional lower bounds for interval censoring.
#' @param time_upper Optional upper bounds for left/interval censoring.
#' @param x Optional design matrix.
#' @param theta_start Starting parameter vector.
#' @param control List of control options (maxit, reltol, abstol).
#' @param use_bounds Logical; if TRUE, use L-BFGS-B with lower bounds on
#'   constrained parameters.  Used for Weibull where mu/nu are on the natural
#'   scale.
#' @param lower_bounds Numeric vector of lower bounds for L-BFGS-B, the same
#'   length as \code{theta_start}.  Only used when \code{use_bounds = TRUE}.
#'   Defaults to \code{rep(1e-6, length(theta_start))} when NULL, but callers
#'   should supply distribution-specific bounds (e.g. \code{c(1e-6, 1e-6,
#'   rep(-Inf, p_cov))} for Weibull so that covariate betas are unconstrained).
#' @param hessian_fn Optional function(theta) returning the Hessian of the
#'   negative log-likelihood at \code{theta} (same scale as
#'   \code{numDeriv::hessian(objective)}).  When it returns a conformant square
#'   matrix (dimension equal to the number of parameters), that matrix is used
#'   for standard errors.  The numerical Hessian is used instead when
#'   \code{hessian_fn} is \code{NULL} (the default), when the function returns
#'   \code{NULL} (e.g. a censoring branch it does not cover analytically), or
#'   when it errors.  A non-NULL, non-conformant return raises a warning and
#'   also falls back to the numerical Hessian.
#' @param hessian_scale `NULL`, or a numeric vector, one entry per
#'   parameter: the Hessian is inverted as `H * outer(s, s)` and the inverse
#'   scaled back, so `rcond`, `pd` and the inverse's accuracy describe the
#'   model in those coordinates rather than the parameters' raw units (#416).
#' @param coord_scale `NULL`, or a numeric vector, one entry per parameter,
#'   when the optimizer works in standardised coordinates `u = theta / s`
#'   (#416). SAS/C's acceptance test, and so the decision to polish with
#'   `nlm()`, is then computed in theta, as `theta = s * u` and
#'   `d/dtheta = (d/du) / s`, so a fit is held to one test whichever
#'   coordinates found it.
#' @param gradient_exact Logical; `TRUE` (the default) when `gradient_fn` is
#'   the gradient of the objective being maximised. When `FALSE`, SAS/C's
#'   acceptance test is computed from finite differences of the objective
#'   itself, while the `nlm()` continuation keeps `gradient_fn`. No fit in
#'   the package passes `FALSE`: Conservation of Events did, while its
#'   `gradient_fn` was the partial score at the conserved theta, and since
#'   #565 that gradient carries the term for how the conserved `log_mu`
#'   moves with the free parameters.
#' @param sign_bounded Integer positions in `theta_start` whose
#'   finite-difference stencil must not cross 0 (the multiphase shape `m`,
#'   where the phase families meet in a cusp). Used only when
#'   `gradient_exact = FALSE`.
#' @param limit_idx Integer positions in `theta_start` of the parameters that
#'   can run to a limit at 0 (the multiphase shapes `nu` and `m`). One that
#'   sits near 0 with the likelihood still rising towards it is at its limit,
#'   not short of a maximum, so its slope is left out of `unit_gradient`.
#' @param at_limit `NULL`, or a function of theta returning `TRUE` where a
#'   shape has reached a limit, a fit `hazard()` refuses. A restart that ends
#'   there is not kept.
#' @param has_se `NULL`, or a function of theta returning whether the standard
#'   errors the caller reports can be computed there, `NA` when it cannot
#'   say. `NULL` asks `hessian_fn`. Under Conservation of Events the search's
#'   own Hessian leaves out the conserved `log_mu`, so it cannot tell.
#' @param value_scale What a change in the objective is divided by to read it
#'   at unit weights, from `.hzr_limit_weight_scale()`. A caller with event
#'   weights includes theirs.
#' @param mark_infeasible Logical; `TRUE` (the default) reports a run that
#'   ended on the 1e10 clamp as not converged, with no objective, and warns
#'   with class `hzr_infeasible_start` (#486); likewise a run that ended at a
#'   finite log-likelihood below -1e10, with the subclass
#'   `hzr_start_past_penalty` (#512). It also reports as not converged, with
#'   class `hzr_unverified_convergence`, a stop where the score is not finite
#'   (#518). The multiphase path passes
#'   `FALSE`: it scores each start against the likelihood itself and records
#'   such a start as `"infeasible"` in its `starts` table.
#' @param second_search Whether a fit that fails the unit-free gradient test
#'   is searched again (#589). `FALSE` only for a start the limit layer takes
#'   once more without it.
#' @param objective_name What `rel_gradient_reason` calls the objective, from
#'   `.hzr_objective_name_rows()` (#563). The `mark_infeasible` warnings
#'   (`hzr_infeasible_start`, `hzr_start_past_penalty`,
#'   `hzr_unverified_convergence`) and the finite-difference score reason
#'   keep "log-likelihood":
#'   only the multiphase path fits an objective that is not one, and it
#'   passes `mark_infeasible = FALSE` and `gradient_exact = TRUE`.
#'
#' @return List with par, value (log-likelihood), convergence, counts, message,
#'   hessian, vcov. Includes \code{se_unavailable_reason}, and
#'   \code{rel_gradient} with \code{rel_gradient_reason} naming why it is
#'   \code{NA}. A run marked infeasible returns \code{value = NA},
#'   \code{convergence = 99} and no Hessian.
#' @noRd
.hzr_optim_generic <- function(
    logl_fn,
    gradient_fn,
    time,
    status,
    time_lower = NULL,
    time_upper = NULL,
    x = NULL,
    theta_start,
    weights = NULL,
    control = list(),
    use_bounds = FALSE,
    lower_bounds = NULL,
    hessian_fn = NULL,
    hessian_scale = NULL,
    coord_scale = NULL,
    gradient_exact = TRUE,
    sign_bounded = integer(0),
    limit_idx = integer(0),
    at_limit = NULL,
    has_se = NULL,
    value_scale = .hzr_limit_weight_scale(
      list(time = time, status = status, weights = weights)),
    mark_infeasible = TRUE,
    second_search = TRUE,
    objective_name = "log-likelihood") {

  control <- utils::modifyList(
    list(maxit = 1000, reltol = 1e-5, abstol = 1e-6),
    control
  )

  # Resolve lower bounds: default to 1e-6 on all params only when the caller
  # has not supplied explicit bounds.  Callers like .hzr_optim_weibull pass
  # c(1e-6, 1e-6, -Inf, ...) so that shape params are constrained but betas
  # are free.
  if (use_bounds && is.null(lower_bounds)) {
    lower_bounds <- rep(1e-6, length(theta_start))
  }

  # Negative log-likelihood for minimization
  objective <- function(theta) {
    if (!all(is.finite(theta))) return(1e10)
    # Only penalise infeasible shape params (those with finite lower bounds > -Inf).
    if (use_bounds && any(theta[is.finite(lower_bounds)] <= lower_bounds[is.finite(lower_bounds)])) return(1e10)

    ll <- -logl_fn(
      theta = theta, time = time, status = status,
      time_lower = time_lower, time_upper = time_upper,
      x = x, weights = weights, return_gradient = FALSE
    )
    if (!is.finite(ll)) return(1e10)
    ll
  }

  # Negative score vector for minimization
  gradient <- function(theta) {
    if (!all(is.finite(theta))) return(rep(0, length(theta)))
    if (use_bounds && any(
      theta[is.finite(lower_bounds)] <= lower_bounds[is.finite(lower_bounds)]
    )) {
      return(rep(0, length(theta)))
    }

    grad <- tryCatch(
      gradient_fn(
        theta = theta, time = time, status = status,
        time_lower = time_lower, time_upper = time_upper,
        x = x, weights = weights
      ),
      error = function(e) rep(0, length(theta))
    )

    grad[!is.finite(grad)] <- 0
    -grad
  }

  # Dispatch to constrained or unconstrained optimizer
  if (use_bounds) {
    result <- optim(
      par = theta_start, fn = objective, gr = gradient,
      method = "L-BFGS-B",
      lower = lower_bounds,
      upper = rep(Inf, length(theta_start)),
      control = list(
        maxit = control$maxit,
        factr = 1 / control$reltol,
        pgtol = control$abstol
      ),
      hessian = FALSE
    )
  } else {
    result <- optim(
      par = theta_start, fn = objective, gr = gradient,
      method = "BFGS",
      control = list(maxit = control$maxit, reltol = control$reltol),
      hessian = FALSE
    )
  }

  # A run that ended on the clamp has no log-likelihood (#486). objective()
  # returns 1e10 wherever the likelihood is not finite, and from a start
  # there every trial point is 1e10 as well, so optim() stops at once with
  # convergence 0 and value 1e10. Reported as it stood, that read as a
  # converged fit with log-likelihood -1e10 and estimates equal to the start.
  # The multiphase path records such a start as "infeasible" in its own
  # table, so it opts out here. As that path does, ask the likelihood itself
  # rather than the clamped value: a finite log-likelihood beyond -1e10 is a
  # (poor) likelihood, not the clamp.
  ll_at_par <- if (mark_infeasible) {
    tryCatch(
      logl_fn(theta = result$par, time = time, status = status,
              time_lower = time_lower, time_upper = time_upper,
              x = x, weights = weights, return_gradient = FALSE),
      error = function(e) NA_real_
    )
  }
  if (mark_infeasible && !is.finite(ll_at_par)) {
    reason <- paste0("the optimizer ended where the likelihood is not ",
                     "defined (the starting values are infeasible)")
    warning(structure(
      class = c("hzr_infeasible_start", "warning", "condition"),
      list(message = paste0(
        "The fit did not converge: ", reason, ". There is no ",
        "log-likelihood or standard error to report, and the returned ",
        "parameters are not estimates. Choose starting values (`theta`) at ",
        "which the log-likelihood is finite."
      ), call = NULL)
    ))
    return(list(
      par = result$par,
      value = NA_real_,
      # Not an optim() code; any non-zero code reads as not converged.
      convergence = 99L,
      counts = result$counts,
      message = reason,
      hessian = NULL,
      vcov = NA,
      rcond = NA_real_,
      pd = NA,
      se_unavailable_reason = reason,
      rel_gradient = NA_real_,
      rel_gradient_reason = reason,
      polish_code = NA_integer_
    ))
  }

  # Nor has a run that ended where the log-likelihood is finite but below
  # the penalty (#512). There, every trial point that leaves the finite
  # region is clamped to 1e10 and so scores BETTER than the current point,
  # and a gradient of order 1e177 or more overflows the line search: optim()
  # shrinks its step to nothing and stops at the start with convergence 0.
  # Asked of where the run ENDED, never where it began: a start this far out
  # that the optimizer leaves is an ordinary fit (exponential from 50 reaches
  # -434.29). The reason and the return are #486's, so every reader of that
  # case -- print(), the degraded record, hzr_bootstrap() -- reads this one.
  # Size alone is not evidence: a heavily weighted fit has a genuine optimum
  # below -1e10 (avc exponential, weights 5e7: -2.17e10). So the run must
  # also fail to be verified there: SAS/C's relative-gradient test (see
  # below) fails, or the score is not finite. A fit that has converged to a
  # true optimum passes it, so this clause keeps such a fit from being called
  # stuck; the stuck starts fail it by a factor of 1e7 or more. It does not
  # make very large total weights (around 1e10) safe: from an ordinary start
  # BFGS can run into the 1e10 clamp and is refused by #486's check above
  # (#513).
  stuck_rel_grad <- function() {
    g <- tryCatch(
      gradient_fn(theta = result$par, time = time, status = status,
                  time_lower = time_lower, time_upper = time_upper,
                  x = x, weights = weights),
      error = function(e) NULL
    )
    if (length(g) != length(result$par) || !all(is.finite(g))) return(Inf)
    max(abs(g) * pmax(abs(result$par), 1)) / max(abs(ll_at_par), 1)
  }
  if (mark_infeasible && -ll_at_par >= 1e10 &&
      !isTRUE(stuck_rel_grad() <= .Machine$double.eps^(1 / 3))) {
    reason <- paste0("the optimizer stopped where the log-likelihood is ",
                     "below its own penalty (-1e10), so it could not move ",
                     "from the starting values")
    warning(structure(
      class = c("hzr_start_past_penalty", "hzr_infeasible_start", "warning",
                "condition"),
      list(message = paste0(
        "The fit did not converge: ", reason, " (log-likelihood ",
        signif(ll_at_par, 4), " there). The returned parameters are not ",
        "estimates, and there is no maximised log-likelihood or standard ",
        "error to report. Choose starting values (`theta`) nearer the data."
      ), call = NULL)
    ))
    return(list(
      par = result$par,
      value = NA_real_,
      convergence = 99L,
      counts = result$counts,
      message = reason,
      hessian = NULL,
      vcov = NA,
      rcond = NA_real_,
      pd = NA,
      se_unavailable_reason = reason,
      rel_gradient = NA_real_,
      rel_gradient_reason = reason,
      polish_code = NA_integer_
    ))
  }

  # SAS/C's acceptance test (src/optim/umstop.c): the optimum is accepted
  # only when the relative gradient max_i |g_i| * max(|x_i|, 1) / max(|f|, 1)
  # is at most gradtl = eps^(1/3).  optim()'s BFGS stops on the relative
  # change in the objective instead, and at the default reltol = 1e-5 that
  # accepts a flat ridge well short of the optimum while reporting
  # convergence 0: on the test suite, 70% of converged BFGS stops failed
  # SAS's test.  When BFGS reports convergence and the test fails, polish
  # with stats::nlm() -- R's Dennis-Schnabel UNCMIN, the algorithm SAS/C's
  # optimizer was ported from -- at SAS's tolerances; its typsize = 1 and
  # fscale = 1 defaults are SAS's typx and typf.  The polished point is kept
  # only when it improves the objective.  L-BFGS-B stops on a projected
  # gradient already, so the bounded path is left alone.
  gradtl <- .Machine$double.eps^(1 / 3)
  # NA, never 0, wherever the gradient cannot be trusted. The wrapped
  # gradient() above returns zeros at a clamped or failing point, and a zero
  # there would read as a pass; so this calls gradient_fn itself (or, when
  # gradient_exact is FALSE, differences the objective) and refuses the 1e10
  # sentinel, a non-finite point, and any non-finite component.
  # The acceptance test needs the unsanitised score. The multiphase gradient
  # zeroes components it cannot evaluate, which the optimizer needs and this
  # test must not see: a zero there reads as a pass over a point that was not
  # scored. Asked only of a gradient_fn that can take the request (it names
  # `sanitize` or `...`); the single-distribution gradients take neither and
  # do not sanitise.
  raw_score_arg <- if (any(c("sanitize", "...") %in% names(formals(gradient_fn)))) {
    list(sanitize = FALSE)
  } else {
    list()
  }
  # The reason travels with the NA. "Not evaluated" on its own cannot tell a
  # fit whose gradient was never computable from one that would have failed
  # the test, and under Conservation of Events the first is the ordinary
  # case: the test differences the log-likelihood, so a point the difference
  # needs can leave the finite region while the estimates themselves are
  # sound. Reading those as failures would condemn good fits (#351).
  # `zeroed` marks the two cases where the wrapped gradient() above hands the
  # optimizer zeros in place of the score: a score that errors, and an exact
  # score with a non-finite component (#518).
  rel_gradient <- function(theta, value) {
    na <- function(reason, zeroed = FALSE) {
      list(value = NA_real_, reason = reason, zeroed = zeroed)
    }
    if (!all(is.finite(theta))) {
      return(na("the estimates are not all finite"))
    }
    if (!is.finite(value) || value >= 1e10) {
      return(na(paste0("the ", objective_name, " at the estimates is ",
                       "non-finite or past the optimizer's penalty")))
    }
    g <- if (gradient_exact) {
      tryCatch(
        do.call(gradient_fn, c(
          list(theta = theta, time = time, status = status,
               time_lower = time_lower, time_upper = time_upper,
               x = x, weights = weights),
          raw_score_arg
        )),
        error = function(e) NULL
      )
    } else {
      .hzr_fd_gradient(objective, theta, sign_bounded)
    }
    if (is.null(g)) {
      return(na("the score could not be computed at the estimates",
                zeroed = gradient_exact))
    }
    if (length(g) != length(theta)) {
      return(na(paste0("the score has ", length(g),
                       if (length(g) == 1L) " component" else " components",
                       " where the model has ", length(theta),
                       if (length(theta) == 1L) " parameter" else " parameters")))
    }
    if (!all(is.finite(g))) {
      return(na(if (gradient_exact) {
        "the score has a non-finite component at the estimates"
      } else {
        paste0("the log-likelihood is non-finite or past the optimizer's ",
               "penalty at a point the finite-difference score needs")
      }, zeroed = gradient_exact))
    }
    # The same test per unit of each covariate's standard deviation, which
    # does not change with the covariate's units (#747).
    gu <- g * unit_scale
    # A shape is at 0 in theta: rescaled by its own size it is near 1.
    at <- limit_idx[abs((theta * (coord_scale %||% 1))[limit_idx]) < 1e-2 &
                      -g[limit_idx] * theta[limit_idx] > 0]
    gu[at] <- 0
    unit <- max(abs(gu) * pmax(abs(theta / unit_scale), 1)) /
      max(abs(value), 1)
    if (!is.null(coord_scale)) {
      # The test is SAS's in theta, whatever coordinates the search used.
      g <- g / coord_scale
      theta <- theta * coord_scale
    }
    list(value = max(abs(g) * pmax(abs(theta), 1)) / max(abs(value), 1),
         reason = NA_character_, zeroed = FALSE, unit = unit)
  }
  rel_grad <- NA_real_
  # 1 / sd for a covariate's coefficient and 1 for the rest, in the search's
  # own coordinates. The multiphase path passes it as `hessian_scale`; the
  # other models' coefficients are the last ncol(x) of theta.
  unit_scale <- hessian_scale %||% rep(1, length(theta_start))
  k_x <- if (is.null(x)) 0L else ncol(as.matrix(x))
  if (is.null(hessian_scale) && is.null(coord_scale) && k_x > 0L &&
        k_x < length(theta_start)) {
    sds <- apply(as.matrix(x), 2L, .hzr_weighted_sd, w = weights)
    ok <- is.finite(sds) & sds > 0
    unit_scale[length(theta_start) - k_x + which(ok)] <- 1 / sds[ok]
  }
  settled <- NA_character_
  # In standardised coordinates when the caller gives them (#416).
  invert_hessian <- function(H) {
    if (is.null(hessian_scale)) return(.hzr_safe_solve(H))
    ss <- outer(hessian_scale, hessian_scale)
    inv <- .hzr_safe_solve(H * ss)
    if (is.matrix(inv$vcov)) inv$vcov <- inv$vcov * ss
    inv
  }
  # Why the test was not run, for the NA the fit would otherwise carry alone.
  # Both routes to skipping it entirely are named here; the evaluated routes
  # overwrite this below. Convergence is asked FIRST: a bounded run that
  # stopped at its iteration limit is a non-convergence, and saying "the
  # bounded optimizer stops on its own projected gradient" there would
  # describe the path rather than what happened on it.
  rel_reason <- if (result$convergence != 0L) {
    "the optimizer did not report convergence"
  } else {
    "the bounded optimizer stops on its own projected gradient"
  }
  polish_code <- NA_integer_
  # What a continuation that ran but was not kept did (#595): its nlm() code
  # when it found no better point, or its error. Kept apart from
  # polish_code, which the gradient-test and false-maximum rules read as the
  # code of the point returned.
  polish_unkept <- NA_character_
  if (!use_bounds && result$convergence == 0L) {
    rel <- rel_gradient(result$par, result$value)
    rel_grad <- rel$value
    rel_reason <- rel$reason
    if (is.finite(rel_grad) && rel_grad > gradtl) {
      f_nlm <- function(theta) {
        v <- objective(theta)
        attr(v, "gradient") <- gradient(theta)
        v
      }
      polish <- tryCatch(
        suppressWarnings(stats::nlm(
          f_nlm, result$par, gradtol = gradtl,
          steptol = .Machine$double.eps^(2 / 3), iterlim = control$maxit,
          check.analyticals = FALSE
        )),
        error = function(e) e
      )
      if (inherits(polish, "error")) {
        # One line: it is printed inside the gradient row.
        polish_unkept <- paste0("stopped with an error (",
                                gsub("\\s+", " ", conditionMessage(polish)),
                                ")")
        polish <- NULL
      }
      if (!is.null(polish) && is.finite(polish$minimum) &&
          polish$minimum < result$value) {
        # nlm() drops names; optim() keeps them, and the single-distribution
        # fits hand par straight back to hazard().
        result$par   <- stats::setNames(polish$estimate, names(result$par))
        result$value <- polish$minimum
        polish_code  <- as.integer(polish$code)
        rel          <- rel_gradient(result$par, result$value)
        rel_grad     <- rel$value
        rel_reason   <- rel$reason
        # counts still describe the BFGS run alone, so say the fit went on.
        result$message <- paste0(
          if (length(result$message)) paste0(result$message, "; ") else "",
          "continued with nlm() for ", polish$iterations,
          " iterations (code ", polish$code, ")"
        )
      } else if (!is.null(polish)) {
        polish_unkept <- paste0(
          if (is.finite(polish$minimum)) {
            "found no better point"
          } else {
            "returned a non-finite value"
          },
          " (nlm code ", polish$code, ")")
      }
    }
  }

  # A fit that still fails the unit-free test may be stuck or may be at a
  # maximum the arithmetic cannot confirm, and the size of the slope does not
  # tell which (#589). Searching again does: start where the fit stopped,
  # measure each parameter in units of its own standard error, and keep the
  # result if it is better. If nothing better turns up, say that. A
  # continuation that ran out of iterations is left where the caller's maxit
  # stopped it.
  if (second_search && !use_bounds && result$convergence == 0L &&
        isTRUE(rel$unit > gradtl) &&
        !identical(polish_code, 4L)) {
    settled <- "no better point"
    best <- NULL
    from <- list(par = result$par, value = result$value,
                 counts = result$counts)
    for (pass in seq_len(3L)) {
      s <- .hzr_curvature_scale(gradient, from$par, unit_scale, limit_idx)
      again <- .hzr_rescaled_search(objective, gradient, from$par, s,
                                    control$maxit, gradtl)
      if (is.null(again)) break
      rel_again <- rel_gradient(again$par, again$value)
      met <- isTRUE(rel_again$unit <= gradtl)
      gain <- from$value - again$value
      if (!(gain > 1e-6 * max(1, abs(from$value)) || (gain >= 0 && met))) break
      # Refused even where the search was at the limit already: raised, it could
      # win the choice between starts over one that is not.
      if (!is.null(at_limit) && isTRUE(at_limit(again$par))) {
        settled <- "limit"
        break
      }
      again$counts <- from$counts + again$counts
      from <- again
      # A better point that fails the test by more than the one it would
      # replace is still climbing, usually along a ridge that runs to a limit:
      # a g3 gamma went from 219 to 68132 for 0.2 of log-likelihood and lost
      # every usable standard error. It is no nearer a maximum, so it is not
      # kept, though a pass from there may be.
      if (met || isTRUE(rel_again$unit <= (best$rel %||% rel)$unit)) {
        best <- again
        best$rel <- rel_again
      } else {
        settled <- "limit"
      }
      if (met) break
    }
    # Nor is a gain too small to matter worth the standard errors: 0.0016 of
    # log-likelihood moved a fit to where its Hessian could not be inverted.
    # The threshold is the limit check's own.
    # Judged on the analytic Hessian, or on the numeric one where that
    # declines (left- and interval-censored rows), as the reported one is. The
    # multiphase path passes its own has_se().
    if (is.null(has_se)) {
      has_se <- function(par) {
        H <- if (!is.null(hessian_fn)) {
          tryCatch(suppressWarnings(hessian_fn(par)), error = function(e) NULL)
        }
        if (!is.matrix(H) && .hzr_numderiv_available()) {
          H <- tryCatch(.hzr_numeric_hessian(objective, par),
                        error = function(e) NULL)
        }
        if (!is.matrix(H)) return(NA)
        v <- suppressWarnings(invert_hessian(H))$vcov
        is.matrix(v) && all(is.finite(diag(v)))
      }
    }
    if (!is.null(best) &&
          result$value - best$value <
            .hzr_limit_span_tau * value_scale &&
          isFALSE(has_se(best$par)) && isTRUE(has_se(result$par))) {
      best <- NULL
      settled <- "limit"
    }
    if (!is.null(best)) {
      settled <- "improved"
      result$message <- paste0(
        if (length(result$message)) paste0(result$message, "; ") else "",
        "restarted with the parameters rescaled, ", objective_name, " up by ",
        signif(result$value - best$value, 3))
      result$par <- stats::setNames(best$par, names(result$par))
      result$value <- best$value
      result$counts <- best$counts
      polish_code <- best$code
      polish_unkept <- NA_character_
      rel <- best$rel
      rel_grad <- rel$value
      rel_reason <- rel$reason
    }
  }
  # convergence 0 from optim() says only that BFGS stopped (#518). It stops
  # on the relative change in the objective, never on the gradient, and the
  # gradient it follows is the wrapped one above, which is zero wherever the
  # score is not finite. So from a far start a fit could stop on those zeros
  # (loglogistic from c(-1e5, 1): log-likelihood -4.7e6) and read as
  # converged. Here, after any polish, a fit whose score is not finite (or
  # errors) at the estimates is reported as not converged. A failed
  # relative-gradient test alone is not used: no margin on it separates
  # sound, poorly scaled fits from stuck ones, so those cases stay open
  # under #518. The multiphase path opts out with mark_infeasible, as above.
  if (mark_infeasible && !use_bounds && result$convergence == 0L) {
    if (isTRUE(rel$zeroed)) {
      unverified <- paste0(
        if (identical(rel$reason,
                      "the score could not be computed at the estimates")) {
          "the score could not be computed at the estimates"
        } else {
          "the score is not finite at the estimates"
        },
        ", so the optimizer stopped on a gradient it had set to zero"
      )
      warning(structure(
        class = c("hzr_unverified_convergence", "warning", "condition"),
        list(message = paste0(
          "The fit did not converge: ", unverified, ". The returned ",
          "parameters are where the optimizer stopped, not a maximum of the ",
          "likelihood. Choose starting values (`theta`) nearer the data."
        ), call = NULL)
      ))
      # Not an optim() code; any non-zero code reads as not converged.
      result$convergence <- 99L
      result$message <- paste0(
        if (length(result$message)) paste0(result$message, "; ") else "",
        unverified
      )
    }
  }

  # Post-fit Hessian for standard errors.  Prefer the caller's analytic Hessian
  # (on the objective / negative-log-likelihood scale) when supplied; otherwise,
  # or when it declines by returning NULL, fall back to a numerical Hessian.
  hess_result <- NULL
  if (!is.null(hessian_fn)) {
    # A hook that ERRORS is a different thing from a hook that declines by
    # returning NULL, and swallowing the error made the two indistinguishable
    # downstream. Say which happened.
    hess_result <- tryCatch(
      hessian_fn(result$par),
      error = function(e) {
        warning("hessian_fn() errored, so the analytic Hessian was not used: ",
                conditionMessage(e), call. = FALSE)
        NULL
      }
    )
    # A non-NULL hook result must be a square matrix matching the parameter
    # dimension; a misbehaving hook should not silently produce a wrong vcov.
    p_dim <- length(result$par)
    if (!is.null(hess_result) &&
        !(is.matrix(hess_result) && all(dim(hess_result) == p_dim))) {
      warning("hessian_fn returned a non-conformant result; using numerical Hessian")
      hess_result <- NULL
    }
  }
  # Why standard errors are unavailable, when they are, for the record that
  # print() and summary() show (#242). Set beside each warning below, so the
  # warning and the record name the same cause.
  se_reason <- NA_character_
  if (is.null(hess_result)) {
    # Reached when no analytic Hessian was supplied, or the hook declined by
    # returning NULL, or it returned something non-conformant, or it errored.
    # Each of those is reported at its own site above; this branch only knows
    # that it has no analytic Hessian, so the message says exactly that rather
    # than asserting a reason it cannot distinguish.
    #
    # numDeriv is the documented fallback, but it is a *Suggests*, so it is
    # legitimately absent on a machine installed without Suggests -- and then
    # there is no third option and no standard errors.
    #
    # That combination used to fail silently: rcond and pd came back NA and
    # vcov() returned a bare logical, with nothing anywhere naming numDeriv.
    # The user-visible symptom was diag(vcov(fit)) complaining about an
    # invalid 'nrow', which is unrecognisable from the cause.
    if (!.hzr_numderiv_available()) {
      warning(structure(
        class = c("hzr_no_numderiv", "warning", "condition"),
        list(call = NULL, message = paste0(
          "No analytic Hessian was obtained for this fit, and the ",
          "'numDeriv' fallback is not installed, so standard errors ",
          "cannot be computed. Install it with ",
          "install.packages(\"numDeriv\"); note numDeriv is a Suggests ",
          "dependency, so install.packages() and install_github() do ",
          "not pull it by default."
        ))
      ))
      se_reason <- "numDeriv not installed and no analytic Hessian"
    } else {
      hess_result <- tryCatch(
        .hzr_numeric_hessian(objective, result$par),
        error = function(e) {
          warning("numDeriv::hessian() failed, so standard errors are ",
                  "unavailable: ", conditionMessage(e), call. = FALSE)
          NULL
        }
      )
      if (is.null(hess_result)) se_reason <- "numDeriv::hessian() failed"
    }
  }

  # Hardened inversion + conditioning diagnostics (Layer 1).
  inv <- if (is.matrix(hess_result)) {
    invert_hessian(hess_result)
  } else {
    # Reached only when no Hessian could be produced at all.
    # .hzr_safe_solve() warns on every degenerate path it handles, but this
    # branch bypasses it entirely, so it needs its own voice or the fit
    # returns NA diagnostics mutely.
    warning("No Hessian could be computed for this fit; standard errors, ",
            "rcond and pd are all NA.", call. = FALSE)
    list(vcov = NA, rcond = NA_real_, pd = NA, reason = se_reason)
  }

  list(
    par = result$par,
    value = -result$value,
    convergence = result$convergence,
    counts = result$counts,
    message = result$message,
    hessian = hess_result,
    vcov = inv$vcov,
    rcond = inv$rcond,
    pd = inv$pd,
    se_unavailable_reason = if (is.matrix(inv$vcov)) NA_character_ else inv$reason,
    # SAS/C's relative gradient at the returned point, after any polish; NA
    # when it was not evaluated, for any of the reasons rel_gradient_reason
    # names -- the bounded path and a non-converged stop among them.
    rel_gradient = rel_grad,
    # The same per covariate standard deviation, less any shape at its limit
    # (#747), and what the restart it triggers found: NA (not needed),
    # "improved", "no better point", or "limit" when the only better point
    # has a shape at its limit or on its way to one (#589).
    unit_gradient = if (is.na(rel_grad)) NA_real_ else rel$unit,
    settled = settled,
    # Why `rel_gradient` is NA; NA_character_ when the test was evaluated. A
    # test that could not run and a test that failed are different findings,
    # and only the second is a statement about the estimates (#351).
    rel_gradient_reason = rel_reason,
    # stats::nlm()'s termination code when the polish ran and was kept.
    polish_code = polish_code,
    # When it ran and was not kept, so the BFGS point stands, what it did;
    # NA otherwise.
    polish_unkept = polish_unkept
  )
}
