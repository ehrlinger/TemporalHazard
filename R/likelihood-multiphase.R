# likelihood-multiphase.R -- Multiphase additive hazard likelihood and optimizer
#
# REFERENCES
# ----------
# Blackstone EH, Naftel DC, Turner ME Jr. The decomposition of time-varying
# hazard into phases, each incorporating a separate stream of concomitant
# information. J Am Stat Assoc. 1986;81(395):615-624.
#
# Rajeswaran J, Blackstone EH, Ehrlinger J, Li L, Ishwaran H, Parides MK.
# Probability of atrial fibrillation after ablation: Using a parametric
# nonlinear temporal decomposition mixed effects model. Stat Methods Med Res.
# 2018;27(1):126-141.
#
# MODEL
# -----
# Additive cumulative hazard across J phases:
#
#   H(t | x) = sum_{j=1}^{J}  mu_j(x) * Phi_j(t; t_half_j, nu_j, m_j)
#
# where:
#   mu_j(x) = exp(alpha_j + x_j * beta_j)  -- phase-specific log-linear scale
#   Phi_j(t) depends on phase type:
#     "cdf"      -> G(t)             bounded [0, 1]   (early risk)
#     "hazard"   -> -log(1 - G(t))   monotone incr.   (late risk)
#     "constant" -> t                flat rate         (background)
#
# Total hazard:
#   h(t | x) = sum_j  mu_j(x) * phi_j(t)
#
# where phi_j = dPhi_j/dt.
#
# Survival:
#   S(t | x) = exp(-H(t | x))
#
# THETA LAYOUT (internal / estimation scale)
# ------------------------------------------
# For each phase j, the sub-vector is:
#   [log_mu_j, log_t_half_j, nu_j, m_j, beta_j_1, ..., beta_j_pj]
#   (constant phases omit log_t_half, nu, m)
#
# The full theta is the concatenation of all phase sub-vectors.
#
# FUNCTIONS
# ---------
#   .hzr_logl_multiphase()     -- log-likelihood
#   .hzr_optim_multiphase()    -- optimizer using .hzr_optim_generic()
#   .hzr_multiphase_cumhaz()   -- compute total H(t|x) from theta + phases
#   .hzr_multiphase_hazard()   -- compute total h(t|x) from theta + phases
#   .hzr_split_theta()         -- split theta into per-phase sub-vectors


# ============================================================================
# Theta vector manipulation
# ============================================================================

#' Split the full theta vector into per-phase sub-vectors
#'
#' @param theta Numeric vector: full parameter vector (internal scale).
#' @param phases Named list of validated `hzr_phase` objects.
#' @param covariate_counts Named integer vector: number of covariates per phase.
#' @return Named list of numeric vectors, one per phase.
#' @keywords internal
.hzr_split_theta <- function(theta, phases, covariate_counts) {
  result <- vector("list", length(phases))
  names(result) <- names(phases)
  pos <- 1L

  for (nm in names(phases)) {
    np <- .hzr_phase_n_params(phases[[nm]], n_covariates = covariate_counts[[nm]])
    result[[nm]] <- theta[pos:(pos + np - 1L)]
    pos <- pos + np
  }

  result
}


#' Extract parameters from a phase sub-vector (internal scale)
#'
#' @param theta_j Numeric sub-vector for one phase.
#' @param phase An `hzr_phase` object.
#' @return Named list with `log_mu`, `log_t_half`, `nu`, `m`, `beta`.
#' @keywords internal
.hzr_unpack_phase_theta <- function(theta_j, phase) {
  pos <- 1L
  log_mu <- theta_j[pos]
  pos <- pos + 1L

  if (phase$type == "g3") {
    log_tau <- theta_j[pos]
    pos <- pos + 1L
    gamma_  <- theta_j[pos]
    pos <- pos + 1L
    alpha_  <- theta_j[pos]
    pos <- pos + 1L
    eta_    <- theta_j[pos]
    pos <- pos + 1L
    log_t_half <- NA_real_
    nu <- NA_real_
    m <- NA_real_
  } else if (phase$type != "constant") {
    log_t_half <- theta_j[pos]
    pos <- pos + 1L
    nu <- theta_j[pos]
    pos <- pos + 1L
    m <- theta_j[pos]
    pos <- pos + 1L
    log_tau <- NA_real_
    gamma_ <- NA_real_
    alpha_ <- NA_real_
    eta_ <- NA_real_
  } else {
    log_t_half <- NA_real_
    nu <- NA_real_
    m <- NA_real_
    log_tau <- NA_real_
    gamma_ <- NA_real_
    alpha_ <- NA_real_
    eta_ <- NA_real_
  }

  beta <- if (pos <= length(theta_j)) theta_j[pos:length(theta_j)] else numeric(0)

  list(log_mu = log_mu, log_t_half = log_t_half, nu = nu, m = m,
       log_tau = log_tau, gamma = gamma_, alpha = alpha_, eta = eta_,
       beta = beta)
}


# ============================================================================
# Cumulative hazard and hazard computations
# ============================================================================

#' Compute total cumulative hazard H(t|x) for multiphase model
#'
#' @param time Numeric vector of times (n).
#' @param theta Full parameter vector (internal scale).
#' @param phases Named list of validated `hzr_phase` objects.
#' @param covariate_counts Named integer vector of covariate counts per phase.
#' @param x_list Named list of design matrices, one per phase. Each element is
#'   an n x p_j matrix or NULL.
#' @param per_phase Logical; if TRUE return a list with total and per-phase
#'   contributions.
#' @return If `per_phase = FALSE`: numeric vector of length n (total H(t|x)).
#'   If `per_phase = TRUE`: named list with `$total` and one element per phase.
#' @keywords internal
.hzr_multiphase_cumhaz <- function(time, theta, phases, covariate_counts,
                                    x_list, per_phase = FALSE) {
  n <- length(time)
  theta_split <- .hzr_split_theta(theta, phases, covariate_counts)
  total <- rep(0, n)
  phase_contributions <- if (per_phase) vector("list", length(phases)) else NULL

  for (i in seq_along(phases)) {
    nm <- names(phases)[i]
    pars <- .hzr_unpack_phase_theta(theta_split[[nm]], phases[[nm]])

    # mu_j(x) = exp(log_mu + x_j * beta_j)
    if (length(pars$beta) > 0 && !is.null(x_list[[nm]])) {
      eta_j <- pars$log_mu + as.numeric(x_list[[nm]] %*% pars$beta)
    } else {
      eta_j <- rep(pars$log_mu, n)
    }
    mu_j <- exp(eta_j)

    # Phi_j(t)
    if (phases[[nm]]$type == "constant") {
      phi_j <- time
    } else if (phases[[nm]]$type == "g3") {
      tau_j <- exp(pars$log_tau)
      d3 <- hzr_decompos_g3(time, tau = tau_j, gamma = pars$gamma,
                              alpha = pars$alpha, eta = pars$eta)
      phi_j <- d3$G3
    } else {
      t_half_j <- exp(pars$log_t_half)
      # Guard against invalid decomposition parameters.  Answer in the shape the
      # caller asked for: per_phase callers (the CoE adjustment, which runs
      # inside the objective on every evaluation) index the result by name, and
      # a bare vector there errors out of optim() and loses the whole start
      # rather than merely penalising the step.
      if (pars$m < 0 && pars$nu < 0) {
        inf_n <- rep(Inf, n)
        if (!per_phase) return(inf_n)
        infeasible <- rep(list(inf_n), length(phases))
        names(infeasible) <- names(phases)
        infeasible$total <- inf_n
        return(infeasible)
      }
      phi_j <- hzr_phase_cumhaz(time, t_half = t_half_j, nu = pars$nu,
                                  m = pars$m, type = phases[[nm]]$type)
    }

    # unname(): the phase parameters are named elements of theta, and R
    # carries such a name onto the product -- through rep() for every n, and
    # through any length-1 operand when n == 1 -- and so into predict().
    contrib <- unname(mu_j * phi_j)
    # H(0) = 0 for every phase, whatever the decomposition reads at its
    # clamped time (#753). A time of 0 here is an entry, or the lower bound of
    # an interval row opening at 0. It is never an exact or right-censored
    # row's own time: hazard() deletes those at input, as PROC HAZARD does,
    # so the gradient and Hessian need zero only their start-time terms. If
    # such a row ever reached here, they would also need its time-row terms
    # zeroed to keep differentiating this function.
    contrib <- .hzr_zero_at_origin(contrib, time == 0)
    total <- total + contrib

    if (per_phase) phase_contributions[[i]] <- contrib
  }

  if (per_phase) {
    names(phase_contributions) <- names(phases)
    phase_contributions$total <- total
    return(phase_contributions)
  }

  total
}


#' Compute total instantaneous hazard h(t|x) for multiphase model
#'
#' @inheritParams .hzr_multiphase_cumhaz
#' @return Numeric vector of length n.
#' @keywords internal
.hzr_multiphase_hazard <- function(time, theta, phases, covariate_counts,
                                    x_list) {
  n <- length(time)
  theta_split <- .hzr_split_theta(theta, phases, covariate_counts)
  total <- rep(0, n)

  for (i in seq_along(phases)) {
    nm <- names(phases)[i]
    pars <- .hzr_unpack_phase_theta(theta_split[[nm]], phases[[nm]])

    if (length(pars$beta) > 0 && !is.null(x_list[[nm]])) {
      eta_j <- pars$log_mu + as.numeric(x_list[[nm]] %*% pars$beta)
    } else {
      eta_j <- rep(pars$log_mu, n)
    }
    mu_j <- exp(eta_j)

    if (phases[[nm]]$type == "constant") {
      dphi_j <- rep(1, n)
    } else if (phases[[nm]]$type == "g3") {
      tau_j <- exp(pars$log_tau)
      d3 <- hzr_decompos_g3(time, tau = tau_j, gamma = pars$gamma,
                              alpha = pars$alpha, eta = pars$eta)
      dphi_j <- d3$g3
    } else {
      t_half_j <- exp(pars$log_t_half)
      if (pars$m < 0 && pars$nu < 0) return(rep(Inf, n))
      dphi_j <- hzr_phase_hazard(time, t_half = t_half_j, nu = pars$nu,
                                   m = pars$m, type = phases[[nm]]$type)
    }

    total <- total + unname(mu_j * dphi_j)  # see .hzr_multiphase_cumhaz()
  }

  total
}


# ============================================================================
# Conservation of Events (CoE) -- Turner's theorem
# ============================================================================
#
# For the additive hazard model H(t|x) = Sigma_j mu_j(x) * Phi_j(t),
# the MLE constraint (score equation for mu) implies:
#
#   Sigma_i E(i) = Sigma_i H(t_i | x_i)
#
# i.e., total observed events equals total predicted cumulative hazard.
#
# This allows one phase's log_mu to be solved analytically at each
# optimizer iteration, reducing the optimization dimension by 1.
#
# Reference: Turner ME Jr., as implemented in C HAZARD setcoe.c / consrv.c.

#' Find the position of each phase's log_mu in the full theta vector
#'
#' @param phases Named list of validated `hzr_phase` objects.
#' @param covariate_counts Named integer vector of per-phase covariate counts.
#' @return Named integer vector: position of log_mu for each phase.
#' @keywords internal
.hzr_log_mu_positions <- function(phases, covariate_counts) {
  positions <- setNames(integer(length(phases)), names(phases))
  pos <- 1L
  for (nm in names(phases)) {
    positions[[nm]] <- pos
    np <- .hzr_phase_n_params(phases[[nm]],
                               n_covariates = covariate_counts[[nm]])
    pos <- pos + np
  }
  positions
}


#' Scale for each parameter of the full theta vector (#416)
#'
#' 1 for every baseline parameter, and 1 / sd(column) for each covariate
#' coefficient. The sd is weighted by the fit's case weights, with the weights
#' summing to the denominator, so a weighted data set and the same data with
#' each row split into pieces whose weights add up to the original get the
#' same scale, and so the same search. The Hessian is inverted as
#' `H * outer(s, s)` and the inverse
#' scaled back by `outer(s, s)`, so rcond and the inverse's accuracy do not
#' depend on the units a covariate is measured in: rescaling a column by a
#' constant rescales its sd by the same constant. A column with no spread (or
#' a non-finite sd) keeps 1.
#'
#' @param phases Named list of validated `hzr_phase` objects.
#' @param covariate_counts Named integer vector: covariates per phase.
#' @param x_list Named list of per-phase design matrices.
#' @param weights Case weights for the rows of `x_list`, or `NULL` for 1.
#' @return Numeric vector, one entry per element of the full theta.
#' @keywords internal
#' @noRd
.hzr_theta_parscale <- function(phases, covariate_counts, x_list,
                                weights = NULL) {
  out <- unlist(lapply(names(phases), function(nm) {
    np <- .hzr_phase_n_params(phases[[nm]],
                              n_covariates = covariate_counts[[nm]])
    k <- covariate_counts[[nm]]
    s <- rep(1, np)
    if (k > 0L && !is.null(x_list[[nm]])) {
      sds <- apply(x_list[[nm]], 2L, .hzr_weighted_sd, w = weights)
      ok <- is.finite(sds) & sds > 0
      s[np - k + seq_len(k)][ok] <- 1 / sds[ok]
    }
    s
  }), use.names = FALSE)
  out
}


#' Coordinates for restarting a search stopped by a nu near 0 (#787)
#'
#' @param result One search's result, from `.hzr_optim_generic()`.
#' @param nu_idx Integer positions of each free nu in `result$par`.
#' @param opt_scale The standardised coordinates, from
#'   `.hzr_theta_parscale()`.
#' @return `opt_scale` with each nu below 1e-2 in size measured in units of
#'   itself. `NULL` when the search errored, did not converge or met the
#'   unit-free gradient test (#747), or when no nu is that small.
#' @noRd
.hzr_small_nu_scale <- function(result, nu_idx, opt_scale) {
  if (inherits(result, "error") || !isTRUE(result$convergence == 0L) ||
      !isTRUE(result$unit_gradient > .Machine$double.eps^(1 / 3))) {
    return(NULL)
  }
  size <- abs(result$par[nu_idx])
  small <- is.finite(size) & size > 0 & size < 1e-2
  if (!any(small)) return(NULL)
  opt_scale[nu_idx[small]] <- size[small]
  opt_scale
}


#' Select the phase whose log_mu will be solved by conservation
#'
#' Chooses the phase contributing the largest share of total cumulative
#' hazard at the current theta, matching the C HAZARD SETCOE strategy.
#'
#' When one phase dominates by an extreme margin (>10x the median contribution)
#' it is typically due to poorly-scaled shape parameters at the starting theta
#' rather than a genuine signal that the phase should absorb all events.
#' Selecting such a phase as the fixmu phase traps the optimizer: CoE keeps
#' rescaling that phase's log_mu upward while the optimizer tries to drive it
#' to near-zero.  We therefore exclude extreme outliers and select among the
#' remaining phases.  If all phases are outliers (or only one phase exists)
#' the largest is used as a fallback.
#'
#' @param theta Full parameter vector (internal scale).
#' @param time Numeric vector of follow-up times.
#' @param status Numeric event indicator.
#' @param phases Named list of validated `hzr_phase` objects.
#' @param covariate_counts Named integer vector.
#' @param x_list Named list of per-phase design matrices.
#' @param weights Optional numeric vector of row weights (length n). Defaults to
#'   unit weights. Applied when summing per-phase cumhaz so that selection
#'   happens on the same scale as the (weighted) observed event count.
#' @param time_lower Optional numeric vector. On a status 0/1 row with
#'   0 < time_lower < time it is the counting-process entry (start) time, and
#'   phases are ranked by entry-time cumulative hazard `H(stop) - H(start)`,
#'   the scale on which events are conserved. Any other row has no entry
#'   (`H(start) = 0`); see `.hzr_multiphase_entry()`. `NULL` (the default)
#'   means no truncation.
#' @return Character: name of the phase to fix.
#' @keywords internal
.hzr_select_fixmu_phase <- function(theta, time, status,
                                     phases, covariate_counts, x_list,
                                     weights = NULL, time_lower = NULL) {
  decomp <- .hzr_multiphase_cumhaz(time, theta, phases,
                                     covariate_counts, x_list,
                                     per_phase = TRUE)
  # Left truncation (counting-process entry times): rank phases by the cumulative
  # hazard accrued over follow-up, H(stop) - H(start), the same scale on which
  # events are conserved. See `.hzr_conserve_events`.
  entry <- .hzr_multiphase_entry(time, status, time_lower)
  if (!is.null(entry)) {
    decomp_start <- .hzr_multiphase_cumhaz(entry, theta, phases,
                                            covariate_counts, x_list,
                                            per_phase = TRUE)
    for (nm in names(phases)) {
      decomp[[nm]] <- decomp[[nm]] - decomp_start[[nm]]
    }
  }
  if (is.null(weights)) weights <- rep(1, length(time))
  phase_sums <- vapply(names(phases), function(nm) {
    sum(weights * decomp[[nm]])
  }, numeric(1))

  # Exclude extreme outliers: a phase whose contribution exceeds 10x the
  # median is likely dominated by large shape-parameter values at the starting
  # theta rather than reflecting the true relative importance of the phase.
  # Fixing such a phase traps the optimizer when the true MLE has that phase
  # near zero.  Among the remaining (non-outlier) phases, pick the largest.
  if (length(phase_sums) > 1L) {
    finite_sums <- phase_sums[is.finite(phase_sums)]
    if (length(finite_sums) >= 1L) {
      med <- stats::median(finite_sums, na.rm = TRUE)
      if (is.finite(med) && med > 0) {
        non_outlier <- phase_sums[is.finite(phase_sums) & phase_sums <= 10 * med]
        if (length(non_outlier) >= 1L) {
          return(names(which.max(non_outlier)))
        }
      }
    }
  }

  selected <- names(which.max(phase_sums))
  if (length(selected) != 1L) {
    # Every phase sum is NaN.  Under left truncation an infeasible shape makes
    # both H(stop) and H(start) infinite for every phase, so each difference is
    # Inf - Inf; which.max() then answers integer(0) and this used to return
    # NULL -- a silently-empty result that the caller turned into "attempt to
    # select less than one element".  There is nothing to rank, so name a phase
    # and let the optimizer report the infeasibility, which it does per start.
    return(names(phases)[1L])
  }
  selected
}


#' Counting-process entry times for the multiphase path
#'
#' The single place the multiphase likelihood, gradient, Hessian and
#' Conservation of Events decide which rows have an entry time. On a status 0
#' or 1 row, `time_lower` is the entry time only when
#' `0 < time_lower < time`. `time_lower == time` means no entry: that is the
#' mixed-interval layout, where exact and right-censored rows carry
#' `time_lower = time` and only status-2 rows carry a real interval lower
#' bound. On status -1 and 2 rows `time_lower` is a censoring bound, never an
#' entry. This is the rule `dist = "weibull"` applies (issue #253).
#'
#' @param time Numeric vector of follow-up times.
#' @param status Numeric event indicator.
#' @param time_lower Optional numeric vector, or `NULL`.
#' @return `NULL` when `time_lower` is `NULL`; otherwise a numeric vector of
#'   length `length(time)` holding the entry time, `0` on rows without one.
#' @noRd
.hzr_multiphase_entry <- function(time, status, time_lower) {
  if (is.null(time_lower)) return(NULL)
  entry <- rep(0, length(time))
  idx <- status %in% c(0L, 1L) & time_lower < time
  entry[idx] <- time_lower[idx]
  entry
}


#' Zero a per-row quantity at time exactly 0
#'
#' A cumulative hazard is 0 at time 0 by definition, and so are its
#' derivatives. The decomposition clamps a time of 0 to
#' `.Machine$double.xmin` and evaluates there, which is 0 to working precision
#' for an ordinary shape but not for an extreme one: with `nu` near 50, G
#' depends on t only through t^(1/nu), and G(double.xmin) is about 0.16
#' (#753). Every row without an entry is evaluated at 0, so that value was
#' subtracted from the log-likelihood, the gradient and the conserved sum.
#'
#' @param x A numeric vector the length of `at`, or a list of them; other
#'   elements (a scalar, `NULL`) are returned unchanged.
#' @param at Logical vector, `TRUE` where the time is exactly 0. An `NA`
#'   (a missing time) is left alone, so the missing value reaches the data
#'   checks downstream instead of failing here.
#' @return `x` with the rows in `at` set to 0.
#' @noRd
.hzr_zero_at_origin <- function(x, at) {
  at <- !is.na(at) & at
  if (is.null(x) || !any(at)) return(x)
  if (is.list(x)) {
    x[] <- lapply(x, .hzr_zero_at_origin, at = at)
    return(x)
  }
  if (is.numeric(x) && length(x) == length(at)) x[at] <- 0
  x
}


#' Times at which Conservation of Events evaluates each row
#'
#' C HAZARD (`setcoe_obs_loop.c`) counts an interval-censored row (`C3`) as
#' one weighted event and sums its cumulative hazard at the interval's upper
#' bound `TIME`; the lower bound `CTIME` does not enter the sum. On both
#' interfaces this package keeps that upper bound in `time_upper` for status
#' -1 and 2 rows, while `time` holds the lower bound. Exact and
#' right-censored rows are evaluated at `time` (#750).
#'
#' @param time Numeric vector of follow-up times.
#' @param status Numeric event indicator.
#' @param time_upper Optional numeric vector, or `NULL`.
#' @return A numeric vector the length of `time`.
#' @noRd
.hzr_coe_time <- function(time, status, time_upper) {
  if (is.null(time_upper)) return(time)
  bounded <- status %in% c(-1, 2)
  time[bounded] <- time_upper[bounded]
  time
}


#' Is a phase's time scale inside exp()'s range?
#'
#' `t_half` and `tau` are carried as `log_t_half` and `log_tau`, and an
#' optimizer step can take them past what `exp()` represents: the scale is
#' then `0` or `Inf`. At `t_half = 0` the decomposition refuses to evaluate,
#' which is the error #262 was filed for. The other cells disagreed among
#' themselves: the score could not be evaluated at a scale of `Inf`, where
#' the objective returned `-Inf` for `t_half` and, for `tau`, the finite
#' value of the phase switched off. All are now one infeasible point, to be
#' penalised like any other rather than raising or, at `tau = Inf`, being
#' optimized over a value the score cannot support (#262).
#'
#' @param pars A phase's unpacked parameters (`.hzr_unpack_phase_theta()`).
#' @param type The phase type.
#' @return A single logical.
#' @keywords internal
#' @noRd
.hzr_phase_scale_feasible <- function(pars, type) {
  log_scale <- switch(type, cdf = , hazard = pars$log_t_half,
                      g3 = pars$log_tau, NULL)
  if (is.null(log_scale)) return(TRUE)
  scale <- exp(log_scale)
  is.finite(scale) && scale > 0
}

#' Apply the Conservation of Events adjustment to one phase's log_mu
#'
#' Given the current theta vector, analytically solve the fixmu phase's
#' log_mu so that total predicted events = total observed events.
#'
#' This is called BEFORE each likelihood evaluation inside the optimizer,
#' matching the C HAZARD `CONSRV` entry point.
#'
#' @param theta Full parameter vector (internal scale).
#' @param fixmu_phase Character: name of the phase whose log_mu is solved.
#' @param fixmu_pos Integer: position of that log_mu in theta.
#' @param time Numeric vector of follow-up times.
#' @param status Numeric event indicator.
#' @param phases Named list of validated `hzr_phase` objects.
#' @param covariate_counts Named integer vector.
#' @param x_list Named list of per-phase design matrices.
#' @param total_events Numeric: sum of observed events (precomputed, weighted
#'   when `weights` is supplied).
#' @param weights Optional numeric vector of row weights (length n). Defaults to
#'   unit weights. Applied when summing per-phase cumhaz so Turner's adjustment
#'   is computed on the same scale as `total_events`.
#' @param time_lower Optional numeric vector. On a status 0/1 row with
#'   0 < time_lower < time it is the counting-process entry (start) time, and
#'   conservation is enforced on the entry-time scale
#'   (`Sum E = Sum [H(stop) - H(start)]`) by subtracting the entry-time
#'   cumulative hazard, matching the multiphase likelihood (and C HAZARD
#'   `setcoe` under `LCENSOR`/`STARTTME`). Any other row has no entry
#'   (`H(start) = 0`); see `.hzr_multiphase_entry()`. `NULL` (the default)
#'   means no truncation.
#' @param details `FALSE` (the default) returns the theta vector alone.
#'   `TRUE` returns `list(theta, solved)`, `solved` saying whether the log_mu
#'   was solved for, as against handed back unchanged because there was
#'   nothing to solve.
#' @return Updated theta vector with fixmu phase's log_mu adjusted, or the
#'   list described under `details`.
#' @keywords internal
.hzr_conserve_events <- function(theta, fixmu_phase, fixmu_pos,
                                  time, status,
                                  phases, covariate_counts, x_list,
                                  total_events, weights = NULL,
                                  time_lower = NULL, details = FALSE) {
  # `solved` is FALSE on every path that hands theta back untouched.
  done <- function(theta, solved) {
    if (details) list(theta = theta, solved = solved) else theta
  }
  # An infeasible time scale has no cumulative hazard to solve against; leave
  # theta for the likelihood, which penalises it (#262).
  theta_split <- .hzr_split_theta(theta, phases, covariate_counts)
  for (nm in names(phases)) {
    pars <- .hzr_unpack_phase_theta(theta_split[[nm]], phases[[nm]])
    if (!.hzr_phase_scale_feasible(pars, phases[[nm]]$type)) return(done(theta, FALSE))
  }

  # Compute per-phase cumulative hazard contributions
  decomp <- .hzr_multiphase_cumhaz(time, theta, phases,
                                     covariate_counts, x_list,
                                     per_phase = TRUE)

  # Left truncation: subtract the per-phase entry-time cumulative hazard so the
  # conserved quantity is H(stop) - H(start), the same constraint the score
  # equation for mu satisfies. Without this, CoE conserves Sum H(stop) and the
  # fixmu phase absorbs the spurious Sum H(start), biasing its intercept.
  entry <- .hzr_multiphase_entry(time, status, time_lower)
  if (!is.null(entry)) {
    decomp_start <- .hzr_multiphase_cumhaz(entry, theta, phases,
                                            covariate_counts, x_list,
                                            per_phase = TRUE)
    decomp$total <- decomp$total - decomp_start$total
    decomp[[fixmu_phase]] <- decomp[[fixmu_phase]] - decomp_start[[fixmu_phase]]
  }

  if (is.null(weights)) weights <- rep(1, length(time))

  # Total predicted events (weighted sum of cumhaz across all observations)
  sumcz <- sum(weights * decomp$total)

  # Weighted contribution from the fixmu phase alone
  sumcj <- sum(weights * decomp[[fixmu_phase]])

  if (sumcj <= 0 || !is.finite(sumcj)) return(done(theta, FALSE))

  # Discrepancy: how many events are unaccounted for
  devent <- total_events - sumcz

  # Events the fixmu phase should absorb
  jevent <- sumcj + devent

  if (jevent <= 0 || !is.finite(jevent)) return(done(theta, FALSE))

  # Multiplicative adjustment in log scale
  lfactor <- log(jevent / sumcj)

  if (!is.finite(lfactor)) return(done(theta, FALSE))

  theta[fixmu_pos] <- theta[fixmu_pos] + lfactor
  done(theta, TRUE)
}


# ============================================================================
# Interval-censored contribution
# ============================================================================

#' Stop on a data defect, as a classed condition (#407)
#'
#' The message is built exactly as `stop()` builds it, and carries the class
#' `hzr_data_error`, so a caller that absorbs numerical failures (the score
#' path's `tryCatch` sites) can let a data defect through instead of
#' reporting it as "information matrix could not be inverted".
#' @noRd
.hzr_stop_data <- function(...) {
  stop(errorCondition(.makeMessage(...), class = "hzr_data_error"))
}

#' Reject row types the SAS objective has no counterpart for
#'
#' `PROC HAZARD` has no left-censoring statement, so no SAS run corresponds to
#' a fit containing left-censored rows.  That is a data defect rather than
#' parameter infeasibility, so it stops rather than returning `-Inf`.
#'
#' Called from BOTH `.hzr_logl_multiphase()` and `.hzr_gradient_multiphase()`.
#' Guarding only the objective would leave the gradient computing happily for
#' data the objective refuses. The gradient is reachable on its own, for
#' instance from `.hzr_score_test()`, so the objective's refusal is not
#' guaranteed to come first.
#'
#' @param status Numeric event indicator.
#' @param objective Resolved objective, `"likelihood"` or `"sas"`.
#' @return `NULL`, invisibly; called for its side effect.
#' @keywords internal
.hzr_check_sas_status <- function(status, objective) {
  if (identical(objective, "sas") && any(status == -1)) {
    .hzr_stop_data("objective = \"sas\" does not support left-censored rows ",
         "(status == -1): PROC HAZARD has no left-censoring statement, so no ",
         "SAS run corresponds to the result.")
  }
  invisible(NULL)
}

#' Check the SAS objective's data preconditions at entry
#'
#' Both conditions `objective = "sas"` imposes (no left-censored rows, and a
#' positive width on every interval row) are pure functions of the data, so
#' they hold or fail identically at every start.  Evaluated inside the
#' objective they reach the user through `.hzr_optim_multiphase()`'s per-start
#' `tryCatch`, which frames them as "produced no usable fit from N starts" and
#' invites raising `n_starts`, a remedy that cannot work.  `hazard()` calls
#' this once, before any optimization, so a data defect is reported as one.
#'
#' This does **not** replace the guards inside the objective and the gradient.
#' Those remain because the gradient is reachable without `hazard()` (the
#' score test calls it directly), so entry validation is not guaranteed to
#' have run.  See `.hzr_check_sas_status()`.
#'
#' Bounds are normalised here exactly as `.hzr_logl_multiphase()` normalises
#' them, so the check cannot disagree with the objective about which rows are
#' offenders.  Indices are reported against the **data**, not against the
#' interval subset the inner guard sees.
#'
#' @param status Numeric event indicator.
#' @param time Event/censoring times.
#' @param time_lower,time_upper Optional censoring bounds; `NULL` means `time`.
#' @param objective Resolved objective, `"likelihood"` or `"sas"`.
#' @param row_ids Optional row numbers to report in place of positions: the
#'   rows as the caller gave them, when `hazard()` has dropped rows at time 0
#'   (#484). `NULL` reports positions.
#' @return `NULL`, invisibly; called for its side effect.
#' @keywords internal
.hzr_check_sas_data <- function(status, time, time_lower, time_upper,
                                objective, row_ids = NULL) {
  rows <- function(i) {
    i <- utils::head(i, 10L)
    paste(if (is.null(row_ids)) i else row_ids[i], collapse = ", ")
  }
  # Checked BEFORE the objective gate, because an NA status is a data defect
  # under every objective. Left inside the gate it reached the user through
  # the optimizer's per-start handler as "ended where the likelihood is not
  # defined", which is the framing #213 removed -- and which invites raising
  # `n_starts`, a remedy that cannot work on a pure function of the data.
  if (anyNA(status)) {
    .hzr_stop_data("'status' must be complete; ",
         sum(is.na(status)), " row(s) are NA, at index/indices ",
         rows(which(is.na(status))),
         if (sum(is.na(status)) > 10L) ", ..." else "", ".")
  }

  if (!identical(objective, "sas")) {
    return(invisible(NULL))
  }

  .hzr_check_sas_status(status, objective)

  idx_interval <- which(status == 2)
  if (length(idx_interval) > 0) {
    lower <- if (is.null(time_lower)) time else time_lower
    upper <- if (is.null(time_upper)) time else time_upper
    # A short bound indexes past its end as NA, which the check below would
    # report as "an NA bound" -- the wrong defect (#340). hazard() validates
    # lengths first, so only a direct call reaches this.
    # A NULL bound was filled from `time`, so name `time`, not an argument
    # the caller never passed (#394 review).
    for (b in list(list(if (is.null(time_lower)) "time" else "time_lower", lower),
                   list(if (is.null(time_upper)) "time" else "time_upper", upper))) {
      if (length(b[[2L]]) != length(status)) {
        .hzr_stop_data(b[[1L]], " has length ", length(b[[2L]]), ", but status has ",
             "length ", length(status), ".")
      }
    }
    # An NA bound makes the width comparison NA, which then stood in for the
    # row index in the message below (#232). Name it as its own defect.
    na_bound <- idx_interval[is.na(lower[idx_interval]) |
                               is.na(upper[idx_interval])]
    if (length(na_bound) > 0) {
      .hzr_stop_data("objective = \"sas\" requires both bounds on every ",
           "interval-censored row. ", length(na_bound), " of ",
           length(idx_interval), " interval row(s) have an NA bound, at ",
           "index/indices ", rows(na_bound),
           if (length(na_bound) > 10L) ", ..." else "", ".")
    }
    bad <- idx_interval[!(upper[idx_interval] > lower[idx_interval])]
    if (length(bad) > 0) {
      .hzr_stop_data("objective = \"sas\" requires upper > lower on every ",
           "interval-censored row; the interval-mean hazard divides by ",
           "(u - l). ", length(bad), " of ", length(idx_interval),
           " interval row(s) fail this, at index/indices ",
           rows(bad),
           if (length(bad) > 10L) ", ..." else "", ".")
    }
  }

  invisible(NULL)
}


#' Refuse event weights on rows with no separate event term
#'
#' `event_weights` (#840) multiply the log hazard of an exact event and, under
#' `objective = "sas"`, the interval-density term. A left-censored row's
#' `log(1 - exp(-H(u)))`, and an interval row's probability under `"likelihood"`,
#' have no such term, so there is nothing for the weight to multiply. The
#' internal guard behind `hazard()`'s own refusal: a direct internal caller
#' must not get the argument silently ignored.
#'
#' @param event_weights `NULL` or a numeric vector the length of `status`.
#' @param status Status codes.
#' @param objective `"likelihood"` or `"sas"`.
#' @return `NULL`, invisibly; stops otherwise.
#' @keywords internal
#' @noRd
.hzr_check_event_weights_rows <- function(event_weights, status, objective) {
  if (is.null(event_weights)) return(invisible(NULL))
  if (length(event_weights) != length(status)) {
    stop("'event_weights' has length ", length(event_weights), ", not ",
         length(status), ", the number of rows.", call. = FALSE)
  }
  if (any(status == -1, na.rm = TRUE)) {
    stop("'event_weights' cannot be used with left-censored rows: ",
         "log(1 - exp(-H(u))) has no separate event term to weight.",
         call. = FALSE)
  }
  if (objective == "likelihood" && any(status == 2, na.rm = TRUE)) {
    stop("'event_weights' with interval-censored rows need objective = ",
         "\"sas\": the interval probability has no separate event term.",
         call. = FALSE)
  }
  invisible(NULL)
}


#' The scale of the event weights
#'
#' A fit's log-likelihood scales with the event weights (#840): multiply them
#' all by k and the maximum moves only in `log_mu`, while the log-likelihood
#' and every change in it scale by about k. Tolerances set on the scale of
#' unit weights are multiplied by this, the case-weighted mean event weight
#' over the rows with an event term. A right-censored row's event weight has
#' no meaning, so it is not read. An event of weight 0 has no event term
#' either: its likelihood is a censored row's, so it is left out as one.
#'
#' @param event_weights `NULL` or a numeric vector the length of `status`.
#' @param status Status codes.
#' @param weights `NULL` or case weights.
#' @return A positive number; 1 without event weights.
#' @keywords internal
#' @noRd
.hzr_event_weight_scale <- function(event_weights, status, weights = NULL) {
  if (is.null(event_weights) || length(event_weights) != length(status)) {
    return(1)
  }
  w <- if (length(weights) == length(status)) weights else
    rep(1, length(status))
  ev <- status %in% c(1, 2) & w * event_weights > 0
  den <- sum(w[ev])
  s <- sum(w[ev] * event_weights[ev]) / den
  if (isTRUE(is.finite(s) && s > 0)) s else 1
}


#' Interval-censored log-likelihood contribution
#'
#' The single place the interval-censored contribution is written.  Both
#' `.hzr_logl_multiphase()` and the finite-difference closure inside
#' `.hzr_gradient_multiphase()` delegate here, so the optimizer cannot step by
#' the gradient of a different objective than the one it evaluates.
#'
#' Callers pass **only the interval rows**, already subset by `status == 2`,
#' so this helper never sees the status mask and cannot disagree with a
#' caller about which rows are intervals.
#'
#' @param cumhaz_lower Cumulative hazard at the interval lower bounds,
#'   \eqn{\Lambda(l)}.
#' @param cumhaz_upper Cumulative hazard at the interval upper bounds,
#'   \eqn{\Lambda(u)}.
#' @param lower Interval lower bounds. Used only by `objective = "sas"`.
#' @param upper Interval upper bounds. Used only by `objective = "sas"`.
#' @param weights Case weights. In a SAS parity run these are the ICENSOR
#'   variable, which is a weight (a death count in an aggregated study), not
#'   merely an indicator.
#' @param event_weights `NULL`, or event weights for these rows (#840): they
#'   multiply the interval-density term only, `log(dH / (u - l))`, and leave
#'   the exposure `-H(u)` weighted by `weights` alone, as PROC HAZARD's
#'   `WEIGHT` does. Only under `objective = "sas"`, where the two terms
#'   separate; `hazard()` refuses them with interval rows otherwise.
#' @param objective `"likelihood"` for the interval probability (the default,
#'   and the only statistically consistent form) or `"sas"` for the
#'   interval-mean-hazard density term `PROC HAZARD` accumulates. See
#'   `inst/dev/SAS-INTERVAL-OBJECTIVE-DESIGN.md`.
#' @return Scalar summed contribution; `-Inf` for infeasible parameters.
#' @keywords internal
.hzr_logl_interval <- function(cumhaz_lower, cumhaz_upper, lower, upper,
                               weights,
                               objective = c("likelihood", "sas"),
                               event_weights = NULL) {
  objective <- match.arg(objective)
  # hazard() refuses this combination; a caller that reaches it anyway must
  # not get the probability term with the event weights silently dropped.
  if (!is.null(event_weights) && objective == "likelihood") {
    stop("event_weights need objective = \"sas\" on interval-censored ",
         "rows: the interval probability has no separate event term.",
         call. = FALSE)
  }

  # Data-defect guard, deliberately BEFORE the delta_h guard below.  A row
  # with u <= l almost always also yields delta_h <= 0, so checking
  # feasibility first would return -Inf and silently swallow the defect --
  # the optimizer would walk away from a corrupt row instead of stopping on
  # it.  Order is load-bearing here.
  if (objective == "sas") {
    # which() drops an NA comparison, so an NA bound must be named here or
    # it passes this guard and becomes -Inf below, which the optimizer walks
    # away from; the entry check stops on the same row (#340).
    bad <- which(!(upper > lower) | is.na(upper) | is.na(lower))
    if (length(bad) > 0) {
      .hzr_stop_data("objective = \"sas\" requires upper > lower on every ",
           "interval-censored row; the interval-mean hazard divides by ",
           "(u - l). ", length(bad), " of ", length(upper),
           " interval row(s) fail this, at index/indices ",
           paste(utils::head(bad, 10L), collapse = ", "),
           if (length(bad) > 10L) ", ..." else "", ".")
    }
  }

  delta_h <- cumhaz_upper - cumhaz_lower
  # A row whose event weight is 0 has no density term, only exposure, so its
  # delta_h may round to 0 without making the parameters infeasible (#840).
  dens <- if (is.null(event_weights)) {
    rep(TRUE, length(delta_h))
  } else {
    weights * event_weights > 0
  }

  # Parameter infeasibility, NOT a data defect: -Inf is a value the optimizer
  # is expected to walk away from.  Contrast the stop() above.
  if (any(!is.finite(delta_h[dens])) || any(delta_h[dens] <= 0)) return(-Inf)

  if (objective == "likelihood") {
    # w * [ -Lambda(l) + log(1 - exp(-(Lambda(u) - Lambda(l)))) ]
    return(sum(weights * (-cumhaz_lower + hzr_log1mexp(delta_h))))
  }

  # ---------------------------------------------------------------------
  # objective == "sas" -- PROC HAZARD's interval-mean-hazard density term.
  #
  # SAS does not use the interval probability at all.  It uses the ordinary
  # event-density term with the *instantaneous* hazard replaced by the
  # *interval-mean* hazard over (l, u]:
  #
  #   d * log[ S(u) * (Lambda(u) - Lambda(l)) / (u - l) ]
  # = d * [ -Lambda(u) + log(delta_h) - log(u - l) ]
  #
  # `delta_h` is Lambda(u) - Lambda(l) and is already guaranteed finite and
  # strictly positive above, so log(delta_h) is safe.  Note the leading term
  # is -Lambda(u), NOT the -Lambda(l) the likelihood branch uses.
  #
  # Accumulated in log space rather than as log(S(u) * delta_h / (u - l)).
  # The two are algebraically identical, but S(u) = exp(-Lambda(u)) underflows
  # to exactly 0 once Lambda(u) > ~745, and log(0) would take the whole sum to
  # -Inf on a single high-cumulative-hazard row.  The additive form has no
  # such path and costs one fewer exp().
  if (is.null(event_weights)) {
    return(sum(weights * (-cumhaz_upper + log(delta_h) - log(upper - lower))))
  }
  # Event weights (#840): the density term carries weights * event_weights,
  # the exposure -H(u) carries weights only, as setlik.c does since
  # ehrlinger/hazard#57 and production HAZARD 4.3.0 always did.
  sum((weights * event_weights * (log(delta_h) - log(upper - lower)))[dens]) -
    sum(weights * cumhaz_upper)
}


# ============================================================================
# Log-likelihood
# ============================================================================

#' Log-likelihood for multiphase additive hazard model
#'
#' @param theta Full parameter vector (internal scale).
#' @param time Numeric vector of follow-up times (n).
#' @param status Numeric event indicator: 1 = event, 0 = right-censored,
#'   -1 = left-censored, 2 = interval-censored.
#' @param time_lower Optional numeric vector: the interval lower bound on
#'   status-2 rows, and the counting-process entry time on status 0/1 rows
#'   with `0 < time_lower < time`. `time_lower == time` on a status 0/1 row
#'   means no entry (the mixed-interval layout); see
#'   `.hzr_multiphase_entry()`.
#' @param time_upper Optional upper bounds for left/interval censoring.
#' @param x Design matrix (unused directly; kept for interface compatibility).
#' @param phases Named list of validated `hzr_phase` objects.
#' @param covariate_counts Named integer vector of per-phase covariate counts.
#' @param x_list Named list of per-phase design matrices.
#' @param objective Which interval-censored contribution to accumulate;
#'   see `.hzr_logl_interval()`. Exact-event, right-censored and left-censored
#'   rows are unaffected.
#' @param event_weights `NULL`, or a vector the length of `time` (#840):
#'   multiplied into the event terms only, `log h` on an exact event and the
#'   interval density under `objective = "sas"`, on top of `weights`. The
#'   cumulative hazard (exposure) stays weighted by `weights` alone. `NULL`
#'   leaves every term exactly as before.
#' @param return_gradient Logical (ignored; gradient via separate function).
#' @param return_hessian Logical (ignored).
#' @param ... Ignored.
#' @return Scalar log-likelihood. Returns -Inf for infeasible parameters.
#' @keywords internal
.hzr_logl_multiphase <- function(theta, time, status,
                                  time_lower = NULL, time_upper = NULL,
                                  x = NULL, weights = NULL,
                                  event_weights = NULL,
                                  phases, covariate_counts, x_list,
                                  objective = c("likelihood", "sas"),
                                  return_gradient = FALSE,
                                  return_hessian = FALSE, ...) {
  objective <- match.arg(objective)

  n <- length(time)
  if (is.null(weights)) weights <- rep(1, n)
  .hzr_check_event_weights_rows(event_weights, status, objective)

  .hzr_check_sas_status(status, objective)

  # Feasibility: check parameter constraints

  theta_split <- .hzr_split_theta(theta, phases, covariate_counts)
  for (nm in names(phases)) {
    pars <- .hzr_unpack_phase_theta(theta_split[[nm]], phases[[nm]])
    if (!.hzr_phase_scale_feasible(pars, phases[[nm]]$type)) return(-Inf)
    if (phases[[nm]]$type %in% c("cdf", "hazard")) {
      if (pars$m < 0 && pars$nu < 0) return(-Inf)
    }
    if (phases[[nm]]$type == "g3") {
      # G3 requires gamma > 0, alpha >= 0, eta > 0
      if (pars$gamma <= 0 || pars$eta <= 0 || pars$alpha < 0) return(-Inf)
    }
  }

  # Validate event times
  if (any(status == 1 & time <= 0)) return(-Inf)

  # Normalize censoring bounds
  lower <- if (is.null(time_lower)) time else time_lower
  upper <- if (is.null(time_upper)) time else time_upper

  # Cumulative hazard at event/censoring times
  cumhaz <- .hzr_multiphase_cumhaz(time, theta, phases, covariate_counts, x_list)
  if (any(!is.finite(cumhaz))) return(-Inf)

  # Counting-process entry-time cumulative hazard. The entry is `time_lower` on
  # a status 0/1 row with 0 < time_lower < time and 0 otherwise, so
  # time_lower = time (the mixed-interval layout) is no entry; see
  # `.hzr_multiphase_entry()`, issue #253. For status in {0, 1} the
  # contribution becomes H(stop) - H(start); for status -1 and 2 the entry is
  # 0 and this value is unused (those rows are handled separately below).
  entry <- .hzr_multiphase_entry(time, status, time_lower)
  if (is.null(entry)) {
    cumhaz_start <- rep(0, n)
  } else {
    cumhaz_start <- .hzr_multiphase_cumhaz(entry, theta, phases,
                                             covariate_counts, x_list)
    if (any(!is.finite(cumhaz_start))) return(-Inf)
  }

  # Instantaneous hazard at event times (only needed for exact events)
  idx_event <- status == 1

  logl <- 0

  # Exact events: w * [log h(stop) - (H(stop) - H(start))]
  if (any(idx_event)) {
    haz <- .hzr_multiphase_hazard(time, theta, phases, covariate_counts, x_list)
    # An event whose event weight is 0 has no log h term, only exposure, so
    # its hazard may underflow to 0 (#840).
    idx_dens <- if (is.null(event_weights)) {
      idx_event
    } else {
      idx_event & weights * event_weights > 0
    }
    if (any(!is.finite(haz[idx_dens])) || any(haz[idx_dens] <= 0)) return(-Inf)
    if (is.null(event_weights)) {
      logl <- logl + sum(weights[idx_event] *
                           (log(haz[idx_event]) -
                              (cumhaz[idx_event] - cumhaz_start[idx_event])))
    } else {
      # #840: the event weight multiplies log h only; the exposure keeps the
      # case weight, as PROC HAZARD's WEIGHT does.
      logl <- logl +
        sum(weights[idx_dens] * event_weights[idx_dens] *
              log(haz[idx_dens])) -
        sum(weights[idx_event] *
              (cumhaz[idx_event] - cumhaz_start[idx_event]))
    }
  }

  # Right-censored: w * [-(H(stop) - H(start))]
  idx_right <- status == 0
  if (any(idx_right)) {
    logl <- logl - sum(weights[idx_right] *
                         (cumhaz[idx_right] - cumhaz_start[idx_right]))
  }

  # Left-censored: w * [log(1 - exp(-H(u)))]
  idx_left <- status == -1
  if (any(idx_left)) {
    cumhaz_upper <- .hzr_multiphase_cumhaz(upper, theta, phases,
                                             covariate_counts, x_list)
    logl <- logl + sum(weights[idx_left] *
                         hzr_log1mexp(cumhaz_upper[idx_left]))
  }

  # Interval-censored: delegated to .hzr_logl_interval(), the single place
  # the contribution is written.  See its @param objective.
  idx_interval <- status == 2
  if (any(idx_interval)) {
    cumhaz_lower <- .hzr_multiphase_cumhaz(lower, theta, phases,
                                             covariate_counts, x_list)
    cumhaz_upper_iv <- .hzr_multiphase_cumhaz(upper, theta, phases,
                                                covariate_counts, x_list)
    logl <- logl + .hzr_logl_interval(
      cumhaz_lower = cumhaz_lower[idx_interval],
      cumhaz_upper = cumhaz_upper_iv[idx_interval],
      lower        = lower[idx_interval],
      upper        = upper[idx_interval],
      weights      = weights[idx_interval],
      objective    = objective,
      event_weights = event_weights[idx_interval]
    )
  }

  if (!is.finite(logl)) return(-Inf)

  logl
}


# ============================================================================
# Analytic gradient
# ============================================================================

#' Gradient of the multiphase log-likelihood
#'
#' Computes the score vector \eqn{d\ell / d\theta} using analytic chain-rule
#' formulas for `log_mu` and `beta` parameters, and finite-difference
#' derivatives (via `.hzr_phase_derivatives()`) for shape parameters
#' (`log_t_half`, `nu`, `m`): central, except that the `m` stencil stays on
#' the side of `m` near `m = 0`, where the phase family has a cusp.
#'
#' @inheritParams .hzr_logl_multiphase
#' @return Numeric vector of length `length(theta)`: the gradient.
#'   With `sanitize = TRUE` (the default) a component that cannot be evaluated
#'   is 0, and so is the whole vector at an infeasible point (guards the
#'   optimizer); with `sanitize = FALSE` those are `NA`.
#' @param sanitize Logical; `FALSE` returns `NA` where the default returns 0.
#'   Used by SAS/C's acceptance test, which must not read a zero it could not
#'   compute as a small gradient.
#' @param phase_cache `NULL`, or an environment: the per-phase quantities,
#'   which do not read `status`, are kept there by the first call and reused
#'   by a later one with the same `theta`, times, entry times, `phases`,
#'   `covariate_counts` and `x_list`. The Conservation of Events gradient
#'   passes one to its two score evaluations (#631).
#' @keywords internal
.hzr_gradient_multiphase <- function(theta, time, status,
                                      time_lower = NULL, time_upper = NULL,
                                      x = NULL, weights = NULL,
                                      event_weights = NULL,
                                      phases, covariate_counts, x_list,
                                      objective = c("likelihood", "sas"),
                                      sanitize = TRUE,
                                      phase_cache = NULL,
                                      ...) {
  objective <- match.arg(objective)
  # A gradient that cannot be evaluated is zeros for the optimizer, which
  # needs a finite vector to keep moving, and NA for anything that must not
  # read it as a measurement (the SAS acceptance test asks with sanitize =
  # FALSE).
  .hzr_check_sas_status(status, objective)
  n <- length(time)
  p <- length(theta)
  grad <- numeric(p)
  if (is.null(weights)) weights <- rep(1, n)
  .hzr_check_event_weights_rows(event_weights, status, objective)
  # The weight on an event's log h (#840); the exposure terms below keep
  # `weights`.
  w_event <- if (is.null(event_weights)) weights else weights * event_weights

  # Feasibility check
  theta_split <- .hzr_split_theta(theta, phases, covariate_counts)
  for (nm in names(phases)) {
    pars <- .hzr_unpack_phase_theta(theta_split[[nm]], phases[[nm]])
    if (!.hzr_phase_scale_feasible(pars, phases[[nm]]$type)) {
      return(if (sanitize) grad else grad * NA)
    }
    if (phases[[nm]]$type %in% c("cdf", "hazard")) {
      if (pars$m < 0 && pars$nu < 0) return(if (sanitize) grad else grad * NA)
    }
    if (phases[[nm]]$type == "g3") {
      if (pars$gamma <= 0 || pars$eta <= 0 || pars$alpha < 0) {
        return(if (sanitize) grad else grad * NA)
      }
    }
  }

  # Normalize censoring bounds
  lower <- if (is.null(time_lower)) time else time_lower
  upper <- if (is.null(time_upper)) time else time_upper

  # Observation type masks
  idx_event    <- which(status == 1)
  idx_right    <- which(status == 0)
  idx_left     <- which(status == -1)

  idx_interval <- which(status == 2)

  has_left     <- length(idx_left) > 0
  has_interval <- length(idx_interval) > 0

  # -- Per-phase quantities --------------------------------------------------
  # We need, for each phase j and each observation i:
  #   mu_j(x_i), Phi_j(t_i), phi_j(t_i), and shape derivatives of Phi and phi
  #
  # Then the per-observation gradient contributions are assembled from:
  #   H(t) = sum_j mu_j * Phi_j    (cumulative hazard)
  #   h(t) = sum_j mu_j * phi_j    (instantaneous hazard)

  # Pre-compute total H(t) and h(t) at observation times (and censoring bounds)
  H_t <- rep(0, n)      # total cumulative hazard at time[i]
  h_t <- rep(0, n)      # total instantaneous hazard at time[i]

  # Storage for per-phase intermediate quantities
  n_phases <- length(phases)
  phase_mu         <- vector("list", n_phases)  # mu_j(x_i) for each i
  phase_Phi        <- vector("list", n_phases)  # Phi_j(t_i) for each i
  phase_phi        <- vector("list", n_phases)  # phi_j(t_i) for each i
  phase_deriv      <- vector("list", n_phases)  # derivative list at time
  phase_Phi_start  <- vector("list", n_phases)  # Phi_j(start_i), if needed
  phase_deriv_start <- vector("list", n_phases) # derivative list at start
  # The start time must be defined EXACTLY as the log-likelihood defines it,
  # so it comes from the same helper, `.hzr_multiphase_entry()`: the entry is
  # `time_lower` on a status 0/1 row with 0 < time_lower < time, and 0
  # otherwise (issue #253). When the gradient and the likelihood disagreed on
  # which rows had an entry, the reported gradient pointed somewhere the
  # objective did not and the optimizer followed it out of the region where
  # the fit means anything (issue #136). The `> 0` test is only a skip:
  # H(0) = 0, so a zero entry contributes nothing, and it must match
  # `has_start` below or the term is weighted in while its derivative is left
  # at zero.
  entry <- .hzr_multiphase_entry(time, status, time_lower)
  need_start <- !is.null(entry) && any(entry > 0)
  start_vec <- if (need_start) entry else NULL

  # The per-phase quantities depend on theta, the times, the entry times and
  # the model (phases, covariate counts and designs), not on status. Under
  # Conservation of Events the gradient is evaluated twice at one theta, the
  # second time with every status 0 (#565), and the CoE wrapper passes one
  # `phase_cache` environment to both calls so the second reuses the first's
  # (#631). The key holds every input the loop reads and is compared with
  # identical(), so a call that differs in any of them is computed afresh.
  # The two CoE calls pass the same model objects, which identical() accepts
  # at once.
  cache_key <- list(theta = theta, time = time, start_vec = start_vec,
                    phases = phases, covariate_counts = covariate_counts,
                    x_list = x_list)
  cached <- !is.null(phase_cache) && identical(phase_cache$key, cache_key)
  if (cached) {
    phase_mu          <- phase_cache$phase_mu
    phase_Phi         <- phase_cache$phase_Phi
    phase_phi         <- phase_cache$phase_phi
    phase_deriv       <- phase_cache$phase_deriv
    phase_Phi_start   <- phase_cache$phase_Phi_start
    phase_deriv_start <- phase_cache$phase_deriv_start
    H_t               <- phase_cache$H_t
    h_t               <- phase_cache$h_t
  } else {
    for (j in seq_along(phases)) {
      nm <- names(phases)[j]
      pars <- .hzr_unpack_phase_theta(theta_split[[nm]], phases[[nm]])

      # mu_j(x_i) = exp(log_mu + x * beta)
      if (length(pars$beta) > 0 && !is.null(x_list[[nm]])) {
        eta_j <- pars$log_mu + as.numeric(x_list[[nm]] %*% pars$beta)
      } else {
        eta_j <- rep(pars$log_mu, n)
      }
      mu_j <- exp(eta_j)
      phase_mu[[j]] <- mu_j

      # Phi_j, phi_j, and shape derivatives at observation time
      if (phases[[nm]]$type == "constant") {
        phase_Phi[[j]] <- time
        phase_phi[[j]] <- rep(1, n)
        phase_deriv[[j]] <- NULL  # no shape params for constant
      } else if (phases[[nm]]$type == "g3") {
        tau_j <- exp(pars$log_tau)
        d3 <- hzr_decompos_g3(time, tau = tau_j, gamma = pars$gamma,
                                alpha = pars$alpha, eta = pars$eta)
        phase_Phi[[j]] <- d3$G3
        phase_phi[[j]] <- d3$g3
        # G3 shape derivatives via finite differences (for now)
        phase_deriv[[j]] <- .hzr_g3_phase_derivatives(
          time, tau = tau_j, gamma = pars$gamma,
          alpha = pars$alpha, eta = pars$eta)
      } else {
        t_half_j <- exp(pars$log_t_half)
        pd <- .hzr_phase_derivatives(time, t_half = t_half_j, nu = pars$nu,
                                      m = pars$m, type = phases[[nm]]$type)
        phase_Phi[[j]]   <- pd$Phi
        phase_phi[[j]]   <- pd$phi
        phase_deriv[[j]] <- pd
      }

      # Matching quantities at start_vec -- only Phi_j and its shape
      # derivatives matter for the H(start) gradient contribution.
      if (need_start) {
        if (phases[[nm]]$type == "constant") {
          phase_Phi_start[[j]] <- start_vec
          phase_deriv_start[[j]] <- NULL
        } else if (phases[[nm]]$type == "g3") {
          tau_j <- exp(pars$log_tau)
          d3s <- hzr_decompos_g3(start_vec, tau = tau_j, gamma = pars$gamma,
                                   alpha = pars$alpha, eta = pars$eta)
          # A row without an entry starts at 0, where H and its derivatives
          # are 0 (#753), as in .hzr_multiphase_cumhaz().
          phase_Phi_start[[j]] <- .hzr_zero_at_origin(d3s$G3, start_vec == 0)
          phase_deriv_start[[j]] <- .hzr_zero_at_origin(
            .hzr_g3_phase_derivatives(
              start_vec, tau = tau_j, gamma = pars$gamma,
              alpha = pars$alpha, eta = pars$eta),
            start_vec == 0)
        } else {
          t_half_j <- exp(pars$log_t_half)
          pds <- .hzr_zero_at_origin(
            .hzr_phase_derivatives(start_vec, t_half = t_half_j,
                                   nu = pars$nu, m = pars$m,
                                   type = phases[[nm]]$type),
            start_vec == 0)
          phase_Phi_start[[j]]   <- pds$Phi
          phase_deriv_start[[j]] <- pds
        }
      }

      H_t <- H_t + mu_j * phase_Phi[[j]]
      h_t <- h_t + mu_j * phase_phi[[j]]
    }
    if (!is.null(phase_cache)) {
      phase_cache$key               <- cache_key
      phase_cache$phase_mu          <- phase_mu
      phase_cache$phase_Phi         <- phase_Phi
      phase_cache$phase_phi         <- phase_phi
      phase_cache$phase_deriv       <- phase_deriv
      phase_cache$phase_Phi_start   <- phase_Phi_start
      phase_cache$phase_deriv_start <- phase_deriv_start
      phase_cache$H_t               <- H_t
      phase_cache$h_t               <- h_t
    }
  }

  # Guard: if total hazard or cumhaz is non-finite, return zero gradient
  if (any(!is.finite(H_t)) || any(!is.finite(h_t))) {
    return(if (sanitize) grad else grad * NA)
  }

  # -- Per-observation weight vectors ----------------------------------------
  # dLogl/dH(t_i) depends on observation type:
  #   event:         d/dH [ log h(t) - H(t) ] = -1        (H part)
  #   right-cens:    d/dH [ -H(t) ]            = -1
  #   left-cens:     d/dH [ log(1-exp(-H(u))) ] = exp(-H) / (1 - exp(-H))
  #   interval-cens: more complex (handled separately)
  #
  # For events, there's also the d/d[theta] of log h(t):
  #   d(log h) / d(theta_j) = (1/h) * dh/d(theta_j)

  # Weight for the cumulative hazard part at `time[i]`: w_H_i = dLogl/dH(t_i),
  # scaled by Fisher weights so the score matches the weighted log-likelihood.
  w_H <- numeric(n)
  w_H[idx_event] <- -weights[idx_event]
  w_H[idx_right] <- -weights[idx_right]

  if (has_left) {
    H_upper <- .hzr_multiphase_cumhaz(upper, theta, phases, covariate_counts,
                                       x_list)
    # d/dH log(1 - exp(-H)) = exp(-H) / (1 - exp(-H))
    exp_neg_H_u <- exp(-H_upper[idx_left])
    one_minus   <- pmax(1 - exp_neg_H_u, .Machine$double.xmin)
    w_H[idx_left] <- weights[idx_left] * (exp_neg_H_u / one_minus)
    # Left-censored uses H(upper), not H(time), so we handle below
  }

  # H(start) contribution for counting-process rows (status in {0, 1}).
  # Per-row contribution is `+H(start_i)` inside the log-likelihood, so
  # the derivative w.r.t. theta picks up `+weights_i * dH(start)/dtheta`.
  has_start <- need_start
  w_H_start <- numeric(n)
  if (has_start) {
    w_H_start[idx_event] <- weights[idx_event]
    w_H_start[idx_right] <- weights[idx_right]
  }

  # Weight for the instantaneous hazard part (events only): w_i / h(t_i).
  # This multiplies dh/d(theta_j). An event whose event weight is 0 has no
  # such part, as in the likelihood (#840).
  idx_dens <- if (is.null(event_weights)) {
    idx_event
  } else {
    idx_event[w_event[idx_event] > 0]
  }
  inv_h <- numeric(n)
  if (length(idx_dens) > 0) {
    h_event <- h_t[idx_dens]
    h_event <- pmax(h_event, .Machine$double.xmin)
    inv_h[idx_dens] <- w_event[idx_dens] / h_event
  }

  # -- Assemble gradient per phase -------------------------------------------
  pos <- 1L  # position in the full theta vector

  for (j in seq_along(phases)) {
    nm <- names(phases)[j]
    pars <- .hzr_unpack_phase_theta(theta_split[[nm]], phases[[nm]])
    mu_j  <- phase_mu[[j]]
    Phi_j <- phase_Phi[[j]]
    phi_j <- phase_phi[[j]]
    Phi_j_start <- phase_Phi_start[[j]]  # NULL when need_start = FALSE

    # -- d(logl) / d(log_mu_j) ------------------------------------------
    # From H part: w_H_i * dH/d(log_mu) = w_H_i * mu_j * Phi_j
    # From h part (events): inv_h_i * dh/d(log_mu) = inv_h_i * mu_j * phi_j
    dlogl_dlog_mu <- sum(w_H * mu_j * Phi_j) +
                     sum(inv_h[idx_dens] * mu_j[idx_dens] * phi_j[idx_dens])

    # Counting-process entry-time contribution: +H(start) inside the LL,
    # so its derivative picks up +w_H_start * dH(start)/d(log_mu).
    if (need_start) {
      dlogl_dlog_mu <- dlogl_dlog_mu +
        sum(w_H_start * mu_j * Phi_j_start)
    }

    # Left-censored: uses H(upper), need separate Phi_j evaluation there
    if (has_left) {
      if (phases[[nm]]$type == "constant") {
        Phi_j_upper <- upper[idx_left]
      } else if (phases[[nm]]$type == "g3") {
        tau_j <- exp(pars$log_tau)
        d3_upper <- hzr_decompos_g3(upper[idx_left], tau = tau_j,
                                      gamma = pars$gamma, alpha = pars$alpha,
                                      eta = pars$eta)
        Phi_j_upper <- d3_upper$G3
      } else {
        t_half_j <- exp(pars$log_t_half)
        Phi_j_upper <- hzr_phase_cumhaz(upper[idx_left], t_half = t_half_j,
                                          nu = pars$nu, m = pars$m,
                                          type = phases[[nm]]$type)
      }
      dlogl_dlog_mu <- dlogl_dlog_mu +
        sum(w_H[idx_left] * mu_j[idx_left] * Phi_j_upper)
      # Subtract the w_H * mu * Phi at time[i] that we already added above
      # (for left-censored, the H contribution is at upper, not time)
      dlogl_dlog_mu <- dlogl_dlog_mu -
        sum(w_H[idx_left] * mu_j[idx_left] * Phi_j[idx_left])
    }

    # Interval-censored: use numerical fallback for these observations
    # (handled at end of loop via finite-difference correction)

    grad[pos] <- dlogl_dlog_mu
    pos <- pos + 1L

    # -- Shape parameters (non-constant phases only) ---------------------
    if (phases[[nm]]$type %in% c("cdf", "hazard")) {
      pd <- phase_deriv[[j]]

      # Compute shape derivatives at upper[idx_left] for left-censoring
      pd_upper <- NULL
      if (has_left) {
        t_half_j <- exp(pars$log_t_half)
        pd_upper <- .hzr_phase_derivatives(upper[idx_left],
          t_half = t_half_j, nu = pars$nu, m = pars$m,
          type = phases[[nm]]$type)
      }

      pd_start <- if (need_start) phase_deriv_start[[j]] else NULL

      # For each shape param s in {log_t_half, nu, m}:
      shape_derivs <- list(
        list(dPhi = pd$dPhi_dlog_thalf, dphi = pd$dphi_dlog_thalf,
             dPhi_upper = if (!is.null(pd_upper)) pd_upper$dPhi_dlog_thalf,
             dPhi_start = if (!is.null(pd_start)) pd_start$dPhi_dlog_thalf),
        list(dPhi = pd$dPhi_dnu,        dphi = pd$dphi_dnu,
             dPhi_upper = if (!is.null(pd_upper)) pd_upper$dPhi_dnu,
             dPhi_start = if (!is.null(pd_start)) pd_start$dPhi_dnu),
        list(dPhi = pd$dPhi_dm,         dphi = pd$dphi_dm,
             dPhi_upper = if (!is.null(pd_upper)) pd_upper$dPhi_dm,
             dPhi_start = if (!is.null(pd_start)) pd_start$dPhi_dm)
      )

      for (s in seq_along(shape_derivs)) {
        dPhi_ds <- shape_derivs[[s]]$dPhi
        dphi_ds <- shape_derivs[[s]]$dphi

        dlogl_ds <- sum(w_H * mu_j * dPhi_ds) +
                    sum(inv_h[idx_dens] * mu_j[idx_dens] * dphi_ds[idx_dens])

        # Counting-process start contribution: +w_H_start * mu * dPhi(start)
        if (need_start && !is.null(shape_derivs[[s]]$dPhi_start)) {
          dlogl_ds <- dlogl_ds +
            sum(w_H_start * mu_j * shape_derivs[[s]]$dPhi_start)
        }

        # Left-censoring correction: swap dPhi at time for dPhi at upper
        if (has_left && !is.null(shape_derivs[[s]]$dPhi_upper)) {
          dlogl_ds <- dlogl_ds +
            sum(w_H[idx_left] * mu_j[idx_left] * shape_derivs[[s]]$dPhi_upper) -
            sum(w_H[idx_left] * mu_j[idx_left] * dPhi_ds[idx_left])
        }

        grad[pos] <- dlogl_ds
        pos <- pos + 1L
      }
    } else if (phases[[nm]]$type == "g3") {
      pd <- phase_deriv[[j]]

      # Compute shape derivatives at upper[idx_left] for left-censoring
      pd_upper <- NULL
      if (has_left) {
        tau_j <- exp(pars$log_tau)
        pd_upper <- .hzr_g3_phase_derivatives(upper[idx_left],
          tau = tau_j, gamma = pars$gamma,
          alpha = pars$alpha, eta = pars$eta)
      }

      pd_start <- if (need_start) phase_deriv_start[[j]] else NULL

      # For each shape param s in {log_tau, gamma, alpha, eta}:
      shape_derivs <- list(
        list(dPhi = pd$dPhi_dlog_tau, dphi = pd$dphi_dlog_tau,
             dPhi_upper = if (!is.null(pd_upper)) pd_upper$dPhi_dlog_tau,
             dPhi_start = if (!is.null(pd_start)) pd_start$dPhi_dlog_tau),
        list(dPhi = pd$dPhi_dgamma,   dphi = pd$dphi_dgamma,
             dPhi_upper = if (!is.null(pd_upper)) pd_upper$dPhi_dgamma,
             dPhi_start = if (!is.null(pd_start)) pd_start$dPhi_dgamma),
        list(dPhi = pd$dPhi_dalpha,   dphi = pd$dphi_dalpha,
             dPhi_upper = if (!is.null(pd_upper)) pd_upper$dPhi_dalpha,
             dPhi_start = if (!is.null(pd_start)) pd_start$dPhi_dalpha),
        list(dPhi = pd$dPhi_deta,     dphi = pd$dphi_deta,
             dPhi_upper = if (!is.null(pd_upper)) pd_upper$dPhi_deta,
             dPhi_start = if (!is.null(pd_start)) pd_start$dPhi_deta)
      )

      for (s in seq_along(shape_derivs)) {
        dPhi_ds <- shape_derivs[[s]]$dPhi
        dphi_ds <- shape_derivs[[s]]$dphi

        dlogl_ds <- sum(w_H * mu_j * dPhi_ds) +
                    sum(inv_h[idx_dens] * mu_j[idx_dens] * dphi_ds[idx_dens])

        # Counting-process start contribution
        if (need_start && !is.null(shape_derivs[[s]]$dPhi_start)) {
          dlogl_ds <- dlogl_ds +
            sum(w_H_start * mu_j * shape_derivs[[s]]$dPhi_start)
        }

        # Left-censoring correction: swap dPhi at time for dPhi at upper
        if (has_left && !is.null(shape_derivs[[s]]$dPhi_upper)) {
          dlogl_ds <- dlogl_ds +
            sum(w_H[idx_left] * mu_j[idx_left] * shape_derivs[[s]]$dPhi_upper) -
            sum(w_H[idx_left] * mu_j[idx_left] * dPhi_ds[idx_left])
        }

        grad[pos] <- dlogl_ds
        pos <- pos + 1L
      }
    }

    # -- Covariate coefficients beta_jk ----------------------------------
    # dH/d(beta_jk) = x_ik * mu_j_i * Phi_j_i
    # dh/d(beta_jk) = x_ik * mu_j_i * phi_j_i
    if (length(pars$beta) > 0 && !is.null(x_list[[nm]])) {
      x_j <- x_list[[nm]]
      for (k in seq_along(pars$beta)) {
        x_k <- x_j[, k]
        dlogl_dbeta <- sum(w_H * x_k * mu_j * Phi_j) +
                       sum(inv_h[idx_dens] * x_k[idx_dens] *
                           mu_j[idx_dens] * phi_j[idx_dens])

        # Counting-process start contribution: +w_H_start * x_k * mu_j * Phi_start
        if (need_start) {
          dlogl_dbeta <- dlogl_dbeta +
            sum(w_H_start * x_k * mu_j * Phi_j_start)
        }

        if (has_left) {
          dlogl_dbeta <- dlogl_dbeta +
            sum(w_H[idx_left] * x_k[idx_left] *
                mu_j[idx_left] * Phi_j_upper) -
            sum(w_H[idx_left] * x_k[idx_left] *
                mu_j[idx_left] * Phi_j[idx_left])
        }

        grad[pos] <- dlogl_dbeta
        pos <- pos + 1L
      }
    } else {
      pos <- pos + covariate_counts[[nm]]
    }
  }

  # -- Interval-censored fallback: add correction via finite difference ---
  # Interval-censored observations are uncommon; their gradient contribution
  # is added via one-sided numerical difference on the weighted
  # log-likelihood of just those observations.
  if (has_interval) {
    w_iv <- weights[idx_interval]
    logl_iv <- function(th) {
      cumhaz_l <- .hzr_multiphase_cumhaz(lower, th, phases, covariate_counts,
                                          x_list)
      cumhaz_u <- .hzr_multiphase_cumhaz(upper, th, phases, covariate_counts,
                                          x_list)
      .hzr_logl_interval(
        cumhaz_lower = cumhaz_l[idx_interval],
        cumhaz_upper = cumhaz_u[idx_interval],
        lower        = lower[idx_interval],
        upper        = upper[idx_interval],
        weights      = w_iv,
        objective    = objective,
        event_weights = event_weights[idx_interval]
      )
    }
    eps_rel <- sqrt(.Machine$double.eps)
    ll0_iv <- logl_iv(theta)
    for (i in seq_len(p)) {
      h_i <- eps_rel * max(abs(theta[i]), 1)
      theta_p <- theta
      theta_p[i] <- theta_p[i] + h_i
      grad[i] <- grad[i] + (logl_iv(theta_p) - ll0_iv) / h_i
    }
  }

  # Non-finite entries: 0 for the optimizer; NA for the acceptance test, which
  # must report a component it could not evaluate, not a NaN or an Inf.
  grad[!is.finite(grad)] <- if (sanitize) 0 else NA_real_

  grad
}


# ============================================================================
# Phase identifiability
# ============================================================================

#' Diagnose phases that have effectively left the model
#'
#' Two distinct failure modes, with different consequences, both silent:
#'
#' \describe{
#'   \item{`"absent"`}{The phase contributes essentially none of
#'     \eqn{\Lambda} at any observed time; it has not started by the end of
#'     follow-up. Its `mu` **and** its shape are unidentified.}
#'   \item{`"saturated"`}{The phase's \eqn{\Phi} is effectively constant across
#'     the observed times: a `cdf` phase whose half-life is far shorter than
#'     the first observation has already finished. It then contributes
#'     \eqn{\mu \cdot \Phi \approx \mu}, a constant offset, so **`mu` stays
#'     well identified** while the shape parameters (`t_half`, `nu`, `m`) go
#'     exactly flat: the likelihood is unchanged whether they are pinned or
#'     fitted.}
#' }
#'
#' Share is taken of \eqn{\Lambda}, not of \eqn{h}, because every row type's
#' contribution runs through \eqn{\Lambda(t)}. A phase can supply almost none
#' of the instantaneous hazard late in follow-up and still be perfectly well
#' identified through the offset it already contributed, which is why the
#' hazard is the wrong basis for this test.
#'
#' The **maximum** over times is the right summary rather than the mean: a
#' phase mattering only in the first week is identified, and a mean over long
#' follow-up would hide it.
#'
#' @inheritParams .hzr_logl_multiphase
#' @return `data.frame` with one row per phase: `share` (largest share of
#'   \eqn{\Lambda} at any observed time) and `variation` (relative range of the
#'   phase's contribution across observed times, `NA` when the phase carries
#'   covariates; `mu` then varies by row and the two sources of variation
#'   cannot be separated from the contribution alone).
#'
#'   The shape is the same whatever happens: if no observed time carries a
#'   usable total, both columns are `NA` rather than the frame being `NULL`.
#'   `fit$phase_share` is then one type for a caller to handle rather than two,
#'   and "could not be measured" stays distinct from "measured as zero".
#' @keywords internal
.hzr_phase_shares <- function(theta, time, phases, covariate_counts, x_list) {
  contrib <- .hzr_multiphase_cumhaz(time, theta, phases, covariate_counts,
                                    x_list, per_phase = TRUE)
  total <- contrib$total
  ok <- is.finite(total) & total > 0
  nms <- names(phases)
  if (!any(ok)) {
    return(data.frame(phase = nms, share = NA_real_, variation = NA_real_,
                      row.names = NULL, stringsAsFactors = FALSE))
  }

  share <- vapply(nms, function(nm) {
    ci <- contrib[[nm]]
    if (is.null(ci) || !any(is.finite(ci[ok]))) return(NA_real_)
    max(ci[ok] / total[ok], na.rm = TRUE)
  }, numeric(1))

  variation <- vapply(nms, function(nm) {
    # With covariates, mu_j differs by row, so the spread of the contribution
    # mixes covariate variation with the shape's. Only report where mu is a
    # single number and the spread is the shape's alone.
    if (covariate_counts[[nm]] > 0) return(NA_real_)
    ci <- contrib[[nm]][ok]
    ci <- ci[is.finite(ci)]
    if (!length(ci)) return(NA_real_)
    mx <- max(abs(ci))
    if (mx == 0) return(0)
    (max(ci) - min(ci)) / mx
  }, numeric(1))

  out <- data.frame(phase = nms, share = share, variation = variation,
                    row.names = NULL, stringsAsFactors = FALSE)
  # The same relative-range measure, applied to the times themselves and over
  # the same rows. `variation` being degenerate does not say the TIMES are:
  # a saturated phase is flat across times that are perfectly well spread.
  # Only this can tell those apart. Read and removed by the caller, so it does
  # not travel out on fit$phase_share.
  tt <- time[ok]
  mxt <- max(abs(tt))
  attr(out, "time_variation") <- if (mxt == 0) 0 else (max(tt) - min(tt)) / mxt
  # The distinct measured times, so the caller can ask whether `other_times`
  # add an evaluation point rather than merely restating these.
  attr(out, "time_unique") <- unique(tt)
  out
}

#' Warn when a phase has effectively left the model
#'
#' Warns rather than stops: the fit is arithmetically fine and the other
#' phases' estimates are usable. It is the unidentified parameters that must
#' not be read as estimates, and which ones those are differs by mode, so
#' the message says which.
#'
#' Three conditions, not two. `absent` and `saturated` are per-phase. The
#' third is a property of the **times**: when their own relative range falls
#' below `tol` they separate no phase from any other, and the per-phase
#' messages would name a cause that did not occur (#211). It is asked of the
#' times rather than inferred from the phases, because a saturated or absent
#' phase is flat across times that are perfectly well spread.
#'
#' `absent` is measured on `share`, which does not depend on how the times are
#' spread, so it is always reported. The flatness verdict is withheld when
#' `other_times` vary, since the measures here cannot see those.
#'
#' @inheritParams .hzr_logl_multiphase
#' @param tol Threshold for all three tests: the minimum share of
#'   \eqn{\Lambda} a phase must reach somewhere, and the minimum relative
#'   variation its contribution must show. Default 1e-8: far above double
#'   precision, and orders of magnitude below any real contribution, so it
#'   fires on dead phases rather than merely small ones.
#' @param other_times Further times the likelihood evaluates beyond `time`:
#'   counting-process entry times and interval bounds. The share and variation
#'   measures are taken over `time` alone, so when they are degenerate but
#'   these vary, the shapes still enter the likelihood and the measures are
#'   withheld rather than reported.
#' @return The share `data.frame`, invisibly; called for the warning.
#' @keywords internal
.hzr_check_phase_identifiability <- function(theta, time, phases,
                                             covariate_counts, x_list,
                                             tol = 1e-8,
                                             other_times = NULL) {
  # With one phase the share is 1 by construction; only the saturation test
  # means anything, and it still does.
  sh <- .hzr_phase_shares(theta, time, phases, covariate_counts, x_list)

  # Read and strip: this is a measure for the decision below, not part of the
  # frame a caller receives on fit$phase_share.
  time_var <- attr(sh, "time_variation")
  time_unique <- attr(sh, "time_unique")
  attr(sh, "time_variation") <- NULL
  attr(sh, "time_unique") <- NULL

  absent <- which(is.finite(sh$share) & sh$share < tol)
  measurable <- which(is.finite(sh$variation))
  flat_all <- which(is.finite(sh$variation) & sh$variation < tol)
  # A phase that is absent is trivially also flat; report it once, as absent,
  # which is the more informative of the two.
  flat <- setdiff(flat_all, absent)

  # Both halves are needed, and each was a separate wrong answer on its own.
  # The times must be degenerate -- asked of the TIMES, since a saturated or
  # absent phase is flat across times that are perfectly well spread. And no
  # phase may still vary across them: times bunched far from the origin have a
  # small relative range while a steep enough phase is fully identified there,
  # so the range alone would call an identified shape unidentified. Vacuously
  # true when nothing is measurable, which is the all-covariates case -- the
  # times are then the only evidence there is.
  degenerate <- isTRUE(time_var < tol) &&
    length(setdiff(measurable, flat_all)) == 0L

  # `other_times` are the further points the likelihood evaluates (entry times,
  # interval bounds). What matters is whether they add an evaluation point, not
  # how many values the pooled vector holds. Two exclusions carry that:
  #
  #   0            -- Lambda(0) is 0 for every phase type, so a zero entry time
  #                   is a no-op. `.hzr_parse_formula()` synthesises one for
  #                   every interval-censored row.
  #   the times    -- `time_upper` is synthesised as a copy of `time` on that
  #                   same path, and restating a point already measured adds
  #                   nothing.
  #
  # Count the functionals of theta the data can see, and compare against the
  # free parameters. With every exit tied, each row's contribution depends on
  # theta through Lambda(T) - Lambda(e) at each distinct entry e, plus h(T):
  # k added evaluation points give k + 1 functionals, and locally identifying
  # p free parameters needs k + 1 >= p. Below that a flat manifold passes
  # through every interior point and the shapes are not identified.
  #
  # Points that add nothing are excluded first: a zero entry contributes
  # Lambda(0) = 0, and a bound equal to an already-measured time restates it.
  # .hzr_parse_formula() synthesises both for every row under
  # Surv(type = "interval"), and counting them silenced #211's own input.
  #
  # This replaces two earlier guesses. `> 0L` silenced a constant entry time,
  # where two functionals face five parameters -- the evidence for it measured
  # sensitivity at fixed `mu`, not identification. `>= 2L` was off by a factor
  # of two for this package's default two-phase model, in the silent
  # direction. The count is derived rather than chosen, so it also gets the
  # small models right: a lone `constant` phase has p = 1, one functional
  # determines its `mu`, and nothing is warned about.
  n_free <- sum(.hzr_phase_free_mask(phases, covariate_counts))
  n_added <- length(setdiff(unique(other_times), c(0, time_unique)))
  identified <- (n_added + 1L) >= n_free

  if (length(absent) > 0) {
    warning(
      "Phase", if (length(absent) > 1L) "s " else " ",
      paste0("'", sh$phase[absent], "'", collapse = ", "),
      " contribute", if (length(absent) == 1L) "s" else "",
      " at most ", paste(format(sh$share[absent], digits = 3), collapse = ", "),
      " of the cumulative hazard at any observed time. Such a phase has not ",
      "started by the end of follow-up, so neither its 'mu' nor its shape is ",
      "identified: the fit converges and those parameters drift freely.",
      call. = FALSE)
  }
  # Flatness conclusions only. The absent test above is measured on `share`,
  # which does not depend on how the times are spread, so it is never withheld.
  if (degenerate) {
    if (!identified) {
      warning(
        "The times this fit is measured at span a relative range below ",
        format(tol, digits = 3),
        " and no phase's contribution varies across them, so they carry ",
        "nothing that separates one phase from another: only the total ",
        "cumulative hazard at those times is determined, plus the hazard ",
        "there if any row is an exact event",
        # Not every model HAS shapes -- naming them for a model of `constant`
        # phases is the wording defect #211 was filed about.
        if (any(.hzr_phase_has_shape(phases))) {
          ", so the phase shapes are not identified however the fit converges"
        } else {
          ", so the phases cannot be told apart however the fit converges"
        },
        ". Tied or near-tied observation times are the usual cause.",
        call. = FALSE)
    }
    # else: entry times or interval bounds vary, so the shapes do enter the
    # likelihood and this verdict, taken over `time` alone, cannot see it.
  } else if (length(flat) > 0) {
    # A phase with no shape parameters cannot have shape parameters go flat, so
    # the message below is never true of it -- the wording defect in #211. This
    # asks whether they EXIST, not whether they are free: for a phase whose
    # shapes are pinned the message is true, and is usually why they were
    # pinned. A constant phase's relative range tracks the times' own closely
    # but not exactly, so it can land on the other side of `tol`; the filter is
    # not dead code.
    saturated <- flat[.hzr_phase_has_shape(phases[sh$phase[flat]])]
    if (length(saturated) > 0) {
      warning(
        "Phase", if (length(saturated) > 1L) "s " else " ",
        paste0("'", sh$phase[saturated], "'", collapse = ", "),
        if (length(saturated) == 1L) " has" else " have",
        " a contribution that is constant across the observed times ",
        "(relative variation ",
        paste(format(sh$variation[saturated], digits = 3), collapse = ", "),
        "). The phase has already finished before the first observation, so ",
        "it acts as a constant offset: 'mu' remains identified but the shape ",
        "parameters do not",
        # The likelihood also evaluates the phase at entry times and interval
        # bounds, where a phase flat across the observed times can still be
        # climbing. Claiming the likelihood is unchanged is then false -- by
        # 103 log-likelihood units on one interval-censored fit (#228) -- so
        # say what was measured and point at the rest.
        if (n_added > 0L) {
          paste0(
            ", at least not by those times. This fit also evaluates the ",
            "phase at ", n_added,
            " further time", if (n_added == 1L) "" else "s",
            " (counting-process entry times or interval bounds), which this ",
            "measure does not cover: the shapes may still be identified ",
            "there, so check before treating them as unidentified"
          )
        } else {
          paste0(
            ", and the likelihood is unchanged whether they are pinned or ",
            "fitted"
          )
        },
        ". A 'cdf' phase whose half-life is far shorter than ",
        "the first observed time is the usual cause.",
        call. = FALSE)
    }
  }

  invisible(sh)
}


# ============================================================================
# Optimizer
# ============================================================================

#' Normal deviates from a private Mersenne Twister
#'
#' Reproduces `set.seed(seed); rnorm(n)` under R's default `RNGkind()`, bit for
#' bit, without touching `.Random.seed`.  Written out rather than called because
#' calling it means writing to the global environment, and changing the numbers
#' would change which optimum existing multiphase fits reach.  The 32-bit words
#' are held in doubles: every product stays below 2^53, so the arithmetic is
#' exact.
#'
#' The generator is that of Matsumoto and Nishimura (1998).  The seeding, the
#' zero-word substitution and the inversion are derived from R's own
#' `src/main/RNG.c` and `src/nmath/snorm.c`, and a test pins them against
#' `set.seed()` and `rnorm()`.  See
#' `system.file("COPYRIGHTS", package = "TemporalHazard")`.
#'
#' @references Matsumoto M, Nishimura T (1998). Mersenne Twister: a
#'   623-dimensionally equidistributed uniform pseudo-random number generator.
#'   *ACM Transactions on Modeling and Computer Simulation*, 8(1), 3-30.
#'   \doi{10.1145/272991.272995}
#'
#' @param seed Single whole number within integer range.
#' @param n Number of deviates.
#' @return Numeric vector of length `n`.
#' @keywords internal
.hzr_mt_normal <- function(seed, n) {
  # Derived from R's src/main/RNG.c:
  #   Copyright (C) 1997--2026  The R Core Team
  #   Copyright (C) 1995, 1996  Robert Gentleman and Ross Ihaka
  # and src/nmath/snorm.c:
  #   Copyright (C) 2000-2025 The R Core Team
  #   Copyright (C) 1998   Ross Ihaka
  # The Mersenne Twister part of RNG.c is:
  #   Copyright (C) 1997, 1999 Makoto Matsumoto and Takuji Nishimura.
  # GPL (>= 2), as is this package.  See inst/COPYRIGHTS.
  word <- 2^32
  half <- 2^16
  xor32 <- function(a, b) {
    bitwXor(a %/% half, b %/% half) * half + bitwXor(a %% half, b %% half)
  }
  and32 <- function(a, b) {
    bitwAnd(a %/% half, b %/% half) * half + bitwAnd(a %% half, b %% half)
  }

  # set.seed(): 50 scrambling rounds, then one word per slot of the state.
  # The first slot holds the position, which is reset, so its word is discarded.
  s <- as.double(seed) %% word
  for (j in seq_len(51L)) s <- (69069 * s + 1) %% word
  state <- numeric(624L)
  for (j in seq_len(624L)) {
    s <- (69069 * s + 1) %% word
    state[j] <- s
  }

  # Two uniforms per deviate, as rnorm()'s inversion takes them.
  u <- numeric(2 * n)
  pos <- 625L
  for (k in seq_along(u)) {
    if (pos > 624L) {
      for (i in seq_len(624L)) {
        y <- (state[i] %/% 2^31) * 2^31 + state[i %% 624L + 1L] %% 2^31
        state[i] <- xor32(xor32(state[(i + 396L) %% 624L + 1L], y %/% 2),
                          c(0, 2567483615)[y %% 2 + 1])
      }
      pos <- 1L
    }
    y <- state[pos]
    pos <- pos + 1L
    y <- xor32(y, y %/% 2048)
    y <- xor32(y, and32((y * 128) %% word, 2636928640))
    y <- xor32(y, and32((y * 32768) %% word, 4022730752))
    y <- xor32(y, y %/% 262144)
    # R's generator never returns 0: a zero word becomes half its smallest step.
    u[k] <- if (y == 0) 1.1641532185403985e-10 else y * 2.3283064365386963e-10
  }

  big <- 134217728
  first <- 2L * seq_len(n) - 1L
  stats::qnorm((trunc(big * u[first]) + u[first + 1L]) / big)
}

#' Deterministic multi-start perturbations
#'
#' Draws the offsets that shift the starting values for every multiphase start
#' after the first.  They are the numbers `set.seed(seed); rnorm()` gives under
#' R's default generators, computed by [.hzr_mt_normal()] without R's stream, so
#' a fit is reproducible without `set.seed()`, does not depend on `RNGkind()`,
#' and neither reads nor writes `.Random.seed`.
#'
#' @param n_starts Number of optimization starts.
#' @param n_par Length of the free-parameter vector being perturbed.
#' @param seed Single whole number selecting the ensemble of offsets.
#' @param sd Standard deviation of the offsets (default 0.5).
#' @return A list of `max(0, n_starts - 1)` numeric vectors of length `n_par`;
#'   empty for a single start, which is never perturbed.
#' @keywords internal
.hzr_start_perturbations <- function(n_starts, n_par, seed, sd = 0.5) {
  n_draw <- max(0L, as.integer(n_starts) - 1L)
  if (n_draw == 0L) return(list())

  z <- sd * .hzr_mt_normal(seed, n_draw * n_par)
  lapply(seq_len(n_draw), function(i) z[(i - 1L) * n_par + seq_len(n_par)])
}


#' Build a formula's design matrix, and what rebuilds it, from a data frame
#'
#' The one frame-to-design core: a formula and a data frame in, the design
#' and its rebuild recipe out, with no phase-specific logic. The multiphase
#' fit builds each phase formula's design with it, and `predict()` rebuilds a
#' legacy fit's phase design from its kept `data$frame` with it, so that
#' rebuild is the fit's own construction (#307). A caller rebuilding another
#' design from `data$frame` can use it too, but must check that the result
#' reproduces what that fit stored: this construction is `na.pass`, where
#' the global formula's is not. The frame
#' goes through `model.frame(na.action = na.pass)` explicitly because
#' `model.matrix()` consults `getOption("na.action")` when it constructs the
#' frame internally, which defaults to `na.omit` and silently drops rows with
#' NA covariates.
#'
#' @param formula The phase's one-sided formula.
#' @param data The fitting data frame.
#' @return A list: `x`, the design matrix without its intercept, and `design`,
#'   what `predict(newdata = )` needs to rebuild `x` from new rows: the terms
#'   (carrying predvars, so scale(), poly() and ns() keep the fit's centering
#'   and basis), the factor levels, the contrasts, and the formula's variables
#'   that were columns of `data`.
#' @keywords internal
#' @noRd
.hzr_formula_design <- function(formula, data) {
  # The design always drops an intercept column, because a phase has no free
  # intercept of its own (its scale `mu` plays that role). Without one,
  # `~ 0 + age` would lose `age` instead, and a factor would code all its
  # levels. So `~ 0 + x` builds exactly the design of `~ x` (#303).
  tt <- stats::terms(formula, data = data)
  if (attr(tt, "intercept") == 0L) {
    attr(tt, "intercept") <- 1L
    formula <- tt
  }
  mf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
  mm <- stats::model.matrix(formula, data = mf)
  tt <- attr(mf, "terms")
  list(
    x = mm[, -1L, drop = FALSE],
    design = list(
      terms = tt,
      xlevels = stats::.getXlevels(tt, mf),
      contrasts = attr(mm, "contrasts"),
      # As for the global formula: the name after `$` is never looked up.
      data_vars = intersect(
        .hzr_mask_symbols(stats::formula(tt)[[2L]]), names(data)
      )
    )
  )
}


#' Formula variables that the drop would pair with the wrong rows
#'
#' `hazard()` builds the design on the rows it keeps, in their order, so a
#' term that reads an outside vector by position,
#' `function(a) a + g[seq_along(a)]`, gives kept row j the value of `g[j]`
#' rather than that of its own row (#590). This evaluates each variable of
#' each formula (`age`, `scale(age)`, `hf(z)`, one per entry of the terms'
#' `variables`) on every row in order, and again on every row with the
#' kept rows first, in their order, and the dropped rows after them. At the
#' kept rows the second evaluation reads what the fit reads, and the first
#' what each row's own values give, so a variable that differs between the
#' two is one the fit would mis-pair, and it is named. All the rows are
#' present both times, so a term computed from the rows as a set
#' (`scale()`, `poly()`, `ns()`, a factor) comes out the same. This is read
#' from behaviour, so it sees inside a function body, where the name-based
#' check in `hazard()` cannot. A term that depends on the order of the rows,
#' `cumsum()`, or is random, `jitter()`, is named too, unless the dropped
#' rows are already last.
#'
#' A variable that cannot be evaluated on every row (`poly()` over an NA
#' that only a dropped row carries) is evaluated with the dropped rows
#' replaced by copies of the first kept row, the same in both orders. One
#' that cannot be evaluated even so is named if it can be evaluated on the
#' kept rows alone, as a phase design is built, since it cannot be checked;
#' otherwise the fit fails on it itself. Each variable is
#' evaluated on its own, so one that fails does not take the others out of
#' the check. When only the reordered evaluation fails, the variable
#' depends on the order of the rows and is named.
#'
#' Values are compared as values: a factor by its labels, so one whose
#' levels are taken in order of appearance passes; anything else without
#' its class, matrices column by column, numbers to a tolerance scaled to
#' the spread of the column over both evaluations, at the kept rows only.
#' Columns of `data` named "" are dropped first, as the fit drops them (#470).
#' The global formula (two-sided) is read by its right-hand side.
#'
#' Not covered: a helper that depends on how many rows it is given
#' (`tail(g, length(a))`, `a * mean(g[seq_along(a)])`, a test of
#' `length(a)`) sees `n` rows both times where the fit sees the kept
#' ones. When the dropped rows are all last, the two orders are the same,
#' and only such helpers can mis-pair.
#'
#' @param forms List of formulas. A two-sided one is the global formula.
#' @param data The data: a data frame, or a list whose columns have `n`
#'   rows or are scalars.
#' @param keep Logical, length `n`: the rows that are kept.
#' @return Character vector of offending variables; empty when none.
#' @keywords internal
#' @noRd
.hzr_position_bound_columns <- function(forms, data, keep) {
  n <- length(keep)
  if (!any(keep) || all(keep) || !length(forms)) return(character(0))
  data <- .hzr_drop_empty_names(data)
  take_rows <- function(d, rows) {
    pick <- function(v) {
      if (NROW(v) != n) v
      else if (is.matrix(v) || is.data.frame(v)) v[rows, , drop = FALSE]
      else v[rows]
    }
    if (is.data.frame(d)) d[rows, , drop = FALSE] else lapply(d, pick)
  }
  # The fit's order: kept rows first, in their order. `back` returns a value
  # computed in that order to the rows' own order.
  order_fit <- c(which(keep), which(!keep))
  # Dropped rows already last: the fit reads every kept row's own values,
  # and a second evaluation would only see a random term differ.
  if (identical(order_fit, seq_len(n))) return(character(0))
  back <- match(seq_len(n), order_fit)
  # The fallback: the dropped rows replaced by the first kept row.
  patched <- take_rows(data, ifelse(keep, seq_len(n), which(keep)[1L]))
  # One variable evaluated on `d`; NULL when it fails or does not have a
  # value per row.
  value <- function(expr, d, env, m = n) {
    v <- tryCatch(suppressWarnings(eval(expr, d, env)),
                  error = function(e) NULL)
    if (NROW(v) == m) v
  }
  # Do two evaluations of a variable differ?
  differs <- function(a, b) {
    if (is.matrix(a) || is.matrix(b)) {
      a <- as.matrix(a)
      b <- as.matrix(b)
      if (!identical(dim(a), dim(b))) return(TRUE)
      return(any(vapply(seq_len(ncol(a)), function(j) {
        differs(a[, j], b[, j])
      }, logical(1))))
    }
    a <- if (is.factor(a)) as.character(a) else as.vector(unclass(a))
    b <- if (is.factor(b)) as.character(b) else as.vector(unclass(b))
    if (length(a) != length(b)) return(TRUE)
    if (!is.numeric(a) || !is.numeric(b)) return(!identical(a, b))
    fin <- is.finite(a) & is.finite(b)
    if (!identical(a[!fin], b[!fin])) return(TRUE)
    if (!any(fin)) return(FALSE)
    spread <- diff(range(a[fin], b[fin]))
    tol <- 1e-8 * if (spread > 0) spread else max(1, abs(a[fin]))
    any(abs(a[fin] - b[fin]) > tol)
  }
  # NA when the variable cannot be evaluated on `d` at all.
  mis_paired <- function(expr, d, env) {
    a <- value(expr, d, env)
    if (is.null(a)) return(NA)
    b <- value(expr, take_rows(d, order_fit), env)
    if (is.null(b)) return(TRUE)
    # Compared at the kept rows only: the dropped rows are not fitted, and
    # an outlier among them would widen the tolerance.
    if (is.matrix(a) || is.data.frame(a)) {
      a <- a[keep, , drop = FALSE]
      b <- b[back, , drop = FALSE][keep, , drop = FALSE]
    } else {
      a <- a[keep]
      b <- b[back][keep]
    }
    differs(a, b)
  }
  unique(unlist(lapply(forms, function(fm) {
    env <- environment(fm)
    # A global formula's `.` takes in the response's columns too; those are
    # plain columns, which always follow their rows.
    rhs <- if (length(fm) == 3L) fm[-2L] else fm
    tt <- tryCatch(stats::terms(rhs, data = data), error = function(e) NULL)
    if (is.null(tt)) return(character(0))
    vars <- as.list(attr(tt, "variables"))[-1L]
    # Only the variables a remaining term uses, interactions included: one
    # that `- hf(age)` removed keeps its entry in `variables`, with a row of
    # zeros in `factors`, and is not in the design.
    fac <- attr(tt, "factors")
    vars <- if (length(fac) && nrow(fac) == length(vars)) {
      vars[rowSums(fac != 0) > 0]
    } else {
      list()
    }
    hit <- vapply(vars, function(expr) {
      out <- mis_paired(expr, data, env)
      if (is.na(out)) out <- mis_paired(expr, patched, env)
      # Not checkable on n rows, but a phase design is built on the kept
      # rows alone and may still succeed there: refuse rather than pass.
      if (is.na(out)) {
        out <- !is.null(value(expr, take_rows(data, keep), env, sum(keep)))
      }
      isTRUE(out)
    }, logical(1))
    vapply(vars[hit], function(e) {
      paste(deparse(e, width.cutoff = 500L), collapse = " ")
    }, character(1))
  })))
}


#' Recover a legacy fit's phase design from the data it kept
#'
#' A fit saved before the phase design was stored (no `fit$x_design`), but
#' with its fitting data (`data$frame`, kept since 1.1.0), is rebuilt from
#' that data by the fit's own construction (#307). Reproducing the fitted
#' rows proves nothing about a new row: a `cutoff` moved within a gap between
#' fitted ages codes every fitted row the same. So the phase formula must
#' first be closed over the kept data (`.hzr_formula_closed()`): no
#' value from outside it, and no function but R's own design functions.
#' Then the recovered design is trusted only if it reproduces the phase's
#' fitted columns exactly: the same names and, once the rows with a missing
#' value are dropped as the fit dropped them, the same rows and values, and
#' only if no term is coded by contrasts, which the fit did not record. A fit
#' that dropped rows for another phase's missing values does not match, and
#' is treated as having no data.
#'
#' @param object A fitted multiphase `hazard` object.
#' @param nm Phase name.
#' @param ph The phase's `hzr_phase` object.
#' @return The recovered design list, or `NULL` when it cannot be trusted.
#' @keywords internal
#' @noRd
.hzr_phase_design_from_frame <- function(object, nm, ph) {
  frame <- object$data$frame
  if (!.hzr_formula_closed(ph$formula, names(frame),
                           .hzr_rebuild_functions)) {
    return(NULL)
  }
  built <- tryCatch(
    .hzr_formula_design(ph$formula, frame),
    error = function(e) NULL
  )
  stored <- object$fit$x_list[[nm]]
  if (is.null(built) || !identical(colnames(built$x), colnames(stored))) {
    return(NULL)
  }
  x <- unname(built$x[stats::complete.cases(built$x), , drop = FALSE])
  s <- unname(stored)
  if (!identical(dim(x), dim(s)) ||
        !isTRUE(all(x == s | (is.na(x) & is.na(s))))) {
    return(NULL)
  }
  # A term coded by contrasts (a factor, character or logical column, cut())
  # is rebuilt under this session's contrasts option, which the fit did not
  # record. A level whose rows a term multiplies by 0 (g in x:g) has its
  # code checked by no fitted value, so a different option, or a contrasts
  # function that names its columns as treatment coding does, would recode
  # it silently.
  if (length(built$design$contrasts) > 0L) {
    return(NULL)
  }
  built$design
}


#' Rebuild one phase's formula design matrix at new rows
#'
#' Used by `predict(newdata = )` for a multiphase phase with its own formula.
#' Returns the fit's columns for that phase, in the fit's order, built with
#' the factor levels and contrasts stored at fit time, so a factor given as a
#' single label, or with its levels in another order, codes as it did in the
#' fit.
#'
#' `newdata`'s design columns are taken as they are on the rules
#' `.hzr_uses_design_columns()` applies to the global design (#272): every
#' fitted column present by name, and then either the caller declaring them
#' design-level (the `hzr_design_columns` attribute) or the formula's
#' variables absent. Otherwise the variables win, so a design-named column
#' that contradicts them cannot override them. Some formula variables beside
#' the design columns, with others missing, is an error: neither route could
#' honour what was given. One difference from the global rule: a fit saved
#' before the phase design was stored always rebuilt from its formula, so
#' its variables win too whenever they are all given, and some of them
#' beside its design columns is refused, with the formula standing in for
#' the stored design.
#'
#' Such a fit that kept its fitting data has its design recovered from that
#' data first (`.hzr_phase_design_from_frame()`), so scale(), poly() and ns()
#' keep the fit's centering and basis. A fit whose design cannot be recovered
#' that way, including every one saved without its data, is refused at
#' newdata unless newdata gives its design columns, rather than rebuilt from
#' `newdata`'s rows (#307).
#'
#' @param object A fitted multiphase `hazard` object.
#' @param nm Phase name.
#' @param ph The phase's `hzr_phase` object.
#' @param newdata Data frame of new rows.
#' @return Numeric matrix with `nrow(newdata)` rows.
#' @keywords internal
#' @noRd
.hzr_phase_newdata_design <- function(object, nm, ph, newdata) {
  cols <- colnames(object$fit$x_list[[nm]])
  # A fit made before duplicated names were refused (#296) may hold two
  # columns of one name, which no selection by name can tell apart.
  if (anyDuplicated(cols) > 0L) {
    stop("phase '", nm, "' has the duplicated design column name(s) ",
         paste0("'", unique(cols[duplicated(cols)]), "'", collapse = ", "),
         ", so predict(newdata =) cannot tell its columns apart; refit the ",
         "model with this version of TemporalHazard, which refuses such a ",
         "design.", call. = FALSE)
  }
  design <- object$fit$x_design[[nm]]
  # A fit saved before the phase design was stored, but with its fitting
  # data: rebuild the design from that data as the fit did (#307).
  if (is.null(design) && !is.null(object$data$frame)) {
    design <- .hzr_phase_design_from_frame(object, nm, ph)
  }

  # A fit saved before the phase design was stored has no data_vars. Its
  # formula's variables that were columns of the fitting data stand in:
  # hazard() has kept that data frame (object$data$frame) since 1.1.0, and
  # a formula-environment constant (`cutoff` in I(age > cutoff)) is not one
  # of them. Without the frame, every formula variable stands in, and a
  # missing one cannot be told from a constant.
  if (is.null(design)) {
    vars <- all.vars(ph$formula)
    known_vars <- !is.null(object$data$frame)
    if (known_vars) vars <- intersect(vars, names(object$data$frame))
    labels <- attr(stats::terms(ph$formula), "term.labels")
  } else {
    vars <- design$data_vars
    known_vars <- TRUE
    labels <- attr(design$terms, "term.labels")
  }

  use_design <- !is.null(cols) && all(cols %in% names(newdata))
  if (use_design && !isTRUE(attr(newdata, "hzr_design_columns"))) {
    # For a fit without the stored design this differs from the global
    # rule, which takes the design columns: main's phase path always rebuilt
    # from the formula, so taking them here would be a new swap.
    missing <- setdiff(vars, names(newdata))
    if (length(missing) == 0L) {
      use_design <- FALSE
    } else {
      .hzr_refuse_variable_mix(vars, cols, labels, newdata,
                               paste0(" of phase '", nm, "'"))
    }
  }
  if (use_design) {
    return(as.matrix(newdata[, cols, drop = FALSE]))
  }

  # A covariate missing from newdata is refused, not looked up in the
  # formula's environment (#268), whenever the fit says which variables are
  # covariates.
  missing <- setdiff(vars, names(newdata))
  if (known_vars) {
    .hzr_refuse_missing_vars(missing, paste0("phase '", nm, "'"))
  }

  # The same rule as the global rebuild: newdata supplies only the data
  # variables (.hzr_newdata_frame()), and a term that does not follow
  # newdata's rows is refused (.hzr_check_equivariant()).
  where <- paste0("phase '", nm, "'")

  # A fit made before the phase design was stored, whose design could not be
  # recovered from kept data (#307). Without that data it cannot say which
  # of its formula's names were data columns: a constant that is gone at
  # predict time would be taken from a newdata column of its name. With the
  # data, the recovery declined to vouch for the rebuild. Its design columns
  # (above) still predict.
  if (is.null(design)) {
    why <- if (is.null(object$data$frame)) {
      "without the data it was fitted to"
    } else {
      paste0("with data that cannot vouch for rebuilding its formula (it ",
             "reads values outside that data, holds a term coded by ",
             "contrasts, or no longer reproduces the fit)")
    }
    stop(where, " of this fit was saved without its design, and ", why,
         ", so predict(newdata =) cannot rebuild it for new rows. Give ",
         "'newdata' the fitted design columns (",
         paste0("'", cols, "'", collapse = ", "),
         "), or refit the model with this version of TemporalHazard.",
         call. = FALSE)
  }
  .hzr_rebuild_design(design, newdata, cols, where)
}


#' Analytic Hessian of the objective, through any shape constraints
#'
#' `.hzr_hessian_multiphase()` differentiates the likelihood as though every
#' theta entry were its own coordinate. A derived shape
#' (`hzr_phase(constraint = )`) is not: it is a function of its sources, so the
#' Hessian of the objective along the constrained surface is
#' `J' H J + sum_k g_k * d2(theta_k)`, with `g` the objective's gradient
#' (`.hzr_constraint_jacobian()`, `.hzr_constraint_curvature()`). Without a
#' constraint this is `.hzr_hessian_multiphase()` unchanged.
#'
#' @inheritParams .hzr_hessian_multiphase
#' @return The full-dimension matrix, or `NULL` where the analytic Hessian
#'   declines or the score it needs cannot be evaluated; callers then fall back
#'   to a numerical Hessian, as they already do.
#' @noRd
.hzr_constrained_hessian <- function(theta, time, status,
                                     time_lower = NULL, time_upper = NULL,
                                     x = NULL, weights = NULL,
                                     phases, covariate_counts, x_list,
                                     event_weights = NULL) {
  H <- .hzr_hessian_multiphase(
    theta, time = time, status = status,
    time_lower = time_lower, time_upper = time_upper,
    x = x, weights = weights,
    phases = phases, covariate_counts = covariate_counts, x_list = x_list,
    event_weights = event_weights
  )
  terms <- .hzr_constraint_terms(theta, phases, covariate_counts)
  if (is.null(H) || length(terms) == 0L) return(H)
  # The chain rule mixes rows, so an unresolved entry would spread; decline
  # instead and let the caller's numerical Hessian answer.
  if (!all(is.finite(H))) return(NULL)

  # The Hessian is of the objective, the negative log-likelihood, so its
  # gradient is the negative score.
  score <- .hzr_gradient_multiphase(
    theta = theta, time = time, status = status,
    time_lower = time_lower, time_upper = time_upper, x = x,
    weights = weights, event_weights = event_weights, phases = phases,
    covariate_counts = covariate_counts, x_list = x_list,
    sanitize = FALSE
  )
  derived <- vapply(terms, function(term) term$pos, integer(1))
  if (!all(is.finite(score[derived]))) return(NULL)

  jac <- .hzr_constraint_jacobian(theta, phases, covariate_counts)
  out <- crossprod(jac, H %*% jac) +
    .hzr_constraint_curvature(theta, -score, phases, covariate_counts)
  dimnames(out) <- dimnames(H)
  out
}


#' Carry a covariance over the searched parameters to the full theta
#'
#' A fixed parameter gets an `NA` row and column, as before. A derived shape
#' gets the delta-method variance `J V J'` from the parameters it is derived
#' from, so a prediction's standard error includes it; one derived only from
#' fixed parameters has nothing to carry and stays `NA`.
#'
#' @param vcov Covariance over `theta[idx]`.
#' @param idx Positions in the full theta that `vcov` covers.
#' @param theta The full (constrained) theta.
#' @noRd
.hzr_expand_vcov <- function(vcov, idx, theta, phases, covariate_counts) {
  p <- length(theta)
  out <- matrix(NA_real_, p, p)
  out[idx, idx] <- vcov

  # Written entry by entry rather than as one J V J' product: a single NA in
  # vcov (a parameter the Hessian could not resolve) would otherwise turn
  # every entry NA through 0 * NA.
  weights <- list()
  for (term in .hzr_constraint_terms(theta, phases, covariate_counts)) {
    at <- match(term$src, idx)
    keep <- !is.na(at)
    if (any(keep)) {
      weights[[length(weights) + 1L]] <- list(pos = term$pos, at = at[keep],
                                              d1 = term$d1[keep])
    }
  }
  for (w in weights) {
    cov_row <- as.vector(w$d1 %*% vcov[w$at, , drop = FALSE])
    out[w$pos, idx] <- cov_row
    out[idx, w$pos] <- cov_row
  }
  for (w in weights) {
    for (v in weights) {
      out[w$pos, v$pos] <- as.numeric(
        w$d1 %*% vcov[w$at, v$at, drop = FALSE] %*% v$d1)
    }
  }
  out
}


#' Build a multiphase fit's per-phase designs and align its rows
#'
#' The one place a multiphase model's per-phase design matrices are built from
#' its phases and data, and the only place rows are dropped for an NA in one
#' of them. `.hzr_optim_multiphase()` calls it to fit; `hzr_evaluate()` calls
#' it to evaluate an unfitted model at supplied parameters, so the two cannot
#' build different designs for the same specification (#144).
#'
#' @inheritParams .hzr_optim_multiphase
#' @return A list with the row-aligned `time`, `status`, `time_lower`,
#'   `time_upper`, `x`, `weights` and `event_weights`, plus `x_list`
#'   (per-phase designs,
#'   carrying the `from_formula` attribute), `covariate_counts` and
#'   `x_design`.
#' @keywords internal
#' @noRd
.hzr_multiphase_designs <- function(time, status, time_lower = NULL,
                                    time_upper = NULL, x = NULL,
                                    weights = NULL, phases, data = NULL,
                                    event_weights = NULL) {
  # --- Resolve per-phase design matrices and covariate counts ----------------
  # Build phase-specific design matrices with na.action = na.pass so that
  # rows with NA covariates are preserved (not silently dropped).  We then
  # align all observation-aligned inputs (time, status, weights, ...) by
  # removing any row that has NA in any phase's design matrix.  Without this
  # alignment, model.matrix()'s default na.omit shortens x_j relative to
  # time, and mu_j * phi_j emits a vector-recycling warning on every
  # likelihood evaluation.
  x_list <- vector("list", length(phases))
  names(x_list) <- names(phases)
  covariate_counts <- setNames(integer(length(phases)), names(phases))
  # Per-phase design metadata; stays NULL for a phase without a formula.
  x_design <- setNames(vector("list", length(phases)), names(phases))

  for (nm in names(phases)) {
    ph <- phases[[nm]]
    if (!is.null(ph$formula) && !is.null(data)) {
      # Phase-specific formula: build design matrix from data.
      # Once per hazard() call under the limit layer (#683 review).
      built <- .hzr_phase_formula_design(nm, ph$formula, data)
      .hzr_refuse_duplicate_columns(built$x, phase = nm)
      x_list[[nm]] <- built$x
      covariate_counts[[nm]] <- ncol(built$x)
      x_design[[nm]] <- built$design
    } else if (!is.null(x)) {
      # Inherit global design matrix
      x_list[[nm]] <- x
      covariate_counts[[nm]] <- ncol(x)
    } else {
      x_list[[nm]] <- NULL
      covariate_counts[[nm]] <- 0L
    }
  }

  # Align rows: drop any observation with an NA in any phase-specific design
  # matrix (or a row-count mismatch relative to time).
  n_time <- length(time)
  drop_rows <- logical(n_time)
  for (nm in names(phases)) {
    xm <- x_list[[nm]]
    if (is.null(xm) || ncol(xm) == 0L) next
    if (nrow(xm) != n_time) {
      stop("Design matrix for phase '", nm, "' has ", nrow(xm),
           " rows but length(time) is ", n_time,
           ". Check that 'data' matches 'time'/'status'.", call. = FALSE)
    }
    drop_rows <- drop_rows |
      apply(xm, 1L, function(row) any(is.na(row)))
  }
  if (any(drop_rows)) {
    keep <- !drop_rows
    time   <- time[keep]
    status <- status[keep]
    if (!is.null(time_lower)) time_lower <- time_lower[keep]
    if (!is.null(time_upper)) time_upper <- time_upper[keep]
    if (!is.null(weights))    weights    <- weights[keep]
    if (!is.null(event_weights)) event_weights <- event_weights[keep]
    if (!is.null(x))          x          <- x[keep, , drop = FALSE]
    for (nm in names(phases)) {
      if (!is.null(x_list[[nm]])) {
        x_list[[nm]] <- x_list[[nm]][keep, , drop = FALSE]
      }
    }
  }

  # Record which phases' designs came from their own formula, evaluated in
  # `data`, rather than the inherited global x, by the rule the loop above
  # applied. hzr_gof() reads it: under time_windows a phase formula's columns
  # can carry the same names as the window-expanded global x.
  attr(x_list, "from_formula") <- vapply(names(x_list), function(nm) {
    !is.null(phases[[nm]]$formula) && !is.null(data)
  }, logical(1))
  list(time = time, status = status, time_lower = time_lower,
       time_upper = time_upper, x = x, weights = weights,
       event_weights = event_weights,
       x_list = x_list, covariate_counts = covariate_counts,
       x_design = x_design, rows_used = !drop_rows)
}


#' Fit a multiphase additive hazard model via maximum likelihood
#'
#' Assembles starting values from phase specifications, resolves per-phase
#' design matrices, and delegates to `.hzr_optim_generic()`.
#'
#' @param time Numeric vector of follow-up times.
#' @param status Numeric event indicator vector.
#' @param time_lower Optional lower bounds: the counting-process ENTRY time
#'   on a status 0/1 row when 0 < time_lower < time (left truncation), and the
#'   interval's lower bound on a status-2 row.
#' @param time_upper Optional upper bounds for left/interval censoring.
#' @param x Global design matrix (n x p) or NULL.
#' @param theta_start Starting parameter vector (full internal scale).
#'   If NULL, assembled automatically from phase specs.
#' @param control Named list of control options.
#' @param phases Named list of validated `hzr_phase` objects.
#' @param formula_global The global formula (used when phases have no
#'   phase-specific formula).
#' @param data Data frame containing covariates (needed for phase-specific
#'   formula evaluation).
#' @param objective Which interval-censored contribution to accumulate;
#'   see `.hzr_logl_interval()`.
#' @param event_weights `NULL`, or event weights (#840); see
#'   `.hzr_logl_multiphase()`.
#' @return List with par (internal scale), value, convergence, vcov, etc.


#' @keywords internal
.hzr_optim_multiphase <- function(time, status,
                                   time_lower = NULL, time_upper = NULL,
                                   x = NULL,
                                   theta_start = NULL,
                                   weights = NULL,
                                   control = list(),
                                   phases,
                                   objective = c("likelihood", "sas"),
                                   formula_global = NULL,
                                   data = NULL,
                                   event_weights = NULL) {

  objective <- match.arg(objective)

  if (is.null(weights)) weights <- rep(1, length(time))

  phases <- .hzr_validate_phases(phases)

  # --- Resolve per-phase design matrices and covariate counts ----------------
  built_designs <- .hzr_multiphase_designs(
    time, status, time_lower = time_lower, time_upper = time_upper, x = x,
    weights = weights, phases = phases, data = data,
    event_weights = event_weights
  )
  time             <- built_designs$time
  status           <- built_designs$status
  time_lower       <- built_designs$time_lower
  time_upper       <- built_designs$time_upper
  x                <- built_designs$x
  weights          <- built_designs$weights
  event_weights    <- built_designs$event_weights
  # hazard() checks this on every row; the rows just dropped for a missing
  # covariate may have held all the weighted events, and an exposure-only
  # objective has no maximum (#840).
  if (!is.null(event_weights) &&
        !(sum((weights * event_weights)[status %in% c(1, 2)]) > 0)) {
    stop("'event_weights' (times 'weights') sum to 0 over the event and ",
         "interval-censored rows left after dropping rows with a missing ",
         "covariate, so there is no event to fit.", call. = FALSE)
  }
  x_list           <- built_designs$x_list
  covariate_counts <- built_designs$covariate_counts
  x_design         <- built_designs$x_design
  rows_used        <- built_designs$rows_used
  # What the post-fit checks' messages call the objective (#563).
  objective_name <- .hzr_objective_name_rows(objective, status, weights)

  theta_supplied <- !is.null(theta_start)
  # --- Assemble starting values if not provided ------------------------------
  if (is.null(theta_start)) {
    theta_start <- unlist(lapply(names(phases), function(nm) {
      .hzr_phase_start(phases[[nm]], n_covariates = covariate_counts[[nm]])
    }))
  }

  # Build parameter names for the full theta vector. Shared with the score
  # test's re-expansion and with the exported hzr_theta_names(), so the order
  # that function documents is the order a fit actually uses.
  theta_names <- .hzr_theta_names_list(
    phases, .hzr_phase_cov_names(phases, covariate_counts, x_list))

  names(theta_start) <- theta_names
  # A fixed parameter takes its value from its phase; a theta that says
  # otherwise is refused, not silently preferred (#743).
  if (theta_supplied) {
    theta_start <- .hzr_check_fixed_theta(theta_start, phases,
                                          covariate_counts)
  }
  # A derived shape (hzr_phase(constraint = )) starts at its rule's value
  # whatever theta supplied. Applied before the CoE setup below, which scales
  # and selects the conserved phase from this start; the fixed-parameter mask
  # further down then leaves the derived slot out of the search.
  theta_start <- .hzr_constrain_supplied_theta(theta_start, phases,
                                               covariate_counts)
  # A g3 phase with alpha FIXED at 1 is re-expressed as PROC HAZARD does
  # (#415): tau and one of gamma/eta are held, since the data cannot see them.
  # Before the CoE setup and the fixed-parameter mask, which both read the
  # phases' fixed sets and this start.
  held <- .hzr_g3_alpha_one_hold(theta_start, phases)
  theta_start <- held$theta
  phases <- held$phases
  # And under FIXGE2 (#418): refuse a fixed alpha above 1, move a free start
  # at or above 1 to 2/3, as SETG3 does.
  fixge2 <- .hzr_g3_fixge2_alpha(theta_start, phases)
  theta_start <- fixge2$theta
  held$records <- c(held$records, fixge2$records)

  # --- Likelihood wrapper matching .hzr_optim_generic() signature -----------
  # NOTE: `weights` is an explicit formal so that .hzr_optim_generic can pass
  # it through without colliding with a closure capture via `...`
  # (which would trigger "formal argument 'weights' matched by multiple
  # actual arguments").
  logl_fn <- function(theta, time, status, time_lower, time_upper, x,
                      weights = NULL, ...) {
    .hzr_logl_multiphase(
      theta = theta, time = time, status = status,
      time_lower = time_lower, time_upper = time_upper,
      x = x, weights = weights, event_weights = event_weights,
      phases = phases, covariate_counts = covariate_counts,
      x_list = x_list, objective = objective, ...
    )
  }

  # --- Analytic gradient (semi-analytic: chain-rule for mu/beta, central ----
  # differences for shape parameters via .hzr_phase_derivatives()).
  # Falls back to numerical gradient if analytic returns all zeros.
  #
  # IMPORTANT: Save a reference to the ORIGINAL (unwrapped) logl_fn for use

  # inside the gradient function's numerical fallback.  After this point,
  # logl_fn will be re-bound by CoE and fixed-mask wrappers, but the gradient
  # function always receives a FULL theta vector from its own wrapper chain,
  # so it must call the unwrapped version that also expects full theta.
  logl_fn_unwrapped <- logl_fn

  gradient_fn <- function(theta, time, status, time_lower, time_upper, x,
                          weights = NULL, sanitize = TRUE, ...) {
    # The CoE gradient below asks for the score of every row read as
    # right-censored; there are then no event terms, and event weights
    # would only fail the length check if the rows differed.
    grad <- .hzr_gradient_multiphase(
      theta = theta, time = time, status = status,
      time_lower = time_lower, time_upper = time_upper, x = x,
      weights = weights, event_weights = event_weights,
      phases = phases, covariate_counts = covariate_counts, x_list = x_list,
      objective = objective, sanitize = sanitize,
      phase_cache = list(...)$phase_cache
    )

    # Fallback: if gradient is all zero (e.g. at infeasible point), try
    # numerical gradient of the *weighted* LL to keep optimizer moving. Not
    # when the raw score was asked for: its NAs are the answer.
    if (sanitize && isTRUE(all(grad == 0))) {
      eps_rel <- sqrt(.Machine$double.eps)
      p <- length(theta)
      ll0 <- logl_fn_unwrapped(theta, time, status, time_lower,
                                time_upper, x, weights = weights, ...)
      for (i in seq_len(p)) {
        h_i <- eps_rel * max(abs(theta[i]), 1)
        theta_plus <- theta
        theta_plus[i] <- theta_plus[i] + h_i
        ll_plus <- logl_fn_unwrapped(theta_plus, time, status,
                                      time_lower, time_upper, x,
                                      weights = weights, ...)
        grad[i] <- (ll_plus - ll0) / h_i
      }
      # At an infeasible point the log-likelihood is -Inf, so a quotient is
      # NaN, or +-Inf where the perturbed point is finite. A sanitised
      # gradient is finite: zero what could not be differenced, as the
      # analytic score does (#262).
      grad[!is.finite(grad)] <- 0
    }

    grad
  }

  # --- Conservation of Events (CoE) setup -------------------------------------
  # Off by default under objective = "likelihood" when any interval- or
  # left-censored row carries weight: there CoE is not the interval term's
  # score equation, and the conserved fit is a constrained one below the
  # maximum: 1.2 to 1.5 log-likelihood units on the #778 example, by start
  # and shape (cross-started, so the gap is the constraint, not a second
  # optimum). Under "sas" it is
  # the score equation, so it stays on, and a translated ICENSOR job, which
  # is fitted under "sas" (#543), still conserves as PROC HAZARD does. An
  # explicit conserve = TRUE still conserves, flagged as constrained (#786).
  coe_bounded_lik <- identical(objective, "likelihood") &&
    any(status %in% c(-1, 2) & weights > 0)
  use_conserve <- if (!is.null(control$conserve)) {
    control$conserve
  } else {
    !coe_bounded_lik
  }
  control$conserve <- NULL  # remove before passing to optim

  fixmu_phase <- NULL
  fixmu_pos <- NULL
  total_events <- NULL
  # The common log_mu shift of the initial CoE scaling; stays NA when that
  # scaling did not run. Recorded on the fit with the start it produced.
  coe_init_factor <- NA_real_
  log_mu_positions <- .hzr_log_mu_positions(phases, covariate_counts)

  # Interval (2) and left-censored (-1) rows are conserved as C HAZARD
  # conserves ICENSOR rows: each is one weighted event, its cumulative hazard
  # taken at the upper bound (#750; `.hzr_coe_time()`). Under objective =
  # "sas" that is the score equation of the interval term (-H(u) + log dH -
  # log(u - l) moves by 1 - H(u) along a common log_mu shift). Under
  # "likelihood" it is not (-H(u) + dH e^dH / (e^dH - 1)), so there the
  # conserved fit is a constrained fit a little below the maximum, as it is
  # in HAZARD. Before #750 such data turned conservation off
  # ("unsupported_censoring").
  coe_time <- .hzr_coe_time(time, status, time_upper)

  # A caller who passed conserve = TRUE and got a fit with CoE silently not
  # applied had no way to tell: the requested state was on the object and the
  # applied state was nowhere. That is this package's signature defect shape --
  # an output that looks like a result over a computation that did not happen --
  # and it fires constantly, since ICENSOR appears on 42-74 blocks per
  # production study and guarantees status leaves {0, 1}. Record WHY, not just
  # that: the causes want different responses, and a bare FALSE reads as
  # "you turned it off" for a user who did the opposite.
  # Named for the data, not for who chose: a refit that pins the default
  # (hzr_stepwise(), hzr_bootstrap()) passes conserve = FALSE, and its fit
  # must not then read "not requested".
  coe_reason <- if (!use_conserve && coe_bounded_lik) {
    "interval_likelihood"
  } else if (!use_conserve) {
    "not_requested"
  } else if (length(phases) < 2L) {
    "single_phase"
  } else {
    NA_character_
  }

  if (use_conserve && length(phases) >= 2L) {
    # Observed events carry the event weights (#840); the predicted side,
    # sum(weights * H), carries the case weights only.
    w_event <- if (is.null(event_weights)) weights else weights * event_weights
    total_events <- sum(w_event[status != 0])
    if (total_events > 0) {
      # Initial CoE scaling: adjust all log_mu proportionally (weighted sums
      # so the scaling is consistent with total_events).
      decomp_init <- .hzr_multiphase_cumhaz(
        coe_time, theta_start, phases, covariate_counts, x_list,
        per_phase = TRUE
      )
      # Entry-time scale under left truncation: conserve H(stop) - H(start),
      # with the entry rule of `.hzr_multiphase_entry()`.
      init_total <- decomp_init$total
      init_entry <- .hzr_multiphase_entry(coe_time, status, time_lower)
      if (!is.null(init_entry)) {
        decomp_init_start <- .hzr_multiphase_cumhaz(
          init_entry, theta_start, phases, covariate_counts, x_list,
          per_phase = TRUE
        )
        init_total <- init_total - decomp_init_start$total
      }
      sumcz_init <- sum(weights * init_total)
      if (sumcz_init > 0 && is.finite(sumcz_init)) {
        init_factor <- log(total_events / sumcz_init)
        if (is.finite(init_factor)) {
          coe_init_factor <- init_factor
          for (nm in names(phases)) {
            theta_start[log_mu_positions[[nm]]] <-
              theta_start[log_mu_positions[[nm]]] + init_factor
          }
        }
      }

      # Select fixmu phase (largest weighted cumhaz contributor after scaling)
      fixmu_phase <- .hzr_select_fixmu_phase(
        theta_start, coe_time, status, phases, covariate_counts, x_list,
        weights = weights, time_lower = time_lower
      )
      fixmu_pos <- log_mu_positions[[fixmu_phase]]

      # Apply precise CoE adjustment to the fixmu phase
      theta_start <- .hzr_conserve_events(
        theta_start, fixmu_phase, fixmu_pos,
        coe_time, status, phases, covariate_counts, x_list, total_events,
        weights = weights, time_lower = time_lower
      )
      # The start the optimizer is handed, after both CoE steps. PROC
      # HAZARD's Model Specifications marks a rate whose used value differs
      # from the specified one with `*`, and the conserved phase's with `#`;
      # a listing can only print those if the fit says what it used.
      coe_theta_start <- theta_start

      # Wrap logl and gradient: apply CoE before each evaluation
      logl_fn_pre_coe <- logl_fn
      logl_fn <- function(theta, time, status, time_lower,
                          time_upper, x, weights = NULL, ...) {
        theta <- .hzr_conserve_events(
          theta, fixmu_phase, fixmu_pos,
          .hzr_coe_time(time, status, time_upper), status, phases,
          covariate_counts, x_list, total_events,
          weights = weights, time_lower = time_lower
        )
        logl_fn_pre_coe(theta, time, status, time_lower,
                        time_upper, x, weights = weights, ...)
      }

      gradient_fn_pre_coe <- gradient_fn
      # The objective above is L(phi, c(phi)): the conserved log_mu, c, is
      # re-solved from the other parameters at every evaluation. Its gradient
      # is the partial score plus how c moves, dL/dc * dc/dphi (#565). The
      # CoE equation is S(phi, c) = total_events, S the weighted sum of
      # H(stop) - H(start), so dc/dphi = -(dS/dphi) / (dS/dc). S is minus the
      # log-likelihood of the same rows with every event read as censored,
      # so its derivatives are the score at status 0.
      # Same formals as the base gradient_fn, sanitize included: R CMD check
      # flags local redefinitions whose formal arguments differ.
      gradient_fn <- function(theta, time, status, time_lower,
                              time_upper, x, weights = NULL,
                              sanitize = TRUE, ...) {
        coe_t <- .hzr_coe_time(time, status, time_upper)
        coe <- .hzr_conserve_events(
          theta, fixmu_phase, fixmu_pos,
          coe_t, status, phases, covariate_counts, x_list, total_events,
          weights = weights, time_lower = time_lower, details = TRUE
        )
        # One cache for the two calls below, which share theta (#631).
        cache <- new.env(parent = emptyenv())
        g <- gradient_fn_pre_coe(coe$theta, time, status, time_lower,
                                 time_upper, x, weights = weights,
                                 sanitize = sanitize, phase_cache = cache, ...)
        # Where there was nothing to solve, c stayed where it was and does
        # not move with phi: the partial score is the whole gradient.
        if (!coe$solved) return(g)
        # S sums H at each row's CoE time (an interval or left-censored row
        # at its upper bound, with no entry), so its derivatives are the
        # score of those rows read as right-censored there (#750). Without
        # such rows coe_t and lower_s are time and time_lower unchanged, and
        # the cache is shared.
        lower_s <- time_lower
        bounded <- status %in% c(-1, 2)
        if (!is.null(lower_s) && any(bounded)) {
          lower_s[bounded] <- coe_t[bounded]
        }
        g_s <- gradient_fn_pre_coe(coe$theta, coe_t, 0 * status, lower_s,
                                   time_upper, x, weights = weights,
                                   sanitize = sanitize, phase_cache = cache, ...)
        g - g[fixmu_pos] * g_s / g_s[fixmu_pos]
      }
    } else {
      use_conserve <- FALSE
      coe_reason <- "no_events"
    }
  } else {
    use_conserve <- FALSE
  }

  # --- Fixed-parameter masking ------------------------------------------------
  # Build a logical mask: TRUE = free (optimized), FALSE = fixed (held constant)
  free_mask <- .hzr_phase_free_mask(phases, covariate_counts)

  # If CoE is active, also fix the fixmu phase's log_mu
  if (use_conserve && !is.null(fixmu_pos)) {
    free_mask[fixmu_pos] <- FALSE
  }

  any_fixed <- !all(free_mask)
  theta_fixed <- theta_start  # full vector; fixed entries stay at these values

  # When some parameters are fixed, wrap logl/gradient to operate on the
  # reduced (free-only) parameter vector.
  if (any_fixed) {
    free_idx <- which(free_mask)
    free_idx_eff <- free_idx

    # Expand reduced theta to full theta
    expand_theta <- function(theta_free) {
      theta_full <- theta_fixed
      theta_full[free_idx] <- theta_free
      .hzr_apply_constraints(theta_full, phases, covariate_counts)
    }

    logl_fn_full <- logl_fn
    logl_fn <- function(theta, time, status, time_lower, time_upper, x,
                        weights = NULL, ...) {
      logl_fn_full(expand_theta(theta), time, status, time_lower,
                   time_upper, x, weights = weights, ...)
    }

    gradient_fn_full <- gradient_fn
    # Same formals as the base gradient_fn; see the CoE wrapper above.
    gradient_fn <- function(theta, time, status, time_lower, time_upper, x,
                            weights = NULL, sanitize = TRUE, ...) {
      theta_full <- expand_theta(theta)
      grad_full <- gradient_fn_full(theta_full, time, status,
                                     time_lower, time_upper, x,
                                     weights = weights, sanitize = sanitize,
                                     ...)
      # A derived shape moves with its sources, so its score is theirs too.
      grad_full <- .hzr_constraint_score(theta_full, grad_full, phases,
                                         covariate_counts)
      grad_full[free_idx]
    }

    theta_start_optim <- theta_start[free_idx]
  } else {
    free_idx_eff <- seq_along(theta_start)
    theta_start_optim <- theta_start
  }

  # Positions, in the optimizer's vector, of each free shape m. A
  # finite-difference acceptance check (gradient_exact = FALSE, which no fit
  # passes since #565) must not straddle m = 0, where the cdf and hazard
  # families meet in a cusp (#251).
  # Taken from the layout -- log_mu, log_t_half, nu, m, then covariates --
  # not from names, which a covariate called m would collide with.
  mu_pos <- .hzr_log_mu_positions(phases, covariate_counts)
  m_full <- unlist(lapply(names(phases), function(nm) {
    if (phases[[nm]]$type %in% c("cdf", "hazard")) mu_pos[[nm]] + 3L
  }), use.names = FALSE)
  m_free_idx <- if (any_fixed) which(free_idx %in% m_full) else m_full
  # Each free nu, the parameter just before m.
  nu_free_idx <- if (any_fixed) which(free_idx %in% (m_full - 1L)) else m_full - 1L

  # Whether a phase has collapsed to a step or left the data: a shape at its
  # limit, which hazard() refuses. A restart that ends there is not a better
  # fit (#589). The records and the exemption for a shape the caller fixed are
  # .hzr_limit_trigger()'s, so the two agree.
  shape_names <- unlist(lapply(names(phases), function(nm) {
    .hzr_phase_theta_names(phases[[nm]], nm, character(0))
  }), use.names = FALSE)
  shape_pos <- unlist(lapply(names(phases), function(nm) {
    mu_pos[[nm]] - 1L +
      seq_along(.hzr_phase_theta_names(phases[[nm]], nm, character(0)))
  }), use.names = FALSE)
  phase_at_limit <- function(par) {
    full <- if (any_fixed) expand_theta(par) else par
    .hzr_shape_at_limit(
      stats::setNames(full[shape_pos], shape_names), phases,
      held = if (any_fixed) shape_names[!shape_pos %in% free_idx],
      time, time_lower, time_upper)
  }

  # The weights' scale, case and event, that the limit check reads a gain on.
  value_scale <- .hzr_limit_weight_scale(
    list(time = time, status = status, weights = weights,
         event_weights = event_weights))

  # Whether the standard errors the fit would report at `par` exist: the full
  # information, with a conserved log_mu re-solved and free, as below.
  se_usable <- function(par) {
    full <- if (any_fixed) expand_theta(par) else par
    mask <- free_mask
    if (use_conserve && !is.null(fixmu_pos)) {
      full <- .hzr_conserve_events(
        full, fixmu_phase, fixmu_pos, .hzr_coe_time(time, status, time_upper),
        status, phases, covariate_counts, x_list, total_events,
        weights = weights, time_lower = time_lower)
      mask[fixmu_pos] <- TRUE
    }
    H <- tryCatch(
      .hzr_constrained_hessian(
        full, time = time, status = status, time_lower = time_lower,
        time_upper = time_upper, x = x, weights = weights,
        event_weights = event_weights, phases = phases,
        covariate_counts = covariate_counts, x_list = x_list),
      error = function(e) NULL)
    H <- if (is.matrix(H)) {
      H[mask, mask, drop = FALSE]
    } else if (.hzr_numderiv_available()) {
      # The analytic Hessian declines left- and interval-censored rows, and
      # the reported vcov() then comes from this numeric one. Judged on the
      # analytic one alone the answer was NA, which no guard acts on, so such
      # fits could lose their standard errors for a trivial gain. Without the
      # optimizer's 1e10 clamp, so a shape within rounding of its limit, where
      # the reported matrix can be finite and meaningless, reads as unusable.
      tryCatch(
        .hzr_numeric_hessian(function(free) {
          full[mask] <- free
          -logl_fn_unwrapped(
            .hzr_apply_constraints(full, phases, covariate_counts),
            time, status, time_lower, time_upper, x, weights = weights)
        }, full[mask]),
        error = function(e) NULL)
    }
    if (!is.matrix(H)) return(NA)
    s <- .hzr_theta_parscale(phases, covariate_counts, x_list, weights)[mask]
    H <- H * outer(s, s)
    v <- suppressWarnings(.hzr_safe_solve(H))$vcov
    is.matrix(v) && all(is.finite(diag(v)))
  }

  # --- Multi-start optimization -----------------------------------------------
  n_starts <- if (!is.null(control$n_starts)) control$n_starts else 5L
  control$n_starts <- NULL  # remove before passing to optim

  phase_share_tol <- if (!is.null(control$phase_share_tol)) {
    control$phase_share_tol
  } else {
    1e-8
  }
  control$phase_share_tol <- NULL  # remove before passing to optim

  # Validate rather than let it fail downstream. NA is the dangerous value:
  # `shares < NA` is NA, `which()` drops it, and the guard would silently pass
  # every phase -- a silent failure inside the check written to stop silent
  # failures. A negative tolerance disables it just as quietly.
  if (length(phase_share_tol) != 1L || !is.numeric(phase_share_tol) ||
      !is.finite(phase_share_tol) || phase_share_tol < 0) {
    stop("'control$phase_share_tol' must be a single finite non-negative ",
         "number; got ", deparse(phase_share_tol), ".", call. = FALSE)
  }

  # Seed for the multi-start perturbations.  Fixed by default so that the
  # identical call returns the identical fit; vary it to probe a different set
  # of starts when a fit is suspected of sitting in a local optimum.
  #
  # The seed no longer decides whether there is a fit at all.  It once did:
  # roughly a quarter of seeds failed outright on the two-phase gradient
  # fixture, because the cumulative hazard's infeasible-shape guard threw
  # instead of penalising and took whole starts with it.  With that fixed, all
  # 50 seeds swept in test-multiphase-reproducibility.R converge.
  #
  # What the seed still decides is how good an objective the fit reaches, and
  # `starts` on the fit records which start the answer came from.  On real data
  # that means which optimum: the `avc` early+constant profile has an interior
  # maximum in m near 1 and falls away on both sides.
  #
  # On the two-phase gradient fixture it does NOT mean that, and the fixture
  # should not be read as an example of competing optima.  That likelihood has
  # no interior maximum in m.  Profiling it along m*nu, the objective climbs
  # past the -158.30 that a perturbed start reports (-158.29 at m = 50, -158.08
  # at m = 100) toward a finite supremum of -157.88 reached only as m -> Inf
  # with m*nu -> 0.753; the shape converges to 0.5*(t/t_half)^(1/k) truncated at
  # t_half*2^k.  So -158.30 is a point on a flat ridge where the optimizer hit
  # its tolerance, not a maximum -- its SE(m) is 42.8 on an m of 27.2 -- and
  # -159.15 is a near-boundary solution with nu driven to zero, whose vcov is
  # part non-finite.  Two seeds stopping at m = 27.1580 and 27.1501 look like
  # agreement on an optimum and are agreement on a stopping rule.
  #
  # Changing the default is a behavior change: re-check the three reference
  # problems (the gradient fixture, the `avc` early+constant fit, and the
  # synthetic two-phase fit in test-multiphase-reproducibility.R) before doing so.
  start_seed <- if (!is.null(control$start_seed)) control$start_seed else 3L
  control$start_seed <- NULL  # remove before passing to optim
  control$limit_restart <- NULL  # read by hazard()'s limit layer (#683)
  # Set only by that layer, never by a user: whether a doubtful fit is
  # searched again (#589).
  second_search <- !isFALSE(control$second_search)
  control$second_search <- NULL
  # Held to what set.seed() takes, and rejected rather than coerced.  Negative
  # seeds are fine, but a non-whole number is not: truncating it would make 3.9
  # and 3 select the SAME ensemble, and a user sweeping 3.1/3.5/3.9 would believe
  # they had tried three sets of starts having tried one.
  if (length(start_seed) != 1L || !is.numeric(start_seed) ||
      !is.finite(start_seed) || start_seed != trunc(start_seed) ||
      abs(start_seed) > .Machine$integer.max) {
    stop("'control$start_seed' must be a single whole number no larger in ",
         "magnitude than ", .Machine$integer.max, ".", call. = FALSE)
  }
  start_seed <- as.integer(start_seed)

  best_result <- NULL
  best_value <- -Inf
  best_start <- NA_integer_

  # Per-start outcomes.  The loop discards a start that errors, and without a
  # record of that an error raised inside the objective is indistinguishable
  # from a start that merely optimized poorly -- which is how a hard error in
  # the cumulative hazard was read as a convergence failure for as long as it
  # was.  optim()'s convergence code is kept alongside the objective, because a
  # finite objective alone does not mean the start converged.  Reported on the
  # fit as `starts`.
  start_status  <- rep(NA_character_, n_starts)
  start_value   <- rep(NA_real_, n_starts)
  start_conv    <- rep(NA_integer_, n_starts)
  start_message <- rep(NA_character_, n_starts)

  # When shapes are fixed the free-parameter count is small (typically just the

  # mu intercepts).  BFGS can struggle on this reduced problem because the
  # likelihood surface is poorly scaled across phases (e.g. the late-phase mu
  # may be ~1e-8).  Strategy: run Nelder-Mead first (derivative-free, robust to
  # scaling) to find a good basin, then polish with BFGS for accurate SE.
  # Nelder-Mead requires >= 2 parameters; use Brent for 1D
  use_nelder_mead_warmup <- any_fixed && length(theta_start_optim) >= 2L &&
    length(theta_start_optim) <= 10L

  # Analytic Hessian closure -- covers event + right-censored rows.
  # Returns NULL for left/interval-censored data to trigger numDeriv fallback.
  # Defined OUTSIDE the n_starts loop: it is identical across all starts and
  # captures only stable (pre-loop) variables.
  hessian_fn_mp <- function(theta_free) {
    # theta_free is on the REDUCED (free-parameter) scale; expand to full.
    theta_full <- if (any_fixed) {
      th <- theta_fixed
      th[free_idx_eff] <- theta_free
      .hzr_apply_constraints(th, phases, covariate_counts)
    } else {
      theta_free
    }
    H_full <- .hzr_constrained_hessian(
      theta_full, time = time, status = status,
      time_lower = time_lower, time_upper = time_upper,
      x = x, weights = weights, event_weights = event_weights,
      phases = phases, covariate_counts = covariate_counts, x_list = x_list
    )
    if (is.null(H_full)) return(NULL)
    # Restrict to the free-parameter block that the optimizer sees.
    # drop = FALSE keeps a single free parameter (e.g. a 2-phase fixed-shape
    # CoE fit, where CoE fixes one of the two log_mu) as a 1x1 matrix rather
    # than a scalar; otherwise .hzr_optim_generic rejects it as non-conformant
    # and needlessly discards the analytic Hessian for a numerical one.
    if (any_fixed) H_full[free_idx_eff, free_idx_eff, drop = FALSE] else H_full
  }

  # Drawn once, up front, so the optimization loop itself never touches the RNG.
  start_offsets <- .hzr_start_perturbations(
    n_starts, length(theta_start_optim), seed = start_seed
  )

  # Each start is searched twice when a phase has covariates: in the raw
  # parameters, as before, and in standardised coordinates u = theta / s,
  # with s 1 for each baseline parameter and 1 / sd(column) for each
  # covariate coefficient (#416). The better of the two is that start's
  # result. Nelder-Mead's simplex, BFGS and the nlm() continuation all step a
  # fixed size in each coordinate, so in the raw parameters a covariate in
  # large units gets steps far too big, and the fit can stop short of its
  # maximum with converged = TRUE; in u the path does not depend on the
  # units. Neither path dominates, because the likelihood has several local
  # maxima and which one a path reaches depends on the path: standardising
  # alone moved some fixtures to better maxima and others to worse ones.
  # Keeping the raw path means a start ends no lower than it did before.
  # Both paths invert the Hessian in u (hessian_scale), so rcond and the
  # covariance's accuracy do not depend on the units either: in the raw
  # parameters the weak-direction check read the distorted correlations as a
  # ridge on sound baseline parameters, and the restart it triggers rejected
  # the starts that had reached the maximum.
  opt_scale <- .hzr_theta_parscale(phases, covariate_counts, x_list, weights)
  if (any_fixed) opt_scale <- opt_scale[free_idx]
  standardise <- any(opt_scale != 1)

  # One search from `theta_try`, in the raw parameters (scale NULL) or in u.
  # `hessian_scale` takes the search's own coordinates to standardised ones.
  # Returns the result (or the error) and the warnings it raised, muffled,
  # so that only the path that is kept speaks.
  search_once <- function(theta_try, scale,
                          hessian_scale = if (is.null(scale)) opt_scale) {
    lf <- logl_fn
    gf <- gradient_fn
    hf <- hessian_fn_mp
    if (!is.null(scale)) {
      lf <- function(theta, time, status, time_lower, time_upper, x,
                     weights = NULL, ...) {
        logl_fn(scale * theta, time, status, time_lower, time_upper, x,
                weights = weights, ...)
      }
      gf <- function(theta, time, status, time_lower, time_upper, x,
                     weights = NULL, sanitize = TRUE, ...) {
        scale * gradient_fn(scale * theta, time, status, time_lower,
                            time_upper, x, weights = weights,
                            sanitize = sanitize, ...)
      }
      hf <- function(theta_u) {
        H <- hessian_fn_mp(scale * theta_u)
        if (is.matrix(H)) H * outer(scale, scale) else H
      }
      theta_try <- theta_try / scale
    }
    raised <- list()
    keep <- function(w) {
      raised[[length(raised) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }

    # Nelder-Mead warm-up when shapes are fixed
    if (use_nelder_mead_warmup) {
      # Negative log-likelihood for minimization (matches .hzr_optim_generic)
      nm_objective <- function(theta) {
        if (!all(is.finite(theta))) return(1e10)
        ll <- -lf(
          theta = theta, time = time, status = status,
          time_lower = time_lower, time_upper = time_upper,
          x = x, weights = weights, return_gradient = FALSE
        )
        if (!is.finite(ll)) return(1e10)
        ll
      }
      nm_result <- tryCatch(
        withCallingHandlers(
          stats::optim(
            par = theta_try, fn = nm_objective,
            method = "Nelder-Mead",
            control = list(maxit = 5000L, reltol = 1e-10)
          ),
          warning = keep
        ),
        error = function(e) NULL
      )
      if (!is.null(nm_result) && is.finite(nm_result$value)) {
        theta_try <- nm_result$par
      }
    }

    result <- tryCatch(
      withCallingHandlers(
        .hzr_optim_generic(
          logl_fn     = lf,
          gradient_fn = gf,
          time        = time, status = status,
          time_lower  = time_lower, time_upper = time_upper,
          x           = x,
          theta_start = theta_try,
          weights     = weights,
          control     = control,
          use_bounds  = FALSE,
          hessian_fn  = hf,
          # In u the Hessian is already standardised; in the raw parameters
          # it is inverted in u.
          hessian_scale = hessian_scale,
          # SAS's gradient test, and the polish it decides, in theta.
          coord_scale = scale,
          # Under CoE too: gradient_fn carries the conserved log_mu's
          # chain-rule term, so it is the gradient of the objective (#565).
          gradient_exact = TRUE,
          sign_bounded = m_free_idx,
          limit_idx = c(nu_free_idx, m_free_idx),
          value_scale = value_scale,
          has_se = function(par) {
            se_usable(if (is.null(scale)) par else scale * par)
          },
          at_limit = function(par) {
            phase_at_limit(if (is.null(scale)) par else scale * par)
          },
          # Each start is scored against the likelihood below and an
          # infeasible one recorded in `starts` (#486).
          mark_infeasible = FALSE,
          second_search = second_search,
          objective_name = objective_name
        ),
        warning = keep
      ),
      error = function(e) e
    )
    if (!is.null(scale) && !inherits(result, "error")) {
      # Back to theta. rcond and pd were computed in u either way, and
      # rel_gradient in theta at the same point.
      ss <- outer(scale, scale)
      result$par <- result$par * scale
      if (is.matrix(result$hessian)) result$hessian <- result$hessian / ss
      if (is.matrix(result$vcov)) result$vcov <- result$vcov * ss
    }
    list(result = result, warnings = raised)
  }
  # The log-likelihood at a search's point, or -Inf where it has none: the
  # same test the start classification below applies, so a clamped penalty
  # never wins.
  search_value <- function(result) {
    if (inherits(result, "error") || !is.finite(result$value)) return(-Inf)
    ll <- tryCatch(
      logl_fn(theta = result$par, time = time, status = status,
              time_lower = time_lower, time_upper = time_upper,
              x = x, weights = weights, return_gradient = FALSE),
      error = function(e) NA_real_
    )
    if (is.finite(ll)) result$value else -Inf
  }

  start_coords <- rep(NA_character_, n_starts)
  lost_message <- rep(NA_character_, n_starts)
  warned_no_numderiv <- FALSE
  for (start_i in seq_len(n_starts)) {
    if (start_i == 1L) {
      theta_try <- theta_start_optim
    } else {
      # Deterministic perturbation of the starting values: the same data and
      # control give the same fit, and the caller's RNG stream is untouched.
      # In u the same perturbation is a move per SD of each covariate.
      theta_try <- theta_start_optim + start_offsets[[start_i - 1L]]
    }

    run <- search_once(theta_try, NULL)
    start_coords[start_i] <- "raw"
    lost <- NULL
    if (standardise) {
      offset <- if (start_i == 1L) 0 else start_offsets[[start_i - 1L]]
      run_u <- search_once(theta_start_optim + offset * opt_scale, opt_scale)
      # A tie goes to the raw search, the path a fit took before #416. On a
      # flat ridge the two reach the same log-likelihood to ten figures, and
      # a strict `>` let rounding pick a point far down the ridge, where the
      # information block could not be inverted. The tolerance is the limit
      # layer's for a tie between grid starts.
      v_r <- search_value(run$result)
      v_u <- search_value(run_u$result)
      take_u <- if (is.finite(v_r)) {
        v_u > v_r + 1e-6 * max(1, abs(v_r))
      } else {
        is.finite(v_u)
      }
      # Nor is a trivial gain worth the standard errors, the rule the second
      # search follows (#589). Not the reverse: a slightly worse point is not
      # taken for its standard errors, which on a ridge can exist and be huge.
      if (take_u && is.finite(v_r) &&
            v_u - v_r < .hzr_limit_span_tau * value_scale &&
            isFALSE(se_usable(run_u$result$par)) &&
            isTRUE(se_usable(run$result$par))) {
        take_u <- FALSE
      }
      lost <- if (take_u) run else run_u
      if (take_u) {
        run <- run_u
        start_coords[start_i] <- "standardised"
      }
    }
    # The search not kept still ran. An error there is a defect the kept
    # search hides, so it is said below, as an errored start is.
    if (!is.null(lost) && inherits(lost$result, "error")) {
      lost_message[start_i] <- conditionMessage(lost$result)
    }
    # An early-phase nu running to 0 can leave a long curved ridge that the
    # second search, one pass from where it stopped, does not follow: it gave up
    # 0.41 of log-likelihood on one fit. So the whole search is run again with
    # nu in units of itself (#787), each pass from the last, and kept when it
    # is better, not at a limit, and not a trivial gain that costs the standard
    # errors. Unlike the second search, a gradient further from passing does
    # not stop it: as nu goes to 0 the slope in nu grows on the way to a better
    # fit.
    # An m at 0 with nu negative can stop a search the same way. It is left
    # alone: on data with no early phase, freeing it climbed into a step at
    # t_half, and a fit that used to return was refused instead.
    for (pass in if (second_search) seq_len(5L)) {
      scale_nu <- .hzr_small_nu_scale(run$result, nu_free_idx, opt_scale)
      if (is.null(scale_nu)) break
      again <- search_once(run$result$par, scale_nu, opt_scale / scale_nu)
      if (inherits(again$result, "error")) {
        lost_message[start_i] <- conditionMessage(again$result)
        break
      }
      v_run <- search_value(run$result)
      gain <- search_value(again$result) - v_run
      if (!isTRUE(gain > 1e-6 * max(1, abs(v_run)))) break
      if (phase_at_limit(again$result$par) ||
            (gain < .hzr_limit_span_tau * value_scale &&
               isFALSE(se_usable(again$result$par)) &&
               isTRUE(se_usable(run$result$par)))) {
        run$result$settled <- "limit"
        break
      }
      again$result$message <- paste0(
        "restarted with nu rescaled",
        if (length(again$result$message) && nzchar(again$result$message)) {
          paste0("; ", again$result$message)
        }
      )
      again$result$counts <- run$result$counts + again$result$counts
      again$result$settled <- "improved"
      run <- again
      start_coords[start_i] <- "standardised"
    }
    result <- run$result
    # The kept path's warnings, once; the same missing package once per fit
    # rather than once per start.
    for (w in run$warnings) {
      if (inherits(w, "hzr_no_numderiv")) {
        if (warned_no_numderiv) next
        warned_no_numderiv <- TRUE
      }
      # Under CoE the search's Hessian holds the conserved log_mu fixed, and
      # its vcov is always discarded below: replaced by the full-information
      # recompute, or by none (#652). Its .hzr_safe_solve() warnings describe
      # that discarded matrix, not the returned fit, so they are dropped; the
      # recompute's own inversion warns about the Hessian that is kept (#843).
      if (use_conserve && !is.null(fixmu_pos) &&
          any(grepl("hzr_safe_solve", deparse(conditionCall(w)),
                    fixed = TRUE))) {
        next
      }
      warning(w)
    }

    if (inherits(result, "error")) {
      start_status[start_i]  <- "error"
      start_message[start_i] <- conditionMessage(result)
    } else if (!is.finite(result$value)) {
      start_status[start_i] <- "nonfinite"
      start_conv[start_i]   <- as.integer(result$convergence)
    } else {
      start_conv[start_i] <- as.integer(result$convergence)

      # A finite objective is not the same as a usable fit.  .hzr_optim_generic()
      # clamps a non-finite log-likelihood to a large penalty, so a start that
      # began on an infeasible shape and never left it comes back with a zero
      # gradient, convergence 0 and a finite value -- over a likelihood that does
      # not exist there.  That is a populated result with nothing inside, so ask
      # the likelihood directly rather than trusting the clamped objective.
      ll_at_par <- tryCatch(
        logl_fn(theta = result$par, time = time, status = status,
                time_lower = time_lower, time_upper = time_upper,
                x = x, weights = weights, return_gradient = FALSE),
        error = function(e) NA_real_
      )

      if (!is.finite(ll_at_par)) {
        # No objective is recorded: the clamped penalty is a sentinel, not a
        # log-likelihood, and reporting it as one is the defect itself.
        start_status[start_i] <- "infeasible"
      } else {
        # Nor is a finite objective the same as a converged one: optim() returns
        # code 1 when it stops at maxit, with a perfectly ordinary value
        # attached, and such a start can carry a better objective than a
        # converged one and win the selection below.
        start_status[start_i] <-
          if (result$convergence == 0L) "ok" else "nonconverged"
        start_value[start_i] <- result$value
        if (result$value > best_value) {
          best_value  <- result$value
          best_result <- result
          best_start  <- start_i
        }
      }
    }
  }

  starts <- data.frame(
    start       = seq_len(n_starts),
    status      = start_status,
    objective   = start_value,
    convergence = start_conv,
    best        = seq_len(n_starts) == best_start & !is.na(best_start),
    # Which search the start's result came from (#416): "raw" or
    # "standardised".
    coords      = start_coords,
    message     = start_message,
    stringsAsFactors = FALSE
  )

  if (is.null(best_result)) {
    # Name the errors.  "Failed to converge" is the right description of a start
    # that optimized badly and the wrong one for a start that threw, and the two
    # arrive here identically; saying which happened is the difference between a
    # numerical-tuning problem and a defect to go and find.
    errs <- unique(start_message[!is.na(start_message)])
    stop(
      "Multiphase optimization produced no usable fit from ", n_starts,
      if (n_starts == 1L) " start" else " starts", ": ",
      sum(start_status == "error", na.rm = TRUE), " errored, ",
      sum(start_status == "infeasible", na.rm = TRUE),
      " ended where the ",
      if (identical(objective_name, "SAS objective")) "SAS objective"
      else "likelihood",
      " is not defined, ",
      sum(start_status == "nonfinite", na.rm = TRUE),
      " returned a non-finite objective.",
      if (length(errs)) paste0(" Error(s) raised: ",
                               paste(errs, collapse = "; "), ".") else "",
      call. = FALSE
    )
  }

  # A start that throws is a defect, not a tuning problem, and the surviving
  # starts hide it: the fit comes back looking ordinary.  Measured on the
  # reference fixture, a healthy multi-start errors on none of its starts, so
  # this stays quiet unless something is actually wrong.  Losing start 1 to a
  # better perturbed optimum is routine and is reported in `starts`, not here.
  n_errored <- sum(start_status == "error", na.rm = TRUE)
  if (n_errored > 0L) {
    warning(
      n_errored, " of ", n_starts,
      if (n_starts == 1L) " optimization start" else " optimization starts",
      " errored and were discarded; the reported fit comes from start ",
      best_start, ". Error(s) raised: ",
      paste(unique(start_message[!is.na(start_message)]), collapse = "; "), ".",
      call. = FALSE
    )
  }
  # Each start is searched twice (#416), and the search not kept can error
  # while the kept one does not. The start is then usable, but the error is
  # still a defect.
  n_lost <- sum(!is.na(lost_message))
  if (n_lost > 0L) {
    warning(
      "In ", n_lost, " of ", n_starts,
      if (n_starts == 1L) " optimization start" else " optimization starts",
      ", one of the start's searches (raw, standardised or restarted) ",
      "errored and another's result was kept. Error(s) raised: ",
      paste(unique(lost_message[!is.na(lost_message)]), collapse = "; "), ".",
      call. = FALSE
    )
  }

  # FALSE when the reported objective is not the likelihood at the returned
  # point (the CoE recompute below could not evaluate there).
  value_at_returned <- TRUE

  # Expand optimized free params back to full theta vector
  if (any_fixed) {
    best_result$par <- expand_theta(best_result$par)

    # Final CoE adjustment: solve fixmu log_mu at the optimum. Must pass
    # time_lower so the conserved log_mu in the returned coefficients is solved
    # on the same entry-time scale the objective was optimized on; otherwise a
    # left-truncated fit returns a conserved mu inconsistent with its objective.
    if (use_conserve && !is.null(fixmu_pos)) {
      best_result$par <- .hzr_conserve_events(
        best_result$par, fixmu_phase, fixmu_pos,
        coe_time, status, phases, covariate_counts, x_list, total_events,
        weights = weights, time_lower = time_lower
      )
      # The objective must describe the parameters returned (#362). The
      # optimizer's value is the objective at the point IT held, and the line
      # above has just moved the conserved scale, so the two can describe
      # different points: on one fit the reported log-likelihood was
      # -71.934410193 while the likelihood of the returned theta was
      # -78.1497959154. Recomputed here from the unwrapped likelihood, which
      # takes a full theta and applies no further conservation step.
      #
      # This corrects the REPORT only. The gap was largest where the fit
      # itself is unsound -- estimates standing on a likelihood discontinuity,
      # where a one-ulp parameter change moves the log-likelihood by several
      # units (#448) -- and recomputing the value does not make such a fit
      # sound. A non-finite recomputation is left alone rather than reported,
      # because there the optimizer's own value is the better record and
      # `converged` and the gradient test already speak to it.
      # tryCatch for the same reason the per-start evaluation above has one: an
      # error here would turn a completed optimisation into a hard failure
      # after all the work is done.
      value_at_par <- tryCatch(
        logl_fn_unwrapped(
          best_result$par, time, status, time_lower, time_upper, x,
          weights = weights
        ),
        error = function(e) NA_real_
      )
      if (is.finite(value_at_par)) {
        best_result$value <- value_at_par
        # Is the likelihood higher with the conserved phase switched off
        # (#261)? Only here, where the value IS the likelihood at the
        # returned point; a certificate against any other value would compare
        # two different points.
        coe_boundary <- .hzr_coe_boundary_record(
          theta = best_result$par, value = value_at_par,
          converged = isTRUE(best_result$convergence == 0),
          objective_fn = function(p) {
            logl_fn_unwrapped(p, time, status, time_lower, time_upper, x,
                              weights = weights)
          },
          fixmu_phase = fixmu_phase, fixmu_pos = fixmu_pos,
          log_mu_positions = log_mu_positions, phases = phases,
          covariate_counts = covariate_counts, x_list = x_list,
          time = coe_time, status = status, time_lower = time_lower,
          weights = weights, total_events = total_events,
          objective_name = objective_name, event_weights = event_weights
        )
        if (!is.null(coe_boundary)) {
          held$records <- c(held$records, list(coe_boundary))
        }
      } else {
        value_at_returned <- FALSE
        # Not silent. Keeping the optimizer's value here restores exactly the
        # defect this block fixes, an objective describing a point other than
        # the estimates, so it is said rather than left to be inferred from a
        # number that looks ordinary.
        warning(
          "The ", objective_name, " could not be evaluated at the ",
          "conserved estimates, so the reported objective is the optimizer's own value ",
          "and describes a slightly different parameter vector. Compare ",
          "hzr_evaluate(fit, coef(fit)) before relying on it.",
          call. = FALSE
        )
      }
      # `starts$objective` is deliberately NOT updated. It records what each
      # start's optimisation reached, on one footing across rows, and `best` is
      # the argmax of that column; rewriting only the winning row would break
      # that. So under CoE the winning row can differ from the reported
      # objective, by the size of the conservation adjustment.
    }

    # Expand vcov to full dimension (NA for fixed params -- not estimated)
    if (!is.null(best_result$vcov) && is.matrix(best_result$vcov)) {
      best_result$vcov <- .hzr_expand_vcov(
        best_result$vcov, free_idx, best_result$par, phases, covariate_counts)
    }

    best_result$fixed_mask <- !free_mask

    # --- Full-information vcov for Conservation-of-Events fits ---------------
    # CoE removes the conserved phase's log_mu from the *search* (its score
    # equation IS the CoE constraint), so the optimizer's Hessian leaves that
    # parameter with no variance. But at the optimum the CoE solution is the
    # unconstrained MLE (for exact, right-censored and, under objective =
    # "sas", interval rows; with interval or left rows under "likelihood" it
    # is only close to it, #750, and these SEs treat it as the MLE), so the
    # reported *uncertainty* should be the full-
    # information vcov -- exactly what an all-mu-free (conserve = FALSE) fit
    # gives at the same point. Recompute the vcov from the unconstrained-
    # objective Hessian over the free set with the conserved log_mu restored,
    # so the conserved phase (and anything depending on it, e.g. se(H) and
    # survival CLs) gets a proper standard error.
    if (use_conserve && !is.null(fixmu_pos)) {
      recomputed <- FALSE
      free_unc <- free_mask
      free_unc[fixmu_pos] <- TRUE
      idx_unc <- which(free_unc)
      base_theta <- best_result$par
      neg_ll_unc <- function(th_free) {
        th <- base_theta
        th[idx_unc] <- th_free
        th <- .hzr_apply_constraints(th, phases, covariate_counts)
        -logl_fn_pre_coe(th, time, status, time_lower, time_upper, x,
                         weights = weights, return_gradient = FALSE)
      }
      # Analytic Hessian attempt -- no numDeriv dependency
      H_unc <- tryCatch(
        .hzr_constrained_hessian(
          base_theta, time = time, status = status,
          time_lower = time_lower, time_upper = time_upper,
          x = x, weights = weights, event_weights = event_weights,
          phases = phases, covariate_counts = covariate_counts,
          x_list = x_list
        ),
        error = function(e) NULL
      )
      if (is.matrix(H_unc)) {
        # Restrict to the unconstrained free set
        H_unc <- H_unc[idx_unc, idx_unc]
      }
      # numDeriv fallback only when analytic declines (left/interval rows)
      if (is.null(H_unc) && .hzr_numderiv_available()) {
        H_unc <- tryCatch(
          .hzr_numeric_hessian(neg_ll_unc, base_theta[idx_unc]),
          error = function(e) NULL
        )
      }
      # Why the recompute failed, if it does, for the record print() shows
      # (#242). Refined below when there is a Hessian that will not invert.
      cv_reason <- if (is.matrix(H_unc)) {
        NA_character_
      } else if (.hzr_numderiv_available()) {
        "Hessian could not be computed"
      } else {
        "numDeriv not installed"
      }
      if (is.matrix(H_unc)) {
        # Inverted in the standardised coordinates of the search (#416), so
        # a covariate's units do not reach rcond or the covariance's accuracy.
        s_unc <- .hzr_theta_parscale(phases, covariate_counts, x_list,
                                     weights)[idx_unc]
        ss_unc <- outer(s_unc, s_unc)
        inv_unc <- .hzr_safe_solve(H_unc * ss_unc)
        if (is.matrix(inv_unc$vcov)) inv_unc$vcov <- inv_unc$vcov * ss_unc
        if (is.matrix(inv_unc$vcov)) {
          best_result$vcov  <- .hzr_expand_vcov(
            inv_unc$vcov, idx_unc, base_theta, phases, covariate_counts)
          best_result$rcond <- inv_unc$rcond
          best_result$pd    <- inv_unc$pd
          # The conserved log_mu now carries a variance; it is fixed only for
          # the search, not for inference.
          best_result$fixed_mask <- !free_unc
          recomputed <- TRUE
          # The full-information vcov replaces the reduced one, so a reason the
          # reduced one carried for missing SEs no longer applies.
          best_result$se_unavailable_reason <- NA_character_
        } else {
          cv_reason <- inv_unc$reason
        }
      }
      if (!recomputed) {
        # The reduced (search-only) vcov is no fallback (#652). It inverts the
        # Hessian with the conserved log_mu held fixed, as if it were known,
        # and it was taken at the start's conserved log_mu, not the re-solved
        # one, so its SEs can be wrong in either direction. On avc it put one
        # SE at 0.17 of its full-information value and another at 1.3. No
        # standard errors are reported rather than wrong ones, and the reason
        # is recorded, so it is not only a warning that scrolled past.
        warning(
          "Could not compute the full-information variance for the ",
          "Conservation-of-Events fit (", .hzr_reason_or_unrecorded(cv_reason),
          "), so no standard ",
          "errors are reported. The search-only variance holds the conserved ",
          "phase's 'log_mu' fixed and would misstate them.", call. = FALSE)
        best_result$vcov  <- NA
        best_result$rcond <- NA_real_
        best_result$pd    <- NA
        # The conserved log_mu is estimated, by the CoE solve, whether or not
        # its variance could be computed: counted as fixed, a failed recompute
        # gave an AIC 2 below the same fit with a successful one.
        best_result$fixed_mask <- !free_unc
        best_result$se_unavailable_reason <- paste0(
          "Conservation-of-Events full-information variance could not be ",
          "computed (", .hzr_reason_or_unrecorded(cv_reason), ")")
        best_result$conserved_variance_reason <- .hzr_reason_or_unrecorded(cv_reason)
      }
    }
  }

  # Restore parameter names
  names(best_result$par) <- theta_names

  # Whether CoE was actually applied, taken from the same expression the mask
  # uses (`use_conserve && !is.null(fixmu_pos)`) rather than restated, so the
  # recorded state cannot drift from the applied one.
  best_result$conserve_applied <- use_conserve && !is.null(fixmu_pos)
  best_result$conserve_disabled_reason <- if (best_result$conserve_applied) {
    NA_character_
  } else if (is.na(coe_reason)) {
    # use_conserve survived every gate above but fixmu_pos is absent, so the
    # setup did not complete. Name it rather than reporting NA next to FALSE.
    "setup_failed"
  } else {
    coe_reason
  }
  # Conserved with interval or left rows under "likelihood": a constrained
  # fit below the likelihood's maximum, whose SEs and score tests are
  # computed as if it were the maximum (#778, #754). Weight-0 rows do not
  # enter the likelihood, so they do not make it constrained.
  bounded_rows <- status %in% c(-1, 2)
  if (length(weights) == length(status)) {
    bounded_rows <- bounded_rows & weights > 0
  }
  best_result$conserve_constrained <- best_result$conserve_applied &&
    identical(objective, "likelihood") && any(bounded_rows)
  # objective = "sas" refuses left-censored rows, so it is no alternative
  # for a fit that has them. Its check reads every row, weight 0 included,
  # so a weight-0 left row rules it out too.
  best_result$conserve_constrained_left <-
    best_result$conserve_constrained && any(status == -1)

  # Which phase CoE solved and the start it used, for the `#` and `*` marks
  # of a Model Specifications listing. NULL when CoE was not applied, so
  # there is nothing to read as a conserved phase.
  best_result$conserve_record <- if (best_result$conserve_applied) {
    list(
      fixmu_phase = fixmu_phase,
      theta_start_used = stats::setNames(coe_theta_start, theta_names),
      init_factor = coe_init_factor
    )
  }

  # A FIXGE2 g3 phase that stopped short of its gamma = Inf supremum (#418).
  # Post-fit and report-only: its records join the setup holds' channel, so
  # hazard() puts them in $boundary and warns, and no estimate moves.
  held$records <- c(held$records, .hzr_g3_corner_supremum(
    theta = best_result$par,
    # Only a value AT the returned point can be contradicted by a certificate.
    value = if (value_at_returned) best_result$value else NA_real_,
    converged = isTRUE(best_result$convergence == 0),
    objective_fn = function(p) {
      logl_fn_unwrapped(p, time, status, time_lower, time_upper, x,
                        weights = weights)
    },
    phases = phases, covariate_counts = covariate_counts, x_list = x_list,
    time = time, status = status, time_lower = time_lower, weights = weights,
    event_weights = event_weights
  ))

  # Store phase metadata for downstream use (predict, summary)
  best_result$phases <- phases
  best_result$held <- held$records
  best_result$covariate_counts <- covariate_counts
  best_result$x_list <- x_list
  best_result$x_design <- x_design
  # Which of hazard()'s rows the likelihood read, in hazard()'s row order:
  # post-fit checks over the observed times must not count a dropped row.
  best_result$rows_used <- rows_used

  # Which starts survived, and which one the reported fit came from.
  best_result$starts <- starts

  # Identifiability is checked on the fit that won, not on the starts: a phase
  # can be identified at a start and dead at the optimum, and it is the
  # reported estimates a reader will use.
  # Further points the likelihood evaluates, gated by the status that makes
  # each one live -- a bound the objective never reads must not count toward
  # identification, or it silences the warning while changing nothing. Traced
  # in .hzr_logl_multiphase(): `time_lower` is the counting-process entry time
  # for status 0/1 and the interval lower bound for status 2, while
  # `time_upper` is read only for left-censored (-1) and interval (2) rows.
  best_result$phase_share <- .hzr_check_phase_identifiability(
    best_result$par, time, phases, covariate_counts, x_list,
    tol = phase_share_tol,
    other_times = c(time_lower[status %in% c(0, 1, 2)],
                    time_upper[status %in% c(-1, 2)]))

  # When the phase that check found absent is the conserved one, the fit is
  # on the CoE boundary (#565). Recorded; the check above has warned.
  # Without conservation fixmu_phase is NULL and nothing is recorded.
  best_result$held <- c(best_result$held, list(.hzr_coe_vanished_record(
    best_result$phase_share, fixmu_phase, phase_share_tol
  )))
  best_result$held <- Filter(Negate(is.null), best_result$held)

  best_result
}


# ============================================================================
# G3 phase derivatives (central finite differences)
# ============================================================================

#' Finite-difference derivatives of G3 phase Phi and phi w.r.t. shape params
#'
#' Computes the G3 cumulative intensity, its time derivative, and their
#' partial derivatives with respect to log_tau, gamma, alpha, and eta using
#' central finite differences.
#'
#' @param time Numeric vector of positive times.
#' @param tau Positive scalar scale parameter.
#' @param gamma Positive scalar time exponent.
#' @param alpha Non-negative scalar shape parameter.
#' @param eta Positive scalar outer exponent.
#' @param h Finite-difference step (default 1e-5). It is an ABSOLUTE step in
#'   `log_tau`, and so relative in `tau` only to first order; a relative step
#'   with a `1e-10` floor for `gamma` and `eta`; and strictly proportional for
#'   `alpha`. No caller passes it. Accuracy degrades where the function's
#'   natural scale in `log_tau`, roughly `alpha / gamma`, is far from 1: at
#'   `alpha = 0.05, gamma = 4` the `tau` derivative is accurate to about
#'   1e-6 rather than the 1e-11 it reaches for ordinary shapes.
#' @return Named list with Phi, phi, and 8 derivative vectors.
#' @keywords internal
.hzr_g3_phase_derivatives <- function(time, tau, gamma, alpha, eta,
                                       h = 1e-5) {

  # Base evaluation
  d0 <- hzr_decompos_g3(time, tau = tau, gamma = gamma,
                          alpha = alpha, eta = eta)
  Phi0 <- d0$G3
  phi0 <- d0$g3

  # Central difference IN log_tau, which is what this block has always said
  # it computes. It used to step tau LINEARLY by max(|tau| * h, 1e-10) and
  # then multiply by tau. Below tau = 1e-10 that floor is larger than tau
  # itself, the minus step would reach 0 so it fell back to a one-sided
  # difference, and `tau * dPhi_dtau` cannot rescue a slope measured a
  # hundred times away: dPhi/dlog_tau came back 99.4% wrong at tau = 1e-12,
  # 1.4% at 1e-9 (#352, measured against an analytic derivative of the
  # closed form).
  #
  # Stepping log_tau makes the step proportional to tau at every scale, so
  # the one-sided fallback -- reachable only where a linear step could reach
  # 0 -- has been removed. At tau == 0 exactly `hzr_decompos_g3()` already
  # returns `G3 = Inf`, so the base evaluation above is degenerate before any
  # step is taken and the fallback could not have rescued that case either.
  #
  # WHERE THE STEP ITSELF COLLAPSES. A multiplicative step needs `tau` to
  # have bits left to move. In the denormal range it does not: `5e-324` IS
  # `4.9406564584124654e-324`, the smallest positive double, and both
  # `5e-324 * exp(1e-5)` and `5e-324 * exp(-1e-5)` round back to it, so the
  # two evaluation points COINCIDE and the difference quotient is 0/(2h).
  # That returns a clean, plausible ZERO for a derivative whose true value
  # is around -1.8e126 -- the shape of defect this package exists to avoid.
  # `tau = Inf` coincides the same way. So the degeneracy is detected and
  # reported as NaN, which is not a number anyone will mistake for an answer.
  # Measured: the collapse begins below tau ~ 5e-319.
  #
  # gamma and eta keep their floored linear steps DELIBERATELY: G3 is very
  # nearly linear in each of them near zero, so a 1e-10 step stays small
  # relative to the scale on which the function varies even when it is 100%
  # of the parameter, and both measure clean (1.1e-6 and 2.0e-7 at worst) at
  # the shapes the review of #332 flagged.
  tau_plus  <- tau * exp(h)
  tau_minus <- tau * exp(-h)
  if (!is.finite(tau) || tau_plus == tau_minus) {
    dPhi_dlog_tau <- rep(NaN, length(Phi0))
    dphi_dlog_tau <- rep(NaN, length(phi0))
  } else {
    d_plus  <- hzr_decompos_g3(time, tau = tau_plus, gamma = gamma,
                                 alpha = alpha, eta = eta)
    d_minus <- hzr_decompos_g3(time, tau = tau_minus, gamma = gamma,
                                 alpha = alpha, eta = eta)
    dPhi_dlog_tau <- (d_plus$G3 - d_minus$G3) / (2 * h)
    dphi_dlog_tau <- (d_plus$g3 - d_minus$g3) / (2 * h)
  }

  # Central differences for gamma (must stay positive)
  eps_g <- max(abs(gamma) * h, 1e-10)
  if (gamma - eps_g > 0) {
    d_plus  <- hzr_decompos_g3(time, tau = tau, gamma = gamma + eps_g,
                                 alpha = alpha, eta = eta)
    d_minus <- hzr_decompos_g3(time, tau = tau, gamma = gamma - eps_g,
                                 alpha = alpha, eta = eta)
    dPhi_dgamma <- (d_plus$G3 - d_minus$G3) / (2 * eps_g)
    dphi_dgamma <- (d_plus$g3 - d_minus$g3) / (2 * eps_g)
  } else {
    d_plus  <- hzr_decompos_g3(time, tau = tau, gamma = gamma + eps_g,
                                 alpha = alpha, eta = eta)
    dPhi_dgamma <- (d_plus$G3 - Phi0) / eps_g
    dphi_dgamma <- (d_plus$g3 - phi0) / eps_g
  }

  # Central differences for alpha, stepping in proportion to alpha so a
  # small alpha stays positive. A forward step of h at alpha <= h moved
  # alpha by 100% or more of itself and put this derivative, and the
  # optimizer's gradient, 50-70% off (#332). Only alpha = 0, the exponential
  # limit, needs the forward difference.
  if (alpha > 0) {
    eps_a <- alpha * h
    d_plus  <- hzr_decompos_g3(time, tau = tau, gamma = gamma,
                                 alpha = alpha + eps_a, eta = eta)
    d_minus <- hzr_decompos_g3(time, tau = tau, gamma = gamma,
                                 alpha = alpha - eps_a, eta = eta)
    dPhi_dalpha <- (d_plus$G3 - d_minus$G3) / (2 * eps_a)
    dphi_dalpha <- (d_plus$g3 - d_minus$g3) / (2 * eps_a)
  } else {
    # alpha near 0: use forward difference
    eps_a <- h
    d_plus <- hzr_decompos_g3(time, tau = tau, gamma = gamma,
                                alpha = alpha + eps_a, eta = eta)
    dPhi_dalpha <- (d_plus$G3 - Phi0) / eps_a
    dphi_dalpha <- (d_plus$g3 - phi0) / eps_a
  }

  # Central differences for eta (must stay positive)
  eps_e <- max(abs(eta) * h, 1e-10)
  if (eta - eps_e > 0) {
    d_plus  <- hzr_decompos_g3(time, tau = tau, gamma = gamma,
                                 alpha = alpha, eta = eta + eps_e)
    d_minus <- hzr_decompos_g3(time, tau = tau, gamma = gamma,
                                 alpha = alpha, eta = eta - eps_e)
    dPhi_deta <- (d_plus$G3 - d_minus$G3) / (2 * eps_e)
    dphi_deta <- (d_plus$g3 - d_minus$g3) / (2 * eps_e)
  } else {
    d_plus  <- hzr_decompos_g3(time, tau = tau, gamma = gamma,
                                 alpha = alpha, eta = eta + eps_e)
    dPhi_deta <- (d_plus$G3 - Phi0) / eps_e
    dphi_deta <- (d_plus$g3 - phi0) / eps_e
  }

  list(
    Phi = Phi0,
    phi = phi0,
    dPhi_dlog_tau = dPhi_dlog_tau,
    dPhi_dgamma   = dPhi_dgamma,
    dPhi_dalpha   = dPhi_dalpha,
    dPhi_deta     = dPhi_deta,
    dphi_dlog_tau = dphi_dlog_tau,
    dphi_dgamma   = dphi_dgamma,
    dphi_dalpha   = dphi_dalpha,
    dphi_deta     = dphi_deta
  )
}


# ============================================================================
# Back-transformation helpers
# ============================================================================

#' Transform multiphase theta from internal to user-facing scale
#'
#' Converts log_mu -> mu, log_t_half -> t_half; nu, m, beta pass through.
#'
#' @param theta Full parameter vector (internal scale).
#' @param phases Named list of validated `hzr_phase` objects.
#' @param covariate_counts Named integer vector of per-phase covariate counts.
#' @return Named numeric vector on the reporting scale.
#' @keywords internal
.hzr_multiphase_theta_user <- function(theta, phases, covariate_counts) {
  theta_split <- .hzr_split_theta(theta, phases, covariate_counts)
  values <- numeric(0)
  nms    <- character(0)

  for (nm in names(phases)) {
    pars <- .hzr_unpack_phase_theta(theta_split[[nm]], phases[[nm]])

    if (phases[[nm]]$type == "constant") {
      values <- c(values, exp(pars$log_mu))
      nms    <- c(nms, paste0(nm, ".mu"))
    } else if (phases[[nm]]$type == "g3") {
      values <- c(values, exp(pars$log_mu), exp(pars$log_tau),
                  pars$gamma, pars$alpha, pars$eta)
      nms    <- c(nms, paste0(nm, ".mu"), paste0(nm, ".tau"),
                  paste0(nm, ".gamma"), paste0(nm, ".alpha"), paste0(nm, ".eta"))
    } else {
      values <- c(values, exp(pars$log_mu), exp(pars$log_t_half),
                  pars$nu, pars$m)
      nms    <- c(nms, paste0(nm, ".mu"), paste0(nm, ".t_half"),
                  paste0(nm, ".nu"), paste0(nm, ".m"))
    }

    if (length(pars$beta) > 0) {
      values <- c(values, pars$beta)
      # Try to derive covariate names from the theta_split names
      n_skip <- switch(phases[[nm]]$type, constant = 1L, g3 = 5L, 4L)
      raw_names <- names(theta_split[[nm]])
      if (!is.null(raw_names) && length(raw_names) > n_skip) {
        beta_labels <- raw_names[(n_skip + 1L):length(raw_names)]
        # Strip phase prefix if present
        beta_labels <- sub(paste0("^", nm, "\\."), "", beta_labels)
      } else {
        beta_labels <- paste0("x", seq_along(pars$beta))
      }
      nms <- c(nms, paste0(nm, ".", beta_labels))
    }
  }

  names(values) <- nms
  values
}
