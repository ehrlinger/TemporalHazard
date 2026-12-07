#' @keywords internal
NULL

# predict-cl.R -- Delta-method confidence limits for predict.hazard()
#
# PROBLEM
# -------
# predict.hazard() returns a point estimate eta(theta) for each row.  We want
# a standard error and a (1 - alpha) confidence interval around each one,
# matching SAS HAZARD's `hzp_calc_haz_CL.c` / `hzp_calc_srv_CL.c`.
#
# METHOD
# ------
# Delta method: if theta_hat ~ N(theta, V) then any smooth function eta(theta)
# is approximately Gaussian with
#
#   var(eta_hat)  ~  (d eta/d theta)^T  V  (d eta/d theta).
#
# For a batch of n prediction points, we assemble J (n x p) where
# J[i, ] = d eta_i / d theta, then
#
#   se_i  =  sqrt( (J V J^T)_{ii} )  =  sqrt( rowSums( (J V) * J ) ).
#
# SCALE CHOICE
# ------------
# Symmetric CLs on the natural scale can leave a [0, 1] survival or a
# [0, Inf) hazard, so we build them on a transformed scale and back-transform:
#
#   hazard / cumhaz   -> log scale:
#     se(log eta)  =  se(eta) / eta,
#     [eta * exp(-z se_log),  eta * exp(+z se_log)]
#
#   survival          -> log-log scale (log(-log S) = log H):
#     se(log(-log S))  =  se(H) / H,
#     S_lwr  =  exp(-H * exp(+z se_logH)),
#     S_upr  =  exp(-H * exp(-z se_logH))
#
#   linear_predictor  -> natural scale (symmetric):
#     [eta - z se, eta + z se]
#
# ENTRY POINT
# -----------
# `.hzr_predict_with_se()` takes a fitted `hazard` object, a type, and the
# materialised `x` / `time` for prediction.  It dispatches to the appropriate
# distribution-specific jacobian builder, runs the delta-method sandwich, and
# returns a list(fit, se.fit, lower, upper).

# ---------------------------------------------------------------------------
# Jacobian: Weibull
# ---------------------------------------------------------------------------
#
# Parameter layout: log(mu) in place of mu (#566), as .hzr_weibull_log_scale()
# gives it; mu itself can overflow or underflow at a genuine maximum.
#   theta = [log(mu), nu, beta_1, ..., beta_p]
#
# H(t|x) = exp(nu (log(mu) + log t) + eta),   h_rel = exp(eta),   eta = x beta.
#
# Analytical derivatives used below:
#   dH/dlog(mu)  = nu H
#   dH/dnu       = log(mu t) H
#   dH/dbeta_j   = x_ij H
#
#   d exp(eta)/dbeta_j = x_ij exp(eta)    (other entries are 0)
#
#   eta itself is linear: d eta / d beta_j = x_ij, rest 0.

#' Jacobian of Weibull predictions with respect to theta
#'
#' @param type Prediction type (see `.hzr_predict_with_se`).
#' @param theta MLE parameter vector `c(log(mu), nu, beta_1, ...)` (#566).
#' @param time Prediction times (may be NULL for `hazard` / `linear_predictor`).
#' @param x Design matrix (n x p_cov) or NULL.
#' @param p Length of theta.
#' @param n Number of predictions, read only when neither `x` nor `time`
#'   gives it (an intercept-only `hazard` or `linear_predictor` prediction).
#'   It has no default, so a caller that needs it and omits it errors rather
#'   than receiving a one-row Jacobian.
#' @return Numeric n x p Jacobian, with respect to `log(mu)`, `nu` and beta.
#' @keywords internal
.hzr_predict_jacobian_weibull <- function(type, theta, time, x, p, n) {
  n_shape <- 2L
  log_mu <- theta[1]
  nu <- theta[2]
  beta <- if (p > n_shape) theta[(n_shape + 1L):p] else numeric(0)

  if (!is.null(x) && length(beta) > 0L) {
    eta <- as.numeric(x %*% beta)
  } else if (!is.null(x)) {
    eta <- rep(0, nrow(x))
  } else {
    # No covariates: every row is the reference. With no time either, only
    # the caller knows how many rows there are; one row here failed against
    # a result of several (#731's row names).
    eta <- rep(0, if (!is.null(time)) length(time) else n)
  }
  n <- length(eta)
  J <- matrix(0, nrow = n, ncol = p)

  if (type %in% c("cumulative_hazard", "survival")) {
    # On the log scale, as predict() computes H: mu * time can overflow where
    # H is finite (#566).
    log_mu_t <- log_mu + log(time)
    H <- exp(nu * log_mu_t + eta)
    J[, 1L] <- nu * H
    # At time 0, log_mu_t is -Inf and H is 0; the product's limit is 0, but
    # -Inf * 0 is NaN (#619 item 22).
    J[, 2L] <- ifelse(H == 0, 0, log_mu_t * H)
    if (length(beta) > 0L && !is.null(x)) {
      J[, (n_shape + 1L):p] <- x * H
    }
  } else if (type == "hazard") {
    # Current API returns relative hazard = exp(eta); shape params drop out.
    h_rel <- exp(eta)
    if (length(beta) > 0L && !is.null(x)) {
      J[, (n_shape + 1L):p] <- x * h_rel
    }
  } else if (type == "linear_predictor") {
    if (length(beta) > 0L && !is.null(x)) {
      J[, (n_shape + 1L):p] <- x
    }
  }

  J
}

# ---------------------------------------------------------------------------
# Jacobian: multiphase
# ---------------------------------------------------------------------------
#
# H(t|x) = sum_j mu_j(x) Phi_j(t),   mu_j(x) = exp(log_mu_j + x_j beta_j).
#
# For each phase j, its sub-vector in theta contains (in order):
#   log_mu_j, (log_t_half_j, nu_j, m_j) or (log_tau_j, gamma_j, alpha_j, eta_j)
#   or () for a "constant" phase, then beta_j covariates.
#
# Derivatives:
#   dH/d log_mu_j    = mu_j Phi_j
#   dH/d shape_s_j   = mu_j dPhi_j/d shape_s     (from .hzr_phase_derivatives
#                                                 / .hzr_g3_phase_derivatives)
#   dH/d beta_jk     = x_ik mu_j Phi_j

#' Jacobian of multiphase cumulative-hazard predictions
#'
#' Only `cumulative_hazard` and `survival` are delegated here; `hazard`
#' and `linear_predictor` are rejected upstream for multiphase models.
#'
#' @param theta MLE parameter vector.
#' @param time Prediction times (length n).
#' @param phases Named list of `hzr_phase` objects.
#' @param covariate_counts Named integer vector.
#' @param x_list Named list of per-phase design matrices.
#' @param p Length of theta.
#' @param per_phase Logical; if `TRUE`, return a named list of per-phase
#'   `n x p` Jacobians (each with only that phase's columns nonzero) instead
#'   of their sum.
#' @return Numeric `n x p` Jacobian of `H(t|x)` (default), or a named list of
#'   per-phase `n x p` Jacobians when `per_phase = TRUE`.
#' @keywords internal
.hzr_predict_jacobian_multiphase <- function(theta, time, phases,
                                              covariate_counts, x_list, p,
                                              per_phase = FALSE) {
  n <- length(time)
  theta_split <- .hzr_split_theta(theta, phases, covariate_counts)
  # One n x p matrix per phase; each phase fills only its own columns.
  J_list <- stats::setNames(
    lapply(seq_along(phases), function(i) matrix(0, nrow = n, ncol = p)),
    names(phases)
  )

  pos <- 1L
  for (nm in names(phases)) {
    ph <- phases[[nm]]
    pars <- .hzr_unpack_phase_theta(theta_split[[nm]], ph)
    Jp <- J_list[[nm]]

    # mu_j(x_i)
    if (length(pars$beta) > 0L && !is.null(x_list[[nm]])) {
      eta_j <- pars$log_mu + as.numeric(x_list[[nm]] %*% pars$beta)
    } else {
      eta_j <- rep(pars$log_mu, n)
    }
    mu_j <- exp(eta_j)

    # Phi_j and shape derivatives
    if (ph$type == "constant") {
      Phi_j <- time
      Jp[, pos] <- mu_j * Phi_j
      pos <- pos + 1L
    } else if (ph$type == "g3") {
      tau_j <- exp(pars$log_tau)
      # H(0) = 0 at every shape, as in .hzr_multiphase_cumhaz(), so its
      # derivatives are 0 there too (#753).
      pd <- .hzr_zero_at_origin(
        .hzr_g3_phase_derivatives(time, tau = tau_j,
                                  gamma = pars$gamma,
                                  alpha = pars$alpha,
                                  eta = pars$eta),
        time == 0)
      Phi_j <- pd$Phi
      Jp[, pos] <- mu_j * Phi_j
      Jp[, pos + 1L] <- mu_j * pd$dPhi_dlog_tau
      Jp[, pos + 2L] <- mu_j * pd$dPhi_dgamma
      Jp[, pos + 3L] <- mu_j * pd$dPhi_dalpha
      Jp[, pos + 4L] <- mu_j * pd$dPhi_deta
      pos <- pos + 5L
    } else {
      t_half_j <- exp(pars$log_t_half)
      pd <- .hzr_zero_at_origin(
        .hzr_phase_derivatives(time, t_half = t_half_j,
                               nu = pars$nu, m = pars$m,
                               type = ph$type),
        time == 0)
      Phi_j <- pd$Phi
      Jp[, pos] <- mu_j * Phi_j
      Jp[, pos + 1L] <- mu_j * pd$dPhi_dlog_thalf
      Jp[, pos + 2L] <- mu_j * pd$dPhi_dnu
      Jp[, pos + 3L] <- mu_j * pd$dPhi_dm
      pos <- pos + 4L
    }

    # Covariate betas
    n_beta <- covariate_counts[[nm]]
    if (n_beta > 0L && !is.null(x_list[[nm]])) {
      x_phase <- x_list[[nm]]
      for (k in seq_len(n_beta)) {
        Jp[, pos] <- x_phase[, k] * mu_j * Phi_j
        pos <- pos + 1L
      }
    } else if (n_beta > 0L) {
      pos <- pos + n_beta
    }

    J_list[[nm]] <- Jp
  }

  if (per_phase) {
    return(J_list)
  }
  Reduce(`+`, J_list)
}

# ---------------------------------------------------------------------------
# Numeric jacobian fallback for exp / loglogistic / lognormal
# ---------------------------------------------------------------------------
#
# Rather than hand-code each distribution's closed form, we differentiate the
# prediction function numerically through the existing single-distribution
# cumhaz/survival formulas in predict.hazard().  The prediction function is
# built once per call and returns a length-n vector for any candidate theta.

#' Numeric Jacobian of a single-distribution prediction w.r.t. theta
#'
#' @param predict_fn Function(theta) -> numeric vector of length n.
#' @param theta MLE parameter vector.
#' @return Numeric n x p Jacobian.
#' @keywords internal
.hzr_predict_jacobian_numeric <- function(predict_fn, theta) {
  if (requireNamespace("numDeriv", quietly = TRUE)) {
    return(numDeriv::jacobian(predict_fn, theta))
  }
  eps <- (.Machine$double.eps) ^ (1 / 3)
  p <- length(theta)
  fit <- predict_fn(theta)
  n <- length(fit)
  J <- matrix(0, nrow = n, ncol = p)
  for (j in seq_len(p)) {
    h <- eps * max(abs(theta[j]), 1)
    tp <- theta
    tm <- theta
    tp[j] <- tp[j] + h
    tm[j] <- tm[j] - h
    J[, j] <- (predict_fn(tp) - predict_fn(tm)) / (2 * h)
  }
  J
}

# ---------------------------------------------------------------------------
# Delta-method sandwich + scale transform
# ---------------------------------------------------------------------------

#' Per-row standard errors via the delta method
#'
#' @param J Jacobian (n x p).
#' @param vcov p x p variance-covariance matrix.
#' @return Numeric vector of length n.
#' @keywords internal
.hzr_predict_se_from_jacobian <- function(J, vcov) {
  JV <- J %*% vcov
  se <- sqrt(pmax(rowSums(JV * J), 0))
  se
}

#' Apply a scale transform + back-transform for CLs
#'
#' @param fit Point estimate (numeric vector length n).
#' @param se_nat SE on the natural scale (numeric vector length n).
#' @param level Confidence level.
#' @param scale One of "natural", "log", "loglog_survival".
#' @return data.frame with columns fit, se.fit, lower, upper.
#' @keywords internal
.hzr_predict_cl_from_se <- function(fit, se_nat, level, scale) {
  alpha <- 1 - level
  z <- stats::qnorm(1 - alpha / 2)

  lower <- rep(NA_real_, length(fit))
  upper <- rep(NA_real_, length(fit))

  if (scale == "natural") {
    lower <- fit - z * se_nat
    upper <- fit + z * se_nat
  } else if (scale == "log") {
    # eta > 0 required; any non-positive fit gets NA CLs.
    pos <- is.finite(fit) & fit > 0
    se_log <- ifelse(pos, se_nat / abs(fit), NA_real_)
    lower[pos] <- fit[pos] * exp(-z * se_log[pos])
    upper[pos] <- fit[pos] * exp(z * se_log[pos])
  } else if (scale == "loglog_survival") {
    # fit is S = exp(-H); se_nat is the SE of H (not S).  Build CLs on
    # log(-log S) = log H.
    #   S_lwr = exp(-H * exp(+z * se(log H)))
    #   S_upr = exp(-H * exp(-z * se(log H)))
    # The caller passes `fit = S` and `se_nat = se(H)`; we reconstruct
    # H = -log(S) to compute se(log H) = se(H) / H.
    H <- -log(pmin(pmax(fit, .Machine$double.xmin), 1))
    pos <- is.finite(H) & H > 0
    se_logH <- ifelse(pos, se_nat / H, NA_real_)
    lower[pos] <- exp(-H[pos] * exp(z * se_logH[pos]))
    upper[pos] <- exp(-H[pos] * exp(-z * se_logH[pos]))
  } else if (scale == "logit_survival") {
    # SAS HAZPRED's survival CL: build on the logit of cumulative incidence,
    # Z = logit(1 - S) = log(e^H - 1), with se(Z) = se(H) / (1 - S), then
    # back-transform S = 1 / (e^Z + 1).  `fit` is S = exp(-H); `se_nat` is
    # se(H).  (Reproduces hzp_calc_srv_CL.c.)
    H <- -log(pmin(pmax(fit, .Machine$double.xmin), 1))
    Fc <- 1 - fit
    pos <- is.finite(H) & H > 0 & Fc > 0
    Z <- ifelse(pos, log(expm1(H)), NA_real_)
    seZ <- ifelse(pos, se_nat / Fc, NA_real_)
    # S = 1 / (e^Z + 1) = plogis(-Z); use plogis for a numerically stable
    # logistic back-transform (avoids exp() overflow at large |Z +/- z*seZ|).
    lower[pos] <- stats::plogis(-(Z[pos] + z * seZ[pos]))
    upper[pos] <- stats::plogis(-(Z[pos] - z * seZ[pos]))
  } else {
    stop("Unknown CL scale: '", scale, "'.", call. = FALSE)
  }

  data.frame(fit = fit, se.fit = se_nat, lower = lower, upper = upper)
}

# ---------------------------------------------------------------------------
# Free-parameter vcov helper (shared by aggregate and decomposed se.fit paths)
# ---------------------------------------------------------------------------

#' A Weibull fit's parameters with log(mu) in place of mu (#566)
#'
#' Predictions read a Weibull fit on this scale. Where the fit recorded that
#' mu, or its variance, cannot be represented (`$fit$log_scale$needed`), the
#' stored log-scale estimate and covariance are used, provided they still
#' agree with `$fit$theta` (an object whose theta was edited is read from its
#' theta). Otherwise they are derived from theta and the natural-scale vcov:
#' `log(mu)`, and `D V D` with `D = diag(1 / mu, 1, ...)`, formed by dividing
#' mu's row and column by mu so that `1 / mu^2` is never formed.
#' @return `list(theta, vcov, stored)`; `vcov` is `NULL` when there is none.
#' @noRd
.hzr_weibull_log_scale <- function(object) {
  theta <- unname(object$fit$theta)
  ls <- object$fit$log_scale
  stored <- isTRUE(ls$needed) && length(ls$theta) == length(theta) &&
    isTRUE(all(unname(ls$theta)[-1L] == theta[-1L])) &&
    identical(exp(unname(ls$theta)[[1L]]), theta[[1L]]) &&
    is.finite(ls$theta[[1L]])
  if (stored) {
    v <- ls$vcov
    if (is.matrix(v)) dimnames(v) <- NULL
    return(list(theta = unname(ls$theta), vcov = v, stored = TRUE))
  }
  v <- object$fit$vcov
  if (is.matrix(v) && nrow(v) == length(theta) && ncol(v) == length(theta)) {
    # Divided by mu twice, not by mu^2: 1 / mu^2 overflows for mu below about
    # 1e-154, where var(mu) / mu^2 is an ordinary number.
    v[1L, ] <- v[1L, ] / theta[[1L]]
    v[, 1L] <- v[, 1L] / theta[[1L]]
  }
  list(theta = c(log(theta[[1L]]), theta[-1L]), vcov = v, stored = FALSE)
}

#' Which variances overflowed or underflowed (#566)
#'
#' `TRUE` for a variance that is `NaN`, infinite, or below the smallest normal
#' double. `NA` is `FALSE`: that is how a fixed or masked parameter is marked.
#' @param d Numeric vector of variances, a vcov diagonal.
#' @return Logical vector, never `NA`.
#' @noRd
.hzr_variance_unrepresentable <- function(d) {
  # A negative variance is not an overflow or underflow; .hzr_free_vcov()
  # names it separately.
  is.nan(d) | is.infinite(d) |
    (!is.na(d) & d >= 0 & d < .Machine$double.xmin)
}

#' Which parameters a Weibull prediction depends on (#566)
#'
#' Read off the prediction's form, not the Jacobian's values. The relative
#' hazard and linear predictor never read mu or nu; a coefficient is unused
#' only where its covariate is 0 in every row.
#' @return Logical vector of length `p`.
#' @noRd
.hzr_weibull_used <- function(type, x, p) {
  used <- rep(TRUE, p)
  if (!type %in% c("cumulative_hazard", "survival")) used[1:2] <- FALSE
  if (p > 2L) {
    used[3:p] <- if (is.null(x)) FALSE else colSums(is.na(x) | x != 0) > 0
  }
  used
}

#' Which parameters each phase of a multiphase prediction depends on (#566)
#'
#' A phase depends on its own shape slots, and on each of its coefficients
#' whose covariate is not 0 in every row. The walk follows
#' .hzr_predict_jacobian_multiphase(). If it does not account for exactly `p`
#' parameters, every parameter counts as used, which withholds rather than
#' drops.
#' @return Named list of logical vectors of length `p`, one per phase.
#' @noRd
.hzr_multiphase_used <- function(phases, covariate_counts, x_list, p) {
  out <- list()
  pos <- 1L
  for (nm in names(phases)) {
    u <- rep(FALSE, p)
    n_shape <- switch(phases[[nm]]$type, constant = 1L, g3 = 5L, 4L)
    u[pos:(pos + n_shape - 1L)] <- TRUE
    pos <- pos + n_shape
    n_beta <- covariate_counts[[nm]]
    if (n_beta > 0L) {
      x <- x_list[[nm]]
      if (!is.null(x)) {
        u[pos:(pos + n_beta - 1L)] <- colSums(is.na(x) | x != 0) > 0
      }
      pos <- pos + n_beta
    }
    out[[nm]] <- u
  }
  if (pos - 1L != p) {
    out <- lapply(out, function(u) rep(TRUE, p))
  }
  out
}

#' Whether a vcov has the shape .hzr_free_vcov() can use
#' @noRd
.hzr_vcov_shape_ok <- function(vcov_mat, p) {
  !is.null(vcov_mat) && is.matrix(vcov_mat) &&
    nrow(vcov_mat) == p && ncol(vcov_mat) == p
}

#' Vcov submatrix for the delta-method sandwich
#'
#' Restricts the sandwich to the parameters the prediction uses. A parameter
#' held fixed (`fixed`, from the fit's `fixed_mask`; e.g. `fixed = "shapes"`)
#' with an NA row is dropped as known. (The CoE-conserved `log_mu` is one in
#' an object saved before #652 whose full-information recompute failed; the
#' caller warns. A fit made since has no vcov in that case.) A fixed one with
#' a variance, such as a shape a g3 constraint derives, stays in. An NA
#' variance on a parameter that is NOT fixed was masked by `.hzr_safe_solve()`
#' as non-positive: it withholds the standard error if the prediction uses
#' it (#586). Returns `NULL` (with a warning) when CLs cannot be computed.
#' Shared by the aggregate and decomposed se.fit paths.
#'
#' @param vcov_mat The fitted vcov (or NULL / wrong shape).
#' @param p Length of the parameter vector.
#' @param unused Indices of parameters the prediction does not depend on, by
#'   the prediction's form (`.hzr_weibull_used()`, `.hzr_multiphase_used()`),
#'   never read off numeric zeros in the Jacobian. They are dropped exactly,
#'   whatever their variance.
#' @param fixed Logical, `TRUE` for a parameter held fixed in the fit, or
#'   `NULL` when nothing is fixed (every single-distribution fit).
#' @param param_names Names for the warning, or `NULL`.
#' @return `list(vcov_use, free_idx)`, or `NULL` if unusable.
#' @keywords internal
.hzr_free_vcov <- function(vcov_mat, p, unused = integer(0), fixed = NULL,
                           param_names = NULL) {
  if (!.hzr_vcov_shape_ok(vcov_mat, p)) {
    warning("Variance-covariance matrix is unavailable; ",
            "standard errors and CLs will be NA.", call. = FALSE)
    return(NULL)
  }
  is_fixed <- if (length(fixed) == p) as.logical(fixed) %in% TRUE else
    rep(FALSE, p)
  # The sandwich runs over these: neither unused by the prediction nor fixed
  # without a variance. A shape a g3 constraint derives from the others is
  # fixed in fixed_mask but carries its delta-method variance and
  # covariances (#325), and the Jacobian treats it as its own column, so it
  # stays in; dropping it lost the constraint's chain-rule term.
  d_all <- diag(vcov_mat)
  known <- which(is_fixed & is.na(d_all) & !is.nan(d_all))
  free_idx <- setdiff(seq_len(p), union(unused, known))
  # A fixed or masked parameter carries an NA variance and is dropped from the
  # sandwich below. A variance that overflowed or underflowed is not that. A
  # Weibull mu's variance carries mu^2: it is Inf for mu near exp(600), and
  # subnormal or 0 for mu near exp(-400), while its covariances are still
  # ordinary numbers. Dropping such a parameter computed the standard error
  # as if it were known exactly, and keeping a variance of 0 loses the
  # sandwich's positive term; both gave finite, wrong standard errors (#566).
  d <- diag(vcov_mat)[free_idx]
  # An NA here is not a fixed parameter: .hzr_safe_solve() masks a
  # non-positive variance with NA, the same mark. Dropping it computed the
  # standard error as if the parameter were known exactly (#586).
  masked <- free_idx[is.na(d) & !is.nan(d)]
  if (length(masked)) {
    nms <- if (length(param_names) == p) param_names[masked] else
      paste0("par", masked)
    warning("Variance-covariance matrix has no variance for an estimated ",
            "parameter (", paste(nms, collapse = ", "), "): it was masked ",
            "as non-positive when the Hessian was inverted; standard errors ",
            "and CLs will be NA.", call. = FALSE)
    return(NULL)
  }
  # A negative variance is a different fault: the covariance is not positive
  # definite (possible after the Weibull back-transform when the internal one
  # is indefinite). Name it; main returned an SE of 0 there.
  if (any(!is.na(d) & d < 0)) {
    warning("Variance-covariance matrix has a negative variance, so it is not ",
            "positive definite; standard errors and CLs will be NA.",
            call. = FALSE)
    return(NULL)
  }
  # A variance that overflowed or underflowed is not that either. A Weibull
  # mu's variance carries mu^2: it is Inf for mu near exp(600), and subnormal
  # or 0 for mu near exp(-400), while its covariances are still ordinary
  # numbers (#566).
  if (any(.hzr_variance_unrepresentable(d))) {
    warning("Variance-covariance matrix has a variance that cannot be ",
            "represented (it overflowed or underflowed, as for a parameter ",
            "far outside the usual range); standard errors and CLs will be ",
            "NA. Centre or rescale the covariates and refit.", call. = FALSE)
    return(NULL)
  }
  vcov_use <- vcov_mat[free_idx, free_idx, drop = FALSE]
  # Unused and fixed parameters are already out, so an infinite or NA
  # covariance here is one the prediction reads (#587 item 1).
  if (!all(is.finite(vcov_use))) {
    warning("Variance-covariance matrix has a covariance that is not finite ",
            "among the parameters this prediction uses; standard errors and ",
            "CLs will be NA.", call. = FALSE)
    return(NULL)
  }
  # A positive diagonal does not make a covariance: an indefinite one gave a
  # negative quadratic form, clamped to an SE of 0, or a positive one that is
  # no variance (#586). Screened on the correlation scale, so the tolerance
  # does not depend on the parameters' units.
  if (length(free_idx) > 0L) {
    s <- sqrt(diag(vcov_use))
    e <- eigen(vcov_use / outer(s, s), symmetric = TRUE,
               only.values = TRUE)$values
    if (min(e) < -length(e) * .Machine$double.eps * max(abs(e))) {
      warning("Variance-covariance matrix is not positive definite over the ",
              "parameters this prediction uses (the fit's Hessian was not at ",
              "a proper maximum); standard errors and CLs will be NA.",
              call. = FALSE)
      return(NULL)
    }
  }
  list(vcov_use = vcov_use, free_idx = free_idx)
}

#' Warn when a failed CoE recompute leaves a phase's variance out (#586)
#'
#' Reached only by an object saved before #652: a fit made since has no vcov
#' when the recompute fails, and the caller returns before this. In such an
#' object the conserved `log_mu` is held fixed in `fixed_mask` and dropped
#' from the sandwich, and the object does not record which position it is.
#' @noRd
.hzr_warn_conserved_variance <- function(object) {
  if ("conserved_phase_variance" %in% object$degraded) {
    warning("Conservation of Events could not recompute the conserved ",
            "phase's variance for this fit, so these standard errors leave ",
            "it out and may be wrong in either direction. Refit with this ",
            "version, which reports none in this case.", call. = FALSE)
  }
  invisible(NULL)
}

# Like the warning above, reached only by an object saved before #652. When
# the failed recompute leaves a prediction reading no estimated
# parameter at all -- the conserved phase alone -- its SE is unknown, and the
# empty sandwich would report it as exactly 0 (#586). Only a decomposed
# component can: CoE applies with two or more phases, no phase's log_mu can
# be fixed, so a total always reads a free one.
.hzr_conserved_nothing_left <- function(object, free_idx) {
  "conserved_phase_variance" %in% object$degraded && length(free_idx) == 0L
}
.hzr_conserved_nothing_left_msg <- paste0(
  "This prediction reads no estimated parameter whose variance is known: ",
  "the conserved phase's variance could not be recomputed. Standard errors ",
  "and CLs will be NA."
)

# ---------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------

#' Compute point predictions + delta-method CLs
#'
#' Dispatched from predict.hazard() when `se.fit = TRUE`.
#'
#' DELTA-METHOD TARGET
#' -------------------
#' The quantity we actually differentiate depends on the prediction type and
#' the CL scale the type uses:
#'
#'   type = "cumulative_hazard" -> target = H, log-scale CL
#'   type = "survival"          -> target = H, log-log-survival CL
#'                                 (final `fit` is exp(-H); reported
#'                                 `se.fit` is S * se(H), the SE of S)
#'   type = "hazard"            -> target = exp(eta) (single-dist only),
#'                                 log-scale CL
#'   type = "linear_predictor"  -> target = eta, natural-scale CL
#'
#' The caller supplies `diff_fn(theta)` that returns the target vector of
#' length n.  For Weibull and multiphase we build J analytically; for
#' exp / loglogistic / lognormal we fall through to a numeric jacobian of
#' `diff_fn`.
#'
#' @param object Fitted `hazard` object.
#' @param type One of "hazard", "linear_predictor", "survival",
#'   "cumulative_hazard".
#' @param time Numeric prediction times or NULL (for type = "hazard" /
#'   "linear_predictor").
#' @param x Design matrix (single-distribution) or NULL.  Ignored for
#'   multiphase; use `x_list` instead.
#' @param x_list Named list of per-phase design matrices (multiphase only).
#' @param cov_counts Named integer covariate counts (multiphase only).
#' @param phases Named list of `hzr_phase` objects (multiphase only).
#' @param level Confidence level (default 0.95).
#' @param diff_fn Required function(theta) -> numeric vector of length n
#'   returning the delta-method target (H, exp(eta), or eta depending on
#'   `type`).  Used for the point estimate AND for the numeric jacobian
#'   fallback in exp / loglogistic / lognormal.
#' @param conf_type Survival CL transform: `"log-log"` (default, on
#'   `log(-log S)`) or `"logit"` (on `logit(1 - S)`, HAZPRED-compatible).
#'   Only consulted when `type == "survival"`.
#' @param average Logical; `TRUE` averages the rows at each distinct `time`
#'   (#731). The caller has checked `type` and `time`.
#' @return data.frame with columns `fit`, `se.fit`, `lower`, `upper` (with
#'   `time` and `n` first when `average`), and the "jacobian" attribute when
#'   the standard errors could be computed.
#' @keywords internal
.hzr_predict_with_se <- function(object, type, time = NULL,
                                   x = NULL, x_list = NULL,
                                   cov_counts = NULL, phases = NULL,
                                   level = 0.95, diff_fn,
                                   conf_type = c("log-log", "logit"),
                                   average = FALSE) {
  # Only survival CLs use conf_type; validate only then so an ignored value
  # (hazard / cumulative_hazard / linear_predictor) is not an error.
  if (type == "survival") conf_type <- match.arg(conf_type)

  theta <- object$fit$theta
  vcov_mat <- object$fit$vcov
  dist <- object$spec$dist
  # A Weibull fit is read with log(mu) in place of mu (#566): `diff_fn` and
  # the Jacobian take that scale, and so does the covariance.
  if (dist == "weibull") {
    lsc <- .hzr_weibull_log_scale(object)
    theta <- lsc$theta
    vcov_mat <- lsc$vcov
  }
  p <- length(theta)
  # Named as summary() names its coefficient rows: a single-distribution fit
  # stores an unnamed theta. A Weibull fit is read on the log(mu) scale
  # (#566), so its first parameter is named for that scale.
  param_names <- if (dist == "multiphase") {
    names(theta)
  } else {
    .hzr_parameter_names(theta = object$fit$theta, dist = dist,
                         p = if (is.null(object$data$x)) 0L else
                           ncol(object$data$x))
  }
  if (length(param_names) != p) param_names <- paste0("param_", seq_len(p))
  if (dist == "weibull") param_names[1L] <- "log(mu)"
  target <- diff_fn(theta)

  # --- Build Jacobian of the delta-method target ---------------------------
  # Built before the vcov is screened, so the screen knows which parameters
  # this prediction depends on (#566).
  jacobian <- function() {
    if (dist == "weibull") {
      .hzr_predict_jacobian_weibull(type, theta, time, x, p,
                                    n = length(target))
    } else if (dist == "multiphase") {
      # The analytic multiphase Jacobian is for the cumulative hazard; the
      # instantaneous hazard has no analytic Jacobian here, so fall back to
      # a numeric Jacobian of its evaluator. (linear_predictor is rejected
      # upstream for multiphase.)
      if (type == "hazard") {
        .hzr_predict_jacobian_numeric(diff_fn, theta)
      } else {
        .hzr_predict_jacobian_multiphase(theta, time, phases,
                                          cov_counts, x_list, p)
      }
    } else {
      .hzr_predict_jacobian_numeric(diff_fn, theta)
    }
  }
  # An absent or wrong-sized vcov withholds every SE; say so before paying
  # for a Jacobian.
  if (.hzr_vcov_shape_ok(vcov_mat, p)) {
    J <- jacobian()
    # A parameter this prediction does not depend on, by its form: a Weibull
    # mu or nu for the relative hazard and linear predictor, or a coefficient
    # whose covariate is 0 in every row of newdata. Its variance, representable
    # or not, cannot change the standard error, so it is dropped exactly
    # rather than withholding it. Read off the form, not J's values: a column
    # can be zero numerically (exp(eta) underflowing, mu * time == 1) where
    # the prediction still depends on that parameter (#566).
    used <- if (dist == "weibull") {
      .hzr_weibull_used(type, x, p)
    } else if (dist == "multiphase") {
      Reduce(`|`, .hzr_multiphase_used(phases, cov_counts, x_list, p))
    } else {
      rep(TRUE, p)
    }
    fv <- .hzr_free_vcov(vcov_mat, p, unused = which(!used),
                         fixed = object$fit$fixed_mask,
                         param_names = param_names)
  } else {
    fv <- .hzr_free_vcov(vcov_mat, p)
  }
  surv_scale <- if (type == "survival") {
    if (conf_type == "logit") "logit_survival" else "loglog_survival"
  }
  fit <- if (type == "survival") exp(-target) else target
  if (is.null(fv)) {
    if (average) {
      grp <- .hzr_average_groups(time)
      fit <- as.numeric(rowsum(fit, grp$idx, reorder = TRUE)) / grp$n
    }
    na_vec <- rep(NA_real_, length(fit))
    res <- data.frame(fit = fit, se.fit = na_vec,
                      lower = na_vec, upper = na_vec)
    if (average) res <- data.frame(time = grp$time, n = grp$n, res)
    return(res)
  }
  .hzr_warn_conserved_variance(object)
  vcov_use <- fv$vcov_use
  free_idx <- fv$free_idx

  # Restrict J to the free columns so the sandwich dimensions match.
  J <- J[, free_idx, drop = FALSE]

  # The Jacobian of `fit` on its own scale, for the "jacobian" attribute and
  # the average (#731). The target of a survival prediction is H, and
  # dS/dtheta = -S * dH/dtheta, row by row.
  J_fit <- if (type == "survival") -fit * J else J
  dimnames(J_fit) <- list(NULL, param_names[free_idx])
  vcov_use <- unname(vcov_use)

  if (average) {
    return(.hzr_predict_average(fit, J_fit, vcov_use, time, type, level,
                                surv_scale))
  }

  # --- Sandwich -------------------------------------------------------------
  se_target <- .hzr_predict_se_from_jacobian(J, vcov_use)

  # --- Scale transform -----------------------------------------------------
  res <- if (type == "survival") {
    res <- .hzr_predict_cl_from_se(fit, se_target, level, surv_scale)
    # The limits need se(H); the reported SE is of `fit` = S itself.
    # dS/dH = -S, so se(S) = S * se(H), as summary.survfit's std.err.
    res$se.fit <- fit * se_target
    res
  } else if (type == "cumulative_hazard" || type == "hazard") {
    .hzr_predict_cl_from_se(target, se_target, level, "log")
  } else if (type == "linear_predictor") {
    .hzr_predict_cl_from_se(target, se_target, level, "natural")
  } else {
    stop("Unknown prediction type '", type, "' for se.fit.", call. = FALSE)
  }
  .hzr_with_jacobian(res, J_fit, vcov_use)
}

# The "jacobian" attribute of an se.fit result (#731): the Jacobian of `fit`
# over the parameters the sandwich used, that sandwich's vcov block, and
# their names. Attached only where a standard error was computed.
.hzr_with_jacobian <- function(res, J_fit, vcov_use) {
  # Selecting, reordering or binding the result's rows keeps the attribute
  # as it is (#733 review). J carries the result's row names, and `fit` and
  # `se.fit` are kept as it was returned, so hzr_jacobian() can realign J to
  # the rows a caller holds and refuse rows it cannot vouch for.
  rownames(J_fit) <- rownames(res)
  attr(res, "jacobian") <- list(J = J_fit, vcov = vcov_use,
                                # character(0), not NULL, when the
                                # prediction depends on no parameter (#770).
                                names = as.character(colnames(J_fit)),
                                fit = res$fit, se.fit = res$se.fit)
  res
}

# The distinct prediction times, sorted, each row's position among them and
# the number of rows at each. rowsum(reorder = TRUE) returns its groups in
# the same sorted order.
.hzr_average_groups <- function(time) {
  ut <- sort(unique(time))
  idx <- match(time, ut)
  list(time = ut, idx = idx, n = tabulate(idx, nbins = length(ut)))
}

#' Mean prediction per distinct time with its delta-method SE (#731)
#'
#' The mean of the rows' predictions at each time, `fbar`, has gradient
#' `g = colMeans(J_fit)` over those rows, so `se(fbar) = sqrt(g' V g)`. A
#' cumulative hazard takes log-scale limits. A mean survival `Sbar` takes its
#' limits on the `conf.type` scale through `H* = -log(Sbar)`, whose standard
#' error is `se(Sbar) / Sbar`; with one row that is the per-row arithmetic.
#'
#' @param fit Per-row predictions on their own scale.
#' @param J_fit Jacobian of `fit` over the free parameters (n x k).
#' @param vcov_use The matching k x k vcov block.
#' @param time Per-row prediction times.
#' @param type `"survival"` or `"cumulative_hazard"`.
#' @param level Confidence level.
#' @param surv_scale CL scale for survival, or NULL.
#' @return `data.frame(time, n, fit, se.fit, lower, upper)` with the
#'   "jacobian" attribute, one Jacobian row per time.
#' @keywords internal
#' @noRd
.hzr_predict_average <- function(fit, J_fit, vcov_use, time, type, level,
                                 surv_scale) {
  grp <- .hzr_average_groups(time)
  fbar <- as.numeric(rowsum(fit, grp$idx, reorder = TRUE)) / grp$n
  G <- rowsum(J_fit, grp$idx, reorder = TRUE) / grp$n
  dimnames(G) <- list(NULL, colnames(J_fit))
  se_bar <- .hzr_predict_se_from_jacobian(G, vcov_use)
  res <- if (type == "survival") {
    # se(H*) = se(Sbar) / Sbar has no value where Sbar underflowed to 0.
    se_h <- ifelse(fbar > 0, se_bar / fbar, NA_real_)
    r <- .hzr_predict_cl_from_se(fbar, se_h, level, surv_scale)
    r$se.fit <- se_bar
    r
  } else {
    .hzr_predict_cl_from_se(fbar, se_bar, level, "log")
  }
  res <- data.frame(time = grp$time, n = grp$n, res)
  .hzr_with_jacobian(res, G, vcov_use)
}

#' Per-phase + total cumulative-hazard predictions with delta-method CLs
#'
#' Long-format companion to [.hzr_predict_with_se()] for multiphase models under
#' `decompose = TRUE`. Computes log-scale CLs for the total cumulative hazard
#' and for each phase's additive contribution `H_j(t) = mu_j(x) Phi_j(t)`.
#' Per-phase CLs use only that phase's parameter block, so they do NOT sum to
#' the total CL (cross-phase covariance contributes only to the total).
#'
#' @param object Fitted multiphase `hazard` object.
#' @param time Numeric prediction times (length n).
#' @param x_list Named list of per-phase design matrices.
#' @param cov_counts Named integer covariate counts.
#' @param phases Named list of `hzr_phase` objects.
#' @param level Confidence level.
#' @return Long `data.frame(time, component, fit, se.fit, lower, upper)`;
#'   `component` is an ordered factor with levels `c("total", names(phases))`.
#' @keywords internal
.hzr_predict_with_se_decomposed <- function(object, time, x_list,
                                             cov_counts, phases,
                                             level = 0.95) {
  theta <- object$fit$theta
  p <- length(theta)
  components <- c("total", names(phases))

  # Point estimates: total + per-phase cumulative hazard.
  ph <- .hzr_multiphase_cumhaz(time, theta, phases, cov_counts, x_list,
                               per_phase = TRUE)
  fit_by_comp <- c(list(total = ph$total),
                   stats::setNames(lapply(names(phases), function(nm) ph[[nm]]),
                                   names(phases)))

  make_long <- function(cl_list) {
    rows <- lapply(components, function(cmp) {
      data.frame(time = time, component = cmp,
                 fit = cl_list[[cmp]]$fit, se.fit = cl_list[[cmp]]$se.fit,
                 lower = cl_list[[cmp]]$lower, upper = cl_list[[cmp]]$upper,
                 stringsAsFactors = FALSE)
    })
    res <- do.call(rbind, rows)
    res$component <- factor(res$component, levels = components, ordered = TRUE)
    rownames(res) <- NULL
    res
  }

  na_cl_of <- function(cmp) {
    n <- length(time)
    data.frame(fit = fit_by_comp[[cmp]], se.fit = rep(NA_real_, n),
               lower = rep(NA_real_, n), upper = rep(NA_real_, n))
  }

  vcov_mat <- object$fit$vcov
  if (!.hzr_vcov_shape_ok(vcov_mat, p)) {
    .hzr_free_vcov(vcov_mat, p)  # warns
    na_cl <- lapply(components, na_cl_of)
    names(na_cl) <- components
    return(make_long(na_cl))
  }

  # Per-phase Jacobians; the total is their sum.
  J_list <- .hzr_predict_jacobian_multiphase(theta, time, phases, cov_counts,
                                             x_list, p, per_phase = TRUE)
  J_by_comp <- c(list(total = Reduce(`+`, J_list)), J_list)
  used_list <- .hzr_multiphase_used(phases, cov_counts, x_list, p)
  used_by_comp <- c(list(total = Reduce(`|`, used_list)), used_list)

  # Screen the vcov per component, against the parameters that component
  # depends on (#566): a bad variance in one phase's block withholds that
  # phase's SE and the total's, not every phase's. Every warning of
  # .hzr_free_vcov() is followed by a NULL return, so catching it loses
  # nothing; the distinct messages are raised once below.
  cl_list <- lapply(components, function(cmp) {
    J <- J_by_comp[[cmp]]
    fv <- tryCatch(.hzr_free_vcov(vcov_mat, p,
                                  unused = which(!used_by_comp[[cmp]]),
                                  fixed = object$fit$fixed_mask,
                                  param_names = names(theta)),
                   warning = function(w) conditionMessage(w))
    if (!is.list(fv)) {
      return(list(cl = na_cl_of(cmp), msg = fv))
    }
    if (.hzr_conserved_nothing_left(object, fv$free_idx)) {
      return(list(cl = na_cl_of(cmp), msg = .hzr_conserved_nothing_left_msg))
    }
    se <- .hzr_predict_se_from_jacobian(J[, fv$free_idx, drop = FALSE],
                                        fv$vcov_use)
    list(cl = .hzr_predict_cl_from_se(fit_by_comp[[cmp]], se, level, "log"),
         msg = character(0))
  })
  msgs <- unique(unlist(lapply(cl_list, `[[`, "msg")))
  for (m in msgs) warning(m, call. = FALSE)
  .hzr_warn_conserved_variance(object)
  cl_list <- lapply(cl_list, `[[`, "cl")
  names(cl_list) <- components
  make_long(cl_list)
}
