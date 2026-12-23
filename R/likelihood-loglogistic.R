#' @importFrom stats optim
#' @keywords internal
NULL

# likelihood-loglogistic.R -- Log-logistic parametric hazard likelihood, gradient, and optimizer
#
# MODEL
# -----
# Log-logistic proportional-odds model (commonly used in actuarial work):
#
#   h(t | x)  = alpha beta t^(beta-1) exp(eta) / (1 + alpha t^beta exp(eta))   hazard
#   H(t | x)  = log(1 + alpha t^beta exp(eta))               cumulative hazard
#   S(t | x)  = 1 / (1 + alpha t^beta exp(eta))              survival
#
# where alpha > 0 (scale), beta > 0 (shape), eta = x beta (linear predictor).
#
# When beta = 1, the hazard function is monotone decreasing.  When beta > 1 it
# has a single interior maximum (unimodal), which makes the log-logistic
# useful for modelling failure rates that rise then fall over time.
#
# THETA LAYOUT
# ------------
#   theta[1]   = log(alpha)   (unconstrained; alpha recovered via exp())
#   theta[2]   = log(beta)   (unconstrained; beta recovered via exp())
#   theta[3:p] = beta_coef   (covariate coefficients; unrestricted)
#
# KEY GRADIENT NOTE
# -----------------
# Let pw_i = term_i / (1 + term_i) where term_i = alpha t_i^beta exp(eta_i)
# and let w_i = (1 + delta_i) * pw_i  (events get weight 2, censored get 1).
#
#   dL/d(log alpha) = sum(delta) - sum(w)
#   dL/d(log beta) = sum(delta) + beta * [sum(delta * log t) - sum(w * log t)]
#   dL/dbeta_j     = t(X) %*% (delta - w)
#
# The (1+delta) weighting arises because events contribute both log h(t) and
# log S(t), each of which depends on log(1 + term).  Censored observations
# contribute only log S(t).
#
# FUNCTIONS
# ---------
#   .hzr_logl_loglogistic()     -- log-likelihood (optionally returning gradient)
#   .hzr_gradient_loglogistic() -- analytical score vector
#   .hzr_optim_loglogistic()    -- unconstrained BFGS wrapper

# Log-Logistic Parametric Hazard Likelihood
#
# Evaluate the log-likelihood and its derivatives for log-logistic hazard models.
# The log-logistic distribution is more flexible than exponential with separate
# scale (alpha) and shape (beta) parameters.

#' Log-likelihood for log-logistic hazard with covariates
#'
#' Computes the log-likelihood for right-censored data under the log-logistic
#' parametric hazard model with optional linear-predictor covariates.
#'
#' @param theta Vector of parameters:
#'   theta\[1\] = log(alpha) where alpha > 0 is the scale parameter
#'   theta\[2\] = log(beta) where beta > 0 is the shape parameter
#'   theta\[3:length\]: Covariate coefficients (linear on log-scale of cumulative hazard)
#'
#' @param time Numeric vector of follow-up times (n)
#' @param status Numeric vector of event indicators: 1 = event, 0 = censored (n)
#' @param time_lower Optional numeric vector. For status 0/1 rows it is the
#'   counting-process entry (left-truncation) time, used where
#'   \code{time_lower < time}; for status 2 rows it is the interval lower
#'   bound. Defaults to time if NULL (no entry time).
#' @param time_upper Optional numeric upper bound vector for left/interval-censored rows.
#'   Defaults to time if NULL.
#' @param x Design matrix of covariates (n x p_coef); NULL for no covariates
#' @param return_gradient Logical; if TRUE, attach gradient vector as attribute
#'
#' @return Scalar log-likelihood value. If return_gradient = TRUE, gradient vector
#' is attached as attribute \code{"gradient"}.
#'
#' @details
#' The log-logistic hazard model is parameterized as:
#'
#' \deqn{h(t | x) = \frac{\alpha \beta t^{\beta - 1} \exp(\eta)}{1 + \alpha t^{\beta} \exp(\eta)}}
#'
#' where:
#' - \eqn{\alpha > 0} is scale parameter
#' - \eqn{\beta > 0} is shape parameter
#' - \eqn{\eta = x b} is covariate effect (linear on log-scale), with
#'   coefficient vector \eqn{b} = theta\[3:length\], not the shape \eqn{\beta}
#'
#' The survival function is:
#'
#' \deqn{S(t | x) = \frac{1}{1 + \alpha t^{\beta} \exp(\eta)}}
#'
#' The cumulative hazard is:
#'
#' \deqn{H(t | x) = \log(1 + \alpha t^{\beta} \exp(\eta))}
#'
#' The log-likelihood for right-censored data with entry times \eqn{s_i} is:
#'
#' \deqn{\ell(\theta) = \sum_{\delta_i = 1} [\log(\alpha \beta) + (\beta - 1)
#'   \log(t_i) + \eta_i - \log(1 + \alpha t_i^{\beta} \exp(\eta_i))] - \sum_{i}
#'   [\log(1 + \alpha t_i^{\beta} \exp(\eta_i)) -
#'   \log(1 + \alpha s_i^{\beta} \exp(\eta_i))]}
#'
#' that is, each status 0/1 row contributes \eqn{H(t_i) - H(s_i)}. The entry
#' time is \eqn{s_i} = time_lower where time_lower < time on status 0/1 rows,
#' and \eqn{s_i = 0} otherwise, where \eqn{H(0) = 0} and the entry term
#' vanishes.
#'
#' Reparameterization: theta\[1\] = log(alpha), theta\[2\] = log(beta)
#' avoids constrained optimization.
#'
#' Mixed censoring status coding:
#' - 1: exact event at time
#' - 0: right-censored at time
#' - -1: left-censored with upper bound time_upper \(or time\)
#' - 2: interval-censored in the interval \(time_lower, time_upper\)
#'
#' @noRd
.hzr_logl_loglogistic <- function(
    theta,
    time,
    status,
    time_lower = NULL,
    time_upper = NULL,
    x = NULL,
    weights = NULL,
    return_gradient = FALSE) {

  n <- length(time)

  # Default unit weights
  if (is.null(weights)) weights <- rep(1, n)

  # Extract parameters
  log_alpha <- theta[1]
  log_beta <- theta[2]
  alpha <- exp(log_alpha)  # Always positive
  beta <- exp(log_beta)    # Always positive

  # Covariate coefficients (if any)
  if (!is.null(x)) {
    if (is.null(attr(x, "dimnames")[[2]])) {
      colnames(x) <- paste0("beta_", seq_len(ncol(x)))
    }
    beta_coef <- theta[3:length(theta)]
    eta <- as.numeric(x %*% beta_coef)  # n-vector
  } else {
    eta <- rep(0, n)
  }

  lower <- if (is.null(time_lower)) time else time_lower
  upper <- if (is.null(time_upper)) time else time_upper

  if (any(status == 1 & time <= 0)) {
    return(Inf)
  }
  if (any(status %in% c(-1, 2) & upper <= 0)) {
    return(Inf)
  }
  if (any(status == 2) && any(lower[status == 2] >= upper[status == 2])) {
    return(Inf)
  }

  # Everything is computed from log(term), so a large term does not overflow
  # (#535): log(1 + term) is finite wherever log(term) is.
  log_term <- log_alpha + beta * log(time) + eta
  log_term_l <- log_alpha + beta * log(lower) + eta
  log_term_u <- log_alpha + beta * log(upper) + eta

  idx_event <- status == 1
  idx_right <- status == 0
  idx_left <- status == -1
  idx_interval <- status == 2

  # Exact event: w * log f = w * [log h + log S]
  # f(t|x) = alpha beta t^(beta-1) exp(eta) / (1 + alpha t^beta exp(eta))^2
  # log f  = log alpha + log beta + (beta-1) log t + eta - 2 log(1 + term)
  ll_event <- if (any(idx_event)) {
    sum(
      weights[idx_event] *
        (log_alpha + log_beta + (beta - 1) * log(time[idx_event]) +
           eta[idx_event] - 2 * .hzr_log1pexp(log_term[idx_event]))
    )
  } else {
    0
  }

  # Right-censored: w * log S = -w * log(1 + term)
  ll_right <- if (any(idx_right)) {
    -sum(weights[idx_right] * .hzr_log1pexp(log_term[idx_right]))
  } else {
    0
  }

  # Left-censored: w * log F = w * log(term/(1+term))
  ll_left <- if (any(idx_left)) {
    sum(weights[idx_left] *
          (log_term_u[idx_left] - .hzr_log1pexp(log_term_u[idx_left])))
  } else {
    0
  }

  # Interval-censored: w * log(F(u) - F(l)).
  # With a = log(term), F = plogis(a), and F(u) - F(l) is
  # F(u) * (1 - F(l)) * (1 - term(l) / term(u)), whose log does not lose the
  # difference when both F round to 1.
  ll_interval <- if (any(idx_interval)) {
    log_ratio <- beta * (log(lower[idx_interval]) - log(upper[idx_interval]))
    if (!isTRUE(all(log_ratio < 0))) return(Inf)
    sum(weights[idx_interval] *
          (stats::plogis(log_term_u[idx_interval], log.p = TRUE) +
             stats::plogis(-log_term_l[idx_interval], log.p = TRUE) +
             log(-expm1(log_ratio))))
  } else {
    0
  }

  # Counting-process entry (left truncation), as in the Weibull likelihood:
  # status 0/1 rows with time_lower < time contribute H(time) - H(start), so
  # each adds back w * H(start) = w * log(1 + term(start)).  Status -1/2 rows
  # keep start = 0; for status 2, time_lower is the interval lower bound.
  start_vec <- rep(0, n)
  if (!is.null(time_lower)) {
    epoch_idx <- status %in% c(0L, 1L) & time_lower < time
    start_vec[epoch_idx] <- time_lower[epoch_idx]
  }
  idx_start <- start_vec > 0
  ll_entry <- if (any(idx_start)) {
    sum(weights[idx_start] *
          .hzr_log1pexp(log_alpha + beta * log(start_vec[idx_start]) +
                          eta[idx_start]))
  } else {
    0
  }

  logl <- ll_event + ll_right + ll_left + ll_interval + ll_entry

  if (!is.finite(logl)) {
    return(Inf)
  }

  # If gradient requested, compute score vector
  if (return_gradient) {
    grad <- .hzr_gradient_loglogistic(
      theta = theta, time = time, status = status,
      time_lower = time_lower, time_upper = time_upper, x = x,
      weights = weights,
      eta = eta, alpha = alpha, beta = beta,
      log_alpha = log_alpha, log_beta = log_beta, term = exp(log_term)
    )
    attr(logl, "gradient") <- grad
  }

  logl
}

#' `log(1 + exp(a))` without overflow; past 100 the two differ by under 1e-43
#' @noRd
.hzr_log1pexp <- function(a) ifelse(a > 100, a, log1p(exp(a)))

#' `term / (1 + term)`, which is 1 where `term` overflows
#' @noRd
.hzr_odds_to_p <- function(term) {
  ifelse(is.infinite(term), 1, term / (1 + term))
}

#' Score vector (gradient of log-likelihood) for log-logistic
#'
#' Computes the score vector of the log-logistic log-likelihood w.r.t. all parameters.
#'
#' The log-likelihood, with term_i = alpha*t_i^beta*exp(eta_i), is:
#'   \eqn{L = \sum(\delta_i * [\log(\alpha) + \log(\beta) + (\beta-1)
#'   *\log(t_i) + \eta_i]) - \sum((1 + \delta_i) * \log(1 + term_i))}
#'
#' Let p_i = term_i / (1 + term_i) and w_i = (1 + delta_i) * p_i. An event
#' carries log(1 + term_i) twice, once from log h and once from log S.
#'
#' Derivatives (using chain rule and reparameterization):
#' dL/d(log alpha) = sum(delta_i) - sum(w_i)
#'
#' dL/d(log beta) = sum(delta_i)
#'                  + beta * (sum(delta_i * log(t_i)) - sum(w_i * log(t_i)))
#'
#' dL/db_j = sum(delta_i * x_ij) - sum(w_i * x_ij) = t(X) %*% (delta - w)
#'
#' @noRd
.hzr_gradient_loglogistic <- function(
    theta,
    time,
    status,
    time_lower = NULL,
    time_upper = NULL,
    x = NULL,
    weights = NULL,
    eta = NULL,
    alpha = NULL,
    beta = NULL,
    log_alpha = NULL,
    log_beta = NULL,
    term = NULL) {

  n <- length(time)
  p <- length(theta)
  grad <- numeric(p)

  # Default unit weights -- keep gradient consistent with the LL when weights
  # are omitted.
  if (is.null(weights)) weights <- rep(1, n)

  # Mixed censoring uses numerical gradient for robustness.
  if (any(status %in% c(-1, 2))) {
    return(.hzr_numeric_grad_loglogistic(theta, time, status, time_lower,
                                          time_upper, x, weights = weights))
  }

  # Recompute if not provided
  if (is.null(term) || is.null(alpha) || is.null(beta)) {
    log_alpha <- theta[1]
    log_beta <- theta[2]
    alpha <- exp(log_alpha)
    beta <- exp(log_beta)

    if (!is.null(x)) {
      beta_coef <- theta[3:length(theta)]
      eta <- as.numeric(x %*% beta_coef)
    } else {
      eta <- rep(0, n)
    }

    term <- exp(log_alpha + beta * log(time) + eta)
  }

  # pw_i = term_i / (1 + term_i), wm_i = weights_i * (1 + delta_i) * pw_i
  # (wm is the weighted Mills building block used in every derivative term.)
  pw <- .hzr_odds_to_p(term)
  w_status <- weights * status
  wm <- weights * (1 + status) * pw

  # dL/d(log alpha) = sum(w * delta) - sum(wm)
  grad[1] <- sum(w_status) - sum(wm)

  # dL/d(log beta) = sum(w * delta) + beta * [sum(w * delta * log t) - sum(wm * log t)]
  # Guard log(time): a legal right-censored time = 0 row has w_status = 0 and
  # wm = 0, but an unguarded log(0) = -Inf turns those into 0 * -Inf = NaN, which
  # would poison the entire summed log_beta gradient component.
  log_t <- log(pmax(time, .Machine$double.xmin))
  grad[2] <- sum(w_status) +
             beta * (sum(w_status * log_t) - sum(wm * log_t))

  # Entry term + w * log(1 + term_s), with term_s = alpha s^beta exp(eta) at
  # the entry time s.  Its derivatives are w * p_s * (1, beta * log s, x) with
  # p_s = term_s / (1 + term_s).  Rows without entry (s = 0) get p_s = 0 and
  # log s = 0 exactly, so they contribute 0 and never 0 * -Inf = NaN.
  start_vec <- rep(0, n)
  if (!is.null(time_lower)) {
    epoch_idx <- status %in% c(0L, 1L) & time_lower < time
    start_vec[epoch_idx] <- time_lower[epoch_idx]
  }
  idx_start <- start_vec > 0
  log_s <- ifelse(idx_start, log(pmax(start_vec, .Machine$double.xmin)), 0)
  term_s <- ifelse(idx_start, exp(log_alpha + beta * log_s + eta), 0)
  ws <- weights * .hzr_odds_to_p(term_s)
  grad[1] <- grad[1] + sum(ws)
  grad[2] <- grad[2] + beta * sum(ws * log_s)

  # dL/dbeta_j = t(X) %*% (w * delta - wm + ws)
  if (p > 2 && !is.null(x)) {
    residual <- w_status - wm + ws
    grad[3:p] <- as.numeric(crossprod(x, residual))
  }

  grad
}

#' Analytic Hessian of the log-logistic negative log-likelihood
#'
#' Returns the Hessian of the objective (negative log-likelihood) on the internal
#' \code{theta = (log alpha, log beta, beta_coef)} scale, matching
#' \code{numDeriv::hessian(objective)} so it can be used directly by
#' \code{.hzr_optim_generic()}.  Coverage mirrors the analytic gradient: event +
#' right-censored rows only; returns \code{NULL} for any left/interval-censored
#' row (\code{status \%in\% c(-1, 2)}) to request the numerical-Hessian fallback.
#'
#' With \code{term = alpha t^beta e^eta}, \code{p = term/(1+term)},
#' \code{u = (1, beta*log t, x)} and \code{D = w (1 + delta) p (1 - p)}, the
#' objective Hessian is \code{U' diag(D) U} plus a scalar
#' \code{beta * sum(w * log t * ((1+delta) p - delta))} added at the (log beta,
#' log beta) entry.
#'
#' @noRd
.hzr_hessian_loglogistic <- function(
    theta, time, status,
    time_lower = NULL, time_upper = NULL, x = NULL, weights = NULL) {

  n <- length(time)
  if (is.null(weights)) weights <- rep(1, n)

  # Coverage contract: closed form is event + right censored only.
  if (any(status %in% c(-1, 2))) {
    return(NULL)
  }

  log_alpha <- theta[1]
  log_beta <- theta[2]
  beta <- exp(log_beta)
  p <- length(theta)
  p_cov <- p - 2L
  # Fail loud on inconsistent theta/x: a silent has_cov = FALSE would zero the
  # covariate rows/cols and yield a conformant-but-wrong vcov.
  if (!is.null(x)) x <- as.matrix(x)
  n_x <- if (is.null(x)) 0L else NCOL(x)
  if (n_x != p_cov) {
    stop(".hzr_hessian_loglogistic(): ncol(x) (", n_x, ") must equal the number ",
         "of covariate parameters in theta (", p_cov, ").", call. = FALSE)
  }
  has_cov <- p_cov > 0L
  beta_coef <- if (has_cov) theta[3:p] else numeric(0)
  eta <- if (has_cov) as.numeric(x %*% beta_coef) else rep(0, n)

  log_t <- log(pmax(time, .Machine$double.xmin))
  term <- exp(log_alpha + beta * log_t + eta)
  pr <- .hzr_odds_to_p(term)
  delta <- as.numeric(status == 1)

  # Per-row design u = (1, beta*log t, x); diagonal weight D = w(1+delta)p(1-p).
  d_wt <- weights * (1 + delta) * pr * (1 - pr)
  u <- cbind(1, beta * log_t)
  if (has_cov) u <- cbind(u, x)

  hess <- crossprod(u, d_wt * u)
  hess[2L, 2L] <- hess[2L, 2L] +
    beta * sum(weights * log_t * ((1 + delta) * pr - delta))

  # Entry term: the objective carries -w * log(1 + term_s) at the entry time
  # s, i.e. the right-censored term at s with the sign flipped.  Rows without
  # entry have p_s = 0 and log s = 0 and so contribute nothing.
  start_vec <- rep(0, n)
  if (!is.null(time_lower)) {
    epoch_idx <- status %in% c(0L, 1L) & time_lower < time
    start_vec[epoch_idx] <- time_lower[epoch_idx]
  }
  idx_start <- start_vec > 0
  if (any(idx_start)) {
    log_s <- ifelse(idx_start, log(pmax(start_vec, .Machine$double.xmin)), 0)
    term_s <- ifelse(idx_start, exp(log_alpha + beta * log_s + eta), 0)
    pr_s <- .hzr_odds_to_p(term_s)
    u_s <- cbind(1, beta * log_s)
    if (has_cov) u_s <- cbind(u_s, x)
    hess <- hess - crossprod(u_s, (weights * pr_s * (1 - pr_s)) * u_s)
    hess[2L, 2L] <- hess[2L, 2L] - beta * sum(weights * log_s * pr_s)
  }
  dimnames(hess) <- list(names(theta), names(theta))
  hess
}

#' @noRd
.hzr_optim_loglogistic <- function(
    time, status, time_lower = NULL, time_upper = NULL,
    x = NULL, theta_start, weights = NULL, control = list()) {
  hessian_fn <- function(par) {
    .hzr_hessian_loglogistic(
      theta = par, time = time, status = status,
      time_lower = time_lower, time_upper = time_upper,
      x = x, weights = weights
    )
  }
  .hzr_optim_generic(
    logl_fn = .hzr_logl_loglogistic,
    gradient_fn = .hzr_gradient_loglogistic,
    time = time, status = status,
    time_lower = time_lower, time_upper = time_upper,
    x = x, theta_start = theta_start, weights = weights,
    control = control, use_bounds = FALSE,
    hessian_fn = hessian_fn
  )
}

.hzr_numeric_grad_loglogistic <- function(theta, time, status,
                                            time_lower = NULL, time_upper = NULL,
                                            x = NULL, weights = NULL) {
  # Reuse log-likelihood as scalar objective and differentiate numerically.
  objective <- function(par) {
    .hzr_logl_loglogistic(
      theta = par,
      time = time,
      status = status,
      time_lower = time_lower,
      time_upper = time_upper,
      x = x,
      weights = weights,
      return_gradient = FALSE
    )
  }

  if (requireNamespace("numDeriv", quietly = TRUE)) {
    return(as.numeric(numDeriv::grad(objective, theta)))
  }

  eps <- 1e-6
  grad <- numeric(length(theta))
  for (i in seq_along(theta)) {
    tp <- theta
    tm <- theta
    tp[i] <- tp[i] + eps
    tm[i] <- tm[i] - eps
    grad[i] <- (objective(tp) - objective(tm)) / (2 * eps)
  }
  grad
}
