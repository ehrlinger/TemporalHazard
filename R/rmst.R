# rmst.R -- Restricted mean survival time from a fitted model (#572)
#
# RMST(tau | x) is the integral of S(t | x) over (0, tau). A quadrature rule
# with nodes t_k and weights w_k makes it a weighted sum of predict()'s
# survival values, so its gradient is the same weighted sum of the rows of
# predict()'s Jacobian, and one sandwich gives its variance. That carries the
# covariance between times, which the pointwise standard errors do not.

#' Restricted mean survival time from a fitted hazard model
#'
#' The mean event-free time up to a horizon `tau`: the area under the fitted
#' survival curve from 0 to `tau`, for one or more covariate profiles, and
#' optionally the difference between two of them.
#'
#' The area is found by numerical integration of the smooth parametric curve,
#' accurate to about 1e-9 of `tau` on each piece. It is not the step-function
#' area under a Kaplan-Meier curve, which is the `life` column of
#' [hzr_kaplan()].
#'
#' The standard error is the delta-method standard error of the area itself.
#' It uses the covariance of the estimated curve between times, so it cannot
#' be had by combining the pointwise standard errors of
#' `predict(type = "survival", se.fit = TRUE)`. The limits are symmetric,
#' `fit` plus or minus a normal quantile times `se.fit`, and a profile's own
#' limits are cut off at 0 and `tau`. Where `predict()` cannot give a
#' standard error, `se.fit`, `lower` and `upper` are `NA`, with its warning.
#'
#' A fit with `weights` other than 1 gets no standard error. The package has
#' no robust variance, and the model-based one is wrong for propensity or
#' sampling weights.
#'
#' A fit with `event_weights` other than 1 is refused: \eqn{\exp(-H)} is then
#' not the probability of remaining event-free, so the area is not a mean
#' event-free time.
#'
#' @param object A fitted `hazard` object.
#' @param tau The horizon: one positive number, in the time units of the fit.
#'   A `tau` past the last observed time is computed with a warning, because
#'   the curve is extrapolated there.
#' @param newdata A data frame with one row per covariate profile and no
#'   `time` column. Leave it out for a model with no covariates.
#' @param contrast Optional. Two row numbers of `newdata`, `c(a, b)`: adds a
#'   row for profile `a` minus profile `b`.
#' @param level Confidence level for the limits.
#' @return A data frame with one row per profile, then one for the contrast
#'   if asked for: `profile` (the row name in `newdata`, or `"a - b"`), `tau`,
#'   `fit`, `se.fit`, `lower` and `upper`.
#' @seealso [predict.hazard()] for the survival curve, [hzr_kaplan()] for the
#'   nonparametric estimate.
#' @examples
#' data(avc)
#' avc <- na.omit(avc)
#' fit <- hazard(survival::Surv(int_dead, dead) ~ mal, data = avc,
#'               theta = c(mu = 0.05, nu = 0.5, mal = 0), dist = "weibull",
#'               fit = TRUE)
#' # Mean months alive in the first 60, with and without malalignment
#' hzr_rmst(fit, tau = 60, newdata = data.frame(mal = c(0, 1)),
#'          contrast = c(2, 1))
#' @export
hzr_rmst <- function(object, tau, newdata = NULL, contrast = NULL,
                     level = 0.95) {
  if (!inherits(object, "hazard")) {
    stop("'object' must be a hazard() fit.", call. = FALSE)
  }
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0) {
    stop("'tau' must be one positive finite number.", call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
        level <= 0 || level >= 1) {
    stop("'level' must be a single number in (0, 1).", call. = FALSE)
  }
  # An event of weight 0 is a censored row, which leaves the curve a survival
  # curve.
  ew <- object$data$event_weights
  if (!is.null(ew) &&
        any(!ew[object$data$status %in% c(1, 2)] %in% c(0, 1))) {
    stop("This fit has 'event_weights' other than 1, so exp(-H) is not the ",
         "probability of remaining event-free and the area under it is not a ",
         "mean event-free time.", call. = FALSE)
  }
  if (is.null(newdata)) {
    newdata <- data.frame(row.names = 1L)
  } else if (!is.data.frame(newdata) || nrow(newdata) == 0L) {
    stop("'newdata' must be a data frame with one row per profile.",
         call. = FALSE)
  }
  if ("time" %in% names(newdata)) {
    stop("'newdata' must not have a 'time' column: the curve is integrated ",
         "from 0 to 'tau'. Give one row per covariate profile.",
         call. = FALSE)
  }
  n_prof <- nrow(newdata)
  if (!is.null(contrast) &&
        (!is.numeric(contrast) || length(contrast) != 2L ||
           !all(contrast %in% seq_len(n_prof)) ||
           contrast[[1L]] == contrast[[2L]])) {
    stop("'contrast' must be two different row numbers of 'newdata' (it has ",
         n_prof, if (n_prof == 1L) " row)." else " rows).", call. = FALSE)
  }
  seen <- c(object$data$time, object$data$time_upper)
  seen <- seen[is.finite(seen)]
  if (length(seen) && tau > max(seen)) {
    warning("'tau' (", format(tau), ") is past the last observed time (",
            format(max(seen)), "): the survival curve is extrapolated there.",
            call. = FALSE)
  }

  # The profiles at each time in `t`, the profile varying fastest.
  grid <- function(t) {
    nd <- newdata[rep(seq_len(n_prof), times = length(t)), , drop = FALSE]
    rownames(nd) <- NULL
    nd$time <- rep(t, each = n_prof)
    nd
  }
  # Warnings are left to the one prediction at the final nodes, below.
  surv <- function(t) {
    s <- suppressWarnings(stats::predict(object, newdata = grid(t),
                                         type = "survival"))
    matrix(s, nrow = n_prof)
  }
  cuts <- object$spec$time_windows
  rule <- .hzr_rmst_nodes(surv, tau, cuts[cuts > 0 & cuts < tau])

  w <- object$data$weights
  weighted <- !is.null(w) && any(w != 1)
  J <- NULL
  if (weighted) {
    warning("This fit has weights, and the package has no robust variance ",
            "for one: no standard error is given.", call. = FALSE)
    s <- stats::predict(object, newdata = grid(rule$t), type = "survival")
  } else {
    pr <- stats::predict(object, newdata = grid(rule$t), type = "survival",
                         se.fit = TRUE)
    s <- pr$fit
    jac <- attr(pr, "jacobian")
    if (!is.null(jac)) {
      # Survival of 0 times an infinite derivative of H: the limit is 0.
      jac$J[s %in% 0, ] <- 0
      J <- rowsum(jac$J * rep(rule$w, each = n_prof),
                  rep(seq_len(n_prof), times = length(rule$t)))
    }
  }
  est <- as.numeric(matrix(s, nrow = n_prof) %*% rule$w)
  profile <- rownames(newdata)
  if (!is.null(contrast)) {
    a <- contrast[[1L]]
    b <- contrast[[2L]]
    est <- c(est, est[[a]] - est[[b]])
    profile <- c(profile, paste(profile[[a]], "-", profile[[b]]))
    if (!is.null(J)) J <- rbind(J, J[a, ] - J[b, ])
  }
  se <- if (is.null(J)) {
    rep(NA_real_, length(est))
  } else {
    .hzr_predict_se_from_jacobian(J, jac$vcov)
  }
  z <- stats::qnorm(1 - (1 - level) / 2)
  lower <- est - z * se
  upper <- est + z * se
  own <- seq_len(n_prof)
  lower[own] <- pmax(lower[own], 0)
  upper[own] <- pmin(upper[own], tau)
  data.frame(profile = profile, tau = tau, fit = est, se.fit = se,
             lower = lower, upper = upper)
}

#' Quadrature nodes and weights for the area under survival curves
#'
#' Ten-point Gauss-Legendre on panels that halve toward 0, where an early
#' phase can fall steeply. A panel is halved again until its two halves agree
#' with it to 1e-9 of `tau` for every curve, which a step reaches in about 30
#' halvings. Both can miss a fall between a panel's end and the node nearest
#' it, so the polynomial through the nodes must also meet the curve at each
#' end.
#' @param surv Function of times giving a matrix, one row per curve.
#' @param tau Upper limit.
#' @param cuts Times in (0, tau) where the curves have a corner.
#' @return `list(t, w)`.
#' @noRd
.hzr_rmst_nodes <- function(surv, tau, cuts = numeric(0)) {
  # Golub-Welsch: the nodes are the eigenvalues of the Jacobi matrix.
  k <- seq_len(9L)
  jacobi <- matrix(0, 10L, 10L)
  jacobi[cbind(k, k + 1L)] <- jacobi[cbind(k + 1L, k)] <- k / sqrt(4 * k^2 - 1)
  eig <- eigen(jacobi, symmetric = TRUE)
  node <- (eig$values + 1) / 2
  wt <- eig$vectors[1L, ]^2

  # Lagrange weights that carry the ten values to a panel's start; reversed,
  # to its end, as the nodes are symmetric.
  to_start <- vapply(seq_along(node), function(i) {
    prod(node[-i] / (node[-i] - node[i]))
  }, 0)
  to_end <- vapply(seq_along(node), function(i) {
    prod((1 - node[-i]) / (node[i] - node[-i]))
  }, 0)

  nodes_of <- function(lo, len) rep(lo, each = 10L) + rep(len, each = 10L) * node
  area <- function(lo, len) {
    n <- length(lo)
    s <- surv(c(nodes_of(lo, len), lo, lo + len))
    ends <- s[, 10L * n + seq_len(2L * n), drop = FALSE]
    # What a fall between an end and its nearest node could be worth.
    gap <- min(node) * len
    miss <- numeric(n)
    out <- matrix(0, nrow_s, n)
    for (i in seq_len(n)) {
      si <- s[, (i - 1L) * 10L + seq_len(10L), drop = FALSE]
      out[, i] <- si %*% wt * len[[i]]
      miss[[i]] <- gap[[i]] * max(abs(si %*% to_start - ends[, i]),
                                  abs(si %*% to_end - ends[, n + i]))
    }
    list(area = out, miss = miss)
  }
  nrow_s <- nrow(surv(tau))

  edges <- sort(unique(c(0, tau * 2^-(12:0), cuts)))
  lo <- edges[-length(edges)]
  len <- diff(edges)
  whole <- area(lo, len)$area
  t_out <- w_out <- numeric(0)
  for (depth in seq_len(40L)) {
    half <- len / 2
    l_half <- area(lo, half)
    r_half <- area(lo + half, half)
    left <- l_half$area
    right <- r_half$area
    err <- pmax(apply(abs(left + right - whole), 2L, max),
                l_half$miss, r_half$miss)
    # A missing value stays missing however fine the panel.
    done <- is.na(err) | err <= 1e-9 * tau | depth == 40L
    lo_done <- c(lo[done], (lo + half)[done])
    len_done <- rep(half[done], 2L)
    t_out <- c(t_out, nodes_of(lo_done, len_done))
    w_out <- c(w_out, rep(len_done, each = 10L) * wt)
    if (all(done)) break
    lo <- c(lo[!done], (lo + half)[!done])
    len <- rep(half[!done], 2L)
    whole <- cbind(left[, !done, drop = FALSE], right[, !done, drop = FALSE])
  }
  list(t = t_out, w = w_out)
}
