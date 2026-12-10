#' What Conservation of Events did to a fit's start
#'
#' Reports which phase Conservation of Events (CoE) solved and the start it
#' produced, the information `PROC HAZARD`'s Model Specifications listing
#' carries in the marks of its `Used` column: `#` on the rate CoE solved in
#' closed form, and `*` where the value used differs from the one specified.
#'
#' CoE first shifts every phase's `log_mu` by one common amount so that the
#' expected number of events equals the observed number, then solves the
#' conserved phase's `log_mu` exactly. The conserved phase is the one
#' contributing the largest share of cumulative hazard at that start. See
#' `control$conserve` in [hazard()].
#'
#' The recorded start is the base start: the first row of `fit$fit$starts`,
#' before `control$n_starts` perturbs it, which is the single start a
#' `PROC HAZARD` listing describes. After a limit restart (`fit$fit$limit`),
#' it is the start of the restart that won.
#'
#' @param object A fitted [hazard()] object.
#'
#' @return `NULL` when CoE was not applied: a single-distribution model, an
#'   unfitted object, a single phase, or `conserve` off (see
#'   `fit$spec$control$conserve_disabled_reason` for why). Otherwise a list:
#'   - `fixmu_phase`: the name of the phase whose `log_mu` CoE solves;
#'   - `theta_start_used`: the start after both CoE steps, a named numeric
#'     vector on the internal scale in the order of [hzr_theta_names()],
#'     to compare with the specified start;
#'   - `init_factor`: the common shift added to every phase's `log_mu`, or
#'     `NA` when it could not be formed.
#'
#' @examples
#' \donttest{
#' data(avc)
#' fit <- hazard(
#'   survival::Surv(int_dead, dead) ~ 1, data = avc,
#'   dist = "multiphase",
#'   phases = list(
#'     early    = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1),
#'     constant = hzr_phase("constant")
#'   ),
#'   fit = TRUE, control = list(n_starts = 1)
#' )
#' hzr_conserve_info(fit)
#' }
#'
#' @seealso [hazard()], whose `control$conserve` turns CoE on or off.
#' @export
hzr_conserve_info <- function(object) {
  if (!inherits(object, "hazard")) {
    stop("object must be a fitted hazard() object.", call. = FALSE)
  }
  object$fit$conserve
}
