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
#'   A fit saved by an earlier version, on which CoE was applied but nothing
#'   was recorded, is an error of class `hzr_conserve_unrecorded` rather
#'   than `NULL`, which would read as "not applied".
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
  rec <- object$fit$conserve
  # A fit saved before the record existed can say CoE was applied and carry
  # no record. NULL would read as "not applied", the wrong state, so refuse.
  if (is.null(rec) && isTRUE(object$spec$control$conserve_applied)) {
    stop(structure(
      class = c("hzr_conserve_unrecorded", "error", "condition"),
      list(message = paste0(
        "Conservation of Events was applied to this fit, but it was saved ",
        "by a version of TemporalHazard that did not record the conserved ",
        "phase or its start. Refit it to record them."
      ), call = NULL)
    ))
  }
  rec
}
