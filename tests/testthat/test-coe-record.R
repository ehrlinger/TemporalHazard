skip_on_cran()

# What Conservation of Events did to the start, recorded on the fit.
#
# PROC HAZARD's Model Specifications listing marks its `Used` column: `#` on
# the rate CoE solved in closed form (the conserved, "fixmu", phase) and `*`
# where the value used differs from the one specified. A listing built from a
# fit can print those only if the fit says which phase was conserved and what
# start it used, so fit$fit$conserve records both, with the common log_mu
# shift of the initial scaling.
#
# The record is checked against what it claims, not only for its shape: the
# recorded start must conserve the events, every other entry must be the
# specified start moved by the recorded shift, and the conserved phase must be
# the one the selection rule picks there. A record copied from the specified
# start, or taken before the scaling, fails the first two; a phase named by
# position fails the third, since on both fixtures the conserved phase is not
# the first.
#
# Under a common shift the expected count is linear in it, so the scaling
# alone conserves the events and the closed-form solve that follows moves
# nothing at the start. A record taken between the two would be the same
# vector; no fixture here can tell them apart.

coe_record_fit <- function(phases, conserve = TRUE) {
  data(avc, package = "TemporalHazard", envir = environment())
  # maxit is small because the record is of the start, which is fixed before
  # the optimizer runs; the optimum is not under test.
  suppressWarnings(hazard(
    survival::Surv(int_dead, dead) ~ 1, data = avc, dist = "multiphase",
    phases = phases, fit = TRUE,
    control = list(n_starts = 1, conserve = conserve, maxit = 10,
                   limit_restart = FALSE)
  ))
}

# The start the phases specify, on the internal scale, before any CoE step.
coe_specified_start <- function(phases) {
  v <- .hzr_validate_phases(phases)
  unlist(lapply(names(v), function(nm) .hzr_phase_start(v[[nm]])),
         use.names = FALSE)
}

expect_coe_record <- function(fit, phases) {
  rec <- hzr_conserve_info(fit)
  expect_identical(rec, fit$fit$conserve)
  expect_true(fit$spec$control$conserve_applied)
  # One start and no restart, so the record is of the start that was fitted.
  expect_null(fit$fit$limit)
  expect_named(rec, c("fixmu_phase", "theta_start_used", "init_factor"))
  expect_length(rec$fixmu_phase, 1L)
  expect_true(rec$fixmu_phase %in% names(phases))
  expect_named(rec$theta_start_used, names(fit$fit$theta))

  # The recorded start conserves the events: expected equals observed.
  v <- .hzr_validate_phases(fit$spec$phases)
  none <- stats::setNames(rep(0L, length(v)), names(v))
  h <- .hzr_multiphase_cumhaz(
    fit$data$time, rec$theta_start_used, v, none,
    stats::setNames(vector("list", length(v)), names(v))
  )
  expect_equal(sum(h), sum(fit$data$status == 1), tolerance = 1e-8)

  # The conserved phase is the one the selection rule picks at the recorded
  # start.
  expect_identical(rec$fixmu_phase, .hzr_select_fixmu_phase(
    rec$theta_start_used, fit$data$time, fit$data$status, v, none,
    stats::setNames(vector("list", length(v)), names(v))
  ))
  expect_false(identical(rec$fixmu_phase, names(phases)[1]))

  # The shift moved the start: a zero or NA shift would mean nothing was
  # scaled, and the `*` would have nothing to mark.
  expect_true(is.finite(rec$init_factor))
  expect_gt(abs(rec$init_factor), 0.1)

  # Every log_mu but the conserved one is the specified value plus the
  # shift, and every shape is as specified.
  spec <- coe_specified_start(phases)
  pos <- .hzr_log_mu_positions(v, none)
  others <- unlist(pos[setdiff(names(pos), rec$fixmu_phase)])
  shapes <- setdiff(seq_along(spec), unlist(pos))
  used <- unname(rec$theta_start_used)
  expect_equal(used[others], spec[others] + rec$init_factor)
  expect_equal(used[shapes], spec[shapes])
  expect_false(isTRUE(all.equal(used[unlist(pos)], spec[unlist(pos)])))
}

test_that("a two-phase conserved fit records its conserved phase and start", {
  ph <- list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1),
             constant = hzr_phase("constant"))
  expect_coe_record(coe_record_fit(ph), ph)
})

test_that("a three-phase conserved fit records its conserved phase and start", {
  ph <- list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1),
             constant = hzr_phase("constant"),
             late = hzr_phase("g3", tau = 1, gamma = 3, alpha = 1, eta = 1))
  expect_coe_record(coe_record_fit(ph), ph)
})

test_that("nothing is recorded when CoE is not applied", {
  ph <- list(early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1),
             constant = hzr_phase("constant"))
  fit <- coe_record_fit(ph, conserve = FALSE)
  # Guard: the fit ran, so the absence below is a finding, not an unfitted
  # object where every field is absent.
  expect_false(is.null(fit$fit$theta))
  expect_identical(fit$spec$control$conserve_disabled_reason, "not_requested")
  expect_null(hzr_conserve_info(fit))

  one <- list(constant = hzr_phase("constant"))
  fit1 <- coe_record_fit(one)
  expect_false(is.null(fit1$fit$theta))
  expect_identical(fit1$spec$control$conserve_disabled_reason, "single_phase")
  expect_null(hzr_conserve_info(fit1))
})

test_that("hzr_conserve_info() refuses what is not a hazard fit", {
  expect_error(hzr_conserve_info(list(fit = list(conserve = 1))),
               "fitted hazard")
})

test_that("a saved fit with CoE applied but no record is refused, not NULL", {
  # Shaped like a conserved fit saved before fit$fit$conserve existed.
  old <- structure(
    list(fit = list(theta = c(a = 1)),
         spec = list(control = list(conserve_applied = TRUE))),
    class = "hazard"
  )
  expect_error(hzr_conserve_info(old), class = "hzr_conserve_unrecorded")
  # The same object without CoE applied is NULL: nothing to record.
  old$spec$control$conserve_applied <- FALSE
  expect_null(hzr_conserve_info(old))
})
