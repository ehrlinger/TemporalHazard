# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# tests/testthat/test-coe-reduced-hessian-warnings.R
# Under Conservation of Events the search's Hessian holds the conserved
# log_mu fixed and its vcov is discarded. Its inversion warnings used to
# reach the user worded as if they described the returned fit, which had a
# positive-definite Hessian (#843), once per start.

test_that("a conserved fit with a sound vcov raises no Hessian warning", {
  data(valves, package = "TemporalHazard")
  vlv <- valves[!is.na(valves$nyha), ]
  th <- hzr_cumhaz_starts(vlv$int_dead, vlv$dead)$starts[["t_half"]]
  phases <- list(
    early    = hzr_phase("cdf", t_half = th, nu = 1, m = 1, fixed = "m"),
    constant = hzr_phase("constant")
  )
  fit_with <- function(conserve, n_starts) {
    w <- character()
    fit <- withCallingHandlers(
      hazard(survival::Surv(int_dead, dead) ~ 1, data = vlv,
             dist = "multiphase", phases = phases, fit = TRUE,
             control = list(conserve = conserve, n_starts = n_starts)),
      warning = function(cond) {
        w <<- c(w, conditionMessage(cond))
        invokeRestart("muffleWarning")
      }
    )
    list(fit = fit, warnings = w)
  }

  for (k in c(1L, 3L)) {
    r <- fit_with(TRUE, k)
    expect_false(is.null(hzr_conserve_info(r$fit)))
    # The returned fit's own Hessian is the one that must be sound here.
    expect_true(isTRUE(r$fit$fit$pd))
    se <- sqrt(diag(vcov(r$fit)))
    expect_true(all(is.finite(se[!is.na(se)])))
    expect_false(any(grepl("Hessian|variance estimates", r$warnings)),
                 info = paste(r$warnings, collapse = "\n"))
  }
})
