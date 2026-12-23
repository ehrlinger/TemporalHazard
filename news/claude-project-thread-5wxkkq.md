* A multiphase fit no longer stops short because an early-phase shape sits at
  its limit of 0: `nu`, or `m` when `nu` is negative (#787). A
  `conserve = FALSE` fit started from a conserved fit's estimates could return
  them unchanged with `converged = TRUE`, 1.4 log-likelihood units below the
  maximum. Such a fit is now restarted with the shape rescaled and kept if it
  is better, so some fits with a small `nu` or `m` reach a higher
  log-likelihood than before. Their estimates change with it, `fit$fit$limit`
  can change, and a standard error reported at the old point can be `NA` at
  the new one. The restarts make those fits slower.
