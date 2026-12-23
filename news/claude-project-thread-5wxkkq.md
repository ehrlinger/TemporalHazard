* A multiphase fit no longer stops short because an early-phase `nu` sits at
  its limit of 0 (#787). A `conserve = FALSE` fit started from a conserved
  fit's estimates could return them unchanged with `converged = TRUE`, 1.4
  log-likelihood units below the maximum. Such a fit is now restarted with
  `nu` rescaled and kept if it is better, so some fits with a small `nu` reach
  a higher log-likelihood than before. Their estimates change with it,
  `fit$fit$limit` can change, and a standard error reported at the old point
  can be `NA` at the new one. The restarts make those fits slower.
