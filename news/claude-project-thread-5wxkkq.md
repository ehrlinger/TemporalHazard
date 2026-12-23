* A multiphase fit no longer stops short because an early-phase `nu` sits at
  its limit of 0 (#787). A `conserve = FALSE` fit started from a conserved
  fit's estimates could return them unchanged with `converged = TRUE`, 1.4
  log-likelihood units below the maximum. Such a fit is now restarted with
  `nu` rescaled and kept if it is better, so some fits with a small `nu`
  reach a higher log-likelihood than before. The restarts make those fits
  slower.
