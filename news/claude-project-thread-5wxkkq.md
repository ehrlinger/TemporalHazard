* A multiphase fit no longer stops short because an early-phase `nu` sits at
  its limit of 0 (#787). A `conserve = FALSE` fit started from a conserved
  fit's estimates could return them unchanged with `converged = TRUE`, 1.4
  log-likelihood units below the maximum. Such a fit is now restarted with
  `nu` rescaled and kept if it is better, so some fits with a small `nu` reach
  a higher log-likelihood than before. Their estimates change with it,
  `fit$fit$limit` can change, and a standard error reported at the old point
  can be `NA` at the new one. A final fit can also end lower than before: no
  single search does, but the limit check then starts elsewhere and can settle
  on a different fit. In 137 simulated fits the largest drop was 4.0, on data
  with no early phase. A fit that is restarted usually takes 2 to 3 times as
  long, and took 8 times as long at worst.
