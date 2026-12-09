* The fractional-weight SAS parity fixture (`weighted-avc-fractional.rds`)
  is now committed, captured from HAZARD C-Version 4.4.6. `hazard()` with
  `weights = ifelse(dead == 0, 1, ipw)` reproduces that listing's
  log-likelihood, estimates and standard errors to the printed digits, and a
  new test asserts it. The older HAZARD binary, C-Version 4.3.0, fits a
  different `WEIGHT` likelihood, weighting the log hazard only, and gives
  different estimates (#803).
