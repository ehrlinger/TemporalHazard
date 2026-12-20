* The SAS-to-R migration vignette explains why `PROC HAZARD` and `hazard()`
  standard errors can differ. When a shape is estimated, `PROC HAZARD` uses a
  forward-difference Hessian, which can understate the standard errors of
  strongly correlated parameters; `hazard()` uses analytic second derivatives
  for event, right-censored and start/stop rows. The vignette also flags
  start/stop fits with every shape fixed under conservation of events, whose
  `PROC HAZARD` standard errors are unreliable for a different reason (#826).
