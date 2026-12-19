* The SAS-to-R migration vignette explains why `PROC HAZARD` and `hazard()`
  standard errors can differ when a shape is estimated: `PROC HAZARD` then
  uses a forward-difference Hessian, which is unreliable for strongly
  correlated parameters, while `hazard()` uses analytic second derivatives
  (#826).
