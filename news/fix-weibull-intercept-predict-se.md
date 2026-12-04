* `predict(type = "hazard", se.fit = TRUE)` and
  `predict(type = "linear_predictor", se.fit = TRUE)` on a Weibull fit with
  no covariates now return the relative hazard 1 or linear predictor 0 with
  standard error 0, one row per prediction, as the other distributions do.
  Since 1.3.1, for more than one prediction row, they stopped with "length
  of 'dimnames' [1] not equal to array extent", whether or not the fit had
  converged.
