* `hzr_jacobian()` returns `names = character(0)`, not `NULL`, for a
  prediction that depends on no parameter: the relative hazard or linear
  predictor of a Weibull fit with no covariate in use, which is exact and
  has a standard error of 0. `J` then has no columns, as before; `?hzr_jacobian`
  now says so, and a test rebuilds every `se.fit` from the attribute (#770).
