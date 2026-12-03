* `predict()` on a fit that did not converge because the optimizer ended where
  the likelihood is not defined, or below its penalty, now warns with class
  `hzr_infeasible_prediction`: the parameters it predicts from are not
  estimates. It returned survival 0 and cumulative hazard `Inf` with no
  warning of its own. `print()` of such a fit now shows `converged: FALSE`
  and the cause; it showed neither (#513).
