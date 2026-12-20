* `print()` on a row subset of an `hzr_gof()` table, such as
  `head(gof)`, prints the rows instead of failing on the missing totals
  (#842).
* The `hzr_gof()` help no longer suggests that `cum_expected` should track
  `cum_observed` over time. `cum_expected` leaves out the patients still at
  risk, so it meets `cum_observed` only at the end; the example now plots
  the expected deaths by each time, computed with `predict()` (#841).
* A fit with Conservation of Events no longer warns that its Hessian is not
  positive definite, or that its variances are non-positive, when the
  warning came from the search's reduced Hessian, which is discarded. The
  warnings from the Hessian behind the returned `vcov()` still appear
  (#843).
* The `valves` help page gives `nyha` as augmented NYHA class on a 1 to 5
  scale, and credits the HAZARD example data as its source.
