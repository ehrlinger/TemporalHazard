* `hzr_gof()` and `hzr_deciles()` on a fit whose likelihood is not defined
  now give the `hzr_infeasible_prediction` warning once. Each calls
  `predict()` more than once, and each call warned, so the same warning
  appeared two or more times. Other warnings are unaffected (#513).
