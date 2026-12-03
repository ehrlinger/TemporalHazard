* On an `objective = "sas"` fit that reads interval-censored rows, the
  remaining messages that called the maximized value a log-likelihood now
  call it the SAS objective, as `print()`, `summary()` and the stepwise trace
  already did (#544): `hzr_stepwise()`'s warning when a forward step lowers
  it, its refusal of an AIC screen on an unfitted base, and the reasons it
  gives for declining a candidate entry (`rows_differ`,
  `loglik_below_base`); and `hzr_bootstrap()`'s matching warnings and
  `print()` line. `hzr_bootstrap()` results gain an `objective_name` field
  that records which it is. The values were right; only the wording was
  wrong (#563).
