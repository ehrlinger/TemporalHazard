* On an `objective = "sas"` fit that reads interval-censored rows, the
  reason `print()` and `summary()` give for not evaluating the gradient test
  at an objective past the optimizer's penalty now names the SAS objective
  rather than a log-likelihood. The optimizer's other messages keep their
  wording: they are reached only by the single-distribution fits, which take
  no SAS objective (#563).
