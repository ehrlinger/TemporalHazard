* Under `objective = "sas"` with interval-censored rows, four more messages
  no longer call the objective a likelihood (#563): `hazard()`'s warning when
  the optimizer's polish found no maximum (`nlm()` code 5), the reason
  `predict()` and `print()` give for a fit that ended where its objective is
  undefined, `predict()`'s advice to refit from starting values where it is
  finite, and the multiphase error counting starts that ended there. The
  code 5 warning now says "log-likelihood", not "likelihood", for an
  ordinary fit.
