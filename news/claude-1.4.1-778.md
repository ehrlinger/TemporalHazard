* **Conservation of Events is now off by default under `objective =
  "likelihood"` when any interval- or left-censored row carries weight.**
  There the conserved identity is not the interval term's score equation,
  so the conserved fit was a constrained one, below the likelihood's
  maximum: by 1.2 to 1.5 log-likelihood units on the 400 rows of the #778
  example, a gap that cross-started fits confirm is the constraint and not a
  second optimum. Such fits now return the maximum, and record
  `conserve_disabled_reason = "interval_likelihood"`. `control = list(conserve
  = TRUE)` still conserves, flagged as constrained (#786). Under
  `objective = "sas"` CoE stays on, as it is that objective's score
  equation, so a job translated from SAS with `ICENSOR`, which is fitted
  under `"sas"` (#543), still reproduces `PROC HAZARD`. `hzr_bootstrap()`
  keeps the original fit's choice in every replicate, so a resample that
  draws no interval-censored row is not conserved when the fit was not
  (#778).
