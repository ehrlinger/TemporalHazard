* A test now pins the wording of `hazard()`'s "kept rising" warning for an
  `objective = "sas"` fit whose interval-censored rows all have weight 0: it
  names the log-likelihood, because those rows do not enter the fit. No
  change in behaviour (#563, follow-up to #781).
