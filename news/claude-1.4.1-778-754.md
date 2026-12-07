* A multiphase fit that conserves events with interval- or left-censored
  rows under the default `objective = "likelihood"` is now flagged. Such a
  fit is constrained: Conservation of Events counts each of those rows as
  one event, which is the score equation under `objective = "sas"` but not
  under `"likelihood"`, so the fit lies below the likelihood's maximum (by
  1.2 to 1.6 log-likelihood units in the #778 example) while its standard
  errors, z-tests and stepwise score tests treat it as the maximum. It used
  to say nothing. `fit$fit$conserve_constrained` is now `TRUE` on such a
  fit, `hazard()` warns with class `hzr_coe_constrained`, `print()` and
  `summary()` show a line, and `hzr_stepwise()` warns once on such a base,
  saying under `criterion = "score"` that the score statistics carry the
  base's own score. Each message names the alternatives:
  `control = list(conserve = FALSE)` for the maximum-likelihood fit, or
  `objective = "sas"` to conserve exactly, as SAS/C HAZARD does (offered
  only where there are no left-censored rows, which it refuses). The fit itself
  is unchanged (#778, #754).
