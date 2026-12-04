* On an `objective = "sas"` fit that reads interval-censored rows, the
  multiphase fit's own boundary messages now call the maximized value the
  SAS objective rather than a log-likelihood: the record of a Conservation
  of Events fit that stops short of a higher value with the conserved phase
  switched off, the record of a phase collapsed to a step, the span check's
  record of a `t_half` move that does better, and the warning when the value
  cannot be recomputed at the conserved estimates. The corner check of a
  `"g3"` phase keeps its wording: it does not run on a fit with any
  interval-censored row (#563).
