- Conservation of Events now applies when the data have interval- or
  left-censored rows (#750). Before, a single such row turned it off for the
  whole fit (`conserve_disabled_reason = "unsupported_censoring"`). Each such
  row now counts as one event, with its cumulative hazard taken at the
  interval's upper bound, as SAS/C HAZARD counts an `ICENSOR` row. Under
  `objective = "sas"` that is the interval term's score equation. Under the
  default `objective = "likelihood"` it is not, so there the conserved fit
  is a constrained fit, as in HAZARD, a little below the maximum, by an
  amount that grows with the width of the intervals; its standard errors
  treat it as the maximum. Fits of data with interval- or left-censored rows
  and `conserve = TRUE`, the default, change.
