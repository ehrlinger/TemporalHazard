- Conservation of Events now applies when the data have interval- or
  left-censored rows (#750). Before, a single such row turned it off for the
  whole fit (`conserve_disabled_reason = "unsupported_censoring"`). Each such
  row now counts as one event, with its cumulative hazard taken at the
  interval's upper bound, as SAS/C HAZARD counts an `ICENSOR` row. For those
  rows the conserved identity is not the likelihood's score equation, so a
  conserved fit with them is a constrained fit, a little below the maximum
  likelihood, as it is in HAZARD. Fits of data with interval- or
  left-censored rows and `conserve = TRUE`, the default, change.
