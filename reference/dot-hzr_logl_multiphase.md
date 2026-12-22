# Log-likelihood for multiphase additive hazard model

Log-likelihood for multiphase additive hazard model

## Usage

``` r
.hzr_logl_multiphase(
  theta,
  time,
  status,
  time_lower = NULL,
  time_upper = NULL,
  x = NULL,
  weights = NULL,
  event_weights = NULL,
  phases,
  covariate_counts,
  x_list,
  objective = c("likelihood", "sas"),
  return_gradient = FALSE,
  return_hessian = FALSE,
  ...
)
```

## Arguments

- theta:

  Full parameter vector (internal scale).

- time:

  Numeric vector of follow-up times (n).

- status:

  Numeric event indicator: 1 = event, 0 = right-censored, -1 =
  left-censored, 2 = interval-censored.

- time_lower:

  Optional numeric vector: the interval lower bound on status-2 rows,
  and the counting-process entry time on status 0/1 rows with
  `0 < time_lower < time`. `time_lower == time` on a status 0/1 row
  means no entry (the mixed-interval layout); see
  `.hzr_multiphase_entry()`.

- time_upper:

  Optional upper bounds for left/interval censoring.

- x:

  Design matrix (unused directly; kept for interface compatibility).

- event_weights:

  `NULL`, or a vector the length of `time` (#840): multiplied into the
  event terms only, `log h` on an exact event and the interval density
  under `objective = "sas"`, on top of `weights`. The cumulative hazard
  (exposure) stays weighted by `weights` alone. `NULL` leaves every term
  exactly as before.

- phases:

  Named list of validated `hzr_phase` objects.

- covariate_counts:

  Named integer vector of per-phase covariate counts.

- x_list:

  Named list of per-phase design matrices.

- objective:

  Which interval-censored contribution to accumulate; see
  [`.hzr_logl_interval()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_logl_interval.md).
  Exact-event, right-censored and left-censored rows are unaffected.

- return_gradient:

  Logical (ignored; gradient via separate function).

- return_hessian:

  Logical (ignored).

- ...:

  Ignored.

## Value

Scalar log-likelihood. Returns -Inf for infeasible parameters.
