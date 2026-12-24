# Read multiphase starting values off the cumulative hazard

Reads starting values for an early-plus-constant multiphase model off
the Nelson cumulative hazard, as the PROC HAZARD fitting procedure reads
them by eye: the early phase's scale where a straight edge along the
later part of the curve meets the vertical axis, the constant phase's
scale from that edge's slope, and the early `t_half` where the early
part of the curve reaches half its scale.

The result is a proposal, not an estimate. Pass its `phases` and `theta`
to
[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
as a starting point, and read the flags before you do.

## Usage

``` r
hzr_cumhaz_starts(time, status, tail_share = 0.1, early_min_share = 0.05)

# S3 method for class 'hzr_cumhaz_starts'
print(x, digits = 4, ...)
```

## Arguments

- time:

  Numeric vector of follow-up times, or a
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
  object, in which case `status` is left out.

- status:

  Numeric or logical vector of status codes: `1` for an event and `0`
  for a right-censored row.

- tail_share:

  Event times after fewer than this share of the rows remain at risk are
  not read. Default 0.1, so the last tenth of the risk set, where the
  curve rests on a few patients, is ignored.

- early_min_share:

  Smallest early scale, as a share of the cumulative hazard at the end
  of the window, that counts as an early phase. Default 0.05.

- x:

  An `hzr_cumhaz_starts` object.

- digits:

  Significant digits to print.

- ...:

  Ignored.

## Value

An object of class `hzr_cumhaz_starts`, a list with:

- `starts`:

  Named numeric vector: `mu_early`, `t_half` and `mu_constant` on the
  natural scale. An entry the curve does not support is `NA`.

- `bend`:

  The coefficient `b` of the `t^2` term.

- `bend_share`:

  The bend's cumulative hazard at the end of the window as a share of
  the constant phase's, `b * t_end / mu_c`; `NA` without a constant
  phase.

- `mu_constant_mean`:

  `mu_c + b * t_end`, the mean rate of line and bend over the window;
  `NA` without a constant phase.

- `no_early`, `late_rising`, `constant_low`:

  Logical flags; see Details.

- `phases`:

  A named list, `early` and `constant`, of
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  objects, or `NULL`.

- `theta`:

  Named starting vector for those phases, on the scale
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  estimates on, or `NULL` with `phases`. Pass both: `phases` alone
  starts the scales from defaults.

- `reason`:

  Why `phases` is `NULL`, or `NA`.

- `curve`:

  Data frame of the event times read (`time`), the Nelson `cumhaz`, the
  straight edge `line` (`mu_e + mu_c * t`) and the whole reading
  `fitted`, for plotting.

## Details

An early `"cdf"` phase with `nu = 1` and `m = 1` has a cumulative hazard
`mu_e * G(t)` that rises to `mu_e` and reaches half of it at `t_half`.
Added to a constant phase of rate `mu_c`, the total settles onto the
straight line `mu_e + mu_c * t` once the early phase has run its course.
So the curve is read as

`H(t) = mu_e * G(t; t_half) + mu_c * t + b * t^2`,

where the last term is a bend that takes up a late phase still rising,
so that it does not tilt the straight edge. For each of 120 trial values
of `t_half`, spaced evenly in log time from the first event time to a
quarter of the window, the three scales are a least-squares fit to the
curve at its event times. Every subset of the three terms is tried, and
only fits with no negative scale are kept. The fit with the smallest
squared error is the reading. `t_half` stops at a quarter of the window
because further out a slow S-curve is close enough to a straight line to
pass a constant hazard off as an early phase.

The curve is read only while at least `tail_share` of the rows are still
at risk, because its tail rests on a few patients.

Three flags say when the proposal does not fit the curve:

- `no_early` is `TRUE` when the early scale is zero, or below
  `early_min_share` of the cumulative hazard at the end of the window,
  or when the S-curve fits only with `t_half` at the top of its range.
  There is then no early phase worth reading. Fit a single Weibull, or a
  late phase alone with every shape free, to see the hazard's shape.

- `late_rising` is `TRUE` when, by the end of the window, the bend adds
  at least as much cumulative hazard as the constant phase does
  (`mu_c * t` at the end of the window, without the edge's intercept,
  which belongs to the early phase), and it removes at least half of the
  squared error left without it. A late phase is likely; consider adding
  a `"g3"` phase with a small scale. The bend is a quadratic and a real
  late phase need not be, so when this flag is set the constant scale
  can read low, by a factor of two or more in simulation. The early
  reading holds up better.

- `constant_low` is `TRUE` when the bend adds at least a quarter as much
  cumulative hazard by the end of the window as the constant phase does
  (`bend_share >= 0.25`), with or without `late_rising`. The edge's
  slope is the rate at the start of the window, and a bend that size
  pulls it below the rate an early-plus-constant fit finds. When
  `late_rising` is `FALSE`, `mu_constant_mean`, the constant rate that
  carries the same cumulative hazard as line and bend together by the
  end of the window (`mu_c + b * t_end`), is the better guide if there
  is no late phase. On simulated early-plus-constant data with no late
  phase, the flag fires on about one draw in five at n = 300 to 500, and
  on those draws the edge's slope usually reads low and
  `mu_constant_mean` usually reads closer to the truth. A late phase too
  weak to set `late_rising` inflates the mean too: in simulation it read
  about 25% to 75% high, more with a stronger late phase, where the
  edge's slope read at most 20% low. When `late_rising` is also `TRUE`,
  do not use `mu_constant_mean`: it carries the late phase's hazard too
  and reads high (about twice the true constant rate in simulation). Add
  a late phase instead, and start the constant phase no higher than the
  edge's slope.

When `phases` and `theta` are `NULL`, `reason` says why: no early phase,
or a straight edge with no positive slope. The latter happens when times
are coarse (early deaths recorded at time 0, say) or the read window is
short.

The Nelson estimator needs exact event times, so interval- and
left-censored rows (status `2` and `-1`) are refused.

## See also

[`hzr_nelson()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_nelson.md)
for the curve,
[`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
and
[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
for the fit, and
[`vignette("fitting-hazard-models")`](https://ehrlinger.github.io/TemporalHazard/articles/fitting-hazard-models.md)
for reading starting values by eye.

## Examples

``` r
data(avc)
st <- hzr_cumhaz_starts(avc$int_dead, avc$dead)
st
#> Starting values read off the cumulative hazard
#>   early mu    (edge intercept): 0.2135
#>   early t_half                : 0.1141
#>   constant mu (edge slope)    : 0.0008184

# \donttest{
fit <- hazard(
  survival::Surv(int_dead, dead) ~ 1, data = avc,
  dist = "multiphase", phases = st$phases, theta = st$theta,
  fit = TRUE
)
fit
#> hazard object
#>   observations: 310 
#>   predictors:   0 
#>   dist:         multiphase 
#>   phases:      2 (early, constant)
#>   engine:       native-r-m2 
#>   log-lik:      -210.473 
#>   converged:    TRUE 
#>   gradient:     2.4e-06 per covariate SD (met: at most 6.06e-06)
#>   SAS gradient: relative 2.4e-06 (SAS/C requires <= 6.06e-06; met)
#>   Limit check: none found
#> 
#> 
#>   Not done in this run: none
# }
```
