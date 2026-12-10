# What Conservation of Events did to a fit's start

Reports which phase Conservation of Events (CoE) solved and the start it
produced, the information `PROC HAZARD`'s Model Specifications listing
carries in the marks of its `Used` column: `#` on the rate CoE solved in
closed form, and `*` where the value used differs from the one
specified.

## Usage

``` r
hzr_conserve_info(object)
```

## Arguments

- object:

  A fitted
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  object.

## Value

`NULL` when CoE was not applied: a single-distribution model, an
unfitted object, a single phase, or `conserve` off (see
`fit$spec$control$conserve_disabled_reason` for why). Otherwise a list:

- `fixmu_phase`: the name of the phase whose `log_mu` CoE solves;

- `theta_start_used`: the start after both CoE steps, a named numeric
  vector on the internal scale in the order of
  [`hzr_theta_names()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_theta_names.md),
  to compare with the specified start;

- `init_factor`: the common shift added to every phase's `log_mu`, or
  `NA` when it could not be formed.

A fit saved by an earlier version, on which CoE was applied but nothing
was recorded, is an error of class `hzr_conserve_unrecorded` rather than
`NULL`, which would read as "not applied".

## Details

CoE first shifts every phase's `log_mu` by one common amount so that the
expected number of events equals the observed number, then solves the
conserved phase's `log_mu` exactly. The conserved phase is the one
contributing the largest share of cumulative hazard at that start. See
`control$conserve` in
[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md).

The recorded start is the base start: the first row of `fit$fit$starts`,
before `control$n_starts` perturbs it, which is the single start a
`PROC HAZARD` listing describes. After a limit restart
(`fit$fit$limit`), it is the start of the restart that won.

## See also

[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md),
whose `control$conserve` turns CoE on or off.

## Examples

``` r
# \donttest{
data(avc)
fit <- hazard(
  survival::Surv(int_dead, dead) ~ 1, data = avc,
  dist = "multiphase",
  phases = list(
    early    = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1),
    constant = hzr_phase("constant")
  ),
  fit = TRUE, control = list(n_starts = 1)
)
#> Warning: Hessian is not positive-definite at the optimum; standard errors may be unreliable
#> Warning: Non-positive variance estimates; the optimum may not be a proper maximum
hzr_conserve_info(fit)
#> $fixmu_phase
#> [1] "constant"
#> 
#> $theta_start_used
#>     early.log_mu early.log_t_half         early.nu          early.m 
#>       -5.2240766       -0.6931472        1.0000000        1.0000000 
#>  constant.log_mu 
#>       -5.2240766 
#> 
#> $init_factor
#> [1] -2.921492
#> 
# }
```
