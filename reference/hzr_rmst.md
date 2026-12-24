# Restricted mean survival time from a fitted hazard model

The mean event-free time up to a horizon `tau`: the area under the
fitted survival curve from 0 to `tau`, for one or more covariate
profiles, and optionally the difference between two of them.

## Usage

``` r
hzr_rmst(object, tau, newdata = NULL, contrast = NULL, level = 0.95)
```

## Arguments

- object:

  A fitted `hazard` object.

- tau:

  The horizon: one positive number, in the time units of the fit. A
  `tau` past the last observed time is computed with a warning, because
  the curve is extrapolated there.

- newdata:

  A data frame with one row per covariate profile and no `time` column.
  Leave it out for a model with no covariates.

- contrast:

  Optional. Two row numbers of `newdata`, `c(a, b)`: adds a row for
  profile `a` minus profile `b`.

- level:

  Confidence level for the limits.

## Value

A data frame with one row per profile, then one for the contrast if
asked for: `profile` (the row name in `newdata`, or `"a - b"`), `tau`,
`fit`, `se.fit`, `lower` and `upper`.

## Details

The area is found by numerical integration of the smooth parametric
curve, accurate to about 1e-9 of `tau` on each piece. It is not the
step-function area under a Kaplan-Meier curve, which is the `life`
column of
[`hzr_kaplan()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_kaplan.md).

The standard error is the delta-method standard error of the area
itself. It uses the covariance of the estimated curve between times, so
it cannot be had by combining the pointwise standard errors of
`predict(type = "survival", se.fit = TRUE)`. The limits are symmetric,
`fit` plus or minus a normal quantile times `se.fit`, and a profile's
own limits are cut off at 0 and `tau`. Where
[`predict()`](https://rdrr.io/r/stats/predict.html) cannot give a
standard error, `se.fit`, `lower` and `upper` are `NA`, with its
warning.

A fit with `weights` other than 1 gets no standard error. The package
has no robust variance, and the model-based one is wrong for propensity
or sampling weights.

A fit with `event_weights` other than 1 is refused: \\\exp(-H)\\ is then
not the probability of remaining event-free, so the area is not a mean
event-free time.

## See also

[`predict.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/predict.hazard.md)
for the survival curve,
[`hzr_kaplan()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_kaplan.md)
for the nonparametric estimate.

## Examples

``` r
data(avc)
avc <- na.omit(avc)
fit <- hazard(survival::Surv(int_dead, dead) ~ mal, data = avc,
              theta = c(mu = 0.05, nu = 0.5, mal = 0), dist = "weibull",
              fit = TRUE)
# Mean months alive in the first 60, with and without malalignment
hzr_rmst(fit, tau = 60, newdata = data.frame(mal = c(0, 1)),
         contrast = c(2, 1))
#>   profile tau       fit   se.fit     lower     upper
#> 1       1  60  50.25299 1.371891  47.56414 52.941850
#> 2       2  60  36.71517 3.514003  29.82785 43.602494
#>     2 - 1  60 -13.53782 3.775653 -20.93796 -6.137674
```
