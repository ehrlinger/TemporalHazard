# Bootstrap resampling for hazard model coefficients

Resample data with replacement, refit the hazard model on each
replicate, and accumulate coefficient distributions. Returns a tidy data
frame of per-replicate estimates with summary statistics. This is the R
equivalent of the SAS `bootstrap.hazard.sas` macro.

## Usage

``` r
hzr_bootstrap(
  object,
  n_boot = 200L,
  fraction = 1,
  seed = NULL,
  verbose = FALSE,
  scope = NULL,
  direction = c("both", "forward", "backward"),
  criterion = c("score", "wald", "aic"),
  slentry = 0.3,
  slstay = NULL,
  max_steps = 50L,
  max_move = 4L,
  force_in = character(),
  force_out = character(),
  id = NULL,
  ...
)

# S3 method for class 'hzr_bootstrap'
print(x, digits = 4, ...)
```

## Arguments

- object:

  A fitted `hazard` object (with `fit = TRUE`).

- n_boot:

  Integer: number of bootstrap replicates (default 200).

- fraction:

  Numeric in (0, 1\]: fraction of data to sample per replicate (default
  1.0 for full bootstrap; \< 1 for bagging).

- seed:

  Optional integer random seed for reproducibility. When supplied, the
  call runs `set.seed(seed)` and resamples from there, so the same seed
  gives the same replicates. This sets the session's random number
  stream, as [`set.seed()`](https://rdrr.io/r/base/Random.html) would:
  after the call it continues from where the bootstrap's draws left it,
  not from where it was before. To keep a stream of your own, save
  `.Random.seed` before the call and restore it after, or use
  [`withr::with_preserve_seed()`](https://withr.r-lib.org/reference/with_seed.html).
  Pass `NULL` (the default) to resample from the caller's current stream
  instead, which the bootstrap then advances as it draws.

- verbose:

  Logical; if `TRUE`, display a text progress bar over the `n_boot`
  replicates (via
  [`utils::txtProgressBar()`](https://rdrr.io/r/utils/txtProgressBar.html)).

- scope:

  **Experimental.** Candidate variable scope for embedded stepwise
  selection during each bootstrap replicate. The argument and the shape
  of the object it returns may change in a future release; see the
  "Selection mode is experimental" section below. `NULL` (default)
  preserves the original fixed-formula bootstrap: every replicate refits
  `object`'s exact model, and `summary$pct` is ~100 unless replicates
  fail or a phase vanishes in some. When supplied (a one-sided formula,
  character vector, or, for multiphase fits, a named list of one-sided
  formulas keyed by phase, matching
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)'s
  `scope`; a two-sided formula is an error), each replicate runs a fresh
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  selection instead; see Details.

- direction, slentry, slstay, max_steps, max_move, force_in, force_out:

  Passed through to
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  on each replicate when `scope` is supplied. With `scope = NULL`
  nothing reads them, so a value other than the default is an error; the
  default's own value is accepted, whether or not it was passed, so that
  a wrapper forwarding its defaults still works.
  `direction = "backward"` with a non-empty `scope` is an error too: a
  backward screen does not read `scope`. For a backward screen on each
  replicate, pass an empty scope such as `~ 1`. See
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  for definitions and defaults.

- criterion:

  Entry / retention rule passed through to
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  on each replicate when `scope` is supplied; with `scope = NULL`, a
  value other than the default is an error. One of `"score"` (default),
  `"wald"`, or `"aic"`. `"score"` reproduces C/SAS HAZARD's `SELECTION`
  statistic and needs no per-candidate refit, which is what makes a
  bootstrap screen over many candidates tractable. Following SAS, the
  variance used during *selection* is approximate (shaping-parameter
  covariances are ignored); final-model standard errors are unaffected.
  For single-distribution fits, `"score"` computes the observed
  information numerically via the suggested numDeriv package and errors
  if it is not installed; a multiphase fit uses the analytic Hessian
  instead, and needs numDeriv only when any row is left- or
  interval-censored, where the analytic Hessian declines. See
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md).

- id:

  Optional patient identifier, for data with more than one row per
  patient, such as time-varying covariates in counting-process form
  (`Surv(start, stop, event)` or `time_lower =`). Either the name of a
  column of the fit's `data`, or a vector with one value per row of the
  data stored on the fit. Prefer the column name: the stored data leave
  out rows at time 0 but keep rows with a missing covariate, which the
  fit did not use, so a vector built from the original data, or from the
  rows the fit used, can be the wrong length. When given, each replicate
  draws patients with replacement and keeps every row of each patient
  drawn, so a patient drawn twice contributes all of its rows twice, and
  `fraction` counts patients rather than rows. This is SAS `%HAZBOOT`
  with `_TVC=1, _IDVAR=`. The default, `NULL`, resamples rows, which
  treats each row as a patient: it splits a patient's segments across
  replicates when they are not. A fit with entry times and no `id` draws
  a warning saying so, because the rows may not be patients; with one
  row per patient (plain left truncation), the warning can be ignored.

- ...:

  Additional arguments forwarded to
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  (e.g. `control = list(maxit = 500)`, which every `dist` reads) when
  `scope` is supplied. Only `control` and an `objective` equal to the
  fit's are forwarded. `trace` is accepted and ignored, since each
  replicate's screen runs quietly; use `verbose` for progress. Any other
  name is an error, and so is any `...` argument without `scope`.

- x:

  An `hzr_bootstrap` object.

- digits:

  Number of decimal places for formatting.

## Value

A list with class `"hzr_bootstrap"` containing:

- replicates:

  Data frame with columns `replicate`, `parameter`, `estimate` and
  `restarted`, one row per parameter per successful replicate.
  `restarted` is `TRUE` on every row of a replicate whose fit ran a
  shape parameter to a limit and was rescued by a restart, so its
  estimates are the restart's.

- summary:

  Data frame with columns `parameter`, `n`, `pct`, `mean`, `sd`, `min`,
  `max`, `ci_lower`, `ci_upper`, one row per parameter. In
  `mode = "select"`, `pct` is the selection frequency and the other
  statistics are conditional on selection. A free parameter whose `sd`
  is 0, to within rounding, across two or more replicates draws a
  warning naming it: the replicates did not re-estimate it. Parameters
  the fit holds fixed are exempt: those held by `hzr_phase(fixed = )`
  and shapes a constraint derives. A conserved `log_mu` is not exempt:
  it is re-solved in every replicate.

- n_success:

  Number of successfully converged replicates.

- n_failed:

  Number of replicates that failed: the refit stopped with an error,
  returned something other than a fit, returned a non-finite objective
  or one at the optimizer's -1e10 sentinel (which stands in for a
  likelihood that could not be evaluated), did not converge, returned a
  finite objective but no parameter estimates, or reported convergence
  on a likelihood that is flat or still rising past its estimate. A
  single-distribution refit that ends where the likelihood is not
  defined reports no objective, so it fails as a non-finite objective,
  not at the sentinel (#486).

- failure_reasons:

  Named integer vector counting why replicates failed, most common
  first: the refit's error message (or `"error with an empty message"`),
  except that a refit
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  refused because a shape parameter ran to a limit is counted under one
  short reason such as `"limit: early.nu ran to 0"`,
  `"refit returned a <class>, not a fit object"` (`"an <class>"` when
  the class begins with a vowel; or
  `"... with no \code{fit}, not a fit object"`),
  `"refit returned no parameter estimates"`, or
  `"non-finite objective (did not converge)"` (the reason for a
  single-distribution refit that ends where the likelihood is not
  defined, \#486), or
  `"objective at the optimizer's -1e10 sentinel (no log-likelihood)"` (a
  refit whose reported objective is still the sentinel), or
  `"refit did not converge (converged = FALSE)"` (a refit that reports
  `converged = FALSE`, including one stopped on a score that is not
  finite, \#518), or
  `"likelihood flat or still rising past the estimate (not a unique finite maximum)"`
  (a refit that reports convergence where stepping its estimates further
  out, along a coefficient or the direction its standard errors or
  Hessian say is flattest, does not lower the log-likelihood. Under
  separation in the resample an estimate is at infinity; with collinear
  columns the estimates are finite but not determined; and a refit can
  also stop short of a finite maximum, with the log-likelihood still
  rising where it stopped (#662). Such replicates also draw a warning
  naming their count, \#654), or, in select mode,
  `"base refit did not converge"` (a base refit with a non-finite
  objective) or `"base refit did not converge (converged = FALSE)"` (a
  base refit that reports `converged = FALSE`: the screen measures its
  candidates against the base, so the replicate is not screened). It
  sums to `n_failed`, and is an empty named integer vector, never
  `NULL`, when none failed. When every replicate fails,
  `hzr_bootstrap()` also warns, naming the most common reason.

- n_restarted:

  Number of successful replicates whose first fit ran a shape parameter
  to a limit and was refitted from a grid of other starts, the restart
  winning. Such a replicate counts as a success. With a `scope`, a
  replicate also counts when the refit of its base model was restarted,
  since every candidate was measured against it. It is reported for
  every multiphase fit, including when it is 0, and is `NA` for any
  other model, which has no limit check.

- restart_reasons:

  Named integer vector counting the restarted replicates by the limit
  that triggered the restart, for example `"limit: early.nu ran to 0"`,
  most common first. It sums to `n_restarted`, and is an empty named
  integer vector when none were restarted.

- n_vanished_replicates, vanished_phases:

  The number of successful replicates in which a phase of a multiphase
  fit had no events left to fit, and a named integer vector counting
  them by phase. Such a phase's estimates are not determined, so the
  replicate gives none for it and keeps those of the other phases. The
  `n` of that phase's rows in `summary` is then below `n_success`, and
  their statistics describe only the resamples in which the phase was
  found; a phase lost from all of them has rows with `n` 0 and `NA`
  statistics. Refit mode only: in select mode such a replicate fails.

- n_uncomputable_replicates:

  Select mode only: number of otherwise successful replicates whose
  screen stopped because no remaining candidate could be tested (its
  score statistic, or for a removal its Wald statistic, could not be
  computed), rather than because no candidate met `slentry` or `slstay`.
  A non-zero count means every reported selection frequency is biased: a
  candidate such a replicate could not test for entry counts as not
  selected, and one it could not test for removal as selected. A
  replicate that went on after deciding a variable without a Wald test
  (`wald_no_variance`) is not counted here unless it also stopped, and
  gets a warning of its own either way. Always `0` in refit mode.

- uncomputable_reasons:

  Select mode only: named integer vector counting *why* candidate scores
  were unavailable, summed over every replicate.
  `information_indefinite` is the one to read first: it marks candidates
  whose effect is too large for the score test's approximation at zero,
  typically strong variables. Those are refit and Wald-tested
  automatically, so a candidate reaching this count is one whose refit
  also failed and which therefore went untested, understating its
  selection frequency. `rows_differ` (under `criterion = "aic"`) and
  `loglik_below_base` (under any criterion) mark entries a replicate
  declined without comparing them. Such an entry counts as not selected
  unless a later step of the same replicate tested and entered it, so
  these can understate a selection frequency; a warning gives how many
  replicates completed after declining one. The tally counts attempts,
  not distinct candidates. Empty in refit mode.

- n_nonmonotone_replicates:

  Select mode only: number of otherwise successful replicates in which a
  forward step *lowered* the log-likelihood, or the SAS objective (see
  `objective_name`). Entered models are nested, so this cannot occur at
  the optimum; such a replicate continued from a refit that did not
  converge, and its later selections are pooled on the same footing as
  any other. Always `0` in refit mode.

- n_wald_fallback_replicates, n_wald_fallbacks:

  Select mode only: the number of otherwise successful replicates that
  entered at least one variable on a Wald test instead of the score
  statistic, and the total number of such entries across all replicates.
  The score criterion declines a candidate whose observed information is
  indefinite at `beta = 0` (which happens when the effect is *large*),
  so those candidates are refit and Wald-tested rather than dropped. A
  high count means much of the selection was decided by a different
  criterion from the one requested, which matters most here: these
  entries drive the pooled selection frequencies on the same footing as
  every other. Always `0` in refit mode.

- n_unrep_scale_replicates:

  Number of successful replicates that reported a Weibull scale `mu`
  that cannot be represented (`Inf`, `0` or a subnormal number), so the
  summary of `mu` is not usable. `0` for any other distribution.

- n_possible_false_max_replicates:

  Number of successful replicates with a fit, the base fit or a refit,
  that reported convergence with a relative gradient above 1e-3, where a
  fit can stop well below its best log-likelihood. Their estimates are
  pooled with the others.

- n_gradient_fail_replicates:

  Number of successful replicates with a fit that stopped on
  [`nlm()`](https://rdrr.io/r/stats/nlm.html) code 4 or 5 and failed the
  relative-gradient test, so its estimates may not be at the maximum.
  Pooled with the others.

- n_refit_failed_replicates, n_refit_stopped_replicates:

  Select mode only: the number of successful replicates whose screen had
  a candidate refit fail, so that candidate was never tested, and how
  many of those screens stopped on it. Always `0` in refit mode.

- n_wald_untested_replicates:

  Select mode only: number of successful replicates that decided a
  variable without a Wald test, because its variance was unavailable.
  Always `0` in refit mode.

- n_declined_replicates:

  Select mode only: number of successful replicates that completed after
  declining a candidate entry without testing it, so its selection
  frequency may be understated. Always `0` in refit mode.

- n_flagged_replicates:

  Number of successful replicates that meet at least one of the
  conditions counted by `n_unrep_scale_replicates`,
  `n_possible_false_max_replicates`, `n_gradient_fail_replicates`,
  `n_uncomputable_replicates`, `n_refit_failed_replicates`,
  `n_wald_untested_replicates`, `n_declined_replicates` or
  `n_nonmonotone_replicates`, each replicate counted once. A replicate
  can meet several, so this is not their sum.
  [`print()`](https://rdrr.io/r/base/print.html) reports it.

- mode:

  `"refit"` (fixed-formula bootstrap) or `"select"` (embedded stepwise
  selection).

- objective_name:

  `"log-likelihood"`, or `"SAS objective"` when `object` was fitted with
  `objective = "sas"` and reads an interval-censored row, where the
  maximized value is not a log-likelihood. The messages and
  [`print()`](https://rdrr.io/r/base/print.html) name it.

- scope:

  Only present when `mode == "select"`: the candidate scope used.

- unresolved:

  Only present when `mode == "select"`: the `$scope$unresolved` record
  of the up-front
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  screen on the original data, the names in `force_in`, `force_out` and
  a character `scope` that matched nothing and were ignored.
  [`print()`](https://rdrr.io/r/base/print.html) shows a line when any
  is non-empty.

Each `n_*_replicates` count also draws a warning when it is above 0. The
fields keep that record when the warning is suppressed or the result is
saved.

## Details

When `scope` is supplied, each replicate instead runs a fresh
[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
selection on the resampled data, starting from a refit of `object`'s own
model there, instead of refitting `object`'s exact formula. The shapes
are fixed in that refit only where `object` fixes them. This is the R
equivalent of the SAS `%HAZBOOT` macro: fit the hazard shape with no
covariates, fix it with `hzr_phase(..., fixed = "shapes")`, and pass
that fit as `object`; the screen then counts how often each candidate
covariate enters the model. `summary$pct` then reports the selection
frequency across replicates, and `summary$mean`/`sd`/`ci_*` describe the
coefficient distribution conditional on selection.

A replicate in which any fit (the base refit, a stepwise refit or the
final fit) may not be a maximum, by the rule
[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
warns on with class `"hzr_possible_false_maximum"`, is counted, and
`hzr_bootstrap()` warns once with that count. Such replicates are kept
in the pooled results. Two more kinds of replicate are counted, warned
about once and kept in the same way: one whose base refit or final fit
stopped on [`nlm()`](https://rdrr.io/r/stats/nlm.html) code 4 or 5 and
failed the relative-gradient test, and, in selection mode, one whose
screen had a candidate refit fail, so that candidate was never tested.

Every replicate refits the model `object` was fitted with: its stored
`phases`, `dist`, `time_windows`, `objective` and starting values, and
the formula it was given, even if you have since reused a variable that
held one of them. If something a formula reads, such as `cutoff` in
`age > cutoff`, has changed so that the formula no longer builds the
design `object` was fitted to, `hzr_bootstrap()` stops and names the
formula. A fit saved by version 1.4.2 or earlier did not keep its
starting values. If a fit made at top level was given them by name or as
an expression, such as `theta = th` or `theta = st$theta`, each
replicate reads `th` or `st` again, so refit the model or leave that
variable unchanged.

## Selection mode is experimental

Everything reached through `scope` (the selection arguments, and the
`summary$pct` selection frequencies they produce) is new and should be
treated as unstable. The fixed-formula bootstrap (`scope = NULL`) is not
affected and has been stable since 0.9.3.

Two reasons to expect change. The first is that the design is still
being read off real runs rather than settled in advance: production
screens have already moved the defaults once and turned up several ways
a screen could report success while selecting nothing.

The second is scale, and it is the one to plan around. A screen over a
large candidate pool runs for hours, and this function writes nothing
until its final replicate, so a run that dies late loses everything.
There is no built-in way to split one screen across processes and
combine the parts. If you are running at that scale, drive
`hzr_bootstrap()` in chunks from your own script and pool the replicates
yourself: deriving each chunk's seed from its chunk number, offsetting
replicate ids so a variable selected in two chunks is not counted once,
and recomputing frequencies from the pooled replicates rather than
averaging across chunks. Whatever eventually covers that inside the
package may well change this function's interface.

## See also

[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
for model fitting,
[`vcov.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/vcov.hazard.md)
for Hessian-based standard errors,
[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
for the selection procedure used when `scope` is supplied.

## Examples

``` r
# A quick run: ten resamples of a two-covariate Weibull fit.
data(avc)
avc <- na.omit(avc)
fit <- hazard(
  survival::Surv(int_dead, dead) ~ age + mal,
  data  = avc,
  dist  = "weibull",
  theta = c(mu = 0.01, nu = 0.5, 0, 0),
  fit   = TRUE
)
bs_small <- hzr_bootstrap(fit, n_boot = 10, seed = 123)
print(bs_small)
#> Bootstrap inference for hazard model
#> Mode: fixed refit 
#> Replicates: 10 successful, 0 failed
#> Flagged replicates (pooled with the others): none
#> 
#>  parameter  n pct    mean     sd     min     max ci_lower ci_upper
#>         mu 10 100  0.0005 0.0004  0.0001  0.0013   0.0001   0.0012
#>         nu 10 100  0.2225 0.0121  0.2041  0.2392   0.2050   0.2383
#>        age 10 100 -0.0069 0.0025 -0.0104 -0.0036  -0.0103  -0.0036
#>        mal 10 100  0.8405 0.2968  0.2720  1.2682   0.3501   1.2492

# \donttest{
# More resamples give more stable intervals.
bs <- hzr_bootstrap(fit, n_boot = 50, seed = 123)
print(bs)
#> Bootstrap inference for hazard model
#> Mode: fixed refit 
#> Replicates: 50 successful, 0 failed
#> Flagged replicates (pooled with the others): none
#> 
#>  parameter  n pct    mean     sd     min     max ci_lower ci_upper
#>         mu 50 100  0.0004 0.0004  0.0000  0.0023   0.0000   0.0012
#>         nu 50 100  0.2219 0.0144  0.1957  0.2620   0.1984   0.2457
#>        age 50 100 -0.0062 0.0028 -0.0129 -0.0022  -0.0125  -0.0029
#>        mal 50 100  0.8481 0.2710  0.2720  1.3901   0.4319   1.3463

# Embedded stepwise selection: screen candidate covariates for how
# often they enter the model across resamples (R equivalent of SAS
# %HAZBOOT).
base <- hazard(
  survival::Surv(int_dead, dead) ~ 1,
  data  = avc,
  dist  = "weibull",
  theta = c(mu = 0.01, nu = 0.5),
  fit   = TRUE
)
bs_sel <- hzr_bootstrap(base, n_boot = 20, seed = 123,
                         scope = ~ age + mal,
                         slentry = 0.3, slstay = 0.2)
print(bs_sel)
#> Bootstrap inference for hazard model
#> Mode: embedded stepwise selection 
#> Replicates: 20 successful, 0 failed
#> Flagged replicates (pooled with the others): none
#> 
#>  parameter  n pct    mean     sd     min     max ci_lower ci_upper
#>        age 20 100 -0.0067 0.0030 -0.0120 -0.0022  -0.0114  -0.0027
#>         mu 20 100  0.0005 0.0006  0.0001  0.0023   0.0001   0.0021
#>         nu 20 100  0.2255 0.0142  0.2041  0.2620   0.2061   0.2543
#>        mal 19  95  0.8695 0.2897  0.4850  1.3571   0.4970   1.3289
# }
```
