# Build and optionally fit a hazard model

Creates a `hazard` object and optionally fits it via maximum likelihood.
This mirrors the argument-oriented workflow of the legacy HAZARD C/SAS
implementation: supply starting values in `theta` and the function will
optimize to produce fitted estimates.

## Usage

``` r
hazard(
  formula = NULL,
  data = NULL,
  time = NULL,
  status = NULL,
  time_lower = NULL,
  time_upper = NULL,
  x = NULL,
  time_windows = NULL,
  theta = NULL,
  dist = "weibull",
  phases = NULL,
  fit = FALSE,
  weights = NULL,
  control = list(),
  objective = c("likelihood", "sas"),
  event_weights = NULL,
  ...
)
```

## Arguments

- formula:

  Optional formula with a `Surv()` object on the left. Right-censored
  (`Surv(time, status)`), left-censored
  (`Surv(time, event, type = "left")`), interval-censored
  (`type = "interval"` or `"interval2"`) and counting-process
  (`Surv(start, stop, event)`) forms are all accepted. `Surv()` codes
  censoring status with different integers than this package does; the
  formula path translates them, so write `Surv()`'s codes here. A plain
  `status` vector takes this package's codes; a `Surv` passed as
  `status` is translated the same way as here. Every distribution
  carries its own intercept: its baseline parameter, the one the
  covariates add to, already plays that role, so the design never has
  one: removing it (`~ 0 + age`, `~ age - 1`) is ignored with a warning,
  and builds the design of `~ age`. A `.` on the right-hand side stands
  for every column of `data` that the `Surv()` term does not use, as in
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html).
  When provided, overrides direct time/status/x arguments and extracts
  from data. Example:
  `hazard(Surv(time, status) ~ x1 + x2, data = df, dist = "weibull", fit = TRUE)`.

- data:

  Optional data frame. On the formula path it supplies the model frame,
  and `weights` is evaluated in its scope. On the vector path `time`,
  `status`, `time_lower`, `time_upper` and `weights` are evaluated in
  its scope, the way
  [`base::subset()`](https://rdrr.io/r/base/subset.html) and
  [`base::transform()`](https://rdrr.io/r/base/transform.html) do: a
  bare column name resolves to that column, and anything that is not a
  column (`df$col`, a local vector, a literal) falls through to the
  calling environment. A column of the same name as a caller variable
  wins, and because that silently discards the caller's vector (the way
  a wrapper forwarding its own argument by name does), such a name
  raises a warning naming the symbol and the argument. The warning reads
  the names written in the expression. When the argument is the name
  alone, it says the column was used. When the name is part of a larger
  expression, it does not say which value was read: the expression may
  never evaluate the name (an unused function argument), may rebind it
  first (a loop variable, an assignment) or may evaluate it somewhere
  else ([`with()`](https://rdrr.io/r/base/with.html)), and the warning
  cannot tell. A name chosen at run time, as in `get(nm)` or
  `eval(as.name(nm))`, resolves the same way, column first, as it does
  in [`stats::lm()`](https://rdrr.io/r/stats/lm.html), but is not
  checked; the vector path has behaved so since 1.2.2. No second
  evaluation is made to compare the two values, because evaluating an
  expression such as `runif(n)` twice gives two different vectors.
  Masked arguments are validated like any other, so an `NA` in a masked
  column errors: an `NA` count on the SAS `ICENSOR` path reaches
  `weights` and stops with `'weights' must be non-negative and finite`.
  A named element of `data` that is a **function** is refused, on both
  paths, as [`stats::lm()`](https://rdrr.io/r/stats/lm.html) refuses it.
  Because the mask sits in front of the calling frame, such an element
  would be called in place of the function an expression names
  (`weights = rep(1, n)` calling a `rep` held in `data`), and the fit
  would change with nothing to show for it. An S4 generic and a
  reference-class generator are functions for this purpose. A
  list-column of functions is a list, not a function, and is unaffected,
  as is an element with no name, which no expression can look up; but an
  `NA_character_` name is refused, because R binds such an element under
  the symbol `` `NA` `` and a call reaches it. Remove the element and
  define the helper in the calling environment. A vector argument,
  `weights` and the formula's `Surv()` response all see that environment
  (the response since \#447).

- time:

  Numeric follow-up time vector. A row whose time is 0 is dropped before
  fitting, whatever its status, as PROC HAZARD drops it (`TIME <= 0` is
  inadmissible there). The time tested is the row's upper bound: `time`
  for an exact or right-censored row, `time_upper` for a left- or
  interval-censored one; a lower bound or entry time of 0 is admissible.
  `hazard()` warns with the count (class `"hzr_time_zero_dropped"`), and
  every row stored on the fit is what remains.
  `fit$data$dropped_time_zero` is the count and
  `fit$data$dropped_time_zero_rows` their positions among the rows
  given. On the formula interface the response and design are then built
  on the retained rows, as if the dropped ones had not been given, so a
  data-dependent term such as `scale(age)` uses the retained rows. Two
  inputs are refused because they cannot follow the rows: a response
  whose values change once the rows are dropped, such as
  `Surv(time - min(time), status)`, and a formula that reads a per-row
  value from outside `data`. The second is read two ways. A variable
  named in the formula is refused when it is not a column of `data`. A
  helper that reads an outside vector inside its body, such as
  `function(a) a + g[seq_along(a)]`, names no such variable, and on the
  retained rows would pair them with the first elements of `g`. So the
  formula's variables are evaluated on every row in order, and again
  with the retained rows first, in their order, as the fit sees them; a
  variable that then gives a retained row a different value is refused
  (#590). Both times every row is present, so
  [`scale()`](https://rdrr.io/r/base/scale.html),
  [`poly()`](https://rdrr.io/r/stats/poly.html), `ns()` and factors
  pass, including a factor whose levels are taken in order of
  appearance. A term that cannot be evaluated on the dropped rows, such
  as [`poly()`](https://rdrr.io/r/stats/poly.html) over an NA only they
  carry, is evaluated with those rows replaced by a copy of a retained
  one. A term that depends on the order of the rows, such as
  `cumsum(age)`, or is random, such as `jitter(age)`, is refused unless
  the dropped rows are the last ones. A helper that depends on how many
  rows it is given, such as `tail(g, length(a))` or
  `a * mean(g[seq_along(a)])`, is not caught, because both evaluations
  see every row. Put such a vector in `data`, where it is dropped with
  its rows. A caller-supplied row-aligned input whose row count differs
  from `time`'s is refused before any row is dropped: `x` and `weights`
  on the `time =`/`status =` interface, and `data` wherever a formula
  reads it row by row. (On the formula interface the design is not the
  caller's; it is rebuilt from the retained rows of `data`.)

- status:

  Numeric or logical event indicator vector, or a
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
  object. A `Surv` is read by its `type`, exactly as the formula
  interface reads it, and a `time`, `time_lower` or `time_upper` that
  disagrees with it is an error.

- time_lower:

  Optional numeric vector whose role depends on `status`. Supplying it
  explicitly is **not** a no-op.

  - `status == 2` (interval-censored): the lower bound of the censoring
    interval, defaulting to `time`. Every `dist` reads it this way.

  - `status %in% c(0, 1)` (right-censored or event): the
    counting-process **entry time** when `0 < time_lower < time`, so the
    row contributes `H(time) - H(time_lower)`. Every `dist` reads it
    this way. A value of `0`, or equal to `time`, means no entry time,
    and left `NULL` the entry time is **`0`**.

  - `status == -1` (left-censored): not used; the bound is `time_upper`.

  `time_lower = time` on the status 0 and 1 rows is the mixed-interval
  layout: exact and right-censored rows carry their own time, and only
  the status-2 rows carry a real lower bound. A subject cannot enter the
  risk set after the moment it leaves, so `hazard()` stops with an error
  when a status 0 or 1 row has `time_lower > time`, as SAS HAZARD
  rejects a start time after the exit time. It also stops when rows with
  `time_lower == time > 0` sit beside rows with genuine entry times: in
  counting-process data those are zero-length epochs, which
  [`hzr_repeated_events()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_repeated_events.md)
  can emit and which must be adjusted first.

- time_upper:

  Optional numeric upper bound vector for censoring intervals. Used when
  `status %in% c(-1, 2)`; defaults to `time` if NULL.

- x:

  Optional design matrix (or data frame coercible to matrix). Unlike
  `time` and the other vector arguments, `x` is **not** data-masked:
  `hazard(data = df, time = tt, x = age)` errors with
  `object 'age' not found` where `time = tt` resolves, so write
  `x = df[["age"]]` or use the formula interface.

- time_windows:

  Optional numeric vector of strictly positive cut points for piecewise
  time-varying coefficients. When provided, each predictor column in `x`
  is expanded into one column per time window so each window gets its
  own coefficient.

- theta:

  Numeric starting values for optimization: the shape parameters, then
  one coefficient per column of the design matrix. Required when
  `fit = TRUE` with a single-distribution `dist`; optional for
  `dist = "multiphase"`, which assembles its own starting values from
  `phases` when `theta` is `NULL`. For a multiphase fit, a parameter
  named in `hzr_phase(fixed = )` takes its value from the phase: its
  entry in `theta` must agree, or the fit stops with an error of class
  `hzr_fixed_theta_conflict` whose `parameters` field lists the
  disagreeing names; the message gives both values.

- dist:

  Character baseline distribution label (default `"weibull"`). One of
  `"weibull"`, `"exponential"`, `"loglogistic"`, `"lognormal"`, or
  `"multiphase"`. The single-distribution families differ in the *shape*
  the hazard traces over time; `"multiphase"` builds an additive N-phase
  hazard and requires `phases`. See the **Baseline distributions**
  section for what each means and when to use it.

- phases:

  Optional named list of
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  objects specifying the phases for a multiphase model
  (`dist = "multiphase"`). Names must be unique, and `"total"` and
  `"time"` are reserved: they label the summed column and the column of
  prediction times in the decomposed output of
  [`predict.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/predict.hazard.md),
  so a phase of either name is rejected. See Examples.

- fit:

  Logical; if TRUE, fit the model via maximum likelihood (default
  FALSE).

- weights:

  Optional numeric vector of case weights (non-negative). Each
  observation's log-likelihood contribution is multiplied by its weight,
  censored rows included, as in
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html). Default `NULL` (unit
  weights).

  This is not the SAS `WEIGHT` statement; see `event_weights` for that.
  With `data`, a name is looked up among its columns first and then in
  the calling environment, on both interfaces.
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html) also looks in `data`
  first, but then in the formula's environment rather than the caller's,
  so a formula built inside another function does not bring that
  function's variables with it here. See `data` for the warning raised
  when a name is both. `weights` is evaluated over every row given, so
  an expression that depends on the rows, such as
  `weights = w / mean(w)`, includes any row later dropped for time 0
  (see `time`); compute it in `data` on the rows you intend to fit if
  that matters.

  Very large total weights are not supported. The optimizer treats a
  log-likelihood of -1e10 or below as infeasible, and a weighted
  log-likelihood scales with the sum of the weights, so once that sum
  nears 1e10 a genuine fit can be refused, with a warning of class
  `"hzr_infeasible_start"` and `converged = FALSE`. Rescale such weights
  before fitting, for example to a mean of 1. The point estimates do not
  change; the standard errors do, because they scale with the total
  weight (#513).

- control:

  Named list of control options (see Details).

- objective:

  Which interval-censored contribution the multiphase likelihood
  accumulates. `"likelihood"` (default) uses the interval probability
  \\\log(S(l) - S(u))\\. `"sas"` reproduces what `PROC HAZARD`
  accumulates: the event-density term with the instantaneous hazard
  replaced by the interval-mean hazard over \\(l, u\]\\. Applies only to
  `dist = "multiphase"`; exact-event and right-censored rows are
  unaffected either way.

  `"sas"` requires data it can represent: no left-censored rows
  (`PROC HAZARD` has no left-censoring statement) and a positive width
  on every interval-censored row (the interval-mean hazard divides by
  \\u - l\\). Both are properties of the data rather than of the fit, so
  they are checked when the argument is supplied, including under
  `fit = FALSE`, which therefore stops rather than returning an unusable
  object.

- event_weights:

  Optional numeric vector of event weights (non-negative, finite), for
  `dist = "multiphase"` only. Default `NULL` (no event weighting). Each
  row's log hazard on an exact event, and its interval density under
  `objective = "sas"`, is multiplied by its event weight; the cumulative
  hazard is not. The estimand is a hazard of event magnitude per unit of
  (case-weighted) exposure, so a row with event weight 3 counts as three
  events over one row's follow-up, where a case weight of 3 counts the
  row's follow-up three times as well. The two combine: the event term
  carries `weights * event_weights`, and the exposure `weights` alone.
  Conservation of Events conserves the event-weighted count against the
  case-weighted cumulative hazard.

  This is the SAS `WEIGHT` statement, as PROC HAZARD C-Version 4.3.0
  (the production build) and the source after `ehrlinger/hazard#57`
  apply it: \\c_1 w \log h + c_3 w \log \Delta H - (c_1 + c_2 + c_3)
  \Delta H\\. The SAS equivalent is
  `event_weights = ifelse(status == 0, 1, WT)` with the event, interval
  or censoring count as `weights`, which is what
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  writes (#840). Interval-censored rows need `objective = "sas"`,
  because the interval probability \\\log(S(l) - S(u))\\ has no separate
  event term to weight, and left-censored rows are refused for the same
  reason. Evaluated and subset like `weights`.

  Event weights that are not counts make the fit a quasi-likelihood. The
  standard errors depend on their units: multiply them all by k and
  every `log_mu` moves by \\\log k\\ while its standard error falls by
  \\\sqrt{k}\\. Compare the log-likelihood and AIC only between fits
  with the same event weights; the log-likelihood scales with their
  units and the parameter count does not, so AIC-based selection
  ([`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  with `criterion = "aic"`) can choose a different model when they are
  rescaled. Keep them near 1 on average: the optimizer's convergence
  test is not relative once the log-likelihood is below 1 in size, as in
  SAS, so weights around 0.001 can stop a fit well short of its maximum
  with `converged = TRUE`. \\\exp(-H)\\ is no longer the probability of
  remaining event-free, so `predict(type = "survival")` and the
  Kaplan-Meier overlay in
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  do not compare as they do for an unweighted fit. An event with weight
  0 adds its follow-up and no event. A fit with event weights that sum
  to 0 over the event rows it uses, after rows with a missing covariate
  are dropped, is refused.

- ...:

  Additional named arguments retained for parity with legacy calling
  conventions.

## Value

An object of class `hazard`, a named list with components: `call` (the
matched call), `spec` (model specification: `dist`, `control`,
`time_windows`, `phases`), `data` (input data: `time`, `status`, `x`,
`weights`, etc.), `fit` (optimisation results: `theta`, `objective`, the
maximized log-likelihood, so larger is better, or PROC HAZARD's
objective under `objective = "sas"`
([`summary()`](https://rdrr.io/r/base/summary.html) reports which, as
its `objective`); `converged`, `se`, `vcov`, `counts`, `message`, and
`rel_gradient`, `rel_gradient_reason` and `polish_code` and
`polish_unkept`, the SAS/C acceptance test, and `unit_gradient` and
`settled`, the test that does not depend on a covariate's units and the
second search it calls for, all described under "Convergence"; all
`NULL` when `fit = FALSE`; multiphase fits add `starts`, one row per
optimisation start with its `status` (`"ok"`, `"nonconverged"`,
`"infeasible"`, `"nonfinite"` or `"error"`), `objective` (on the same
scale as the fit's, so the best start has the largest; `NA` unless the
start reached a point where the likelihood is defined, and recorded as
the optimizer returned it, before any Conservation of Events adjustment
to the conserved phase's scale), `convergence` (the
[`optim`](https://rdrr.io/r/stats/optim.html) code, `0` for success),
whether it was the `best` and so the reported fit, the `message` of any
error, and `coords`: each start is searched twice when the fit has
covariates, on the raw parameters and with each covariate coefficient
measured per standard deviation of its covariate, and `coords` names the
search kept, `"raw"` or `"standardised"`. The standardised search is
kept only when it reaches a higher objective by more than `1e-6`
relative; a tie goes to the raw search. A kept restart for a `nu` near 0
(see "Convergence") is a standardised one. A start that stops at `maxit`
has a finite `objective` and can win the selection, so `status`
distinguishes it from one that converged. Every fit carries `weak`,
which takes one of three values: a list, when the likelihood is
near-flat along a parameter combination, giving the `params` spanning
that direction, their squared loadings (`weights`), the strongest
pairwise `correlation` among them, the Hessian `rcond` and
`n_directions`, the number of near-flat directions found (when a single
parameter carries the direction on its own, the list has one `params`
entry, `single = TRUE`, its `estimate`, and `correlation = NA`, and
`se_metric`, its standard error on the log scale; only a g3 shape,
`gamma`, `alpha` or `eta`, or a multiphase phase's `log_mu`,
`log_t_half` or `log_tau`, is named this way, the last three when their
standard error exceeds 10 log units, and with `weights = NA`); `NULL`
when the fit was examined and is well identified; and `NA` when the
check could not run because no usable Hessian was available, which
includes an unfitted object, an install without the suggested numDeriv,
a Hessian that is not positive-definite (unless a ridge was found, which
is reported), and an ill-conditioned fit in which an estimated parameter
has no finite variance and no ridge was found among the others, since
that parameter was not examined. Test with `is.list(fit$fit$weak)`, not
`!is.null()`: the `NA` case has not been examined and must not be read
as a clean result), `engine` (implementation tag, `"native-r-m2"`), and
two fields recording what the fit did not do: `degraded`, a character
vector of the steps not performed, in the fixed order `"fitting"`,
`"standard_errors"`, `"conserved_phase_variance"`,
`"weak_direction_check"`, `"boundary_check"`,
`"conservation_of_events"`, and empty when nothing was lost; and
`degraded_causes`, a character vector with the same names giving the
reason for each. [`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) always show them as a
"Not done in this run" block, which reads "none" when nothing was lost.
`fit$fit$weak` is `NA` exactly when `"weak_direction_check"` is listed.

`fit$fit$boundary` is its sibling and takes the same three states, for
phases whose fit sits where their parameterisation breaks down: `NULL`
when the check ran and found nothing, a list of records when it found
something, and `NA` when it did not run; it is `NA` exactly when
`"boundary_check"` is listed in `degraded`, with the reason in
`degraded_causes`. Each record carries `mechanism`, `phase`, `parameter`
and a printable `detail`. The mechanisms are `"unbounded_phase"`, a
`"hazard"` phase whose `t_half` is below the first observed time;
`"phase_discontinuity"`, a `"cdf"` or `"hazard"` phase whose shape has
collapsed to a step the observed times cannot resolve (it can lie inside
the data); `"phase_beyond_data"`, a `"cdf"` or `"hazard"` phase whose
`t_half` lies past the last observed time, where its `G` is still
numerically 0 and `t_half` is not identified. On a multiphase fit these
three, on a shape parameter left free, are the limits that trigger the
restart described under `fit$fit$limit` below, so a fit `hazard()`
returns does not carry one. Two more are made at setup, before the fit:
`"g3_alpha_one"` (a g3 phase with `alpha` fixed at 1, re-expressed as
PROC HAZARD does, see
[`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md))
and `"g3_fixge2_alpha_start"` (a free `alpha` start moved to 2/3 under
`constraint = "eta_gamma"`). Two more are made after it.
`"g3_corner_supremum"` is a g3 phase under `constraint = "eta_gamma"`
whose estimated `gamma` converged below 1000 although the log-likelihood
is higher at a much larger `gamma`, with any fixed `tau` or `alpha`
held. The estimate is then not the maximum-likelihood one, and the
supremum may lie at `gamma = Inf`. A fixed `gamma`, and a fit with left-
or interval-censored rows, are not examined. `"coe_no_events_left"` is a
fit under Conservation of Events whose log-likelihood is higher with the
conserved phase's scale sent to zero, where no events remain for that
phase. Both records also carry `gain` and the higher point as
`certificate_theta` with its `certificate_loglik` (the corner record
adds `gamma_hat`); the estimates are not changed. `"coe_phase_vanished"`
is a fit under Conservation of Events that has itself run to that
boundary, or beside it: the conserved phase's largest share of the
cumulative hazard is below `control$phase_share_tol`, or below 1e-8 when
that is set lower. Its record carries `share` and `tol`, and
`warned_by = "phase_share"` when the identifiability warning has already
reported the phase, so that this record raises no warning of its own.
Under a lower threshold, `0` included, that warning is off and the
record is announced itself. When the boundary check could not run and
`fit$fit$boundary` is `NA`, the record is not stored, so it is announced
as well, after the identifiability warning. A fit can carry several
records, in no guaranteed order, so select them by `mechanism`. Only
rows the likelihood reads count as observed times. A fit with any record
that has no `warned_by` raises one warning whose classes are `"hzr_"`
plus each such record's mechanism, all inheriting `"hzr_boundary"`, so
one handler catches the whole family.

- `fit$fit$limit`: `NA` when the limit check did not run (an unfitted
  object, or a non-multiphase model); `NULL` when it ran and found no
  shape parameter at a limit (on a fit that did not converge, or has no
  finite objective, `NULL` means less: the checks that need an optimum,
  the unusable-Hessian and flat-span checks, did not run, and
  [`print()`](https://rdrr.io/r/base/print.html) says so); or a list
  when `hazard()` tried a restart (`trigger`, `original`, `grid`,
  `winner`, `outcome`), which also raises a warning of class
  `"hzr_limit_restarted"` when a restart replaced the fit. A fit that
  cannot be rescued is not returned: `hazard()` stops with class
  `"hzr_limit_refusal"`, and the error's `$fit` holds the drifted fit
  for inspection, with `outcome = "refused"`. A fit whose only flag is a
  flat direction (a ridge), a Hessian that cannot be used (no standard
  errors), or a span check (a `t_half` that moves across the data's
  whole range at no cost, or that does better moved; see
  `control$limit_restart`), tries the same restart but is never refused:
  when no restart does better it is returned unchanged, with
  `outcome = "kept"` and `winner = NA`. An unusable Hessian triggers the
  restart only on a converged fit that nothing else flagged and that has
  a cdf or hazard phase with a free `t_half`. A restart then counts as
  better only when its objective is higher by more than a relative 1e-6
  and its own identification can be checked. It does not trigger the
  restart when the cause is that the numDeriv package is not installed.

- `fit$fit$limit_ridge`: the check for the ridge where `nu` goes to 0
  while `m` grows without bound in a `"cdf"` or `"hazard"` phase. Along
  it the phase tends to a power law in t that stops at 1, and only the
  product `m * nu` is identified. For each such phase with `nu` and `m`
  free and both above 0, the objective is evaluated twice: with `m`
  multiplied by 10 and `m * nu` held (along the ridge), and with `nu`
  doubled (across it). `NA` when the check did not run (an unfitted
  object, a non-multiphase model, or no usable optimum); `NULL` when it
  ran and found nothing; or a list with one record per phase on the
  ridge (`phase`, `outcome`, `change`, `m`, `nu`). `outcome` is `"flat"`
  when the move along changes the objective by less than about 0.23
  while the move across costs more, `"gain"` when the move along raises
  it by more (the fit is not a maximum along the ridge), and
  `"unchecked"` when the moved point could not be evaluated. Changes are
  divided by the mean positive weight, so rescaling the weights does not
  change the verdict. It only reports: no fit is restarted or changed on
  it, and [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) add a `Ridge:` line
  for each record. The z-tests for that phase's `m` and `nu` do not
  apply to a flat record.

- `fit$fit$refit_start`, `fit$fit$refit_objectives` and
  `fit$fit$refit_refusal`: set only on a multiphase fit that
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  refitted to add or drop a term. Each such refit runs twice, from the
  current fit's estimates (`"warm"`) and from the model's default start
  (`"default"`), and keeps the higher objective; when neither start
  gives a usable fit, the default start's outcome is kept: its error is
  raised, or its non-converged fit is returned with both objectives
  `NA`. `refit_start` names the start kept, `refit_objectives` holds
  both objectives (`NA` for a start that failed or did not converge),
  and `refit_refusal`, when present, is the other start's refusal at a
  shape-parameter limit. A fit from `hazard()` itself carries none of
  them.

## Details

Control parameters:

- `maxit`: Maximum iterations of the quasi-Newton (BFGS) optimizer
  (default 1000), applied to each start. A fit whose optimizer reports
  convergence but fails SAS's gradient test is continued with
  [`stats::nlm()`](https://rdrr.io/r/stats/nlm.html) under the same
  limit (see "Convergence"), so raising `maxit` lets that continuation
  run further too. The Nelder-Mead warm-up that a multiphase fit with
  fixed parameters may run first has its own limit, which `maxit` does
  not change. It must be a single finite number of at least 1 (a
  fraction is truncated, as PROC HAZARD truncates `MAXITER`): anything
  else stops `hazard()` at once, fitted or not (#541). A fit with no
  iterations is its starting values, not an estimate; to evaluate a
  model at parameters you supply, use
  [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md).

- `n_starts`: Number of optimization starts for multiphase fits (default
  5). Each start after the first offsets the initial values. The offsets
  are computed by the package without using R's random number stream, so
  a multiphase fit is reproducible without
  [`set.seed()`](https://rdrr.io/r/base/Random.html) and neither reads
  nor changes that stream.

- `start_seed`: Seed selecting the ensemble of multi-start offsets
  (default 3). Any whole number within integer range, negative included.
  Fits are reproducible at any value; vary it to probe a different set
  of starts when a fit is suspected of sitting in a local optimum, and
  compare the resulting `objective` values. A fractional value is
  rejected rather than truncated, since `3.9` and `3` would otherwise
  select the same ensemble without saying so.

- `limit_restart` (multiphase, default `TRUE`): a shape parameter at a
  limit that the boundary checks record (`t_half` below the first or
  past the last observed time, `nu` toward 0 as a step) triggers a
  restart from a fixed grid of starts. The best fit is returned only if
  it has the best objective found and no parameter at a limit; otherwise
  `hazard()` stops with an error of class `hzr_limit_refusal` naming the
  parameter. The error carries the restarts it tried as `$grid` and, for
  inspection, the drifted fit as `$fit` (catch it with
  `tryCatch(..., hzr_limit_refusal = function(e) e$fit)`); that fit's
  `fit$fit$limit$outcome` is `"refused"`, and
  [`print()`](https://rdrr.io/r/base/print.html) says so. A flat
  direction through a shape (the weak-identification reading) only tries
  the grid: a better fit is returned if one is found, and otherwise the
  original fit is returned unchanged. A converged fit whose Hessian
  cannot be used, so that it has no standard errors and its
  identification cannot be checked, also only tries the grid, provided
  nothing else flagged it and some cdf or hazard phase has a free
  `t_half`. A grid start replaces it only when its objective is better
  by more than a relative 1e-6 and its own identification can be checked
  (`outcome = "restarted"`); otherwise the original is kept
  (`outcome = "kept"`). This trigger never refuses on its own, and it
  does not fire when the Hessian is unusable only because the numDeriv
  package is not installed. The original fit is recorded in
  `fit$fit$limit`. Last, on a fit nothing else flagged, a free `t_half`
  of a cdf or hazard phase that lies outside the observed times, or
  whose phase has `m < 0`, is moved by the data's whole log-span, up and
  down, with the phase's other parameters refitted. When either move
  lowers the log-likelihood by less than `0.5 * qchisq(0.5, 1)` (about
  0.23), `t_half` is not identified: with `m < 0`, `nu` and `t_half` run
  to infinity together and the phase is a power law in t over the data.
  A move that raises it fires the check too: the fit is then not a
  maximum, and the record says the move raises the log-likelihood, not
  that the span is flat. When a move cannot be computed (a `t_half` near
  the largest double, or a failed refit) and the other move is not flat,
  the record says the span is unchecked, not flat: nothing was measured.
  This also only tries the grid, and a start wins only if this check is
  clean for it too and its Hessian can be used. With `FALSE` the grid is
  skipped: a limit found by the boundary checks then refuses at once,
  and a flat direction, an unusable Hessian or a flat span returns the
  original fit. None of these checks sees the ridge where `nu` goes to 0
  while `m` grows without bound: such a fit passes them. A separate
  check reports it and changes nothing (`fit$fit$limit_ridge`, below),
  and [`print()`](https://rdrr.io/r/base/print.html) adds a `Ridge:`
  line for it. A large `m` with a `nu` near 0 is that ridge, whatever
  its z-test says; fix one of them (`fixed = "nu"` or `fixed = "m"`) and
  compare the fits. Where that check could not run,
  [`print()`](https://rdrr.io/r/base/print.html) says the ridge was not
  checked.

- `phase_share_tol`: Threshold for the multiphase identifiability
  warning (default 1e-8). A phase is reported as having left the model
  when it supplies less than this share of the cumulative hazard at
  every observed time (it never started; neither its `mu` nor its shape
  is identified), or when its contribution varies by less than this
  relative amount across them (it finished before the first observation
  and acts as a constant offset; `mu` stays identified, the shape
  parameters do not). A third condition is a property of the observed
  times rather than of any phase: when their own relative range falls
  below this threshold and no phase's contribution varies across them,
  they separate no phase from any other and none of the shapes is
  identified. That verdict is withheld when the fit supplies
  counting-process entry times or interval bounds that add enough
  evaluation points the measure did not see. "Enough" is counted, not
  assumed: with the event times tied, each added point supplies one more
  functional of the parameters, and one more than the number of added
  points must reach the number of free parameters. A zero entry time, or
  a bound equal to an event time, adds nothing and does not count. The
  count is deliberately conservative: it does not credit the extra
  functional that a zero entry time makes separately observable, so a
  fit can be warned about while being identified. For the same reason
  the per-phase measures can overstate what an interval-censored or
  left-truncated fit loses, since a phase flat across the event times
  may still be identified through the bounds; the saturated warning says
  so where such points exist, rather than claiming the likelihood is
  unchanged (#228). The measured shares are kept on the fit as
  `fit$fit$phase_share`. Raise it to catch marginal phases, set it to 0
  to silence the check. A conserved phase below 1e-8 is still reported,
  as a `fit$fit$boundary` record with its own warning
  (`"coe_phase_vanished"`, below).

- `reltol`: Relative convergence tolerance on the objective the
  optimizer minimizes, the negative log-likelihood (default 1e-5). The
  stored `fit$fit$objective` has the opposite sign (see Value). BFGS
  stops when an iteration reduces it by less than
  `reltol * (|objective| + reltol)`, so the stopping gap grows with the
  size of the log-likelihood: about 0.0024 at a log-likelihood of -240.
  On a flat surface plain BFGS can stop that far short of the optimum
  and still report convergence, so `hazard()` then applies SAS/C
  HAZARD's relative-gradient test and, when the stop fails it, continues
  with [`stats::nlm()`](https://rdrr.io/r/stats/nlm.html); see the
  "Convergence" section.

- `conserve`: Apply Conservation of Events (**`dist = "multiphase"`
  only**). The default is `TRUE`, except under the default
  `objective = "likelihood"` when any interval- or left-censored row
  carries weight: there it is `FALSE` (#778). An interval- or
  left-censored row counts as one event, with its cumulative hazard
  taken at the interval's upper bound, as SAS/C HAZARD counts an
  `ICENSOR` row. Under `objective = "sas"` that is the score equation of
  the interval term, as it is for exact and right-censored rows, so CoE
  stays on there, and a job translated from SAS with `ICENSOR`, which is
  fitted under `"sas"`, conserves as `PROC HAZARD` does. Under
  `"likelihood"` it is not: an interval's score along a common scale
  shift is not one event, and a conserved fit is a constrained fit, its
  maximum below the likelihood's by an amount that grows with the width
  of the intervals (1.2 to 1.5 log-likelihood units on the 400 rows of
  the \#778 example). `conserve = TRUE` still forces it. Such a fit's
  standard errors, z-tests and stepwise score tests are computed as if
  it were the unconstrained maximum, so it is flagged:
  `fit$fit$conserve_constrained` is `TRUE`, `hazard()` warns with class
  `hzr_coe_constrained`, and
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) say so. To conserve
  exactly, as HAZARD's own objective does, use `objective = "sas"`,
  which does not accept left-censored rows.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  keeps the original fit's choice in every replicate, including one that
  draws no interval-censored row. CoE is **automatically disabled** when
  the model has fewer than two phases. On a fitted multiphase object the
  outcome is recorded next to the request, both fields living under
  `fit$spec$control`:

  - `fit$spec$control$conserve_applied`: logical, whether CoE was
    actually applied;

  - `fit$spec$control$conserve_disabled_reason`: one of
    `"not_requested"`, `"interval_likelihood"` (off by the default
    above), `"single_phase"`, `"no_events"`, `"setup_failed"`, or `NA`
    when CoE was applied. A fit saved by an earlier version can also
    carry `"unsupported_censoring"`: those versions turned CoE off for
    any interval- or left-censored row (#750).

  Read `fit$spec$control$conserve_applied`, not
  `fit$spec$control$conserve`: the latter says only what you asked for.
  When CoE was applied, `fit$fit$conserve` records what it did to the
  start, as `PROC HAZARD`'s Model Specifications marks it with `#` and
  `*`: `fixmu_phase`, the phase whose `log_mu` CoE solves;
  `theta_start_used`, the start after both CoE steps, on the internal
  scale and named as `fit$fit$theta`. That is the base start, the first
  row of `fit$fit$starts`, before `n_starts` perturbs it; after a limit
  restart (`fit$fit$limit`) it is the start of the restart that won.
  `init_factor` is the common shift added to every phase's `log_mu`
  before that solve (`NA` if the shift could not be formed). It is
  `NULL` when CoE was not applied. Read it with
  [`hzr_conserve_info()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_conserve_info.md).

- `shape_param_count`: The number of baseline parameters at the front of
  `theta`: the scale and any shape parameters, so 2 for `"weibull"` and
  1 for `"exponential"`. For a single-distribution model only. The fit
  does not use it: `theta` is checked against the distribution's own
  count, and so are
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md),
  its refits and its score test. Only an internal helper that writes a
  SAS input deck for parity checks reads it. A multiphase fit derives
  its own layout, so nothing reads it there.

The elements above are accepted without a warning: `maxit` and `reltol`
for every model, `shape_param_count` for a single-distribution model,
and `n_starts`, `start_seed`, `phase_share_tol` and `conserve` for
`dist = "multiphase"` (#376). Any other element draws one warning that
names it and says why it has no effect, and the fit proceeds unchanged,
as [`stats::optim()`](https://rdrr.io/r/stats/optim.html) does for
unknown `control` names. The element is dropped before the fit, so a
name such as `n_starts_extra` cannot be read as `n_starts`, and
`fit$spec$control` keeps none of the ignored elements. That covers:

- a name no fit reads, such as the misspelling `n_startz`, and an
  unnamed element;

- `abstol` (read only by a bounded optimizer no fit uses), `method`,
  `condition`, `nocov` and `nocor`, which earlier versions documented as
  accepted without reading them;

- `fix` and `quasi`, which no fit has ever read. A fit given `fix` was
  never constrained, so results obtained with it may be affected; hold a
  parameter with `hzr_phase(fixed = )` on a multiphase phase. A
  single-distribution model has no mechanism for fixing a parameter.

- a multiphase element such as `n_starts` given to a single-distribution
  fit, and `shape_param_count` given to a multiphase one.

No name in `control` is an error. A bad `maxit` stops `hazard()` at once
(see above); a bad value for another element the fit reads still stops a
fit (`fit = TRUE`) where it is read.
[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
and
[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
pass `control` to every candidate refit, and an error there would count
as a failed candidate, so a screen would report success having tested
nothing.

SAS `PROC HAZARD` options with no `control` equivalent: `NOCOV` and
`NOCOR` only suppress printed output, and `hazard()` prints nothing
until asked. `CONDITION=` stops SAS's optimizer on a condition-number
test that `hazard()` does not have. `QUASI` is `hazard()`'s optimizer
already: the fits it runs use BFGS (a multiphase fit may run a
Nelder-Mead warm-up first, and a stop that fails SAS's gradient test
continues with [`stats::nlm()`](https://rdrr.io/r/stats/nlm.html)). SAS
jobs often write `STEEPEST QUASI` together, steepest descent first;
**there is no steepest-descent option and no two-stage strategy**. The
multiphase likelihood is multimodal, so a different descent path can
land on a different optimum: a fit translated from a job using
`STEEPEST` may not reproduce SAS's estimates, and
[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
records the keyword as untranslated rather than dropping it.

Censoring status coding:

- 1: Exact event at time

- 0: Right-censored at time

- -1: Left-censored with upper bound at time_upper \\or time\\

- 2: Interval-censored in the interval \\time_lower, time_upper\\

Time-varying coefficients:

- If `time_windows` is supplied, predictors are expanded to piecewise
  window interactions so each window has its own coefficient vector.

- This is implemented as design-matrix expansion, so the existing
  likelihood engines remain unchanged.

## Note

`objective = "sas"` exists to reproduce legacy `PROC HAZARD` runs and
**must not be used for new analyses**. It is a density, not a
probability: it is inconsistent for wide intervals, where the two forms
differ materially (22 log-likelihood units on the esophagectomy
reference fit). The default is the statistically correct interval
likelihood. See `inst/dev/SAS-INTERVAL-OBJECTIVE-DESIGN.md` for the
derivation and the four-reference evidence.

## The fitted model

For `dist = "multiphase"` the cumulative hazard, instantaneous hazard,
and survival are

\$\$H(t \mid \mathbf{x}) = \sum\_{j=1}^{J} \mu_j(\mathbf{x}) \\
\Phi_j(t), \qquad h(t \mid \mathbf{x}) = \sum\_{j=1}^{J}
\mu_j(\mathbf{x}) \\ \varphi_j(t), \qquad S(t \mid \mathbf{x}) =
\exp\\\bigl(-H(t \mid \mathbf{x})\bigr)\$\$

where \\\mu_j(\mathbf{x}) = \exp(\alpha_j + \mathbf{x}\_j^\top
\beta_j)\\ and the temporal shapes \\\Phi_j\\, \\\varphi_j\\ are set by
each phase's `type` (see
[`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)).
The proportional-hazards single-phase families (`"weibull"`,
`"exponential"`) are the special case \\J = 1\\, with covariates acting
multiplicatively on one temporal shape. The `"loglogistic"`
(proportional-odds) and `"lognormal"` (accelerated-failure-time)
families place covariates differently (on the odds of failure and the
log-time location, respectively), so they are separate
parameterizations, not special cases of this additive form. Parameters
are estimated on an unconstrained internal scale (e.g. \\\log\mu\\,
\\\log t\_{1/2}\\) and transformed back for reporting; see
[`vignette("mf-mathematical-foundations")`](https://ehrlinger.github.io/TemporalHazard/articles/mf-mathematical-foundations.md).

## Convergence

The optimizer stops when an iteration improves the log-likelihood by
less than `control$reltol` relative to its size, and on a flat ridge
that can happen well short of the maximum. SAS/C HAZARD accepts an
optimum only on a different test, the relative gradient \\\max_i \|g_i\|
\max(\|x_i\|, 1) / \max(\|\ell\|, 1) \le \epsilon^{1/3}\\, about 6e-6,
and `hazard()` applies it too: when the optimizer reports convergence
and the test fails, the fit is continued with
[`stats::nlm()`](https://rdrr.io/r/stats/nlm.html) at SAS's tolerances,
and the continued point is kept if it improves the log-likelihood.

SAS's number depends on the units a covariate is measured in: the same
sound fit can pass with a covariate in kilograms and fail with it in
milligrams. `hazard()` therefore judges the fit by the same test taken
per standard deviation of each covariate, `fit$fit$unit_gradient`, and
leaves out a shape `nu` or `m` that is pressed against its limit of 0,
where a slope is expected. A fit that fails that test is searched again
from where it stopped, with each parameter measured in units of its own
standard error, and a better fit is kept. `fit$fit$settled` records the
outcome: `NA` when no second search was run (none was needed, the
gradient could not be evaluated, or `control$maxit` had already run
out), `"improved"`, `"no better point"`, or `"limit"` when the only
better fit found has a shape parameter at a limit, is further from
passing the test than the fit it would replace, usually because a
parameter is running off to one, or gains too little to be worth losing
the standard errors. `hazard()` then keeps the best fit it had. A
multiphase fit whose `nu` is small is also restarted with `nu` measured
in units of itself. That restart may move further from passing the test,
as long as the log-likelihood rises, because the slope in `nu` grows as
`nu` nears 0. "No better point" does not prove a maximum, but nothing
better was found nearby. [`print()`](https://rdrr.io/r/base/print.html)
and [`summary()`](https://rdrr.io/r/base/summary.html) show this result,
and SAS's number on a line of its own.

Every fit records the result in `fit$fit$rel_gradient` and, when the
continuation improved the fit, its termination code in
`fit$fit$polish_code`. When the continuation ran and found no better
point, or stopped with an error, the fit keeps the point it had, and
`fit$fit$polish_unkept` says which.
[`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) show them.
`rel_gradient` is `NA` when the test was not applied (the optimizer did
not report convergence) or the gradient cannot be evaluated at the
estimates; `NA` is never reported as a pass. Neither is it always a
failure: some routes to it, such as a non-converged stop, do say the
estimates are unreliable, while others, such as a finite-difference
score that needed a point where the log-likelihood is not usable, say
nothing against them. Which route it took is recorded in
`fit$fit$rel_gradient_reason`, `NA_character_` when the test did run,
and [`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) show it. Under
Conservation of Events the conserved scale is re-solved from the other
parameters at every step, as SAS/C does, and the score used by the
optimizer, the continuation and the test includes how that scale moves
with them. A fit can still end with the test not met, under Conservation
of Events or without it. A warning is raised only for code 4, the
iteration limit (raise `control$maxit`), and code 5, where the
log-likelihood, or the SAS objective under `objective = "sas"`, kept
rising along some direction and the model may have no maximum. Codes 2
and 3, where SAS/C prints a caution, are recorded without one, except
for the single-distribution fits: there a converged fit with a
`unit_gradient` above 1e-3 that did not stop on code 4 or 5 (in practice
code 2 or 3, or no code, which is recorded only when the continuation's
point was kept: none is when it found no better point,
[`stats::nlm()`](https://rdrr.io/r/stats/nlm.html) raised an error, or
its minimum was not finite) warns, with class
`"hzr_possible_false_maximum"`, that the fit may not be a maximum, and
suggests other starting values or centring or rescaling the covariates.
[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
counts the replicates in which any fit (the base refit, a stepwise refit
or the final fit) meets the same rule, and warns once. Such a stop can
be a false maximum far below the best one from an ordinary start, and
the gradient test alone cannot always tell it from a good fit, so
`converged` is left as it is. The warning is not a guarantee: a fit can
stop short of its maximum with a gradient below 1e-3 and raise nothing.
The test is relative to the size of the log-likelihood, so a fit that
meets it is within SAS's tolerance of the maximum, not exactly at it.

The optimizer treats a score it cannot use as zero, so it can stop on
those zeros far from the maximum. For the single-distribution fits
(exponential, Weibull, lognormal and loglogistic), a stop where the
score at the estimates is not finite, or could not be computed, is
therefore reported as `converged = FALSE`, with a warning of class
`"hzr_unverified_convergence"`; `rel_gradient_reason` names which.

## Baseline distributions

The `dist` argument selects the parametric form of the baseline hazard.
The four single-distribution families differ in the *shape* the hazard
traces over follow-up; choose by what the risk is expected to do over
time. `"multiphase"` is the general additive model that lets several
such shapes coexist.

- `"weibull"`: monotone rising or falling hazard (default):

  The workhorse parametric model: \\H(t \mid \mathbf{x}) = (\mu t)^\nu
  \exp(\eta)\\, with hazard \\h \propto t^{\nu - 1}\\. The single shape
  \\\nu\\ makes risk increase over time (\\\nu \> 1\\), decrease (\\\nu
  \< 1\\), or stay flat (\\\nu = 1\\). Use it as the default when a
  single monotone trend describes the hazard. The scale \\\mu\\ is the
  baseline at \\\mathbf{x} = 0\\, so a covariate far from zero (a
  calendar year, an age in days) can push it beyond what a number can
  hold: it is then reported as `Inf`, as 0, or as a value too small to
  keep its digits, with a warning of class
  `"hzr_unrepresentable_scale"`. The fit keeps \\\log \mu\\ and its
  standard error, which
  [`summary()`](https://rdrr.io/r/base/summary.html) shows as a
  `log(mu)` row and [`predict()`](https://rdrr.io/r/stats/predict.html)
  reads; [`coef()`](https://rdrr.io/r/stats/coef.html) shows \\\mu\\ as
  it is, and [`vcov()`](https://rdrr.io/r/stats/vcov.html) gives `NA`
  for it. Centering or rescaling the covariate reports \\\mu\\ itself,
  without changing the model.

- `"exponential"`: constant hazard:

  The memoryless special case \\\nu = 1\\: a time-invariant baseline
  rate, \\H(t \mid \mathbf{x}) = \mu t \exp(\eta)\\. Use it when the
  event rate does not change with follow-up time (the constant
  background risk also appears as the `"constant"` phase in a multiphase
  model).

- `"loglogistic"`: unimodal (rise-then-fall) hazard:

  A log-logistic proportional-odds form (covariates act multiplicatively
  on the odds of failure, \\\exp(\eta)\\, not as an AFT time shift)
  whose hazard rises to a single peak and then declines when the shape
  exceeds 1 (and is monotone decreasing otherwise), with heavier tails
  than the log-normal. Use it when risk climbs to an early peak and then
  eases off.

- `"lognormal"`: early-peaking, resolving hazard:

  An accelerated-failure-time form in which \\\log\\ time is Gaussian;
  the hazard rises to an early peak and then decays toward zero. Use it
  for risk that is concentrated early and resolves over time.

- `"multiphase"`: additive N-phase hazard:

  Sums several phase shapes into one model, \\H = \sum_j
  \mu_j(\mathbf{x}) \Phi_j(t)\\, so the overall hazard can fall, level
  off, and rise again within one fit. Requires `phases`; see
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  for the available phase shapes. This is the form that reproduces the
  classic C/SAS HAZARD models.

## References

Blackstone EH, Naftel DC, Turner ME Jr. The decomposition of
time-varying hazard into phases, each incorporating a separate stream of
concomitant information. *J Am Stat Assoc.* 1986;81(395):615–624.
[doi:10.1080/01621459.1986.10478314](https://doi.org/10.1080/01621459.1986.10478314)

Rajeswaran J, Blackstone EH, Ehrlinger J, Li L, Ishwaran H, Parides MK.
Probability of atrial fibrillation after ablation: Using a parametric
nonlinear temporal decomposition mixed effects model. *Stat Methods Med
Res.* 2018;27(1):126–141.
[doi:10.1177/0962280215623583](https://doi.org/10.1177/0962280215623583)

## See also

[`predict.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/predict.hazard.md)
for survival/cumulative-hazard predictions,
[`summary.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/summary.hazard.md)
for model summaries,
[`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
for specifying multiphase temporal shapes.

Vignettes with worked examples:
[`vignette("fitting-hazard-models")`](https://ehrlinger.github.io/TemporalHazard/articles/fitting-hazard-models.md):
single-phase through multiphase fitting,
[`vignette("prediction-visualization")`](https://ehrlinger.github.io/TemporalHazard/articles/prediction-visualization.md):
prediction types and decomposed hazard plots,
[`vignette("inference-diagnostics")`](https://ehrlinger.github.io/TemporalHazard/articles/inference-diagnostics.md):
bootstrap CIs and model diagnostics.

## Examples

``` r
# -- Univariable Weibull ----------------------------------------------
set.seed(1)
time   <- rexp(50, rate = 0.3)
status <- sample(0:1, 50, replace = TRUE, prob = c(0.3, 0.7))
fit <- hazard(time = time, status = status,
              theta = c(0.3, 1.0), dist = "weibull", fit = TRUE)
summary(fit)
#> hazard model summary
#>   observations: 50 
#>   predictors:   0 
#>   dist:         weibull 
#>   engine:       native-r-m2 
#>   converged:    TRUE 
#>   gradient:     1.24e-06 per covariate SD (met: at most 6.06e-06)
#>   SAS gradient: relative 1.24e-06 (SAS/C requires <= 6.06e-06; met, nlm code 1)
#>   log-lik:      -89.5172 
#> 
#>   Not done in this run: none
#>   evaluations: fn=23, gr=7
#>   message:      continued with nlm() for 3 iterations (code 1) 
#> 
#> Coefficients:
#>     estimate  std_error   z_stat      p_value
#> mu 0.2186394 0.02725028 8.023381 1.028736e-15
#> nu 1.3394302 0.15858335 8.446222 3.008801e-17

# -- Formula interface with covariates --------------------------------
set.seed(1001)
n   <- 180
dat <- data.frame(
  time   = rexp(n, rate = 0.35) + 0.05,
  status = rbinom(n, size = 1, prob = 0.6),
  age    = rnorm(n, mean = 62, sd = 11),
  nyha   = sample(1:4, n, replace = TRUE),
  shock  = rbinom(n, size = 1, prob = 0.18)
)

fit2 <- hazard(
  survival::Surv(time, status) ~ age + nyha + shock,
  data    = dat,
  theta   = c(mu = 0.25, nu = 1.10, beta1 = 0, beta2 = 0, beta3 = 0),
  dist    = "weibull",
  fit     = TRUE,
  control = list(maxit = 300)
)
summary(fit2)
#> hazard model summary
#>   observations: 180 
#>   predictors:   3 
#>   dist:         weibull 
#>   engine:       native-r-m2 
#>   converged:    TRUE 
#>   gradient:     7.27e-07 per covariate SD (met: at most 6.06e-06)
#>   SAS gradient: relative 5.48e-06 (SAS/C requires <= 6.06e-06; met)
#>   log-lik:      -293.553 
#> 
#>   Not done in this run: none
#>   evaluations: fn=53, gr=22
#>   message:      continued with nlm() for 21 iterations (code 1); restarted with the parameters rescaled, log-likelihood up by 9.43e-08 
#> 
#> Coefficients:
#>          estimate  std_error      z_stat      p_value
#> mu    0.121945239 0.06230315  1.95728845 5.031356e-02
#> nu    1.143693612 0.08429713 13.56740874 6.249249e-42
#> beta1 0.001709381 0.00880783  0.19407518 8.461170e-01
#> beta2 0.156089942 0.09059311  1.72297800 8.489250e-02
#> beta3 0.017414360 0.36292196  0.04798376 9.617292e-01

# \donttest{
# -- Parametric survival with Kaplan-Meier overlay -----------------
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)

  # Parametric curve on a fine grid at median covariate profile
  t_grid   <- seq(0.05, max(dat$time), length.out = 80)
  curve_df <- data.frame(
    time = t_grid, age = median(dat$age), nyha = 2, shock = 0
  )
  curve_df$survival <- predict(fit2, newdata = curve_df,
                               type = "survival") * 100

  # Kaplan-Meier empirical overlay
  km    <- survival::survfit(survival::Surv(time, status) ~ 1, data = dat)
  km_df <- data.frame(time = km$time, survival = km$surv * 100)

  ggplot() +
    geom_step(data = km_df, aes(time, survival, colour = "Kaplan-Meier")) +
    geom_line(data = curve_df, aes(time, survival,
                                   colour = "Parametric (Weibull)")) +
    scale_colour_manual(
      values = c("Parametric (Weibull)" = "#0072B2",
                 "Kaplan-Meier"         = "#D55E00")
    ) +
    scale_y_continuous(limits = c(0, 100)) +
    labs(x = "Months after surgery", y = "Freedom from death (%)",
         colour = NULL) +
    theme_minimal() +
    theme(legend.position = "bottom")
}

# }

# \donttest{
# -- Multiphase model (two phases) ---------------------------------
fit_mp <- hazard(
  survival::Surv(time, status) ~ 1,
  data   = dat,
  dist   = "multiphase",
  phases = list(
    early = hzr_phase("cdf", t_half = 0.5, nu = 2, m = 0,
                       fixed = "shapes"),
    late  = hzr_phase("cdf", t_half = 5,   nu = 1, m = 0,
                       fixed = "shapes")
  ),
  fit     = TRUE,
  control = list(n_starts = 5, maxit = 1000)
)
summary(fit_mp)
#> Multiphase hazard model (2 phases)
#>   observations: 180 
#>   predictors:   0 
#>   dist:         multiphase 
#>   phase 1:      early - cdf (early risk)
#>   phase 2:      late - cdf (late risk)
#>   engine:       native-r-m2 
#>   converged:    TRUE 
#>   gradient:     3.75e-10 per covariate SD (met: at most 6.06e-06)
#>   SAS gradient: relative 3.75e-10 (SAS/C requires <= 6.06e-06; met, nlm code 1)
#>   log-lik:      -321.926 
#>   Limit check: none found
#> 
#> 
#>   Not done in this run: none
#>   evaluations: fn=26, gr=7
#>   message:      continued with nlm() for 1 iterations (code 1) 
#> 
#> Coefficients (internal scale):
#> 
#>   Phase: early (cdf)
#>                estimate std_error    z_stat      p_value
#>   log_mu     -1.8214603  0.270271 -6.739385 1.590589e-11
#>   log_t_half -0.6931472        NA        NA           NA
#>   nu          2.0000000        NA        NA           NA
#>   m           0.0000000        NA        NA           NA
#> 
#>   Phase: late (cdf)
#>               estimate std_error   z_stat     p_value
#>   log_mu     0.6120246 0.1098426 5.571832 2.52075e-08
#>   log_t_half 1.6094379        NA       NA          NA
#>   nu         1.0000000        NA       NA          NA
#>   m          0.0000000        NA       NA          NA

# -- Per-phase decomposed cumulative hazard ------------------------
if (requireNamespace("ggplot2", quietly = TRUE)) {
  t_grid <- seq(0.01, max(dat$time), length.out = 100)
  decomp <- predict(fit_mp, newdata = data.frame(time = t_grid),
                    type = "cumulative_hazard", decompose = TRUE)

  df_long <- data.frame(
    time = rep(decomp$time, 3),
    cumhaz = c(decomp$total, decomp$early, decomp$late),
    component = rep(c("Total", "Early (cdf)", "Late (cdf)"),
                    each = nrow(decomp))
  )
  df_long$component <- factor(df_long$component,
    levels = c("Total", "Early (cdf)", "Late (cdf)"))

  ggplot2::ggplot(df_long,
    ggplot2::aes(x = time, y = cumhaz, colour = component,
                 linewidth = component)) +
    ggplot2::geom_line() +
    ggplot2::scale_colour_manual(values = c(
      "Total" = "black", "Early (cdf)" = "#0072B2",
      "Late (cdf)" = "#D55E00"
    )) +
    ggplot2::scale_linewidth_manual(values = c(
      "Total" = 1.2, "Early (cdf)" = 0.6, "Late (cdf)" = 0.6
    )) +
    ggplot2::labs(
      x = "Time", y = "Cumulative hazard H(t)",
      colour = NULL, linewidth = NULL,
      title = "Multiphase decomposition: early + late"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom")
}

# }
```
