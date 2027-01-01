# Changelog

## TemporalHazard 1.5.0

A GitHub release, not submitted to CRAN; CRAN carries 1.4.2. It adds
[`hzr_rmst()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_rmst.md),
[`hzr_cumhaz_starts()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_cumhaz_starts.md)
and the `event_weights` argument to
[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md).

### Breaking changes

Some calls that ran under 1.4.2 now give a different result, or stop:

- Some fits, with or without phases, reach a higher log-likelihood, and
  their estimates and standard errors change with it, because
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  searches again when a fit looks short of its maximum
  ([\#589](https://github.com/ehrlinger/TemporalHazard/issues/589)). A
  better fit can be one whose standard errors do not exist, and a few
  multiphase fits end lower. Fits take longer. Bootstraps and stepwise
  screens refit the model, so their results can change too.
- The “may not be a maximum” warning can appear, or go away, for the
  same data, because its test no longer depends on a covariate’s units
  ([\#747](https://github.com/ehrlinger/TemporalHazard/issues/747)).
- A job with a `WEIGHT` statement, translated again by
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md),
  gives different estimates, because `WEIGHT` is now written as
  `event_weights`
  ([\#840](https://github.com/ehrlinger/TemporalHazard/issues/840)). A
  file translated by an earlier version keeps the old likelihood until
  it is translated again.
- The newly translated job stops if any row’s `WEIGHT` value is missing
  or negative, and asks you to drop those rows, as SAS does. Before, a
  censored row with a missing weight stayed in the fit.
- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  with `direction = "backward"` and no `slstay` now remove terms at
  0.05, not 0.20, as PROC HAZARD does.
- [`hzr_kaplan()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_kaplan.md)
  and
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  give a cumulative hazard of `Inf`, not 708.4, where Kaplan-Meier
  survival is 0.
- A row subset of an
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  table, such as `head(gof)`, is now a plain data frame without the
  `"summary"` attribute
  ([\#842](https://github.com/ehrlinger/TemporalHazard/issues/842)).
  Read the totals from the whole table.
- [`print()`](https://rdrr.io/r/base/print.html) on an
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  table divides by the observed events even when they total less than 1,
  as they can with small case weights. Before, it divided by 1, so the
  conservation ratio (E/O) read too low.
- A multiphase fit whose search stopped with an early-phase `nu` near 0
  can reach a different maximum, with different estimates and standard
  errors
  ([\#787](https://github.com/ehrlinger/TemporalHazard/issues/787)). A
  few multiphase fits, mostly on data with no early phase to find, now
  stop with an error that `nu` or `t_half` ran to its limit, where 1.4.2
  returned an estimate.
- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  gives different replicates for a fit made with `weights = w` where `w`
  was `NULL`, for data or objects with names it used itself, and for a
  top-level fit whose `phases`, `dist`, `time_windows`, `objective`,
  `theta` or formula name was reused before the bootstrap. Run those
  bootstraps again. The same holds for a top-level fit whose starting
  values were an expression, such as `theta = st$theta`, if `st` was
  reused. A fit saved by an earlier version did not keep its starting
  values, whether given as `theta = th` or as an expression, so refit it
  before you bootstrap it.
- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  keeps a replicate in which one phase had no events left to fit,
  without that phase’s estimates. It dropped the replicate before, so
  the summary of the other phases can now rest on more replicates
  ([\#662](https://github.com/ehrlinger/TemporalHazard/issues/662)).
- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now stops when something a formula reads, such as a cutoff, has
  changed since the fit. It also stops for two kinds of formula fit
  saved by 1.1.0 or earlier: those with a
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) response of
  type `"left"`, `"interval"` or `"interval2"`, whose censoring codes
  those versions misread, and those with a factor in a formula without
  an intercept (`~ 0 + f`). Refit those models.
- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  screens from the formula the fit was given. If you fitted at top level
  with `hazard(fo, ...)` and reused the name `fo` before the screen,
  1.4.2 screened from the new formula without saying so; run that screen
  again.
- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now stops when a constant or helper the formula reads, such as
  `cutoff` in `age > cutoff`, has changed since the fit
  ([\#865](https://github.com/ehrlinger/TemporalHazard/issues/865)). It
  also stops for a formula that gives different values each time it is
  read, such as one with
  [`jitter()`](https://rdrr.io/r/base/jitter.html), and for the fits
  saved by 1.1.0 or earlier described above.
- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  writes no fit for a `PROC HAZARD` step that contains SAS macros, and
  names the macros instead
  ([\#404](https://github.com/ehrlinger/TemporalHazard/issues/404)).
  Expand the macros in the SAS source first. An `&` with no space after
  it, as in `AGE>5&MALE=1`, reads as a macro, so put spaces around it. A
  macro call after a step with no `RUN;` counts as part of that step.

### Changes since 1.4.2

- New function
  [`hzr_rmst()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_rmst.md)
  gives the restricted mean survival time from a fitted model: the area
  under the survival curve up to a horizon `tau`, for one or more
  covariate profiles and the difference between two, with a delta-method
  standard error of the area itself
  ([\#572](https://github.com/ehrlinger/TemporalHazard/issues/572)). A
  weighted fit gets the area without a standard error, and one with
  `event_weights` other than 1 is refused, as its curve is not a
  survival probability.

- New
  [`hzr_cumhaz_starts()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_cumhaz_starts.md)
  reads starting values for an early-plus-constant multiphase model off
  the Nelson cumulative hazard, as the PROC HAZARD fitting procedure
  reads them by eye: the early scale where a straight edge along the
  later curve meets the axis, the constant scale from its slope, and the
  early `t_half`. It returns ready `phases` and `theta` for
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md),
  and flags a curve with no early phase or a late rise. Right-censored
  data only; `time` may be a `Surv` object. It also says when its
  constant rate reads low
  ([\#845](https://github.com/ehrlinger/TemporalHazard/issues/845)): a
  bend in the curve pulls the edge’s slope below what an
  early-plus-constant fit finds. The result carries `bend_share`,
  `mu_constant_mean` (the mean rate of line and bend over the window)
  and a `constant_low` flag, set when the bend adds a quarter or more as
  much hazard as the constant phase. The mean rate is a better guide
  only if there is no late phase; one too weak to set `late_rising`
  still inflates it.

- The SAS-to-R migration vignette explains why `PROC HAZARD` and
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  standard errors can differ. When a shape is estimated, HAZARD releases
  before 4.4.7 use a forward-difference Hessian, which can understate
  the standard errors of strongly correlated parameters;
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  uses analytic second derivatives for event, right-censored and
  start/stop rows. The vignette also flags start/stop fits with every
  shape fixed under conservation of events, whose standard errors from
  those releases are unreliable for a different reason. HAZARD 4.4.7
  fixes both
  ([\#826](https://github.com/ehrlinger/TemporalHazard/issues/826)). The
  vignette no longer says its example fit warns of an ill-conditioned
  Hessian, which it does not.

- [`print()`](https://rdrr.io/r/base/print.html) on a row subset of an
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  table, such as `head(gof)`, prints the rows instead of failing on the
  missing totals
  ([\#842](https://github.com/ehrlinger/TemporalHazard/issues/842)).

- The
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  help no longer suggests that `cum_expected` should track
  `cum_observed` over time. `cum_expected` leaves out the patients still
  at risk, so it meets `cum_observed` only at the end; the example now
  plots the expected deaths by each time, computed with
  [`predict()`](https://rdrr.io/r/stats/predict.html)
  ([\#841](https://github.com/ehrlinger/TemporalHazard/issues/841)).

- A fit with Conservation of Events no longer warns that its Hessian is
  not positive definite, or that its variances are non-positive, when
  the warning came from the search’s reduced Hessian, which is
  discarded. The warnings from the Hessian behind the returned
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) still appear
  ([\#843](https://github.com/ehrlinger/TemporalHazard/issues/843)).

- The `valves` help page gives `nyha` as augmented NYHA class on a 1 to
  5 scale, and credits the HAZARD example data as its source.

- The clinical analysis walkthrough vignette now uses the `valves` data
  (death after heart valve replacement) in place of `avc`. It reads its
  starting values with
  [`hzr_cumhaz_starts()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_cumhaz_starts.md),
  selects risk factors with the shape held and then refits with the
  shape free, and plots the deaths expected by each time, rather than
  `cum_expected`, against the observed deaths.

- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now take PROC HAZARD’s `SLSTAY` default for the direction:
  `slstay = 0.05` for `direction = "backward"`, and `0.20`, as before,
  for `"both"` and `"forward"`. A backward screen that relied on the old
  default of `0.20` now drops more terms; pass `slstay = 0.2` to keep
  the old behaviour. `slentry` stays at `0.30`.

- [`hzr_kaplan()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_kaplan.md)
  and
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  now give a Kaplan-Meier cumulative hazard of `Inf` where survival
  is 0. They gave 708.4, a numerical cap, which reads as an estimate.
  Code that sums or plots `cumhaz` or `km_cumhaz` should leave those
  rows out.

- New `event_weights` argument to
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  for `dist = "multiphase"`
  ([\#840](https://github.com/ehrlinger/TemporalHazard/issues/840)). It
  multiplies a row’s log hazard on an exact event, and its interval
  density under `objective = "sas"`, and leaves the cumulative hazard
  alone: a hazard of event magnitude per unit of exposure. It combines
  with case `weights`, and is carried through
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md),
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md),
  the score test,
  [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md),
  [`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  and
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md).
  Conservation of Events conserves the event-weighted count.
  Left-censored rows, and interval-censored rows under
  `objective = "likelihood"`, refuse it, since they have no separate
  event term to weight; the single distributions do not support it. An
  event with weight 0 is treated as the censored row it is equivalent
  to, in the likelihood and in the convergence checks. A fit whose
  weighted events are all on rows dropped for a missing covariate is
  refused, and so is an `hzr_deciles(status = )` that leaves no weighted
  event. Keep event weights near 1 on average: very small ones, around
  0.001, can stop a fit early.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now writes a `WEIGHT` statement as `event_weights`, which changes the
  fit of every translated job with `WEIGHT`**
  ([\#840](https://github.com/ehrlinger/TemporalHazard/issues/840)). It
  used to fold `WEIGHT` into `weights`, which also multiplied the event
  rows’ exposure. That reproduced HAZARD source builds up to 4.4.6, but
  not the production C-Version 4.3.0. HAZARD 4.4.7 restores the 4.3.0
  likelihood (`ehrlinger/hazard#57`). The count from `EVENT`, `ICENSOR`
  or `RCENSOR` stays in `weights`. `hz.tm123.OMC` now fits to the 4.3.0
  log-likelihood, -576.557, in place of -581.528. Unweighted jobs are
  unchanged.

- A multiphase fit no longer stops short because an early-phase `nu`
  sits at its limit of 0
  ([\#787](https://github.com/ehrlinger/TemporalHazard/issues/787)). A
  `conserve = FALSE` fit started from a conserved fit’s estimates could
  return them unchanged with `converged = TRUE`, 1.4 log-likelihood
  units below the maximum. Such a fit is now restarted with `nu`
  rescaled and kept if it is better, so some fits with a small `nu`
  reach a higher log-likelihood than before. Their estimates change with
  it, `fit$fit$limit` can change, and a standard error reported at the
  old point can be `NA` at the new one. A final fit can also end lower
  than before: no single search does, but the limit check then starts
  elsewhere and can settle on a different fit. On data with no early
  phase to find, the fit returned can differ by several units in either
  direction, as it already could from a change in the twelfth digit of a
  covariate. A fit that is restarted takes longer (see
  [\#589](https://github.com/ehrlinger/TemporalHazard/issues/589)
  below). A restart can also carry `nu` all the way to its limit. When
  no other start then finds a fit inside the limits,
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  stops and says so, as it already did for a search that reached the
  limit unaided. With `n_starts = 1`, and before the second search of
  [\#589](https://github.com/ehrlinger/TemporalHazard/issues/589) was
  added, that turned 3 of 96 simulated fits on data with no early phase
  from an estimate into an error, and none of 96 on data with one.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  no longer confuses your names with its own.** When the data of a
  weighted fit held a column called `boot_weights`, or the data of a
  vector-interface fit (`time =`, `status =`) held `boot_time`,
  `boot_status`, `boot_time_lower` or `boot_time_upper`, every replicate
  was refitted on that column instead of the resample. An object of
  yours called `boot_data`, used in the model’s call or formula, was
  replaced by the resampled data. The estimates were wrong, and the
  replicates could all count as successes with no warning. Fits without
  those names are unchanged.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  keeps an unweighted fit unweighted.** When a fit’s call said
  `weights = w` and `w` was `NULL`, as in a wrapper with an optional
  weights argument, the bootstrap looked `w` up again. It could then use
  an unrelated `w`, giving wrong estimates and standard errors with
  every replicate a success and no warning, or stop with
  `object 'w' not found`. If you bootstrapped such a fit, run it again.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  resamples the model you fitted, not one that has since taken its
  name.** For a fit made at top level, with `phases = ph`, `dist = d` or
  a formula given by name, each replicate looked the name up again. If
  you had reused it for another model, the bootstrap resampled that
  model, and nothing said so; with another formula, the coefficient of
  one covariate could be reported under the name of a different one. The
  same happened when a formula read a constant, such as `cutoff` in
  `age > cutoff`, that had changed since. Replicates now use the phases,
  distribution and formula the fit was given. When something a formula
  reads has changed, so that it no longer builds the design the model
  was fitted to,
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  stops and says which formula. If you reused a name between fitting and
  bootstrapping, run the bootstrap again.

- The test that refits the multivariable model in the clinical analysis
  walkthrough now compares p-values on the z scale. On some platforms
  rounding moved the far-tail p-values by more than the test’s tolerance
  while the estimates, standard errors and z statistics agreed
  ([\#849](https://github.com/ehrlinger/TemporalHazard/issues/849)).

- The log-logistic likelihood no longer returns “not defined” for a
  large scale: it is computed in logs, so
  [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
  reports the log-likelihood where it used to report `-Inf`, and a fit
  started far from the data reaches the maximum instead of stopping
  ([\#535](https://github.com/ehrlinger/TemporalHazard/issues/535)). The
  same holds for log-logistic and log-normal interval-censored rows
  whose two CDF values both round to 1.

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  no longer writes a stop for a rewritten `%REPEAT` dataset ahead of a
  `PROC HAZARD` step that SAS refuses
  ([\#824](https://github.com/ehrlinger/TemporalHazard/issues/824)). The
  next step that reads the dataset still gets it.

- A negative `MAXSTEPS` that a later one replaces no longer stops a job
  translated by
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md),
  as in SAS
  ([\#506](https://github.com/ehrlinger/TemporalHazard/issues/506)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  no longer tries to translate a `PROC HAZARD` step that contains SAS
  macros
  ([\#404](https://github.com/ehrlinger/TemporalHazard/issues/404)). SAS
  expands them before the procedure reads the step. Such a step used to
  stop the translation, or give a call with a macro name in it; it now
  gives one message naming the macros and no fit, and the rest of the
  job is translated.

- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  keeps a replicate in which one phase of a multiphase fit had no events
  left to fit. It leaves out that phase’s estimates and pools the
  others, where it dropped the whole replicate before. `n` in the
  summary is then the number of replicates behind each estimate, a
  warning names the phase, and `n_vanished_replicates` and
  `vanished_phases` hold the counts. In the package’s `omc` data, whose
  early phase holds under one event, 92 of 300 replicates lost that
  phase. With `scope`, such a replicate still fails
  ([\#662](https://github.com/ehrlinger/TemporalHazard/issues/662)).

- [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  searches again when a fit looks short of its maximum
  ([\#589](https://github.com/ehrlinger/TemporalHazard/issues/589)). It
  starts from where the fit stopped, measures each parameter in units of
  its own standard error, and keeps a better fit, so some fits, with or
  without phases, reach a higher log-likelihood than before and their
  estimates change with it. A small gain is turned down when it would
  cost the standard errors; a larger one is kept, and then some or all
  of them can be `NA`. The choice between starts still goes by the
  log-likelihood alone, so a start without standard errors can win by a
  little. A final multiphase fit can also end lower, when the limit
  check settles on a different start. Against 1.4.2 on 127 simulated
  multiphase fits, none ended lower by more than 0.001, 17 ended higher
  and one was refused that 1.4.2 returned; 7 of the 63 with left- or
  interval-censored rows lost some or all of their standard errors, and
  none of the others did. The whole set took roughly 1.5 to 2 times as
  long, and one took nearly 10 times as long. `fit$fit$settled` records
  whether the search was needed and what it found, and
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) show it. The
  restart for a small `nu`
  ([\#787](https://github.com/ehrlinger/TemporalHazard/issues/787))
  follows it.

- Whether a fit looks short of its maximum no longer depends on a
  covariate’s units
  ([\#747](https://github.com/ehrlinger/TemporalHazard/issues/747)). The
  gradient test is taken per standard deviation of each covariate, as
  `fit$fit$unit_gradient`, and leaves out a `nu` or `m` pressed against
  its limit of 0. The “may not be a maximum” warning and the counts in
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  use it. SAS’s own number is still computed, in `fit$fit$rel_gradient`,
  and is printed on a line labelled as SAS’s.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  stops when the base model has changed under it.** Each candidate is
  refitted from the base model’s formula, evaluated again. If a constant
  or helper the formula reads, such as `cutoff` in `age > cutoff`, had
  changed since the fit, every candidate extended another base model.
  When that model fitted better, the step’s gain in log-likelihood and
  its AIC credited the change to the candidate, and nothing said so.
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now stops and names the formula, as
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  does. If you changed such a value between fitting and selecting, run
  the selection again
  ([\#865](https://github.com/ehrlinger/TemporalHazard/issues/865)).

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  starts each replicate from the starting values the fit was given.**
  For a fit made at top level with an expression, such as
  `theta = st$theta`, each replicate evaluated it again. If `st` had
  been reused since, the replicates started elsewhere and could end at
  another solution, with no warning. The fit now keeps the values, in
  `fit$spec$theta_start`. A fit saved by an earlier version did not keep
  them, and reads a plain name such as `theta = th` again too, so refit
  it, or leave that variable unchanged, before you bootstrap it.

## TemporalHazard 1.4.2

CRAN release: 2026-12-15

Submitted to CRAN; CRAN carries 1.4.0. It also carries the changes of
1.4.1, which was tagged on GitHub and not submitted. It is a patch
release, but some calls that ran under 1.4.1 now give a different
result:

- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  keeps replicates it used to drop as flat when one extreme covariate
  value cut its check’s step short, so its summaries can rest on more
  replicates
  ([\#662](https://github.com/ehrlinger/TemporalHazard/issues/662)). The
  reason recorded for a dropped replicate is now
  `"likelihood flat or still rising past the estimate (not a unique finite maximum)"`.

- [`hzr_decompos()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)
  returns `NA` for an early phase with `m < -1022`, where it used to
  return a plausible but wrong number
  ([\#592](https://github.com/ehrlinger/TemporalHazard/issues/592)).

- Code written by
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  binds a job’s fit to `NULL` under a warning, instead of stopping, when
  PROC HAZARD itself would not run the job, and makes no prediction for
  a PROC HAZPRED block that SAS rejects
  ([\#435](https://github.com/ehrlinger/TemporalHazard/issues/435),
  [\#514](https://github.com/ehrlinger/TemporalHazard/issues/514)).

- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now names the candidate when a forward candidate’s refit stops where
  it may not be a maximum
  ([\#531](https://github.com/ehrlinger/TemporalHazard/issues/531)). The
  warning used to come from
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  with no candidate named. The tokens of those candidates are also kept
  in `$criteria$possible_false_max_candidates`, so
  [`suppressWarnings()`](https://rdrr.io/r/base/warning.html) or a saved
  result cannot lose them. The rule is for single-distribution fits, so
  a multiphase screen records `NA` there
  ([\#595](https://github.com/ehrlinger/TemporalHazard/issues/595),
  [\#606](https://github.com/ehrlinger/TemporalHazard/issues/606)).

- When
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  continues a fit with [`nlm()`](https://rdrr.io/r/stats/nlm.html) and
  does not keep the result, because
  [`nlm()`](https://rdrr.io/r/stats/nlm.html) found no better point or
  stopped with an error, `fit$fit$polish_unkept` now says which, and
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) show it on the
  gradient line. Before, such a fit printed as if no continuation had
  run ([\#595](https://github.com/ehrlinger/TemporalHazard/issues/595)).

- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  no longer reports a Weibull `mu` below about 1e-154 as identical in
  every replicate, and its summary no longer gives that `mu` an `sd`
  of 0. Squaring such a `mu` underflows inside
  [`sd()`](https://rdrr.io/r/stats/sd.html), so replicates that moved
  read as unmoved. The `sd` is now computed on a scaled copy, and the
  identical-replicates check reads the range
  ([\#599](https://github.com/ehrlinger/TemporalHazard/issues/599)).

- `test-possible-false-maximum.R` now checks that each fit it flags is a
  real false maximum, at least 100 log-likelihood units below a fit that
  passes SAS/C’s gradient test
  ([\#606](https://github.com/ehrlinger/TemporalHazard/issues/606)).

- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  no longer reads a genuine maximum as flat when one extreme covariate
  value cuts its check’s step short
  ([\#662](https://github.com/ehrlinger/TemporalHazard/issues/662)).
  With `x = -9999` on one censored row, the step along the direction of
  largest variance was about 1e-3 against a standard deviation of 0.086,
  and the fit’s own maximum fell by less than the tolerance there. The
  bootstrap warned that the fit was flat and dropped 28 of 60
  replicates. When the fit has a variance matrix, the check now also
  asks the fall to reach half of what it predicts for that step, so it
  keeps all 60. A fit without one is read as before. Along a separation
  the fall is far below that prediction, so those fits are still caught.
  A step so short that even the prediction is lost to rounding no longer
  reports a flat likelihood.

- The failure reason for a replicate whose likelihood is flat or still
  rising now reads
  `"likelihood flat or still rising past the estimate (not a unique finite maximum)"`.
  The old reason, “no unique finite maximum”, was wrong for a refit that
  stopped short of a finite maximum, which the same check drops
  ([\#662](https://github.com/ehrlinger/TemporalHazard/issues/662)). The
  warnings name that case too, and when many replicates are dropped they
  suggest checking convergence and other starts before simplifying the
  model.

- A conserved phase that has vanished from a multiphase fit is now
  recorded under `control$phase_share_tol = 0`, or any value below 1e-8,
  which switches off the identifiability warning
  ([\#575](https://github.com/ehrlinger/TemporalHazard/issues/575)). The
  `"coe_phase_vanished"` record keeps 1e-8 as its floor and raises its
  own warning when that warning is off. When the post-fit boundary check
  cannot run and `$boundary` stays `NA`, the record is now announced
  rather than lost.

- [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now says what is wrong when a formula reads `data` whole under its own
  name, as `I(age > median(d$age))` does, and rows at time 0 are dropped
  ([\#499](https://github.com/ehrlinger/TemporalHazard/issues/499)). It
  used to tell you to put `d` in `data`. The message now says that a
  value computed from the whole frame includes the dropped rows, and to
  compute it into a column first.

- A translated job reading `DATA=D`, or C, T, F or I, no longer passes
  its missing-data guard through a base R object of that name, such as
  [`stats::D`](https://rdrr.io/r/stats/deriv.html). The guard now looks
  for a data object, a list such as a data frame, not a function or a
  constant
  ([\#499](https://github.com/ehrlinger/TemporalHazard/issues/499)).

- [`?hzr_bootstrap`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  no longer says a select-mode replicate starts from a fixed-shape
  refit. It refits `object`’s own model, with the shapes fixed only
  where `object` fixes them.
  [`?hzr_stepwise`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`?hzr_bootstrap`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now say that a multiphase score screen needs numDeriv when any row is
  left- or interval-censored
  ([\#499](https://github.com/ehrlinger/TemporalHazard/issues/499)).

- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  warnings say more exactly what happened when a screen could not test
  its candidates
  ([\#537](https://github.com/ehrlinger/TemporalHazard/issues/537),
  [\#550](https://github.com/ehrlinger/TemporalHazard/issues/550),
  [\#582](https://github.com/ehrlinger/TemporalHazard/issues/582)):

  - A screen that stopped untested no longer blames a score or a missing
    variance, which was wrong for a refused AIC or Wald entry. It says
    each candidate was declined before a test, failed its refit, or
    could not be computed, and lists the reasons. In
    [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
    the warning also says that those reasons are pooled over every
    replicate.
  - The counts of declined entries, and of candidates tested by neither
    criterion, now say that they count once at each step. One candidate
    declined at three steps counts three.
  - The “tested by NEITHER criterion” warning no longer calls every such
    candidate likely strong. Under `nuisance_singular` the score failed
    at the current model, so it says nothing about the candidate’s
    strength.

- The screen check in a translated `SELECTION` job no longer repeats, in
  score wording, a refusal that
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  has already named with its own cause, such as `loglik_below_base`
  ([\#397](https://github.com/ehrlinger/TemporalHazard/issues/397),
  [\#550](https://github.com/ehrlinger/TemporalHazard/issues/550)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md):
  an `ICENSOR` job’s call now passes `time_upper`, so the rendered fit
  no longer warns “‘time_upper’ not provided” every time
  ([\#499](https://github.com/ehrlinger/TemporalHazard/issues/499)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md):
  the missing-data guard checks only the render environment and the
  global environment, so `DATA=CO2` or `DATA=BOD` no longer passes
  through the `datasets` package
  ([\#499](https://github.com/ehrlinger/TemporalHazard/issues/499)). A
  `MAXITER=0` job now gets the guard too
  ([\#556](https://github.com/ehrlinger/TemporalHazard/issues/556)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  finds `PROC HAZARD;` with no space before the `;`
  ([\#474](https://github.com/ehrlinger/TemporalHazard/issues/474)).

- Under `MAXITER=0`, the warning names the value evaluated (the
  objective for an `ICENSOR` job, not a log-likelihood), and other
  warnings on the job speak of an evaluation, not a fit
  ([\#556](https://github.com/ehrlinger/TemporalHazard/issues/556),
  [\#542](https://github.com/ehrlinger/TemporalHazard/issues/542)).

- The record for a `FIXGE2` alpha start moved to 2/3 now says that the
  fit can converge below PROC HAZARD’s optimum, and how to check
  ([\#499](https://github.com/ehrlinger/TemporalHazard/issues/499)).

- [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
  refuses `times` on a model other than `"multiphase"` before computing
  the likelihood, so a not-finite warning no longer comes first
  ([\#535](https://github.com/ehrlinger/TemporalHazard/issues/535)). The
  not-finite warning now also names a data-side cause, such as a hazard
  that underflows to 0 at an event time
  ([\#535](https://github.com/ehrlinger/TemporalHazard/issues/535)).

- [`?hazard`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  documents `fit$fit$refit_start`, `refit_objectives` and
  `refit_refusal`, which a multiphase stepwise refit records
  ([\#558](https://github.com/ehrlinger/TemporalHazard/issues/558)).

- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)’s
  explanation of `information_nonpositive` no longer calls the candidate
  a poor one: in a multiphase model it arises on exact data, and such
  candidates are often strong.

- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)’s
  row-order check reads the entry and status columns of a positional
  counting-process `Surv(start, stop, event)`, so a formula fit of that
  form can prove the order of `data`
  ([\#680](https://github.com/ehrlinger/TemporalHazard/issues/680)). It
  no longer requires a multiphase fit’s global covariates, which its
  likelihood does not read, and it no longer compares the upper bound on
  rows that are not left- or interval-censored, once the status column
  is found in order
  ([\#567](https://github.com/ehrlinger/TemporalHazard/issues/567)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md):
  a row with both an `EVENT` and an `ICENSOR` count is resolved as
  `readct.c` does before the both-counts guard reads it. A degenerate
  interval (`CTIME` equal to `TIME`) joins the event count, weighted
  `(EVENT + C3) * WEIGHT`, and a row with a bad `CTIME` is dropped, so
  neither stops the job any more
  ([\#556](https://github.com/ehrlinger/TemporalHazard/issues/556)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md):
  a stray `=` on the PROC line no longer takes the next `KEY=VALUE`
  option with it
  ([\#474](https://github.com/ehrlinger/TemporalHazard/issues/474)); a
  `SETG3900` refusal names the `TAU` written
  ([\#474](https://github.com/ehrlinger/TemporalHazard/issues/474)); a
  rejected SELECTION operand is no longer counted as mapped
  ([\#506](https://github.com/ehrlinger/TemporalHazard/issues/506)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  verdicts on syntax errors a later `(` may clear: a `(`-only phase item
  (`EARLY AGE, ();`) is refused, as the binary refuses it; an `ICENSOR`
  with no time variable is refused, as the binary refuses it with
  VARIABLE NOT FOUND
  ([\#552](https://github.com/ehrlinger/TemporalHazard/issues/552)); a
  refusal that a later macro could clear says so
  ([\#560](https://github.com/ehrlinger/TemporalHazard/issues/560)); and
  a cleared job’s rows no longer say the job does not run
  ([\#480](https://github.com/ehrlinger/TemporalHazard/issues/480)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  verdicts on syntax errors a later `(` may clear, measured against the
  HAZARD and HAZPRED binaries (`data-raw/paren-reset-oracle-480.R`,
  [\#480](https://github.com/ehrlinger/TemporalHazard/issues/480)): a
  `()` closing a `PARMS` statement is no longer reported, since the
  binary fits the job as written; a refusal in a `PARMS` statement that
  holds the `(` now refuses the job; and a clean `SELECTION`, `RESTRICT`
  or one-variable statement after the clearing `(` no longer turns a job
  the binary runs into “does not run”.

- `PROC HAZPRED` blocks follow the same `(` rule
  ([\#480](https://github.com/ehrlinger/TemporalHazard/issues/480)).
  `TIME T ();` is read as `TIME T` and no longer refused, while a name
  after a `(` (`TIME (T);`) is refused, as the binary refuses it; an
  `ID` statement with other than one variable is refused, as the binary
  refuses it; a `TIME` with more than one variable is refused unless a
  later clean `TIME` clears it, where a `(` anywhere later used to let
  the predictions through for blocks HAZPRED refuses; and a refusal a
  later `(` clears says so, and still emits no predictions.

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  keeps a macro call with commas inside its parentheses, such as
  `%F(A,B)`, as one phase item instead of splitting it into fragments
  ([\#560](https://github.com/ehrlinger/TemporalHazard/issues/560),
  [\#552](https://github.com/ehrlinger/TemporalHazard/issues/552)), and
  an empty `()` after a statement’s empty item no longer adds a second
  row for it
  ([\#480](https://github.com/ehrlinger/TemporalHazard/issues/480)).

- A stray `=` in a `PROC HAZARD` or `PROC HAZPRED` statement no longer
  swallows a bare flag that follows it, such as `CONSERVE`
  ([\#474](https://github.com/ehrlinger/TemporalHazard/issues/474)).

- [`?hzr_translate_sas`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  notes that `MAXITER` is carried as `maxit`, but SAS counts Newton
  iterations and `maxit` counts the optimizer’s
  ([\#542](https://github.com/ehrlinger/TemporalHazard/issues/542)).

- An unfitted multiphase `hazard(fit = FALSE)` no longer refuses a
  `theta` of the right length when its phases have their own formulas
  and the global design has more columns than the model has coefficients
  ([\#558](https://github.com/ehrlinger/TemporalHazard/issues/558)).

- [`print.hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/print.hzr_deciles.md)
  rounds a weighted event total and the weighted `events` column to
  `digits` decimal places instead of printing them at seven significant
  digits, and
  [`?hzr_deciles`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  says that `total_events` is a double
  ([\#547](https://github.com/ehrlinger/TemporalHazard/issues/547)).

- The row-order check in
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  keeps the global `x` required on a multiphase object that has no
  fitted phase designs
  ([\#567](https://github.com/ehrlinger/TemporalHazard/issues/567)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md):
  a job that `PROC HAZARD` itself does not run, and for which no fit can
  stand in, now binds its fit to `NULL` under a warning instead of
  emitting [`stop()`](https://rdrr.io/r/base/stop.html). The document
  then renders the file’s other jobs. This covers a syntax error that
  leaves no model, no phase selected, no `DATA=`, and a `SETG1` or
  `SETG3` entry refusal whose phases
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  will not build
  ([\#435](https://github.com/ehrlinger/TemporalHazard/issues/435)).

- A `PROC HAZPRED` block that `PROC HAZPRED` rejects, or that predicts
  from such a `NULL` fit, makes no prediction and warns instead of
  halting. That includes an invalid `CLIMITS=`, which used to draw
  one-SE bands for a job SAS rejects
  ([\#514](https://github.com/ehrlinger/TemporalHazard/issues/514)).

- [`hzr_decompos()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)
  returns `NA` for an early phase with `m < -1022`, where `2^m` is
  subnormal. G there was a plausible but wrong number, off by up to 3e-4
  relative
  ([\#592](https://github.com/ehrlinger/TemporalHazard/issues/592)).

- The `SETG1` “replaces this starting value” row now cites the `setg1.c`
  lines of the branch that ran, not of every branch
  ([\#607](https://github.com/ehrlinger/TemporalHazard/issues/607)).

- [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  no longer stops on start/stop data with an interval only
  floating-point noise long, such as 1e-16
  ([\#825](https://github.com/ehrlinger/TemporalHazard/issues/825)).
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  fits such a row, but
  [`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)
  rounds near-equal times together and stopped when that left the
  interval with length zero. On such data the Kaplan-Meier curve and the
  tallies now both use the raw times, with none merged.

## TemporalHazard 1.4.1

A GitHub release, not submitted to CRAN; CRAN carries 1.4.0. It is a
patch release, but some calls that ran under 1.4.0 now give a different
result:

- Under `objective = "likelihood"`, a fit with weighted interval- or
  left-censored rows no longer conserves events by default
  ([\#778](https://github.com/ehrlinger/TemporalHazard/issues/778)).
  `conserve = TRUE` still forces it.
- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  counts `max_move` per variable and phase, keeps a frozen variable out,
  and bars a just-dropped variable from the next forward step, as PROC
  HAZARD’s `MOVE=` does
  ([\#584](https://github.com/ehrlinger/TemporalHazard/issues/584)). A
  selection can take fewer steps and reach a different model.
- A model translated by
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now fits only the rows complete on every phase variable, as PROC
  HAZARD does. Before, a row missing a phase variable outside the fitted
  formulas stopped the job
  ([\#395](https://github.com/ehrlinger/TemporalHazard/issues/395)). The
  translation also carries the job’s `MOVE=`
  ([\#584](https://github.com/ehrlinger/TemporalHazard/issues/584)).
- A weighted multiphase fit whose weights sum to a small total, 1 for
  instance, no longer reads a well-identified `t_half` as a flat span
  and refits from the restart grid, so its estimates can differ
  ([\#791](https://github.com/ehrlinger/TemporalHazard/issues/791)).

It adds
[`hzr_conserve_info()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_conserve_info.md).

- Under `objective = "sas"` with interval-censored rows, four more
  messages no longer call the objective a likelihood
  ([\#563](https://github.com/ehrlinger/TemporalHazard/issues/563)):
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)’s
  warning when the optimizer’s polish found no maximum
  ([`nlm()`](https://rdrr.io/r/stats/nlm.html) code 5), the reason
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`print()`](https://rdrr.io/r/base/print.html) give for a fit that
  ended where its objective is undefined,
  [`predict()`](https://rdrr.io/r/stats/predict.html)’s advice to refit
  from starting values where it is finite, and the multiphase error
  counting starts that ended there. The code 5 warning now says
  “log-likelihood”, not “likelihood”, for an ordinary fit.

- Two internal [`predict()`](https://rdrr.io/r/stats/predict.html) calls
  in the cumulative-hazard helper behind
  [`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  and
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  now carry the `stats::` prefix, like the rest of `R/diagnostics.R`. No
  change in results
  ([\#769](https://github.com/ehrlinger/TemporalHazard/issues/769)).

- [`hzr_jacobian()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_jacobian.md)
  returns `names = character(0)`, not `NULL`, for a prediction that
  depends on no parameter: the relative hazard or linear predictor of a
  Weibull fit with no covariate in use, which is exact and has a
  standard error of 0. `J` then has no columns, as before;
  [`?hzr_jacobian`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_jacobian.md)
  now says so, and a test rebuilds every `se.fit` from the attribute
  ([\#770](https://github.com/ehrlinger/TemporalHazard/issues/770)).

- The `Limit check:` line of
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) no longer reads a
  bare “none” where that overstates what was checked. On a fit that did
  not converge, or has no finite objective, it now says the checks that
  need an optimum (the unusable-Hessian and flat-span checks) did not
  run ([\#780](https://github.com/ehrlinger/TemporalHazard/issues/780)).
  Where the ridge check below could not run, on a fit with a cdf or
  hazard phase whose `nu` and `m` are both free, it says the ridge where
  `nu` goes to 0 while `m` grows without bound was not checked
  ([\#779](https://github.com/ehrlinger/TemporalHazard/issues/779)).

- A multiphase fit that conserves events with interval- or left-censored
  rows under `objective = "likelihood"` is now flagged. Since
  [\#778](https://github.com/ehrlinger/TemporalHazard/issues/778) such a
  fit conserves only when asked, with `control = list(conserve = TRUE)`
  (see the entry below on the new default). Such a fit is constrained:
  Conservation of Events counts each of those rows as one event, which
  is the score equation under `objective = "sas"` but not under
  `"likelihood"`, so the fit lies below the likelihood’s maximum (by 1.2
  to 1.5 log-likelihood units in the
  [\#778](https://github.com/ehrlinger/TemporalHazard/issues/778)
  example) while its standard errors, z-tests and stepwise score tests
  treat it as the maximum. It used to say nothing.
  `fit$fit$conserve_constrained` is now `TRUE` on such a fit,
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  warns with class `hzr_coe_constrained`,
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) show a line, and
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  warns once on such a base, saying under `criterion = "score"` that the
  score statistics carry the base’s own score. Each message names the
  alternatives: `control = list(conserve = FALSE)` for the
  maximum-likelihood fit, or `objective = "sas"` to conserve exactly, as
  SAS/C HAZARD does (offered only where there are no left-censored rows,
  which it refuses). A fit that asks for conservation is otherwise
  unchanged
  ([\#778](https://github.com/ehrlinger/TemporalHazard/issues/778),
  [\#754](https://github.com/ehrlinger/TemporalHazard/issues/754)).

- A test now pins the wording of
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)’s
  “kept rising” warning for an `objective = "sas"` fit whose
  interval-censored rows all have weight 0: it names the log-likelihood,
  because those rows do not enter the fit. No change in behaviour
  ([\#563](https://github.com/ehrlinger/TemporalHazard/issues/563),
  follow-up to
  [\#781](https://github.com/ehrlinger/TemporalHazard/issues/781)).

- [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now checks a multiphase fit for the ridge where a cdf or hazard
  phase’s `nu` goes to 0 while `m` grows without bound
  ([\#779](https://github.com/ehrlinger/TemporalHazard/issues/779)).
  Along it the phase tends to a power law in t that stops at 1, and only
  `m * nu` is identified, so a fit there can stop at any large `m` and
  still give it an ordinary z-test. The check moves `m` up tenfold with
  `m * nu` held, and `nu` up with `m` held, and asks the objective about
  each. It only reports: no fit is restarted or changed. The result is
  `fit$fit$limit_ridge`, and
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) add a `Ridge:` line
  for a phase on the ridge. The `Limit check:` line says “not checked”
  for the ridge only where the check could not run.

- The limit layer’s span check, which asks whether moving a cdf or
  hazard phase’s `t_half` across the data’s range costs nothing, now
  reads the objective’s change per unit of weight, as the
  [\#779](https://github.com/ehrlinger/TemporalHazard/issues/779) ridge
  check does. A weighted fit’s verdict no longer depends on how the
  weights are scaled: weights summing to 1 could read a well-identified
  `t_half` as a flat span and send the fit through the restart grid
  ([\#791](https://github.com/ehrlinger/TemporalHazard/issues/791)).

- [`?hazard`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now says, under `weights`, that a total weight near 1e10 is not
  supported: the optimizer treats a log-likelihood of -1e10 or below as
  infeasible, so such a fit can be refused with `hzr_infeasible_start`.
  Rescale the weights first
  ([\#513](https://github.com/ehrlinger/TemporalHazard/issues/513)).

- `predict(newdata = )` no longer hides why rebuilding the design
  failed. When a term does not give one value per row of `newdata`, the
  error still names it first
  ([\#409](https://github.com/ehrlinger/TemporalHazard/issues/409)), and
  now follows that with the error the build itself raised, unless that
  error is only the same row mismatch. A list-valued term
  (`invalid type (list) ...`), a factor in the formula’s environment
  whose levels changed, or a
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html) call
  failing inside your own term was replaced by the naming error, which
  could leave you repairing a term that was not the cause
  ([\#446](https://github.com/ehrlinger/TemporalHazard/issues/446)).

- **Conservation of Events is now off by default under
  `objective = "likelihood"` when any interval- or left-censored row
  carries weight.** There the conserved identity is not the interval
  term’s score equation, so the conserved fit was a constrained one,
  below the likelihood’s maximum: by 1.2 to 1.5 log-likelihood units on
  the 400 rows of the
  [\#778](https://github.com/ehrlinger/TemporalHazard/issues/778)
  example, a gap that cross-started fits confirm is the constraint and
  not a second optimum. Such fits now return the maximum, and record
  `conserve_disabled_reason = "interval_likelihood"`.
  `control = list(conserve = TRUE)` still conserves, flagged as
  constrained
  ([\#786](https://github.com/ehrlinger/TemporalHazard/issues/786)).
  Under `objective = "sas"` CoE stays on, as it is that objective’s
  score equation, so a job translated from SAS with `ICENSOR`, which is
  fitted under `"sas"`
  ([\#543](https://github.com/ehrlinger/TemporalHazard/issues/543)),
  still reproduces `PROC HAZARD`.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  keeps the original fit’s choice in every replicate, so a resample that
  draws no interval-censored row is not conserved when the fit was not
  ([\#778](https://github.com/ehrlinger/TemporalHazard/issues/778)).

- [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  checks `time_lower` and `time_upper` for finite, non-negative values
  after it drops the rows at time 0, not before. A time-0 row with a
  missing bound no longer stops the fit, since PROC HAZARD deletes that
  row whatever it holds. A missing bound on a kept row is still refused.
  When rows at time 0 are dropped, `phases` is now validated before the
  check for phase formulas that read values from outside `data`, so a
  malformed `phases` gets the
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  message rather than “\$ operator is invalid for atomic vectors”, and a
  phase formula that a single-distribution fit ignores no longer
  triggers that check
  ([\#608](https://github.com/ehrlinger/TemporalHazard/issues/608)).

- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)’s
  `max_move` now follows PROC HAZARD’s `MOVE=` rule. It counts how often
  a variable leaves a phase, not its entries, and at the `max_move`-th
  exit it freezes the variable **out** of that phase, so a variable is
  never frozen in and one that enters two phases has not moved. The
  variable just dropped cannot re-enter at the next forward step, so an
  enter-and-drop cycle with nothing else moving now takes two steps
  where it took seven at the default of 4. The default stays 4. A
  `"frozen"` row no longer counts toward `max_steps`, which now limits
  entries and drops only, as PROC HAZARD’s `MAXSTEPS` does. `max_move`
  must now be a whole number of at least 1 (or `Inf`), and a multiphase
  `$scope$frozen` names each variable as `"var@phase"`. Screens that
  dropped a variable can now select a different model
  ([\#584](https://github.com/ehrlinger/TemporalHazard/issues/584)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now writes a job’s `MOVE=` as `max_move`, PROC HAZARD’s default of 1
  included, where it used to record `MOVE=` as untranslated. A `MOVE`
  below 1, which leaves nothing movable, is refused
  ([\#584](https://github.com/ehrlinger/TemporalHazard/issues/584)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md):
  a translated job now fits only the rows complete over every
  phase-statement variable, as PROC HAZARD deletes the rest
  (`readobs.c`), whether or not the variable is in the fitted model. The
  status chunk warns with the number of rows dropped and the missing
  values by variable, to check against the listing’s deletions. A
  missing value in a variable outside the fitted model (`/E`, a
  `SELECTION` candidate, or a phase the job does not build) used to stop
  the chunk and ask the reader to drop the rows, and one inside the
  model was dropped by
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  without a count
  ([\#395](https://github.com/ehrlinger/TemporalHazard/issues/395)).

- The maze cardioversion SAS parity tests now also fit both models from
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)’s
  default starts, with the translator’s PARMS starts removed, and check
  that each fit reaches the SAS listing
  ([\#681](https://github.com/ehrlinger/TemporalHazard/issues/681)).
  They need the study volume, so they run only where
  `HAZARD_MAZE_DATASETS` is set.

- The fractional-weight SAS parity fixture
  (`weighted-avc-fractional.rds`) is now committed, captured from HAZARD
  C-Version 4.4.6.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  with `weights = ifelse(dead == 0, 1, ipw)` reproduces that listing’s
  log-likelihood, estimates and standard errors to the printed digits,
  and a new test asserts it. The older HAZARD binary, C-Version 4.3.0,
  fits a different `WEIGHT` likelihood, weighting the log hazard only,
  and gives different estimates
  ([\#803](https://github.com/ehrlinger/TemporalHazard/issues/803)).

- [`?hazard`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  (`weights`) and the SAS migration vignette now say which HAZARD build
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  reproduces for a `WEIGHT` statement: C-Version 4.4.6, built from the
  current source. The older C-Version 4.3.0 weights only an event row’s
  log hazard, so a weighted job run under it gives different estimates
  ([\#805](https://github.com/ehrlinger/TemporalHazard/issues/805)).

- A second fractional-weight SAS parity fixture covers weights with
  repeated events: simulated counting-process data, one row per interval
  between events, fitted by HAZARD C-Version 4.4.6 with `LCENSOR` and
  `WEIGHT`.
  `hazard(Surv(start, stop, ev) ~ 1, weights = ifelse(ev > 0, wt, 1))`
  reproduces its log-likelihood, estimates and standard errors, and a
  new test asserts it
  ([\#804](https://github.com/ehrlinger/TemporalHazard/issues/804)).

- New
  [`hzr_conserve_info()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_conserve_info.md)
  reports what Conservation of Events did to a conserved multiphase
  fit’s start: `fixmu_phase`, the phase whose `log_mu` CoE solved,
  `theta_start_used`, the base start after CoE scaling, and
  `init_factor`, the common `log_mu` shift. With them a listing can
  print the `#` and `*` marks of `PROC HAZARD`’s Model Specifications.
  The fit stores them in `fit$fit$conserve`; both are `NULL` when CoE
  was not applied.

## TemporalHazard 1.4.0

CRAN release: 2026-12-07

This release follows 1.3.0 on CRAN. It also carries 1.3.1 and 1.3.2,
which were tagged on GitHub and not submitted; their sections below open
with the changes that make some fits that ran under 1.3.0 give a
different result or stop. The changes new in 1.4.0 are listed first.

- [`?hazard`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  no longer says that `weights` implements the SAS `WEIGHT` statement.
  `weights` is a case weight and multiplies every row, censored rows
  included; `WEIGHT` multiplies event and interval-censored rows only,
  so a right-censored row counts 1 whatever its `WEIGHT`. The SAS
  equivalent is `weights = ifelse(status == 0, 1, WT)`, times the event
  count where `EVENT` counts events, which is what
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  already writes. Passing the `WEIGHT` variable straight through fits a
  different model. The fractional-weight SAS parity test now uses the
  SAS form too
  ([\#755](https://github.com/ehrlinger/TemporalHazard/issues/755)).

- A multiphase fit no longer subtracts a non-zero cumulative hazard at
  time

  0.  Every row without an entry time is evaluated at 0, and the code
      relied on H(0) = 0. The decomposition evaluates a time of 0 at
      `.Machine$double.xmin`, which is 0 to working precision for an
      ordinary shape but not for an extreme one: with `nu` near 50 the
      early phase’s G is about 0.16 there. A fit that reached such a
      shape with `time_lower = 0` on its rows (as
      `Surv(type = "interval2")` gives right-censored rows) had that
      amount subtracted from its log-likelihood, gradient, Hessian and
      conserved event sum, with no warning. The cumulative hazard and
      its start-time derivatives are now exactly 0 at time 0, and
      [`predict()`](https://rdrr.io/r/stats/predict.html) at time 0
      returns a cumulative hazard of 0 with a standard error of 0 at
      every shape
      ([\#753](https://github.com/ehrlinger/TemporalHazard/issues/753)).

- [`predict()`](https://rdrr.io/r/stats/predict.html) on a fit that did
  not converge because the optimizer ended where the likelihood is not
  defined, or below its penalty, now warns with class
  `hzr_infeasible_prediction`: the parameters it predicts from are not
  estimates. It returned survival 0 and cumulative hazard `Inf` with no
  warning of its own. [`print()`](https://rdrr.io/r/base/print.html) of
  such a fit now shows `converged: FALSE` and the cause; it showed
  neither
  ([\#513](https://github.com/ehrlinger/TemporalHazard/issues/513)).

- On an `objective = "sas"` fit that reads interval-censored rows, the
  remaining messages that called the maximized value a log-likelihood
  now call it the SAS objective, as
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and the stepwise
  trace already did
  ([\#544](https://github.com/ehrlinger/TemporalHazard/issues/544)):
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)’s
  warning when a forward step lowers it, its refusal of an AIC screen on
  an unfitted base, and the reasons it gives for declining a candidate
  entry (`rows_differ`, `loglik_below_base`); and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)’s
  matching warnings and [`print()`](https://rdrr.io/r/base/print.html)
  line.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  results gain an `objective_name` field that records which it is. The
  values were right; only the wording was wrong
  ([\#563](https://github.com/ehrlinger/TemporalHazard/issues/563)).

- [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  and
  [`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  on a fit whose likelihood is not defined now give the
  `hzr_infeasible_prediction` warning once. Each calls
  [`predict()`](https://rdrr.io/r/stats/predict.html) more than once,
  and each call warned, so the same warning appeared two or more times.
  Other warnings are unaffected
  ([\#513](https://github.com/ehrlinger/TemporalHazard/issues/513)).

- `predict(type = "hazard", se.fit = TRUE)` and
  `predict(type = "linear_predictor", se.fit = TRUE)` on a Weibull fit
  with no covariates now return the relative hazard 1 or linear
  predictor 0 with standard error 0, one row per prediction, as the
  other distributions do. Since 1.3.1, for more than one prediction row,
  they stopped with “length of ‘dimnames’ \[1\] not equal to array
  extent”, whether or not the fit had converged.

- On an `objective = "sas"` fit that reads interval-censored rows, the
  multiphase fit’s own boundary messages now call the maximized value
  the SAS objective rather than a log-likelihood: the record of a
  Conservation of Events fit that stops short of a higher value with the
  conserved phase switched off, the record of a phase collapsed to a
  step, the span check’s record of a `t_half` move that does better, and
  the warning when the value cannot be recomputed at the conserved
  estimates. The corner check of a `"g3"` phase keeps its wording: it
  does not run on a fit with any interval-censored row
  ([\#563](https://github.com/ehrlinger/TemporalHazard/issues/563)).

- Two tests of
  [\#753](https://github.com/ehrlinger/TemporalHazard/issues/753)’s
  entry-time Hessian compared against an absolute `1e-12`, which is
  below double precision for a Hessian of about 1e6 and failed on
  Windows. The bound now scales with the Hessians compared
  ([\#767](https://github.com/ehrlinger/TemporalHazard/issues/767)).

- Help pages, vignettes and the README were edited for clarity before
  the release: dashes and emphatic wording replaced with plain
  sentences, and long lines wrapped. No behaviour changes.

- [`hzr_score_candidates()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_score_candidates.md)
  fixes, all found in the release review: on a fit made with `time =`
  and `status =`, the default scope no longer scores the time and status
  columns as candidates; a converged Weibull fit whose `mu` is near 0 is
  scored instead of every candidate being declined as
  `nuisance_singular`; and a factor candidate gets its documented
  `non_numeric` row instead of stopping the call. The second fix also
  lets
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  use the score criterion on such fits where it fell back to Wald
  refits.

- The clinical-analysis-walkthrough vignette now loads its multivariable
  fit from a stored file, as it already did for the stepwise fit, to
  keep `R CMD check` inside the CRAN time limit. A test refits the
  vignette’s code and fails if the stored fit differs. The fit’s own
  warnings no longer print in the vignette; `summary(fit_mv)` still
  reports the ill-conditioned Hessian they warned about.

- On an `objective = "sas"` fit that reads interval-censored rows, the
  reason [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) give for not
  evaluating the gradient test at an objective past the optimizer’s
  penalty now names the SAS objective rather than a log-likelihood. The
  optimizer’s other messages keep their wording: they are reached only
  by the single-distribution fits, which take no SAS objective
  ([\#563](https://github.com/ehrlinger/TemporalHazard/issues/563)).

- Two more tests skip under `R CMD check` on CRAN, to keep the check
  inside the CRAN time limit on Windows: one conservation-of-events test
  that fitted a model before reaching its own skip, and the bootstrap
  seed tests. Both still run on CI and with `NOT_CRAN=true`.

## TemporalHazard 1.3.2

This is a patch release, but some fits that ran under 1.3.1 now give a
different result or stop:

- A fit of data with interval- or left-censored rows now conserves
  events
  ([\#750](https://github.com/ehrlinger/TemporalHazard/issues/750)), so
  its estimates change under the default `conserve = TRUE`.
- A multiphase fit with covariates searches each start twice
  ([\#416](https://github.com/ehrlinger/TemporalHazard/issues/416)). It
  takes about twice as long, and on a degenerate model it can now stop
  with `hzr_limit_refusal` where it used to return a fit with a shape at
  a limit.
- A `theta` that disagrees with a value fixed in
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  now stops with `hzr_fixed_theta_conflict`
  ([\#743](https://github.com/ehrlinger/TemporalHazard/issues/743)).
- The package now requires R \>= 4.2.0.

It adds
[`hzr_score_candidates()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_score_candidates.md)
and `hzr_stepwise()$step_tables`, SAS’s tables of the variables in and
not in the model.

### Changes since 1.3.1

- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now stores the counts of flagged replicates that it used to report
  only in a warning: `n_possible_false_max_replicates`,
  `n_gradient_fail_replicates`, `n_unrep_scale_replicates`,
  `n_refit_failed_replicates`, `n_refit_stopped_replicates`,
  `n_wald_untested_replicates` and `n_declined_replicates`, and
  `n_flagged_replicates`, the number of replicates flagged for any
  reason, each counted once. Under
  [`suppressWarnings()`](https://rdrr.io/r/base/warning.html), in a
  knitted chunk or from a saved `.rds`, a bootstrap whose every
  replicate was flagged could not be told from a clean one.
  [`print()`](https://rdrr.io/r/base/print.html) now shows a “Flagged
  replicates” line, which reads “none” when no replicate is flagged
  (“not recorded” for a result saved by an earlier version) and names
  each count above zero
  ([\#606](https://github.com/ehrlinger/TemporalHazard/issues/606)).

- The package now requires R \>= 4.2.0 (was 4.1.0). The suggested
  packages used by the vignettes and tests could no longer be installed
  on R 4.1: ggplot2 now depends on S7, which requires R 4.2.0.

- A multiphase fit given `theta` held each parameter named in
  `hzr_phase(fixed = )` at the value `theta` gave it, and never read the
  value in the phase, so editing a fixed value in
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  changed nothing, with no warning
  ([\#743](https://github.com/ehrlinger/TemporalHazard/issues/743)). The
  phase is now the source of a fixed value. Code that passed a `theta`
  disagreeing with a fixed value used to run; it now stops with an error
  of class `hzr_fixed_theta_conflict`, naming each parameter and both
  values. A `theta` within 1e-8 of a fixed value is held at the phase’s
  value. A shape derived by a phase’s `constraint` is unaffected, and a
  g3 phase with `alpha` fixed at 1 is compared after the hold that folds
  `tau` into `mu`, so a refit from a fit’s own estimates is not refused.
  `hazard(fit = FALSE)` makes no fit and does not check.

- A multiphase fit no longer depends on the units of its covariates
  ([\#416](https://github.com/ehrlinger/TemporalHazard/issues/416)).
  Before, a covariate measured in large units (for example a count in
  the hundred thousands) could stop a fit short of its maximum with
  `converged = TRUE`: the Nelder-Mead warm-up and the perturbed restarts
  took steps far too large for its coefficient, and the badly
  conditioned Hessian set off a weak-identification warning that named
  sound baseline parameters, such as `alpha`, as flat. The restart that
  warning triggers then rejected the starts that had found the maximum.
  On the test fixture, multiplying the covariate by 1e5 lowered the
  log-likelihood by 0.24.

  Each start of a fit with covariates is now searched twice: once on the
  parameters as given, and once with each covariate coefficient measured
  per standard deviation of its covariate (weighted, when the fit has
  weights). The standardised search is kept only when its log-likelihood
  is higher by more than 1e-6 relative; a tie goes to the search on the
  parameters as given, the path a fit took before. `fit$fit$starts`
  gains a `coords` column naming the search each start kept. When the
  search not kept errors, a warning says so. `rcond` and the
  weak-identification check use the scaled coordinates, so they no
  longer change with a covariate’s units. SAS’s gradient test,
  `fit$fit$rel_gradient`, is still computed on the parameters as given,
  whichever search found the fit, and so, as in SAS, it does depend on
  units: it scales each component by `max(|theta|, 1)`, and for a
  covariate in very large units it can read as failed at the maximum
  (0.105 against the 6e-6 it requires, on the test fixture with the
  covariate in units of 1e5;
  [\#747](https://github.com/ehrlinger/TemporalHazard/issues/747)). The
  maximum found does not change; the reading starts an
  [`nlm()`](https://rdrr.io/r/stats/nlm.html) polish, kept only when it
  raises the log-likelihood.

  Some fits change. A fit with covariates takes about twice as long to
  search. On a well-identified model the result is unchanged or reaches
  a higher maximum. On a degenerate one, where a phase has nothing to
  fit, the second search can reach a higher log-likelihood with a shape
  parameter at a limit (`nu` at 0, or `t_half` running to infinity). A
  fit lower than one at a limit is not returned, so such a fit, which
  before [\#416](https://github.com/ehrlinger/TemporalHazard/issues/416)
  came back with the limit recorded, now stops with an error of class
  `hzr_limit_refusal`. In
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  such a refit is recorded in `refit_failures`, and the candidate does
  not enter. The remedy is the one the error gives: fix the shape that
  ran to its limit in
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md).

- [`?hzr_phase`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  and the SAS migration vignette now say which value to fix a shape
  parameter at: a canonical value (`nu` and `m` at -1, 0 or 1, `eta`
  at 1) while choosing the shape, and the shape’s estimate once it is
  chosen and covariates are being tested. They also name the pairs with
  no decomposition: `nu = 0` needs `m < 0`, and `nu` and `m` cannot both
  be negative. The `hzr_limit_refusal` error suggests the canonical
  values, with those restrictions, when the parameter at a limit is
  `nu`, `m` or `eta`
  ([\#749](https://github.com/ehrlinger/TemporalHazard/issues/749)).

- Conservation of Events now applies when the data have interval- or
  left-censored rows
  ([\#750](https://github.com/ehrlinger/TemporalHazard/issues/750)).
  Before, a single such row turned it off for the whole fit
  (`conserve_disabled_reason = "unsupported_censoring"`). Each such row
  now counts as one event, with its cumulative hazard taken at the
  interval’s upper bound, as SAS/C HAZARD counts an `ICENSOR` row. Under
  `objective = "sas"` that is the interval term’s score equation. Under
  the default `objective = "likelihood"` it is not, so there the
  conserved fit is a constrained fit, as in HAZARD, a little below the
  maximum, by an amount that grows with the width of the intervals; its
  standard errors treat it as the maximum. Fits of data with interval-
  or left-censored rows and `conserve = TRUE`, the default, change.

- New `hzr_score_candidates(fit, scope, data)` scores every candidate
  left out of a fitted model without refitting it: SAS `PROC HAZARD`’s
  “Summary of Variables not in the Model (Based on Q Statistics)”,
  including the `SELECTION FORWARD ... MAXSTEPS=0` check of a finished
  model. One row per phase and candidate, with the one-step `estimate`,
  its `std_error`, the signed `z_stat`, `p_value`, the score statistic
  `q_stat` and a `reason`. A candidate the score test cannot evaluate
  keeps its row, with `NA` statistics and `reason` saying why; a warning
  of class `hzr_score_strong_unscored` counts those whose reason usually
  marks a large effect. SAS’s “Moves Remaining” column is not
  reproduced.

- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now returns `$step_tables`, the two tables SAS prints at each step:
  for the base model and after every step, the model’s estimated
  parameters (“Summary of Variables in the Model”, `in_model`) and every
  candidate the next forward step scored against it (“… not in the
  Model”, `not_in_model`). Before, only the accepted move of each step
  was kept. The forward step’s candidate scores also gain `estimate`,
  `std_error` and `z_stat` columns.

### Known limitations

- **A converged multiphase fit is still not certainly a maximum**
  ([\#589](https://github.com/ehrlinger/TemporalHazard/issues/589)). The
  limit check catches a fit whose shape runs to a limit, but not a fit
  that stopped at an interior point that is not the best optimum. No
  available signal yet separates a genuine maximum from a stuck one.
  Refit from a clearly different `theta` and compare log-likelihoods
  before trusting a multiphase estimate.

## TemporalHazard 1.3.1

This is a patch release, but some calls that ran under 1.3.0 now give a
different result. Every multiphase fit now goes through a limit check
([\#683](https://github.com/ehrlinger/TemporalHazard/issues/683),
[\#734](https://github.com/ehrlinger/TemporalHazard/issues/734)), with
one of three outcomes:

- A shape parameter that has run to a hard limit (`nu` to 0, or `t_half`
  below the first observed time or past the data) is refitted from a
  grid of starts. A start clear of the limit is returned with a warning
  of class `hzr_limit_restarted`; when there is none,
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  stops with an error of class `hzr_limit_refusal`. Under 1.3.0 such a
  fit returned the drifted last iterate, often with no warning, and it
  was not an estimate.
- A weaker flag (a flat direction, an unusable Hessian, or a `t_half`
  the span check finds unidentified or not at a maximum) tries the same
  grid, but is never refused. When no start clear of a limit does
  better, the original fit is returned unchanged and **without an
  `hzr_limit_restarted` warning**.
- A fit with no flag is returned as before.

Read the outcome from the `Limit check:` line of
[`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html), or from
`fit$fit$limit`, rather than from the absence of a warning.
[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
also refuses more terms that would have given a wrong interval
([\#721](https://github.com/ehrlinger/TemporalHazard/issues/721)), and
[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
refuses a covariate named like one of its phase’s parameters.

### Changes since 1.3.0

- **The [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) response
  of a formula now sees the formula’s environment
  ([\#447](https://github.com/ehrlinger/TemporalHazard/issues/447)).**
  It was evaluated in `data` and then in a frame of the package’s own,
  never the environment the formula was written in. A fit inside a
  function whose response used a local variable, such as
  `Surv(pmin(time, cutoff), status)`, silently used a global variable of
  the same name instead, if one existed, with no warning. Without one it
  failed with “object not found”. The right-hand side and
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html) already looked there.
  A column of `data` still takes precedence.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now checks response variables in the same place, so a per-row local in
  the response is refused instead of being left out of the resampling.

- The test that compares the stored stepwise fit in
  [`vignette("clinical-analysis-walkthrough")`](https://ehrlinger.github.io/TemporalHazard/articles/clinical-analysis-walkthrough.md)
  with a refit now skips under `covr`. `covr` installs the package
  without its vignettes, so the test could not find the vignette source
  and failed the coverage run on every merge since the stored fit was
  added.

- The examples for
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md),
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  and
  [`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  are no longer wrapped in `\donttest{}`. Each runs in well under a
  second, so `R CMD check` now runs them.

- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  gains a quick example (ten resamples) that runs during `R CMD check`.
  The longer examples stay in `\donttest{}`.

- The second reference in the `DESCRIPTION` now reads Rajeswaran et
  al. (2018), the authors (year) form CRAN asks for. The year, 2018, is
  the print issue (Statistical Methods in Medical Research 27(1)); the
  article appeared online in 2016.

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md):
  when a job’s first fit sits in a `%MACRO` the file never calls, the
  `$untranslated` row for an ambiguous `INHAZ=` now names the fit the
  emitted [`predict()`](https://rdrr.io/r/stats/predict.html) uses
  (`fit_2`, say), not the skipped `fit`
  ([\#724](https://github.com/ehrlinger/TemporalHazard/issues/724)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md):
  the job state restored after a block in a `%MACRO` the file never
  calls now includes the prediction grid. The in-macro grid refusal
  already kept such a block from setting `job$grid`, so output does not
  change; the test now checks the restore itself, not the refusal
  ([\#725](https://github.com/ehrlinger/TemporalHazard/issues/725)).

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now refuses a term that reads a per-row vector from outside `data`
  through a helper function or an object member
  ([\#721](https://github.com/ehrlinger/TemporalHazard/issues/721)).**
  The refusal from
  [\#278](https://github.com/ehrlinger/TemporalHazard/issues/278) read
  the names in each formula and skipped any name that held a function or
  did not hold one value per row. So `z <- function(x) x + zvec` in
  `~ z(age)`, `cap <- function(x) pmin(x, caps)` in
  `Surv(cap(time), status)`, and `cfg$z` with `cfg <- list(z = ...)` all
  got through. Every replicate reported success while the vector stayed
  in its original order, and the interval was wrong. Each term of the
  response, the right-hand side, the phase formulas and a select-mode
  `scope` is now also evaluated on the rows of `data` in a second order,
  in each environment the refit reads it from, and a term that does not
  give each row its own value is refused by name. A term that depends on
  the order of the rows or is random, such as `cumsum(x)` or
  `jitter(age)`, is refused too, since each replicate would recompute
  it. A helper that only transforms its argument, such as
  `function(x) log(x)` defined next to the data, or a term computed from
  the rows as a set, such as
  [`scale()`](https://rdrr.io/r/base/scale.html) or
  [`poly()`](https://rdrr.io/r/stats/poly.html), still bootstraps. A
  bootstrap this now refuses would have returned a wrong interval.

- The README figures now show the additive phases more clearly. The
  hazard figure plots the hazard rate in percent per year over 15 years,
  with each phase labelled on its curve and the axis clipped so the
  constant and late phases are no longer flattened by the early spike.
  The survival figure draws the Kaplan-Meier estimate over the fitted
  curve, where it had been hidden underneath, and shades where the early
  and late phases dominate.

- **[`predict()`](https://rdrr.io/r/stats/predict.html) gives the
  standard error of a cohort’s average curve
  ([\#731](https://github.com/ehrlinger/TemporalHazard/issues/731),
  experimental).** With `se.fit = TRUE, average = TRUE`, the predictions
  of all rows that share a `time` are averaged, one row per distinct
  time, with columns `time`, `n`, `fit`, `se.fit`, `lower` and `upper`.
  Use it for the expected survival of a cohort scored through a fitted
  model, to set against its Kaplan-Meier. The standard error is the
  delta-method standard error of the mean, so it allows for the
  correlation between patients, and is never larger than the mean of the
  patients’ own standard errors. The limits are the mean’s own.
  Averaging each patient’s `lower` and `upper`, the only way before,
  gives a different band that is not the mean’s interval.

- **[`hzr_jacobian()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_jacobian.md)
  returns the derivatives behind the standard errors of a
  `se.fit = TRUE` result from
  [`predict()`](https://rdrr.io/r/stats/predict.html)** (experimental):
  each row’s derivative with respect to the parameters, their covariance
  matrix and their names. Any weighted sum of the predictions now has a
  standard error, such as the expected number of events for a one-sample
  log-rank test, without rebuilding the package’s handling of fixed
  parameters or of the Weibull scale. It matches the derivatives to the
  rows you hold after selecting, reordering or repeating rows, and
  refuses rows it cannot match, such as rows bound from another
  prediction. A Weibull fit’s first column is `log(mu)`. It and
  `average` may change in a later release.

- **A multiphase fit whose shape has run to a hard limit is no longer
  returned as if it were an estimate
  ([\#683](https://github.com/ehrlinger/TemporalHazard/issues/683)).**
  When a cdf or hazard phase’s `nu` runs to 0 (the phase becomes a
  step), its `t_half` falls below the first observed time, or its
  `t_half` rises past the data,
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  used to return the drifted last iterate, with a warning for the first
  two and nothing for the third. It now refits from a fixed grid of
  starts. A start that reaches the best objective without running to a
  limit the check detects is returned, with a warning of class
  `hzr_limit_restarted`. When none does,
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  stops with an error of class `hzr_limit_refusal` that names the phase
  and parameter, so you can fix it, as `FIXNU` or `FIXTHALF` would in
  SAS. The error carries the restarts it tried as `$grid`, and the
  drifted fit as `$fit` for inspection;
  [`print()`](https://rdrr.io/r/base/print.html) marks that fit as
  refused. A weakly identified shape, or a fit whose Hessian cannot be
  used so it has no standard errors
  ([\#734](https://github.com/ehrlinger/TemporalHazard/issues/734)),
  tries the same grid but is never refused: the original is kept unless
  a start does strictly better.
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) always show a
  `Limit check:` line, and `fit$fit$limit` records the trigger and the
  grid; a fit saved before this release reads “not run”.
  `control = list(limit_restart = FALSE)` skips the grid: a hard limit
  then refuses at once, so it does not bring back the drifted fit, and a
  weak flag is recorded with the restart “not tried”.
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  record a refused refit under the reason `"limit: ..."`, and the
  bootstrap counts restarted replicates. The model is never switched for
  you.

- **A blind start now reaches the SAS optimum on `hm.death.patient`
  ([\#729](https://github.com/ehrlinger/TemporalHazard/issues/729)).**
  It used to stop in another basin, where the early phase’s `t_half` was
  not identified; the limit check restarts it from there.

- **Code inside a formula, a phase formula included, runs as often as it
  would without the limit check**, however many fits the check makes,
  and
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)’s
  arguments are evaluated in the same order as without it, so a random
  term or a [`runif()`](https://rdrr.io/r/stats/Uniform.html) in a phase
  draws the same numbers.

- **A covariate named like one of its own phase’s parameters is
  refused.** A design column called `nu`, `m`, `log_t_half` or `log_mu`
  in a cdf or hazard phase (`log_tau`, `gamma`, `alpha`, `eta` or
  `log_mu` in a g3 phase, `log_mu` in a constant one) gave two
  parameters the same name, such as `early.nu`. The estimates were
  right, but [`summary()`](https://rdrr.io/r/base/summary.html) failed
  and a lookup by name, `coef(fit)["early.nu"]` or a stepwise Wald test
  among them, read the shape instead of the covariate.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now stops, naming the phase and the column, so it can be renamed. A
  factor level that expands to such a name is caught too, and so is the
  rarer case of two phases making one name (a phase `a.b` beside a phase
  `a` with a covariate `b.log_mu`). A fit saved before this release with
  such a name still prints and predicts, but
  [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now refuse it.

- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md):
  when one of a multiphase candidate refit’s two starts refuses because
  a shape parameter ran to a limit and the other start’s fit is kept,
  the refusal is no longer dropped. It is kept on the fit as
  `$fit$refit_refusal`, and a warning of class `hzr_limit_refit_refused`
  names the limit and that start’s objective
  ([\#736](https://github.com/ehrlinger/TemporalHazard/issues/736)).

- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  with a `scope` now counts a replicate as restarted when the refit of
  its base model was restarted, not only when its final fit was; every
  candidate in that replicate was measured against the base
  ([\#736](https://github.com/ehrlinger/TemporalHazard/issues/736)).

- `control$limit_restart` is now validated on an unfitted call too
  (`fit = FALSE`), whose control a later stepwise or bootstrap refit
  uses
  ([\#736](https://github.com/ehrlinger/TemporalHazard/issues/736)).

- A hard limit refusal now reports the objective from the user’s own
  start. When a restart that also ran to a limit went higher, that value
  is named separately: a fit at a limit can reach a degenerate
  likelihood, such as a spike on tied times, which the message used to
  call “the best objective reached”. The refusal also carries
  `$start_objective`
  ([\#736](https://github.com/ehrlinger/TemporalHazard/issues/736)).

- The limit line and messages now say “no start clear of a limit did
  better, original kept” where they said “none better”, which was wrong
  when a start at a limit did better, and describe a flat direction as
  “early.nu: a flat direction (not identified)” rather than “ran to” one
  ([\#736](https://github.com/ehrlinger/TemporalHazard/issues/736)).

- Documentation: the README no longer says the shapes are always
  estimated jointly beside an example that fixes them, and the
  architecture vignette no longer says the multi-start offsets are
  random draws; they do not use R’s random number stream
  ([\#736](https://github.com/ehrlinger/TemporalHazard/issues/736)).

- **The limit layer now catches the `m < 0` joint limit
  ([\#734](https://github.com/ehrlinger/TemporalHazard/issues/734)).**
  There `nu` and `t_half` run to infinity together and a cdf or hazard
  phase becomes a power law in t over the data. No boundary record flags
  it, and when the Hessian was still usable, such fits came back with
  `converged = TRUE` and a clean `$fit$limit`. On a fit nothing else
  flagged, a free `t_half` outside the observed times, or in a phase
  with `m < 0`, is now moved across the data’s whole log-span with the
  phase’s other parameters refitted. A loss in the log-likelihood of
  less than about 0.23 means `t_half` is not identified; a gain means
  the fit was not a maximum, fires the check too, and is recorded as “a
  span move that raises the log-likelihood”, not as a flat span. As with
  a flat direction, this tries the restart grid and keeps the original
  unless a start clear of the limit does better, with a usable Hessian
  of its own. It never refuses. A move that cannot be computed does not
  count as a flat span: the other direction is still tried, and when
  neither is measured flat the record and messages say “an unchecked
  span”.

### Known limitations

- **A converged multiphase fit is still not certainly a maximum**
  ([\#589](https://github.com/ehrlinger/TemporalHazard/issues/589)). The
  limit check above catches a fit whose shape runs to a limit, but not a
  fit that stopped at an interior point that is not the best optimum. No
  available signal yet separates a genuine maximum from a stuck one.
  Refit from a clearly different `theta` and compare log-likelihoods
  before trusting a multiphase estimate.

## TemporalHazard 1.3.0

CRAN release: 2026-11-08

This is the first CRAN release since 1.1.0. The nineteen 1.2.x versions
below were released internally and never sent to CRAN; their sections
are the detailed record, and several later entries there reverse earlier
ones. This summary gives the net change from 1.1.0: first what can
change the result of a script that ran under 1.1.0, then what is new.

### Upgrading from 1.1.0

- **The license is now GPL (\>= 2).** 1.1.0 was MIT.

- **Refit before comparing estimates with 1.1.0.** Several fixes move
  fitted values. Multiphase fits under Conservation of Events (the
  default) now get the full gradient and reach maxima that 1.1.0 stopped
  short of
  ([\#565](https://github.com/ehrlinger/TemporalHazard/issues/565)).
  When the optimizer reports convergence, the fit is now checked against
  SAS’s relative-gradient test, and on a failure it is continued with
  [`nlm()`](https://rdrr.io/r/stats/nlm.html), keeping the continued
  point if it improves the log-likelihood. A fit that did not report
  convergence, or whose gradient cannot be evaluated, is not checked:
  `fit$fit$rel_gradient` is then `NA` and `fit$fit$rel_gradient_reason`
  says why. Exponential, log-logistic and log-normal fits now honour
  left truncation, which 1.1.0 ignored on status 0 and 1 rows
  ([\#253](https://github.com/ehrlinger/TemporalHazard/issues/253)).
  Standard errors from the numeric Hessian (left- and interval-censored
  fits) and free-shape g3 standard errors were too small in 1.1.0 and
  are now correct.

- **A multiphase fit with `n_starts > 1` no longer reads your random
  number stream.** Its start offsets come from `control$start_seed`
  (default 3), so [`set.seed()`](https://rdrr.io/r/base/Random.html)
  before
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  does not change the fit, and the fit does not advance your stream.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now defaults to `criterion = "score"`,** the statistic SAS HAZARD’s
  SELECTION uses. `criterion = "wald"` is no longer the 1.1.0 screen
  either, so the 1.2.1 advice to pass it “to restore the previous
  behavior exactly” no longer holds. Under both criteria, candidate
  refits now also try the default start and keep the better fit
  ([\#551](https://github.com/ehrlinger/TemporalHazard/issues/551)),
  test the candidate’s own coefficient rather than a same-named dummy
  ([\#305](https://github.com/ehrlinger/TemporalHazard/issues/305),
  [\#315](https://github.com/ehrlinger/TemporalHazard/issues/315)), and
  add to an inheriting phase’s covariates instead of replacing them
  ([\#284](https://github.com/ehrlinger/TemporalHazard/issues/284)). A
  1.1.0 selection can therefore come out differently.

- **`hzr_stepwise()$steps` has new columns between old ones:**
  `stat_type` between `stat` and `df`, `delta_logLik` between `logLik`
  and `aic`, and `n_rows` at the end. Code that reads the columns by
  position breaks. A misspelled argument passed through `...`
  (`slentyr =`) is now an error rather than ignored
  ([\#386](https://github.com/ehrlinger/TemporalHazard/issues/386)).

- **Rows at `time == 0` are dropped with a warning** of class
  `hzr_time_zero_dropped`, and the design is built from the rows that
  remain
  ([\#374](https://github.com/ehrlinger/TemporalHazard/issues/374)). If
  every row is at time 0,
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  stops.

- **Answers that were wrong in 1.1.0 and now change:**
  `Surv(type = "left")` and interval
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) responses were
  mistranslated on the formula interface
  ([\#226](https://github.com/ehrlinger/TemporalHazard/issues/226));
  `Surv(t, d) ~ .` put the response columns into the design
  ([\#273](https://github.com/ehrlinger/TemporalHazard/issues/273));
  `predict(type = "survival", se.fit = TRUE)` returned the standard
  error of the cumulative hazard, not of survival; `predict(newdata =)`
  matched single-distribution covariates by position, not name; the
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  conservation ratio was not summed per subject
  ([\#254](https://github.com/ehrlinger/TemporalHazard/issues/254));
  [`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  ignored entry times and weights
  ([\#491](https://github.com/ehrlinger/TemporalHazard/issues/491)); and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  of a vector-interface fit returned `n_boot` identical replicates.

- **Some input 1.1.0 accepted is now refused or warned about.** Unknown
  `control` elements warn and are dropped, including `abstol`, `method`,
  `condition`, `nocov`, `nocor` and `fix`, which 1.1.0 accepted and
  never applied
  ([\#376](https://github.com/ehrlinger/TemporalHazard/issues/376)). A
  single-distribution `fit = TRUE` without `theta` is an error, not an
  unfitted object. A status outside `{-1, 0, 1, 2}`, a `.` inside a
  function call (`~ log(.)`) and an
  [`offset()`](https://rdrr.io/r/stats/offset.html) term are errors. New
  warnings on ordinary fits (a phase that collapsed, left the data or
  vanished; a likelihood ridge; a possible false maximum) can stop a
  script run under `options(warn = 2)`.

- **[`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) read differently.**
  Every fit prints a “Not done in this run” block, and
  [`summary()`](https://rdrr.io/r/base/summary.html) gains `objective`
  and `objective_value` as its last elements. Predictions are unnamed
  vectors.

- **`hzr_bootstrap(seed =)` behaves as it did in 1.1.0:** it calls
  [`set.seed()`](https://rdrr.io/r/base/Random.html) and leaves your
  stream where the replicates left it. The 1.2.13 and 1.2.17 entries
  below change this and then change it back. What remains is that `seed`
  must be `NULL` or one whole number. `withr` is a new Suggests, not an
  Imports.

### New since 1.1.0

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  turns a SAS PROC HAZARD or PROC HAZPRED job into a Quarto document of
  R calls.
- `hzr_stepwise(criterion = "score")` reproduces SAS’s selection
  statistic without refitting each candidate.
- `hzr_bootstrap(scope =)` repeats the selection in every replicate, as
  the SAS `%HAZBOOT` macro does (experimental), and `id =` resamples
  patients rather than rows.
- `hazard(objective = "sas")` fits PROC HAZARD’s interval objective,
  with the `uslife2023` life table for relative survival.
- `hzr_phase(constraint =)` applies SAS/C’s two late-phase g3
  constraints.
- [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
  evaluates a model at given parameter values;
  [`hzr_theta_names()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_theta_names.md)
  names a multiphase `theta` before fitting;
  [`hzr_read_outhaz()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_read_outhaz.md)
  reads a PROC HAZARD `outhaz=` dataset;
  [`hzr_repeated_events()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_repeated_events.md)
  builds repeated-events input.
- A fit now reports what it could not do: the “Not done in this run”
  block, weakly identified directions, and phases that left the model.

### Known limitations

- **A converged multiphase fit is not certainly a maximum**
  ([\#589](https://github.com/ehrlinger/TemporalHazard/issues/589)). The
  multiphase likelihood can have several optima, and no available signal
  (the relative gradient, the
  [`nlm()`](https://rdrr.io/r/stats/nlm.html) exit code, a
  positive-definite Hessian) yet separates a genuine maximum from a
  stuck one. In the package’s own test suite about one optimizer call in
  five fails SAS’s relative-gradient test. Refit from a clearly
  different `theta` and compare log-likelihoods before trusting a
  multiphase estimate; `n_starts` explores only a neighbourhood of the
  start.

### Changes since 1.2.19

The entries below are the detailed record for this release, in the order
the changes were merged.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  no longer runs a model from a macro the job never calls
  ([\#708](https://github.com/ehrlinger/TemporalHazard/issues/708)).** A
  PROC HAZARD, PROC HAZPRED or `%repeat` inside a `%MACRO` that the job
  defines but never calls used to become a live chunk, so the document
  fitted a model SAS did not. Those chunks are now emitted with
  `eval: false` and a comment naming the macro, and listed in the job’s
  new `$not_run`. The data guard and the fit a later prediction uses now
  come from the blocks that run. A call counts anywhere in the job’s
  text, including a `*` comment and `CALL EXECUTE`. The check reads this
  file only, so a call from an `%INCLUDE`d file is not seen, and the
  `$untranslated` row says so. A macro the job does call keeps one
  flagged fit, as before, and where the check is unsure (a call only
  from another uncalled macro, a file whose macro definitions it cannot
  close) the block stays live and flagged.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now closes a `%MACRO` whose `%MEND` follows text with no semicolon
  ([\#708](https://github.com/ehrlinger/TemporalHazard/issues/708)).** A
  job that wraps its old job-control lines in `%macro skip; ... %mend;`
  has no semicolon before the `%MEND`, so the check read the definition
  as never closing and, playing safe, skipped nothing: every fit in a
  macro the job never calls stayed live. SAS reads `%MEND` wherever it
  stands, and so does the check now. A `%MEND` inside a quoted string,
  or quoted by `%STR()` or `%NRSTR()`, is still text.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  refits under the base fit’s `control`
  ([\#688](https://github.com/ehrlinger/TemporalHazard/issues/688)).**
  Every candidate refit, and the selected model, used
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)’s
  defaults, so a base fit run with `conserve = FALSE`, a raised `maxit`
  or several `n_starts` was stepped, and its selected model fitted,
  under settings it never had, with no warning. They now run under the
  base fit’s `control`, as every step of a SAS `SELECTION` runs under
  one `PROC HAZARD`’s options. A `control` passed to
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  overrides it entry by entry. This changes the result of a screen whose
  base fit set a non-default `control`.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  refits under the `control` the fit ran under.** Each replicate rebuilt
  its fit from the stored call, where `control` is an expression, and a
  fit made at top level kept no copy of the variable it named. A
  `control = ctrl` fit whose `ctrl` was changed afterwards bootstrapped
  under the new value, with no warning, and one whose `ctrl` was removed
  failed every replicate. Replicates now use the fit’s stored `control`.

- **The score criterion no longer declines every candidate when a fixed
  shape sits on its boundary and rows are interval-censored
  ([\#712](https://github.com/ehrlinger/TemporalHazard/issues/712)).**
  With a left- or interval-censored row the score test falls back to a
  numeric Hessian, and it differentiated every parameter, fixed shapes
  included. A shape fixed at its boundary, such as an early phase’s
  `nu = 0`, made that matrix non-finite, so every candidate was declined
  as `nuisance_singular` and
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  ran the screen on Wald refits, a different screen from SAS’s. It now
  differentiates only the parameters the test reads, which changes no
  value it uses. This changes the result of a score screen on such a
  fit.

- `NEWS.md` now opens this release with a summary of the net change
  since 1.1.0, the last version on CRAN, written for a user upgrading
  from it
  ([\#688](https://github.com/ehrlinger/TemporalHazard/issues/688)). It
  lists what can change the result of a 1.1.0 script, with the reversals
  across the 1.2.x versions netted out, then what is new, and adds
  [\#589](https://github.com/ehrlinger/TemporalHazard/issues/589) as a
  known limitation.

- The 100 test files that took longest under `R CMD check` now skip on
  CRAN. The tests that ran under the check had grown about fourfold
  since September 2026, and a win-builder check spent 25 minutes in
  them. The skipped files still run on every GitHub Actions job and in
  the local suite. No code changes.

- The stepwise example in
  [`vignette("clinical-analysis-walkthrough")`](https://ehrlinger.github.io/TemporalHazard/articles/clinical-analysis-walkthrough.md)
  now shows its code and loads the stored result of running it, instead
  of refitting during the vignette build. The refit was the most
  expensive step of the build. A test refits the vignette’s code and
  compares, so a stored result the code no longer produces fails the
  test suite.

## TemporalHazard 1.2.19

- The cardioversion parity test (`test-repeated-events-parity.R`) now
  expects the two `%MACRO` rows
  [\#687](https://github.com/ehrlinger/TemporalHazard/issues/687)
  records for the job’s PROC HAZPRED and stratified PROC HAZARD, both
  inside `%macro final`. It failed on the 1.2.18 release suite. Only a
  run with the study data reaches it.

## TemporalHazard 1.2.18

- **The hazard at exactly time 0 was `NaN` for a phase with `m = 0` and
  `nu > 0`
  ([\#672](https://github.com/ehrlinger/TemporalHazard/issues/672)).**
  That phase’s density was formed as a product of a survival that
  underflows to 0 and a power that overflows, so at time 0 it read
  `0 * Inf`.
  [`hzr_phase_hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase_hazard.md)
  and `hzr_decompos()$g` returned `NaN` where the limit is 0, and in a
  multiphase fit the `NaN` took the whole hazard with it:
  `predict(type = "hazard")` at time 0 returned `NaN`, with no message,
  even for the constant phase’s share. Scoring start/stop data reaches
  this, because every first segment starts at 0. The same `0 * Inf`
  struck at times above 0 when `nu` is small or `t_half` is large (1e20
  is enough near t = 0, where `h` was `NaN` as well), and there the
  likelihood did read it. Such a point was treated as one where the
  likelihood is not defined, so a fit could be steered away from it or
  fail outright: one with an early phase at `nu = 0.01` and three events
  before t = 0.002 stopped with “no usable fit”, and now converges. The
  density is now formed on the log scale, giving the limit, 0, where the
  product was `NaN`, and the same values to rounding elsewhere. A fit
  that reached such a point can therefore change.

- `predict(se.fit = TRUE)` on a Weibull fit at time 0 gave a standard
  error of `NaN` from the same `0 * Inf`, in the shape term; it is now 0
  ([\#619](https://github.com/ehrlinger/TemporalHazard/issues/619) item
  22). The confidence limits there stay `NA`, as for any prediction with
  a cumulative hazard of 0.

- [`?hazard`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now says that `fit$fit$objective`, and the `objective` of each start,
  is the maximized log-likelihood, larger is better (or PROC HAZARD’s
  objective under `objective = "sas"`). The `reltol` entry, which
  describes the negative the optimizer minimizes, says the stored value
  has the opposite sign
  ([\#674](https://github.com/ehrlinger/TemporalHazard/issues/674)).

- A test now pins the
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  refusal of an open-code `DATA &DS;` that rewrites a PROC HAZPRED grid
  (`%LET DS=PRED; DATA &DS; ...` between the grid and the
  `PROC HAZPRED`). The refusal itself shipped in
  [\#628](https://github.com/ehrlinger/TemporalHazard/issues/628).
  Before it, the macro-named write went unrecorded and the earlier grid
  was emitted with no `$untranslated` row
  ([\#655](https://github.com/ehrlinger/TemporalHazard/issues/655)).

- `fit$fit$weak` now names a multiphase phase’s `log_mu`, `log_t_half`
  or `log_tau` when the data do not determine it: no pair of estimates
  trades off, and its own standard error exceeds 10 log units. Before,
  `weak` was `NULL`, which means “checked, identified”, on a fit whose
  Hessian was ill-conditioned and whose conserved constant phase had
  been switched off at the boundary (`log_mu` near -28, standard error
  3e4 to 1e5). The single-parameter reading
  ([\#415](https://github.com/ehrlinger/TemporalHazard/issues/415))
  named only g3 shapes. The check reads the parameter’s own standard
  error, which a change of time unit does not alter, so a covariate’s
  units cannot hide it or trigger it. Fits whose `weak` was `NULL` can
  now carry a list and raise the “weakly identified fit” warning.
  Covariate coefficients are still never named on their own, and neither
  is a log-scale name that a covariate duplicates
  ([\#673](https://github.com/ehrlinger/TemporalHazard/issues/673)).

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  reads a macro call against the definition completed before it, as SAS
  does, not the last one in the file. A macro defined twice, whose first
  body rewrites a PROC HAZPRED grid, was read against its second body,
  and the grid was emitted with no `$untranslated` row (SAS predicts at
  the rewritten grid). The reverse order no longer refuses a grid over a
  body defined after the call, and a call before any definition is read
  as a macro the file does not define, which SAS does not resolve. A
  macro defined inside another macro, including one that redefines
  itself, is now one this cannot read: SAS compiles that definition only
  when the outer macro runs, and each such job had emitted the earlier
  grid with no row. Its calls follow the rule for any unread call, and
  when the enclosing definition holds a statement this cannot read, such
  as `OPTIONS OBS=`, the call refuses the grid wherever it stands. A
  `%MACRO` inside a macro call’s argument list, such as quoted
  `%NRSTR()` text, is no longer read as a definition
  ([\#651](https://github.com/ehrlinger/TemporalHazard/issues/651)).

- **A vector-interface fit made through a wrapper that forwards
  `formula = fml` could be refit as a formula fit
  ([\#432](https://github.com/ehrlinger/TemporalHazard/issues/432),
  [\#406](https://github.com/ehrlinger/TemporalHazard/issues/406)).**
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  takes the formula route only when `formula` evaluates to a formula,
  but the stored call records `fml` whether it held one or `NULL`, so
  the refitting tools guessed the route from the call. Where `fml` was
  later bound to a formula,
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  resampled a fit given `x =` that the plain vector fit refuses, and
  reported 3 of 3 replicates with a row labelled `age` carrying `mal`’s
  coefficients, with no warning. Where `fml` stayed `NULL`,
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  stopped with a message about resolving `fml` instead of the check a
  vector fit gets, and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  refused a fit the plain vector fit resamples; it now resamples it.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now records the route it took in `spec$interface`, and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md),
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and `predict(newdata = )` read it. A fit saved before this version is
  read as before.

- The pkgdown site has a feature test matrix
  ([\#682](https://github.com/ehrlinger/TemporalHazard/issues/682)): one
  row per feature, with the tests that cover it, whether they compare it
  with SAS, the C binary or an independent oracle and how many of those
  comparisons ran, and whether any test fits it from the package’s
  default starts. It is generated by `tools/feature-matrix.R` from a
  saved run of the full suite, which refuses a run of another tree, a
  run with failures, and a test file no feature claims.

- The feature test matrix
  ([\#682](https://github.com/ehrlinger/TemporalHazard/issues/682)) now
  reads its Reference column from comparisons cited by name, so tests
  that only check a reference file is well formed are no longer counted.
  Its tests column counts only tests that ran. The generator refuses a
  run saved without provenance, a run of another commit or dependency
  set, and a run whose generated test names differ from the tree
  ([\#684](https://github.com/ehrlinger/TemporalHazard/issues/684)
  review).

- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  under the default `criterion = "score"` no longer passes over a
  candidate holding `NA` in silence
  ([\#686](https://github.com/ehrlinger/TemporalHazard/issues/686)).
  Such a candidate cannot be scored, and was declined as `non_numeric`
  with no warning from a completed run, so a weaker variable could enter
  in its place. It is now declined as `missing_values`, and the run
  warns that it was not tested.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  counts the replicates that declined one this way in its existing
  warning about declined entries, since the candidate’s selection
  frequency otherwise tracks how often its `NA` rows were drawn.

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now records SAS macro control flow that decides whether a step runs,
  where it used to report a clean translation
  ([\#687](https://github.com/ehrlinger/TemporalHazard/issues/687)). A
  `%HAZARD(`, `%HAZPRED(` or `%REPEAT(` call inside a `* ... ;` comment,
  which SAS’s macro processor runs, was dropped with the comment; it now
  gets an untranslated row. A PROC HAZARD, PROC HAZPRED or `%REPEAT`
  call inside a `%MACRO` definition, or under an open-code `%IF` or
  `%DO`, was translated as if it ran once, though SAS runs it once per
  call, or only when the condition holds; it is still translated, now
  with an untranslated row and a warning chunk above it. A compact
  spelling reads the same as a spaced one (`%THEN%DO`, `%DO%WHILE(`,
  `%ELSE%HAZARD(`, `%IF(`), here and in the HAZPRED grid’s dataset scan.
  Two jobs in the public HAZARD corpus show the first two shapes.

- Documentation corrected from the 1.3.0 release review
  ([\#688](https://github.com/ehrlinger/TemporalHazard/issues/688)). The
  getting-started vignette said one `log_mu` under Conservation of
  Events has no standard error; all three have had one since
  [\#652](https://github.com/ehrlinger/TemporalHazard/issues/652).
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`stepwise_trace()`](https://ehrlinger.github.io/TemporalHazard/reference/stepwise_trace.md)
  examples no longer pass a `control` that warns it is ignored,
  `@param fit` says which fits are accepted, and `max_steps` says it
  counts `"frozen"` rows too and is checked between iterations. The
  `uslife2023` source no longer names an internal path.

- Errors from the 1.3.0 release review
  ([\#688](https://github.com/ehrlinger/TemporalHazard/issues/688)).
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  could not step a fit whose
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) response
  deparsed to more than one line, and a screen that could drop aborted
  on a multi-level factor named in `force_in`.
  [`hzr_read_outhaz()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_read_outhaz.md)
  failed on a dataset written with `NOCOV`; it now reads, and
  `se.fit = TRUE` is what refuses. `INHAZ=OA` now finds
  `OUTHAZ=WORK.OA`.
  [`hzr_repeated_events()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_repeated_events.md)
  now refuses a negative `time` or `followup`, which used to build a
  frame without a warning. A multiphase fit without ‘numDeriv’ warns
  once, not once per start.
  [`?hzr_stepwise`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now says a refit does not inherit the base fit’s `control`.

- A fit stopped where the Hessian is not positive-definite could have
  `$fit$weak` `NULL`, which reads as examined and well identified
  ([\#688](https://github.com/ehrlinger/TemporalHazard/issues/688)). It
  is now `NA`, not examined, with the reason in `degraded_causes`. The
  fit’s warnings about the Hessian are unchanged.

- A multiphase fit no longer writes `.Random.seed` to the global
  environment. The `n_starts` offsets are computed by the package and
  are the same numbers as before, so fits under R’s default random
  number generators are unchanged. Under another
  [`RNGkind()`](https://rdrr.io/r/base/Random.html) they now match those
  default-generator fits, where they previously followed the session’s
  generator.

- The internal help for the multiphase start generator now cites
  Matsumoto and Nishimura (1998), the source of its algorithm.

- **The package’s license is now GPL (\>= 2), not MIT.**
  [`.hzr_mt_normal()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_mt_normal.md),
  the generator behind the `n_starts` offsets, derives from R’s own GPL
  code, so the package now carries that license. `inst/COPYRIGHTS` and
  `Authors@R` credit the R Core Team and the authors of the Mersenne
  Twister. No fit changes.

## TemporalHazard 1.2.17

- **[`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  ranked a multiphase `time_windows` fit by the wrong window’s
  coefficients
  ([\#629](https://github.com/ehrlinger/TemporalHazard/issues/629)).**
  For the horizon ranking it read each subject’s stored design, which
  `time_windows` had expanded at that subject’s *exit* time, so a
  subject who exited in one window was ranked with that window’s
  coefficient even when the horizon falls in another. On two 400-subject
  examples, 12 and 85 subjects landed in the wrong risk group, and
  `mean_survival` was wrong in every group, with no warning. The horizon
  design is now built at the horizon through
  [`predict()`](https://rdrr.io/r/stats/predict.html), as
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  and the single-distribution path already do. A caller’s `event_time`
  is handled the same way: the design is expanded at `event_time`
  whenever it differs from the stored times, for H(`event_time`) and, on
  a left-truncated fit, for the H(entry) subtracted from it, so the two
  use the same window. Expected events at the default `event_time`, each
  subject’s own exit time, are unchanged.

- **On a multiphase `time_windows` fit saved by 1.2.9 or earlier,
  `predict(newdata = )` and
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  could swap a phase formula’s own covariates for the global ones
  ([\#658](https://github.com/ehrlinger/TemporalHazard/issues/658)).**
  Such a fit has no record of which phases took the global design, so it
  was read from the stored design’s column names. A phase formula can
  use columns named like the window-expanded global ones (`x1_w1`,
  `x1_w2`) that hold other covariates, and that phase was read as
  inheriting. `predict(newdata = )` was then off by up to 77% relative
  in one example, and
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)’s
  curve moved, with no warning. A phase is now read as inheriting only
  when its stored design equals the global design, expanded at the
  stored times, in values as well as names. Fits saved with the record,
  and every fit made by a current version, are unchanged.

- **[`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  miscounted expected events when a caller’s `event_time` disagreed with
  a row’s `time_lower`
  ([\#656](https://github.com/ehrlinger/TemporalHazard/issues/656)).**
  Both cases were silent. An `event_time` at or below a left-truncated
  row’s entry dropped the entry correction, H(entry), so the row counted
  H(event_time) expected events where none are defined; that is now an
  error naming the first such row. And a row with `time_lower` equal to
  its stored time, which the likelihood reads as having no entry, was
  read as truncated once `event_time` was later than that time, losing
  H(time). Truncation is now decided as the likelihood decides it:
  status 0 or 1 with `0 < time_lower < time` at the stored time. Calls
  that leave `event_time` at its default, and
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md),
  are unchanged.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  pooled replicates with no finite maximum
  ([\#654](https://github.com/ehrlinger/TemporalHazard/issues/654)).** A
  resample with separation, such as no events at one level of a factor,
  has a likelihood that keeps rising as a coefficient, the intercept or
  a phase’s `log_mu` runs to infinity. The refit stops where the slope
  falls below the optimizer’s tolerance and reports convergence with a
  small gradient, so it passed every check and its estimate was pooled.
  In one example 12 of 40 replicates ran out to between -7 and -15
  against -1.4 on the full data, and the coefficient’s bootstrap sd was
  5.0 where the other 28 give 0.51, with no warning. Each replicate is
  now tested by stepping further out from its estimate: along each
  coefficient, and along the direction its standard errors, or failing
  those its Hessian, say is flattest, which is the one a separation
  along a combination of parameters takes. When the log-likelihood does
  not fall, the replicate fails with the reason
  `"likelihood flat or still rising (no unique finite maximum)"`, it
  leaves the summary, and a warning gives the count. A replicate whose
  design is rank-deficient, such as a factor level absent from the
  resample or a column that is an exact combination of others, is
  dropped the same way: its estimates are not determined by the data.
  The fit being bootstrapped is tested the same way first, and warned
  about if it fails, as a multiphase phase with covariates but few
  events of its own can. The step is sized on the whole linear
  predictor, intercept included, and the tolerance scales with the mean
  weight, so a covariate far from zero or very small weights do not make
  a genuine maximum read as flat. The warning also says what the summary
  is now conditional on: only the resamples in which the model is
  identified, which understates the uncertainty and moves the other
  parameters’ intervals too. On `avc` with a constant phase carrying
  `mal`, 17 of 30 replicates were dropped and the `constant.mal`
  interval narrowed from about \[-19, 12\] to \[-0.1, 1.8\]. When 20% or
  more of the replicates are dropped, the warning says to treat the
  summary as unreliable.

- **A Conservation of Events fit could report wrong standard errors when
  its full-information variance could not be computed
  ([\#652](https://github.com/ehrlinger/TemporalHazard/issues/652)).**
  The variance from the search holds the conserved phase’s `log_mu`
  fixed, so it treats that parameter as known, and it was taken at the
  starting value of `log_mu` rather than the solved one. When the
  full-information Hessian could not be computed or inverted, the fit
  fell back to that variance and reported a standard error for every
  other parameter, while the warning named only the conserved `log_mu`.
  On `avc` with two phases, one standard error was 0.17 of its
  full-information value and another 1.3 times it. Such a fit now
  reports no standard errors, warns that none are reported, and records
  why in `degraded_causes`;
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) returns `NA`. The
  estimates are unchanged. The conserved `log_mu` is also now counted as
  estimated, as it is when the recompute succeeds, so the fit’s AIC no
  longer comes out 2 lower than the same fit’s with a successful
  recompute.

- **Behaviour change: `hzr_bootstrap(seed = )` now sets the session’s
  random number stream, as
  [`set.seed()`](https://rdrr.io/r/base/Random.html) does, and no longer
  restores it on exit
  ([\#653](https://github.com/ehrlinger/TemporalHazard/issues/653)).**
  Restoring the caller’s stream
  ([\#611](https://github.com/ehrlinger/TemporalHazard/issues/611))
  meant writing `.Random.seed` into the global environment, which CRAN
  policy does not allow. The replicates for a given seed are unchanged.
  What changes is the stream after the call: it continues from where the
  bootstrap’s draws left it, so a script that seeded once at the top and
  draws after a seeded bootstrap now gets different numbers from those
  draws. Save `.Random.seed` before the call and restore it after, or
  use
  [`withr::with_preserve_seed()`](https://withr.r-lib.org/reference/with_seed.html),
  to keep your own stream. `withr` moves from Imports to Suggests.

- **A `.` inside a function call in a formula was dropped without a
  word.** [`terms()`](https://rdrr.io/r/stats/terms.html) writes out `.`
  only where it is a term of its own, so
  `Surv(time, status) ~ log(abs(.))` reached the design as `~ 1` and the
  model was fitted with no covariates. The same held for a phase’s
  `hzr_phase(formula = )`. Beside a bare `.`, as in `~ . + log(.)`,
  [`terms()`](https://rdrr.io/r/stats/terms.html) substituted the sum of
  the columns, giving one covariate `log(x1 + x2)`.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now stops on `.` anywhere but as a term of the formula operators,
  naming the term, as [`lm()`](https://rdrr.io/r/stats/lm.html) stops on
  these formulas. `~ .`, `~ . - age`, `~ (.)^2` and `~ .:age` are
  unchanged.

- **A formula helper that reads an outside vector by position is now
  refused when rows at time 0 are dropped
  ([\#590](https://github.com/ehrlinger/TemporalHazard/issues/590)).**
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  drops a row at time 0 before fitting, and builds the design on the
  rows that remain. A helper such as `function(a) a + g[seq_along(a)]`,
  with `g` aligned to every row given, then paired the remaining rows
  with the first values of `g`, with no warning. In one example all 48
  of 48 rows were paired with the wrong value; in another, an
  alternating treatment arm read this way fitted its coefficient with
  the sign reversed. The existing check reads only the variables the
  formula names, so it could not see `g` inside the function.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now also evaluates the formula’s variables on every row in order and
  again with the remaining rows first, as the fit sees them, and refuses
  a variable that then gives a remaining row a value other than its own,
  naming it. Terms computed from the rows as a set, such as
  [`scale()`](https://rdrr.io/r/base/scale.html),
  [`poly()`](https://rdrr.io/r/stats/poly.html), `ns()` and factors,
  pass and still use the remaining rows. A term that depends on the
  order of the rows, such as `cumsum(age)`, or is random, such as
  `jitter(age)`, is now refused when rows other than the last are
  dropped, where it was fitted before. A helper that depends on how many
  rows it is given, such as `tail(g, length(a))` or
  `a * mean(g[seq_along(a)])`, is not caught. Put such a vector in
  `data`, where it is dropped with its rows.

- **`hzr_bootstrap(id =)` resamples patients, not rows
  ([\#667](https://github.com/ehrlinger/TemporalHazard/issues/667)).**
  Data with several rows per patient, such as time-varying covariates in
  counting-process form (`Surv(start, stop, event)` or `time_lower =`),
  were resampled row by row, so a replicate could hold some of a
  patient’s segments and not others, or one of them twice. `id` names
  the patient, as a column of `data` or a vector with one value per row;
  each replicate then draws patients with replacement and keeps every
  row of each one drawn, and `fraction` counts patients. This is SAS
  `%HAZBOOT` with `_TVC=1, _IDVAR=`. The default, `id = NULL`, resamples
  rows as before, and the same `seed` gives the same replicates as
  before. A fit with entry times and no `id` now draws a warning that
  its rows may not be patients.

## TemporalHazard 1.2.16

- The SAS-parity data resolvers no longer fall back to a hard-coded
  study path; set `HAZARD_MAZE_DATASETS` and `HAZARD_ACHALASIA_DIR`
  (once, in `~/.Renviron`) to run the volume-gated parity tests and
  `tools/release-suite.R`. The repository is public, and a study’s
  folder name says which study it is.

## TemporalHazard 1.2.15

### Bug fixes

- **A multiphase fit no longer selects a start that ran away to an
  underflow
  ([\#600](https://github.com/ehrlinger/TemporalHazard/issues/600)).**
  For an early phase with `m = 0` and `nu < 0`,
  [`hzr_decompos()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)
  computed the CDF as `1 - exp(-x)`, which rounds to exactly 0 once `x`
  is below about `1e-16`, while the density, formed directly, stayed
  positive. Where that happened the cumulative hazard vanished and the
  hazard did not, so the likelihood had a false peak that rose without
  bound in `mu`. On the `avc` data, the `m`-fixed model started from
  `t_half = 0.5`, `nu = 1`, `mu = 1` with the default five starts
  climbed it to `log(mu)` 130 and a log-likelihood of +6380.86, and
  returned that start as the fit with `converged = TRUE`; three of the
  other four reach -214.875. The CDF is now `-expm1(-x)`, as the
  `m > 0, nu < 0` branch already had it, and the same call returns
  -214.875. The two forms round differently everywhere, not only near 0,
  so other fits with an `m = 0, nu < 0` phase can change in their last
  digits (by about `1e-15` relative); fits without one are unchanged.

### Tests

- Two tests now pin the speed-up from 1.2.14’s CoE gradient cache
  ([\#631](https://github.com/ehrlinger/TemporalHazard/issues/631)). One
  counts the per-phase work and checks that a call matching the cache
  key does none, and that changing any one of `theta`, the times or the
  entry times alone forces it. The other runs a real CoE fit and checks
  that the second gradient evaluation at each point reuses the first’s
  cache and does no work. The existing test compared gradients, which a
  recomputed value matches too, so it passed with caching switched off,
  with `theta`, the times or the entry times dropped from the key, and
  with the CoE wrapper handing its second evaluation a fresh cache. The
  new tests fail on each of those.

## TemporalHazard 1.2.14

### Performance

This release removes the slowdown 1.2.13 recorded as a known limitation
([\#631](https://github.com/ehrlinger/TemporalHazard/issues/631)). Every
estimate, standard error, prediction and bootstrap replicate is
bit-identical to 1.2.13’s; only the time to compute them changes. The
package’s own `R CMD check --as-cran` now takes about 400 seconds, where
1.2.13’s took about 730.

- **Multiphase fits are about twice as fast again
  ([\#631](https://github.com/ehrlinger/TemporalHazard/issues/631)).**
  Since [\#578](https://github.com/ehrlinger/TemporalHazard/issues/578),
  each evaluation of a phase formed `log(1 - G)` and the hazard on the
  log scale, which only a `"hazard"` phase reads, and formed some of it
  four times over. A `"cdf"` phase now skips that work, and a `"hazard"`
  phase with `m` and `nu` both positive forms each piece once. On the
  `cabgkul` data a fixed-shape three-phase fit takes 1.0 seconds against
  1.75, and a 5-replicate bootstrap of it 3.4 seconds against 8.1.

- **Fits under Conservation of Events are a further 20 to 25% faster
  ([\#631](https://github.com/ehrlinger/TemporalHazard/issues/631)).**
  The gradient under CoE evaluates the score twice at each point
  ([\#565](https://github.com/ehrlinger/TemporalHazard/issues/565)), and
  the second evaluation now reuses the first’s per-phase quantities
  instead of recomputing them.
  [`hzr_log1pexp()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_log1pexp.md)
  forms each branch only where it is taken, where it used
  [`ifelse()`](https://rdrr.io/r/base/ifelse.html), which formed both
  over every element; its values, attributes and `NA`s are unchanged for
  every input.

### Tests

- The repeated-events parity test of the cardioversion job now expects
  the `$untranslated` row for its `PROC HAZPRED`, which stands inside a
  `%MACRO` definition and has been refused since
  [\#625](https://github.com/ehrlinger/TemporalHazard/issues/625). Its
  two fits had failed since that change. The test needs the study
  datasets, which no CI runner has, so the failure was not reported. The
  package’s behaviour is unchanged.

## TemporalHazard 1.2.13

### Breaking changes

- **`hzr_bootstrap(seed = )` no longer resets your random number stream
  ([\#611](https://github.com/ehrlinger/TemporalHazard/issues/611)).**
  It seeded the global generator with
  [`set.seed()`](https://rdrr.io/r/base/Random.html) and left it there,
  so a script that called
  [`set.seed()`](https://rdrr.io/r/base/Random.html) once at the top
  lost that seed at its first seeded bootstrap, and every draw after it
  followed from the bootstrap’s seed instead. The seed now holds for the
  call only, through
  [`withr::local_seed()`](https://withr.r-lib.org/reference/with_seed.html),
  and your stream is restored when the call returns or fails. **A draw
  after `hzr_bootstrap(seed = k)` no longer follows from `k`**: a script
  that relied on that must call `set.seed(k)` itself. The replicates for
  a given `seed` are unchanged, and equal those of `set.seed(k)`
  followed by `seed = NULL`. `seed` must now be `NULL` or a single whole
  number: `1.7`, `c(1, 2)` and `TRUE` used to act silently as
  `seed = 1`, and `NA` failed with a message that did not name `seed`.
  `withr` moves from `Suggests` to `Imports`; it depends only on base R.
  This restores the 1.0.2 behaviour, which 1.0.3 removed.

- **Estimates and selections from earlier versions may change when
  refitted.** Several fixes change what a fit or a screen returns, not
  only what it reports: multiphase fits under Conservation of Events,
  which could stop short of the maximum
  ([\#565](https://github.com/ehrlinger/TemporalHazard/issues/565));
  fits with a `"hazard"` phase far past saturation
  ([\#578](https://github.com/ehrlinger/TemporalHazard/issues/578));
  multiphase fits whose search passed a very small `t_half`
  ([\#574](https://github.com/ehrlinger/TemporalHazard/issues/574));
  multiphase stepwise selections and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  select-mode frequencies, whose candidate refits never started from the
  current model
  ([\#551](https://github.com/ehrlinger/TemporalHazard/issues/551));
  score-criterion selections at a step whose information cannot be
  formed, which now refit and test their candidates instead of stopping
  ([\#570](https://github.com/ehrlinger/TemporalHazard/issues/570));
  Wald selections, which no longer enter a candidate whose refit ended
  below the base
  ([\#538](https://github.com/ehrlinger/TemporalHazard/issues/538)); and
  multiphase AIC selections over a candidate with missing values
  ([\#488](https://github.com/ehrlinger/TemporalHazard/issues/488)).
  Refit models and rerun screens from earlier versions; the entries
  under Bug fixes give the details.

- **Some calls that returned a value now stop, or return something
  different.**

  - [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
    refuses a `control$maxit` below 1 or not a number (`"200"` was
    accepted)
    ([\#541](https://github.com/ehrlinger/TemporalHazard/issues/541)),
    and
    [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md),
    [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
    and [`predict()`](https://rdrr.io/r/stats/predict.html) refuse a
    Weibull `mu` or `nu` too small to hold as a normal double, such as
    `1e-310`, which 1.2.12 fitted and evaluated
    ([\#566](https://github.com/ehrlinger/TemporalHazard/issues/566)).
  - `summary()$log_lik` is `NA` for an `objective = "sas"` fit that read
    an interval-censored row, whose objective is not a log-likelihood
    ([\#544](https://github.com/ehrlinger/TemporalHazard/issues/544)).
  - [`hzr_decompos()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)
    returns a fourth element, `log_surv`
    ([\#578](https://github.com/ehrlinger/TemporalHazard/issues/578)).
  - [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
    refuses a `data` whose rows are not the fit’s rows in the fit’s
    order
    ([\#487](https://github.com/ehrlinger/TemporalHazard/issues/487),
    [\#515](https://github.com/ehrlinger/TemporalHazard/issues/515)),
    and any `data` with a duplicated column name, whether or not that
    column is in the scope
    ([\#515](https://github.com/ehrlinger/TemporalHazard/issues/515)).
  - [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
    refuses a base model that did not converge under
    `criterion = "aic"`, and under `"wald"` with
    `direction = "backward"` or `"both"`; select-mode
    [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
    refuses such a base up front, and fails a replicate whose base refit
    did not converge
    ([\#627](https://github.com/ehrlinger/TemporalHazard/issues/627)).
  - [`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
    refuses a multiphase fit whose design dropped rows, as
    [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
    already did
    ([\#627](https://github.com/ehrlinger/TemporalHazard/issues/627)).

- **Some returned objects have new elements, and one moves others.** A
  Weibull fit’s `fit$fit` gains `log_scale` before `vcov`, so `vcov`,
  `rcond`, `pd`, `counts`, `message`, `rel_gradient`,
  `rel_gradient_reason` and `polish_code` move position: read them by
  name
  ([\#566](https://github.com/ehrlinger/TemporalHazard/issues/566)).
  [`hzr_decompos()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)
  returns `log_surv`
  ([\#578](https://github.com/ehrlinger/TemporalHazard/issues/578)); a
  stepwise result’s `$steps`, and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) of it,
  gain `n_rows`
  ([\#519](https://github.com/ehrlinger/TemporalHazard/issues/519));
  `attr(hzr_gof(), "summary")` gains `n_tallied`
  ([\#492](https://github.com/ehrlinger/TemporalHazard/issues/492));
  [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
  returns `$objective`, and
  [`summary()`](https://rdrr.io/r/base/summary.html) gains `objective`
  and `objective_value`
  ([\#544](https://github.com/ehrlinger/TemporalHazard/issues/544),
  [\#556](https://github.com/ehrlinger/TemporalHazard/issues/556)).

### Bug fixes

- **Standard errors computed numerically could be far too small, with no
  warning, when a covariate was far from zero
  ([\#598](https://github.com/ehrlinger/TemporalHazard/issues/598)).**
  Fits with left- or interval-censored rows, which have no analytic
  Hessian, take theirs from
  [`numDeriv::hessian()`](https://rdrr.io/pkg/numDeriv/man/hessian.html),
  as does the score criterion of
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md).
  Its default step is a tenth of each parameter’s size, and an intercept
  that absorbs a covariate’s offset is large, so the step spanned many
  standard errors. With the covariate offset by 100, a fit reached the
  same log-likelihood as the centred fit and reported SE(beta) at 0.035
  (Weibull), 0.047 (exponential), 0.073 (log-logistic) and 0.52
  (lognormal) of the centred fit’s; at an offset of 1000, an exponential
  SE was 1e-28 of it, a Weibull fit had no covariance, and a lognormal
  fit’s standard errors were `NA`.

  - The step is now set from the curvature: 0.1 standard error along
    each direction of the Hessian, refined twice, with each direction’s
    step capped at `numDeriv`’s own first step in every parameter. The
    same fits now agree with the centred fit’s standard errors at
    offsets of 100 and 1000.
  - A Hessian that is not positive definite is still reported as found.
  - The remaining limit is double precision: at an offset of 1e4 the
    exact Hessian’s reciprocal condition number is about 1e-16, so no
    Hessian on that scale can be inverted reliably. Centring the
    covariates avoids it.

- **A single-distribution fit (exponential, Weibull, lognormal or
  loglogistic) could stop at a false maximum, far below the best
  log-likelihood, and report `converged = TRUE` with no warning
  ([\#531](https://github.com/ehrlinger/TemporalHazard/issues/531)).**
  On the `avc` data an exponential fit with `~ age + mal` from an
  ordinary start stopped at a log-likelihood of -80896.5 against a best
  of -394.8.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now warns, with class `"hzr_possible_false_maximum"`, when such a fit
  reports convergence with a relative gradient above 1e-3 and the
  continuation did not stop on its iteration limit or an unbounded
  direction ([`nlm()`](https://rdrr.io/r/stats/nlm.html) codes 4 and 5,
  which already warn). The warning says the fit may not be a maximum,
  names the relative gradient and suggests other starting values, or
  centring or rescaling the covariates. `converged` is not changed, and
  nothing is refused.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md),
  whose replicates run with their warnings suppressed, counts the
  replicates in which any fit meets the same rule (the base refit and
  every stepwise refit, not only the final fit) and warns once; their
  estimates are still pooled. The threshold sits above every good fit in
  the test suite (the worst at 6.8e-4) and below the false maxima found,
  but it does not separate every case. A good fit on badly scaled
  covariates (one multiplied by 1e4 or more) can exceed it, with a
  relative gradient of 1e-3 to 5e-3 and a log-likelihood up to 0.02
  short; there another start does not help, and centring or rescaling
  does. And a stuck fit can fall below it: an intercept-only Weibull on
  times near 1e-170, started at a shape of 1.5, stops there against 1.72
  with a relative gradient of about 5e-4 and raises nothing. The absence
  of the warning is not a guarantee. Multiphase fits are not flagged.

- **`predict(se.fit = TRUE)` could return wrong standard errors,
  including exactly 0, with no warning, when the fit’s covariance was
  incomplete or not positive definite
  ([\#586](https://github.com/ehrlinger/TemporalHazard/issues/586)).**

  - When inverting the Hessian finds a variance that is not positive,
    the fit stores it as `NA`, the same mark a fixed parameter carries.
    [`predict()`](https://rdrr.io/r/stats/predict.html) dropped such a
    parameter as if it were known. On a Weibull fit with `mu`’s variance
    masked, survival standard errors of 0.0175, 0.0345 and 0.0392 came
    back as 0.0221, 0.0221 and 0.0524. An `NA` variance now counts as
    fixed only where the fit’s `fixed_mask` says so. Otherwise, a
    prediction that uses the parameter returns `NA` standard errors and
    limits, with a warning naming it.
  - A covariance with a positive diagonal can still be indefinite, which
    happens when the Hessian was not at a proper maximum. A negative
    quadratic form was then clamped to an `se.fit` of 0 with a
    zero-width interval, and a positive one was reported although it is
    not a variance. The covariance of the parameters a prediction uses
    is now checked for positive definiteness, and an infinite covariance
    among them is refused.
  - Parameters the prediction does not use, by its form, are left out of
    that check and of the sandwich. An infinite covariance between two
    of them no longer turns `se.fit` into `NaN`
    ([\#587](https://github.com/ehrlinger/TemporalHazard/issues/587)).
  - When Conservation of Events could not recompute the conserved
    phase’s variance,
    [`predict()`](https://rdrr.io/r/stats/predict.html) keeps its
    standard errors but now warns that they leave that variance out and
    may be understated.

- **After rows at time 0 are dropped, messages are clearer
  ([\#484](https://github.com/ehrlinger/TemporalHazard/issues/484)).**

  - Row numbers in later error messages refer to the rows as given, not
    to their positions among the rows that remain: an `NA` status on row
    10 is reported as row 10, where it used to be reported as row 9.
  - A warning raised by a term of the formula, such as one a function in
    it raises, was shown twice, because the formula is evaluated again
    on the rows that remain. Only a warning that evaluation raises anew
    is shown now.
  - [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
    given `data` with exactly the fit’s rows plus the ones it dropped,
    which it could not confirm as the fit’s data, now warns once that
    those rows were dropped and should be dropped from `data`. Before,
    it reported only a mismatched row count.
  - [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)’s
    note that it could not check the row order of `data` said, for a
    formula fit given `data` of another length, that the stored data
    frame “has 116 rows, not the fit’s 116”. It now compares `data` with
    the stored data frame, as the check does.

- **Multiphase fits under Conservation of Events could stop short of the
  maximum and report `converged = TRUE`
  ([\#565](https://github.com/ehrlinger/TemporalHazard/issues/565)).
  Multiphase estimates from earlier versions, fitted with
  `conserve = TRUE` (the default), may be wrong.** Under Conservation of
  Events one phase’s scale is re-solved from the other parameters at
  every step. The optimizer was given the score at that solved scale
  without the term for how the scale moves with the other parameters, so
  it followed a direction that was not the gradient of the
  log-likelihood it was maximizing. On the `avc` data, a two-phase model
  with six covariates stopped at a log-likelihood of -184.462 where SAS
  reaches -182.659. The optimizer now receives the full gradient, and
  that fit reaches -182.659 from the default start. Refit any multiphase
  model fitted with Conservation of Events; `conserve = FALSE` fits are
  not affected. On that fit the relative-gradient test recorded in
  `fit$fit$rel_gradient` had failed (0.311 against a limit of about
  6e-6), with no warning. A fit can now run towards the point where the
  conserved phase leaves the model, where before it stopped well short,
  and it can still stop beside that point with the gradient test not
  met. When the conserved phase’s share of the cumulative hazard falls
  below `control$phase_share_tol`, the identifiability warning reports
  the phase as it did, and the fit also carries a `"coe_phase_vanished"`
  record in `fit$fit$boundary`, with that share. The record raises no
  second warning.

- **In a two-way
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  screen, a variable frozen by `max_move` is now frozen in the state it
  ends the iteration in
  ([\#580](https://github.com/ehrlinger/TemporalHazard/issues/580)).** A
  variable that reached `max_move` by entering was frozen at once, but
  the iteration’s protected variables had been fixed before its forward
  step, so the backward step that followed could still drop it: the
  trace read `FROZEN` then `DROP`, and `$scope$frozen` named a variable
  the final model did not contain, with no warning. It happened whenever
  the freeze fell on an entry, which for a variable that enters and is
  dropped every iteration is every even `max_move`, the default 4
  included. The freeze now takes effect at the end of the iteration, so
  such a variable is frozen out and `$scope$frozen` agrees with the
  final model. The final model is unchanged. The “Known limitation (the
  frozen set)” section of
  [`?hzr_stepwise`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  is replaced by one describing the rule. PROC HAZARD’s MOVE rule
  differs again (outside `NOSTEPWISE` it counts only exits, so it
  freezes a variable only as it leaves the model); that is recorded, not
  adopted.

- **`hzr_stepwise(criterion = "score")` now refits and Wald-tests two
  more kinds of candidate it could not score
  ([\#570](https://github.com/ehrlinger/TemporalHazard/issues/570)).**
  The score criterion refits a candidate whose score test breaks down
  and tests it by Wald, but only for two reasons. Two others were
  declined untested: `nuisance_singular`, where the current model’s
  information matrix cannot be formed or inverted, and
  `information_nonpositive`, where the candidate’s own observed
  information at zero is not positive. Neither says the candidate is
  unusable, and a refit tests it. The first is a fault of the score test
  at the current fit and applies to every candidate at that step, so the
  screen stopped having tested nothing; with the second, a weaker
  variable could enter in the untested one’s place. It is reached by
  ordinary fits. On `avc` with a Weibull base and the scope
  `~ age + mal + com_iv`, the score screen entered `com_iv` and then
  stopped, where `criterion = "wald"` enters `com_iv`, `mal` and `age`:
  with `com_iv` in the model, the numeric information the score test
  needs could not be formed, though the fit itself was sound. The score
  screen now reaches the Wald selection, with four refits to Wald’s six.
  In
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  select mode on the same base (five replicates, scope `~ age + mal`),
  four replicates stopped untested and `age` and `mal` were selected in
  one and three; none stops now, and both are selected in all five.
  `$criteria$n_wald_fallbacks` counts these refits as before. A step
  whose information cannot be formed now refits every candidate it would
  have scored, which is what `criterion = "wald"` does at every step. A
  candidate that is constant, non-numeric or not a single column is
  still declined without a refit. The warning for a candidate tested by
  neither criterion now covers every reason that is refitted, in
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and in
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md).

- **A fit whose covariance mostly failed is no longer reported as
  examined for a weakly identified direction
  ([\#570](https://github.com/ehrlinger/TemporalHazard/issues/570)).**
  `fit$fit$weak` is `NULL` when the check ran and found no ridge, and
  `NA` when it could not run. When an ill-conditioned fit had a finite
  variance for fewer than two of its parameters, there was nothing to
  examine, yet `weak` was `NULL` and `weak_direction_check` was missing
  from `fit$degraded`. It is now `NA`, with the cause recorded.

- **The multiphase score was wrong for an early or late phase with a
  very small `t_half`
  ([\#574](https://github.com/ehrlinger/TemporalHazard/issues/574)).
  Fits whose search passed through such a point may have been steered
  wrongly.** The derivative with respect to `log_t_half` is taken by
  finite differences, and the step had a fixed lower limit. Below
  `t_half = 1e-4` the step no longer shrank with `t_half`, and below
  about `6e-10` it was larger than `t_half` itself. At
  `log_t_half = -23.28` with `nu = 0.2931` and `m = 120`, the derivative
  came back at 0.27 of its value. The error was under 1e-5 for `t_half`
  down to about `1e-7` (`log_t_half = -16`), 0.05% at `log_t_half = -18`
  and 3% at `-20`. The derivative is now differenced in `log_t_half`
  itself, so the step keeps its proportion to `t_half`. Estimates with a
  fitted `t_half` of `1e-4` or more are unaffected beyond the
  optimizer’s own tolerance. A `t_half` too small to step at all (below
  about `3e-321`) now gives `NaN` for this derivative, where it gave a
  number. A `"hazard"` phase far past saturation was still wrong after
  this fix, because its value was; that is
  [\#578](https://github.com/ehrlinger/TemporalHazard/issues/578),
  below.

- **A `"hazard"` phase far past saturation had the wrong cumulative
  hazard and hazard
  ([\#578](https://github.com/ehrlinger/TemporalHazard/issues/578)).
  Fits with such a phase from earlier versions may be wrong.** The
  phase’s cumulative hazard, `-log(1 - G(t))`, was formed from `1 - G`.
  As `G` neared 1 that lost its digits, and once `G` rounded to 1 it was
  clamped: the cumulative hazard came back as 708.396 (the log of the
  smallest double) and the hazard, `g / (1 - G)`, near `1e290`, where
  both are of order 1 to 100. At `nu = 1`, `m = 1`, `t_half = exp(-40)`
  and `t = 1` the cumulative hazard is 40 and the hazard 1. The
  derivative with respect to `log_t_half` was noisy from about
  `t_half = exp(-30)` and exactly 0 from `exp(-34)` at that shape.
  [`hzr_decompos()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)
  now returns a fourth element, `log_surv`, equal to `log(1 - G(t))` but
  computed from each case’s own log-scale terms, and the `"hazard"`
  phase’s cumulative hazard and hazard are formed from it. Where `1 - G`
  can be formed, the values agree with the old ones to rounding. `G`,
  `g` and `h` keep their names and meaning. The hazard `h` of any phase
  type is also formed without a cancellation that lost it for a `nu`
  very close to 0 (at `nu = -1e-18`, `t = 2`, `t_half = 1`, `m = 1` it
  was 0 or 1 where it is about 5e17); fitted values of `nu` near `1e-16`
  occur. For `nu = 0` and `m` below about -52, `G` was 0 at every time,
  including `t_half` where it is 1/2, because `1 - 2^m` rounded to 1; it
  is now computed without that rounding.

  The clamp could also create an optimum. The hazard near `1e290` added
  about 668 to the log-likelihood per event, and a fit could converge on
  that: one fit in this package’s tests reported a log-likelihood of
  +60479 with 120 events, with its hazard phase below the first observed
  time, and was the one fit here that the `unbounded_phase` record
  ([\#444](https://github.com/ehrlinger/TemporalHazard/issues/444))
  caught. It now ends inside its data at an ordinary log-likelihood. A
  multiphase fit with a `"hazard"` phase that reported a positive or
  implausibly large log-likelihood in an earlier version should be
  refitted. The `unbounded_phase` record now reports the phase’s
  remaining mass, `1 - G(t_min)`, from `log_surv`, so a small mass is no
  longer printed as 0; where the mass itself underflows, its log is
  printed. Its third sentence no longer states that the objective is
  unbounded above.

- **A Wald stepwise entry no longer tests a refit that ended below the
  current model
  ([\#538](https://github.com/ehrlinger/TemporalHazard/issues/538)).**
  The AIC fix below
  ([\#490](https://github.com/ehrlinger/TemporalHazard/issues/490)) left
  two paths open. Under `criterion = "wald"`, and in the Wald test that
  `criterion = "score"` falls back on, such a refit still got a Wald
  p-value, from a fit that did not converge. At a strict `slentry` it
  was rejected as if tested, with every counter at 0. On `avc`, `opmos`
  in the constant phase refit 11.2 log-likelihood units below its base,
  got p = 0.069, and at `slentry = 0.05` was rejected with no warning.
  The default `slentry = 0.30` entered it, and the existing check on an
  entered model warned. Such a candidate is now refused under the reason
  `loglik_below_base`, as under AIC, and
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  warns that it declined it without testing it. It is not listed in
  `$criteria$wald_untested_entries`, which is for entries with no
  variance.

- **[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now refuses a `control$maxit` below 1
  ([\#541](https://github.com/ehrlinger/TemporalHazard/issues/541)).**
  It was accepted without a word, and what happened depended on the
  model. A Weibull fit or a single-phase multiphase fit returned its
  starting values with `converged = TRUE`: on the `avc` data a Weibull
  fit with `maxit = 0` reported a log-likelihood of -1425.16 as
  converged, where the fit reaches -223.55. A multiphase fit with a
  `cdf` and a `constant` phase ignored the limit and optimised anyway.
  `control$maxit` must now be a single finite number of at least 1 (a
  fraction is truncated, as PROC HAZARD truncates `MAXITER`), and
  anything else stops
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md),
  whether or not it fits, with a pointer to
  [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
  for an evaluation at given values.
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  checks it once, before any refit.

- **[`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and the
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  trace no longer call an `objective = "sas"` fit’s objective a
  log-likelihood
  ([\#544](https://github.com/ehrlinger/TemporalHazard/issues/544),
  [\#556](https://github.com/ehrlinger/TemporalHazard/issues/556)).**
  Where the fit reads an interval-censored row (one of positive weight,
  not dropped by a phase design), the objective an `objective = "sas"`
  fit reaches is PROC HAZARD’s interval-mean-hazard objective, not a
  log-likelihood. [`print()`](https://rdrr.io/r/base/print.html) showed
  it as `log-lik:`, [`summary()`](https://rdrr.io/r/base/summary.html)
  returned it as `log_lik`, and the stepwise trace’s final line as
  `logLik = ...`, so a reader comparing it with another model’s
  log-likelihood, or taking an LR or AIC from it, got a finite and
  plausible wrong number. On one fit the printed `log-lik:` was -160.02,
  where the log-likelihood at the same estimates is -118.94. Such a fit
  now prints `SAS objective:`, and
  [`summary()`](https://rdrr.io/r/base/summary.html)’s `log_lik` is
  `NA`, with the value in the new `objective_value` and its kind in
  `objective`. The stepwise trace reads
  `SAS objective = ..., AIC from it = ...`, and a screen with
  `criterion = "aic"` warns (class `hzr_stepwise_sas_objective`) that
  each entry is decided on `-2 * (SAS objective) + 2k`, which is not an
  AIC, and each removal on a Wald statistic from the SAS objective’s
  curvature. Without interval-censored rows the two objectives agree,
  and nothing changes. The new
  [`summary()`](https://rdrr.io/r/base/summary.html) fields come last,
  so no existing element moves.
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) and
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) have no method for a
  `hazard` fit and still stop.

- **A Weibull fit whose scale cannot be represented now says so, and is
  read through `log(mu)`
  ([\#566](https://github.com/ehrlinger/TemporalHazard/issues/566)).**
  The Weibull scale `mu` is the baseline at `x = 0`, so with a covariate
  far from zero, such as a calendar year, it can leave the range a
  number can hold at a sound fit. It was then reported as `Inf`, as 0,
  or as a value so small that most of its digits were lost. With `Inf`,
  [`predict()`](https://rdrr.io/r/stats/predict.html) returned survival
  0 and cumulative hazard `Inf` with no warning, where the same model
  with the covariate centered gave 0.217, and
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  reported an expected count of `Inf`.

  - [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
    now warns, with class `"hzr_unrepresentable_scale"`, and says to
    centre or rescale the covariates to report `mu` itself. The fit
    still reports `converged = TRUE`: it is sound, and only its scale
    cannot be reported.
  - The fit keeps `log(mu)`, which always holds a number, with its
    standard error. [`predict()`](https://rdrr.io/r/stats/predict.html),
    and through it
    [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
    and
    [`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md),
    read it, and agree with the centered fit of the same model.
    [`summary()`](https://rdrr.io/r/base/summary.html) shows it as a
    `log(mu)` row under `mu`.
    [`coef()`](https://rdrr.io/r/stats/coef.html) shows `mu` as it is,
    and [`vcov()`](https://rdrr.io/r/stats/vcov.html) gives `NA` for its
    row and column, with the reason in the fit’s `degraded_causes`.
  - [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
    and [`predict()`](https://rdrr.io/r/stats/predict.html) refuse a
    `theta` given with such a `mu`, which carries no `log(mu)` to read.
    They already refused a `mu` of 0 or `Inf`; a subnormal `mu` (one too
    small to hold as a normal double, such as `1e-310`) was evaluated,
    and is now refused too. This includes an intercept-only fit, whose
    parameters [`predict()`](https://rdrr.io/r/stats/predict.html) did
    not check before.
  - [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
    warns with the number of replicates whose `mu` cannot be
    represented; the summary of `mu` is not usable there.
  - A finite `mu` whose product with a large time overflowed gave a
    cumulative hazard of `Inf` from
    [`predict()`](https://rdrr.io/r/stats/predict.html).
    [`predict()`](https://rdrr.io/r/stats/predict.html) now computes it
    on the log scale.
  - Where `mu` is finite but its variance overflows or underflows,
    `predict(se.fit = TRUE)` returned a wrong standard error: 187 times
    too large in one case measured, 75% too large in another. It now
    reads the variance of `log(mu)`, an ordinary number, and agrees with
    the centered fit.
    [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
    warns about such a fit too, with the same class, and
    [`vcov()`](https://rdrr.io/r/stats/vcov.html) gives `NA` for `mu`,
    because its variance there is `Inf`, 0 or too small.
  - The same screen applies to any parameter’s variance, and a negative
    variance is now named as one: `predict(se.fit = TRUE)` had reported
    a standard error of 0 for it. Under `decompose = TRUE` each phase is
    screened on its own parameters, so a bad variance in one phase
    withholds that phase’s and the total’s standard errors, not the
    others’. Before, a phase with an infinite variance got a standard
    error of 0, and the total the other phases’ alone, with no warning.
  - The Weibull likelihood is computed on the log scale. Formed
    directly, `mu^nu`, `(mu * t)^nu` and `t^(nu - 1)` underflow or
    overflow where the log-likelihood is an ordinary number. On a
    left-censored row whose cumulative hazard was below the smallest
    normal double,
    [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
    returned -743.341 with no warning, against -743.265. An event at a
    time of 1e-180 gave `-Inf`, against -137.056. A zero-weight event
    row whose `mu^nu` fell below what a double holds turned the whole
    log-likelihood into `-Inf`. Where `mu * t` or `mu^nu` fell below the
    smallest normal double,
    [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
    returned a log-likelihood that was not the model’s (23084.15 where
    the fit’s own was 22972.56); it now computes it.

- **Multiphase stepwise refits now start from the model they extend
  ([\#551](https://github.com/ehrlinger/TemporalHazard/issues/551)).
  Multiphase selections, and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  select-mode frequencies, from earlier versions may be wrong.** Each
  candidate refit in
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  started from the phase specifications’ default values, not from the
  current model’s estimates. The candidate model contains the current
  one, so from the current estimates, with the new coefficient at 0, a
  refit cannot end below the current log-likelihood. From the default
  start it often did, while reporting `converged = TRUE`. On `avc` with
  the SAS reference base model (early and constant phases, Conservation
  of Events), five of nine first-step candidates ended below the base,
  `age` in the early phase by 25.1 log-likelihood units. Every
  multiphase entry, whether scored by Wald, AIC or the score criterion’s
  Wald fallback, was therefore tested against a model not at its
  optimum. An accepted step then carried that model forward. Each
  multiphase refit is now fitted twice and the higher log-likelihood
  kept: once from the current estimates, matched by parameter name with
  a new coefficient at 0, which cannot end below the current model, and
  once from the default start as before, because the likelihood has
  several optima and that start sometimes reaches a higher one. The
  default start now holds each fixed shape at the current model’s value.
  It took the phase specification’s value, so a model fitted with a user
  `theta` that set a fixed shape was refit with that shape moved, and
  the candidate was credited with the gain. `$fit$refit_start` records
  which start won and `$fit$refit_objectives` both results. Fixed shapes
  keep their fixed values, the first of several `control$n_starts` is
  the start itself, and Conservation of Events runs as before.
  Single-distribution refits already started from the current estimates.
  Each candidate now costs two fits. A multiphase model whose global
  formula lists more covariates than its phase formulas use can be refit
  (it could not once refits were given a start), and a `theta` passed to
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  through `...` is refused with a message that says why.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now rejects `dist = NA` with its own message; it passed the check and
  failed later with a base-R error. This applies to every path that
  refits a multiphase model:
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  under each criterion,
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  select mode, and the code
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  emits for a SAS stepwise job.

- **[`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  with a custom `time_grid` now says how many patients its totals leave
  out
  ([\#492](https://github.com/ehrlinger/TemporalHazard/issues/492)).**
  With a custom grid, a patient is counted in the observed and expected
  tallies only if their exit time is a grid point. A grid such as
  `seq(0, max, length.out = 50)` holds almost none, so on the `avc` data
  the totals covered 1 of 68 events and printed a Conservation ratio of
  0.227, with no warning.
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  now warns with the number of patients left out, as it already did on
  the default grid. The `"summary"` attribute gains `n_tallied`, the
  number counted, and [`print()`](https://rdrr.io/r/base/print.html)
  adds a note when it is below `n`. A patient with case weight 0 adds
  nothing to either tally, so one left off the grid is not reported.
  Code that checks the summary’s names, or runs with `options(warn = 2)`
  over a custom grid, sees the change.

- **A Conservation of Events fit whose likelihood is higher with the
  conserved phase switched off is now recorded and warned about
  ([\#261](https://github.com/ehrlinger/TemporalHazard/issues/261)).**
  Under Conservation of Events the conserved phase’s `log_mu` is solved
  so that it absorbs the events the other phases leave. Where the other
  phases already account for every event there is nothing to solve, and
  the objective fell back, with no warning, to that `log_mu`‘s starting
  value. The objective was therefore discontinuous there, and a fit
  could stop short of a higher likelihood: the reproduction in
  [\#261](https://github.com/ehrlinger/TemporalHazard/issues/261)
  reported -206.743 where -206.669 was available with the constant
  phase’s scale at zero. PROC HAZARD stops the run at that point
  (`SETCOE1200`, `consrv.c`). After such a fit,
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now scores the fit’s own log-likelihood with the conserved phase’s
  scale sent to zero, both with the other parameters held and with the
  other phases’ scales rescaled to conserve the events again. It records
  a finding only if one beats the reported value by more than 0.01. A
  finding goes in `fit$fit$boundary` with mechanism
  `"coe_no_events_left"`, carrying the higher point, and raises a
  warning of class `hzr_coe_no_events_left`, which inherits
  `hzr_boundary`. The estimates are unchanged. `fit$fit$boundary` can
  hold several records, in no guaranteed order, so select them by
  `mechanism`.

- **A g3 phase under `constraint = "eta_gamma"` whose likelihood is
  higher at a much larger `gamma` is now recorded and warned about
  ([\#418](https://github.com/ehrlinger/TemporalHazard/issues/418)).**
  As `gamma` grows, this phase tends to a corner law whose
  log-likelihood is finite, so when the data prefer a sharp bend at
  `tau` the supremum can lie at `gamma = Inf`. A fit could still stop at
  an ordinary-looking `gamma` with a standard error, report
  `converged = TRUE`, and warn about nothing. On data drawn from the
  corner law, a fit stopped at `gamma` = 7.5 with the likelihood 2.0
  units higher toward infinity. After a converged fit with `gamma` below
  1000,
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now searches the corner law with the other phases held at their
  estimates. It records a finding only when the fit’s own
  log-likelihood, evaluated at `gamma` of 1e4, 1e6 or 1e8, beats the
  reported one by more than 0.01, so a weak search can miss a case but
  cannot report one that is not there. That proves the reported `gamma`
  is not the maximum-likelihood estimate; it does not prove the supremum
  is at infinity rather than at another large `gamma`. A finding goes in
  `fit$fit$boundary` with mechanism `"g3_corner_supremum"`, carrying the
  higher point, and raises a warning of class `hzr_g3_corner_supremum`,
  which inherits `hzr_boundary`. The estimates are unchanged. PROC
  HAZARD has no such check and would report the same `gamma`. On
  simulated data this caught 12 of the 14 warning-free fits that stopped
  short. A fixed `tau` or `alpha` keeps its value in the search and in
  the check. A fixed `gamma` is not examined, and nor are fits with
  left-censored or interval-censored rows, or a supremum at `gamma` = 0.

- **[`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  now counts entry times and case weights, as
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  does
  ([\#491](https://github.com/ehrlinger/TemporalHazard/issues/491)).**
  Each subject’s expected events were its cumulative hazard at exit, and
  events were counted unweighted. A left-truncated subject is at risk
  only from its entry time, so its expected count is the cumulative
  hazard at exit minus that at entry, and a weighted fit conserves
  weighted events. So a correctly specified fit looked badly calibrated.
  On `avc` with entry times for 40% of subjects, a fit that conserves
  events expected 107.7 events against 68 observed, where
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  expected 68. A weighted fit reported 68 events where the weighted
  count was 85.4. Both tallies now carry the entry-time correction and
  the weights, the `events` column is weighted for a weighted fit, and
  the group totals again sum to the observed events. For a weighted fit
  the chi-square divides by the Poisson variance of the weighted count,
  and the rates are per unit of weight, so neither changes when every
  weight is multiplied by the same constant. A fit with neither entry
  times nor weights is unchanged.

- **An AIC stepwise entry no longer rejects, as if tested, a candidate
  whose refit ended below the current model
  ([\#490](https://github.com/ehrlinger/TemporalHazard/issues/490)).**
  Entering a term gives a model that contains the current one, so its
  log-likelihood cannot be lower at the optimum, and a refit that ends
  below it did not converge, whatever its `converged` flag says. Its
  change in AIC was scored all the same, came out positive, and the
  candidate was rejected with no warning and every counter at 0. On
  `avc`, with an early phase and a constant phase and `n_starts = 1`,
  `opmos` in the constant phase refit to 11.2 log-likelihood units below
  its base and was rejected at an AIC change of +24.5. Such a candidate
  is now refused, counted in `$criteria$n_uncomputable_scores` under the
  reason `loglik_below_base`, and
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  warns that it declined it without testing it. More starting points or
  iterations may let the refit converge.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  in select mode muffles each replicate’s warnings, so it now warns
  itself when replicates completed after declining an entry this way, or
  for being fitted on other rows
  ([\#488](https://github.com/ehrlinger/TemporalHazard/issues/488)).
  Unless a later step of the replicate tested and entered it, such a
  candidate counts as not selected, so its pooled selection frequency
  may be understated.

- **[`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
  no longer returns a curve at a `theta` its likelihood cannot evaluate,
  and says when its `logLik` is the SAS objective
  ([\#503](https://github.com/ehrlinger/TemporalHazard/issues/503)).**
  Where the log-likelihood came back as `-Inf` with a warning, the
  `curve` asked for with `times` was still computed, and its shape
  functions have no such guard. At a g3 `log_tau` of 800 the late phase
  switched itself off there, so `cumulative_hazard` was finite and
  plausible (0.019, 0.087 and 0.295 at times 0.1, 1 and 10). The curve’s
  `hazard` and `cumulative_hazard` are now `NA` wherever `logLik` is
  `-Inf`, and the warning, class `hzr_evaluate_not_finite`, says so. A
  model built with `objective = "sas"` scored its interval-censored rows
  with PROC HAZARD’s interval-mean-hazard term, and the result called
  that value the log-likelihood. The result now carries `objective`, and
  [`print()`](https://rdrr.io/r/base/print.html) labels such a value as
  the SAS objective, not a log-likelihood.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now says when a step changes the rows the model is fitted on
  ([\#519](https://github.com/ehrlinger/TemporalHazard/issues/519)).** A
  multiphase fit drops every row where a variable in the model is
  missing. So entering a variable with missing values shrank the sample
  for every later step, and dropping it grew the sample back, with no
  warning. In one screen of 310 rows, a complete variable entered and
  then one missing on 60 rows did, and the final model rested on 250
  rows. Such a step now warns from
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md),
  with class `hzr_stepwise_sample_changed`, naming the step, the
  variable and the row counts before and after. Rows of weight 0 don’t
  count as a change, since they add nothing to the likelihood. `$steps`,
  and so [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
  of the result, gains an `n_rows` column. Which variables enter is
  unchanged.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  suppresses warnings in its select-mode replicates, so a replicate
  whose sample changes is not reported.

- **A stepwise refit of a single-distribution model now reports each
  coefficient under its own name
  ([\#489](https://github.com/ehrlinger/TemporalHazard/issues/489)).**
  The refit started from the current estimates with a zero appended for
  the new term, but
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) puts an
  interaction after every main effect, and
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  keeps the names of a named `theta`. With `~ age * mal` and a named
  `theta`, `com_iv` entering was reported as `beta_agexmal = 0.974`, and
  the interaction’s own coefficient had no name. A drop removed the slot
  at the term’s position among the terms, so dropping a term that
  follows a factor removed one of the factor’s coefficients and moved
  the dropped term’s name onto another column. The starting values are
  now matched to the new design by column. A factor entering or leaving,
  and a model with `time_windows`, which used to stop with a `theta`
  length error, now refit.
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now counts a model’s shape parameters the way
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  does, ignoring `control$shape_param_count`. For a fit given a count
  that disagreed with its distribution, the score screen used to stop
  with a `theta` layout error, and under `criterion = "wald"` or `"aic"`
  the trace’s “Final model” line reported the wrong number of
  covariates.

- **A translated `PROC HAZPRED` job now predicts at the grid SAS used
  ([\#494](https://github.com/ehrlinger/TemporalHazard/issues/494)).**
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  read only the first `DO` loop of the first `DATA <name>;` step, and
  took the loop variable as the time. Three wrong answers followed, none
  recorded. Covariates a `SET DESIGN` brought in were dropped, and
  [`predict()`](https://rdrr.io/r/stats/predict.html) evaluated them at
  0: `hp.death.AVC.hm1` lost its whole design. `TIME YEARS;` with
  `YEARS = MONTHS/12` predicted at the `MONTHS` values, and
  `hp.death.AVC.hm2` predicted at its `OPMOS` loop, where SAS predicts
  at month 6. A grid defined twice used the first definition, where SAS
  uses the last, so `hm1` lost its `DIGITAL` rows. The grid is now
  rebuilt from the job’s own DATA steps, and the `time` column is the
  variable `TIME` names. Fed to the `HAZPRED` binary, the grids emitted
  for `hm1` and `hm2` reproduce the survival SAS printed for them to the
  listing’s five decimals. A DATA-step statement the translator can’t
  compute leaves its variable `NA` in the grid, with a warning and an
  `$untranslated` row. A grid whose rows it can’t determine is refused.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  refuses a `PROC HAZARD` job with no `DATA=`, and a `PROC HAZPRED`
  block with no `DATA=`, `INHAZ=` or `OUT=`
  ([\#497](https://github.com/ehrlinger/TemporalHazard/issues/497),
  [\#498](https://github.com/ehrlinger/TemporalHazard/issues/498)).**
  The `%HAZARD` macro finds its dataset only through `DATA=` and stops
  without it (“HAZARD not attempted”, `hazard.sas:11-15, :145-152`);
  `%HAZPRED` requires all three options and stops the same way
  (`hazpred.sas:13-33, :153-163`). So SAS runs neither job. The
  translator refused a job with no `DATA=` only when a phase had
  covariates or it carried `SELECTION`
  ([\#311](https://github.com/ehrlinger/TemporalHazard/issues/311)).
  Otherwise it emitted a fit that read the time and event variables from
  whatever the session held. A `DATA=` with no dataset name, which PROC
  HAZARD rejects as a syntax error, took the same path. A `HAZPRED`
  block with an option missing emitted
  [`predict()`](https://rdrr.io/r/stats/predict.html) anyway: over the
  fitting rows with no `DATA=`, and from the job’s own fit with no
  `INHAZ=`. The same happened when one of the three had no dataset name,
  such as `INHAZ=` or `OUT=WORK.`, which PROC HAZPRED rejects as a
  syntax error. Each is now recorded in `$untranslated`, and the fit or
  prediction chunk is a [`stop()`](https://rdrr.io/r/base/stop.html)
  that names the missing or invalid option. None of the 39 public-corpus
  jobs that translate changes.

- **A single-distribution fit started where the likelihood is not
  defined no longer reports `converged = TRUE`
  ([\#486](https://github.com/ehrlinger/TemporalHazard/issues/486)).**
  The optimizer replaces a non-finite log-likelihood with a large
  penalty, so from such a start every trial point scores the same and it
  stops at once. For the exponential, Weibull, lognormal and loglogistic
  fits that read as a converged fit with log-likelihood `-1e10` and the
  starting values as estimates: for example `theta = 800` for the
  exponential fit of the shipped `avc` data. Such a fit now reports
  `converged = FALSE`, no objective (`NA`) and no standard errors, names
  the cause in the “Not done in this run” record, and warns with class
  `"hzr_infeasible_start"`. The multiphase path already recorded such a
  start as infeasible and is unchanged.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now counts a replicate that ends there as a non-finite objective
  rather than at the sentinel.

- **A single-distribution fit stuck at a start where the log-likelihood
  is finite but below `-1e10` no longer reports `converged = TRUE`
  ([\#512](https://github.com/ehrlinger/TemporalHazard/issues/512)).**
  There every trial point outside the finite region scores better than
  the start under the optimizer’s penalty, and the gradient is too large
  for its line search, so it stopped without moving.
  `hazard(Surv(int_dead, dead) ~ 1, data = avc, dist = "weibull", theta = c(50, 50), fit = TRUE)`
  read as converged with log-likelihood `-3.55e+196` and the starting
  values as estimates, and “Not done in this run: none”. The exponential
  (`theta = 400`) and lognormal (`theta = c(1, -300)`) fits did the
  same. Such a fit is now handled as
  [\#486](https://github.com/ehrlinger/TemporalHazard/issues/486)’s:
  `converged = FALSE`, no objective, the cause in the “Not done in this
  run” record, and a warning of class `"hzr_start_past_penalty"`, which
  inherits `"hzr_infeasible_start"`. The test is where the optimizer
  ends, and a fit is flagged only when it also fails SAS/C’s
  relative-gradient test there, or when the score there cannot be used
  (it errors, is not finite, or has the wrong length). So a start that
  far out which the optimizer leaves still fits (the exponential from
  `theta = 50` reaches -434.29). A heavily weighted fit that has
  converged to its true maximum below `-1e10` is not called stuck,
  because it passes the test. But with very large total weights (around
  1e10), the optimizer can still run into its penalty from an ordinary
  start, and such a fit is refused with a warning
  ([\#513](https://github.com/ehrlinger/TemporalHazard/issues/513)).
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  counted such replicates as successes; they now fail as a non-finite
  objective.

- **A single-distribution fit that stopped on a zeroed score no longer
  reports `converged = TRUE`
  ([\#518](https://github.com/ehrlinger/TemporalHazard/issues/518)).**
  The optimizer stops when the log-likelihood stops changing, not when
  the gradient vanishes, and it treats a score that is not finite as
  zero. From a far start it could stop on those zeros: the loglogistic
  fit of `avc` from `theta = c(-1e5, 1)` read as converged at
  log-likelihood -4727490.72, and the only warnings concerned the
  Hessian. A fit whose score is not finite, or cannot be computed, at
  the estimates now reports `converged = FALSE`, with a warning of class
  `"hzr_unverified_convergence"`. The estimates, log-likelihood and
  standard errors are still returned, as for any fit that did not
  converge. The multiphase path is unchanged.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  never read `converged`, and it muffles each replicate’s warnings, so
  from that start all 10 replicates counted as successes, pooling a
  first parameter with mean -43435 where the maximum is about -2.07. A
  replicate that does not converge now fails, with the reason “refit did
  not converge (converged = FALSE)”, and bootstrapping a fit that did
  not converge warns. A fit that stops short of the maximum with a
  finite score, such as the lognormal from `c(1e5, 1)`, can still report
  `converged = TRUE`; that case remains open.

- **A translated `PROC HAZPRED` job now draws its bands at the level SAS
  uses: one standard error, unless `CLIMITS=` names another
  ([\#493](https://github.com/ehrlinger/TemporalHazard/issues/493)).**
  The emitted [`predict()`](https://rdrr.io/r/stats/predict.html) calls
  never set `level`, so they used
  [`predict.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/predict.hazard.md)’s
  0.95 and every band was 1.96 times too wide, with no error or warning.
  `CLIMITS=` was read and discarded. The default `CLIMITS` in PROC
  HAZPRED is 0 (`hazpred/stmtprc.c:14`), and any value outside `(0, 1)`
  gives a multiplier of one (`hazpred/hzpp.c:8-9`), so the calls now
  carry `level = 2 * stats::pnorm(1) - 1` by default and the `CLIMITS=`
  value when it lies in `(0, 1)`. At the one-SE default the multiplier
  is exactly 1 in both. For a `CLIMITS=` inside `(0, 1)` the level
  matches, and the multiplier agrees to about 4e-4: R uses the exact
  [`qnorm()`](https://rdrr.io/r/stats/Normal.html), and SAS a rational
  approximation (`hzd_calc_norinv.c:13-17`), giving 1.6452114 against
  1.6448536 at 0.9. `NOCL` now wins over a later `CLIMITS=`, as it does
  in `hzpp.c`, where `CLIMITS=` had switched the bands back on. A
  `CLIMITS=` value SAS cannot read is recorded in `$untranslated`.

- **`hzr_stepwise(criterion = "score")` now refuses a `data` whose rows
  are not the base fit’s rows in the fit’s order
  ([\#487](https://github.com/ehrlinger/TemporalHazard/issues/487)).**
  The score test reads each candidate from `data` by position and scores
  it against the fit’s stored rows, and it checked only the row count.
  The same rows sorted or shuffled scored every candidate against the
  wrong observations and entered a different variable, with no warning:
  on `avc`, a Weibull base entered `com_iv` (p = 0.0001) from the
  original frame and `mal` (p = 0.17) from the frame sorted by time.
  Every column `data` shares with the data frame given to
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  must now match it; a column only `data` has, such as a candidate
  derived after the fit, is not compared. The vector interface
  (`hazard(time =, status =)`) refits by pairing its stored response
  with `data` read by position, so there the Wald and AIC criteria
  misread a reordered frame too, entering `com_iv` for `opmos`; on that
  interface the comparison now runs under every criterion. So it does
  for a fit with `weights`, on either interface: the refits reuse the
  stored weights, in the fit’s row order. Only an unweighted formula
  fit, which rebuilds every per-row input from `data`, is left to the
  score test’s own comparison. A `data` holding only columns added after
  the fit shares none with that frame, so it cannot be compared, and is
  treated as below; so is one whose shared columns have duplicate rows,
  since rows reordered among duplicates leave those columns unchanged.
  Two fits store no frame that can be compared: a vector-interface fit
  made without `data =`, and one whose `data` served only to look names
  up and so has another row count. For those,
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  looks for a column of `data` holding the fit’s event times. In the
  fit’s order, the screen runs; in another order, it is refused, under
  every criterion. When the fit’s times have ties, a column holding them
  in order cannot show that rows within a tie are in order, so it is not
  taken as proof on its own; the fit’s other per-row inputs are then
  checked as well
  ([\#515](https://github.com/ehrlinger/TemporalHazard/issues/515),
  below). With no such column, or tied times those inputs cannot
  resolve, the order cannot be checked, and the screen warns once, with
  class `hzr_score_rows_unverified`.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now checks row order within tied event times against the fit’s status,
  weights and covariates
  ([\#515](https://github.com/ehrlinger/TemporalHazard/issues/515)).**
  Where it could only check `data`’s order against a column holding the
  fit’s event times, rows reordered within a tie left that column
  unchanged, so tied times gave the same warning whether or not the rows
  had moved. With discrete times on `avc` (14 distinct in 305 rows), a
  shuffle within ties moved 289 rows and took every criterion’s first
  entry to `opmos` (from `com_iv` under score and AIC, from `mal` under
  Wald), under the same warning as the aligned frame. Each other per-row
  input the fit stores (status, interval bounds, weights, covariate
  design columns) is now looked for in `data` under the column it came
  from: the one the call named (`status = dead`, `status = d$dead`, or
  the event in `Surv(time, event)`), or a covariate’s own name. A column
  that merely holds the same values does not count, so a look-alike
  cannot vouch for the order. The input’s own column holding the same
  values paired with the same times but in another order means rows
  moved within a tie, and the screen is refused, naming the column. The
  order is accepted, without a warning, when the inputs found tell every
  row apart, or when all of them are found: rows that could still be
  swapped are then identical in everything the fit reads, and the
  screen’s answer is unchanged. Otherwise the warning remains, and now
  names the inputs to add to `data`. Every one of these comparisons is
  now exact, as are the event-time column and the columns compared with
  a stored frame. Under
  [`all.equal()`](https://rdrr.io/r/base/all.equal.html)’s tolerance,
  rows whose times differed only by rounding, such as `0.1 + 0.2` and
  `0.3`, could be swapped unseen and screened as if in order. A `data`
  with duplicated column names is now refused: every check reads columns
  by name, and of duplicates only the first is read.

- **`hzr_stepwise(criterion = "aic")` no longer enters a variable on the
  strength of its missing values
  ([\#488](https://github.com/ehrlinger/TemporalHazard/issues/488)).** A
  multiphase refit drops every row where the candidate is missing, so
  the candidate’s log-likelihood summed fewer rows than the current
  model’s, and the two AICs were compared as if they covered the same
  data. A pure-noise variable missing on 60 of 310 rows entered with a
  change in AIC near -58 while its own Wald p-value was 0.23, with no
  warning. A candidate whose refit used different rows is now not
  scored: it is counted in `$criteria$uncomputable_reasons` as
  `rows_differ`, a run that ends with no other candidate to test stops
  with the untested-screen warning, and a run that completes warns that
  the entry was declined. The Wald and score criteria never compared two
  fits and are unchanged.

- **[`predict()`](https://rdrr.io/r/stats/predict.html) with a `newdata`
  of only a `time` column now warns when the model has covariates
  ([\#522](https://github.com/ehrlinger/TemporalHazard/issues/522)).**
  Such a `newdata` evaluates every covariate at 0. For a Weibull fit of
  `Surv(int_dead, dead) ~ age + mal` on `na.omit(avc)` that returned
  survival 0.7713 and 0.6908 at 12 and 60 months, the prediction for a
  patient of age 0, with no warning; a `newdata` that gave some
  covariates but not all was already refused. The values are unchanged,
  but [`predict()`](https://rdrr.io/r/stats/predict.html) now warns,
  once per call and with class `"hzr_predict_covariates_zero"`, naming
  the data variables to supply (`age`, not the model-matrix column
  `scale(age)`). This covers the single-distribution fits, on both
  interfaces, and the multiphase fits, whose covariates enter globally
  or through a phase formula. A model without covariates does not warn,
  and
  [`?predict.hazard`](https://ehrlinger.github.io/TemporalHazard/reference/predict.hazard.md)
  documents the behaviour under `newdata`.

- **A translated `MAXITER=0` job now evaluates the starting values, as
  `PROC HAZARD` does, rather than fitting
  ([\#496](https://github.com/ehrlinger/TemporalHazard/issues/496)).**
  `PROC HAZARD` skips its optimizer at `MAXITER=0` and prints the
  log-likelihood at the starting values, after Conservation of Events
  has scaled every `MU` by one factor unless `NOCONSERVE` is given.
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  emitted `control = list(maxit = 0)`, and
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  optimised anyway: one job reported -198.370 with `converged = TRUE`
  where `PROC HAZARD` printed -295.609. The chunk is now
  [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
  at those starting values, with the same scaling, and it reproduces the
  log-likelihood and `MUE` that `PROC HAZARD` prints with and without
  `WEIGHT`, `LCENSOR` and `NOCONSERVE`, and with `ICENSOR`
  ([\#543](https://github.com/ehrlinger/TemporalHazard/issues/543)).
  With fewer events than free parameters it stops, as `PROC HAZARD`
  does. It is not a fit, so the job warns and gains an `$untranslated`
  row. `PROC HAZARD` still steps through a `SELECTION` screen,
  evaluating each step at unfitted values; the translation does not, and
  says so. A value below 1 is read the same way, as `PROC HAZARD`
  truncates it to 0. A negative `MAXITER`, which `PROC HAZARD` ignores,
  is no longer emitted:
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  had returned the starting values with `converged = TRUE`.

- **A translated `ICENSOR` statement that `PROC HAZARD` cannot parse now
  warns
  ([\#495](https://github.com/ehrlinger/TemporalHazard/issues/495)).**
  `ICENSOR` takes exactly `count = timevar`, and `PROC HAZARD` stops
  with a syntax error on anything else: a comma anywhere, a missing `=`,
  or an extra name.
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  removed a trailing comma and fitted the job without a word, and it
  fitted a job with a missing `=` without its interval-censored rows,
  with only an `$untranslated` row to say so. Such a job now warns that
  `PROC HAZARD` does not run it and gains an `$untranslated` row. The
  fit uses the names `PROC HAZARD`’s parser reads, the first
  `count = timevar` once its lexer has dropped the errors, so
  `C3=TL,AGE` fits `C3` and `TL`, not a variable `TLAGE`. A later `(`
  clears `PROC HAZARD`’s syntax error, and the warning then says so
  instead.

- **A translated `ICENSOR` job now fits `PROC HAZARD`’s interval
  objective
  ([\#543](https://github.com/ehrlinger/TemporalHazard/issues/543)).**
  `PROC HAZARD` accumulates an interval-censored row as the
  interval-mean hazard over (lower bound, time\], which
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  calls `objective = "sas"`, and
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  emitted the default interval probability instead. Measured on the
  binary over a grid of 18 optimised fits, that moved the constant
  phase’s `MU` by up to 21% and the reported objective by up to 291
  units. The emitted call now passes `objective = "sas"`, which
  reproduces `PROC HAZARD`’s estimates to the precision it prints. A
  note above the fit says that the value it reports is `PROC HAZARD`’s
  objective, not a log-likelihood. Degenerate intervals are resolved as
  `PROC HAZARD` resolves them before its fit: a lower bound equal to the
  time makes the row an exact event, and a lower bound that is missing,
  negative or after the time drops the row. The status chunk warns with
  the number of rows each rule touched, and the data frame itself keeps
  every row.

- **A macro in a translated phase statement no longer hides an empty
  item
  ([\#479](https://github.com/ehrlinger/TemporalHazard/issues/479)).**
  `PROC HAZARD` needs a variable on each side of every `,` in `EARLY`,
  `CONSTANT` and `LATE`, and stops with a syntax error otherwise.
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  skipped that check for a whole statement whenever any item was a
  macro, so `EARLY , &X;` and `EARLY SEX,, &X;` fitted with no warning
  and no `$untranslated` row. A macro can stand for an item, but no
  plain variable fills an empty one, so these now warn and gain a row,
  as their macro-free forms already did. An empty argument inside a
  macro call, as in `%F(A,,B)`, belongs to the macro and is not flagged.
  A quoting function such as `%STR()` passes its argument through as
  text, so `%STR(A,,B)` is judged as `A,,B`.

- **[`?hazard`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  no longer says a position-indexing helper behaves as it would under
  `stats::lm(subset = )`
  ([\#484](https://github.com/ehrlinger/TemporalHazard/issues/484)).**
  When
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  drops a time-0 row, it builds the design on the retained rows. A term
  such as `hf(age)`, with `hf <- function(a) a + g[seq_along(a)]` and
  `g` outside `data`, then pairs the retained rows with the first
  elements of `g`. Every row after the first dropped one gets the wrong
  value, and only the drop is warned about. `lm(subset = )` evaluates
  its terms on every row before subsetting, so the same helper pairs
  correctly there; the page wrongly implied the two agree. The advice is
  unchanged: put such a vector in `data`. Evaluating terms as
  [`lm()`](https://rdrr.io/r/stats/lm.html) does is
  [\#590](https://github.com/ehrlinger/TemporalHazard/issues/590).

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  translated an early phase that starts at `M=0` as a different model
  from the one `PROC HAZARD` fits
  ([\#471](https://github.com/ehrlinger/TemporalHazard/issues/471)).**
  For `PARMS ... M=0 NU=1`, with `M` not fixed, `SETG1` fixes `M` at 0
  before the fit, and it does the same for a negative `NU`. The
  translation left `M` free, so the emitted
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  call estimated a parameter `PROC HAZARD` holds, and it could reach a
  different optimum with no warning. The translation now fixes `M` as
  `SETG1` does, and records the rewrite in `$untranslated`. Two related
  starting values are mirrored as well: with `NU` fixed and `M` free,
  `SETG1` starts `M` at 1, and with `M` fixed and `NU=0` it starts `NU`
  at 1. `M=0 NU=1`, `M=0 NU=0 FIXM` and `M=0 NU=1 FIXM` now emit the
  same model, as they are the same job to `PROC HAZARD`. On data drawn
  from that model, and from a start where the `HAZARD` binary converges,
  the emitted fit reproduces its estimates.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now mirrors `SETG1`’s other early-phase rewrites
  ([\#601](https://github.com/ehrlinger/TemporalHazard/issues/601)).**
  With `M<0` and `NU<0`, `SETG1` flips signs into a valid model: `M`’s
  when `NU` is fixed, `NU`’s when `M` is fixed, and both otherwise. The
  translation kept both negative, and the emitted
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  call stopped with an error when the document ran. With `NU=0`, a
  nonzero `M` and neither fixed, `SETG1` fixes `NU` at 0, and for `M>0`
  it also flips `M`’s sign, which it does with `NU` fixed too. With
  `M=0` and `NU=0 FIXNU` it starts `M` at 1. The translation emitted
  none of these, so the “may not fit” and “no result” notes for those
  jobs described a model the emitted call did not fit. It now emits the
  model `PROC HAZARD` starts from, and records each rewrite in
  `$untranslated`. For `M=0 NU=0 FIXNU`, which `PROC HAZARD` cannot
  evaluate, the emitted fit now stops with an error as well, where it
  used to fit a model `PROC HAZARD` never reaches. When a macro
  reference in `PARMS` could carry a value or flag that changes
  `SETG1`’s case, the note says the rewrite holds only if it does not.

- **A `PROC HAZPRED` grid is emitted only when
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  reads every statement that can write it
  ([\#621](https://github.com/ehrlinger/TemporalHazard/issues/621),
  [\#625](https://github.com/ehrlinger/TemporalHazard/issues/625),
  [\#628](https://github.com/ehrlinger/TemporalHazard/issues/628)).**
  The grid is rebuilt from the job’s DATA steps under an allow-list:
  global statements (`TITLE`, `OPTIONS`, `LIBNAME` and the like), `%LET`
  and `%PUT`, procedures whose output datasets are all named by an
  option or statement the translator reads, DATA steps it translates,
  and a `PROC SORT` with only `DATA=`, `OUT=` and an ascending `BY`.
  Anything else between a step the grid uses and the `PROC HAZPRED`
  refuses the grid, with an `$untranslated` row naming the statement: a
  `WHERE` or `NODUPKEY` in that sort, an `%INCLUDE`, a call of a macro
  the file does not define or whose body writes the grid (with a DATA
  step, a sort in place, or `PROC DATASETS`), open-code `%IF` or `%DO`,
  and a macro call with no semicolon, which swallows the statement after
  it. SAS macro scope is respected: a step inside a `%MACRO ... %MEND`
  definition does not define the grid where it stands, and a
  `PROC HAZPRED` inside a definition is refused, because SAS runs it
  where the macro is called. A call before the grid’s first step cannot
  write a dataset the grid reads, but it may change session state the
  grid depends on, such as `OPTIONS OBS=`: the grid is emitted, and the
  call has an `$untranslated` row saying so. A statement the translator
  cannot place outside any step, or `OPTIONS OBS=` itself, refuses the
  grid wherever it stands. On the public corpus, four jobs gain two such
  rows each, for an `%INCLUDE` and a macro call before the grid.

- **A stepwise screen on a Weibull fit whose scale cannot be represented
  failed every candidate refit, and a selection-mode
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  pooled such replicates as successes
  ([\#566](https://github.com/ehrlinger/TemporalHazard/issues/566)).**
  The refit’s warm start copied `mu`, which is 0, `Inf` or subnormal on
  such a fit, and
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  refuses that as a starting value.
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  said so, but
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  did not read it: on 400 rows with a covariate near 1000, 20 replicates
  all counted as successes and `z`, a true effect, was selected in 75%
  of them, against 100% for the same model with the covariate centered.
  The warm start now takes `log(mu)` from the fit, moved into the range
  a number can hold, and carries the difference through the
  coefficients. The same 20 replicates now select what the centered fit
  selects, replicate for replicate. Separately,
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now counts the selection-mode replicates in which a candidate refit
  failed, for any reason, and warns once: such a candidate was never
  tested. Those replicates are still pooled. The warning about a `mu`
  that cannot be represented no longer says the other parameters are
  unaffected without qualification.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  pooled replicates that stopped on
  [`nlm()`](https://rdrr.io/r/stats/nlm.html) code 4 or 5 and failed the
  relative-gradient test, with no count and no warning
  ([\#622](https://github.com/ehrlinger/TemporalHazard/issues/622)).**
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  warns about such a fit, but replicates run with their warnings
  suppressed, and the count for
  [\#531](https://github.com/ehrlinger/TemporalHazard/issues/531) leaves
  those codes out because
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  warns for them.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now reads the base refit and the final fit of each replicate and warns
  once with the number of replicates affected. Their estimates are still
  pooled. A stepwise refit that was not kept is not read, since the
  screen does not return it.

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  code failed on R before 4.4 when a phase statement named a variable
  that is not a syntactic R name, such as `_X1`: the fit stopped with
  “object ’\_X1’ not found”. The emitted status chunk added its column
  with [`transform()`](https://rdrr.io/r/base/transform.html), which
  renamed `_X1` to `X_X1` before R 4.4. The chunk now assigns each
  derived column directly, `D[[".hzr_status"]] <- with(D, ...)`, so the
  column keeps its name on every R version, including when the chunk
  runs again on data that already carries `.hzr_status`
  ([\#609](https://github.com/ehrlinger/TemporalHazard/issues/609)).

- **A `PROC HAZPRED` `TIME` statement with more than one variable now
  stops the block, as `PROC HAZPRED` does
  ([\#628](https://github.com/ehrlinger/TemporalHazard/issues/628)).**
  `TIME` takes exactly one name, and a second is a syntax error on which
  the procedure stops.
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  took the first name and emitted the predictions. It now emits a
  [`stop()`](https://rdrr.io/r/base/stop.html) and an `$untranslated`
  row, as it does for a multi-operand `TIME` in `PROC HAZARD`.

- **A grid `DATA` step with `SET;` and no dataset name, or a numeric
  `LENGTH` below 8 bytes, now refuses the grid
  ([\#628](https://github.com/ehrlinger/TemporalHazard/issues/628)).**
  `SET;` reads the most recent dataset, and was read as no `SET` at all;
  a short numeric length stores fewer digits than the emitted grid
  holds.

- A select-mode
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  replicate whose base refit did not converge is now counted as failed
  ([\#627](https://github.com/ehrlinger/TemporalHazard/issues/627)),
  with the reason “base refit did not converge (converged = FALSE)”. The
  rule that a replicate which does not converge fails applied only to
  the final fit, so under `criterion = "aic"` each candidate
  warm-started from the base’s unfinished point, reached the real
  maximum and was credited with the base’s shortfall. Under a forward
  Wald screen a replicate that entered nothing failed while one that
  entered something passed, so the replicates kept were biased towards
  selection. On 300 Weibull rows with two pure-noise columns, a base
  that converged on the full data but not on any resample gave 19 of 30
  successful replicates with no warning, and selected the noise columns
  in 12 and 8 of them.

- `hzr_stepwise(criterion = "aic")` now refuses a base fit that did not
  converge
  ([\#627](https://github.com/ehrlinger/TemporalHazard/issues/627)), as
  `criterion = "score"` already did. A candidate’s delta AIC is measured
  against the base’s log-likelihood, so a base that stopped short
  entered pure noise at delta AIC -16.5 with no warning.
  `criterion = "wald"` refuses one too unless `direction = "forward"`: a
  Wald entry is tested at the candidate’s own converged refit, but a
  removal is tested on the base’s own estimates and variance.

- [`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  now refuses a multiphase fit that dropped the rows where a phase
  covariate was missing
  ([\#627](https://github.com/ehrlinger/TemporalHazard/issues/627)),
  with the same check and message as
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md).
  It predicted each subject’s cumulative hazard from the shorter design,
  recycled onto the wrong subjects, and reported every subject included:
  on `avc` with half the covariate missing, 70 observed events against
  159 expected and p \< 2e-16, with no warning.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  could emit a PROC HAZPRED grid in an order SAS does not use, with no
  `$untranslated` row
  ([\#630](https://github.com/ehrlinger/TemporalHazard/issues/630)).** A
  `PROC SORT` with no `DATA=` sorts SAS’s most recent dataset, `_LAST_`.
  The translator took that to be the dataset the job last named, but
  `DATA;`, an `OUTPUT` statement with no `OUT=` (PROC MEANS, SUMMARY,
  REG and others), `OPTIONS _LAST_=` and a macro whose body does one of
  these all change it unseen. A grid of 12, 6, 1 followed by
  `DATA; ... PROC SORT; BY MONTHS;` was emitted as 1, 6, 12. A
  `PROC SORT` with no `DATA=` now refuses the grid when it sorts a
  dataset the grid reads or stands between a step the grid uses and the
  PROC HAZPRED, `OPTIONS _LAST_=` refuses it wherever it stands, and
  `DATA;` and an `OUTPUT` with no `OUT=` are recorded as writing an
  unnamed dataset.

- **A grid sorted by a character variable could come out in an order SAS
  does not use
  ([\#630](https://github.com/ehrlinger/TemporalHazard/issues/630)).**
  SAS compares character values in ASCII order and at the column’s fixed
  length, which its first assignment sets: after `G='B'`, the values
  `'AB'` and `'AA'` are both stored as `'A'` and keep their input order,
  where R sorted the full strings, and in the session’s locale.
  `OPTIONS SORTSEQ=` changed SAS’s order unseen too. The emitted grid
  code now stops when a `PROC SORT` it reproduces is by a character
  variable, and `OPTIONS SORTSEQ=` or `NOSORTEQUALS` refuses the grid.
  Numeric sorts are unchanged; on the public corpus no emitted grid
  sorts by a character variable.

- **A DATA step between the grid and the PROC HAZPRED could rename or
  delete the grid through a function, and the grid was still emitted
  ([\#630](https://github.com/ehrlinger/TemporalHazard/issues/630)).**
  Any `CALL` routine, and functions such as `RENAME()`, `FDELETE()`,
  `SYSTEM()`, `OPEN()` and `FETCH()`, now refuse a grid the step stands
  inside.

- **A `DATA PGM=` statement between the grid and the PROC HAZPRED no
  longer passes unseen
  ([\#630](https://github.com/ehrlinger/TemporalHazard/issues/630)).**
  It runs or stores a compiled DATA step program, which may rewrite the
  grid, and now refuses a grid it stands inside.

### Packaging and documentation

- Articles on the pkgdown site put the table of contents on the left and
  use the full width of the window, through `pkgdown/extra.css`. The
  installed vignettes are unchanged: the Quarto vignette engine renders
  them in its own minimal format, which has no sidebar layout.

- `DESCRIPTION` now declares the Quarto command line tool in
  `SystemRequirements`. The vignettes have always needed it to build;
  the field makes that visible to installers and to `R CMD check`.

### Known limitations

- **Multiphase fits are about two to three times slower than in 1.2.12
  ([\#631](https://github.com/ehrlinger/TemporalHazard/issues/631)).**
  The fixes that keep a saturated hazard phase’s value
  ([\#578](https://github.com/ehrlinger/TemporalHazard/issues/578)) and
  difference the early-phase `t_half` derivative on the log scale
  ([\#574](https://github.com/ehrlinger/TemporalHazard/issues/574)) made
  each evaluation of the phase decomposition about four times as costly.
  One multiphase fit of 5,880 rows took 0.7 seconds in 1.2.12 and 1.7
  seconds now, and a 20-replicate
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  of it 7 seconds and
  23. Estimates are not affected by the slowdown. It is to be removed in
      1.3.0 without changing any value.

## TemporalHazard 1.2.12

### Breaking changes

- **A g3 phase with `alpha` fixed at 1 is now fitted as PROC HAZARD fits
  it, so its reported `tau`, `gamma`, `eta` and `mu` can change
  ([\#415](https://github.com/ehrlinger/TemporalHazard/issues/415)).**
  At `alpha = 1` the g3 form is `(t/tau)^(gamma*eta)`, so `tau` is
  confounded with `mu`, and `gamma` with `eta`. With them free the fit
  walked a ridge and reported `converged = TRUE` at an arbitrary point
  on it, warning only about standard errors. PROC HAZARD re-expresses
  the phase before fitting (`SETG3_ignore_tau()`, `setg3.c:313-315` and
  `380-425`). `tau` is held at 1, and the product is carried by one
  parameter: `gamma`, unless `gamma` is the one you fixed. Under
  `constraint = "eta_gamma"` (`FIXGE2`) both are held, at `gamma = 2`
  and `eta = 1`.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now does the same, with `mu` rescaled to match. It **warns and records
  it** in `fit$fit$boundary` (mechanism `"g3_alpha_one"`, warning class
  `"hzr_g3_alpha_one"`, which inherits `"hzr_boundary"`).

  The likelihood is unchanged, and a test checks the held fit against
  [`survival::survreg()`](https://rdrr.io/pkg/survival/man/survreg.html)’s
  Weibull. But the coefficients are reported in the held
  parameterisation. A phase such as
  `hzr_phase("g3", tau = 5, gamma = 3, alpha = 1, eta = 1, fixed = "shapes")`
  now reports `tau = 1` and a `mu` smaller by a factor of 5^3. The hold
  is announced only when it changes a value or what is fixed, and a
  *free* `alpha` that starts at 1 is not held, by SAS or here. What PROC
  HAZARD does next is not mirrored: it rewrites a `gamma * eta` start at
  or below 2 (`setg3.c:870-921`), and R has never done that for any g3
  phase.

- **Under `constraint = "eta_gamma"` (`FIXGE2`), a fixed `alpha` above 1
  is now an error, and a free one started at 1 or above starts at 2/3,
  as in PROC HAZARD
  ([\#418](https://github.com/ehrlinger/TemporalHazard/issues/418)).**
  With `gamma * eta = 2` the g3 form needs `gamma * eta / alpha > 2`,
  that is `alpha < 1`. PROC HAZARD stops on a fixed `alpha` above 1
  (`SETG31040`, `setg3.c:843-847`), and
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now does too; it used to fit. A free `alpha` started at or above 1 is
  rewritten to 2/3 (`setg3.c:848-850`), and
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now does the same, with a warning and a `fit$fit$boundary` record
  (mechanism `"g3_fixge2_alpha_start"`). A fixed `alpha` of exactly 1
  takes the hold above. Whether a constrained `gamma` is heading for
  infinity is still not detected (see Known limitations).

- **A
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  job PROC HAZARD refuses now warns loudly, and says so in
  `$untranslated`**
  ([\#359](https://github.com/ehrlinger/TemporalHazard/issues/359)).
  When `SETG3` sets an error, the procedure exits in `shape()` before
  `results()`, so the job produces nothing. The translation recorded
  that as an untranslated row and emitted a
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  chunk with nothing to mark it, and a reader who rendered past the
  callout got a converged fit standing in for a job with no result. The
  emitted document now carries a
  [`warning()`](https://rdrr.io/r/base/warning.html) immediately above
  the fit, naming the `SETG3` code, its cause and the `PARMS` operands
  that produced it, and the row is recorded as before. The fit is still
  emitted: a rendered document completes, and the reader is told what it
  stands in for.

  **Some of these still fail further down, and the warning says which.**
  Several `SETG3` refusals fire precisely because a shape value is out
  of range, and the same value is out of range for
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md),
  which will not build the phase. Rather than name a list of codes here,
  which drifted once already, the warning itself is derived by trying to
  construct the phase: it says
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  accepts the shape only when it does, and otherwise says the document
  stops at that check. A test executes every `SETG3` class’s emitted
  chunks and requires the message and the outcome to agree, so the two
  cannot diverge again. In every case the warning is emitted in its own
  chunk **above** the fit, naming the `SETG3` code and the operand, so
  the cause is stated before
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  refuses; the render then stops there with
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)’s
  own message.

  Be aware of where that warning does and does not appear. When a chunk
  errors, Quarto writes no output document, and `knitr` collects
  warnings **into** the document rather than printing them, so the
  warning does not reach the render console either. What a reader has in
  that case is the emitted `.qmd` itself, where the
  [`warning()`](https://rdrr.io/r/base/warning.html) naming `SETG3910`
  sits immediately above the failing fit, and the `$untranslated` row on
  the translated job.

  The refusal is raised only where it is PROC HAZARD’s. With `FIXGE2` or
  `FIXGAE2` and no `WEIBULL`, SAS reaches `SETG3` down a path the
  `setg3.c` trace does not model, so the trace’s verdict is not used
  there. Only `SETG3`’s entry refusals are raised as refusals on that
  path (see the next entry).

- **More
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  jobs that PROC HAZARD refuses, or fits differently, now warn loudly**
  ([\#358](https://github.com/ehrlinger/TemporalHazard/issues/358),
  [\#403](https://github.com/ehrlinger/TemporalHazard/issues/403),
  [\#421](https://github.com/ehrlinger/TemporalHazard/issues/421)). Each
  was already recorded as an untranslated row, but nothing in the
  rendered document said so, and a reader met a converged fit with no
  sign that PROC HAZARD would not have produced it. Each now emits the
  fit, a [`warning()`](https://rdrr.io/r/base/warning.html) above it
  naming the cause, and the row:

  - a `PARMS` operand PROC HAZARD rejects with a syntax error: a value
    its lexer does not read as a number (`NU=1E-3`, `NU=2.`), a value
    keyword with no `= NUMBER`, a spaced operand that is invalid even
    joined, or a keyword outside its grammar (`FIXG1`);

  - a `MAXITER=` or `CONDITION=` value that its lexer does not read as a
    number, **or no value at all**: `MAXITER '=' NUMBER` and
    `CONDITION '=' NUMBER` (`hazard_y.y:63-64`) have no form without a
    number, so `MAXITER=`, `MAXITER =` and a bare `MAXITER` are each a
    syntax error and the job does not run;

  - a template’s `?` placeholder in `PARMS`, which PROC HAZARD’s lexer
    also rejects. It was filled from SAS’s default and fitted; it now
    asks to be filled in;

  - a model this translation cannot emit:

    - `FIXMNU1` on an active early phase, which PROC HAZARD fits with
      `|M*NU| = 1`; this translation does not mirror that constraint;
    - `DELTA` other than 0 on an active early phase;
    - `FIXTAU` with no `TAU` written, which PROC HAZARD fixes at 0.75 of
      the longest follow-up;
    - `FIXGE2` or `FIXGAE2` without `WEIBULL`. That path is not modelled
      here, so the warning says the translation cannot tell whether PROC
      HAZARD refuses the job or which model it fits;

  - `SETG3`’s entry refusals, on every path;

  - `SETG1`’s refusals for an early phase
    ([\#424](https://github.com/ehrlinger/TemporalHazard/issues/424)):
    `THALF` fixed at a value that is not positive (`SETG1910`); `M` and
    `NU` both fixed on a case no model takes (`SETG1940`, `SETG1950`,
    `SETG1960`, and `SETG1920` and `SETG1930` under `FIXMNU1`); and
    `DELTA` fixed outside `[-1, 1]` (`SETG1900`, `SETG1901`). They were
    fitted with no row, or warned for the wrong reason, that the model
    was not mirrored. Most of these values are out of range for
    [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
    as well, so the fit still fails after the warning;

  - an early phase PROC HAZARD may not fit
    ([\#424](https://github.com/ehrlinger/TemporalHazard/issues/424)).
    With `NU=0` and `M` free, `SETG1` selects its limiting case, and
    these jobs fitted with no row. What the binary does next was
    measured on two datasets, and the warning says only what was seen.
    For `M=0 NU=0 FIXNU` it produced no result on both. For `M=1 NU=0`
    and `M=-1 NU=0`, with or without `FIXNU`, it stopped on a domain
    error (`DLG1980`) on one dataset and fitted on the other, so the
    warning says PROC HAZARD **may** print no estimates on your data. In
    neither case does it say PROC HAZARD fits another model;

  - a phase variable that is not a name to PROC HAZARD’s lexer
    ([\#440](https://github.com/ehrlinger/TemporalHazard/issues/440)):
    `AGE*SEX`, `LOG(AGE)`, `B SEX`, `1AGE`. A phase variable must be a
    NAME, `[_A-Z][_A-Z0-9]*` (`hazard_l.l:39`, `phasevar : NAME` at
    `hazard_y.y:213`), so PROC HAZARD rejects such a job at parse. The
    phase parser passed the text through as a column name, with no row
    and no warning, so `EARLY AGE=0.1, AGE*SEX=0.2;` emitted a fit on a
    column called `AGE*SEX` and, under `SELECTION`, a screen offering it
    as a candidate. The operand is now left out of the model, and out of
    `theta` with it, so the emitted formula has one starting value per
    term. This holds with and without `SELECTION`, and for every spacing
    of the operand. A name PROC HAZARD accepts, including `_X1` and a
    word that is a keyword elsewhere (`E`, `EARLY`), does not warn, and
    neither does a macro reference, which SAS expands before its lexer
    runs.

    Parentheses follow the lexer rather than a rule of thumb, and the
    verdicts are checked against the HAZARD binary (C-Version 4.4.4).
    `)` is whitespace to it (`hazard_l.l:32`), and `(` returns no token
    but switches it to its PROC-line state (`hazard_l.l:56`). So a last
    item `LOG()` or `LOG() = 0.2` is the variable `LOG`, which PROC
    HAZARD fits and the translation now keeps. `LOG(X)`, `AGE(1)`,
    `LOG() /I`, and every item after a `(` in the same statement are
    rejected. A `(` also clears PROC HAZARD’s syntax-error flag, so a
    job whose phase statements carry one may run despite an earlier
    error: the binary runs `EARLY AGE*SEX, LOG();` and fits `AGE` alone.
    The translation does not reproduce which variables survive, and says
    so in the warning.

  - a value on a `PROC HAZARD` option that takes none
    ([\#431](https://github.com/ehrlinger/TemporalHazard/issues/431)):
    `NOCOV=1`, `CONSERVE=YES`, `PRINTIT=1`, `NOPRINT=0`, in any spacing.
    Eleven options are bare tokens (`hazard_y.y:65-75`), so the `=` is a
    syntax error and the job does not run. The value was ignored and the
    job fitted with no row;

  - a `TIME`, `EVENT`, `RCENSOR`, `LCENSOR` or `WEIGHT` statement with
    other than one operand
    ([\#431](https://github.com/ehrlinger/TemporalHazard/issues/431)).
    Each takes exactly one name (`hazard_y.y:106-127`).
    `EVENT DEAD EXTRA` fitted on `DEAD` and dropped `EXTRA` with nothing
    said; it now warns and fits on the first operand. With no operand at
    all, `WEIGHT`, `RCENSOR` and `LCENSOR` are left out of the fit, and
    `TIME` or `EVENT` stops the job, since there is no variable to fit,
    unless another statement supplies one (a second `TIME`, or `ICENSOR`
    for `EVENT`). An operand that is a macro reference is not counted,
    since it can expand to any number of names. The HAZARD binary is the
    oracle for both shapes, and it runs either job when a later phase
    statement carries a `(`, as above; the warning says so there.

  Every class above for `SETG1` was checked against the HAZARD binary
  (C-Version 4.4.4), with the data staged as PROC HAZARD reads it, on
  the package’s `avc` data and on an independent seeded dataset. Where
  `SETG1` moves a starting value and runs, the translation now starts
  there too, with a row and no warning
  ([\#421](https://github.com/ehrlinger/TemporalHazard/issues/421)): a
  free `THALF` that is not positive starts at 1, where it was emitted as
  written and the document stopped at its logarithm; `M=0 NU=0` with
  both free starts at `M = NU = 1`; and `NU=0` with only `M` fixed
  starts `NU` at 1.

  A `PARMS` or `PROC` value that carries a macro reference (`&X`,
  `%CALL`) is not refused, because SAS expands it before PROC HAZARD
  reads the statement. An operand this translation could not read, for
  that reason or any other, warns on a job whose phases it did build:
  the unread operand may be the one that sets a shape, and the emitted
  phase would then carry SAS’s default where the job wrote something
  else.

  **A refused job no longer stops the render.** The warning is per job:
  a file holding several jobs emits one fit chunk each, and only the
  refused job’s fit is preceded by a
  [`warning()`](https://rdrr.io/r/base/warning.html) chunk, so every
  other job is written out and runs unchanged. A document carrying a
  refusal renders to completion and shows the warning in its output,
  where an earlier draft of this work made it a
  [`stop()`](https://rdrr.io/r/base/stop.html) and Quarto then exited 1
  and produced no output document at all, including for the jobs before
  the refused one.

  The exception is the refusals above whose shape
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  will not build. They are warned about and emitted like everything
  else, but
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  then refuses the out-of-range value, so a file containing such a job
  still yields no rendered output until it is corrected or removed. A
  reader who wants the other jobs’ results in the meantime can delete
  that job from the file.

  **Which jobs stop and which warn, in one place.** A job stops only
  where it did before this release: a phase statement `PROC HAZARD`
  refuses at parse
  ([\#340](https://github.com/ehrlinger/TemporalHazard/issues/340))
  other than a phase variable that is not a name
  ([\#440](https://github.com/ehrlinger/TemporalHazard/issues/440),
  above), a `PARMS` statement that builds no phase this translator can
  use, a job with no `DATA=` whose phases name covariates
  ([\#311](https://github.com/ehrlinger/TemporalHazard/issues/311)), a
  `SELECTION` job that selects no phase, and a `TIME` or `EVENT`
  statement with no operand
  ([\#431](https://github.com/ehrlinger/TemporalHazard/issues/431)) that
  leaves nothing to fit. Everything else newly recognised in this
  release warns and still fits.

  The risk this accepts, deliberately: a rendered document that shows a
  warning and then carries on to a fit **can** be read as a clean result
  by someone who does not read the warning. That is why the warning is
  raised in its own chunk immediately above the fit rather than folded
  into it, and why every such job also carries a row in `$untranslated`
  – the warning is read once at render, the row is what a reader can
  search for afterwards.

- **An operand written with spaces around `=` is read, not split apart**
  ([\#421](https://github.com/ehrlinger/TemporalHazard/issues/421)).
  SAS’s lexer skips whitespace (`hazard_l.l:32`), so `THALF = 0.3` and
  `MAXITER = 50` are the same jobs as the same operands written without
  the spaces. This translator split them on whitespace: the `PARMS`
  pieces were recorded and the phase was built from `PROC HAZARD`’s
  default instead of the written value, and the `PROC` line reported its
  pieces as unknown options. Operands are joined before parsing, on
  both. A joined operand `PROC HAZARD` still rejects (`THALF = ABC`, or
  `FIXNU = 1`, which takes no value) is a syntax error, just as it is
  when written without the spaces.

  Joining now works the way `PROC HAZARD`’s own lexer does. Whitespace
  only separates tokens there (`hazard_l.l:32`) and `=` is a token in
  its own right (`:55`), so every spelling of one statement is the
  **same** token stream to SAS. The operands are normalised to that
  token stream first and then paired as `KEY = VALUE` by the grammar, so
  all spellings of a statement give one answer by construction rather
  than by matching particular spellings. Two earlier attempts did match
  spellings, and each left another spelling reading a following option
  as a value: `PROC HAZARD DATA = MAXITER = 50` fitted with `data` set
  to `MAXITER=50` and the iteration limit silently dropped.

  A stray `=` left over after that pairing is now recorded and warned
  about as the syntax error it is. `DATA = MAXITER = 50` is read as SAS
  reads it — `DATA` switches the lexer to its dataset-name state, where
  `MAXITER` is a name (`hazard_l.l:59, :80`), so the dataset is
  `MAXITER` and the trailing `= 50` is a stray `=` that sends
  `PROC HAZARD` to `hazardopt : error` (`hazard_y.y:76`).

- **`DATA=` and `OUTHAZ=` with no value are refused**
  ([\#433](https://github.com/ehrlinger/TemporalHazard/issues/433)).
  `DATA '=' dsfield` and `OUTHAZ '=' dsfield` (`hazard_y.y:61-62`),
  where a `dsfield` is a name or a libref-qualified name (`:80-81`),
  have no form without one, so the job does not run. `OUTHAZ=` was
  previously dropped with no row at all and the job fitted; `DATA=`
  surfaced as an internal R error naming neither the option nor what was
  lost. Both now warn and record the construct, alongside the existing
  check on `MAXITER=` and `CONDITION=`.

  `DATA = X` with spaces, on a `PROC HAZARD` line not wrapped in a
  `%HAZARD(...)` call, failed before the joining could happen; that is
  fixed under
  [\#458](https://github.com/ehrlinger/TemporalHazard/issues/458) below.

- **[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  refuses a function-valued element of `data`
  ([\#420](https://github.com/ehrlinger/TemporalHazard/issues/420)).**
  `data` masks the calling frame while
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  evaluates `time`, `status`, `time_lower`, `time_upper` and `weights`,
  and while it evaluates the formula’s
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) response. R’s
  function lookup walks past every binding that is not a function, so an
  element such as `rep = function(...) ...` was called in place of
  [`base::rep()`](https://rdrr.io/r/base/rep.html) by an expression like
  `weights = rep(1, n)`. The fit changed and nothing warned; this has
  shipped since 1.2.2
  ([\#151](https://github.com/ehrlinger/TemporalHazard/issues/151)).
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html) refuses the same
  shape. Both interfaces were affected. The formula path looked immune
  only because the column-reading step replicates each column to `nrow`
  and dies on a function while doing it – at one row there is nothing to
  replicate, and a 1-row frame carrying a `round` made
  `Surv(round(tt), ss)` read the masked value as the response. **What
  now errors:** any `data` carrying a *named* element that is a
  function, whether or not an expression calls it. That includes using
  the mask to reach a helper, as in
  `hazard(time = f(t), status = s, data = list(t = ..., s = ..., f = myfun))`,
  and it includes an S4 generic or a reference-class generator, which
  are functions for this purpose, as is an element whose name is
  `NA_character_`, which R binds under the symbol `` `NA` `` and a call
  can reach. Remove the element and pass `data` without it: for a vector
  argument, or the formula’s `weights`, define the helper in the calling
  environment; for a helper used inside the
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) response,
  compute the value into a `data` column first, since the response is
  evaluated without the formula’s environment. **Unaffected:** a numeric
  element or column of the same name, which was never consulted; a
  data-frame list-column of functions, which is a list; and an element
  with no name, which no expression can look up.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  no longer counts replicates that estimated nothing as successes
  ([\#373](https://github.com/ehrlinger/TemporalHazard/issues/373)).**
  The optimizer stands in 1e10 for a negative log-likelihood it could
  not evaluate, so a fit that never had a likelihood reports
  `objective = -1e10`, which is finite. A Weibull fit started at
  `theta = c(1e10, 1e10)` sits there, and each replicate reproduced it:
  5 of 5 replicates were counted as successes, every `sd` was 0, and
  nothing warned. A replicate at the sentinel is now a failed replicate,
  with its own reason in `failure_reasons`, so `n_success` can be lower
  than before and the summary is built from fewer replicates; from
  `theta = 20`, where the optimizer moves before the clamp stops it,
  that is four replicates of five. And a free parameter that does not
  move across the replicates that estimated it, to within rounding, is
  named in a warning: from `theta = 50` the objective is finite but
  every replicate stays at its start, with an `sd` of about 1e-14
  around 50. Parameters the fit holds fixed (by
  `hzr_phase(..., fixed =)`, by a constraint, or by Conservation of
  Events) are identical by design and are not named. A run in which only
  some replicates stay at their start while their objective is finite is
  not caught; that rests on the optimizer’s convergence test
  ([\#351](https://github.com/ehrlinger/TemporalHazard/issues/351)).
  From 1.2.13 a single-distribution fit that ends at the sentinel
  reports no objective and `converged = FALSE`, so such a replicate
  fails as a non-finite objective instead
  ([\#486](https://github.com/ehrlinger/TemporalHazard/issues/486)).

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  no longer fits a job `PROC HAZARD` rejects: if you hold estimates from
  such a translation, they have no SAS run behind them
  ([\#340](https://github.com/ehrlinger/TemporalHazard/issues/340)).** A
  phase statement with an option written in a form SAS’s lexer or
  grammar rejects, such as `AGE/EI` (options glued together), `AGE/E/I`,
  `Y/`, `/S`, `AGE/MOVE` with no value, or a value after `=` that its
  lexer does not read as a number (`AGE=abc`, `AGE/MOVE=1E5`,
  `AGE/MOVE=Inf`), stops the job with a syntax error in `PROC HAZARD`,
  and `ORDER=` with `/E`, `/I` or `/S` stops it with “mutually
  exclusive”. The translator used to record the text and fit anyway,
  with the variable in the model (or, for `AGE=abc`, left out of it).
  Each now emits a [`stop()`](https://rdrr.io/r/base/stop.html) naming
  the source. To check a job: search its phase statements for a run of
  option letters after one `/` (`/EI`, `/SI`), a second `/`, `ORDER=`
  beside `/E`, `/I` or `/S`, or a value after `=` that is not a plain
  decimal number (an exponent needs a decimal point: `1.0E5`, not
  `1E5`). None of these forms occurs in the reference corpus. Options
  separated by spaces (`AGE/E I`) are valid SAS and still translate,
  with `/E` taking precedence.

- **A named `dist` could skip the check on phase-scoped formula terms
  ([\#405](https://github.com/ehrlinger/TemporalHazard/issues/405)).**
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  accepts a named scalar such as `dist = c(model = "multiphase")`, but
  tested it with [`identical()`](https://rdrr.io/r/base/identical.html),
  which a named value never matches.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  does this in its own checks, and so does code that later reads
  `fit$spec$dist`, such as the stepwise refit and the diagnostics. So
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  did not refuse a term such as `constant(age)` in the global formula
  ([\#275](https://github.com/ehrlinger/TemporalHazard/issues/275)). If
  a function of that name was visible, the term became an ordinary
  covariate and entered every phase, a different model with no warning.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now drops the names from `dist` before reading it, so `fit$spec$dist`
  is stored without them.

- **Standard errors were too small for a late (`"g3"`) phase with free
  shapes: re-run any you have reported
  ([\#332](https://github.com/ehrlinger/TemporalHazard/issues/332)).**
  At realistic optima the standard errors this package reported for such
  a fit were **12 to 14 times too small**, so confidence intervals were
  far too narrow and Wald p-values far too significant. Anyone who has
  published or acted on a standard error, a confidence interval or a
  Wald test from a fit with a free `"g3"` shape should re-run it. Near
  the exponential limit (a fitted `alpha` of 0.0021) they were about
  four times too small, and where the data leave a shape undetermined
  the fit reported finite standard errors for a direction the likelihood
  does not determine at all.

  **The fit itself is unchanged unless its search passed through a small
  `alpha`.** For every fit without a `"g3"` phase, every fit whose
  `"g3"` shapes are fixed, and every free-shape fit whose search never
  took `alpha` to `1e-5` or below, the estimates and the log-likelihood
  are identical. What moves is the Hessian and everything read from it –
  standard errors, Wald statistics, confidence intervals, the condition
  warnings, and the score test
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  uses to enter a variable. Where the search did pass through that
  region the optimizer’s own gradient was wrong, and the estimates can
  move too; see below.

  The cause was numerical: the G3 second derivatives stepped every shape
  by a fixed amount, about 1.2e-4, and the score stepped a small `alpha`
  by 1e-5. That is far too small a fraction of a large `gamma`, where
  rounding takes over, and far too large a fraction of a small `eta` or
  `alpha`, where truncation does. Each shape is now stepped in
  proportion to itself. Nothing warned, and the individual Hessian
  entries were never off by more than 0.77% – it is the inversion of an
  ill-conditioned matrix that turned that into an order of magnitude in
  the standard errors, which is why the entry error alone is not the
  number to judge this by.

  - **If a fit has a free `alpha`, refit it under this version and
    compare – its final `alpha` does not tell you whether this
    applies.** At `0 < alpha <= 1e-5` the gradient in `alpha`, which the
    optimizer uses, was about 50% off at `alpha = 1e-5` and approached
    100% as `alpha` fell. A search only has to pass through that region
    for the difference to steer it. On the package’s own `avc` data a
    free-shape fit started at `gamma = 0.1` went below `alpha = 1e-5` on
    its way, finished with `alpha` between 0.015 and 0.02 – far outside
    the region – and still stopped at `gamma` 100.9 where it used to
    stop at 94.4.

    Both versions stopped short of an optimum there, and both said so:
    the fit warns that its estimates fail the relative-gradient test
    SAS/C HAZARD requires (0.121 before this change, 0.482 after,
    against a limit of 6.06e-06). **If your fit carries that warning,
    its estimates were not a reliable optimum before this release
    either** – refit with more starts or other starting values rather
    than reading a change in them as an improvement. On one weakly
    identified data set, fits started at such an `alpha` stopped a full
    log-likelihood unit below what was attainable and reported
    `converged = TRUE`. Such likelihoods are often multimodal, so a
    corrected fit is not guaranteed to end higher from every start. At
    such an `alpha` the Hessian is now evaluated, and is usually too
    ill-conditioned to invert: standard errors are unavailable, with a
    warning.

- **A formula fit given `weights = <name>` could silently use the wrong
  weights: re-run any where that name was also a variable in your
  session
  ([\#392](https://github.com/ehrlinger/TemporalHazard/issues/392)).**
  On the formula interface,
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  did not look `weights` up in `data`. A name that was only a column of
  `data` failed with “object not found”, but a name that was both a
  column and a variable in the calling frame (`wc <- d$wc`, a leftover
  from an earlier step) silently used the variable, not the column, with
  no error and no warning. On a 40-row example with a unit-weight `wc`
  beside the intended column, the log-likelihood was -34.23592435
  instead of -33.53365357; the size of the error depends on how far the
  two vectors differ. `weights` is now looked up in `data` first, then
  the calling frame, as the vector interface (`time =`, `status =`)
  already did. [`stats::lm()`](https://rdrr.io/r/stats/lm.html) also
  looks in `data` first, but then in the formula’s environment, not the
  caller’s. When a name is both a column and a visible variable, the
  column is used and
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now warns, naming it, on both interfaces. If you see that warning, the
  fit may differ from one made by an earlier version. A name that is
  only a column, or only a variable, does not warn. Nor does the
  namespace or function name in a qualified call such as `base::abs(w)`,
  which is never looked up in `data`; that false warning had been raised
  on the vector interface since 1.2.2
  ([\#151](https://github.com/ehrlinger/TemporalHazard/issues/151)), and
  only the call’s own arguments are now checked. The warning’s advice
  now names the data frame the call passed, as in `d$w`. Since 1.2.2 the
  vector interface had advised `data$<name>`, which finds
  [`utils::data()`](https://rdrr.io/r/utils/data.html) rather than the
  data frame, so following it was an error. The warning reads the names
  written in the expression: a name chosen at run time, as in `get(nm)`,
  is resolved the same way, column first, as in
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html), but is not checked.
  That is not new; the vector interface has behaved so since 1.2.2. When
  the name is part of a larger expression, such as `(function(a) 1)(w)`
  or `{ w <- 1; w }`, the warning no longer says the column was used,
  because the expression may never read the name, may rebind it first,
  or may evaluate it elsewhere, as
  [`with()`](https://rdrr.io/r/base/with.html) does; it says instead
  that which value it read, if any, is not checked.

- **A masked argument with an empty index, such as `time = m[, 1]`, no
  longer fails when `data` is given.** Since 1.2.2,
  `hazard(time = m[, 1], status = s, data = d)` stopped with “invalid
  first argument”: the check for names that are both a column and a
  caller variable tried to look up the empty index as a name. It now
  skips it, on the vector interface and on the formula interface’s
  `weights = m[, 2]`.

- **A multiphase phase formula without an intercept no longer drops its
  first term
  ([\#303](https://github.com/ehrlinger/TemporalHazard/issues/303)).**
  `hzr_phase(formula = ~ 0 + age)` or `~ age - 1` fitted the phase
  without `age`, and `~ 0 + age + mal` without `age`, with no warning
  and no message. `~ 0 + age + grp`, for a factor `grp`, lost `age` and
  kept a column for every level of `grp`.
  [`predict()`](https://rdrr.io/r/stats/predict.html) repeated the same
  design, so its results agreed with the wrong fit. A phase has no free
  intercept of its own (its scale parameter plays that role), so such a
  formula now builds exactly the design of the same formula with an
  intercept: `~ 0 + age` fits as `~ age`, and factors are coded as they
  would be with the intercept present, not with a column per level.
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  now warns that the removal is ignored, once, when the phase is
  created. Refit a model whose phase formula had no intercept: its
  estimates will change. A formula that fits as before starts with an
  unordered factor, character or logical column under the default
  treatment contrasts, which already built the design of the formula
  with an intercept. An ordered factor, or any factor under other
  `contrasts`, is now coded as it would be with the intercept (for an
  ordered factor, `o.L` and `o.Q` rather than `om` and `oh`), so its
  coefficients change meaning. An interaction first, such as
  `~ 0 + g:age`, lost a column and now keeps it.

  The score test in
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  rebuilt the other phases of the model the old way, so once the fit was
  corrected they would have disagreed: a candidate’s score was computed
  against a design the model was not fitted with, silently when the
  column counts matched, and otherwise every candidate in the other
  phases could not be scored. It now builds them as the fit does, and
  declines to score (a score of `NA`) when a phase the step does not
  change rebuilds with different columns than the fit stored, as a model
  saved by an earlier version with such a formula can.

- **A model formula without an intercept now builds the design of the
  same formula with one, with a warning
  ([\#337](https://github.com/ehrlinger/TemporalHazard/issues/337)).**
  Every distribution carries its own intercept, its baseline parameter
  (the one the covariates add to). Without one in the formula,
  `Surv(time, dead) ~ 0 + grp` coded a column for every level of a
  factor `grp`, collinear with that parameter. A Weibull fit lost its
  standard errors (`Hessian not invertible`). A multiphase fit
  inheriting the design stopped 9.5 log-likelihood units below the fit
  with the intercept, with warnings but wrong estimates. The formula now
  fits as `Surv(time, dead) ~ grp`, and factors are coded as they would
  be with the intercept. The design therefore has one column fewer, from
  the first factor term: without an intercept R codes only the first
  factor with every level, and later factors keep their usual coding, so
  `~ 0 + f1 + f2` had `f1a f1b f1c f2y` and now has `f1b f1c f2y`. In a
  single-distribution fit that is one coefficient fewer in `theta`. In a
  multiphase fit, every phase that inherits the global design loses that
  column, so `theta` is one entry shorter for each such phase; a phase
  with its own `formula` is unaffected. To reuse a `theta` supplied for
  the old design, drop the first factor’s first-level coefficient from
  the global design, and from each phase that inherits it. Left
  unchanged, the fit stops: a single-distribution fit with a
  `non-conformable arguments` error, and a multiphase fit with an error
  naming both lengths and each phase’s count
  ([\#408](https://github.com/ehrlinger/TemporalHazard/issues/408)). A
  numeric term fits as before (`~ 0 + age` is `~ age`), apart from the
  new warning, which a
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  refit does not repeat. The phase-formula counterpart is
  [\#303](https://github.com/ehrlinger/TemporalHazard/issues/303).

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now refuse a `scope` under `direction = "backward"`
  ([\#343](https://github.com/ehrlinger/TemporalHazard/issues/343)).** A
  backward screen only drops terms the base model already has, and it
  never read `scope`. From `~ age + mal`, `scope = ~ age` still dropped
  `mal`, the variable left out of the scope, and a scope variable the
  base lacked was never tested. The result was the same as with no
  scope, and nothing said so. Such a call is now an error: pass the full
  model as the base and protect terms with `force_in`. In
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md),
  leave `scope` unset or empty (`~ 1`), since an empty scope offers
  nothing to enter and so agrees with a backward screen. In
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md),
  an unset `scope` means no screen at all, so pass an empty scope such
  as `~ 1` with `direction = "backward"` to run a backward screen on
  each replicate. Under `direction = "both"`, `scope` names what may
  enter; as in SAS, the drop half still considers every term in the
  model except those in `force_in` and those frozen by `max_move` before
  the iteration began.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  refuses the combination before seeding.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now refuses a selection argument passed without `scope`
  ([\#343](https://github.com/ehrlinger/TemporalHazard/issues/343)).**
  Without `scope` there is no screen, and `direction`, `criterion`,
  `slentry`, `slstay`, `max_steps`, `max_move`, `force_in` and
  `force_out` were ignored: `direction = "backward", force_in = "age"`
  returned a fixed-model bootstrap with every term at `pct = 100` and no
  message. A value other than the argument’s default is now an error, so
  a wrapper that passes the defaults on still works. Pass `scope` to
  screen, or omit the argument to refit the exact model. A value equal
  to the default is accepted whether or not it was passed: without
  `scope` it asks for nothing, and nothing reads it.

- **A two-sided `scope` formula is now an error in
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  ([\#343](https://github.com/ehrlinger/TemporalHazard/issues/343)).**
  Only the right-hand side was read, so `scope = com_iv ~ age + mal`
  screened `age` and `mal` and never tested `com_iv`, with no message.
  The error names the left-hand side. The same applies to each element
  of a multiphase `scope` list, and a list that names a phase twice,
  whose second entry was never read, is refused too.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now check `...` against what a candidate refit may take from it
  ([\#386](https://github.com/ehrlinger/TemporalHazard/issues/386)).**
  Both pass `...` on to every candidate refit, and
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  stores a name it does not declare without reading it. So a misspelled
  argument had no effect: `slentyr = 1e-6`, meant as `slentry`, ran the
  screen at the default `slentry = 0.30` and selected three variables
  where the intended threshold selects one, with no message. Other
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  arguments were no safer: a refit takes the response and `dist` from
  the base model, so `time_lower` was ignored on a formula fit and
  `dist` failed every candidate, and `weights` or `time_windows` changed
  the likelihood of the candidates but not of the base model they were
  compared with. Each is now an error naming the argument and, for a
  misspelling, the argument it was probably meant to be. `...` forwards
  `control`, including by an unambiguous abbreviation such as `contr`,
  and an `objective` equal to the base fit’s. A differing `objective`, a
  `control` that is not a list, a repeated argument and an ambiguous
  abbreviation are refused at entry rather than failing every candidate.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  checks before seeding, so a refusal leaves the random number stream
  untouched and names
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md).
  [`?hzr_stepwise`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  had also described `...` as unused, because the print method’s entry
  replaced it.

- **[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now refuses a multiphase phase formula with covariates when no `data`
  is supplied
  ([\#299](https://github.com/ehrlinger/TemporalHazard/issues/299)).**
  Such fits previously ignored the phase formula. On the vector
  interface (`time =`, `status =`) without `data`, a phase’s own formula
  was never evaluated: the phase took the global `x`, or no covariates
  at all, so `hzr_phase(formula = ~ mal)` fitted a model without `mal`,
  with no warning and no message. The call now stops with an error
  naming the phase and its formula, under `fit = FALSE` as well. Pass
  `data =` with the phase’s variables as columns, or use
  `hazard(Surv(...) ~ ..., data = ...)`. A phase with no formula is
  unaffected, and so is an intercept-only `~ 1` unless the call also has
  a global `x` with at least one column. Beside such an `x`, a `~ 1`
  phase is refused too: without `data` it silently took `x`, and with
  `data` it has no columns, so the same call gave two different models.
  Pass `data =`, use the formula interface, or drop `x`. A constant term
  such as `~ log(2)`, which builds a column only in `data`, is refused
  as well.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now refuses a fit saved by an earlier version whose phase formula was
  ignored this way
  ([\#299](https://github.com/ehrlinger/TemporalHazard/issues/299)).**
  Given `data`, every refit built the ignored formula’s columns into a
  model whose base never had them: a forward screen reported `ENTER age`
  over a final model that also carried the ignored `mal`, with no
  warning. The error names the phase and its formula. Refit the base
  model with `data =` and retry.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now also refuse a multiphase fit saved before 1.1.0 when they cannot
  tell whether its phase formula was used
  ([\#324](https://github.com/ehrlinger/TemporalHazard/issues/324)).**
  Such an object stores neither its data frame nor a record of which
  phases used their formulas. On the vector interface, a call that names
  `data = dd` reads the same whether `dd` was a data frame or `NULL`,
  and a `NULL` there meant the phase formula was ignored. A fit with a
  phase whose stored columns are the ones it would have inherited was
  let through, and a screen then credited the ignored formula’s columns
  to the candidate it was testing, with no warning. Such fits are now
  refused, naming the phase and its formula. This also refuses a fit
  that did use a phase formula whose columns are exactly the inherited
  ones: without the record the two cannot be told apart. The check turns
  on the stored data frame, not the version: a fit that kept
  `data$frame` (every fit from 1.1.0 on, unless that element was
  removed) is unaffected, and so is a call without `time =`. A call with
  `time =` is read as the vector interface even when it also passes a
  formula, so a wrapper’s `formula = fml` beside it is judged here too.
  Refit the base model with the current version, passing `data =`, and
  retry.

- **[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now stops when two design columns share a name**
  ([\#298](https://github.com/ehrlinger/TemporalHazard/issues/298)). A
  factor’s dummy columns are named `<factor><level>`, so a factor `g`
  with level `b` and a numeric column `gb` both produced a column `gb`.
  The fit ran without a word:
  [`coef()`](https://rdrr.io/r/stats/coef.html) carried two `gb` names,
  and [`predict()`](https://rdrr.io/r/stats/predict.html) on a one-row
  `newdata` returned two values. The check covers the global design, an
  `x` matrix passed to the vector interface, the design after
  `time_windows` expansion, and, when `fit = TRUE`, each phase formula
  of a multiphase fit. The error names the colliding columns. Unnamed
  columns of `x` are allowed, but not under `time_windows`: the
  expansion names each window’s column `<name>_w<k>`, so two unnamed
  columns both became `_w1`. A fit that used to run now stops: rename
  the numeric column, or rename the factor or change its levels
  ([`relevel()`](https://rdrr.io/r/stats/relevel.html), `levels<-`).

- **An [`offset()`](https://rdrr.io/r/stats/offset.html) term in a
  formula is now an error.**
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  used to drop it without a word:
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) leaves
  offsets out of the design and nothing read them back, so
  `Surv(time, status) ~ age + offset(z)` gave the same log-likelihood
  and the same coefficients as `Surv(time, status) ~ age`. **Fits
  written with an offset ignored it**
  ([\#297](https://github.com/ehrlinger/TemporalHazard/issues/297)). The
  global formula, every `hzr_phase(formula = )`, and a
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  formula or scope now stop and name the offending term. Offsets are not
  supported: how one should enter each phase of the additive multiphase
  hazard is an open modelling question, not yet decided.
  `stats::offset(z)` is not refused, because R reads it as an ordinary
  covariate, not an offset, and fits a coefficient for it.

- **`predict(newdata = )` now takes only the columns of the model’s
  `data` from `newdata`.** A term that uses row-level values kept
  outside `data` (a vector, matrix, list or environment in the formula’s
  environment, as in `~ zz` or `~ ext$z`) is refused, even when
  `newdata` supplies the object, with an error naming the term
  (`term 'zz' of the model ...`)
  ([\#409](https://github.com/ehrlinger/TemporalHazard/issues/409)).
  Such a term cannot be rebuilt for new rows. Move the variable into
  `data` as a column and refit. When the term’s values simply do not
  line up with `newdata`’s rows, the error says so and gives both
  causes, since a length-changing function of a `data` column, such as
  `I(unique(age))`, reaches the same check. An error raised by your own
  code inside a term reaches you unchanged, with its own class and
  message, even when a different term is row-mismatched – unless it
  comes from a
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html) or
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) call
  inside that term, which is read as the design build’s own failure and
  replaced by the naming error. Before, a supplied `zz` or matrix `M`
  was used, but a missing or list-held one was silently read from the
  fitting rows (see Bug fixes). Formula constants, such as `cutoff` in
  `I(age > cutoff)` and spline knots, are unaffected. A fit saved by an
  earlier version without its data still takes such a variable from
  `newdata`, since it cannot tell it from a column.

- **`hazard(fit = TRUE)` without `theta` is now an error for the
  single-distribution models.** For `dist = "weibull"`, `"exponential"`,
  `"loglogistic"` and `"lognormal"`, the optimizer ran only when `theta`
  was supplied, so a call that left it out returned an unfitted object –
  `NULL` coefficients, an `NA` objective – with no error and no warning.
  [`print()`](https://rdrr.io/r/base/print.html) gave no sign of it. The
  call now stops and asks for starting values, as it does for a
  zero-length `theta`, which used to fail inside
  [`optim()`](https://rdrr.io/r/stats/optim.html) with a message that
  did not name the cause. `dist = "multiphase"` is unaffected: it
  assembles its own start from `phases`. `fit = FALSE` without `theta`
  still builds an unfitted model.

  Code that relied on the old behaviour was getting no fit. Two tests in
  this package were: they compared `NULL` coefficients with `NULL`
  coefficients, so the counting-process equivalence and epoch-split
  invariance they claimed for the Weibull were never checked. Both now
  fit, and both pass.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  no longer drops phase covariates that follow a `/` option
  ([\#342](https://github.com/ehrlinger/TemporalHazard/issues/342)).**
  SAS attaches `/ options` to one covariate at a time, so
  `EARLY AGE, MAL/I, OPMOS;` is three covariates. The translator cut the
  list at the first `/`, fitted `~AGE + MAL`, and recorded only that
  phase options were deferred, not that `OPMOS` was gone. Each covariate
  now keeps its own options: `/E` (`EXCLUDE`) leaves it out of the
  model, as `PROC HAZARD` does without a `SELECTION` statement; `/I` and
  `/S` leave it in; and a per-variable `MOVE=` or `ORDER=`, or any other
  option, is recorded in `$untranslated` under the variable’s name.

  Two related fixes. A second `EARLY`, `CONSTANT` or `LATE` statement
  for the same phase now adds to that phase’s covariates rather than
  replacing them. A covariate named twice in a phase is one parameter,
  as in `PROC HAZARD`, whose last mention sets its starting value and
  options; within one statement it used to put two starting values in
  `theta` for one column, shifting every later one.

  A `SELECTION NOSTEPWISE` (or `NOSW`) job is no longer read as no
  screen at all. It was translated to a plain fit with every candidate
  in the model, but `PROC HAZARD` still screens, forward only, with each
  candidate starting out of the model; it now translates as a
  forward-only screen (see the `SELECTION` entry under New features).

  A phase variable that is not in the fitted model (an `/E` variable, or
  a covariate of a phase the job does not select) still deletes its
  missing rows in `PROC HAZARD`, which
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  cannot do for a variable it never sees, so the translated status chunk
  now stops when such a variable is missing and asks for those rows to
  be dropped.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now emits a [`stop()`](https://rdrr.io/r/base/stop.html) in place of
  the fit when a `PARMS` statement builds no phase it could use.**
  Operands the translator could not read (a template’s `MUE=?`, or
  `MUE = 0.2` written with spaces around `=`, which `PROC HAZARD`
  accepts) are recorded in `$untranslated`, but the fit chunk used to be
  emitted anyway, as `hazard(fit = TRUE, theta = c())` under the default
  Weibull. That chunk rendered an unfitted object, and would now fail on
  the error above with a message about `theta` that does not name the
  real cause. The emitted [`stop()`](https://rdrr.io/r/base/stop.html)
  names it. This is a limit of the translation, not a `PROC HAZARD`
  refusal, so it is kept apart from the existing “selects no phase”
  stop.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  no longer writes `CONDITION=` or `QUASI` into
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)’s
  `control`
  ([\#384](https://github.com/ehrlinger/TemporalHazard/issues/384)).**
  They were emitted as `condition` and `method`, which
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  never reads, so the translation counted two options as mapped while
  they did nothing. No fit changes. Both are now recorded in
  `$untranslated` with the reason. `CONDITION=` stops `PROC HAZARD`’s
  optimizer when its Hessian approximation becomes too ill-conditioned,
  and
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  has no such stop; it warns about the final Hessian instead; a
  `CONDITION=` outside 3 to 14, which `PROC HAZARD` itself ignores, is
  recorded as such. `QUASI` chooses `PROC HAZARD`’s optimizer, and
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  has no choice to make: it fits by BFGS, a quasi-Newton method, after a
  Nelder-Mead warm-up in some multiphase fits.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now emits a [`stop()`](https://rdrr.io/r/base/stop.html) in place of
  the fit when a job has no `DATA=` and a phase has covariates
  ([\#311](https://github.com/ehrlinger/TemporalHazard/issues/311)).** A
  phase’s covariates are evaluated only in `data`, and such a job’s fit
  chunk has none, so
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  stopped with advice to pass `data =`, an argument the SAS job never
  had. Before the refusal above
  ([\#299](https://github.com/ehrlinger/TemporalHazard/issues/299)) the
  same chunk fitted the phase without its covariates. The job is now
  recorded in `$untranslated` with the reason, and the emitted
  [`stop()`](https://rdrr.io/r/base/stop.html) says to add `DATA=` and
  translate again. A job with no `DATA=` and no phase covariates still
  translates to a fit, unless it has a `SELECTION` statement (see the
  next entry).

- **The no-`DATA=` refusal
  ([\#311](https://github.com/ehrlinger/TemporalHazard/issues/311))
  counts every variable a phase statement names, not only the covariates
  of the base model
  ([\#160](https://github.com/ehrlinger/TemporalHazard/issues/160)).** A
  `SELECTION` job withholds its candidates from the base model, so a
  refusal reading only the base model could not see them. When the job’s
  `SELECTION` could not be run anyway (`FAST`, say), that reason is
  recorded in `$untranslated` beside the `DATA=` one, so adding `DATA=`
  does not reveal a second refusal. A `SELECTION` job with no `DATA=` is
  refused even if its phase statements name no variable, because a
  screen refits every candidate from `data`. **This widens
  [\#311](https://github.com/ehrlinger/TemporalHazard/issues/311) on
  purpose.** A job with no `DATA=` is now refused, with or without
  `SELECTION`, when its only phase variables are any of these:

  - excluded with `/E`;
  - on a `LATE` statement when `PARMS` has no `MUL`;
  - on a `CONSTANT` statement when `PARMS` has no `MUC`;
  - on an `EARLY` statement when `PARMS` has no `MUE`.

  **Such jobs used to translate.** Their missing-value guard then read
  those variables from whatever environment rendered the document. The
  refusal names the variables rather than claiming a phase has
  covariates.

- **`predict(newdata = )` matches covariates by name, so `newdata` with
  other names now stops.** A fit made through the vector interface with
  a named `x`, say `x = cbind(age = , mal = )`, needs `newdata` columns
  called `age` and `mal`. Before,
  [`predict()`](https://rdrr.io/r/stats/predict.html) matched any names,
  or a bare matrix, to the coefficients by position. That was right only
  when the order happened to agree, and nothing said when it did not
  ([\#267](https://github.com/ehrlinger/TemporalHazard/issues/267)).
  Code that passed such `newdata` now gets an error naming the missing
  columns: rename the columns to match `x`. A fit made with an unnamed
  `x` still matches by position. A formula fit saved by an earlier
  version stored no formula design;
  [`predict()`](https://rdrr.io/r/stats/predict.html) rebuilds it (see
  below), and a fit whose design it cannot rebuild is matched on its
  design-matrix columns: a factor must be given as `grpyoung` and a
  transform as `log(age)`. Refit it to give the formula’s variables
  instead.

- **A formula fit saved by an earlier version is matched by name, as a
  new fit is.** Such a fit stored no formula design, so
  `predict(newdata = )` rebuilds it from the fit’s stored formula and
  data frame, and uses it only if it reproduces the fitted design matrix
  exactly: the same columns with the same values. The fit then takes the
  formula’s variables (`grp = "old"`), ignores unused columns, and lets
  a variable win over a contradicting design column, all as a new fit
  does
  ([\#301](https://github.com/ehrlinger/TemporalHazard/issues/301)). One
  value changes with it: `newdata` giving a numeric variable and a
  column built from it, such as `age` and `I(age^2)` at the
  design-column means, is now rebuilt from `age`, as for a new fit,
  where its columns used to be taken as given. The design is not rebuilt
  for a 1.0.3-era fit, which kept no data frame; for a formula that no
  longer reproduces the fit; for one computed in the call
  (`as.formula(...)`), which would be re-run; and for a formula that
  uses anything but the data’s columns and a short list of R’s own
  design functions (arithmetic and comparisons,
  [`I()`](https://rdrr.io/r/base/AsIs.html),
  [`log()`](https://rdrr.io/r/base/Log.html),
  [`exp()`](https://rdrr.io/r/base/Log.html),
  [`sqrt()`](https://rdrr.io/r/base/MathFun.html),
  [`abs()`](https://rdrr.io/r/base/MathFun.html),
  [`pmin()`](https://rdrr.io/r/base/Extremes.html),
  [`pmax()`](https://rdrr.io/r/base/Extremes.html),
  [`c()`](https://rdrr.io/r/base/c.html),
  [`factor()`](https://rdrr.io/r/base/factor.html),
  [`relevel()`](https://rdrr.io/r/stats/relevel.html),
  [`scale()`](https://rdrr.io/r/base/scale.html),
  [`poly()`](https://rdrr.io/r/stats/poly.html),
  [`splines::ns()`](https://rdrr.io/r/splines/ns.html) and
  [`splines::bs()`](https://rdrr.io/r/splines/bs.html)). A constant such
  as `k` in `I(age > k)`, a function of the user’s, or even `pi` could
  have changed since the fit without changing the fitted rows, so it is
  not trusted; a number written into the formula, as in `I(age > 50)`,
  is. For these, `newdata` with columns other than the design columns
  and `time` is refused, with
  `This fit was saved by an earlier version of TemporalHazard, without a stored formula design, ...; it also has '...'. Refit the model with the current version, or pass only the design columns.`
  Without a design nothing can tell such a column from a formula
  variable that contradicts a design column, which would otherwise be
  ignored silently. Before, such a column made the positional match
  fail, so this is as loud as it was
  ([\#272](https://github.com/ehrlinger/TemporalHazard/issues/272)).

- **`predict(newdata = )` stops when `newdata` gives some of the
  formula’s variables beside the fitted design columns, with others
  missing.** Say a fit of `~ age + grp + sex`, with `newdata` holding
  `grp = "old"`, `grpyoung = 1` and `sexM = 0` but no `sex`. That used
  to return a value, and silently the wrong one: the design columns were
  used, and the `grp` it was given was ignored. It now stops with the
  error
  `'newdata' gives the formula variable(s) 'grp' but lacks 'sex', while carrying the fitted design columns. Give all of the formula's variables, so the design can be rebuilt from them.`
  Pass all of the formula’s variables (here `age`, `grp` and `sex`), or
  the design columns alone (`age`, `grpyoung`, `sexM`). A numeric
  covariate such as `age` is both a variable and a column, so it makes a
  mix only when another column is built from it, as in `~ age * grp` or
  `I(age^2)`: a changed `age` would leave those columns stale. The
  wrong-answer fix itself is under Bug fixes
  ([\#272](https://github.com/ehrlinger/TemporalHazard/issues/272)).

- **`predict(newdata = )` stops for the time-based predictions of a
  model with a covariate named `time`.** In `newdata` the column `time`
  is the prediction time for `"survival"`, `"cumulative_hazard"`, every
  multiphase type and any fit with `time_windows`, so such a covariate
  could not be given its own value. When it was the only covariate it
  was dropped, and the prediction silently came back at the baseline: a
  Weibull fit of `~ time` gave 0.1414 where the covariate made it
  0.1420. Beside other covariates, the one column served as both, so the
  covariate was always set to the prediction time. A formula constant
  named `time`, as in `I(age > time)`, was replaced the same way,
  because a formula looks its symbols up in `newdata` first. None of
  this gave an error. These calls now stop and ask for the variable to
  be renamed and the model refitted, whether it is in the global
  formula, a named `x` or a multiphase phase formula. For a
  single-distribution model,
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  and
  [`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  pass the fitted design columns, which are used as they are, so they
  stop only for a design column named `time` itself, which follow-up
  time used to overwrite silently. For a multiphase fit they use the
  fitted per-phase designs and re-evaluate no formula, so a `time`
  variable does not stop them there. Nor does a phase formula that the
  fit did not use: a vector-interface fit ignores one. `log(time)`, a
  constant such as `I(age > time)` and a list element such as `cfg$time`
  do not stop them. In the global formula, neither does a value that
  [`scale()`](https://rdrr.io/r/base/scale.html) stored at fit time, in
  [`predict()`](https://rdrr.io/r/stats/predict.html) either. A phase
  formula is re-evaluated as written, so a `time` constant there stops
  even inside [`scale()`](https://rdrr.io/r/base/scale.html).
  `"linear_predictor"` and single-distribution `"hazard"` have no
  prediction time, so they read a `time` column as the covariate, now
  also when it is the only one (it used to stop with “Predictors are
  required”). They refuse only a `time` constant that a `time` column in
  `newdata` would mask.
  [`predict()`](https://rdrr.io/r/stats/predict.html) without `newdata`
  is unaffected
  ([\#270](https://github.com/ehrlinger/TemporalHazard/issues/270)).

- **A multiphase formula that names a phase as a function is now an
  error**
  ([\#275](https://github.com/ehrlinger/TemporalHazard/issues/275)).
  `hazard(Surv(int_dead, dead) ~ constant(age), dist = "multiphase", phases = ...)`
  read `constant(age)` as a phase-scoped term, then replaced the whole
  right-hand side with `~ 1`, and nothing sent the term to its phase.
  The fit converged without an `age` coefficient, with no error and no
  warning.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now stops, names the phase or phases it found, and points to
  `hzr_phase(..., formula = ~ var)`, which is where a phase’s covariates
  belong. Code that relied on the old behaviour was fitting a model
  without those covariates; drop the terms from the formula to keep that
  model, or move them into
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  to get the one the formula described. Formulas that call an ordinary
  function such as [`log()`](https://rdrr.io/r/base/Log.html), and plain
  global covariates, are unaffected.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now refuses a fit whose formula uses a per-row variable that is not a
  column of its `data`**
  ([\#278](https://github.com/ehrlinger/TemporalHazard/issues/278)).
  Replicates resample the rows of `data`, so such a variable was held
  fixed while the rows moved under it. The interval was wrong, and every
  replicate still reported success, with no warning: on `avc`, a copy of
  `age` kept outside `data` gave an interval that excluded its own
  estimate. The check covers the response, the covariates of the global
  and phase formulas, and a select-mode `scope`, and reads variables
  from the terms, so `log(age)` needs only the column `age`. A constant
  outside `data`, such as `pi`, a cutoff or a knots vector, is still
  allowed. The error names the variables; add them to `data` and refit.
  A scope variable that only the scope formula’s own frame can see,
  which the refits could never test, is refused the same way. So is a
  vector-interface fit whose design matrix was passed directly as `x`:
  it was re-evaluated without resampling in every replicate, or in
  select mode dropped from the candidate refits, so all of them
  succeeded and the interval was wrong.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now refuses a base fit written as `Surv(...) ~ .`**
  ([\#279](https://github.com/ehrlinger/TemporalHazard/issues/279)). It
  read the base model’s terms without the data, which cannot expand `.`,
  and treated the failure as a model with no terms: the screen reported
  zero steps, which looks the same as finding nothing to drop. It now
  stops before printing anything and asks for the base model’s terms to
  be written out. A `scope` of `~ .`, which used to give a screen with
  no candidates, stops the same way, and so does a multiphase base fit
  whose global formula uses `.` while a phase has no formula of its own
  and so inherits it. A screen whose base model has its terms written
  out is unchanged, as is a multiphase screen in which every phase has
  its own formula.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now refuses a vector-interface multiphase fit whose phases inherit a
  design matrix passed directly as `x`**
  ([\#284](https://github.com/ehrlinger/TemporalHazard/issues/284)). A
  phase with no formula of its own uses that `x`, and a candidate refit
  had no terms to rebuild it from, so every refit dropped its columns
  from every such phase: on `avc`, entering `mal` into one phase took
  `age` out of both, and the log-likelihood fell from -196.44 to -202.17
  while the step table reported a plain “enter”. The only warning blamed
  a refit that “did not converge”. The screen now stops before printing
  anything. Give each phase its covariates with
  `hzr_phase(formula = ~ ...)`, with the columns in `data`; a fit whose
  phases all have their own formulas is unaffected. It refuses the same
  way when a phase the screen can step inherits time-varying
  coefficients (`time_windows`), which rebuilding the phase from its
  terms would fit as one constant effect, or a term that expands to more
  than one column, such as a factor with more than two levels or
  [`poly()`](https://rdrr.io/r/stats/poly.html), which a step cannot add
  or drop as one coefficient. Both used to change the phase’s design
  without a word. A forward screen steps only the phases its `scope`
  names, so an inheriting phase outside the scope is left alone; a
  backward or two-way screen can drop from any phase.

- **An entry time after the exit time is now an error, and
  `time_lower = time` now means “no entry” in every family**
  ([\#253](https://github.com/ehrlinger/TemporalHazard/issues/253)). On
  a row with status 0 or 1, `time_lower` is the counting-process entry
  time when `0 < time_lower < time`.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  used to warn when `time_lower >= time` on such a row and fit anyway,
  and each family then did something different. Multiphase returned a
  “log-likelihood” of +47915.76 with `converged = TRUE` on the AVC data.
  The Weibull read the rows as entering at time 0, and the other three
  families ignored `time_lower` altogether.

  - `time_lower > time` on a status 0/1 row now stops, as SAS HAZARD
    rejects a start time after the exit time (error `SETCOE960`).
  - `time_lower == time` on a status 0/1 row is read as no entry time,
    with no warning, in all five families. This is the mixed-interval
    layout, where exact and right-censored rows carry
    `time_lower = time` and only interval-censored rows (status 2) carry
    a real lower bound. It was already the Weibull rule; multiphase used
    to degenerate on it.
  - `time_lower = 0` still means no entry time.
  - Rows with `time_lower == time > 0` beside rows with a genuine entry
    time now stop. In counting-process data they are zero-length epochs,
    which
    [`hzr_repeated_events()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_repeated_events.md)
    can emit; read as “no entry”, each would be charged its full
    cumulative hazard from time 0.

- **`"time"` is now a reserved phase name, like `"total"`**
  ([\#224](https://github.com/ehrlinger/TemporalHazard/issues/224)). The
  decomposed output of `predict(decompose = TRUE)` starts with a `time`
  column holding the prediction times, then adds one column per phase
  under the phase’s name. A phase called `time` therefore overwrote the
  requested times with its own cumulative hazard, and the times were
  lost with no error.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  and
  [`hzr_theta_names()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_theta_names.md)
  now stop on a phase named `time`, before any fitting, and ask for a
  different name. Rename the phase; nothing else about the model
  changes.

- **[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now stops on zero observations**
  ([\#231](https://github.com/ehrlinger/TemporalHazard/issues/231)).
  Given a `time` of length 0, or a formula whose `data` has no rows,
  every distribution returned a `hazard` object anyway, and with
  `fit = TRUE` it reported `converged = TRUE`. The warnings were about
  the Hessian (`rcond = 0`, not invertible), which read as a
  conditioning problem rather than as no data. The call now errors
  before any fitting, under `fit = FALSE` as well. The same holds when
  no row contributes to the likelihood: every row has weight 0, or is
  right-censored at time 0, where the cumulative hazard is

  0.  Such a fit came back converged at its starting values with an
      objective of 0. Check that the data frame, or the subset passed to
      `data`, has rows, and that some row with positive weight is an
      event or is followed past time 0.

- **[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now stops on a status code other than -1, 0, 1 or 2**
  ([\#231](https://github.com/ehrlinger/TemporalHazard/issues/231)).
  Every likelihood branches on those four codes, so a row coded anything
  else fell through all of them and contributed nothing, with no
  warning. The likeliest way in was
  `survival::Surv(type = "interval")`’s own codes passed as a plain
  vector, where 3 means interval-censored: those rows were silently
  dropped, and data coded only that way returned its starting values
  with `converged = TRUE`. The error names the rows. Pass a `Surv`
  object as the response, or as `status`, and it is translated. A
  character or factor `status` is refused too: it passed as text, and
  the exponential, Weibull, lognormal and log-logistic fits then
  returned their starting values as a converged fit. A logical `status`
  is still accepted. A classed numeric such as
  [`bit64::integer64`](https://bit64.r-lib.org/reference/bit64-package.html),
  which `data.table::fread()` and `arrow` produce, is now read as its
  values in `time`, `status`, `time_lower`, `time_upper` and `weights`,
  and as a column of `data`, where
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) and the model
  formulas read it. Before, those fits read its stored bits and returned
  their starting values as converged.

- **A forward candidate whose refit adds no design column of its own is
  now a recorded refit failure, not an error out of
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  ([\#442](https://github.com/ehrlinger/TemporalHazard/issues/442)).**
  Under `"wald"` and `"aic"`,
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  used to stop with an error (“added no design-matrix column”, or “does
  not add a column” when the refit only changes the parameterisation).
  It now issues a warning, adds the candidate to
  `$criteria$refit_failures` with the refusal as its reason in
  `$criteria$refit_failure_reasons`, and the screen goes on, as
  `"score"` already did. Code that caught the error with
  `tryCatch(..., error = )` will no longer see it; read
  `$criteria$refit_failures` instead.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)’s
  `$steps$variable` records the model’s term label on every row
  ([\#449](https://github.com/ehrlinger/TemporalHazard/issues/449)).**
  An entry row used to carry the name as the `scope` wrote it and a drop
  row the [`terms()`](https://rdrr.io/r/stats/terms.html) label, so a
  non-syntactic column `_X1` entered as `_X1` and left as `` `_X1` ``,
  and a literal column `age:mal` entered under the interaction’s
  spelling `age:mal`. Every row now uses the label, whatever form the
  `scope` took. For a syntactic name the label is the name, so nothing
  changes; code that matched an entry row of a non-syntactic column by
  its bare name should match the backquoted label instead.

### New features

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  records what a pin resolved to, beside what was asked for
  ([\#451](https://github.com/ehrlinger/TemporalHazard/issues/451)).**
  `$scope$force_in` and `$scope$force_out` list the caller’s own
  strings. `$scope$unresolved` has recorded the names that matched
  nothing since
  [\#442](https://github.com/ehrlinger/TemporalHazard/issues/442), but
  nothing recorded what the names that *did* match resolved to, so a
  saved result could not say whether `"_X1"` pinned the column `_X1` or
  a model term spelled that way. The results now also carry
  `$scope$force_in_resolved` and `$scope$force_out_resolved`, the
  identities those names resolved to: a bare `"_X1"` is recorded as
  given in the first and as `` "`_X1`" `` in the second, and a name that
  resolved to nothing is absent from the second entirely. Nothing is
  renamed or removed, and the as-given fields are unchanged. The
  resolved fields hold the resolved names **only**; the frozen set is
  not merged into them, since `$scope$frozen` already records it and
  merging would list variables the caller never named. Resolving is not
  applying: `force_in` names variables that must *remain* in, so a name
  that resolves to a variable the model does not contain is recorded as
  resolved and still pins nothing.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now says when `PROC HAZARD` rewrote a shape operand before fitting,
  instead of emitting the rewritten value silently.** Under `FIXGE2` or
  `FIXGAE2` with `WEIBULL`, `SETG3` moves the late shape onto the
  constraint before the fit (`setg3.c:449-467, :827`), so a job written
  `ALPHA=2 GAMMA=5 ETA=1 FIXGAE2 WEIBULL` is fitted by `PROC HAZARD` at
  `ALPHA=2.5`, not at the 2 on the statement. The translation already
  emitted `alpha = 2.5`, the model `PROC HAZARD` fits, but said nothing,
  so a reader comparing the emitted call against the job saw a value
  they had not written and no reason for it. Such a rewrite is now
  recorded, naming the operand and both values (`ALPHA=2 -> 2.5`).

  **No fit changes.** The emitted call is the same on both sides; what
  is new is the row and the “untranslated construct(s)” warning that
  goes with it. A job that translated cleanly and reported no rows may
  now report one.

- **A fit now records why its gradient test was not run, not merely that
  it was not**
  ([\#351](https://github.com/ehrlinger/TemporalHazard/issues/351)).
  SAS/C HAZARD accepts an optimum only when the relative gradient is
  small enough, and every fit reports that test in
  `fit$fit$rel_gradient`. `NA` there has always meant “not evaluated”,
  never a pass – but it did not say why, and “not evaluated at the
  estimates” on its own reads like a failure the fit is declining to
  name. It usually is not one. Under Conservation of Events the test is
  computed by differencing the log-likelihood, so a point the difference
  needs can fall outside the region where the likelihood is finite while
  the estimates themselves are sound. Reading that as a failure would
  condemn a good fit. The reason is now recorded in
  `fit$fit$rel_gradient_reason` – `NA_character_` when the test did run
  – and [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) append it, so the
  routes to a missing result are told apart from each other and from a
  test that ran and failed. A test that ran still reports “met” or “not
  met” exactly as before.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now translates a `SELECTION` statement into an
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  call**
  ([\#160](https://github.com/ehrlinger/TemporalHazard/issues/160)).
  Such a job used to emit a
  [`stop()`](https://rdrr.io/r/base/stop.html): the refit path needed a
  formula-interface base fit, so every candidate refit would have failed
  and the screen would have reported zero steps, which reads exactly
  like “nothing met `slentry`”. The refit is phase-aware now, so the job
  translates into two chunks, the shape-fixed base fit and the screen,
  carrying the job’s own candidates, per-variable flags and thresholds:
  a bare phase variable is a candidate offered through `scope` and
  withheld from the base model, `/S` starts in the model, `/I` becomes
  `force_in`, and `/E` appears nowhere. `PROC HAZARD`’s defaults are
  always written out (`SLE` 0.3, `SLS` 0.2, or 0.05 under `BACKWARD`),
  so the call never inherits a different default from
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md).
  A `BACKWARD` job gets no `scope` and a base carrying every candidate,
  which is where `PROC HAZARD` starts one.

  **The screen may select a different model than `PROC HAZARD` did**,
  and the rendered document says so in a callout above the chunk:
  `PROC HAZARD` uses approximate variances during selection, which the
  entry statistic here reproduces (except for a candidate refitted
  because its information is indefinite) but the Wald removal tests do
  not, and `force_in` is keyed by variable name across phases where
  SAS’s `/I` holds a variable in one phase. Read the result as this
  package’s screen of the job’s candidates, not as a reproduction of the
  SAS run.

  **`ROBUST` and `SEMIROBUST` translate: they choose an optimizer, not a
  variance.** In `PROC HAZARD` they select the algorithm for the
  stepwise step (quasi-Newton, started by steepest descent or from the
  Hessian), not the variance. The option is recorded in `$untranslated`,
  and the screen uses this package’s own optimizer. A different
  optimizer takes a different path, and on a multimodal likelihood it
  can reach a different optimum. They appear on 90.5% of the `SELECTION`
  statements in the production corpus, so this is the common case.

  **What is refused, so you can tell in advance which of your jobs are
  covered.** A `SELECTION` this translator cannot run faithfully emits a
  [`stop()`](https://rdrr.io/r/base/stop.html) rather than a screen:
  `FAST` (a different search), `MAXVARS` (caps the selected set),
  `RESTRICT` (constrains which variables may be selected), a
  per-variable `MOVE=` or `ORDER=`, and a variable held by `/I` in one
  phase but movable in another (`force_in` is not phase-keyed, so it
  would be pinned in both). On the reference corpus **2 of 4 `SELECTION`
  jobs translate**; the two refusals are a cross-phase `/I` and a
  `RESTRICT` statement.

  **The screen can re-enter a variable `PROC HAZARD` would keep out.**
  `PROC HAZARD`’s `MOVE` limit counts a variable’s *deletions*,
  separately for each phase, and at its default of 1 a variable removed
  from a phase can never return to it.
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)’s
  `max_move` counts entries and exits together across every phase and
  lets a removed variable re-enter. The two are not the same quantity,
  so the emitted call carries no `max_move`, `MOVE=` is recorded in
  `$untranslated`, and the callout names the difference. On the one
  reference job that translates, an unbounded screen re-entered five
  variables `PROC HAZARD` would have kept out.

- **[`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
  evaluates a model at parameters you supply
  ([\#144](https://github.com/ehrlinger/TemporalHazard/issues/144)).** A
  parity check needs the likelihood at another program’s converged
  estimates, evaluated by this package’s own likelihood, and there was
  no way to ask for it. `hzr_evaluate(object, theta)` returns the
  log-likelihood of the model’s data at `theta`, for a fitted model or
  one built with `fit = FALSE`, and with `times` (multiphase only) the
  hazard and cumulative hazard there for a covariate-free subject. The
  result is not a fit and does not read as one: it carries no standard
  errors, no convergence status and no covariance, and
  [`print()`](https://rdrr.io/r/base/print.html) says so on its first
  line. A phase built with `hzr_phase(constraint = )` has its derived
  shape re-derived here, as the fit re-derives it, so a contradictory
  value passed in `theta` is replaced rather than used as given. At a
  fitted model’s own estimates it returns that fit’s objective, under
  Conservation of Events too, since the fit’s objective is recomputed at
  the estimates it returns
  ([\#362](https://github.com/ehrlinger/TemporalHazard/issues/362)),
  except where the fit warns that it could not. A `theta` the likelihood
  cannot evaluate gives `-Inf`, with a warning of class
  `"hzr_evaluate_not_finite"`, for every distribution: the
  single-distribution likelihoods return `+Inf` internally for such a
  `theta`, and it used to reach you as `logLik = Inf`, the best possible
  fit (for example, an exponential model on `avc` at `theta = 800`).

- **[`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  can derive one late-phase shape from the others
  ([\#325](https://github.com/ehrlinger/TemporalHazard/issues/325)).**
  The new `constraint` argument covers SAS/C’s two late-phase
  constraints:

  - `"alpha_gamma_eta"` holds `alpha = gamma * eta / 2` (`FIXGAE2`);
  - `"eta_gamma"` holds `eta = 2 / gamma` (`FIXGE2`).

  The derived shape is recomputed from the others at every step of the
  fit. It is not estimated, and it cannot be fixed. A value supplied for
  it, through
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  or in `hazard(theta = )`, is replaced with a warning when it differs.
  Its standard error is the delta-method one, so
  [`predict()`](https://rdrr.io/r/stats/predict.html) confidence limits
  carry its uncertainty;
  [`summary()`](https://rdrr.io/r/base/summary.html) shows it but does
  not test it against zero.

  Before this,
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  recorded both flags as untranslated but still emitted a runnable fit,
  which estimated the derived shape freely. That is a different model.
  On a production `FIXGAE2` job it came out 2 log-likelihood units above
  the SAS fit, with shapes 2 to 4 times SAS’s and a Hessian that was not
  positive definite. The translator now maps both flags onto
  `constraint` for a `WEIBULL` late phase, following the rules in
  `setg3.c`. That job now reproduces PROC HAZARD’s log-likelihood and
  estimates to about 2e-5. Other combinations of the flags stay recorded
  as untranslated, with the reason:

  - either flag without `WEIBULL`;
  - both flags together;
  - a combination PROC HAZARD refuses (`SETG3990`, `SETG31000`).

- **Every fit now says what it did not do**
  ([\#242](https://github.com/ehrlinger/TemporalHazard/issues/242),
  following
  [\#197](https://github.com/ehrlinger/TemporalHazard/issues/197)). A
  `hazard` object carries `degraded`, the steps the fit did not perform,
  and `degraded_causes`, the reason for each.
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) always show them as
  a “Not done in this run” block, and the block reads “none” when
  nothing was lost: a line that appears only on bad news cannot be told
  from one that was never written. Five steps are recorded:

  - fitting itself: `fit = FALSE`, or a fit imported from SAS output;
  - standard errors, naming whether numDeriv was missing,
    [`numDeriv::hessian()`](https://rdrr.io/pkg/numDeriv/man/hessian.html)
    failed, or the Hessian was non-finite or singular, and, when a
    covariance was computed, which estimated parameters were left
    without a usable variance;
  - the variance of the phase that Conservation of Events conserves;
  - the weak-direction check;
  - Conservation of Events itself.

  The block replaces two notes that could name the wrong cause: “not
  examined for a weakly identified direction” and “standard errors
  unavailable; the Hessian could not be inverted”. `fit$fit$weak` keeps
  its meaning, and is `NA` exactly when `"weak_direction_check"` is
  listed. An object saved by an earlier version prints “not recorded”
  rather than “none”.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  translates a `%repeat` call** into
  [`hzr_repeated_events()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_repeated_events.md)
  ([\#241](https://github.com/ehrlinger/TemporalHazard/issues/241)),
  renaming its outputs to the names the job gives them so the job’s fit
  reads them. The macro’s input is still the reader’s to supply. Any
  step between the macro and the fit that names the macro’s output, or
  uses a macro variable that might, stops the document with the step
  quoted, rather than fitting data the job changed; a plain `PROC SORT`
  is the one step let through. A step that changes the output without
  naming it, such as a macro that writes it internally, is not detected.

### Bug fixes

- **A row at time 0 is now dropped before fitting, as PROC HAZARD drops
  it
  ([\#374](https://github.com/ehrlinger/TemporalHazard/issues/374)).**
  An EVENT at time 0 made the lognormal and loglogistic fits return the
  optimizer’s `-1e10` clamp, and the exponential fit
  `log(.Machine$double.xmax)`, each with `converged = TRUE` and no
  warning: a value that is not a likelihood. PROC HAZARD never fits such
  a row. It deletes any observation with `TIME <= 0` at input, whatever
  its status (`hazard/src/hazard/readt.c:12-14`), and notes the count.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now does the same, with a warning (class `"hzr_time_zero_dropped"`),
  and records the count and the rows’ positions in `fit$data`. The time
  tested is the row’s upper bound, PROC HAZARD’s `TIME`: `time` for an
  exact or right-censored row, `time_upper` for a left- or
  interval-censored one. A lower bound or entry time of 0 is admissible,
  as PROC HAZARD admits it, so an interval opening at 0 is still fitted,
  as left censoring
  ([\#341](https://github.com/ehrlinger/TemporalHazard/issues/341)).
  Right-censored rows at 0 contributed nothing to the likelihood, so
  those fits keep their estimates but now report the smaller row count.
  The fit is built on the retained rows only, response and design alike,
  as if the dropped rows had not been given: `scale(age)` uses the
  retained rows, and so does every function that later rebuilds the
  model from the fit (the score test,
  [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md),
  and the refits in
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)),
  so they agree with it. Two inputs cannot be rebuilt that way and are
  refused, with a message naming the cause: a response whose values
  change once the rows are dropped, such as
  `Surv(time - min(time), status)`; and a formula, global or a phase’s,
  that reads a per-row value from outside `data`.
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  given the data frame used for the fit drops the same rows, but only
  when both the retained and the dropped rows match it. If every row is
  at time 0,
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  stops with nothing left to fit. An `x` or `weights`, or a `data` that
  a formula reads row by row, whose length differs from `time`’s is
  refused before any row is dropped; one that was short by exactly the
  number of rows at time 0 used to be accepted and fitted against the
  wrong rows. A `data` used only to look names up need not match.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now reports the starting shape `PROC HAZARD` actually uses for a
  `FIXGE2` or `FIXGAE2` job without `WEIBULL`
  ([\#472](https://github.com/ehrlinger/TemporalHazard/issues/472)).**
  The old row applied the rule for jobs with neither flag, and so said
  `gamma = 1.5` under `FIXGE2`, which was false. At the default
  `gamma = 1`, `eta = 2`, `PROC HAZARD` leaves `gamma` at 1
  (`setg3.c:883`) and moves `alpha` to 2/3 (`:849`). Under `FIXGAE2` the
  old row named `gamma = 1.5` but not `alpha`, which moves to 1.5 as
  well (`:919`, `:827`).

  That row is replaced by one that states both values and the rule that
  produced them, in terms of the job’s own `GAMMA`, `ALPHA` and `ETA`.

  - Under `FIXGE2`, `gamma` becomes `2/ETA` unless `GAMMA*ETA` is
    already 2. Then, with that `gamma`, `alpha` becomes `gamma*ETA/3`
    unless `gamma*ETA/ALPHA` is above 2.
  - Under `FIXGAE2`, `gamma` becomes `3/ETA` when `GAMMA*ETA` is 2 or
    less. Then, with that `gamma`, `alpha` becomes `gamma*ETA/2`.

  Each branch was checked against the `PROC HAZARD` binary. The new row
  appears only where all three shapes are positive and none is fixed,
  because that is where the rule was measured. Elsewhere no start is
  claimed. The “`FIXGE2` is not translated” row is unchanged and still
  marks the job as untranslated.

- **A column of `data` named `""` no longer stops the fit
  ([\#470](https://github.com/ehrlinger/TemporalHazard/issues/470)).**
  Any formula-interface fit on such data stopped with “attempt to use
  zero-length variable name”, even when the formula never used the
  column. That included every candidate refit in
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md),
  so the screen stopped after no steps, and a multiphase fit. No formula
  can name such a column, so it plays no part in the model. It is now
  left out, and the fit is the fit without it. A formula that uses `.`,
  including a phase formula, warns that the column is left out of `.`
  and says to rename it, as
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  already did for its default scope. The `time =`/`status =` interface
  was never affected.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  no longer says `PROC HAZARD` refuses a job that a later `(` lets it
  run
  ([\#461](https://github.com/ehrlinger/TemporalHazard/issues/461)).**
  `PROC HAZARD`’s lexer clears its syntax-error flag at every `(`
  (`hazard_l.l:56`), so a syntax error written before a later `(`, such
  as the one in `LOG()`, does not stop the job. The translation warned
  “PROC HAZARD does not run this job” for these jobs all the same.
  Measured against the HAZARD binary on the package’s `avc` data,
  `PARMS MUE=0.2 THALF=1 NU=ABC; EARLY LOG();` fits, while the same job
  with `EARLY AGE;` is refused.

  Such a job now warns that the syntax error does not stop it, and that
  the fit stands in for a model `PROC HAZARD` does not fit, in the same
  words as the other jobs whose model this translation cannot emit. A
  job cleared this way can still be refused later, at fit time: `SETG3`
  refuses `TAU=0 FIXTAU` whatever the parse did, and says so in its own
  warning. `PROC HAZARD` fits what the error recovery in its parser
  leaves, and this translation does not reproduce that recovery. The two
  can disagree either way: after `EARLY AGE*SEX;`, `PROC HAZARD` keeps
  `AGE` where the translation drops the operand, and after `NU=ABC` it
  drops a `THALF=0.5` written later in the same `PARMS` statement where
  the translation keeps it. The `$untranslated` row is recorded as
  before.

  The verdict follows where the `(` falls, statement by statement, and a
  test checks it against the binary for every refusal class:

  - a `(` in a later statement clears syntax errors in the `PROC HAZARD`
    line, in `PARMS`, in a `TIME` or `EVENT` operand count, and in a
    phase statement. The phase-statement stop
    ([\#340](https://github.com/ehrlinger/TemporalHazard/issues/340))
    still stops, but its message no longer says `PROC HAZARD` does not
    run the job;
  - a `(` before the error clears nothing, and neither does one followed
    in its own statement by anything other than `)` or `= number`
    (`LOG() /I`, `(LOG)`). A statement after the `(` can set the flag
    again (`RESTRICT A*B`, `SELECTION SLE=ABC`, `WEIGHT 2W`, or one
    `PROC HAZARD` does not know), and this translation checks only
    `PARMS` and the phase statements fully for such errors (a
    `SELECTION` statement’s operands are checked too, but not shown to
    be complete), so any other statement after the `(`, `SELECTION`
    included, keeps the refusal. These still warn that the job does not
    run, which is too strong for a clean one: the binary fits the job
    when the statement is `SELECTION SLE=0.2`;
  - an error in the same statement as the `(` is left to `PROC HAZARD`’s
    error recovery, which fits `EARLY AGE*SEX, LOG();` and stops
    `EARLY 1AGE, SEX, LOG();` before fitting. The warning says it cannot
    tell which;
  - a refusal `PROC HAZARD` raises as a semantic error is unaffected:
    `ORDER=` with `/E`, and the `SETG1`, `SETG3` and no-phase refusals.

  Four syntax errors were not recognised at all, and are now. A phase
  statement with an empty item, a leading or trailing comma, or no
  variable (`EARLY AGE,,SEX;`, `EARLY AGE,;`, `LATE ,AGE;`, `LATE ;`)
  fitted with nothing said, and a bare `PARMS;` was dropped. The binary
  refuses each one with a syntax error (`hazard_y.y:206-207`,
  `:133-134`). Each now warns and records its row, and the document
  still fits the variables that are written, as it does for a phase
  variable that is not a name
  ([\#440](https://github.com/ehrlinger/TemporalHazard/issues/440)):
  `EARLY AGE,,SEX;` fits `AGE` and `SEX`, and `LATE ;` fits the late
  phase with no covariates. Both follow the rules above when a later `(`
  clears them.

- **A `SELECTION` value that `PROC HAZARD`’s lexer does not read as a
  number now warns, as a `PARMS` or `MAXITER=` value already did.** The
  screen read `SLE=`, `SLS=`, `MOVE=` and `MAXSTEPS=` with
  [`as.numeric()`](https://rdrr.io/r/base/numeric.html), which also
  reads `1E-3`, `2E-1`, `+0.1` and `5.`. `PROC HAZARD` lexes none of
  them as a number (`hazard_l.l:33-38`), and on the package’s `avc` data
  the HAZARD binary refuses `SLE=1E-3`, `SLS=2E-1`, `SLE=+0.1` and
  `MAXSTEPS=5.` with a syntax error, while `SLE=.2`, `SLE=0.2E-1` and
  `MAXSTEPS=5.0` fit. The translation emitted
  `hzr_stepwise(slentry = 0.001)` and the rest with no warning and no
  row. A value [`as.numeric()`](https://rdrr.io/r/base/numeric.html)
  cannot read (`SLE=ABC`) had a row and fell back to the default, also
  without a warning. Such a job now warns that `PROC HAZARD` does not
  run it and records the row. The screen still runs, at the value as
  [`as.numeric()`](https://rdrr.io/r/base/numeric.html) reads it, or at
  `PROC HAZARD`’s default when it cannot read it. A later `(` clears the
  error as it does the others
  ([\#461](https://github.com/ehrlinger/TemporalHazard/issues/461)); the
  binary then fits the job with no screen at all, so the warning says
  the fit stands in for a model `PROC HAZARD` does not fit. The other
  syntax errors the binary was measured to refuse in a `SELECTION`
  statement warn the same way, each with its own reason: an unknown
  option (`BOGUS`, `BOGUS=1`, or a statement keyword such as `SELECT` or
  `TIME`, which has no meaning inside `SELECTION`), a value on an option
  that takes none (`NOPRINTS=1`), and a numeric option with no `= value`
  (`SLE 0.2`). Each was recorded without a warning, and `SELECT` was
  read as a direction keyword with no row at all. A value on a direction
  keyword keeps its direction (`BACKWARD=1` still screens backward).

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now reads every `SELECTION` statement in a job, not only the last
  ([\#505](https://github.com/ehrlinger/TemporalHazard/issues/505)).**
  `PROC HAZARD` accumulates them, and a repeated option takes its last
  value. Measured on the HAZARD binary on `avc`,
  `SELECTION SLE=0.05; SELECTION SLS=0.1;` screens at an entry level of
  0.05, and `BACKWARD` in either statement makes the screen backward.
  The translation kept only the second statement, so that job screened
  at the default 0.3, with no row and no warning. One exception remains:
  a negative `MAXSTEPS` in an earlier statement still refuses the job
  here, although the binary runs it when a later statement sets
  `MAXSTEPS` again.

- **The weak-direction warning now names a single g3 shape that the data
  do not determine
  ([\#415](https://github.com/ehrlinger/TemporalHazard/issues/415)).**
  It named only pairs of parameters that trade off, because it reads the
  correlation matrix, and a correlation matrix normalises a lone
  parameter’s variance away. So a `gamma` that ran to 1e7 with no
  partner produced no named warning. When the pairwise reading finds
  nothing, behind the same Hessian-condition gate, a second reading now
  names a `gamma`, `alpha` or `eta` that carries the flattest direction
  on its own, reading those shapes on the log scale. Measured on 34
  fits, it fired on 12 of the 14 degenerate fits it could read (`gamma`
  on 11, `alpha` on 1) and on none of 10 identified fits. A coefficient
  or a log-scale parameter is never named this way: a covariate recorded
  in units of 1e-4 opens the gate through scaling alone, and its
  well-identified coefficient then dominates the same direction. The
  warning and `fit$fit$weak` carry `single = TRUE`. Every pair the
  pairwise reading named before is unchanged.

- **A phase that has collapsed to a step is now reported
  ([\#448](https://github.com/ehrlinger/TemporalHazard/issues/448)).**
  When a `cdf` phase’s shape `nu` is driven towards zero, its
  `(t_half/t)^(1/nu)` term acquires an exponent of order `1e15` and the
  phase approaches a step at `t_half`. The decomposition has always
  refused `nu = 0` outright, because that limit is degenerate; but a fit
  can come to rest a floating-point step away from it, take the ordinary
  branch, and return `converged = TRUE` with nothing said. On a fit of
  the shipped `avc` data, `nu` settles at `-1.4e-16` and a one-step
  change in it moves the log-likelihood by 6 to 30 units, in no
  consistent direction, with five tied event times at `t_half`
  accounting for the whole of it.

  Such a fit now warns, and records the finding in `fit$fit$boundary`
  with class `"hzr_phase_discontinuity"`, which inherits
  `"hzr_boundary"`. **The fit is still returned and `converged` keeps
  its meaning:** it reports what the optimizer did, which is a different
  question from whether the answer is sound. The record names the phase,
  the two observed times the rise falls between, the fitted `nu` and
  `t_half`, and how many observations lie in that interval, so you can
  judge how far out the fit is rather than take a verdict on trust.

  The test thresholds no parameter. It asks whether **your data can
  resolve the rise**: the phase must go from numerically 0 to
  numerically 1 while at most one observed time falls strictly inside
  the transition. A genuine curve puts many times inside it; a step
  admits at most the one sitting on it.

  A previous release recorded this under Known limitations and said the
  fix waited on whether the reference `PROC HAZARD` reaches the same
  state, since that decides whether a change here is a parity break.
  **It does reach it, and it declines to vouch for the result**: on the
  same specification it reports a possible singularity and says that
  “insufficient accuracy is possible in the gradient calculations”,
  exiting with an error status while still printing the estimates. So
  this is a shared degeneracy that the reference already flags, and
  reporting it is parity-preserving rather than a break.

  A step placed on the first observed time is reported too. There, no
  observed time lies below the rise, and the detector used to require
  one; a phase has G(0) = 0, so the origin now serves as that point when
  the first observed time is inside the rise. A phase already complete
  before the first observation is not a step and is left to the
  identifiability check. (A translated job on `avc` came to rest that
  way, with `t_half` on the first event time, at a log-likelihood of
  -23.5 against the reference binary’s -207.66, and nothing was
  recorded.)

- **A stray `=` in `PARMS` no longer takes the next operand with it
  ([\#458](https://github.com/ehrlinger/TemporalHazard/issues/458)).**
  `PARMS MUE=0.2 = THALF=0.15 NU=1` read the stray `=` as a piece of a
  spaced operand and threw `THALF=0.15` away with it, so the emitted fit
  started `t_half` at `PROC HAZARD`’s default of 1 rather than the 0.15
  written. The stray `=` is now recorded as the syntax error it is, as
  the `PROC HAZARD` and `PROC HAZPRED` lines already did, and the
  operands after it are read as written. `PARMS` has no error rule of
  its own (`hazard_y.y:130-160`), so `PROC HAZARD` falls to
  `otherstmt : error` (`:102`) and rejects the job; the job still warns,
  as before. `==` is two `=` tokens to SAS (`hazard_l.l:55`) and records
  two rows.

- **A `SETG3` entry refusal under `WEIBULL` is recorded once
  ([\#458](https://github.com/ehrlinger/TemporalHazard/issues/458)).**
  With `WEIBULL` and one of `FIXGE2` or `FIXGAE2`, a job that fixed
  `TAU`, `GAMMA` or `ETA` at a non-positive value, or `ALPHA` below
  zero, listed the same `SETG3900`-`SETG3930` refusal twice in
  `$untranslated`. For a fixed non-positive `TAU` it also listed a
  `GAMMA` or `ALPHA` rewrite `PROC HAZARD` never performs, and the
  emitted phase carried the rewritten value: `setg3.c:269-284` returns
  on these checks before the constraint rules at `:444-481` run. The job
  now has one row, and its phase keeps the values written, with one
  exception:
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  needs `tau > 0`, so a fixed `TAU` that is zero or negative is emitted
  as `tau = 1` (`TAU=0 FIXTAU GAMMA=1 ETA=1 FIXGE2 WEIBULL` emits
  `tau = 1`). The job still warns with the same code; the warning now
  names the late shape and its fixed parameters
  (`GAMMA=1 ALPHA=1 ETA=1 fixed:tau`), as the same job without `WEIBULL`
  already did, rather than `TAU` alone.

- **`PROC HAZARD DATA = X` translates when the job is not wrapped in
  `%HAZARD(...)`
  ([\#458](https://github.com/ehrlinger/TemporalHazard/issues/458)).** A
  `PROC HAZARD` with no enclosing parenthesis is bounded at the next
  `DATA` step, `PROC` or `RUN`, and the scanner found those by the word
  alone, so the `DATA=` option written with a space before the `=` ended
  the job right after `PROC HAZARD`. The translation then failed with
  “The EVENT or ICENSOR variable must be specified” for a job that has
  an `EVENT` statement. A boundary is now a statement that begins with
  one of those words, after a `;`, so every spacing of the `PROC` line
  gives the same translation.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  no longer reports a pin on a column no formula can name as resolved
  ([\#463](https://github.com/ehrlinger/TemporalHazard/issues/463)).**
  `force_in` and `force_out` accept a column of `data` or a term label.
  A column called `"."` or `""` is neither usable:
  [`terms()`](https://rdrr.io/r/stats/terms.html) cannot put it in a
  formula, so it can never become a model term. Such a pin was
  nevertheless reported as having resolved — it did not appear in
  `$scope$unresolved` — while doing nothing at all, and with a formula
  `scope` nothing warned either. It now warns and is listed as
  unresolved, like any other name that cannot be used, and
  `$scope$unresolved` keeps the names in the order you wrote them, a
  repeated name included. With a character or default `scope` you
  already saw a warning that the column could not be a *candidate*; that
  one is unchanged, and the new one is about *pinning*, so both now
  appear.

  The selected model does not change. The pin never had any effect, and
  a test asserts the same job with and without it reaches the same terms
  at the same log-likelihood.

  The warning for a `scope` naming such a column is unchanged and still
  says the accurate thing — that the column exists but cannot be a
  candidate.

- **A `"hazard"` phase fitted outside your data is now reported
  ([\#444](https://github.com/ehrlinger/TemporalHazard/issues/444)).**
  The `"hazard"` phase type is −log(1 − G(t)), which grows without bound
  as G approaches 1, and nothing held its `t_half` inside the observed
  times. A fit could walk `t_half` below the first observation, evaluate
  the whole data range where G is essentially 1, and return a
  log-likelihood of **+290082** with `converged = TRUE` and no warning —
  a supremum reported as an interior optimum. On the shipped `cabgkul`
  data the fitted `t_half` was 0.000352 against a first observed time of
  0.0329.

  Such a fit now **warns** and records what was found in
  `fit$fit$boundary`. Nothing is bounded and no estimate moves: this
  reports, it does not constrain.

  The warning states a plain fact — `t_half` is below the observed
  support — with no tuned threshold, and the magnitude is in the record
  so you can judge it. Alongside the ratio, each entry carries **1 −
  G(t_min)**, the phase’s remaining mass at the first observed time,
  which is the mechanism itself: a fit merely hugging the edge of its
  data measures 0.053, while the `cabgkul` fit above measures 3.8e-12.

  `fit$fit$boundary` is `NULL` when the check ran and found nothing, a
  list of records when it found something, and `NA` when it did not run
  — with the reason in `fit$degraded_causes`, so “nothing found” stays
  distinguishable from “never looked”. Catch the warning with
  `hzr_unbounded_phase`, or the whole boundary family with
  `hzr_boundary`.

- **The G3 phase’s `log_tau` derivative is now taken in `log_tau`
  ([\#352](https://github.com/ehrlinger/TemporalHazard/issues/352)).**
  [`.hzr_g3_phase_derivatives()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_g3_phase_derivatives.md)
  described itself as taking “central differences for log_tau” and
  stepped `tau` linearly instead, with an absolute floor of `1e-10`.
  Once `tau` fell below that floor the step was larger than `tau * h`,
  so the step stopped shrinking with `tau` and became a large *relative*
  step; below `tau = 1e-10` it also exceeded `tau` itself and the
  difference turned one-sided. The derivative the optimizer and the
  Hessian both use was **99.4% wrong at `tau = 1e-12`**, 1.4% wrong at
  `1e-9` and 0.012% wrong at `1e-8` — the second and third of those from
  the relative-step effect alone, with the branch still central —
  measured against an analytic derivative of the closed form. The step
  is now proportional to `tau` at every scale, and the one-sided
  fallback is removed because it can no longer be reached.

  Where `tau` is so small that multiplying it by `exp(1e-5)` returns the
  same number — below about `5e-319`, at the bottom of double precision
  — or where `tau` is infinite, the two evaluation points coincide. That
  is now reported as `NaN` rather than the plausible `0` a coincident
  difference quotient produces.

  **Some late-phase (`g3`) fits will move.** Where `tau` is small the
  optimizer now follows a more accurate gradient and can land somewhere
  measurably different: across six trial two-phase fits, two moved by
  more than `1e-8` relative, one of them by **21% on a parameter and 42%
  on a standard error**, with the objective **0.0126 log-likelihood
  units better** — a better optimum, not merely a different one. Fits
  whose shapes stay above about `1e-5` move by around `1e-10` relative,
  which is the precision the step change itself carries; between `1e-8`
  and `1e-5` the old derivative was wrong by between `1e-4` and `1e-10`,
  so fits there can move by more than that. **No fit in this package’s
  own test suite moves**: its results are identical before and after, to
  every assertion.

  The `gamma` and `eta` steps keep their existing floors deliberately.
  `G3` is very nearly linear in each of them near zero, so the floor
  stays small relative to the scale on which the function varies even
  when it is 100% of the parameter, and both measure accurate to
  `1.1e-6` or better at the shapes where the `tau` derivative failed.

- **A single-distribution `theta` must have one entry per parameter, and
  a Weibull scale and shape must be positive, fitted or not
  ([\#375](https://github.com/ehrlinger/TemporalHazard/issues/375),
  [\#383](https://github.com/ehrlinger/TemporalHazard/issues/383)).**
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  compared a supplied `theta` only with the design’s column count, as a
  lower bound, so a wrong length was caught only sometimes, and when it
  was not, the result could be wrong. With `fit = TRUE`, some wrong
  lengths failed with an unrelated error (`non-conformable arguments`),
  and some fitted silently: a `theta` holding only the shape parameters
  fitted the model with its covariates dropped, and on a one-covariate
  model a `theta` one entry too long returned its starting values
  unfitted. With `fit = FALSE` the object was built, and
  [`predict()`](https://rdrr.io/r/stats/predict.html) then either failed
  with an unrelated message or, for a model with no covariates given an
  extra entry, applied it to a `newdata` column the model never had and
  returned a wrong prediction with no warning. A Weibull scale or shape
  at or below zero failed with `non-finite value supplied by optim`.
  Both are now refused, naming the lengths or the parameter, for example
  `'theta' has 2 entries, but this weibull model takes 3: 2 shape parameters, then one coefficient per column of the design (1 column).`
  The count is the likelihood’s, so `control$shape_param_count`, which
  the likelihood ignores, does not change it. Unlike a multiphase model
  ([\#408](https://github.com/ehrlinger/TemporalHazard/issues/408)), an
  unfitted single-distribution model is refused too: its parameter count
  is known without fitting, and an object of the wrong length could not
  be predicted from correctly. A multiphase specification may carry
  fewer entries until a fit resolves its phases’ designs.

  The same check now runs in
  [`predict()`](https://rdrr.io/r/stats/predict.html), ahead of the type
  dispatch rather than inside one branch of it. A stored `theta` longer
  than the design allows, in a hand-edited or legacy object, was refused
  by `type = "hazard"` and `"linear_predictor"`, where the design is
  multiplied as a matrix, but `"survival"` and `"cumulative_hazard"`
  recycled the surplus coefficients into an outer product and returned
  two values per row with no error. They now refuse, naming both counts,
  as
  [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md)
  already did.

  Separately, `predict(newdata = )` now **warns** when it matches
  `newdata`’s columns to a model’s coefficients **by position**. That
  happens only for an object that stored no design matrix, where
  position is the only mapping left, and it means reordering or renaming
  `newdata`’s columns silently changes the predictions. The warning
  names how many coefficients are being matched, shows the columns it
  used, and says to refit so the design is stored and the mapping is by
  name. The behaviour is unchanged:
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  already refuses to build such an object, so one can only arrive from
  an older version or by hand, and it still predicts.

- **A data defect reaching the score criterion is no longer reported as
  a numerical failure
  ([\#407](https://github.com/ehrlinger/TemporalHazard/issues/407)).**
  The score path absorbs a Hessian it cannot build or invert and says
  so, which is right, but it absorbed *every* error, so a defect in the
  data raised inside the likelihood came back as “the current model’s
  information matrix could not be inverted” and sent the reader looking
  at conditioning. Since the likelihood’s data guards carry the class
  `hzr_data_error`
  ([\#426](https://github.com/ehrlinger/TemporalHazard/issues/426)), the
  six sites that wrap the likelihood, its gradient and its Hessian now
  let that class through and go on absorbing everything else. Two of
  those six can actually receive one, the multiphase Hessian and the
  multiphase gradient; the other four wrap code that never calls the
  guards, so their narrowing is defensive rather than a behaviour
  change, and both live sites are pinned by a test. A genuinely
  numerical failure is unchanged: it is still swallowed and still
  reported as one. The two `tryCatch` calls that wrap linear algebra
  rather than the likelihood,
  [`solve()`](https://rdrr.io/r/base/solve.html) on the information
  block and [`model.frame()`](https://rdrr.io/r/stats/model.frame.html)
  on a phase formula, are untouched, since a failure there really is
  what they exist to absorb.

- **A Conservation of Events fit now reports the log-likelihood of the
  estimates it returns
  ([\#362](https://github.com/ehrlinger/TemporalHazard/issues/362)).**
  Under CoE the conserved phase’s scale is re-derived after the
  optimizer finishes, and the reported objective was the optimizer’s own
  value, taken before that step. The two could describe different
  parameter vectors: on one fit of the shipped `avc` data the fit
  reported `-71.934410193` while the likelihood of its own returned
  `theta` was `-78.1497959154`, a gap of 6.22. Anything reading the
  objective inherited the discrepancy, including
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), the `logLik` and
  `delta_logLik` columns of `hzr_stepwise()$steps`, and the
  log-likelihood the score criterion works from. The objective is now
  recomputed at the returned estimates, so `objective` and `theta`
  describe the same point. The one exception is loud: if the likelihood
  cannot be evaluated there, the optimizer’s own value is kept and a
  warning says so. **No estimate changes**: `theta` is untouched and
  only the number reported beside it moves, and only for fits where the
  two had diverged. On the datasets measured that was 2 fits in 15.

  **This corrects the report, not the fit.** The largest gaps arose
  where the estimates are themselves unsound: standing on a
  discontinuity in the likelihood, where a change of one floating-point
  step in a parameter moves the log-likelihood by several units
  ([\#448](https://github.com/ehrlinger/TemporalHazard/issues/448), now
  reported; see Bug fixes). A fit in that state reports
  `converged = TRUE`, and that flag does not mean the fit is sound
  there. Read the relative-gradient test beside it, which such fits
  fail.

  A single-distribution fit whose objective was the sentinel reports
  `converged = FALSE` and no objective from 1.2.13
  ([\#486](https://github.com/ehrlinger/TemporalHazard/issues/486)).

- **A ridge is no longer named from a covariance that is not a
  covariance
  ([\#416](https://github.com/ehrlinger/TemporalHazard/issues/416)).**
  [`summary()`](https://rdrr.io/r/base/summary.html)’s weak-direction
  report reads the flat direction from the correlation of the estimates.
  When the Hessian was taken where it is not negative definite,
  typically short of the optimum, standardising it produced a matrix
  with “correlations” outside -1 to 1, and a ridge was reported from it:
  on the fits measured, correlations of 1.01, 1.31 and 11.3. Those are
  impossible, and every one of them leaves a negative eigenvalue, so the
  report is now declined for such a matrix, with `weak` set to `NA` and
  the reason `"covariance is not positive definite"` rather than a named
  set of parameters. A genuine ridge is unaffected: a real correlation
  matrix is positive semi-definite, so a true flat direction sits at or
  above zero.

  The eigenvalue test uses a tolerance scaled to the numerical error of
  the eigenvalue computation, `n * eps * max|lambda|`, taken from the
  correlation matrix. An earlier draft used a fixed `-sqrt(eps)`, about
  `-1.49e-08`, which still admitted matrices that are indefinite far
  beyond rounding error, so a ridge was named for one whose off-diagonal
  read `1.00000001`. The scale is taken from the correlation matrix and
  not the covariance deliberately, since the correlation matrix is
  scale-free and the decision must not depend on whether a time was
  recorded in days or years.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  warn once about a `control` element the fit does not read, not once
  per candidate refit
  ([\#410](https://github.com/ehrlinger/TemporalHazard/issues/410)).**
  Since [\#376](https://github.com/ehrlinger/TemporalHazard/issues/376)
  made
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  warn about an element a fit ignores rather than accept it silently,
  both functions have handed `control` to every candidate refit, so one
  warning became **six** in a three-step screen and **three** in a
  select-mode bootstrap, one per candidate refit of the screen it runs
  on the real data before resampling. (The replicate screens run
  muffled, so the bootstrap’s count did not grow with `n_boot`.) No
  result changed: the harm is to **other** warnings, because past 50 R
  prints only “There were 50 or more warnings”, so the repeats can bury
  the ill-conditioned-Hessian and gradient-test warnings that say a fit
  is not to be trusted. The forwarded `control` is now validated once,
  at the call, and the refits are given what survives, so they have
  nothing left to warn about. An element the fit does read is still
  forwarded and still takes effect. One case gains a warning rather than
  losing repeats: a screen that never refits a candidate, such as
  `criterion = "score"` with a threshold nothing clears, reported an
  ignored `control` name not at all, because the warning came from the
  refits.

- **`force_in`, `force_out` and a character `scope` now name a variable
  by looking it up, and warn when a name matches nothing
  ([\#437](https://github.com/ehrlinger/TemporalHazard/issues/437)).**
  [`terms()`](https://rdrr.io/r/stats/terms.html) backquotes a label
  whose variable is not syntactic, so the column `_X1` appears as
  `` `_X1` `` among a model’s terms, while the three arguments are
  documented as variables and the SAS translator emits bare names. The
  two spellings never met: a pinned variable was **dropped with no
  warning naming it**, a `force_out` one was still offered, and a
  character `scope` re-offered a variable the model already had. Names
  that reach R this way are ordinary in translated work: a leading
  underscore, a dot, a reserved word. Each name is now resolved once,
  when the screen starts, by lookup rather than by reading the string: a
  name that is exactly a column of `data` is that column, so `"_X1"`
  pins `_X1` and `"TRUE"` pins a column named `TRUE`; otherwise a name
  that is exactly a term label of the model or `scope` is that term, so
  `` "`_X1`" `` and `"age:mal"` work as well; and a name that is neither
  is ignored **with a warning naming it**, where before it was ignored
  in silence. The column is looked up first, so when `data` has a column
  literally named `age:mal`, `"age:mal"` resolves to that column, and
  the interaction can be named only in a formula `scope`. Distinct
  columns stay distinct: `age`, `age` and `age # x` are three columns,
  and a column literally named `` `x` `` is not `x`. A string that only
  resembles a name is not read as one: `"age "` when there is no such
  column, or `` "`age`" ``, which
  [`terms()`](https://rdrr.io/r/stats/terms.html) never writes, is
  warned about and ignored. The names ignored are also recorded on the
  result, in `$scope$unresolved` (and `$unresolved` of a select-mode
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)),
  and [`print()`](https://rdrr.io/r/base/print.html) shows them, so
  [`suppressWarnings()`](https://rdrr.io/r/base/warning.html) or a saved
  object does not lose them; a character `scope` emptied this way says
  so where the screen stops, rather than “no further action”.

  This is about MATCHING: which variables are pinned, excluded or in the
  scope. How a matched candidate then enters the model is the
  [\#449](https://github.com/ehrlinger/TemporalHazard/issues/449) entry
  below.

- **A stepwise candidate is now scored and entered as the column it
  names
  ([\#449](https://github.com/ehrlinger/TemporalHazard/issues/449),
  [\#438](https://github.com/ehrlinger/TemporalHazard/issues/438),
  [\#441](https://github.com/ehrlinger/TemporalHazard/issues/441)).**
  The refit wrote the candidate’s name, as spelled, into the formula
  text, so a column whose name reads as a different term entered as that
  term, with no warning. A column `age` or `age # x` beside `age` refit
  as `age`, through the default `scope = NULL`, a character `scope`, a
  multiphase default scope and the screens
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  runs; a literal column `age:mal` refit as the interaction, while under
  `"score"` its entry p-value was the column’s; and a multiphase default
  scope was built the same way, so a strong column `x2` read as the
  noise column `x2` and was never scored. The refit, the multiphase
  default scope and the multiphase score, which builds the candidate’s
  phase formula from text as well, now write the label
  [`terms()`](https://rdrr.io/r/stats/terms.html) gives the resolved
  column, which reads back as that column, and the score reads the
  values of that column and compares it with the model’s terms by that
  label. So the column scored is the column entered, and `"wald"`,
  `"aic"` and `"score"` reach the same model: with the interaction
  `age:mal` in the model, a literal column `age:mal` is a variable of
  its own under all three, where `"score"` had declined it as the
  interaction. The same change fixes two loud failures: a bare
  non-syntactic name such as `"_X1"` in a character `scope` now enters
  under `"wald"` and `"aic"`, where its refit failed to parse
  ([\#441](https://github.com/ehrlinger/TemporalHazard/issues/441)), and
  under `"score"` a non-syntactic candidate written as its label, as a
  formula `scope` writes it, is read from its column rather than
  reported as not found in `data` and skipped
  ([\#438](https://github.com/ehrlinger/TemporalHazard/issues/438)). An
  interaction is no longer scored from a literal column that shares its
  spelling; the score declines it, as it does any term that is not a
  column, and its warning now says that instead of “not found in
  `data`”, with the new reason `not_single_column` in
  `$criteria$uncomputable_reasons` where it read `non_numeric`. A column
  no formula can name, such as one called `.`, is not offered as a
  candidate, and the screen says so once.

  `$steps$variable`, `$scope$frozen` and
  `$criteria$wald_untested_entries` name such a variable by its label,
  as the breaking change above on `$steps$variable` sets out;
  `$criteria$refit_failures` still names a failed candidate as the scope
  wrote it.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  no longer fails on a SAS covariate whose name begins with an
  underscore**
  ([\#411](https://github.com/ehrlinger/TemporalHazard/issues/411)).
  `PROC HAZARD`’s lexer reads a name as `[_A-Z][_A-Z0-9]*`
  (`hazard_l.l:39`), so `_X1` is a legal phase-statement covariate. The
  translation built each phase formula by pasting the names into
  [`str2lang()`](https://rdrr.io/r/base/parse.html), and an R symbol may
  not begin with an underscore unless it is backquoted, so the job
  stopped with R’s own parser error (`unexpected symbol`) rather than
  anything about the job. Formulas are now built from symbols, at the
  phase statements and at the `SELECTION` scope alike, and
  [`deparse()`](https://rdrr.io/r/base/deparse.html) backquotes such a
  name so the emitted document re-parses to the same call.

  The failure was loud, so no fit stood in for one: such a job produced
  nothing. On a sample of the studies share, 13 distinct `PROC HAZARD`
  steps fail this way and none of them carries a macro, making this a
  second and independent cause of an unreadable step.

  Note that the column must really be named `_X1` in the data frame. R’s
  [`data.frame()`](https://rdrr.io/r/base/data.frame.html) renames it to
  `X_X1` unless you pass `check.names = FALSE`, and a renamed column is
  **refused** by name rather than quietly dropped, so a fit cannot come
  back short a covariate without saying so.

  **A `SELECTION` job carrying such a name is screened, and a `/I` pin
  on it holds
  ([\#459](https://github.com/ehrlinger/TemporalHazard/issues/459)).**
  An earlier change in this release refused such a job, citing two
  causes, and neither is live. Each was measured by translating the job,
  lifting the refusal and running the emitted screen. The `/I` pin cause
  was real where the refusal was written: on that branch a `BACKWARD`
  screen dropped a pinned `_X1` with no warning naming it. The
  [\#437](https://github.com/ehrlinger/TemporalHazard/issues/437) name
  lookup fixed it and reached `main` 18 minutes before the refusal did,
  so every commit of `main` that carried the refusal already carried the
  fix. The score-criterion cause, which stopped a `FORWARD` screen with
  `_X1` unscored, was fixed by
  [\#449](https://github.com/ehrlinger/TemporalHazard/issues/449). A
  `/I` pin on `_X1` or on a reserved word such as `TRUE` now holds, and
  the score criterion enters such a column.

  Text `PROC HAZARD` does not accept as a name is a different case.
  `AGE*SEX` is not a name (`hazard_l.l:39`, `hazard_y.y:213`), so
  `PROC HAZARD` rejects that job at parse; the phase parser now leaves
  such an operand out of the model, with a warning and an untranslated
  row, rather than stopping a job that translated before
  ([\#440](https://github.com/ehrlinger/TemporalHazard/issues/440),
  under Breaking changes).

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  builds a phase whose `PARMS` writes only its scale**
  ([\#345](https://github.com/ehrlinger/TemporalHazard/issues/345)). An
  active `MUE` or `MUL` with no shape operand used to be recorded as
  untranslated and build no phase. PROC HAZARD runs that phase on its
  own shape defaults (early `THALF` 1, `NU` 2, `M` 1; late `GAMMA` 1,
  `ALPHA` 1, `ETA` 2), which do not depend on the data, so the
  translation now builds it the same way, provided it read the whole
  `PARMS` statement. If any operand could not be read (for example one
  written with spaces around `=`, which `PROC HAZARD` accepts), a shape
  may have been written that the translator did not see, so the phase is
  recorded and not built. A `PARMS` value that `PROC HAZARD`’s lexer
  does not read as a number (`1E-3`, `2.`, `+0.2`) is now recorded as a
  syntax error, not read by R and fitted. The late `TAU` start (0.75 of
  the longest follow-up) is the one value that depends on the data, and
  it is recorded, as it already was for a late phase written without
  `TAU`. That record now says what it means: because the multiphase
  likelihood is multimodal, a different start can change the estimates,
  not only the path to them; and with `FIXTAU` on an unwritten `TAU`,
  PROC HAZARD holds `TAU` at that data-dependent value while the
  translation holds it at 1, a different model.

- **Two
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  rows now state their consequence**
  ([\#345](https://github.com/ehrlinger/TemporalHazard/issues/345)
  review).

  - `FIXMNU1` on an active early phase is a real PROC HAZARD constraint
    (`|M*NU| = 1`) that the translation does not apply. It was recorded
    as “PARMS token has no phase target”, which read as a parsing gap;
    the row now says the constraint is not applied and the emitted phase
    is a different model.
  - A `PARMS` keyword that is not in PROC HAZARD’s grammar (for example
    `FIXG1` or `FIXG3`, which are internal flags, not options) is one
    PROC HAZARD rejects, so its job does not run. The row keeps its
    “unresolved PARMS keyword” prefix and now says that.

- **A translated `SELECTION` job’s check chunk no longer repeats
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)’s
  own warnings, or calls a failed Wald test a score it could not compute
  ([\#400](https://github.com/ehrlinger/TemporalHazard/issues/400)).**
  Since [\#399](https://github.com/ehrlinger/TemporalHazard/issues/399),
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  warns when a screen stops on candidates it could not test, listing
  every reason. When the screen completed, it names each variable it
  kept in the model without a Wald test of its removal. The check chunk
  after the screen still warned twice more. First it warned that the
  model had “no usable standard error”. Then it warned that
  `N candidate score(s) were uncomputable`, counting the Wald failures
  as scores. It now reads `$criteria$uncomputable_reasons` without
  `wald_no_variance`, names each reason, and stays quiet when the screen
  stopped, because that warning already lists every reason.

- **A multiphase fit stops when `theta` does not have one entry per
  parameter, instead of fitting with extra entries or failing obscurely
  ([\#408](https://github.com/ehrlinger/TemporalHazard/issues/408)).**
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  compared a supplied `theta` only with the global design’s column
  count, and only as a lower bound. A multiphase `theta` that was too
  long therefore fitted with the extra entries carried along, and
  reported `converged = TRUE` with a `theta` longer than the model; one
  that was too short failed inside the fit with
  `'names' attribute [9] must be the same length as the vector [7]`. The
  fit now stops, naming both lengths and each phase’s share:
  `'theta' has 11 entries, but this model takes 9 (early 6, constant 3)`.
  A phase with its own `formula` is counted from that formula, every
  other phase from the global design. Unfitted (`fit = FALSE`), `theta`
  is still returned as supplied.

- **A translated job’s missing-value guard no longer stops on rows
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  drops anyway, and an absent phase variable is named
  ([\#340](https://github.com/ehrlinger/TemporalHazard/issues/340)).**
  The guard for a variable outside the fitted model (`/E`, say) stopped
  whenever it was missing, even on rows where a modelled variable was
  missing too;
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  drops those rows itself, as SAS does. It now stops only on rows
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  would keep. A phase-statement variable that the dataset lacks used to
  fail as “object … not found”; the status chunk now names every such
  variable and the dataset. A phase-statement variable that is not
  numeric (a character or factor column) now stops the job too, as
  `PROC HAZARD` does (“VARIABLE NOT NUMERIC”); the translation used to
  dummy-code it and fit a model SAS never ran.

- **[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now warns about every `control` element it does not read
  ([\#376](https://github.com/ehrlinger/TemporalHazard/issues/376)).**
  `control` used to accept any name silently, so a mistyped one, such as
  `n_startz` for `n_starts`, left the default in force and said nothing.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  accepts `maxit` and `reltol` for every model, `shape_param_count` for
  a single-distribution one, and `n_starts`, `conserve`,
  `phase_share_tol` and `start_seed` for a multiphase one. The fit reads
  all of them except `shape_param_count`, which the single-distribution
  stepwise refit and score test read back from the fit. Any other
  element now draws one warning that names it and says why it has no
  effect, and the fit proceeds unchanged, as
  [`stats::optim()`](https://rdrr.io/r/stats/optim.html) does for
  unknown `control` names. The element is dropped before the fit: R’s
  `$` matches a partial name, so `n_starts_extra` used to be read as
  `n_starts`, and `fit$spec$control` now keeps none of the ignored
  elements. That covers a misspelling, an unnamed element, five names
  [`?hazard`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  used to document as accepted although no fit read them (`abstol`, read
  only by a bounded optimizer that no fit uses, and `method`,
  `condition`, `nocov` and `nocor`), `fix` and `quasi`, a multiphase
  element such as `n_starts` given to a single-distribution fit, and
  `shape_param_count` given to a multiphase fit, where nothing reads it.
  No name is an error (a bad value for an element the fit reads, such as
  `maxit = "a"`, still stops a fit that reads it):
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  pass `control` to every candidate refit, and an error there counts as
  a failed candidate, so a screen would report success having tested
  nothing. The SAS options `CONDITION=`, `NOCOV`, `NOCOR` and `QUASI`,
  which the SAS-to-R migration vignette used to show as `control`
  elements, have no `control` equivalent.

  **If you used `control$fix`, your fit was not constrained.** It was
  never documented, and the fitting code never read it: a fit given
  `control = list(fix = ...)` was the unconstrained fit, with its
  “fixed” parameters free. It now draws a warning saying so. To hold a
  parameter at its starting value, use `hzr_phase(fixed = )` on a phase
  of a multiphase model and re-run; a single-distribution model has no
  mechanism for fixing a parameter. Unlike the other entries that ask
  you to re-check results, this one has no known affected user: nothing
  in this package or its tests passed `control$fix` to
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md),
  so the exposure is limited to anyone who found and used the
  undocumented name. `control$quasi` was never read either, and warns
  the same way.

- **The `objective = "sas"` interval checks name the real defect
  ([\#340](https://github.com/ehrlinger/TemporalHazard/issues/340)).**
  The objective’s own guard let an interval row with an `NA` bound
  through: [`which()`](https://rdrr.io/r/base/which.html) drops an `NA`
  comparison, so the row became `-Inf`, a value the optimizer walks away
  from, while the entry check stops on the same row. Both now stop on
  it. The entry check also reports a `time_lower` or `time_upper`
  shorter than `status` as a length mismatch, naming `time` when the
  bound was left to default to it, where it reported an `NA` bound. Both
  are reachable only by calling the internals directly or editing a
  fit’s stored data, since
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  checks lengths and missing bounds first.

- **A score-criterion
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  screen on a multiphase base that dropped rows with missing covariates
  now stops and says so
  ([\#372](https://github.com/ehrlinger/TemporalHazard/issues/372)).**
  Such a fit drops every row whose phase covariate is missing, `NA` or
  `NaN` (in the data, or made so by a transform such as
  [`sqrt()`](https://rdrr.io/r/base/MathFun.html) or
  [`log()`](https://rdrr.io/r/base/Log.html) of a negative value), but
  keeps the full response in `$data`. The score test’s row check counted
  that full response, so it passed; every candidate then failed to line
  up with the fit’s design, and the screen stopped with no steps,
  blaming each candidate as `not_expandable`. The check now counts the
  rows the fit was estimated on and stops with an error naming how many
  rows the base dropped and the remedy: refit the base model on only the
  rows it used and pass that data frame.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  with `scope` and `criterion = "score"` on such a base changes the same
  way: it used to run replicates that could score nothing, and now stops
  before the first. This was never a silent wrong answer (the screen
  always warned that nothing could be scored), but it reported the wrong
  cause, and a screen that used to finish with zero steps now stops with
  an error. A base fitted on complete data is unaffected.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now says when it could not run a Wald test for an entry or a removal
  ([\#389](https://github.com/ehrlinger/TemporalHazard/issues/389)).** A
  Wald test needs the model’s variance for the coefficient. When that
  variance was missing, the p-value was `NA`, and the variable was
  treated exactly as if it had been tested: an untested removal stayed
  in the model as if it met `slstay`, and an untested entry stayed out
  as if it missed `slentry`. There was no warning, and
  `$criteria$n_uncomputable_scores` stayed 0. The common case is an
  interval- or left-censored multiphase fit on an installation without
  `numDeriv`, where no coefficient has a variance. A backward screen
  there stopped after 0 steps and kept variables it drops when
  `numDeriv` is present; a forward Wald screen stopped after 0 steps and
  entered nothing. Such tests are now counted in `n_uncomputable_scores`
  under the reason `wald_no_variance`, and the variables are listed in
  the new `$criteria$wald_untested_removals` and
  `$criteria$wald_untested_entries`. A screen whose last iteration could
  test none of its candidates for entry, or none for removal, sets
  `stopped_uncomputable` and warns which. Any other variable decided
  without a test is named once in a warning.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  runs its replicates quietly, so it now warns with the number of
  replicates that decided a variable untested. `stopped_uncomputable` is
  now decided by the last iteration alone, so a two-way screen that
  could not test anything at one step and recovered at the next is no
  longer reported as stopped. A forced-in variable is never a removal
  candidate and is not counted. The stop warnings of
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now name both criteria, and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  no longer says such replicates contribute no selections: a replicate
  may stop after several steps, and an untested removal counts as
  selected.

- **A backward
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  drop’s refusal now names the reduced design, and its pre-check no
  longer repeats parse-time warnings
  ([\#343](https://github.com/ehrlinger/TemporalHazard/issues/343)).**
  The reason for refusing a drop that removes no column read “the
  refit’s design”, but on the single-distribution path that design is
  built before any refit, so it described something that did not exist;
  it now reads “the reduced design”, on both paths. The same pre-check
  parsed the current and the reduced formula before the refit parsed the
  reduced one again, which doubled any warning raised while building the
  design: 8 per step instead of 4. It now parses quietly. When `data` is
  the frame the base was fitted on, the current formula’s warnings
  already surfaced from the base fit, and the reduced formula’s warnings
  surface again from the refit if the drop goes ahead. When `data`
  differs, the current formula’s warnings on it are no longer shown;
  they cannot change the pre-check’s decision, which compares column
  counts.

- **A classed numeric *matrix* column was read as its raw storage, when
  fitting as well as predicting
  ([\#371](https://github.com/ehrlinger/TemporalHazard/issues/371)).**
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  and `predict(newdata = )` read a classed numeric column as its values
  ([\#231](https://github.com/ehrlinger/TemporalHazard/issues/231),
  [\#347](https://github.com/ehrlinger/TemporalHazard/issues/347)), but
  a column carrying a `dim` was left alone entirely, because a genuine
  matrix column (`I(cbind(p, q))`, a `Surv`) must not be flattened. A
  [`bit64::integer64`](https://bit64.r-lib.org/reference/bit64-package.html)
  matrix column therefore reached the model as its stored doubles. On
  120 rows of `avc` with `age` as such a column, the fit ran on 9e-300
  in every row: the covariate coefficient stayed at its starting 0.004
  and the log-likelihood came out -93.05 against -92.45 for the same
  numbers as a plain column, with no error and no warning. The same
  column in `newdata` predicted 0.1, 0.1414 and 0.2236 where the values
  give 0.1271, 0.2027 and 0.2521. Such a column is now read as its
  values and keeps its shape. Which classes need reading is decided by
  behaviour rather than by a list: the class’s own
  [`as.numeric()`](https://rdrr.io/r/base/numeric.html) is compared with
  the stored doubles, and the column is replaced only when they differ,
  so a `Surv` column, whose stored doubles are its values, keeps its
  class.

- **A fit made with
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)’s own
  status codes was wrong, not empty, and said nothing
  ([\#231](https://github.com/ehrlinger/TemporalHazard/issues/231)).**
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) codes
  interval-censored rows `3`, and this package codes them `2`. Passing
  survival’s integers as a plain `status` vector – what
  `unclass(sv)[, "status"]` or `sv[, 2]` gives – left those rows out of
  the log-likelihood while the analytic gradient still counted them, so
  the fit converged to the optimum of neither model. On 200 rows with 50
  interval-censored, the scale parameter came out 14.6% away from the
  same data coded correctly, with no error and no warning. If you have
  fitted interval- or left-censored data by passing
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)’s codes
  through, re-run it: either pass the `Surv` object itself, which is
  translated, or use this package’s codes (`-1` left, `0` right, `1`
  event, `2` interval). Such a `status` is now refused, naming the
  offending rows.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now mirrors PROC HAZARD when `FIXGE2` or `FIXGAE2` meets
  `SETG3_ignore_tau()`**
  ([\#328](https://github.com/ehrlinger/TemporalHazard/issues/328),
  [\#329](https://github.com/ehrlinger/TemporalHazard/issues/329)
  review). That branch runs when both flags are set, or when either is
  set with `ALPHA` fixed at 1. PROC HAZARD then fixes all four late
  shapes: `TAU` = 1, `ALPHA` = 1, and `GAMMA` and `ETA` at 2 and 1 (or 1
  and 2 when the job wrote `ETA = 2`). The translation used to record
  these jobs as untranslated and still emit a phase with `GAMMA` free.
  It now emits the fixed phase, records any value the job wrote that
  neither program uses, and records `SETG3940` when `ALPHA` is fixed at
  anything other than 1.

- **`hzr_phase("g3")` now refuses an infinite `tau`, `gamma` or `eta`,
  and a derived shape that is not a finite positive number**
  ([\#329](https://github.com/ehrlinger/TemporalHazard/issues/329)
  review). An infinite shape was accepted and failed only inside the
  optimizer. Under `constraint`, finite sources could still overflow to
  an infinite derived shape, or underflow to `alpha = 0`, which would
  silently select the exponential limiting case.
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now records a job whose late shape is not finite as written
  (`GAMMA=1e400` reads as `Inf`) or after a `FIXGE2`/`FIXGAE2` rewrite,
  since its emitted
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  call can no longer be built.

- **`hazard(fit = FALSE)` applies a phase constraint to a supplied
  `theta` when phases carry covariates**
  ([\#328](https://github.com/ehrlinger/TemporalHazard/issues/328)). It
  used to warn that the derived slot could not be located, even for a
  `theta` already on the constraint. The slot is now located the way the
  fit locates it, so an on-constraint `theta` passes silently and an
  off-constraint one is replaced with a warning.

- **A multiphase fit no longer stops with “t_half must be a positive
  scalar” when the optimizer steps a phase’s time scale out of range
  ([\#262](https://github.com/ehrlinger/TemporalHazard/issues/262)).**
  `t_half` and `tau` are carried on the log scale, and a step can take
  them past what [`exp()`](https://rdrr.io/r/base/Log.html) represents,
  to `0` or `Inf`. Where `exp(log_t_half)` came back as 0, the
  log-likelihood, its gradient and the Conservation of Events solve all
  raised that error rather than treating the point as infeasible, so a
  single-start fit (`control = list(n_starts = 1)`) failed outright, and
  with several starts that start was lost. Elsewhere the three
  disagreed: the score raised `missing value where TRUE/FALSE needed` at
  `t_half` or `tau` of `Inf`, where the log-likelihood returned `-Inf`
  (`t_half`) or a finite value (`tau`). A phase whose time scale is not
  finite and positive is now infeasible on all three paths, and the
  optimizer backs away from it.

  That last case is a **deliberate behaviour change**: at `tau = Inf`
  the late phase switches off and the log-likelihood used to take that
  limiting value, so a fit whose `tau` ran past `exp(709.78)` could
  return a finite objective there while its score could not be
  evaluated. Such a point is now infeasible. Fits whose scales stay in
  range are unchanged.

- **The saturated-phase warning no longer claims the likelihood is
  unchanged when the fit evaluates the phase elsewhere
  ([\#228](https://github.com/ehrlinger/TemporalHazard/issues/228)).**
  The warning reports a phase whose contribution is constant across the
  event times, and said its shape parameters were unidentified and “the
  likelihood is unchanged whether they are pinned or fitted”. An
  interval-censored or left-truncated likelihood also evaluates the
  phase at the interval bounds and the counting-process entry times,
  where a phase flat across the event times can still be climbing: on
  one such fit the likelihood moves 103 units in a parameter the message
  called unchanged. Where the fit has such points, the warning now says
  how many there are and that the shapes may be identified there. **The
  warning still fires on such a fit**: which phases are reported, and
  `fit$fit$phase_share`, are unchanged, and what those further points
  are worth is not measured. The diagnostic says less than it did, not
  something different.

- **[`predict()`](https://rdrr.io/r/stats/predict.html) on a model built
  with `fit = FALSE` now says so
  ([\#144](https://github.com/ehrlinger/TemporalHazard/issues/144)).**
  Its numbers come from the starting values the model was given, not
  from estimates, and it said nothing: predicting from non-estimates in
  silence is the defect a `fit = FALSE` object invites. It now warns,
  under the condition class `hzr_unfitted_prediction`, which
  `options(TemporalHazard.warn_unfitted_prediction = FALSE)` switches
  off for code that means it. Predicting from such a model remains
  supported for every distribution but `"multiphase"`.

- **[`predict()`](https://rdrr.io/r/stats/predict.html) on an unfitted
  multiphase model now says what is missing
  ([\#144](https://github.com/ehrlinger/TemporalHazard/issues/144)).**
  It failed with an unrelated internal error,
  `missing value where TRUE/FALSE needed`, from
  [`predict()`](https://rdrr.io/r/stats/predict.html) reading the
  per-phase covariate counts that an unfitted object does not carry. The
  error now says that a multiphase model built with `fit = FALSE` has no
  per-phase design matrices, because they are resolved when the model is
  fitted, and points at `fit = TRUE` or the new
  [`hzr_evaluate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_evaluate.md).
  Models of the other distributions built with `fit = FALSE` still
  predict from their supplied parameters, with the warning above; only
  multiphase ever failed.

- **`predict(newdata = )` now warns when `newdata` is evaluated
  differently from the fitting data
  ([\#331](https://github.com/ehrlinger/TemporalHazard/issues/331),
  [\#334](https://github.com/ehrlinger/TemporalHazard/issues/334),
  [\#335](https://github.com/ehrlinger/TemporalHazard/issues/335)).**
  Predicted values are unchanged; the warning names the cause. It fires
  for a term that computes a statistic over the rows, such as
  `I(age - mean(age))`, `I(scale(age)^2)` or a
  [`factor()`](https://rdrr.io/r/base/factor.html) nested inside another
  call, and for a column whose type differs from the fitting data’s,
  such as a numeric column given as character or a `difftime` in other
  units. It also fires when a fit saved by 1.2.10 or earlier has its
  design rebuilt under a contrasts function other than `contr.treatment`
  or `contr.poly`, which that fit did not record. The new section “How
  `newdata` is evaluated” in
  [`?predict.hazard`](https://ehrlinger.github.io/TemporalHazard/reference/predict.hazard.md)
  describes these cases and two that are not detected: a
  formula-environment constant changed since the fit, and collation in
  string comparisons. Fits saved before 1.1.0 kept no fitting data, and
  their column types are not checked.

- **One row at time 0 no longer empties an exponential, Weibull or
  log-normal fit
  ([\#341](https://github.com/ehrlinger/TemporalHazard/issues/341)).** A
  row right-censored at time 0, as `Surv(0, NA, type = "interval2")`
  gives, contributes nothing to the likelihood. With any left- or
  interval-censored row in the data, these three families refused the
  whole fit instead: the objective was clamped, and
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  reported `converged = TRUE` at the starting values, with no warning
  about the data. The log-normal refused such a row on any data, and
  also refused an interval opening at 0, `(0, u]`, which is left
  censoring at `u`. Each is now evaluated as the row it is, matching the
  log-logistic and multiphase fits. Fits without such rows are
  unchanged.

- **The vignettes no longer skip every chunk in silence when the
  rendering session cannot see the installed package
  ([\#276](https://github.com/ehrlinger/TemporalHazard/issues/276)).**
  Each vignette gates its chunks on
  [`requireNamespace("TemporalHazard")`](https://ehrlinger.github.io/TemporalHazard/),
  so a render session that could not load the package produced a
  complete-looking document with no computed output and no error.
  Rebuilding the vignettes now puts the library that `R CMD build`
  installs the package into back on
  [`.libPaths()`](https://rdrr.io/r/base/libPaths.html), and under
  continuous integration a package that will not load stops the build
  and says why.

- **A multiphase
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  `scope` whose element is not a formula now says so
  ([\#328](https://github.com/ehrlinger/TemporalHazard/issues/328)).**
  `scope = list(late = c("age", "mal"))` stopped with “formula must be a
  `formula` object”, which named neither `scope` nor the phase. It now
  names `scope$late` and says a multiphase `scope` is a named list of
  formulas keyed by phase. A character vector remains a valid scope for
  a single-distribution fit.

- **`predict(newdata = )` on a multiphase fit saved before this version
  no longer gets [`scale()`](https://rdrr.io/r/base/scale.html),
  [`poly()`](https://rdrr.io/r/stats/poly.html) or `ns()` in a phase
  formula silently wrong
  ([\#307](https://github.com/ehrlinger/TemporalHazard/issues/307)).**
  Such a fit stored no phase design, so the phase was rebuilt from
  `newdata` alone, and those terms took their centering, scaling or
  basis from `newdata`’s own rows instead of the fitting data. At all of
  the fitting rows that reproduces the fit; at any other `newdata` it
  does not. At three of the fitting rows, `scale(age)` was off by up to
  96%, `poly(age, 2)` by a factor of 3e5, and `ns(age, df = 3)` by 66%.
  One row of a `scale(age)` phase came back as a zero-length prediction.

  Such a fit’s phase is now rebuilt only when that can be checked, and
  is otherwise refused with advice to give `newdata` the fitted design
  columns or to refit. A fit saved by 1.1.0 or later kept its fitting
  data, and its phase design is rebuilt from that data exactly as the
  fit built it. Reproducing the fitted rows is not enough, since a
  `cutoff` moved between two fitted ages changes no fitted row. So the
  phase formula must use only the kept data’s columns and R’s own design
  functions (a user’s function of the same name is not one), hold no
  term coded by contrasts (a factor, character or logical column,
  [`cut()`](https://rdrr.io/r/base/cut.html)), whose coding the fit did
  not record, and rebuild the fitted columns exactly. Each function must
  be written as a plain name or as `pkg::fn` with both parts written as
  names; a quoted spelling such as `base::"log"(age)` is not recognised,
  and such a phase is refused at `newdata` rather than rebuilt. A fit
  saved by 1.0.3 or earlier kept neither design nor data, so it cannot
  say which of its formula’s names were data columns: a constant `k` in
  `I(age * k)` that is gone at predict time would be taken from a
  `newdata` column named `k`. Its phase is refused at `newdata`; it
  still predicts without `newdata`, and from its design columns. A fit
  made before duplicated design column names were refused
  ([\#296](https://github.com/ehrlinger/TemporalHazard/issues/296)) is
  refused at `newdata` too, since no selection by name can tell its
  columns apart. Current fits still evaluate a formula against `newdata`
  and their environment, as [`lm()`](https://rdrr.io/r/stats/lm.html)
  does; that is
  [\#331](https://github.com/ehrlinger/TemporalHazard/issues/331).

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now bootstraps a vector-interface fit made without `data =`**
  ([\#259](https://github.com/ehrlinger/TemporalHazard/issues/259),
  [\#312](https://github.com/ehrlinger/TemporalHazard/issues/312)). It
  counted the rows to resample in the fit’s data frame, and such a fit
  has none, so every one was refused with a message that named its
  vectors `'NA', 'NA'` and sent you to the formula interface. The stored
  `time`, `status`, `time_lower`, `time_upper` and `weights` are now
  resampled together, and the replicates match those of the same model
  fitted with a formula and `data =`. Select mode (`scope =`) on such a
  fit still stops, now saying why: its candidate columns have no data
  frame to be resampled with. The other refusals now give their real
  reason too: vectors that do not have one value per row of `data =`, an
  object missing a stored vector, which names the missing argument, and
  a `data =` that is a list rather than a data frame. Only the vector
  interface accepts a list, and its bootstrap already stopped with the
  same `'NA'` message, so a list `data =` still does not bootstrap; only
  the message is new. One kind of fit is still refused, for its real
  reason: a multiphase fit saved before
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  refused a phase formula without `data =`, whose formula was ignored.
  Its stored call can no longer be refit, and resampling it returned no
  replicates and no error, so
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now refuses it with the message
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  gives. That refusal takes only the ignored-formula check: a fit
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  declines to step for other reasons, such as a phase inheriting a
  factor with more than two levels, still bootstraps.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now says why replicates failed, and warns when every one did.** Each
  replicate catches its own error so one bad resample cannot end the
  run, and it used to drop the message: a run could fail every replicate
  and return an empty `replicates` table with only `n_failed` to show
  for it. The result gains `failure_reasons`, a named integer vector
  counting each failure by its error message, or by
  `"non-finite objective (did not converge)"`, most common first. It
  sums to `n_failed`, and is empty but present when nothing failed. When
  no replicate succeeds,
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  warns, naming the most common reason. Partial failure does not warn;
  its reasons are in `failure_reasons`.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  no longer stops the whole run when a replicate’s refit returns
  something other than a fit
  ([\#333](https://github.com/ehrlinger/TemporalHazard/issues/333)).**
  Reading the objective off a bare vector was an error outside the
  replicate’s own error handling. Such a replicate now counts as failed,
  under the reason `"refit returned a <class>, not a fit object"`
  (`an <class>` when the class begins with a vowel, as in
  `"an integer"`).
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  never returns one; a stored call rewritten to another function can.
  The refusal of a `data =` that is not a data frame now names `data` in
  its message.

- **A single-distribution
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  screen that selects nothing now warns.** The “selected no covariate”
  warning compared the replicates’ parameters with `names(coef())`,
  which are `NULL` for a single-distribution fit, so its shape
  parameters `param_1` and `param_2` counted as selected covariates.
  Such a screen returned a summary of only those parameters, each at
  `pct = 100`, and said nothing. Multiphase screens already warned.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  names two more kinds of refit that are not a fit
  ([\#343](https://github.com/ehrlinger/TemporalHazard/issues/343)).** A
  refit returning a list with no `fit` was tallied as a convergence
  failure; it is now
  `` "refit returned a <class> with no `fit`, not a fit object" ``
  (`an <class>` before a vowel), in both modes. A refit whose fit held a
  finite objective but no estimates counted as a success and then ended
  the run building its replicate row; it is now a failed replicate,
  `"refit returned no parameter estimates"`.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  returns neither. A fit with no `data` frame whose call names a formula
  that was `NULL` when it ran, as a wrapper forwarding its own `formula`
  argument can leave, now stops with a message saying there are no rows
  to count, instead of `length(n) == 1L is not TRUE`.

- **The G3 late-phase shape is now accurate where `(t/tau)^gamma`
  underflows.** With a large `gamma`, event times well below `tau` take
  `(t/tau)^gamma` past double-precision underflow (about `exp(-708)`),
  and a very large `alpha` can underflow the same quantity divided by
  `alpha`.
  [`hzr_decompos_g3()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos_g3.md)
  then clamped the value to the smallest double, which froze `G3` below
  that time and put the log of `g3` wrong by more than

  100. The likelihood of those events was wrong, and the analytic
       Hessian, which differences the shape across that cliff, read a
       `log_tau` diagonal of 1.4e6 against a true 5.1e3, with no
       warning. Once the quantity falls below 1e-10, both logs are now
       computed in their limiting form, linear in `log(t/tau)`, which is
       accurate to about 1e-10. Fits with no time in that region are
       unchanged, and fits with one change only in the last digits
       unless they reached the old clamp. The SAS/C `HAZARD` code has a
       cliff here too: for `alpha > 0` its `ln(e^x + 1)` returns 0 below
       underflow, and for `alpha = 0` it already breaks down once
       `(t/tau)^gamma` is below about 1e-16. Fits that reach this region
       can differ from `HAZARD`; this package takes the accurate value.

- **`predict(newdata = )` on a model with no covariates now ignores
  `newdata`’s unused columns**, as it already did for models with
  covariates. For a `Surv(time, status) ~ 1` fit, or a vector-interface
  fit without `x`, every column other than `time` was taken as a
  covariate. The Weibull, log-logistic and log-normal fits then stopped
  with an error. The exponential fit, whose only baseline parameter is
  the log rate `log_lambda` and which has no shape parameter, used that
  log rate as the coefficient: it returned `age` times the log rate as
  the linear predictor with no error, -280 for `age = 70`, where the
  answer is 0
  ([\#300](https://github.com/ehrlinger/TemporalHazard/issues/300)).

- **A backward
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  drop now has to remove a column**
  ([\#320](https://github.com/ehrlinger/TemporalHazard/issues/320)).
  Under treatment contrasts,
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) codes an
  interaction whose main effect is absent with a full set of dummies:
  `~ z:f` gives `z:fa, z:fb`, which spans what `z, z:fb` spans. So
  dropping `z` from `~ z + z:f` removed no column, and the “reduced”
  model was the model it started from: the same coefficient count, the
  same column space, the same likelihood. The step accepted that drop
  and reported a p-value for it, while the fit still carried the
  variable. An uncapped run then stopped at the next step, where the
  interaction had become two columns, so the wrong step was masked by an
  unrelated error; a run that ended right after the drop (`max_steps`)
  returned it as a result, with `$steps` and the final model
  disagreeing. The post-drop refit is now checked against the model it
  came from, and a drop that does not reduce the design is refused with
  a reason in `$criteria$refit_failure_reasons`, as a failed refit
  already was. The forward step has refused the mirror of this, a
  candidate that adds no column, since
  [\#306](https://github.com/ehrlinger/TemporalHazard/issues/306). A
  single-distribution fit gets the same refusal and the same reason
  ([\#323](https://github.com/ehrlinger/TemporalHazard/issues/323)). Its
  refit warm-starts from a `theta` one element shorter than such a
  design needs, so it used to fail to conform first and report
  “non-conformable arguments”, which named the symptom and not the
  cause. Its reduced design is now decided before the refit.

- **A stepwise refit failure now says why.**
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  catches each candidate’s refit error so one bad candidate cannot end
  the screen, and it used to drop the message with it: the warning read
  `candidate refit failed for gb.` and nothing more, even when
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  had stopped with a message naming the problem. The four refit warnings
  (candidate, Wald fallback, post-entry, post-drop) now carry the
  refit’s error message, or say that it did not converge, and
  `$criteria$refit_failure_reasons` keeps each one, named by its
  `refit_failures` token. `refit_failures` itself is unchanged. Under
  `criterion = "score"`, which builds each candidate’s design without
  refitting, a candidate whose column name collides with a factor’s
  dummy column (numeric `gb` beside factor `g` with level `b`) is now
  declined with the reason `duplicate_column`, and a run that completes
  anyway warns about it. The check uses the name the refit’s
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) would
  give the column, so a logical `flag` (column `flagTRUE`) beside a
  factor dummy `flag` is still scored. The single-distribution score
  path used to score it against a design with two `gb` columns, so it
  could win the step and fail only at the post-entry refit, which
  stopped the screen with every other candidate untested; the multiphase
  score path declined it as `not_expandable`.

- **Backward
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now tests a dropped variable on its own coefficient**
  ([\#315](https://github.com/ehrlinger/TemporalHazard/issues/315)). The
  drop test looked a variable’s coefficient up by its bare name.
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) names a
  logical `flag`’s column `flagTRUE`, while a factor `fla` with level
  `g` owns a column named `flag`, so in `~ fla + flag` the name `flag`
  found the factor’s dummy. The run stopped with “expands to multiple
  coefficients” on `fla` before it decided anything, and that error is
  all that kept a wrong p-value out of the table: `flag` was being
  tested on the dummy (z = -1.40, against 11.39 on its own column). The
  variable is now found by its term in the design the fit stored, for
  single-distribution and multiphase fits. A fit with no stored design
  (the `time =` / `x =` interface, or a formula fit saved by 1.2.10 or
  earlier) still uses the name, which is not safe from this collision;
  there the factor’s own “expands to multiple coefficients” error still
  stops the run. Refit such a model with this version before a backward
  screen. On a single-distribution fit, a logical or two-level factor
  with no colliding column used to stop with “not found in the design
  matrix”; it is now tested.

- **Backward
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  no longer stops when `theta` is named after the covariates**
  ([\#304](https://github.com/ehrlinger/TemporalHazard/issues/304)). A
  single-distribution fit started from
  `theta = c(mu = 0.1, nu = 1, age = 0, mal = 0)` failed its first drop
  test with “Unknown coefficient name(s): ‘beta1’”. The step names a
  covariate’s coefficient by its position (`beta1`, `beta2`, …), while
  the Wald test took the names from `theta` whenever all of them were
  set. Unnamed and `beta`-named starting values ran, so the naming a
  user is most likely to write was the one that failed. The Wald test
  now names single-distribution coefficients by position, whatever
  `theta` is called. That also matters for correctness: had the names
  been matched, a covariate called `nu` would have been tested as the
  shape parameter. A fit whose `theta` holds only the shape parameters
  (`c(mu = 0.2, nu = 1)` for `~ gb + z`) fits without its covariates,
  and position would then test `mu` and `nu` as `gb` and `z`. An unnamed
  `c(0.2, 1)` already did so, reporting both covariates as highly
  significant. The Wald test now stops with an error when `theta` does
  not hold one value per shape parameter and per covariate column. It
  also refuses a `time_windows` fit by name. There each covariate has a
  coefficient per window, and `beta1` tested only the first window’s,
  while `beta2` could be another window’s coefficient of the same
  covariate, a p-value for the wrong coefficient with no warning.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now tests an entering candidate on its own coefficient**
  ([\#305](https://github.com/ehrlinger/TemporalHazard/issues/305)). The
  Wald criterion, and the Wald fallback the score criterion uses for a
  candidate it cannot score, looked the new coefficient up by the
  variable’s bare name.
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) names a
  logical `flag`’s column `flagTRUE`, so when a factor already in the
  model had a dummy column named `flag` (a factor `fla` with level `g`),
  the step tested that dummy instead: a p-value for the wrong
  coefficient, with no error and no warning. On a simulated example the
  screen reported p = 0.16 for a candidate whose own p-value was below
  1e-29, and did not enter it. The candidate is now found as the
  design-matrix column its refit added, the rule the score criterion
  already used. Single-distribution and multiphase fits were both
  affected. A candidate that adds no column, such as `z` added to
  `~ z:f` (the columns `z:fa, z:fb` become `z, z:fb`), leaves the
  likelihood unchanged; it was reported with a small p-value and
  entered, and is now an error.

  Single-distribution fits also now accept the one-column terms
  multiphase fits already did. A logical, two-level factor or character
  candidate used to stop under `criterion = "wald"` with “not found in
  the design matrix”, although the score criterion’s refusal of such a
  column names `criterion = "wald"` as the way to test it. It is now
  tested.

- **[`predict()`](https://rdrr.io/r/stats/predict.html) on a multiphase
  fit now returns an unnamed vector.** For `type = "cumulative_hazard"`,
  `"survival"` and `"hazard"`, every element was named after a parameter
  – `"constant.log_mu"`, say, on each row – because the phase parameters
  are named elements of `theta` and R carried a name onto the
  prediction: from any phase without covariates, and, for a single row
  of `newdata`, from almost any phase parameter. The values were right;
  the names were meaningless, and they followed the result into anything
  built from it. With one row, the `decompose = TRUE` and
  `se.fit = TRUE` data frames also took such a name as their row name.
  Single-distribution
  [`predict()`](https://rdrr.io/r/stats/predict.html) carried names the
  same way; see the next item
  ([\#309](https://github.com/ehrlinger/TemporalHazard/issues/309)).

- **[`predict()`](https://rdrr.io/r/stats/predict.html) on a
  single-distribution fit now returns an unnamed vector too.** For
  `type = "survival"` and `"cumulative_hazard"`, a lognormal fit named
  every value `"mu"`, and a Weibull, exponential or log-logistic fit did
  the same for a single row of `newdata`
  ([\#309](https://github.com/ehrlinger/TemporalHazard/issues/309)). As
  above, `mu` is a named element of `theta`, and R carried the name onto
  the prediction, through [`rep()`](https://rdrr.io/r/base/rep.html) for
  the lognormal and through any length-1 operand when there is one row.
  With one row, the `se.fit = TRUE` data frame also took `"mu"` as its
  row name. The values were right. `type = "hazard"` and
  `"linear_predictor"` were already unnamed.

- **`predict(newdata = )` no longer lets a design column override the
  formula variable it contradicts.** `newdata` may give a factor as its
  level (`grp = "old"`) or as the fit’s design column (`grpyoung = 1`).
  When it held both and they disagreed, the design column silently won:
  a Weibull fit of `~ age + grp` returned the “young” cumulative hazard,
  0.362, for a row given `grp = "old"`, where the answer is 0.180. When
  the formula’s variables are all present, `newdata` is now rebuilt from
  them and a design-named column is an unused extra. Design columns
  alone are used when no formula variable is given: a fit saved by an
  earlier version, or `newdata` given as design columns only. Some
  variables beside the design columns, with others missing, is now an
  error rather than a guess, because either route would ignore part of
  it. That includes a changed numeric `age` beside columns built from
  it, such as `I(age^2)` or `age:grpyoung`, which would otherwise be
  used stale: a copy of the fitted design with `age` edited gave 0.362
  for `~ age * grp` where the answer is 0.660.
  [`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  and
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md),
  which evaluate at fitted design rows or their means, declare that
  themselves, so
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  still reports the curve at `mean(age^2)` for an `I(age^2)` term, not
  at `mean(age)^2`
  ([\#272](https://github.com/ehrlinger/TemporalHazard/issues/272)).

- **`predict(newdata = )` no longer matches a single-distribution
  model’s covariates by column position.** For `dist = "weibull"`,
  `"exponential"`, `"loglogistic"` and `"lognormal"`, the covariates in
  `newdata` were multiplied into the coefficients in the order they
  appeared, whatever their names. Reordered columns gave a wrong answer
  with no error: a Weibull fit of `~ age + mal` given `newdata` with
  `mal` before `age` returned a cumulative hazard of 4.85e20 in place of
  0.25, and a survival of 0 in place of 0.78. A `newdata` missing a
  covariate could also return a value. Every prediction type was
  affected, as was the time-varying expansion. Covariates are now
  matched by name, through the same design reconstruction as the
  multiphase fix below, so a factor can be given as a level label.
  `newdata` may instead carry the fit’s design-matrix columns by name
  (`grpyoung`), which is how
  [`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  and
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  call it. A column the model does not use is ignored, and one it needs
  but `newdata` lacks is an error that names it, even when an object of
  that name exists in the workspace. An unused column also stays unused
  when it shares its name with a constant in the formula, such as
  `cutoff` in `I(age > cutoff)`. It used to replace the constant
  silently. A fit made with an unnamed `x` matrix still matches by
  position, since there is nothing else to match on, and a `newdata`
  with only a `time` column still evaluates the baseline
  ([\#267](https://github.com/ehrlinger/TemporalHazard/issues/267)).
  This rejects some `newdata` that was accepted before; see Breaking
  changes.

- **`predict(newdata = )` now evaluates a multiphase fit that has both a
  global covariate and phase-formula covariates.** A phase without its
  own formula inherits the global design, but at `newdata` it was built
  from every non-time column, so the global phase received the phase
  formulas’ variables as well as its own. No `newdata` could satisfy
  both kinds of phase:
  `hazard(Surv(t, d) ~ age, phases = list(early = hzr_phase(..., formula = ~ mal), constant = hzr_phase("constant")))`
  stopped with “non-conformable arguments” for every prediction type,
  and a factor global covariate stopped with a different error. Extra or
  reordered columns failed the same way. Such a phase is now rebuilt
  from the global formula’s own terms, factor levels and contrasts, as
  [`predict.lm()`](https://rdrr.io/r/stats/predict.lm.html) does. A
  factor can be given as a single label, and data-dependent terms such
  as `scale(x)` and `poly(x, 2)` reuse the fit’s centre, scale and basis
  instead of recomputing them from the new rows. The global formula now
  also finds a non-column variable (`cutoff` in `I(x > cutoff)`) in the
  environment the formula was written in, as
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html) does;
  before, only a global variable was found.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  stores these in `object$data$x_design`. Fits made through the vector
  interface select their columns by name, or by position when `x` was
  unnamed. Point predictions, `se.fit = TRUE` and `decompose = TRUE` are
  each checked against `exp(x beta_j) H0_j(t)` per phase
  ([\#266](https://github.com/ehrlinger/TemporalHazard/issues/266)).

- **`predict(newdata = )` on a multiphase fit with `time_windows` and a
  global covariate now returns one value per row.** The fit expands the
  design that a phase without its own formula inherits into one column
  per window (`age_w1`, `age_w2`). At `newdata` that design was rebuilt
  without that expansion, and meeting the per-window coefficients it
  returned a flattened matrix: four numbers for two rows, with no error.
  It is now expanded at the prediction times, and matches
  [`predict()`](https://rdrr.io/r/stats/predict.html) at the fitted
  data.

- **A multiphase fit made through the vector interface, given a phase
  formula it did not use for fitting, now predicts from the design it
  was fitted on.** Only the formula interface builds a phase from its
  own formula. With `hazard(time =, status =, x =)` the phase inherits
  the global `x`, and `hzr_phase(formula = )` is ignored.
  `predict(newdata = )` rebuilt that unused formula anyway. With
  `formula = ~ log(age)` and `x = cbind(age)` it multiplied `log(age)`
  by a coefficient fitted on `age`: 0.046 0.206 0.525 0.525 where the
  fit gives 0.023 0.122 0.082 0.153. Under `time_windows` it returned
  eight values for four rows. Neither gave an error.
  [`predict()`](https://rdrr.io/r/stats/predict.html) now routes each
  phase the way the fit built it, from the fit’s own record, as
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  already did; the two share one rule. A fit saved before that record
  existed is routed by its stored columns, so an old fit keeps the phase
  formula it was fitted with.

- **`predict(newdata = )` no longer lets `newdata` stand in for what a
  formula takes from outside `data`.** A formula can use a variable that
  is not a column of `data`: a constant, such as `cutoff` in
  `I(age > cutoff)` or spline knots, or an object with one value per
  fitting row. Both global and phase designs were rebuilt from all of
  `newdata`, which caused silent errors:

  - An extra column masked a constant. A `cutoff = 0` column turned
    `I(30 > 50)` into `I(30 > 0)`: 0.425 for 0.191 on a Weibull fit, and
    0.074 for 0.373 on a phase formula.
  - A row-level object kept outside `data` and absent from `newdata` was
    read from the fitting rows, in fitting order. That covered a vector,
    and a list, environment or data frame read with `$`, as in
    `~ ext$z`. With a one-row `newdata`, the prediction came back with
    one value per fitting row.

  `newdata` now supplies only the columns of `data`, so every other
  formula symbol comes from the formula’s environment, and a term that
  uses row-level values from outside `data` is refused (see Breaking
  changes). A rebuilt design whose row count differs from `newdata`’s is
  refused too.

- **`predict(newdata = )` on a multiphase fit now codes a phase
  formula’s factors as the fit did.** It rebuilt a phase’s design with a
  bare [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) at
  `newdata`, with no stored levels or contrasts, so a factor given as
  one label (`grp = "young"`, including a one-row `newdata` with a
  single character label) stopped with “contrasts can be applied only to
  factors with 2 or more levels”, and a factor whose levels were in
  another order was coded against the wrong level with no error: a wrong
  cumulative hazard. The fit now stores each phase formula’s terms,
  factor levels and contrasts (`fit$x_design`), and
  [`predict()`](https://rdrr.io/r/stats/predict.html) rebuilds the
  phase’s columns from them, matched by name. A level the fit never saw
  is an error. So is a covariate the phase uses that `newdata` lacks,
  where it was silently taken from a same-named object in the workspace;
  a `newdata` with only a `time` column still evaluates the baseline,
  every covariate at 0. `newdata` carrying only the phase’s design
  columns by name (`grpyoung`) is taken as it is; when it also carries
  the formula’s variables, the variables win, so `grp = "old"` beside
  `grpyoung = 1` is the old value, not the young one
  ([\#272](https://github.com/ehrlinger/TemporalHazard/issues/272)).
  Some of the variables beside the design columns, with others missing,
  is an error, and so is a changed variable that another design column
  is built from (`age` beside a stale `age:grpyoung`) when the others
  are missing. A fit saved by an earlier version rebuilds from its
  variables as before whenever they are all given, and refuses some of
  them beside its design columns, as it errored before. It also refuses
  a phase covariate missing from `newdata` rather than taking a
  same-named object, when it kept its fitting data (saved by 1.1.0 or
  later). A fit saved by 1.0.3 or earlier did not keep it, cannot tell a
  missing covariate from a formula constant, and still takes a
  same-named object, as before.

- **`predict(type = "survival", se.fit = TRUE)` now reports the standard
  error of the survival probability.** The `se.fit` column held the
  standard error of the cumulative hazard, `se(H)`, bit-identical to the
  column that `type = "cumulative_hazard"` returns, under a survival
  label. It now holds `S * se(H)`, the delta-method standard error of
  `S = exp(-H)`, which is what `summary.survfit()` reports as `std.err`.
  For a Weibull fit of `Surv(int_dead, dead) ~ age + mal` to
  `na.omit(avc)`, at `time = 5`, `age = 60`, `mal = 1`, where
  `S = 0.700`, the old column read 0.0706 against the correct 0.0495.
  Every path was affected: all four single distributions, multiphase
  fits, and
  [`hzr_read_outhaz()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_read_outhaz.md)
  objects. The confidence limits were already right and have not
  changed, so the `PROC HAZPRED` parity of `lower` and `upper` still
  holds. `PROC HAZPRED` prints no standard error, so there was no SAS
  value for this column to reproduce.

- **The multiphase gradient and Hessian are now right when an early
  phase’s `m` is near 0.** Both differentiate in `m` by finite
  differences, and their stencils straddled 0: the gradient’s
  (half-width about 6e-6) whenever `|m|` was smaller than that, the
  analytic Hessian’s (half-width 1.2e-4) whenever `nu > 0` and `|m|` was
  below 1.2e-4.
  [`hzr_decompos()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)
  changes formula at `m = 0`, and the `m < 0` family meets the `m >= 0`
  one in a cusp rather than continuing it, so each difference mixed two
  branches and returned neither side’s derivative. The gradient gave
  +8.4 where the true value was -20.2, on a 13-parameter fit that
  converged to `m = 2.9e-6`; the Hessian put -4.8e5 on the `m` diagonal
  where the value is about 0.7, so the standard errors of such fits were
  wrong too. Every other parameter’s gradient was unaffected.

  Both stencils now keep the sign of `m`, one-sided on the `m >= 0`
  side, where the family is smooth: there the gradient and the analytic
  Hessian are now right. Below 0 the gradient’s step is at most 1% of
  `|m|`, because the cusp varies on that scale, floored at 1e-10 so
  rounding stays bounded. The Hessian’s steps below 0 are one-sided but
  still 1.2e-4 wide: they stop the branches mixing, but for `m` within
  about 1e-4 below 0 and `nu < 2` they understate the curvature, so the
  standard error of `m` there is too large (about five times, on the fit
  the tests use). At `nu = 0` that path used to stop with an error; it
  now returns these values. Fits whose standard errors come from
  `numDeriv` – those with left- or interval-censored rows – and the
  score test’s information still difference across 0. Likelihood values
  are unchanged.

  The likelihood itself is still not differentiable at `m = 0`, so a fit
  whose optimum sits there reports a nonzero gradient. SAS/C never meets
  the point: it estimates `log|M|` with the sign fixed by the starting
  value, so `M` cannot reach or cross 0.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  estimates `m` directly and can.

- **A fit that reports convergence is now checked against SAS/C HAZARD’s
  own test for it, and continued with
  [`stats::nlm()`](https://rdrr.io/r/stats/nlm.html) when it fails the
  test.**
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)’s
  BFGS optimizer stops on the relative change in the log-likelihood
  (`control$reltol`, default 1e-5), which lets a flat ridge end short of
  the maximum with `converged = TRUE`: a 13-parameter early-CDF plus
  late-G3 model stopped 0.013 below the SAS listing’s log-likelihood,
  and synthetic fits of the same shape up to 5 units below. SAS/C
  accepts an optimum only when the relative gradient,
  `max |g_i| * max(|x_i|, 1) / max(|f|, 1)`, is at most `eps^(1/3)`,
  about 6e-6. When BFGS reports convergence and that test fails, every
  distribution’s fit is now continued with
  [`stats::nlm()`](https://rdrr.io/r/stats/nlm.html), the
  Dennis-Schnabel algorithm SAS/C’s optimizer was ported from, at SAS’s
  tolerances, and the continued point is kept only if the log-likelihood
  improves. The default `reltol` is unchanged: tightening it instead
  cost 30% to 60% more time on the test suite and broke eight or nine
  tests.

  Every fit records the test in `fit$fit$rel_gradient` (`NA` when the
  test was not applied, because the optimizer did not report
  convergence, or the gradient cannot be evaluated) and, when the
  continuation improved the fit,
  [`nlm()`](https://rdrr.io/r/stats/nlm.html)’s termination code in
  `fit$fit$polish_code`, and
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) show it. Under
  Conservation of Events the analytic score omits how the conserved
  scale moves with the other parameters, so there the test is computed
  from finite differences of the log-likelihood, as SAS/C does. The
  continuation keeps the analytic score, so a CoE fit can honestly end
  with the test not met. Only SAS/C’s two hard failures warn: code 4,
  the iteration limit, and code 5, where the likelihood kept rising
  along some direction and may have no maximum. Codes 2 and 3, where
  SAS/C prints a caution and retries, are recorded without a warning.
  The test is relative to the size of the log-likelihood, so a fit that
  meets it is within SAS’s tolerance of the maximum rather than exactly
  at it.

  Estimates of fits that used to stop short now change. One test
  depended on a detail of where BFGS stopped: it showed `gamma` and
  `eta` non-identified at `alpha = 1` by a large standard error. On that
  exactly flat ridge the Hessian is singular in theory, so whether a
  finite standard error comes out at all is numerical noise, and at the
  polished point it does not. The test now accepts either a missing or a
  100-fold larger standard error, and also checks that both fits reach
  the same log-likelihood and the same `gamma * eta`.

- **Exponential, log-logistic and log-normal fits ignored left
  truncation**
  ([\#253](https://github.com/ehrlinger/TemporalHazard/issues/253)). On
  status 0/1 rows these three families used `time_lower` only as a
  censoring bound, which applies to status 2, so a left-truncated fit
  was silently fitted as if every subject had been at risk from time 0.
  They now subtract the cumulative hazard at entry, H(time) -
  H(time_lower), as the Weibull and multiphase likelihoods already did.
  The log-likelihood, its gradient and the closed-form Hessian all carry
  the entry term.

- **[`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  reported a conservation ratio that was not one**
  ([\#254](https://github.com/ehrlinger/TemporalHazard/issues/254)). For
  a model with covariates it computed expected events from a single
  curve at the covariate means, then printed the total as the
  “Conservation ratio (E/O)”. On the covariate model in the clinical
  walkthrough vignette that printed 0.606, while the fit conserved
  events exactly (68.000 expected against 68 observed). Expected events
  are now summed per subject, each subject’s cumulative hazard at exit
  minus that at entry. For Weibull, exponential and multiphase fits with
  conservation of events, E/O is then the conservation-of-events
  identity; for log-logistic and log-normal fits it checks calibration
  in total. For a weighted fit, both observed and expected events now
  carry the case weights, since that is what a weighted fit conserves
  (the sum of w·H equals the sum of w·d). The `par_surv` and
  `par_cumhaz` columns are still the covariate-mean curve, for plotting
  against Kaplan-Meier, and the risk-set counts and Kaplan-Meier columns
  stay unweighted. Unweighted intercept-only fits without entry times
  are unchanged.

- **[`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  drew the mean-patient curve at covariates of 0** for a multiphase fit
  whose covariates enter only through the phase formulas. Such a fit has
  no global design matrix, so the `par_surv` and `par_cumhaz` columns
  were predicted from time alone, which set every phase covariate to 0.
  They now use each phase’s design-matrix column means, so a factor
  enters as the proportion of patients in each level.

- **[`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  stopped on a multiphase fit with both a global covariate and
  phase-formula covariates, and every multiphase fit carried a
  `par_cumhaz_time` column**
  ([\#263](https://github.com/ehrlinger/TemporalHazard/issues/263),
  [\#264](https://github.com/ehrlinger/TemporalHazard/issues/264)). With
  `Surv(...) ~ age` and a phase formula `~ mal`, the mean-patient curve
  was built from the global covariates alone, so
  [`predict()`](https://rdrr.io/r/stats/predict.html) found no `mal`
  column and stopped before the expected-event tally. The curve is now
  evaluated at the column means of each phase’s own design matrix, for
  global, phase-formula and mixed covariates alike. With `time_windows`,
  a multiphase fit’s output had twice as many rows as grid times. The
  mean patient now carries the covariate means in the window that
  contains each time, for every phase built on the global covariates,
  including one whose formula the fit could not evaluate without `data`.
  A multiphase fit that dropped rows with a missing phase covariate is
  now refused: its design matrix is shorter than the data, and the
  per-subject tally recycled it and gave a wrong total with only a
  length warning. Separately, the `par_cumhaz_<phase>` columns were
  chosen by dropping `total` from the decomposition, which let its
  `time` column through as a phase; they are now chosen by phase name.

- **[`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  had five smaller errors**, found by Copilot’s and r-reviewer’s reviews
  of [\#285](https://github.com/ehrlinger/TemporalHazard/issues/285).

  - [`seq()`](https://rdrr.io/r/base/seq.html) builds grid times that
    differ from the data times in the last binary digits, and they were
    matched with a fixed tolerance of 100 machine epsilons. Above 128
    that is smaller than the gap between adjacent doubles, so at times
    in days or months events fell off the grid: 180 of 197 were counted
    on a `seq(150, 300, by = 0.1)` grid. The tolerance now scales with
    the time.
  - With a custom `time_grid`, `n_risk` between Kaplan-Meier times
    carried the previous count forward, so it kept subjects who had left
    and missed ones who had entered. It now counts the risk set at each
    grid time.
  - An unsorted grid made the cumulative columns non-cumulative. The
    grid is now sorted, with repeated times dropped.
  - With an event at time 0, `km_surv` at 0 was averaged with 1.
  - For a fit with both `time_windows` and entry times, expected events
    took H(entry) in the entry-time covariate window, while the
    likelihood uses the exit-time window. E/O came out 1.052 on a
    Weibull fit that conserves events.

- **[`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  places each subject at the Kaplan-Meier time
  [`survfit()`](https://rdrr.io/pkg/survival/man/survfit.html) gave it**
  ([\#286](https://github.com/ehrlinger/TemporalHazard/issues/286)).
  [`survfit()`](https://rdrr.io/pkg/survival/man/survfit.html) merges
  exit times that are closer together than its tolerance. The
  per-subject tallies added above for
  [\#254](https://github.com/ehrlinger/TemporalHazard/issues/254)
  matched each subject’s raw time instead, so a merged subject fell off
  the default grid and out of both tallies. On a fit with entry times,
  55 of 68 events were counted and E/O read 1.22. This came in with the
  [\#254](https://github.com/ehrlinger/TemporalHazard/issues/254) change
  and never shipped.
  [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  now also warns when a subject cannot be placed on the default grid,
  rather than leaving it out silently.

- **A Weibull fit with one masked variance reported the others on the
  wrong scale.** When the Hessian inverse has a non-positive variance,
  its row and column are set to `NA`. The delta-method transform from
  the internal `(alpha, psi)` scale to the reported `(mu, nu)` scale was
  then skipped for the whole matrix, so the surviving standard errors
  stayed on the internal scale beside `(mu, nu)` estimates, with no
  error. A masked `alpha` printed `SE(psi)` as the standard error of
  `nu`, off by a factor of `nu`; a masked `psi` printed `SE(alpha)` as
  the standard error of `mu`, which depends on `psi` and has no valid
  standard error there. The transform now runs on the finite block and
  carries the mask through the Jacobian: a reported parameter is `NA`
  exactly when it depends on a masked one. Exponential, log-logistic and
  log-normal fits are unaffected; they report on the scale they are
  optimised on.

- **A [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
  object passed as `status` is now translated, as the formula interface
  always did**
  ([\#226](https://github.com/ehrlinger/TemporalHazard/issues/226)).
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) codes censoring
  with different integers from this package, and the vector interface
  took the object’s second column unchanged. Under `type = "left"` a
  left-censored row was fitted as right-censored; under `"interval"` and
  `"counting"` the second column is not the status at all, so the fit
  read `time2` or `stop` as status codes. There was no error and no
  warning, and `objective = "sas"` could not see a left-censored row to
  refuse it. Both interfaces now read the `Surv` through one internal
  helper, driven by its `type`, so they store the same status and bounds
  and give the same fit. The bounds a `Surv` carries are taken from it;
  a `time`, `time_lower` or `time_upper` that disagrees with them is an
  error rather than being silently replaced.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  resamples those bounds too, although they never appear in the stored
  call.

- **`.` in a
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  formula no longer puts the response in the design**
  ([\#273](https://github.com/ehrlinger/TemporalHazard/issues/273)).
  `Surv(int_dead, dead) ~ .` expanded `.` to every column of `data`,
  including `int_dead` and `dead`, so the outcome was fitted as a
  predictor. With starting values sized for those extra columns the fit
  converged, with no error and a log-likelihood far above the correct
  model’s. With starting values sized for the real covariates it stopped
  with “non-conformable arguments”, which did not name the cause, and
  `predict(newdata = )` demanded the response columns. `.` now means
  every column the
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) term does not
  use, as in
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html), so
  a `~ .` fit gives the same design and estimates as the formula written
  out in full. A `data` with no other column gives a model with no
  covariates, and there `.` beside other terms is an error. **Estimates
  from an earlier `~ .` fit change**, and so does the length of `theta`
  it needs. A `.` in `hzr_phase(formula = )` is fixed separately
  ([\#277](https://github.com/ehrlinger/TemporalHazard/issues/277)). A
  right-hand-side variable that is not a column of `data` is now looked
  up where the formula was written, so a variable local to the calling
  function resolves instead of failing with “object not found”.
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md),
  which resamples only the rows of `data`, refuses such a fit
  ([\#278](https://github.com/ehrlinger/TemporalHazard/issues/278)).

- **`hzr_phase(formula = ~ .)` no longer puts the response in the phase
  design**
  ([\#277](https://github.com/ehrlinger/TemporalHazard/issues/277)). A
  phase formula’s `.` was expanded by
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html) against
  every column of `data`, including the columns of the
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) term, so the
  outcome was fitted as a phase covariate and the fit converged with no
  error.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now writes `.` out once, before fitting, the same way as for the
  global formula
  ([\#273](https://github.com/ehrlinger/TemporalHazard/issues/273)):
  every column the
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) term does not
  use. The fitted object stores the written-out formula, so
  `predict(newdata = )` no longer needs the response columns. On the
  vector interface (`time =`, `status =`) no
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) term says which
  columns hold the response, so a phase formula with `.` is now an error
  there; write the phase’s terms out. **Estimates from an earlier fit
  with `.` in a phase formula change.**

- **[`hzr_argument_mapping()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_argument_mapping.md)
  listed DELTA as implemented.** Its `implementation_status` was
  `"implemented"` and its `r_parameter` read “(absorbed by decompos)”,
  while the row’s own notes say a non-zero DELTA is refused or flagged
  and never fitted
  ([\#181](https://github.com/ehrlinger/TemporalHazard/issues/181)). The
  row is now `"planned"` with `r_parameter` “(not implemented)”, so
  `hzr_argument_mapping(include_planned = FALSE)` no longer includes it.

- **A multiphase stepwise step now adds to the covariates a phase
  inherits, instead of replacing them**
  ([\#284](https://github.com/ehrlinger/TemporalHazard/issues/284)). A
  phase with no formula of its own uses the global formula’s covariates.
  Entering a variable into such a phase built a formula holding only the
  new variable, so `early.age` became `early.mal`: the refitted model
  had lost a covariate, its log-likelihood fell (-196.44 to -204.43 on
  `avc`, with the control the tests use), and the step reported `mal`
  entering at p = 5.9e-05, a p-value from that smaller model. The model
  the step describes, `early ~ age + mal`, gives p = 5.4e-04. The step
  now starts from the inherited terms, so it fits that model and reports
  its p-value. Drops start from the inherited terms too, and the
  inherited covariates are now drop candidates. The default score
  criterion used to stop on this case, reporting that the candidate
  “could not be added to the model”; it now scores it. Two related
  defects are fixed with it. Dropping a phase’s last covariate set its
  formula to NULL, which made the phase inherit the global covariates
  again, so a later “drop” could bring `age` back; it now leaves `~ 1`.
  And the score test pinned a candidate in the phase’s last slot, which
  is wrong after an interaction:
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) puts
  main effects first, so with `age * mal` it scored `age:mal` in the
  candidate’s place. It now finds the candidate’s column by name. That
  one affected phases with their own formula too. **Selected models and
  p-values change** for any multiphase screen that stepped a phase
  without a formula while the global formula had covariates, or scored a
  candidate for a phase with an interaction.

### Known limitations

- **A g3 phase under `constraint = "eta_gamma"` can still report a
  finite, warning-free `gamma` while the likelihood rises toward
  `gamma = Inf`
  ([\#418](https://github.com/ehrlinger/TemporalHazard/issues/418)).**
  As `gamma` grows the g3 form tends to a corner law, the likelihood has
  a finite limit there, and when the data prefer a sharp bend there is a
  supremum and no maximum. A fit that stops short of it can report
  `converged = TRUE` with an ordinary-looking `gamma` and standard
  error, and nothing warns, because the Hessian at that point is well
  conditioned. This release refuses and rewrites the `FIXGE2` setups
  PROC HAZARD does (see Bug fixes). It does **not** detect this case,
  which needs a profile comparison against the corner law. Until it
  does, **for a constrained g3 phase, compare the log-likelihood at a
  much larger `gamma` before trusting `gamma`-hat**. The fitted hazard
  is barely affected away from `tau`; it is the inference about `gamma`
  that is at risk.

- **In a two-way
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  screen, `$scope$frozen` can name a variable the final model excludes
  ([\#378](https://github.com/ehrlinger/TemporalHazard/issues/378)).**
  With `direction = "both"`, each iteration makes a forward step and
  then a backward step, and the protected sets are fixed when the
  iteration starts, so a variable that the forward step freezes can
  still be dropped by the backward step that follows. Forward-only and
  backward-only screens are not affected: neither makes both steps in
  one iteration, so their `$scope$frozen` and final model agree. It is
  then reported as frozen while the selected model does not contain it,
  and nothing warns. When they disagree, **trust the final model and
  `$steps`**, which records both the `"frozen"` row and the `"drop"`
  after it; read `$scope$frozen` as the variables that reached the
  `max_move` cap, not as variables held in the model. This release does
  not change the behaviour: correcting the timing alone was measured to
  keep variables above `slstay` at the default `max_move`, so it is
  deferred to be fixed together with how moves are counted
  ([\#379](https://github.com/ehrlinger/TemporalHazard/issues/379)).

## TemporalHazard 1.2.10

### New features

- New
  [`hzr_repeated_events()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_repeated_events.md)
  rebuilds the input to a repeated-events hazard model. From a long data
  set with one row per candidate event per subject, it returns one row
  per inter-event segment, with the segment’s start time, duration and
  running event count. It reproduces the SAS macro `%repeat`, which
  built this input for the repeated-events `HAZARD` jobs and whose
  output was seldom saved, so those jobs can now be run again in R. It
  refuses input that would otherwise give a plausible but wrong result –
  a non-numeric time, follow-up or indicator column, a factor `id`, a
  missing `followup` value, or an empty data frame – and warns, naming
  the subjects, when an event falls after the end of follow-up, when
  `followup` varies within a subject, or when a missing time leaves a
  segment undefined. As in the macro, `rcensor` and `event` can both be
  1 on the same row; see
  [`?hzr_repeated_events`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_repeated_events.md).

### Bug fixes

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now starts an unspecified shape parameter where `PROC HAZARD` starts
  it, not where
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  does.** A `PARMS` statement that named only some of a phase’s shape
  operands had the rest filled from
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)’s
  defaults, and three of them disagree with the reference C
  (`src/hazard/stmtprc.c`): `NU` starts at 2 rather than 1, `M` at 1
  rather than 0, and `ETA` at 2 rather than 1. Since the multiphase
  likelihood is multimodal, a different starting vector can reach a
  different optimum, so this was a fidelity divergence rather than a
  cosmetic one. The defaults are now `PROC HAZARD`’s, and the emitted
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  call names every shape argument explicitly so that what is printed and
  what reaches the optimizer cannot disagree. `TAU` is the exception,
  because `PROC HAZARD` derives it from the data: an unspecified `TAU`
  becomes `0.75 * Tmax` (`src/hazard/readobs.c`) and one written as
  non-positive becomes `2 * Tmax / 3` (`SETG3()`). Neither can be
  reproduced at parse time, so such a phase is emitted at `tau = 1` and
  recorded in `$untranslated`, naming whichever rule applies – unless
  `SETG3_ignore_tau()` does, which pins `TAU` at 1 anyway. No job in the
  *public corpus* is partially specified, so no corpus translation
  changes; the package’s own end-to-end fits test does carry a partial
  block (`MUE THALF NU MUC`, no `M`), and its early phase now starts at
  `m = 1`.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now pins `TAU` where `SETG3_ignore_tau()` pins it.** When `ALPHA` is
  fixed at 1, `setg3.c:378-379` sets `TAU` to 1 *and* fixes it; the
  emitted
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  call mirrored neither, leaving `TAU` free. At `alpha = 1` the `G3`
  form collapses to `(t/tau)^(gamma*eta)`, so `log_mu` and `log_tau` are
  exactly aliased: the translated fit converged onto a flat ridge and
  returned no standard errors for either, with nothing in
  `$untranslated` to say so. The emitted call now carries `tau = 1` and
  `"tau"` in `fixed`, which identifies `log_mu` again. Jobs whose
  `PARMS` named a different `TAU` additionally record a row, since that
  value is used by neither `PROC HAZARD` nor the translation. No corpus
  translation changes: every late-phase block in the public corpus
  already writes `TAU=1 FIXTAU`, so the emitted calls are byte-identical
  before and after (checked by running the parser over all of them).
  What changes there is that those jobs no longer need a warning.

  The same branch’s `ETA` fix (`setg3.c:405`) is mirrored too: with
  `GAMMA` and `ETA` both free at `alpha = 1` the pair is exactly
  singular, and
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  previously left both free and fitted the ridge. On the package’s own
  fixture that moves `gamma`’s standard error from 7.5 to 0.02. This
  replaces an `$untranslated` row with a faithful translation.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now reports the whole of what `SETG3()` would do to a late phase, and
  mirrors only the part that has to be mirrored.** `PROC HAZARD` does
  not optimize from the operands `PARMS` supplies: `SETG3()` rewrites
  them first, and refuses some jobs outright. The translator now walks
  that function (`src/model/setg3.c`) and records both, splitting them
  on a single principle:

  - A rewrite that resolves an **exact non-identifiability** is
    *mirrored*, because the degeneracy is algebra and is just as real
    in R. There are two, both in `SETG3_ignore_tau()`: the `TAU` pin and
    the `ETA` fix, described above.
  - Every other rewrite keeps `PROC HAZARD` inside a numerical branch it
    can evaluate – the role `g3flag` plays, which
    [`hzr_decompos_g3()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos_g3.md)
    does not need because it carries the general four-parameter `G3`
    form. Copying those would import a SAS limitation into R, and
    reaching a late shape the reference implementation cannot is a
    purpose of this package. They are *recorded* in `$untranslated`, so
    a SAS parity run knows why the starting values differ.

  In practice this covers `SETG3_verify_ge_2()`’s push of `GAMMA * ETA`
  clear of 2 (which the `PROC HAZARD` defaults `gamma = 1`, `eta = 2`
  trip exactly, so it applied to every defaulted non-`WEIBULL` late
  phase), the value substitutions in all eight sign branches, and
  `SETG3_alpha_fixup()` / `SETG3_alpha_gener()` deriving `ALPHA` from
  `GAMMA * ETA`.

  Nine refusal codes can now be recorded rather than emitted as runnable
  fits, where previously only `SETG3980` was – and that one only for
  `alpha = 0`, not for the negative `ALPHA` that raises it too. (All
  sixteen are mirrored from the C, but seven guard conditions the entry
  checks at `setg3.c:269-284` have already refused, so no input reaches
  them; an exhaustive search in the tests pins which nine are live.)

  One correction to a rule this package had recorded wrongly: an
  **unspecified** `TAU` does not reach `SETG3()` as the value
  `stmtprc.c` starts it at, 0. `src/hazard/readobs.c:153-154` replaces
  it with `0.75 * Tmax` on an active late phase, and `readobs()` runs
  before `SETG3()` (`hazard.c:276` against `:292`). So an absent `TAU`
  starts at `0.75 * Tmax`, not `2 * Tmax / 3` – that rule
  (`setg3.c:317`) governs only a `TAU` the job wrote as non-positive –
  and a bare `FIXTAU` cannot raise `SETG3900`. `ALPHA = 0` **with**
  `FIXALPHA` is the limiting exponential in both implementations and
  still translates cleanly; left free, `SETG3` derives an `ALPHA`
  instead, which is now reported.

  No corpus job is affected: every late-phase block in the public corpus
  carries `WEIBULL`, which returns at `setg3.c:347` before the sign
  dispatch, and all of them write `TAU=1 FIXTAU ALPHA=1 FIXALPHA` with a
  positive `GAMMA` and `ETA`. Verified by running the parser over all of
  them before and after.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  no longer builds a phase that `PROC HAZARD` would not.** A `PARMS`
  statement names its phases with `MUE`, `MUC` and `MUL`; the shape
  operands (`THALF`/`NU`/`M` early, `TAU`/`GAMMA`/`ALPHA`/`ETA` late)
  only shape a phase that already exists. The translator had this the
  other way round and keyed on the shape operands, so
  `PARMS MUE=0.2 THALF=1 NU=1 TAU=2 GAMMA=1.5` emitted a two-phase model
  against `PROC HAZARD`’s one – carrying an invented `mu` starting value
  of 0.1 for the phase that should not have been there, and offering
  nothing in `$untranslated` to say so. In the reference C only
  `setparmno()` sets `C->phase[n]`, and only when that `MU` is greater
  than zero (`src/hazard/setparmno.c`); the seven shape operands are
  registered by `setprmf()`, which never touches it. A phase is now
  built only when its own `MU` was specified and positive – so a `MUC`
  of exactly zero no longer builds a constant phase either, where before
  the translator tested only whether the keyword was present. Shape
  operands belonging to a phase that never activated are recorded in
  `$untranslated` rather than dropped, since `PROC HAZARD` zeroes them
  (`src/hazard/stmtprc.c`) and skips their covariates
  (`src/hazard/setstat.c`). A job that activates no phase at all is now
  **refused** rather than translated – whether its `PARMS` named no
  positive `MU`, or it carried no `PARMS` statement whatsoever.
  `PROC HAZARD` does not run such a job: `src/hazard/modterm.c` raises
  `ERROR 1001: No phase selected` and the procedure exits before
  computing any results, so there is no fit for a translation to be
  faithful to. The translator previously emitted a runnable
  single-distribution fit and reported full token coverage; it now emits
  a [`stop()`](https://rdrr.io/r/base/stop.html) in place of the
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  call, as it already did for `LCENSOR` combined with `ICENSOR`. The two
  cases are one state rather than two: `src/hazard/stmtprc.c` zeroes all
  three phases at initialization and only `setparmno()` turns one back
  on, so a job with no `PARMS` has no active phase for the same reason a
  `PARMS` naming `MUE=0` does. `modterm()` is reached on every job, not
  only once a multiphase model has been selected – its one call site in
  `outmods()` is unconditional in the procedure’s main sequence.

  The refusal fires only when every `PARMS` operand was understood. A
  statement this parser could not read is recorded, operand by operand,
  but never refused: `PARMS MUE = 0.2 THALF = 1` (spaces around `=`)
  parses to nothing here while `PROC HAZARD`’s own lexer discards
  whitespace and runs the job with an active early phase, so refusing it
  would stop a job the reference accepts. A second `PARMS` statement
  also now adds to the first rather than replacing it, matching the
  single field table `parmprc()` reads once after all statements are
  processed.

  One job in the public `hazard` corpus changes, and only to drop a
  claim that was wrong: the second `%HAZARD` block of
  `dist/examples/hm.dthar.TGA.sas` is a documentation template carrying
  literal `?` placeholders, which the reference would reject as a syntax
  error rather than as `ERROR 1001`. (That file’s first block is a valid
  `PARMS` activating two phases and is unaffected.) Its per-operand rows
  are unchanged. No corpus job is refused.

- **[`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  no longer discards the `ALPHA` and `ETA` a `PARMS` statement specified
  alongside `WEIBULL`.** The translator read the bare `WEIBULL` keyword
  as a request to constrain the late phase to `alpha = eta = 1` and
  pinned both. `SETG3_weibull()` in the reference C
  (`src/model/setg3.c`) is the *generalized* Weibull – it admits all
  positive parameter values, validates `gamma > 0`, `eta > 0` and
  `alpha >= 0`, and assigns nothing. A production job carrying
  `alpha = 2.501719 ... eta = 0.1365255 weibull` therefore translated to
  a seven-parameter fit where `PROC HAZARD` estimated nine, with both
  starting values replaced by 1 and no warning. `WEIBULL` now leaves
  `ALPHA` and `ETA` as `PARMS` gave them, free unless an explicit
  `FIXALPHA`/`FIXETA` pins them. The `G3`-collapses-to-Weibull identity
  at `alpha = eta = 1` is real and unchanged; it was simply not what the
  keyword requests.

## TemporalHazard 1.2.9

### Bug fixes

- **The phase-identifiability warning no longer names a cause that did
  not occur.** `variation` is the relative range of a phase’s
  contribution across the observed times, so it collapses for every
  phase when those times carry nothing that separates them. The
  saturated scan fired anyway: with `time = rep(2, 20)` it told a
  `constant` phase that its shape parameters were unidentified, when a
  `constant` phase has none, and blamed a short half-life. A single-row
  fit produced the same text.

  That case is now reported in its own words, under a condition that
  takes two things together: the observed times’ own relative range is
  below the tolerance, *and* no phase’s contribution varies across them.
  Neither half is sufficient. The range alone would condemn times
  bunched far from the origin, where a steep phase can be fully
  identified; the phase measures alone would condemn well-spread times
  whenever a single phase saturates. Because the range is relative,
  near-ties reach the condition as exact ties do – `c(100, 100.000001)`
  produced the old wording verbatim. Per-phase saturation and absence
  over well-spread times are reported exactly as before, and the
  condition is now caught even when every phase carries covariates,
  where the per-phase measures are withheld and previously nothing was
  said at all.

  Two related corrections. A phase that has not started is reported as
  absent even in a left-truncated fit, since that test rests on the
  share and not on how the times are spread. And when the
  counting-process entry times or interval bounds supply enough
  evaluation points, the degenerate-times verdict is withheld – and
  “enough” is counted rather than assumed. With the event times tied,
  each added point supplies one more functional of the parameters, so
  one more than the number of added points must reach the number of
  **free** parameters. The package’s default two-phase model has five,
  and pinning a phase’s shapes lowers the bar because those parameters
  are no longer free. Points that add nothing do not count: a zero entry
  time, a bound equal to an event time – both of which
  `Surv(type = "interval")` synthesises for every row – or a bound the
  objective never reads, since `time_upper` is live only for
  left-censored and interval rows. Counting any of those silenced this
  warning on data that needed it while changing no likelihood value.

  The message also no longer names shape parameters for a model that has
  none. A single `constant` phase is now silent, since one functional
  determines its `mu` exactly; two `constant` phases still warn, since
  only their sum is determined, but the wording says the phases cannot
  be told apart rather than naming shapes they do not have.

  Where the times are NOT degenerate, the per-phase saturation message
  is reported regardless of the bounds, so adding a `start` column no
  longer removes a correct diagnostic
  ([\#211](https://github.com/ehrlinger/TemporalHazard/issues/211)).

  Known limitation, unchanged by this work and stated rather than
  implicit: the per-phase measures are taken over the event times alone,
  and the count of evaluation points is deliberately conservative – it
  does not credit the extra functional a zero entry time makes
  separately observable, so a fit can be warned about while being
  identified. That cuts both ways. A phase can be flat across the event
  times while its shape is identified through the bounds, so the
  saturated message can overstate what is lost; and the counting rule
  above is a *local* identification argument for tied event times, so a
  fit can clear it and still have a flat direction the guard does not
  see, in which case nothing is said at all. Tracked in
  [\#228](https://github.com/ehrlinger/TemporalHazard/issues/228).

- **The SAS nomogram parser no longer deletes a whole-year time
  column.** The `PROC PRINT` observation counter is identified as a
  leading column running exactly `1..n`, which rested on no measurement
  column ever being a gapless 1-based integer run – true of the corpus
  in hand, not of SAS listings. A counter-suppressed nomogram on a
  whole-year grid prints `YEARS` as `1.0000, 2.0000, 3.0000`, and the
  parser deleted the time key. Because the remaining columns then
  matched the header count, the shape check that would have caught it
  passed: the listing parsed, and the comparison ran against a table
  with no time column.

  The header now decides: a leading column the header names as a counter
  is dropped whatever values it carries, which also fixes the reverse
  case – page two of a paginated listing starts at 41, and requiring a
  `1..n` run left that counter in the data. The labels are matched
  case-insensitively, after the leading underscore the parser strips, so
  SAS’s `_N_` is recognised. A `1..n` run under a name the parser does
  not know is now kept and warned about rather than silently dropped:
  the listing cannot distinguish a counter spelled a new way from a
  measurement that happens to run `1..n`, and an extra column is visible
  where a deleted one is not
  ([\#212](https://github.com/ehrlinger/TemporalHazard/issues/212)).

- **A phase named `total` is now rejected rather than silently losing
  its contribution.** `total` is the key the multiphase
  cumulative-hazard accumulator is stored under, so
  `phases = list(total = hzr_phase("cdf"), ...)` overwrote that phase’s
  own contribution vector with the summed hazard. The fit returned
  normally; the phase then reported a contribution share of exactly 1
  and the identifiability diagnostic read it as dominating the model.
  The name is reserved across the decomposition and prediction output as
  well, where it labels the total column.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  and
  [`hzr_theta_names()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_theta_names.md)
  – which applies the same validation – now stop with an explanatory
  message, and the reservation is documented on the `phases` argument
  ([\#214](https://github.com/ehrlinger/TemporalHazard/issues/214)).

- **`objective = "sas"` data defects are reported as data defects.** The
  two conditions the SAS objective imposes – no left-censored rows, and
  a positive width on every interval-censored row – are pure functions
  of the data, but were checked inside the objective. The optimizer’s
  per-start handler caught them and reported “produced no usable fit
  from N starts”, which reads as a convergence problem and invites
  raising `n_starts`: a remedy that cannot work, because the condition
  is identical at every start.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now checks both before any optimization, and the interval-width
  message reports the offending row in the data rather than its position
  among the interval rows. The guards inside the objective and gradient
  are unchanged, since the gradient is reachable without
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  ([\#213](https://github.com/ehrlinger/TemporalHazard/issues/213)).

- **Behaviour change:** because those preconditions are properties of
  the data and not of the fit, they are now checked whenever
  `objective = "sas"` is specified, including `fit = FALSE`.
  `hazard(..., fit = FALSE, objective = "sas")` on left-censored or
  zero-width-interval data previously returned a `hazard` object
  carrying an objective it could never be fitted with; it now stops. An
  `NA` in `status` under `objective = "sas"` is also reported by
  argument and row, rather than as a bare
  `missing value where TRUE/FALSE needed`.

  Note this reaches only the codes
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  is given. On the **vector** interface a
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
  object is unclassed without translating its codes, so they mean
  something else on arrival, and what goes wrong depends on `type`:
  under `type = "left"` a left-censored row is coded `0` and is fitted
  as *right-censored*; under `type = "interval"` it is coded `2` and is
  read as an *interval* of zero width, which this guard then rejects;
  and a genuine interval row, coded `3`, matches no branch of the
  likelihood and contributes nothing. The formula interface translates
  and is guarded. That asymmetry is a pre-existing defect of the vector
  path, tracked in
  [\#226](https://github.com/ehrlinger/TemporalHazard/issues/226).

### Testing

- **The SAS parity tests for `hz.te123.OMC` fit 1 and `hz.tm123.OMC`
  still described the P1
  [\#6](https://github.com/ehrlinger/TemporalHazard/issues/6)
  Conservation-of-Events gap that PR
  [\#65](https://github.com/ehrlinger/TemporalHazard/issues/65) closed,
  and their tolerances were set from that gap rather than from the
  code’s behaviour.** Fit 1 asserted the log-likelihood within `0.2`
  where R and SAS now agree to 1.3e-04, `hz.tm123.OMC` within `0.5`
  against 4.6e-04, and neither asserted `MUE` at all, each carrying a
  comment quoting a value the fix had already moved. Restoring the
  pre-PR-#65 defect – dropping the entry-time term from
  [`.hzr_conserve_events()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_conserve_events.md)
  – left every one of those assertions passing, so they could not have
  caught the regression they were nominally about. The log-likelihood
  tolerances are now `1e-5` (relative), both Conservation-of-Events
  intercepts `MUE` and `MUL` are asserted, and each fit first checks
  `conserve_applied`, since CoE disables itself silently on unsupported
  data. The same mutation now fails six assertions.

  `MUL` is compared as a ratio to the SAS value rather than directly,
  and that distinction is the point rather than a detail.
  `expect_equal()` divides by `mean(abs(expected))` only when that
  exceeds `tolerance`; `MUL` is 2.1e-04, below any tolerance worth
  setting for it, so a direct comparison silently becomes an *absolute*
  one – `MUL = 0` passes at `5e-04`, and so does the regression above. A
  first version of this change asserted `MUL` directly and reproduced,
  in the fix, the defect it was removing. Against an expected value of
  `1` the comparison is relative, as the tolerance implies.
  `hz.te123.OMC` fit 2’s pre-existing `MUL` assertion sat 7% above that
  branch point and moves to the same form. `hz.te123.OMC` fit 2’s
  log-likelihood tolerance goes from `1e-2` to `1e-5` for the same
  reason; it carried no stale claim, but `1e-2` admitted a drift of 3.1
  in log-likelihood on a quantity matching to 1.5e-04. No package code
  changed.

## TemporalHazard 1.2.8

### New features

- **New
  [`hzr_theta_names()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_theta_names.md)**
  returns the names of a multiphase `theta` vector, in the order `theta`
  requires, before any fit runs. Use it to check a hand-written starting
  vector against the specification it belongs to:

  ``` r

  phases <- list(early = hzr_phase("cdf"), late = hzr_phase("g3"))
  stopifnot(length(theta0) == length(hzr_theta_names(phases)))
  setNames(theta0, hzr_theta_names(phases))
  ```

  `theta` is positional and its entries are not on a common scale – the
  late phase logs `mu` and `tau` but carries `gamma`, `alpha` and `eta`
  naturally – and **wrapping the wrong element in
  [`log()`](https://rdrr.io/r/base/Log.html) produces a fit, not an
  error**. A comment describing the order is therefore not enough for a
  template that ships to many studies, which is what prompted this: the
  order is a property of the phase specification and changes the moment
  an author adds, removes or retypes a phase.

  The function is a thin wrapper over the naming the optimizer itself
  uses, not a second implementation of it.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)’s
  optimizer, the score test’s re-expansion and this function now all go
  through one internal helper, so the order documented here cannot drift
  from the order a fit produces — a test asserts the two are identical
  for three different phase specifications. Phase validation is shared
  too, so unnamed phases get the same `phase_1` / `phase_2` labels a fit
  will give them.

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)’s
  `$steps` frame gains a `stat_type` column**, saying what the `stat` on
  that row is and so which reference distribution recomputes its
  p-value: `"score_q"` (chi-square on `df`), `"wald_z"` (standard
  normal) or `"wald_chisq"` (chi-square on `df`).

  `df` could not tell these apart. A scalar Wald is reported as a *z*,
  not as its square, so it and a score Q are both recorded at `df = 1`
  while calling for different distributions. The gap was widest on a
  candidate rescued by the Wald fallback added in 1.2.7: that row
  carries a Wald z under `criterion = "score"`, where every neighbouring
  row carries a Q. The selection was right and `p_value` was right, but
  a reader recomputing a p-value from `stat` the way the neighbouring
  rows permit got an answer wrong by dozens of orders of magnitude.
  Under `criterion = "score"` the *entry* rows reading `"wald_z"` are
  the ones the fallback rescued — filter on
  `action == "enter" & stat_type == "wald_z"`. Drop rows are always
  Wald-tested under that criterion, following SAS, so they read
  `"wald_z"` whether or not the fallback fired.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  reports Wald fallbacks in select mode**, through
  `$n_wald_fallback_replicates` and `$n_wald_fallbacks`, with a warning
  when either is non-zero. Every replicate runs under
  [`suppressWarnings()`](https://rdrr.io/r/base/warning.html), so a run
  in which the fallback fired throughout previously reported nothing at
  all – and the bootstrap is where a wholesale substitution matters
  most, since those entries drive the pooled selection frequencies.

- **The nomogram parser accepts `lines =` as well as `path =`.** A
  multi-fit listing needs each nomogram attributed to the fit whose
  block contains it, not to the file. Previously a caller who had
  already split the listing by fit had to write each block back out to a
  temporary file to parse it, which is a workaround rather than an
  interface. Passing the lines directly now works, and is what makes the
  multiple-nomogram warning actionable.

### Bug fixes

- **`objective` is now recorded on the fit, so refits keep the
  estimand.** `hazard(objective = "sas")` was accepted and acted on by
  the optimizer, but the choice was never stored on the object.
  Everything that rebuilds a
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  call from `fit$spec` therefore reverted to `objective = "likelihood"`:
  every
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  candidate refit, the Wald-fallback refit and each accepted move, plus
  the score test’s numeric Hessian and gradient.

  Selecting on a `"sas"` base fit consequently differenced
  `delta_logLik`, `aic` and `delta_aic` across *two different
  estimands*, and the score statistic was computed against a likelihood
  the fit had not been fitted to. On the esophagectomy reference the two
  objectives differ by about 22 log-likelihood units – larger than most
  single-variable effects – and the run produced a full `$steps` table
  with no error and no warning.

  `fit$spec$objective` now records it, and one accessor feeds every
  consumer so they cannot drift apart. A fit that carries no `objective`
  predates the argument and is read as `"likelihood"`, which is what it
  was.

  Note the asymmetry this had created:
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  *refit* mode re-evaluates the stored call, which did carry
  `objective = "sas"`, so it was already consistent; *select* mode goes
  through the scope refit and was not.

  Following from this, **`objective` cannot be overridden per refit.**
  Passing it through
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)’s
  `...` is accepted when it restates the base fit’s own objective and
  refused when it conflicts, with a message saying why: a candidate
  refit under a different objective would make `delta_logLik`, `aic` and
  `delta_aic` differences between two estimands rather than between two
  models. It is refused rather than quietly ignored, because a full
  `$steps` table that silently disregarded an explicit argument is the
  failure this entry is about.

- **A candidate that neither criterion could test is now reported as
  such.** `criterion = "score"` declines a candidate whose observed
  information is indefinite at `beta = 0` – which happens when the
  effect is *large* – and then refits it and tests it by Wald instead.
  That rescue can converge, producing a perfectly good point estimate,
  while its Hessian is singular: no standard error, so the Wald test
  cannot be computed either.

  The fallback dropped that case silently. The row kept the *score’s*
  reason, `information_indefinite`, which describes the first of two
  independent failures and says nothing about the second, and no counter
  moved. A strongly predictive variable vanished and the screen rendered
  as an honest “nothing met `slentry`” – the same failure this package
  has twice fixed elsewhere, where a clean-looking screen and an honest
  null result cannot be told apart.

  Such rows now report `fallback_no_variance`, distinct from
  `information_indefinite` (the rescue errored or did not converge, and
  is listed in `$criteria$refit_failures`).
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  both warn on either, saying the candidate was tested by **neither**
  criterion and which mechanism applied. The `information_indefinite`
  prose claimed “that refit also failed”, which was wrong for the new
  case and sent readers to an empty `refit_failures`; both it and the
  bootstrap warning now describe the two mechanisms separately.

  No behaviour changed in what gets selected: a candidate that could not
  be tested is still not entered. What changed is that the run says so.

- **`fit$fit$weak` now distinguishes “no ridge” from “not checked”.**
  The weak-identification diagnostic introduced in 1.2.7 returned `NULL`
  both when a fit had been examined and found well identified and when
  it could not be examined at all – most importantly when no Hessian was
  available, which happens on an install without the suggested numDeriv
  package and on fits whose rows are left- or interval-censored, where
  the analytic Hessian declines by design. `NEWS` offered `fit$fit$weak`
  as the programmatic check, so on those installs it certified as well
  identified a fit nothing had looked at.

  The field now takes three values: a list when a ridge was found,
  `NULL` when the fit was examined and is well identified, and `NA` when
  the check could not run. Test it with `is.list(fit$fit$weak)` rather
  than `!is.null()`. [`summary()`](https://rdrr.io/r/base/summary.html)
  prints a note in the `NA` case saying the check did not run, and a fit
  imported with
  [`hzr_read_outhaz()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_read_outhaz.md)
  – which has no R Hessian to examine – now reports `NA` rather than
  reading as certified clean.

- **A fit with more than one flat direction says so.** The detector
  reported a single direction, which invited reading every parameter it
  did not name as identified. It now reports `n_directions`, the number
  of distinct near-flat directions found, and the warning says when
  there is more than one. Distinctness is counted over the parameters
  spanning each direction, not over eigenvectors: a ridge between two
  parameters clears the gate twice, once on the flat direction and once
  on its stiff partner, so counting eigenvectors would report one ridge
  as two.

- **A rescued candidate that goes on to win is no longer fitted twice.**
  The Wald fallback refits each candidate it rescues, and the acceptance
  step then refit the winner again with identical arguments. The two
  fits were bit-identical, so this was cost rather than incorrectness –
  but it doubled the price of every accepted fallback entry, against a
  criterion whose whole advantage is that it does not refit per
  candidate. The rescuing fit is now kept and reused, as the Wald path
  already did with its candidate fits.

- **`DELTA` is not implemented, and two comments said it was absorbed.**
  The headers of `R/decomposition.R` and `R/argument_mapping.R` both
  stated that the C `DELTA` parameter’s time transformation
  `B(t) = (exp(delta * t) - 1) / delta` is “absorbed by `decompos()`”.
  It is not absorbed; it is unimplemented, and `delta = 0` is assumed.
  `DELTA` enters the C reference in three separate places – it builds
  `rho` from `B(t_half)` rather than `t_half`, it replaces the time
  argument with `B(t)`, and `delta * t` enters the log-density
  additively so the density carries a factor of `exp(delta * t)` – and R
  computes the `delta = 0` branch of all three.

  The comment was the harmful part. It made the omission look deliberate
  and safe, so a reader looking for exactly this discrepancy was told to
  stop looking, while a `PROC HAZARD` job with `DELTA != 0` was
  reproduced against a different function with no error. Both comments
  now say what is true.

  The SAS-facing paths now distinguish the two cases rather than
  treating `DELTA` as one unmapped keyword.
  [`hzr_read_outhaz()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_read_outhaz.md)
  already stopped on a non-zero `DELTA`;
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  now records `PARMS DELTA = <nonzero>` as untranslated with a reason
  saying the emitted call fits a *different* model, and the `.lst`
  natural-estimates parser warns when a listing carries one. `DELTA = 0`
  and a bare `FIXDELTA` are treated as faithful translations, because
  that is the branch R implements – previously both the safe and the
  unsafe case produced the identical generic note “PARMS keyword has no
  phase target”, which distinguished nothing.

- **A multiphase fit now records whether Conservation of Events was
  actually applied.** CoE counts exact events, so it is disabled
  whenever any `status` falls outside {0, 1} – which interval or left
  censoring guarantees – and whenever the model has fewer than two
  phases. That is deliberate and correct. What was missing is that
  **nothing on the returned object said it had happened**: a caller who
  passed `control = list(conserve = TRUE)` got a fit carrying
  `conserve = TRUE` over a computation that did not run.

  It is not an edge case. `ICENSOR` appears on 42 to 74 blocks per
  production study, and `ICENSOR` guarantees `status` leaves {0, 1}, so
  the auto-disable fires constantly. Production also writes `NOCONSERVE`
  on 16 to 68 blocks per study, so R and SAS usually agree on the
  *outcome* – but for different reasons, and a job carrying both
  `CONSERVE` and `ICENSOR` is exactly where the two could diverge
  unobserved.

  A fitted multiphase object now carries two new fields, both alongside
  the requested `conserve` under `fit$spec$control`:

  - `fit$spec$control$conserve_applied` – logical, whether CoE was
    actually applied;
  - `fit$spec$control$conserve_disabled_reason` – one of
    `"not_requested"`, `"unsupported_censoring"`, `"single_phase"`,
    `"no_events"` or `"setup_failed"`, and `NA` when CoE was applied.

  Read `fit$spec$control$conserve_applied`, not
  `fit$spec$control$conserve`: the latter says only what you asked for.
  `conserve` is a `dist = "multiphase"` control; the single-distribution
  fits do not use it.

  The reason is recorded rather than a bare logical because the causes
  want different responses – and a bare `FALSE` reads as “you turned it
  off” to a user who did the opposite.

- **The SAS `.lst` nomogram parser no longer returns the first of
  several tables silently.** `.hzr_parse_sas_nomogram()` matched every
  nomogram header in a listing and read only the first, with no warning
  and nothing in the return value to say a second existed. That is the
  same shape as the three layout defects fixed in 1.2.1 – silent, and
  discoverable only by pointing the parser at a second study.

  It now warns when a listing holds more than one, and attaches
  `n_found` to the returned frame whatever the count, so a caller can
  distinguish “one nomogram” from “the first of several” without reading
  the source. The behaviour is otherwise unchanged: the first table is
  still what comes back.

  Every file in the corpus this was found against happens to print
  exactly one nomogram, so the parser got the right answer there – by
  luck of the corpus rather than by construction.

### Documentation

- **Corrected the documented paths for two fit fields.** The
  weak-identification result is at `fit$fit$weak` and the phase shares
  at `fit$fit$phase_share`; `NEWS.md` and, for the shares,
  [`?hazard`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  had both named them one level too high. Code following the documented
  recipe got `FALSE` from `is.list(fit$weak)` for every fit, ridge or
  not – the same wrong answer the 1.2.8 three-value change was made to
  prevent, reached by a different route.

- **`stat_type` no longer over-claims which rows the Wald fallback
  rescued.** Under `criterion = "score"` drop rows are always
  Wald-tested, following SAS, so they read `"wald_z"` whether or not the
  fallback fired. The rescued rows are the *entry* rows: filter on
  `action == "enter" & stat_type == "wald_z"`.

- **[`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`hzr_nelson()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_nelson.md)
  now say that SAS draws narrower bands.** SAS `%KAPLAN`, `%NELSONT` and
  `PROC HAZPRED` all take their band width from `CLEVEL`, whose default
  is `0.68268948` – documented in the macro source as “(1 sd)”. That
  makes the multiplier `1` to seven decimals – the literal is truncated
  – so the band is one standard error, 68.3%, not 95%.

  Nothing here computed the wrong thing: parity is tested and passing,
  and
  [`hzr_kaplan()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_kaplan.md)
  already documented the convention. The gap was that the other three
  entry points did not, and they are the ones a reader meets when
  checking an R fit against an existing SAS figure. At the R default of
  `level = 0.95` the reproduced band is about 1.96 times wider than the
  one being checked against, with no error on either side – so the two
  look like they disagree numerically when they do not.

  The defaults are unchanged. `0.95` is the right R-side default, and
  adopting SAS’s silently would make
  [`predict()`](https://rdrr.io/r/stats/predict.html) disagree with
  every other R modelling function. The help pages now carry the level
  to pass instead: `level = 2 * stats::pnorm(1) - 1`.

- [`summary()`](https://rdrr.io/r/base/summary.html)’s documentation and
  the *Inference and diagnostics* vignette both listed the notes the
  method prints and had not been updated for the ridge note. Both now
  include it, and the vignette says plainly that a flat direction means
  the point estimates along it are unreliable, not only their standard
  errors.

- **[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now states that SAS’s `STEEPEST` has no equivalent.** `PROC HAZARD`
  jobs write `STEEPEST QUASI` together – steepest descent, then
  quasi-Newton – and `STEEPEST` appears 14 to 109 times per study across
  the corpus. `QUASI`/`QUASINEWTON` maps to `method = "bfgs"`; there is
  no steepest-descent option and no two-stage strategy. Since the
  multiphase likelihood is multimodal, a different descent path can land
  on a different optimum, so a fit translated from such a job may not
  reproduce SAS’s estimates.
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  already recorded the keyword as untranslated rather than dropping it;
  the `control$method` documentation now says why.

### Internal

- Two tests in `test-score-wald-fallback.R` did not catch the mutations
  their comments named. Widening `.hzr_score_fallback_reasons` to
  include `constant` and `collinear` left both green, because a
  degenerate candidate still fails to enter – it merely costs a refit on
  the way out – and the “noise stays out” assertion is guarded by
  `slentry` rather than by how narrow the fallback is (the fixture’s own
  Wald p-values are 0.0997 and 0.149, so a fallback that refit
  everything would still decline both). Both now assert
  `n_wald_fallbacks`, which is the quantity that moves.

- A roxygen block in `R/score-test.R` bound to the character vector
  declared after it rather than to the function it documents. `@noRd`,
  so no Rd was affected; source readability only.

## TemporalHazard 1.2.7

### New features

- **A fit sitting on a likelihood ridge now says so, and names the
  parameters.** An ill-conditioned Hessian already warned that standard
  errors were unreliable. That understates the problem when the
  ill-conditioning is a ridge: the likelihood is near-flat along some
  combination of parameters, and there the individual *point estimates*
  are not determined by the data either – only the combination is. The
  fit still reports `converged`, and the coefficient table still prints
  a number for every parameter, so nothing on the object signalled it.

  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now warns, once per fit, naming the parameters that span the flat
  direction along with their correlation and the Hessian’s `rcond`, and
  [`summary()`](https://rdrr.io/r/base/summary.html) prints the same
  note. The finding is recorded on the object as `fit$fit$weak`, so it
  can be checked programmatically rather than scraped from a warning.
  See the 1.2.8 notes below for the three values that field takes.

  The direction is read off the *correlation* of the estimates rather
  than their raw covariance. Parameters here sit on very different
  scales – an `m` of 27 against a `nu` of 0.027 – and in raw units a
  direction that moves both equally in statistical terms loads almost
  entirely on the larger one, which would report a two-parameter ridge
  as a single unidentified parameter. A parameter that is merely
  imprecise, without trading off against another, is deliberately not
  reported: that is ordinary low precision, and the existing `rcond`
  warning and the parameter’s own standard error already cover it.

  The check is generic – it runs for every distribution and knows
  nothing about phase shapes – and is gated on the `rcond` threshold the
  package already uses, so it never fires where the ill-conditioning
  warning stays silent.

### Bug fixes

- **The score criterion no longer declines a candidate for being too
  predictive.** `criterion = "score"` computes SAS HAZARD’s Q exactly –
  `Q = grad^2 * I22`, the reciprocal Schur complement of the *observed*
  information at `beta = 0` (`src/vars/q1.c`). When a candidate’s true
  effect is far from zero the log-likelihood is convex there, the Schur
  complement turns negative, and Q is undefined. The criterion therefore
  declined candidates in proportion to how predictive they were: on a
  fixture with one planted effect (`beta = 0.9`, LR = 178) and two
  pure-noise columns, the screen entered both noise columns and never
  tested the real one
  ([\#130](https://github.com/ehrlinger/TemporalHazard/issues/130)).

  This is not a deviation from the reference – it is inherited from it.
  SAS documents the same failure in `q1.c` (“IT IS POSSIBLE THAT THE
  PROGRAM WILL RETURN A NEGATIVE Q VALUE … THE USER SHOULD USE THE MORE
  EXPENSIVE Q2 AS AN ALTERNATIVE”), and `dqstat.c` declines the
  candidate with `p = 1`. `Q2` is named once in the C tree and never
  implemented.

  So Q itself is unchanged and stays bit-faithful; only the *handling*
  diverges, and only where SAS says its own answer is unusable. A
  candidate the score cannot test is now refit and tested by Wald – the
  substitute the unbuilt `Q2` was for. This is a deliberate, documented
  divergence from the reference implementation.

  The fallback is deliberately narrow: it applies to
  `information_indefinite` and `coefficient_diverging`, the two causes
  that mean “the approximation at zero broke down”. Collinear, constant
  and non-numeric candidates are still declined without a refit, so the
  screen keeps the speed advantage that the score criterion exists for –
  the cost is paid only on the few candidates that trip it. The returned
  object’s `$criteria` gains `n_wald_fallbacks`, so the substitution is
  reported rather than silent, and a fallback refit that fails is
  recorded in `$criteria$refit_failures` and warned about rather than
  leaving a row indistinguishable from one never refit.

## TemporalHazard 1.2.6

### Bug fixes

- `.hzr_parse_sas_nomogram()` no longer discards a nomogram whose PROC
  PRINT counter column is labelled `OBS` rather than `Obs`
  ([\#184](https://github.com/ehrlinger/TemporalHazard/issues/184)). The
  counter was dropped by exact name, so on the other casing it stayed
  among the header names, the row-width guard rejected every data row,
  and the parser returned `NULL` – indistinguishable from a listing that
  printed no nomogram at all. A corpus sweep therefore reported its own
  parse failures as gaps in the SAS output. The counter is now
  identified structurally, as a leading column running exactly `1..n`,
  so any label parses.

- `.hzr_parse_sas_nomogram()` now warns rather than returning `NULL` in
  silence when a nomogram header matched but no data rows could be read.
  `NULL` again means “no such table”, and only that.

## TemporalHazard 1.2.5

### New features

- A multiphase fit now warns when a phase has effectively left the
  model. Such a phase is silent in every other way: the fit converges,
  reports no trouble, and the affected parameters simply drift.

  Two modes are distinguished, because the consequences differ. A phase
  that is **absent** – contributing essentially none of the cumulative
  hazard at any observed time – has not started by the end of follow-up,
  and neither its `mu` nor its shape is identified. A phase that is
  **saturated** – one whose contribution is constant across the observed
  times, typically a `cdf` phase whose half-life is far shorter than the
  first observation – has already finished, and then acts as a constant
  offset: its `mu` stays well identified while the shape parameters
  (`t_half`, `nu`, `m`) go exactly flat. Pinning those at any value
  leaves the log-likelihood unchanged.

  The distinction is the point. It is tempting to describe a phase that
  supplies no late hazard as one whose `mu` has stopped being
  identified; `mu` is in fact the one parameter that survives, through
  the offset the phase already contributed. The share is measured
  against the cumulative hazard rather than the instantaneous hazard for
  the same reason.

  The shares are recorded on the fit as `fit$fit$phase_share`, so the
  warning can be checked rather than taken on trust, and the threshold
  is `control$phase_share_tol` (default 1e-8).

## TemporalHazard 1.2.4

### New features

- [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  gains an `objective` argument. The default, `"likelihood"`, is
  unchanged: interval-censored rows contribute the interval probability
  `log(S(l) - S(u))`. The new `"sas"` reproduces what `PROC HAZARD`
  actually accumulates for such a row – the ordinary event-density term
  with the *instantaneous* hazard replaced by the *interval-mean* hazard
  over (l, u\]:

        d * log[ S(u) * (Lambda(u) - Lambda(l)) / (u - l) ]

  which makes the three row types one family: right-censored contributes
  `log S(u)`, an exact event `log S(u) + log h(u)`, and an
  interval-censored row `log S(u) + log h_bar(l, u]`. Exact-event and
  right-censored rows are untouched by the switch, and it applies only
  to `dist = "multiphase"`.

  **This is a different estimator, not a reparameterization, and must
  not be used for new analyses.** It is a density, not a probability, so
  it is inconsistent for wide intervals – on a 12-year-interval
  reference fit the two forms differ by 22 log-likelihood units. It
  exists to reproduce legacy `PROC HAZARD` runs, and it is deliberately
  an explicit top-level argument rather than a `control` element,
  because it changes the estimand.

  Interval-censored rows with `u <= l`, and any left-censored row, are
  errors under `"sas"` rather than silently-substituted values:
  `PROC HAZARD` has no left-censoring statement, so no SAS run
  corresponds to such a result.

- New dataset `uslife2023`: the NCHS United States life table for 2023
  on a synthetic 100,000 radix, 124 rows, every one interval-censored
  and exactly one year wide. Published aggregate counts only. It is the
  reference fixture for `objective = "sas"`, which reproduces its SAS
  log-likelihood of -410414 at the printed estimates and at three
  off-optimum points of SAS’s own iteration trace.

### Internal

- The interval-censored contribution was written twice – once in the
  log-likelihood and again in the finite-difference closure inside the
  gradient. Those copies had to agree or the optimizer would step by the
  gradient of a different objective than it evaluated. Both now delegate
  to a single
  [`.hzr_logl_interval()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_logl_interval.md).
  Behavior under the default is unchanged and bit-identical,
  log-likelihood and gradient alike.

## TemporalHazard 1.2.3

### Bug fixes

- A logical column no longer stops a stepwise screen dead.
  `hzr_stepwise(scope = NULL)` enumerates its own candidates and counts
  logical columns among them, on the grounds that a 0/1 field arriving
  logical rather than numeric is a property of the reader that produced
  the frame, not of the variable. Both criteria then refused what the
  package had offered: the score criterion errored with “is not numeric
  (logical)”, and the Wald criterion failed looking up `phase.var` when
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) had
  named the column `phase.varTRUE`. Either way the screen stopped before
  its first step, on a column nobody had chosen by hand.

  A logical candidate is now modelled as the 0/1 predictor it is, and
  gives the same screen as the identical numeric column: same variables
  entered, in the same order, at the same p-values, with the same
  coefficients.

  The coefficient-name half of this also fixes a two-level factor, which
  expands the same way (`varb`). A candidate that expands to more than
  one column is still refused, unchanged.

  That makes `criterion = "wald"` a real answer for a two-level factor
  or character column named in an explicit `scope`, which the score
  criterion still cannot expand. Its refusal used to say switching
  criterion would not help, and now points at it instead.

## TemporalHazard 1.2.2

### New features

- [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)’s
  vector interface now evaluates `time`, `status`, `time_lower`,
  `time_upper` and `weights` in `data`’s scope.
  `hazard(data = df, time = tt)` previously failed with
  `object 'tt' not found`: `data` was consulted only by the formula
  path, and the vector path accepted it and ignored it. The rule is
  [`subset()`](https://rdrr.io/r/base/subset.html)’s – a column of
  `data` wins, and `df$col`, a local vector or a literal falls through
  to the calling frame unchanged – so with `data = NULL` nothing changes
  and the formula path is untouched.

  Because a column winning can silently redirect a wrapper that forwards
  its own argument by name,
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now **warns**, once per call, when a symbol is both a column of `data`
  and visible from the calling frame – that frame or a lexical parent of
  it, up to and including the global environment – naming every such
  symbol and the argument it appeared in. `data` must now be a data
  frame or a list: `hazard(data = <matrix>, ...)` errors, where a matrix
  was previously accepted and silently ignored along with everything
  else in `data`.

- [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  translates a SAS `PROC HAZARD` / `PROC HAZPRED` job into a Quarto
  document of equivalent R calls. It parses the SAS statements, builds
  the calls, and renders them into `.qmd` chunks – the model state is
  stored as unevaluated calls, so rendering is
  [`deparse()`](https://rdrr.io/r/base/deparse.html), not string
  templating.

  **This function is experimental.** A job that translates now renders:
  the emitted
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  chunk binds its fit to a name and asks for an actual fit, and the
  [`predict()`](https://rdrr.io/r/stats/predict.html) chunks have
  something to predict from. Measured on the public `hazard` corpus of
  110 `.sas` files, 57 translate into 22 distinct documents; the 11 of
  those that synthetic data can drive end to end evaluate every chunk
  and bind a converged fit, and the other 11 – `PROC HAZPRED`-only jobs
  with no local fit to bind – are exercised up to their fit chunks. Read
  that as a measurement, not as “the translator works”: the rest of the
  corpus is refusals or jobs whose external `INHAZ=` could not be
  resolved. It remains a translation aid rather than a turnkey
  reproduction, and the API, the `hzr_sas_job` field layout and the
  emitted document format may all still change.

  Two SAS constructs are refused outright rather than mistranslated into
  something that computes a wrong answer. Each records an `UNTRANSLATED`
  row and emits a [`stop()`](https://rdrr.io/r/base/stop.html) in place
  of the fit, so the document fails where the fit would have been:

  - a `SELECTION` statement requesting a stepwise screen.
    [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)’s
    refit path needs a formula-interface base fit and this translator
    emits the vector interface, so every candidate refit would error and
    the screen would report zero steps – indistinguishable from “nothing
    met `slentry`”
    ([\#152](https://github.com/ehrlinger/TemporalHazard/issues/152),
    [\#160](https://github.com/ehrlinger/TemporalHazard/issues/160); the
    underlying
    [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
    silent no-op is
    [\#159](https://github.com/ehrlinger/TemporalHazard/issues/159)).
  - `LCENSOR` combined with `ICENSOR`.
    [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)’s
    single `time_lower` argument carries the entry time for status 0/1
    rows and the interval’s lower bound for status 2 rows, so one column
    cannot express both
    ([\#155](https://github.com/ehrlinger/TemporalHazard/issues/155)).

  Two gaps that made the emitted calls compute a different answer from
  the SAS job are closed. The log prediction grid now takes its step
  from the job’s own `INC=` expression rather than a hardcoded one
  ([\#153](https://github.com/ehrlinger/TemporalHazard/issues/153)):
  three denominators appear across the public corpus (`/49.9`, `/99.9`,
  `/999.9`) and the denominator sets both the step and the number of
  points SAS’s `DO lo TO hi BY INC` lands, so reading every job as
  `/99.9` gave the `/999.9` jobs 100 points on a step ten times too
  large – every time wrong, over an empty `untranslated` and full
  coverage. The span is the loop’s own `log(hi) - lo`, which coincides
  with `5 + log(hi)` only because every corpus job starts at -5, and an
  `INC=` in a form the parser cannot read is refused with an
  `UNTRANSLATED` row rather than stepped by a guess. Every log grid in
  the public corpus also writes its `DO` statement with an explicit
  trailing element (`DO lo TO hi BY INC, hi`), which SAS’s `DO` list
  syntax evaluates as the loop *plus* one final point at exactly `hi` –
  the translator emitted only the loop, so every translated grid stopped
  short of the time the job actually asked for (about 8% short for a
  `/99.9` step). The trailing element is now read from the job’s own
  `DO` statement and emitted as the grid’s last point; a trailing
  element this cannot resolve to the loop’s own bound is refused with an
  `UNTRANSLATED` row. `EVENT`, `ICENSOR` and `WEIGHT` are **counts** in
  the reference implementation, not flags, and `setlik.c` combines one
  record’s contribution as `c1c2c3 = c1w + c2 + c3w` with
  `c1w = C1 * WT` and `c3w = C3 * WT`. All three now reach the fit that
  way. An `ICENSOR` event count is no longer discarded
  ([\#154](https://github.com/ehrlinger/TemporalHazard/issues/154)); an
  `EVENT` count carries into `weights` and `status` derives from
  `EVENT > 0`, where `EVENT = 2` used to map straight onto `status = 2`
  and be fitted as **interval-censored** – a different likelihood
  branch, not an under-count
  ([\#157](https://github.com/ehrlinger/TemporalHazard/issues/157)); and
  a `WEIGHT` variable no longer weights right-censored rows, because
  `c2` is the one term entering that sum unweighted and `readc2.c` sets
  it to `1` on exactly those rows – a `WEIGHT` that was `0` there
  previously deleted them from the fit silently
  ([\#158](https://github.com/ehrlinger/TemporalHazard/issues/158)). A
  row where the `EVENT` and `ICENSOR` counts both fire is two
  contributions at once, which one `status` and one `weight` cannot
  express, so the emitted status chunk now stops before the fit rather
  than picking the event branch and discarding the interval one.

  `RCENSOR` is the third of those counts and was being ignored outright
  ([\#162](https://github.com/ehrlinger/TemporalHazard/issues/162)). It
  names `C2` – “COUNT OF CENSORED INDIVIDUALS AT TIME=T” – and when a
  job names it, `readc2.c` reads the column straight from the data and
  skips the `C2 = 1` derivation that a job without `RCENSOR` gets. Four
  censored individuals were therefore fitted as one observation. The
  censored branch of `weights` is now that variable, still unmultiplied
  by `WEIGHT`, and the both-fire guard now covers `EVENT` + `RCENSOR`
  and `ICENSOR` + `RCENSOR` as well: `readobs.c` deletes an all-zero row
  only when `RCENSOR` is named *and* exactly one of the other two is, so
  a row with two counts positive always survives to be summed.

  A `0/1` `RCENSOR` flag that is exactly `1 - EVENT` – which is what
  both corpus jobs carry, and what the statement is usually used for –
  fits exactly as before. A `0/1` flag that is **not** its complement
  does not, and both ways it can differ are deliberate: a row with the
  event and the censoring flag both set now stops the document instead
  of being fitted as an event alone, and a row with neither set now
  carries weight `0` instead of a fabricated weight of `1`, matching the
  row SAS would have deleted. A count column that is **negative or
  missing** on any row now stops the document with a message naming the
  variable, rather than being folded into the censored branch or
  propagating `NA` into `weights` until
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  refused it as “non-negative and finite”. `readc1.c`, `readc2.c` and
  `readc3.c` apply the same rule to every count the job names – a
  missing value sets `mdel`, a negative one sets `del` – and `readobs.c`
  then skips `setobs()` for that row and subtracts it from `Nobs`. Such
  a row contributes nothing at all, so translating it as a
  right-censored observation of weight `1` adds survival mass at a time
  SAS had removed. This is the one case where a missing count is **not**
  interchangeable with a zero one: a zero count is kept and contributes,
  a missing one is deleted. The translator cannot drop rows without
  changing `n` behind the reader’s back, so it stops and says to filter
  them.

  Every translated job now emits a `status` chunk ahead of its fit,
  where these guards live – previously only jobs with `ICENSOR` or more
  than one named count did. The emitted document format remains
  experimental.

  Loading a fit from an external `INHAZ=` dataset returns a classed
  `hzr_outhaz` object with a
  [`predict()`](https://rdrr.io/r/stats/predict.html) method
  ([\#151](https://github.com/ehrlinger/TemporalHazard/issues/151)).
  That method takes the same arguments in the same order as
  [`predict.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/predict.hazard.md)
  – `newdata`, `type`, `decompose`, `se.fit`, `level`, `conf.type` – so
  a positional call means the same thing for both methods of the
  generic, and `conf.type` (the `PROC HAZPRED` parity switch the
  translator emits) is a real argument rather than one that a
  misspelling could drop into `...`, returning the log-log limits the
  SAS job did not ask for. Its *value* is checked only on the survival
  standard-error path that reads it, exactly as
  [`predict.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/predict.hazard.md)
  does, so an ignored value does not fail a point or hazard prediction;
  a mistyped argument *name* still errors. `type` defaults to
  `"hazard"`, as in
  [`predict.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/predict.hazard.md),
  and `decompose = TRUE` is an error: an `OUTHAZ=` dataset carries
  fitted parameters, not a per-phase decomposition. Point predictions
  work; `se.fit = TRUE` is **refused** whenever the SAS fit *estimated*
  a late shape parameter that `PROC HAZARD` put on a composite scale –
  `log(GAMMA*ETA - 2)` and friends, which is the generic unconstrained
  three-phase case rather than an exotic one – and likewise under
  `FIXMNU1` or where one late parameter is derived from another. A
  translated `PROC HAZPRED` block requests confidence limits unless the
  SAS job says `NOCL`, so such a job stops at its
  [`predict()`](https://rdrr.io/r/stats/predict.html) chunks with an
  explicit message naming the parameter and its scale, rather than
  reporting standard errors built on the wrong one.

  Treat `job$coverage` as a measure of *parsing* – tokens recognised –
  not of whether the result runs. The parameter translation itself is
  verified separately: refitting the `hz.death.AVC.sas` job’s parameters
  through
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  directly reproduces the SAS log-likelihood to the six significant
  figures the reference listing prints (`-210.501`).

  The keyword grammar behind the parser – 122 keyword rules, 67 of them
  mapped to an R target – is **generated from the reference
  `HAZARD`/`HAZPRED` C implementation’s own lex sources**
  (`data-raw/hazard-grammar.R`), not hand-written. Only the extracted
  table ships; no GPL-2 source enters the tarball. A hand-written table
  would capture only the spellings a study happened to use, and the
  grammar has real context-dependent collisions – `M` means a phase
  shape parameter inside `PARMS` and `MOVE` inside a `PHOP`/`STEP`
  statement – that a context-free lookup gets silently wrong.

  Constructs the translator does not cover are recorded on the returned
  `hzr_sas_job` object and rendered as visible `UNTRANSLATED` callouts
  in the `.qmd`, never dropped. Two limits are worth stating plainly:

  - **Prediction grids built from `SET`-derived values, function calls,
    or unknown names are not translated.** The parser resolves a
    `PROC HAZPRED` grid’s `DO` loop bounds when they are literal numbers
    or DATA-step constants it can fold
    (e.g. `DO MONTHS = 1*DTY, 2*DTY, ...;` with `DTY` assigned earlier
    in the same DATA step) – but a bound read from `SET`, computed by a
    function call, or naming something the parser can’t resolve is
    refused whole rather than partially read: a partially read grid is a
    partial `newdata`, which is a hollow result. Such grids emit an
    explicit `UNTRANSLATED` block instead, and the
    [`predict()`](https://rdrr.io/r/stats/predict.html) chunks that
    would have read the grid become a
    [`stop()`](https://rdrr.io/r/base/stop.html) naming it: emitting
    `predict(fit, newdata = <name>)` that nothing builds either fails on
    an unbound name or, if the rendering session happens to hold an
    object of that name, reports predictions over unrelated times. On
    the public corpus, grid resolution is 19 of 55 (35%), up from 10 of
    55 (18%) before constant folding.
  - **An unresolved `INHAZ=` fails the render, on purpose.** A
    `PROC HAZPRED` job whose fitted-model dataset can’t be located –
    neither from another translated job’s `OUTHAZ=` nor from the
    `librefs` argument – gets an `inhaz-unresolved` chunk, ahead of the
    grid and [`predict()`](https://rdrr.io/r/stats/predict.html) chunks,
    whose whole body is a [`stop()`](https://rdrr.io/r/base/stop.html)
    naming the unresolved libref. The document fails to render rather
    than reporting predictions over a model it never loaded.

### Bug fixes

- `$se` on a fitted object is now one standard error per parameter,
  whatever the variance matrix looks like. A multiphase fit legitimately
  carries NA variance rows for the parameters it holds fixed, and a
  single NA anywhere in the matrix collapsed the whole vector to a
  length-1 `NA`. A five-parameter fit came back with a length-1 `$se`,
  so naming the standard errors against the parameters failed with
  “‘names’ attribute \[5\] must be the same length as the vector \[1\]”.

  A scalar `NA` now carries the meaning it already has for
  [`vcov()`](https://rdrr.io/r/stats/vcov.html), that there is no
  variance matrix at all. Where a matrix is present, `$se` is computed
  element by element: a parameter held fixed carries an NA variance row
  and earns an `NA` standard error, while every parameter whose variance
  *was* computed keeps its own. Sizing the vector to the matrix is not
  enough on its own – filling it with `NA` throughout would leave `$se`
  conformable and empty, and contradicting
  [`summary()`](https://rdrr.io/r/base/summary.html), which reads the
  same matrix and reports those standard errors.
  [`summary()`](https://rdrr.io/r/base/summary.html) was never affected
  either way, so this was a quiet inconsistency on the fit object rather
  than a visible break.

- [`hzr_decompos()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)
  no longer returns a wrong value for large `|m|`. The three branches
  with a nonzero `m` all formed `2^m` and the terms built from it all
  three lost the answer well inside the range a fit can reach.

  For `m > 0` the failure is overflow. `2^m` is `Inf` from `m = 1024`,
  but `bt^(-1/nu)` goes first: at `t/t_half = 0.5` with `m * nu = 3` it
  overflows by `m = 750`, and sooner for `nu > 1`. Either way `btnu`
  becomes `Inf`, and `Inf^(-1/m)` is `0`. So
  `hzr_decompos(0.5, t_half = 1, nu = 3/1000, m = 1000)` reported
  `G = 0` where the answer is `0.3969`, with `g` and `h` `NaN`. Nothing
  warned. `G = 0` is a perfectly ordinary probability, and a fit whose
  optimizer wandered into large `m` used it. The `nu < 0` branch
  collapsed the same way, to `G = 1`.

  For `m < 0` the failure is cancellation instead. `1 - 2^m` rounds to
  exactly `1` once `2^m` falls below machine epsilon, so
  `(1 - 2^m)^(-nu) - 1` is `0`, `rho` is `Inf`, and `G` is again `0`.
  That collapse is at `m = -53`, which an optimizer reaches much more
  easily than `m = 750`, and the accuracy decays before it: at `m = -20`
  the old code was already wrong in the tenth digit.

  All three branches now work on the log scale. The `m` in the
  `(2^m - 1)/m` factor of `rho` cancels the explicit multiplier, so
  `m * bt^(-1/nu)` is exactly `(t_half/t)^(1/nu) * (2^m - 1)`, and
  `log(btnu)` follows from
  [`hzr_log1pexp()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_log1pexp.md)
  applied to the log of that product. The `m < 0` branch takes
  `log(1 - 2^m)` from
  [`hzr_log1mexp()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_log1mexp.md)
  rather than forming the difference. Both primitives were already in
  the package. Checked against a reference computed at 100 or more
  decimal digits, `G` and `g` are now accurate to machine precision from
  `m = -1000` up to `m = 5000`, they track the analytic large-`m` limit
  at `m = 1e6`, and they are unchanged where the old code was already
  right. Small `m` improves too, by eight orders of magnitude or more:
  `log(2^m - 1)` is taken as `x + hzr_log1mexp(x)` for `x = m * log(2)`,
  which holds at both ends, where the direct `log1p(-2^(-m))` decays
  from about `m = 1e-3` down and reaches `-Inf` once `2^(-m)` rounds to
  `1`.

  One boundary remains, and it is now visible rather than silent. Below
  about `m = -1074` the term `2^m` underflows outright and no
  rearrangement recovers it in double precision;
  [`hzr_decompos()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)
  returns `NA` there.

  The multiphase log-likelihood is evaluable again over the same range.
  On a two-phase fixture it returned `-Inf` from about `m = 450`, for
  this same reason: the smallest observed time is what makes
  `log(t_half/t)` largest, so the overflow arrives earlier than the
  `m = 750` above. That is what made the likelihood surface along the
  ridge `m * nu = const` hard to characterize.

- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  can no longer return a zero-step result that is silently empty. Every
  accepted move goes through a refit, and a refit that failed was
  downgraded to a warning and then dropped: the returned object carried
  no record of it, so a screen that could not fit a single candidate
  looked exactly like one that tested them all and liked none.
  `$criteria` now carries `refit_failures`, `n_refit_failures` and
  `stopped_refit_failed`; a run that ends on an iteration with failed
  refits warns that its candidates were never tested; and the trace
  names the cause instead of claiming “no further action”. A base fit
  built with the vector interface (`time =` / `status =`) stores no
  formula for the refit to mutate, so every candidate would fail –
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now rejects it up front with one message naming the remedy, through
  the same predicate the refit itself uses.

- A multiphase fit is now reproducible. `hazard(dist = "multiphase")`
  offsets the starting values for every optimization start after the
  first, and those offsets were drawn from the ambient RNG stream. The
  identical call run twice returned a different answer: on a 150-row
  two-phase fit the estimates moved by about 0.3 on the log scale and
  the objective by about 0.08, which is enough to change what the fit
  says. Fitting also advanced the caller’s stream, so a later
  [`sample()`](https://rdrr.io/r/base/sample.html) or
  [`rnorm()`](https://rdrr.io/r/stats/Normal.html) depended on whether a
  model had been fitted first.

  Where the assembled starting values did not converge on their own, the
  draw decided whether there was a fit at all: the fit succeeded only
  from a perturbed start, and about a quarter of draws stopped outright.
  The same call could raise that error on one run and not the next. The
  reason those starting values failed is fixed below, so the draw no
  longer decides that; it decides only which optimum is reached.

  The offsets now come from an internally seeded stream, and the ambient
  `.Random.seed` is restored afterwards. The same data and the same
  control give the same fit, with no
  [`set.seed()`](https://rdrr.io/r/base/Random.html) needed, and fitting
  leaves the caller’s stream where it found it. The new
  `control$start_seed` (default 3) selects a different ensemble of
  starts. That is worth reaching for when a fit looks like it settled in
  a local optimum: fit at a few seeds and compare the `objective`
  values. See the note on `starts` below for how to read two objectives
  that differ, which is not always a pair of rival optima.

  `start_seed` takes any whole number within integer range, negatives
  included – `set.seed(-1)` is perfectly valid and deterministic, so
  restricting to non-negative values would discard half the seed space
  for no reason. A fractional value is rejected rather than truncated:
  [`set.seed()`](https://rdrr.io/r/base/Random.html) truncates, so `3.9`
  and `3` would select the same ensemble, and a sweep over
  `3.1 / 3.5 / 3.9` would report three fits having tried one set of
  starts. Coercing quietly would keep that aliasing and merely move it.
  A value out of integer range is rejected too, because
  [`set.seed()`](https://rdrr.io/r/base/Random.html) would otherwise
  fail with “supplied seed is not a valid integer” and name neither the
  argument nor the fit it came from.

  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  draws its own resample before each refit, so replicates are still
  distinct. Its numbers do shift, because the refits no longer advance
  the stream between resamples, and a run with `seed=` is now
  reproducible end to end.

- A multiphase optimization start no longer dies on an infeasible shape.
  The multiphase cumulative hazard short-circuits to an infinite hazard
  when a phase’s `m` and `nu` are both negative, so the optimizer sees a
  penalty and backs out of the region. Asked for a per-phase
  decomposition it short-circuited in the wrong shape – a bare vector
  where the caller expects a named list – and the Conservation-of-Events
  adjustment, which runs inside the objective on every evaluation,
  raised `$ operator is invalid for atomic vectors`. BFGS steps into
  that region routinely, so the error came back out of
  [`optim()`](https://rdrr.io/r/stats/optim.html) and the multi-start
  loop threw the whole start away.

  A discarded start was reported as a failure to converge, so a crash
  read as a numerical problem. On the two-phase fixture in
  `test-multiphase-gradient.R` it cost the fit its assembled starting
  values outright: `n_starts = 1` stopped with an error, the fit
  survived only on a perturbed start, and 12 of 50 `start_seed` values
  failed. All 50 converge now, `n_starts = 1` converges on its own, and
  across 50 seeds every one of the 250 starts is usable.

- A multiphase fit now says which of its starts survived.
  `fit$fit$starts` gives one row per optimization start: its `status`,
  its `objective`, its `convergence` code from
  [`optim()`](https://rdrr.io/r/stats/optim.html), whether it was the
  `best` one and so the fit you are looking at, and the `message` of any
  error it raised. Worth a look when a fit is in doubt: on the fixture
  above the assembled start reaches -159.15 and a perturbed start
  -158.30, and start 1 wins 5 of 50 seeds at the default `n_starts = 5`
  (17 of 50 at `n_starts = 3` – the rate depends on how many starts
  there are to lose to, so read it against your own setting).

  Read two such numbers as objectives, not as rival optima. That fixture
  has no interior maximum in `m`. Profiled, its objective climbs past
  -158.30 toward a finite limit of -157.88 that is reached only as `m`
  grows without bound, so the better number is a point on a flat ridge
  where the optimizer met its tolerance, and its standard error on `m`
  is 42.8 against an estimate of 27.2. Starts that disagree like that
  are telling you the shape is barely identified, which is the reading
  `starts` is there to support. On data that does identify the shape the
  picture is the ordinary one: the `avc` early+constant profile has an
  interior maximum near `m = 1` and falls away on either side.

  `status` separates the four ways a start can end, and in particular a
  start that stopped at `maxit` reads as `"nonconverged"`, not `"ok"`.
  That distinction is not cosmetic:
  [`optim()`](https://rdrr.io/r/stats/optim.html) attaches a perfectly
  finite objective to a run it abandoned at the iteration limit, and
  such a start can carry a better objective than one that genuinely
  converged and so become the reported fit. Which start wins is
  unchanged – it is still the best objective – but you can now see
  whether it converged. `fit$fit$converged` continues to report that for
  the fit as a whole.

  A start that errors now also warns rather than being absorbed, and
  when every start fails the error names what was raised instead of
  calling it a convergence failure. An error thrown inside the objective
  used to be indistinguishable from a start that merely optimized badly,
  which is how the defect above stayed hidden.

## TemporalHazard 1.2.1

### Breaking changes

This release contains a breaking change but ships as a minor version.
The `1.x` line is the run-up to a first production release; the major
digit is reserved for that milestone rather than spent on a single
changed default. The change below is also closer to a correction than a
redesign — the previous default deviated from the SAS/C reference this
package exists to reproduce. Read the entry regardless: it can change
which variables a stepwise run selects.

- [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now defaults to `criterion = "score"`, reproducing SAS/C HAZARD’s
  `SELECTION` statistic. Previously it defaulted to `"wald"`, which
  refit the model once per candidate and used the refit’s Wald
  chi-square – a deviation from the reference implementation this
  package exists to reproduce. **Re-running an existing stepwise
  analysis can now select a different variable set**, because the score
  and Wald paths take different step sequences. Pass
  `criterion = "wald"` to restore the previous behavior exactly.

  The score criterion also removes the per-candidate refit, which
  dominated runtime: a 92-variable two-phase screen fell from roughly 25
  minutes per bootstrap replicate to seconds.

  Following SAS, the variance used during *selection* is approximate –
  shaping-parameter covariances are ignored. Final-model standard errors
  are unchanged and still use the full Hessian.

  Score is an *entry* criterion. The drop path never refit per
  candidate, so removals are still tested on the current model’s Wald
  p-value against `slstay`, as SAS does; drop rows in `$steps` are
  labelled `"wald"` accordingly.

### New features

- The SAS `.lst` parsers now ship with the installed package, under
  `sas-parity/` (`inst/sas-parity/` in the source tree – `R CMD INSTALL`
  strips the `inst/` prefix). They previously lived in
  `tests/testthat/`, which `R CMD INSTALL` skips unless
  `--install-tests` is passed – so a plain
  [`install.packages()`](https://rdrr.io/r/utils/install.packages.html)
  or `remotes::install_github()` left them unreachable, and a downstream
  analysis wanting to check its own SAS output against them had to clone
  the repository. Reach them with:

  ``` r

  source(system.file("sas-parity", "helper-sas-parity.R",
                     package = "TemporalHazard"))
  ```

  The parsers themselves are unchanged; only their location is. The
  package’s own parity tests load them through a shim at
  `tests/testthat/helper-sas-parity.R`, so testthat’s helper
  auto-sourcing still applies and no test file changed.

  These functions remain internal (`.hzr_`-prefixed) and unexported.
  They parse a specific vintage of SAS HAZARD listing output and carry
  no API stability guarantee.

- `hzr_bootstrap(verbose = TRUE)` now shows a text progress bar over the
  bootstrap replicates (via
  [`utils::txtProgressBar()`](https://rdrr.io/r/utils/txtProgressBar.html))
  instead of an every-50-replicates message.

- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  gains a `scope` argument for embedded stepwise variable selection
  during each bootstrap replicate – the R equivalent of SAS’s `%HAZBOOT`
  procedure. **This is experimental**: the selection arguments and the
  shape of what they return may change in a future release, and
  [`?hzr_bootstrap`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  says why under “Selection mode is experimental”. The fixed-formula
  bootstrap (`scope = NULL`) is unaffected and unchanged. The short
  version: the design is still being read off production runs, and a
  screen large enough to matter runs for hours while this function
  writes nothing until its last replicate, so splitting a run across
  processes is currently the caller’s job. Each replicate runs a fresh
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  selection (starting from a fixed-shape refit of the base model)
  instead of a plain refit, so `summary$pct` reports the variable’s
  selection frequency across resamples and `summary$mean`/`sd`/`ci_*`
  describe the coefficient distribution conditional on selection.
  `scope = NULL` (the default) preserves the original fixed-formula
  bootstrap unchanged.

- [`hzr_read_outhaz()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_read_outhaz.md)
  reads a `PROC HAZARD` `outhaz=` estimate dataset, returning the
  estimates, each parameter’s free/fixed status, the variance-covariance
  matrix over the free parameters, and the model-structure flags.
  `outhaz` stores its numbers at full double precision where the printed
  `.lst` carries about seven significant figures, so for any quantity it
  holds it is the better parity reference – print precision stops being
  the binding constraint and optimizer convergence takes over. The
  log-likelihood is not among them; that still comes from the `.lst`.

### Bug fixes

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  never checked that an accepted step improved the fit.** A forward step
  enters a model that *contains* the one it started from, so at the
  optimum the log-likelihood cannot fall. It was written into `$steps`
  at every step and compared at none, so a step whose refit failed to
  converge entered anyway and every later step was then scored against a
  model that was not at its own optimum. In the production screen that
  surfaced this, three of ten steps lowered the log-likelihood and the
  run still reported convergence, ten entries and `p = 0.000`
  throughout; the final 19-coefficient model fitted 57 units worse than
  the nested 16-coefficient model from three steps earlier, which cannot
  happen at a maximum.

  `$steps` now carries `delta_logLik`, a forward step that lowers the
  objective warns and is counted in `$criteria$n_nonmonotone_entries`,
  and `hzr_bootstrap(scope = )` reports `$n_nonmonotone_replicates` — a
  replicate whose path went backwards still contributes its selections
  to the pooled frequencies, and each replicate runs under
  [`suppressWarnings()`](https://rdrr.io/r/base/warning.html) so the
  step-level warning cannot reach the user. The comparison carries a
  small tolerance so optimizer noise does not fire it. Reported as issue
  [\#134](https://github.com/ehrlinger/TemporalHazard/issues/134).

- **A score statistic could be finite, enormous and meaningless.** A
  production screen accepted a candidate with `stat` = 92,211 on 1 df
  and `p = 0.000`, after which the refit made the model worse. Neither
  existing guard reached it: the adjusted variance stayed positive and
  well above the collinearity floor, so the statistic was reported as
  evidence.

  Near-collinearity alone does not do this — as a candidate approaches
  collinearity its score shrinks along with its variance and `Q` stays
  small. `Q` explodes when the model being scored against is *not at its
  optimum*, because the reduced-model score is then no longer zero: the
  numerator is inflated while the denominator stays small. That is the
  state a failed refit leaves behind.
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now declines a candidate whose implied coefficient exceeds ±50,
  reporting `coefficient_diverging`, which is what the SAS/C reference
  has always done (`dqstat.c` rejects `|QBETA| > 50` as “the model is
  going to infinity”). Measured on the bundled `avc` data, a model
  displaced 0.25 from its optimum produced `Q` = 6.5e7 with no reason
  reported at all; a legitimate candidate reaches an implied coefficient
  of about 14, so the threshold has real headroom. Reported as issue
  [\#134](https://github.com/ehrlinger/TemporalHazard/issues/134).

- **The multiphase gradient and Hessian disagreed with the
  log-likelihood on left-truncated data.** For a row with `status` in
  `{0, 1}` the log-likelihood subtracts `H(time_lower)` unconditionally,
  but the analytic derivatives defined the entry time with an extra
  `time_lower < time` filter. A subject entering the risk set at its own
  event or censoring time was therefore differentiated as though it had
  no entry time, while its weight was still applied – so the derivative
  was taken of a different function from the one being evaluated, and
  the optimizer left any sensible region immediately. Measured on `avc`
  at fixed parameters, the analytic gradient was out by 382 where every
  row entered at its exit time, and by 126 where only *some* did – which
  is ordinary left-truncated data, not a pathological input. Both
  derivatives now define the entry time exactly as the likelihood does,
  and new tests assert agreement with `numDeriv` across five entry-time
  layouts rather than the one the old filter happened to admit.

- **[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  documented `time_lower` incorrectly, and now warns when it is
  self-defeating.** The argument was described only as the lower bound
  of a censoring interval, “defaulting to `time` if NULL”. For `status`
  in `{0, 1}` it is in fact the counting-process **entry time**, and
  leaving it `NULL` means entry at `0`, *not* at `time`. Read literally,
  the old wording said that passing `time_lower = time` changes nothing;
  it in fact states that every subject left the risk set at the instant
  it entered, which removes every such row from the likelihood and
  leaves the objective unbounded above. The documentation now gives both
  roles, and supplying `time_lower >= time` on a `status` 0 or 1 row
  warns, naming the count and the `NULL` default. Reported as issue
  [\#136](https://github.com/ehrlinger/TemporalHazard/issues/136).

- **[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now says *why* a candidate could not be scored, and warns when the
  reason is that the candidate looks strong.** Under
  `criterion = "score"` a candidate whose Q statistic cannot be computed
  drops out of the step, and the run previously reported only a count of
  them. Two of the causes mean opposite things. A collinear column
  should be dropped. But the observed information at `beta = 0` is not
  positive definite away from a maximum, and when a candidate’s effect
  is *large* the log-likelihood curves upward there, the adjusted
  variance goes negative, and the candidate is declined – so the
  criterion is least able to score exactly the variables a screen most
  wants to find. The old warning attributed both to “a degenerate or
  collinear candidate column”, which tells a user to discard their best
  variable.

  `$criteria$uncomputable_reasons` (and `$uncomputable_reasons` on a
  `mode = "select"` bootstrap) now counts the causes by name,
  `$all_scores` carries a `reason` column per candidate, and both
  warnings name them. The reference implementation separates these too,
  and the R side now matches its split: a candidate whose *own* observed
  information is not positive is reported apart from one that is
  unusable only given what is already in the model
  (`information_nonpositive` against `collinear` and
  `information_indefinite`). The first is reachable on a multiphase fit
  with a large share of interval-censored rows. A run that *completed*
  while declining a candidate for this reason now warns too: it
  previously returned a selection – sometimes an empty one – in complete
  silence, which is the case where the omission is least visible. The
  underlying limitation of the score criterion is unchanged and is
  tracked separately; `criterion = "wald"` tests these candidates.

  One behavior change comes with it: the guard on the adjusted variance
  is now a magnitude test rather than a sign test. A variance within
  rounding distance of zero is reported as collinear whichever side of
  zero it lands on, and only a materially negative one is reported as
  indefinite. The previous floor was signed and relative to `I_bb`, so
  where `I_bb` was itself negative a slightly negative variance passed
  through and produced a negative Q.

- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now resamples fits built with the **vector interface** (`time =` /
  `status =` rather than a formula plus `data`). Previously it resampled
  `data` only, but a vector-interface call stores `time = d$col` as an
  *expression*, so every replicate re-evaluated it against the original
  data and returned the original fit. The result was
  `n_success = n_boot`, `n_failed = 0`, no warning, and `n_boot`
  **identical** replicates – a summary table that looked complete and
  contained nothing, with `sd` exactly 0 on every parameter. The
  evaluated `time`, `status`, `time_lower` and `time_upper` vectors are
  already stored on the fitted object, so they are now resampled by the
  same index as the rows and rewired into each replicate’s call, exactly
  as `data` and `weights` already were. Both interfaces now produce
  identical bootstrap replicates for the same model, data and seed.
  Found running a 500-replicate production bagging job that completed in
  9.5 minutes and produced no usable output.

- **The formula interface mistranslated left- and interval-censored
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) objects.**
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) and
  this package use different integer codings for censoring status, and
  the parser passed
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)’s through
  unchanged. `Surv(time, event, type = "left")` codes a left-censored
  row as `0`, which this package reads as *right*-censored: a wrong
  answer with no error, warning, or other outward sign. Under
  `type = "interval"` / `"interval2"`,
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) codes rows
  `0`/`1`/`2`/`3` for right / event / left / interval against this
  package’s `0`/`1`/`-1`/`2`, so left-censored rows were read as
  interval-censored and interval rows carried a status the likelihood
  does not recognise at all.

  Two related faults in the same branch:
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) stores the
  status in its `time2` column for every non-interval row, and the
  parser read that sentinel as an upper bound; and it set `time_lower`
  for every row, which the likelihood treats as a counting-process
  *entry* time when status is `0` or `1`, cancelling each exact-event
  and right-censored row out of the likelihood. Together these made an
  interval-censored formula fit return the optimizer’s failure sentinel
  rather than a fit.

  Status codes are now translated, an upper bound is taken only from a
  genuine interval row, and `time_lower` left-truncates only interval
  rows. A regression test asserts that a `Surv(type = "interval")` fit
  reproduces the equivalent vector-interface fit to 1e-8 in
  log-likelihood. Found when a production study’s three
  interval-censored records could only be expressed through the vector
  interface.

- A fit that cannot compute a Hessian now says so. The analytic Hessian
  declines for left- and interval-censored rows by design, the optimizer
  falls back to
  [`numDeriv::hessian()`](https://rdrr.io/pkg/numDeriv/man/hessian.html),
  and `numDeriv` is a `Suggests` – so on a machine installed without
  Suggests, an interval-censored multiphase fit produced no standard
  errors, `rcond = NA`, `pd = NA` and a
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) of bare `logical`, with
  nothing naming the cause. The user-visible symptom was
  `diag(vcov(fit))` reporting an invalid `'nrow'`, which is
  unrecognisable from the cause. Three paths now warn: `numDeriv` absent
  (naming it and the install command),
  [`numDeriv::hessian()`](https://rdrr.io/pkg/numDeriv/man/hessian.html)
  failing (carrying its message), and no Hessian available at all. A
  `hessian_fn` hook that *errors* is also no longer swallowed into
  silence, so a broken analytic hook is distinguishable from one that
  deliberately declines. Behavior is unchanged – the diagnostics are
  still `NA` – but the reason is now stated. Found while fitting a
  production interval-censored study.

- **The score criterion could not test a single candidate on an
  interval- or left-censored multiphase fit.** The analytic multiphase
  Hessian declines by design for `status` in `{-1, 2}`, and the score
  path had no fallback on that branch – the single-distribution branch
  has had one all along. The `NULL` propagated into the step’s reusable
  nuisance block, every candidate scored `NA`, and
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  stopped having tested nothing, reporting it in the language of a
  degenerate candidate. Both halves became reachable in this release and
  only together: the
  [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) translation fix
  above made left- and interval-censored rows expressible through the
  formula interface, and `criterion = "score"` became the default. No
  test exercised the two at once.

  The observed information is now computed numerically where the
  analytic form declines, as the single-distribution path already did.
  It agrees with the analytic Hessian to 1e-4 on the equivalent
  right-censored fit, which is what licenses using it in place of one.
  The cost is a numeric Hessian per candidate – the per-candidate work
  the score criterion exists to avoid – but it is paid only where there
  would otherwise be no information matrix at all, and slower is the
  right trade against selecting nothing. `numDeriv` is a `Suggests` here
  as elsewhere: when it is absent this now stops and names both it and
  `criterion = "wald"`, rather than returning a screen that tested
  nothing.

- **`hzr_stepwise(scope = NULL)` still failed on a formula passed by
  variable.** The fix for that defect reached `.hzr_refit_with_scope()`
  but not three sibling sites, so the default-scope path still raised
  `invalid formula "f": not a call` – the very string the entry below
  says no longer occurs. All four sites now resolve the stored formula
  through one internal helper, so a fifth cannot drift:
  [`match.call()`](https://rdrr.io/r/base/match.call.html) records
  `formula` unevaluated, and `deparse(quote(f))` is `"f"`, which
  [`as.formula()`](https://rdrr.io/r/stats/formula.html) rejects.

  Two consequences of that path becoming reachable, both fixed here.
  `scope = NULL` now skips columns it cannot model instead of erroring
  on them – numeric and logical columns are kept, since whether a 0/1
  field arrives logical or numeric depends on the reader that built the
  frame rather than on the variable: under an explicit scope the caller
  named the column, so an error is right, but under `scope = NULL` the
  package enumerates the candidates itself and a column it cannot model
  is its own choice to make better. Any data frame carrying a character
  or factor column – which is most of them – was otherwise unusable with
  the default scope.

- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  no longer returns a silent `n_success = 0` (and `n_failed = n_boot`,
  with no error and no warning) when the model was fitted inside a
  function.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  stored its call but not the environment that call was written in, so
  each replicate’s refit resolved arguments passed by symbol – `theta`,
  `phases`, `control` – against the package namespace and
  [`globalenv()`](https://rdrr.io/r/base/environment.html) rather than
  the caller’s locals. Fits built at the top level appeared to work by
  falling through to
  [`globalenv()`](https://rdrr.io/r/base/environment.html); fits built
  inside a function failed on every replicate, and the per-replicate
  [`tryCatch()`](https://rdrr.io/r/base/conditions.html) swallowed the
  error.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now records the fitting environment, and each replicate is evaluated
  in a child of it that carries the resampled data and weights. Affects
  both `refit` and `select` modes.

- **`hzr_bootstrap(scope = ...)` selected nothing when the base fit’s
  formula was passed by symbol.**
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  records its call with
  [`match.call()`](https://rdrr.io/r/base/match.call.html), so a formula
  assigned to a variable first (`f <- Surv(t, d) ~ 1; hazard(f, ...)`)
  is stored as a *symbol* rather than a call. The scope-mutating refit
  recovered it with `as.formula(deparse(...))`, which turns that symbol
  into the string `"f"` and errors with
  `invalid formula "f": not a call`. Every post-entry refit therefore
  failed, no candidate ever entered, and the run reported
  `n_success = n_boot`, `n_failed = 0`, no error and no warning – with a
  summary holding only the base model’s parameters. The stored formula
  is now evaluated in the fit’s recorded calling environment, which
  handles the literal and by-symbol forms alike, and a stored formula
  that fails to resolve raises an error naming the problem instead of
  degrading to an empty screen. The same defect affected
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  directly.
  ([\#114](https://github.com/ehrlinger/TemporalHazard/issues/114))

- **A select-mode
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  run that selects no covariate now warns.** The base model’s own
  parameters appear in every replicate by construction, so they fill the
  summary at `pct = 100` and an empty screen reads as a set of perfectly
  reliable variables; nothing in the output prompted the reader to
  compare the parameter names against `names(coef(object))`. The warning
  names the likely causes: an entry criterion stricter than intended, a
  `scope` naming columns absent from the data, or a base fit whose
  stored call cannot be rewritten. Legitimate empty screens warn too –
  an entry criterion no candidate can clear is also worth reporting.
  ([\#115](https://github.com/ehrlinger/TemporalHazard/issues/115))

- **A stepwise screen that could not score anything now says so, instead
  of looking like one that finished.** Under `criterion = "score"` a
  candidate whose Q statistic cannot be computed – a degenerate or
  collinear column, or an information matrix that will not invert on
  this data – yields `NA` and is dropped from consideration. When that
  happened to every remaining candidate the step returned exactly what a
  legitimate “no candidate met `slentry`” stop returns, so a screen that
  stopped because it was *unable to test* its candidates was
  indistinguishable from one that tested them and found nothing. The
  per-step diagnostic existed on the returned object the whole time and
  had no readers.

  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  now warns when a run stops this way and reports
  `$criteria$n_uncomputable_scores`. Because
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  runs each replicate under
  [`suppressWarnings()`](https://rdrr.io/r/base/warning.html) –
  deliberately, so per-replicate numerical noise does not swamp the
  console – that warning cannot surface in the mode where it matters
  most, so the count is aggregated instead:
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  gains `$n_uncomputable_replicates` and warns once when it is non-zero.
  A replicate that scored nothing still counts toward `n_success` while
  contributing no selections, so it silently depresses every reported
  selection frequency – which is the whole deliverable of a bootstrap
  screen.

  Found by a pre-release review pass, not by a failing test: the
  package’s own `print.hzr_bootstrap` test runs a five-replicate screen
  in which four replicates cannot score a candidate and none selects
  anything, and it passed throughout because it only ever asserted the
  printed label.

- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  no longer floods the console with per-replicate numerical warnings
  (e.g. ill-conditioned-Hessian notes from unstable resamples), which
  are not individually actionable when the bootstrap aggregates over
  replicates. Structural problems (a mistyped `scope` column, an invalid
  scope) still surface once, up front.

- `hzr_bootstrap(scope = ..., trace = ...)` no longer errors with
  “formal argument matched by multiple actual arguments”. Select-mode
  forwarded `...` to
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  alongside an explicit `trace = FALSE`, so any caller-supplied `trace=`
  collided with it.

- Multiphase models with a `"cdf"`/`"hazard"` phase whose shape sits
  exactly at the `m = 0` (Case 3L) or `nu = 0` (Case 2L) limiting-case
  boundary no longer lose their analytic Hessian. The finite-difference
  second derivative used to probe the *other* shape parameter’s `-h`
  side, which can cross into the mathematically undefined
  `m < 0 && nu < 0` region and raise an error; this silently fell back
  to a numerical Hessian (or, if that also failed to invert, to `NA`
  standard errors) for every affected fit, not just
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)’s
  Conservation-of-Events full-information recompute. The boundary
  direction now uses a one-sided finite difference instead.

- Multiphase fits with a single free parameter (a two-phase model with
  all shapes fixed, where Conservation of Events fixes one of the two
  `log_mu`) now use the analytic Hessian for standard errors instead of
  silently falling back to a numerical one. Restricting the Hessian to
  the lone free parameter dropped it from a 1x1 matrix to a scalar,
  which was rejected as non-conformant; it is now kept as a matrix
  (`drop = FALSE`).

## TemporalHazard 1.1.0

CRAN release: 2026-06-12

### New features

- `predict.hazard(type = "hazard")` now works for **multiphase** models,
  returning the instantaneous additive hazard
  `h(t|x) = sum_j mu_j(x) phi_j'(t)` (previously only
  single-distribution models supported `"hazard"`, via `exp(eta)`). Like
  `"survival"` / `"cumulative_hazard"` it is time-based (requires
  `newdata$time`), supports covariate `newdata`, and `se.fit = TRUE`
  (delta-method limits on the log scale via a numeric Jacobian of the
  hazard evaluator). `decompose = TRUE` is not supported for `"hazard"`.
  This gives the multiphase instantaneous hazard a public route (it was
  previously reachable only through internal functions).

- `predict.hazard(..., se.fit = TRUE, conf.type = "logit")` selects the
  survival confidence-limit transform. The default `"log-log"` builds
  limits on `log(-log S)` (the
  [`survival::survfit`](https://rdrr.io/pkg/survival/man/survfit.html)
  standard); `"logit"` builds them on `logit(1 - S)`, reproducing SAS
  HAZARD’s `HAZPRED` survival limits. With the full-information vcov for
  CoE fits, `conf.type = "logit"` matches the SAS `hp.death.AVC`
  survival CLs to ~1e-5. Hazard / cumulative-hazard limits are
  unaffected (their log scale already matches HAZPRED).

- `predict.hazard(type = "cumulative_hazard", decompose = TRUE, se.fit = TRUE)`
  now returns per-phase **and** total delta-method confidence limits for
  multiphase models, as a long data frame (`time`, `component`, `fit`,
  `se.fit`, `lower`, `upper`). Each phase’s CL uses only that phase’s
  parameters, so per-phase limits do not sum to the total. Previously
  this combination raised an error.

### Changes

- **[`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  now matches the SAS `deciles.hazard` macro exactly.** Previously it
  excluded subjects censored before the horizon and defined the expected
  count as `sum(1 - S(horizon))`. It now follows the SAS method: **all**
  subjects are ranked into equal-sized risk groups by predicted survival
  at the horizon, and the expected count per group is the **sum of
  predicted cumulative hazard at each subject’s own follow-up time** (so
  group totals sum to the total observed events under conservation of
  events). The `time` argument now only stratifies subjects into risk
  groups; it no longer restricts or excludes any subject, and the
  expected/observed totals are horizon-independent. Verified to
  reproduce the `hm.death.AVC.deciles` SAS decile table
  (CASES/EXPECTED/ACTUAL) to print precision. The output columns are
  unchanged; their definitions are updated in
  [`?hzr_deciles`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md).

### Bug fixes

- **Conservation-of-Events fits now report the full-information
  variance.** CoE removes one phase’s `log_mu` from the optimizer
  *search* (its score equation is the CoE constraint), but the previous
  code also dropped it from the *uncertainty* – the conserved phase got
  an `NA` standard error, and anything depending on it (other SEs,
  `se(H)`, prediction confidence limits) was understated wherever that
  phase contributed. At the optimum the CoE solution is the
  unconstrained MLE, so [`vcov()`](https://rdrr.io/r/stats/vcov.html) is
  now recomputed from the unconstrained-objective Hessian over the full
  free set (including the conserved `log_mu`), matching an all-`mu`-free
  (`conserve = FALSE`) fit at the same point. On `hz.death.AVC` every
  parameter SE now matches the SAS HAZARD reference (e.g. the conserved
  early `log_mu`: 0.133 vs the previous ~0.059). The recomputation uses
  `numDeriv` (Suggests) and an invertible Hessian; if either is
  unavailable the fit emits a warning and the conserved `log_mu` retains
  an `NA` standard error (as before).

- **Conservation of Events ignored left-truncation (counting-process
  entry times).** For multiphase fits on `Surv(start, stop, event)`
  data, the CoE reparameterization conserved `Sum H(stop)` while the
  likelihood scores the intercepts on the entry-time scale,
  `Sum E = Sum [H(stop) - H(start)]`. The conserved phase therefore
  absorbed the spurious `Sum H(start)`, biasing its intercept and
  lowering the attained log-likelihood (the `hz.te123.OMC` fit-1 parity
  offset, gap-list P1
  [\#6](https://github.com/ehrlinger/TemporalHazard/issues/6)).
  [`.hzr_conserve_events()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_conserve_events.md)
  and
  [`.hzr_select_fixmu_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_select_fixmu_phase.md)
  now subtract the per-phase entry-time cumulative hazard, matching the
  likelihood and C HAZARD `setcoe` under `LCENSOR`/ `STARTTME`. Plain
  right-censored fits (no `start` time) are unaffected.

- **[`vcov()`](https://rdrr.io/r/stats/vcov.html) was unusable for
  multiphase fits and returned an unnamed matrix.**
  [`vcov.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/vcov.hazard.md)
  collapsed the entire matrix to a scalar `NA` whenever any cell was
  `NA`. Multiphase fits legitimately have `NA` variance rows – for
  parameters held fixed (e.g. early shapes) and for the
  Conservation-of-Events-conserved phase `log_mu` – so the finite
  free-parameter block was discarded for almost every multiphase model.
  The method now returns the full matrix with `NA` rows preserved and
  labels rows and columns with the coefficient names (phase-prefixed for
  multiphase, e.g. `early.x` vs `constant.x`), so a covariate shared
  across phases resolves to distinct, name-addressable slots. A scalar
  `NA` is returned only when no covariance matrix is available.

- **Weibull analytic gradient produced `NaN` for right-censored
  `time = 0` rows.** `.hzr_gradient_weibull()` used an unguarded
  `log(time)` in the shape (`nu`) score; a legal right-censored row at
  `time = 0` made `0 * -Inf = NaN`, which poisoned the entire summed
  shape-gradient component (then silently zeroed by the optimizer,
  harming convergence). `log(time)` is now guarded with
  `log(pmax(time, .Machine$double.xmin))`, matching the analytic
  Hessian. The other families were audited: exponential (no `log(time)`
  in the score), log-normal (rejects `time = 0`), and multiphase (the
  decomposition clamps `time`) are unaffected.

- **Weibull event hazard was inconsistent with its cumulative hazard.**
  `.hzr_logl_weibull()` defined the event hazard as
  `mu*nu*t^(nu-1)*exp(eta)` while the cumulative hazard was
  `(mu*t)^nu*exp(eta)`; the former is missing a `mu^(nu-1)` factor (the
  exact derivative is `nu*mu^nu*t^(nu-1)*exp(eta) = (nu/t)*H`, Form A as
  in the C/SAS HAZARD reference). The natural-scale log-likelihood and
  its analytic gradient (`d/dmu`, `d/dnu` event terms) are corrected to
  match. Pure event/right-censored fits were already correct (they use
  the self-consistent internal reparameterization); the visible effect
  is on **mixed event + interval/left-censored Weibull fits**, which
  delegate to this likelihood and previously optimized a slightly
  mis-specified event term.

- **Weibull gradient attribute ignored observation weights.**
  `.hzr_logl_weibull(..., return_gradient = TRUE)` attached an
  unweighted gradient even when `weights` were supplied (the analytic
  gradient was off by the weight scale, e.g. halved under
  `weights = 2`). `weights` is now forwarded to the score computation.
  The model-fitting path was unaffected (it uses a separate internal
  weighted gradient); this only changes callers reading the
  `return_gradient = TRUE` attribute on weighted data.

- **[`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  was non-functional for weighted fits** (Phase 7c). The resample loop
  rewired only `data` in the refit call, leaving the original `weights`
  argument bound to a symbol in the *caller’s* frame. The internal
  [`eval()`](https://rdrr.io/r/base/eval.html) could not resolve that
  symbol, so **every** replicate of a weighted model errored out
  (`n_success == 0`) regardless of `fraction`; even had it resolved, the
  un-resampled weights would have been misaligned with the bootstrapped
  rows. `weights` is now evaluated once and resampled in lockstep with
  the data on each replicate (mirroring how `data` is handled).
  Unweighted bootstraps are unaffected. A regression test covers both
  the `fraction < 1` and full-size weighted paths in
  `test-diagnostics.R`. Follow-up:
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  now resamples the weights already stored on the fitted object
  (`object$data$weights`) rather than re-evaluating the call’s `weights`
  expression in
  [`parent.frame()`](https://rdrr.io/r/base/sys.parent.html), which
  fails when the original symbol is no longer in scope (e.g. the fit was
  built inside a helper that has returned). Caller-frame evaluation
  remains a fallback for objects fitted before weights were stored. The
  same fragility applied to the call’s `data` argument:
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now stores the evaluated `data` argument (the data frame passed to
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md),
  not a [`model.frame()`](https://rdrr.io/r/stats/model.frame.html)
  result) on the fitted object (`object$data$frame`), and
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  resamples that stored frame instead of re-evaluating `cl$data` in
  [`parent.frame()`](https://rdrr.io/r/base/sys.parent.html), so
  bootstrap succeeds even when the original `data` symbol is out of
  scope. Caller-frame evaluation remains a fallback for objects fitted
  before the frame was stored.

- **4-phase CoE fixmu-phase selection** (Phase 7d).
  [`.hzr_select_fixmu_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_select_fixmu_phase.md)
  used [`which.max()`](https://rdrr.io/r/base/which.min.html) over raw
  per-phase cumhaz at the starting theta. G3 late phases with typical
  shape parameters have unnormalized cumhaz orders of magnitude larger
  than other phases, causing CoE to pin the G3 `log_mu` away from its
  true near-zero MLE. Fixed by excluding phases whose cumhaz
  contribution exceeds 10× the median before selecting (falls back to
  `which.max` when all phases are outliers). On the 4-phase CABGKUL fit
  the CoE vs no-CoE LL gap closes from 6.9 to \< 0.1 units. Six new
  tests cover the 4-phase code path in `test-conservation-of-events.R`.

- **`time_lower` dual-use bug in Weibull and multiphase likelihoods.**
  When `time_lower` was supplied for a mixed interval-censored +
  right-censored dataset, the Weibull LL interpreted `time_lower` as the
  counting-process *entry time* for right-censored rows, computing
  H(stop) − H(start) = 0 and silently zeroing those rows’ likelihood
  contribution. Fixed in `likelihood-weibull.R` (4 sites: LL, gradient,
  L-BFGS-B internal LL/gradient) and `likelihood-multiphase.R`:
  `start_vec` is now set from `time_lower` only for genuine epoch rows
  (`status %in% c(0L, 1L)` and `time_lower < time`). Two regression
  tests added to `test-interval-censoring-weibull.R`.

- **[`hzr_decompos()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)
  Case 3 corrected and `nu = 0, m >= 0` now fails loud** (Phase 7d). Two
  issues in the early-phase (G1) sign dispatch:

  - **Case 3 (`m > 0, nu < 0`, “bounded cumulative”) carried a spurious
    factor of `m`.** Its `rho` used a bare `(2^m - 1)^nu` instead of the
    `((2^m - 1)/m)^nu` form used by Case 1, leaving an `m` factor on the
    `bt^(-1/nu)` term. The CDF diverged from the C HAZARD G1 evaluator
    (`g1flag = 5`) by up to ~0.2 and was discontinuous with its `m -> 0`
    limit (Case 3L). Adding the `/m` divisor makes the `m` factors
    cancel, reproducing the C evaluator exactly and restoring continuity
    (verified against `src/common/hzd_ln_G1_and_SG1.c`). No shipped
    phase uses Case 3, so fitted models are unaffected; the synthetic
    3-phase golden fixture was regenerated because its free-shape
    optimizer path crosses Case 3 territory.
  - **`nu = 0` with `m >= 0`** fell through every dispatch branch,
    leaving the CDF unassigned and raising the cryptic
    `object 'G' not found`. The `nu -> 0` limit is defined only for
    `m < 0`; for `m >= 0` it is degenerate. The function now raises a
    clear, explanatory error. New `test-decompos-boundary.R` locks in
    continuity of all limiting branches (Case 1 -\> 1L, 2 -\> 1L, 2 -\>
    2L, 3 -\> 3L), Case 3 \<-\> C `g1flag=5` parity, `g = dG/dt`
    internal consistency, CDF sanity, and stability at extreme `t_half`.

### Improvements

- **Hardened Hessian inversion for standard errors (Phase 7c).**
  Post-fit variance-covariance estimation now symmetrizes the Hessian,
  checks its reciprocal condition number, inverts via Cholesky with a
  [`solve()`](https://rdrr.io/r/base/solve.html) fallback for
  non-positive-definite Hessians, and guards non-positive variances
  instead of silently emitting `NaN` standard errors. Ill-conditioned,
  non-positive-definite, and non-finite Hessians now raise specific,
  named warnings, and fits carry `rcond` / `pd` diagnostics that
  [`summary()`](https://rdrr.io/r/base/summary.html) surfaces as a note
  when a fit is flagged. This closes the “12+-parameter Hessian
  stability” hardening item for the inversion layer; analytic Hessians
  (more accurate standard errors) follow in subsequent releases.

- **Analytic Hessian for exponential standard errors (Phase 7c, Layer
  2).** The exponential distribution now computes its post-fit Hessian
  in closed form (`X~' diag(wH) X~` over event + right-censored rows)
  rather than numerically, giving more accurate standard errors. The
  shared optimizer gained a `hessian_fn` hook that analytic Hessians for
  the remaining families will reuse; left/interval-censored exponential
  fits fall back to the numerical Hessian.

- **Analytic Hessian for Weibull standard errors (Phase 7c, Layer 2).**
  The Weibull distribution now computes its post-fit Hessian in closed
  form on the internal `(alpha, psi, beta)` optimization scale (then
  mapped to the natural scale by the existing delta method) rather than
  numerically, giving more accurate standard errors. Covers event +
  right-censored data (including counting-process start times);
  left/interval-censored fits fall back to the numerical Hessian.

- **Analytic Hessian for log-logistic standard errors (Phase 7c, Layer
  2).** The log-logistic distribution now computes its post-fit Hessian
  in closed form on the internal `(log alpha, log beta, beta_coef)`
  scale rather than numerically, giving more accurate standard errors.
  Covers event + right-censored data; left/interval-censored fits fall
  back to the numerical Hessian.

- **Analytic Hessian for log-normal standard errors (Phase 7c, Layer
  2).** The log-normal distribution now computes its post-fit Hessian in
  closed form on the internal `(mu, log_sigma, beta_coef)` scale rather
  than numerically, giving more accurate standard errors. Covers event +
  right-censored data; left/interval-censored fits fall back to the
  numerical Hessian.

- **Analytic Hessian for multiphase standard errors (Phase 7c, Layer 2
  PR-6).** Post-fit standard errors for all multiphase fits now come
  from a closed-form Hessian of the negative log-likelihood rather than
  a numerical Richardson approximation. The Hessian is assembled from
  three terms: (A) a phase-block-diagonal curvature of Σᵢ wᵢ H(tᵢ), (B)
  a dense Fisher information outer product Σₑ (wᵢ/hᵢ²) ∇h ∇hᵀ capturing
  cross-phase parameter interactions, and (C) a phase-block-diagonal
  curvature of −Σₑ wᵢ log h(tᵢ). μ/β parameters use fully closed-form
  expressions; shape parameters (t_half, ν, m, and G3 parameters) use
  second-order central differences. The Conservation-of-Events
  full-information vcov path also switches to the analytic Hessian.
  Left/interval-censored fits fall back to the numerical Hessian.
  Completes the 6-PR analytic-Hessian rollout across all five families.

### Documentation

- [`vignette("fitting-hazard-models")`](https://ehrlinger.github.io/TemporalHazard/articles/fitting-hazard-models.md)
  gains an **Interval and left censoring** section covering: status
  coding reference (`-1`/`0`/`1`/`2`), a cardiac clinic-visit simulation
  with right- and interval-censored observations, the direct
  `time_lower`/`time_upper` API, and a comparison showing the
  interval-censored fit recovering `nu` close to 1.0 (true value) while
  the naive exact-at-upper fit incurs a shape bias of ~+0.45. Includes a
  callout note on the correct use of `time_lower = 0` for right-censored
  rows.
- [`vignette("fitting-hazard-models")`](https://ehrlinger.github.io/TemporalHazard/articles/fitting-hazard-models.md)
  gains a **Convergence troubleshooting** section covering: reading the
  KM cumulative hazard for Weibull starting values (log-log plot), when
  to fix shape parameters vs. estimate freely, diagnosing
  overparameterization via near-zero phase scales and `NA` from
  [`vcov()`](https://rdrr.io/r/stats/vcov.html), and `control` options
  (`n_starts`, `maxit`).
- Added a package-level overview help page
  ([`?TemporalHazard`](https://ehrlinger.github.io/TemporalHazard/reference/TemporalHazard-package.md))
  giving the additive multiphase model, the phase-type vocabulary, the
  SAS/C HAZARD bridge, and a map of the main entry points.
- Expanded the mathematical content of the core help files in the style
  of `randomForestSRC`: explicit display equations for the generalized
  temporal decomposition `G(t)`
  ([`?hzr_decompos`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)),
  the additive cumulative-hazard model on
  [`?hzr_phase`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  and
  [`?hazard`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md),
  and defining formulas plus the Mächler (2012) reference for the
  numerical primitives
  ([`?hzr_log1pexp`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_log1pexp.md),
  [`?hzr_log1mexp`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_log1mexp.md),
  [`?hzr_clamp_prob`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_clamp_prob.md)).
- Added methodological references to the nonparametric diagnostics
  (Kaplan-Meier/Greenwood, Nelson-Aalen, Aalen-Johansen) and filled in
  missing cross-references across the exported help pages.
- Explained the remaining enumerated options in the style of the
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  phase-type help.
  [`?hazard`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  gains a **Baseline distributions** section describing each `dist`
  value (`"weibull"`, `"exponential"`, `"loglogistic"`, `"lognormal"`,
  `"multiphase"`) by its hazard shape and when to use it;
  [`?hzr_stepwise`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  gains a **Selection direction and criterion** section explaining each
  `direction` (`"forward"`/`"backward"`/`"both"`) and `criterion`
  (`"wald"`/`"aic"`), including how Wald selection differs from C/SAS
  HAZARD’s score-statistic path.

### Testing

- **Patient-specific HAZPRED prediction parity** (Group A fixtures
  `hp.death.AVC.hm1` / `hm2`). New `test-sas-parity.R` blocks predict
  survival and instantaneous hazard – with logit survival CLs and log
  hazard CLs at the SAS 1-SD level – from the saved multivariable
  both-phase model (`hm.death.AVC` final fit, “HMDEATH”) for two
  covariate profiles each (hm1: with/without an associated cardiac
  anomaly; hm2: complete vs partial canal by date of repair), matching
  SAS to ~5e-4 (survival) / ~8e-3 (hazard; the looser hazard tolerance
  reflects the near-singular 9-coefficient fit and the steep early-phase
  times). Adds a header-driven `.hzr_parse_sas_nomogram_mv()` (parses
  the BY-group “digital nomogram” whose rows each carry their own
  covariate vector) and a shared `.hzr_fit_avc_hmdeath()` helper.

- **Stratified HAZPRED calibration parity** (Group A fixture
  `hs.death.AVC.hm1`). New `test-sas-parity.R` blocks reproduce the
  population-averaged, stratified-by-`COM_IV` outputs from the same
  HMDEATH model: (1) the observed-vs-expected “predict number of deaths”
  table – per stratum, EXPECTED = sum of predicted cumulative hazard at
  each subject’s own follow-up, PEXPECT = sum of predicted death
  probability, ACTUAL = observed deaths (totals conserve events, 14.76 +
  55.24 = 70), to ~5e-3; and

  2.  the per-stratum mean survival curve (MSURVIV) at the digital time
      grid, to ~5e-4. Adds `.hzr_parse_sas_calibration()` and
      `.hzr_parse_sas_strata_survival()`.

- **`hm.death.AVC` stepwise documented as a non-parity gap** (Group A).
  The phase-aware forward `SELECTION SLE=0.2 SLS=0.1` fit’s *final*
  selected model is the saved “HMDEATH” fit already verified by the
  `hm.death.AVC.deciles` / `hp.death.AVC.hm1` / `hm2` parity tests; its
  *selection path* cannot be reproduced (SAS uses approximate variances
  during selection while R’s full Hessian is near-singular here; SAS’s
  `/I` `/S` flags are phase-level but R’s `force_in` is phase-blind; R
  oscillates at p ~ slstay and lands in a worse basin – the same
  divergence already documented for `hm.deadp.VALVES`).
  `test-sas-parity.R` gains a regression-guard test that exercises the
  multiphase phase-aware stepwise path end-to-end on real data without
  asserting path parity; see `inst/dev/FIXTURE-GAP-LIST.md`.

- **`bs.death.AVC` bootstrap documented as a non-parity gap** (Group A).
  SAS `%HAZBOOT` runs a fresh stepwise selection on each bootstrap
  resample and reports a variable-selection frequency; R’s
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  resamples and refits a *fixed* model (no embedded-selection mode), and
  reimplementing the SAS procedure would inherit the documented
  `hm.death.AVC` stepwise divergence. `test-sas-parity.R` adds
  `.hzr_parse_sas_bootstrap()` and asserts the SAS reference selection
  frequencies in parseable form (so the parity test is half-written for
  a future bootstrap-with-selection capability), plus a regression guard
  that R’s fixed-model bootstrap runs on the cohort; see
  `inst/dev/FIXTURE-GAP-LIST.md`.

- **Phase-specific covariate recovery tests** (Phase 7d). New
  `test-phase-specific-covariates.R` confirms that
  `hzr_phase(formula = ~ ...)` is correct, not just runnable:
  simulation-based recovery tests verify that a covariate entered into
  one phase recovers its true coefficient, that the same covariate
  carries independent (here opposite-sign) effects across two phases,
  and that a covariate confined to one phase does not leak into another.
  This is the honest substitute for a SAS parity fixture and guards
  against the “accepts the formal but never applies it” regression that
  has surfaced before with weights and counting-process times.

- Added fractional (non-integer) weight coverage to close the roadmap 7a
  gap. Prior weight tests verified weighting only via integer row
  duplication, which cannot express fractional
  (e.g. inverse-probability) weights. The new tests assert the two
  properties that define a correct per-row weighted log-likelihood: an
  **additive split** (a row of weight `a + b` equals two identical
  copies of weights `a` and `b`) and **linear scaling**
  (`L(theta; c*w) = c * L(theta; w)`, gradient likewise, MLE invariant),
  across the Weibull, exponential, and multiphase-with-covariates paths.

- Made the single-distribution weighted-fit tests exercise a real fit.
  They previously omitted `theta` start values, so `hazard(fit = TRUE)`
  took its unfitted branch and the assertions compared `NULL`/`NA`
  vacuously; they now supply starts and genuinely compare the weighted
  MLE to the duplicated-row MLE.

- Added interval-censoring coverage under the multiphase model (roadmap
  7c). The multiphase likelihood’s interval-/left-censored branch had a
  working code path but no isolated test. New R-only self-consistency
  invariants in `test-interval-censoring-multiphase.R` verify the
  interval contribution equals `log(S(lower) - S(upper))`, the
  left-censored term equals `log(1 - exp(-H(u)))`, right-censoring stays
  `-(H(stop) - H(start))` (including left truncation), invalid bounds
  (`lower > upper`) yield `-Inf`, integer weights match row duplication
  on interval rows, and an interval-censored multiphase fit converges.

- Added a SAS fractional-weight parity capture scaffold under
  `inst/extdata/weights-fixtures/` (roadmap 7a / FIXTURE-GAP-LIST B5): a
  `PROC HAZARD ... WEIGHT IPW` template, a deterministic non-integer
  weight dataset, a `.lst` parser, and `test-weights-sas-parity.R`. The
  parity test re-fits the SAS specification in R and compares covariate
  estimates and log-likelihood; it skips when the capture fixture is
  absent (as it is by default), so CI and installation are unaffected
  until a SAS run is dropped in. R-side fractional-weight correctness is
  already proven by the invariants above; this is the drop-in external
  SAS confirmation.

------------------------------------------------------------------------

## TemporalHazard 1.0.3

CRAN release: 2026-05-30

### Bug fixes / CRAN compliance

- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  no longer touches `.GlobalEnv` directly. The 1.0.2
  `oldseed`/[`on.exit()`](https://rdrr.io/r/base/on.exit.html)/`assign(".Random.seed", ...)`
  save-restore wrapper added in 1.0.2 violated CRAN policy on writing to
  `.GlobalEnv` and has been removed. When `seed` is supplied the
  function simply calls `set.seed(seed)` (the documented R API for
  seeded reproducibility); the `@param seed` documentation now notes
  that the caller’s RNG state is not restored on exit. With
  `seed = NULL` (the default) the function does not call
  [`set.seed()`](https://rdrr.io/r/base/Random.html) at entry, so it
  starts from the caller’s current RNG state; the bootstrap still
  consumes random numbers and advances that state in the usual way.

## TemporalHazard 1.0.2

### Bug fixes / CRAN compliance

- The golden-fixture generators (`.hzr_create_*_golden_fixture()`,
  previously `R/golden_fixtures.R`) have been moved out of the package
  to `data-raw/golden_fixtures.R`. They are maintainer-only helpers for
  regenerating the bundled `inst/fixtures/*.rds` reference outputs and
  are not part of the installed package, so they are no longer shipped,
  checked, or user-reachable. This resolves the home-filespace concern
  at its root: the earlier fallback resolved to
  `system.file("fixtures", ...)` — i.e. the installed package directory
  — whenever the package was installed, so the 1.0.1 “falls back to
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html)” fix did not
  actually prevent writing to the user library. The bundled `.rds`
  fixtures still ship and the parity tests still read them via
  [`system.file()`](https://rdrr.io/r/base/system.file.html).
- `.hzr_generate_golden_fixture()` (the C-binary reference writer in
  `R/parity-helpers.R`, which shares a file with test-time helpers and
  so was kept in the package) now takes a required `output_dir` argument
  with no default path.
- Removed the remaining hardcoded `seed = 42` literals from the
  relocated generators; recorded fixture metadata reflects the actual
  `seed` argument passed (`NULL` by default, so no seed is set inside
  the function).
- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  no longer leaves the caller’s random-number stream altered when `seed`
  is supplied: the global `.Random.seed` is saved before
  [`set.seed()`](https://rdrr.io/r/base/Random.html) and restored via
  [`on.exit()`](https://rdrr.io/r/base/on.exit.html), matching the
  fixture generators. Bootstrap reproducibility under a given `seed` is
  unchanged.

## TemporalHazard 1.0.1

### Bug fixes / CRAN compliance

- Added `\value` documentation to all exported functions that were
  missing it:
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md),
  [`coef.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/coef.hazard.md),
  [`vcov.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/vcov.hazard.md),
  [`print.hzr_calibrate()`](https://ehrlinger.github.io/TemporalHazard/reference/print.hzr_calibrate.md),
  [`print.hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/print.hzr_deciles.md),
  [`print.hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/print.hzr_gof.md),
  and
  [`print.hzr_kaplan()`](https://ehrlinger.github.io/TemporalHazard/reference/print.hzr_kaplan.md).
- Internal fixture generators (`R/golden_fixtures.R`) no longer set a
  specific seed unconditionally. Generators now accept an optional
  `seed` argument; when provided, the global RNG state is saved and
  restored via [`on.exit()`](https://rdrr.io/r/base/on.exit.html).
- Default `output_dir` for fixture generators falls back to
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html) instead of the
  package source directory, keeping the home filespace unmodified.

## TemporalHazard 0.9.8

### New features

- **Delta-method confidence limits on
  [`predict.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/predict.hazard.md)**
  — Phase 4g of the development plan lands. Two new arguments:
  `se.fit = FALSE` and `level = 0.95`. When `se.fit = TRUE`, the return
  value becomes a data frame with columns `fit`, `se.fit`, `lower`,
  `upper`.
  - **Weibull and multiphase use closed-form Jacobians** (`dH/dtheta`,
    `dexp(eta)/dtheta`, `deta/dtheta`); exponential / log-logistic /
    log-normal fall back to
    [`numDeriv::jacobian`](https://rdrr.io/pkg/numDeriv/man/jacobian.html)
    on a per-call cumhaz closure.
  - **Transforms match SAS HAZARD** (`hzp_calc_haz_CL.c` /
    `hzp_calc_srv_CL.c`): `hazard` and `cumulative_hazard` use log-scale
    CLs; `survival` uses log(-log S) CLs (equivalent to log-cumhaz) so 0
    \<= lower \<= upper \<= 1; `linear_predictor` is symmetric on the
    natural scale.
  - **Fixed-shape / CoE multiphase fits produce meaningful CLs** — the
    delta-method sandwich is restricted to the free-parameter submatrix
    of `vcov`, treating fixed parameters as known-with-zero-variance.
  - Backward compatible: `se.fit = FALSE` (default) preserves the
    pre-0.9.8 scalar-vector / decompose-data-frame return shape.

## TemporalHazard 0.9.7

### New features

- **Counting-process / repeating-events likelihood wired up** — Phase 4f
  of the development plan lands. `Surv(start, stop, event)` with any
  `start > 0` is now accepted. The Weibull and multiphase
  log-likelihoods apply `H(stop) - H(start)` to event and right-censored
  terms; the trivial `start = 0` case degenerates to `H(stop)` and
  recovers the plain-Surv fit exactly. Splitting each row into
  contiguous epochs preserves both the log-likelihood and the MLE to
  optimizer tolerance (split-invariance).
- **Weibull + multiphase analytic gradients handle H(start).** The
  closed-form Weibull score adds a `-d H(start)/d theta` term per row
  (guarded at `start = 0`). The multiphase analytic gradient computes
  per-phase `Phi_j(start)` and its shape derivatives, then adds
  `+w_H_start * mu_j * dPhi_j(start)` to each parameter’s score; G3
  phase derivatives at `start` use the same finite-difference machinery
  as at `stop`.
- **0.9.5 narrowing removed.** The
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  guard that rejected counting-process `Surv(start, stop, event)` with
  any `start > 0` is gone.

## TemporalHazard 0.9.6

### New features

- **`weights` now supported for all distributions** — Phase 4e of the
  development plan lands. The exponential, log-logistic, and log-normal
  likelihoods and their analytic gradients now apply row weights to
  every censoring term (event, right-censored, left-censored,
  interval-censored). The 0.9.5 guard in
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  that rejected `weights` for
  `dist %in% c("exponential", "loglogistic", "lognormal")` has been
  removed. Fits with integer weights reproduce the row-duplicated fit to
  optimizer tolerance across all five distributions.
- **Conservation of Events now honours weights.**
  [`.hzr_conserve_events()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_conserve_events.md)
  and
  [`.hzr_select_fixmu_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_select_fixmu_phase.md)
  take an optional `weights` argument; the multiphase optimizer threads
  it through so per-phase cumulative hazards are summed on the same
  scale as the (weighted) observed event count. CoE no longer
  auto-disables when weights are non-uniform — the dimension reduction
  stays on and the MLE matches the full-dim path.

### Bug fixes

- **Multiphase analytic gradient now applies `weights`.**
  [`.hzr_gradient_multiphase()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_gradient_multiphase.md)
  accepted neither `weights` nor its downstream equivalents: the per-row
  score weights `w_H` / `inv_h` were set to ±1 and the interval-censored
  finite-difference correction summed an unweighted LL. Weighted
  multiphase fits therefore optimised a weighted objective with an
  unweighted score; BFGS line search still converged near the correct
  MLE but the final gradient norm did not go to zero. All three paths
  now honour row weights, and the optimizer’s `gradient_fn` wrapper
  (including the all-zero numeric fallback and the CoE wrapper) forwards
  `weights` consistently. Regression test covers weighted analytic vs
  numerical gradient parity. Surfaced by Copilot review on PR
  [\#18](https://github.com/ehrlinger/TemporalHazard/issues/18).

## TemporalHazard 0.9.5

### New features

- **Stepwise covariate selection** —
  [`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
  runs forward, backward, or two-way stepwise selection on an existing
  `hazard` fit using Wald p-values or AIC deltas as the entry /
  retention criterion. Phase-specific entry is supported for multiphase
  models: a covariate can enter one phase and not another. Defaults
  match SAS `PROC HAZARD` (`SLENTRY = 0.30`, `SLSTAY = 0.20`); AIC mode
  uses `ΔAIC < 0` uniformly. SAS-style `MOVE` oscillation guard freezes
  variables that enter + exit more than `max_move` times. Returns an
  object of class `c("hzr_stepwise", "hazard")` with a `$steps`
  selection trace, scope record, and elapsed timer. Implements the core
  algorithm from C HAZARD `stepw.c` / `backw.c`.

### Bug fixes

- **Multiphase convergence after weights/repeating-events merge** —
  restored multiphase optimization that regressed in 0.9.4: three
  interacting defects in the new `weights` threading (dup-arg collision
  in the multiphase / Weibull closures, positional-arg corruption in
  every distribution’s gradient call) made every optimizer iteration
  error silently inside `tryCatch`. Diagnosed and fixed via commit
  73b4657.
- **Weibull analytic gradient now applies `weights`** — both
  `.hzr_gradient_weibull()` and the `grad_internal` closure inside
  `.hzr_optim_weibull()` accepted `weights` as a formal but did not
  apply it to the score vector. The optimizer still converged via line
  search on the (weighted) log-likelihood, but the gradient direction
  was wrong and the final gradient norm did not go to zero. Both
  gradient paths now weight the event indicator and cumulative hazard
  building blocks. Fits with integer weights reproduce the equivalent
  row-duplicated fit to optimizer tolerance.

### Scope change

- `weights` is now only accepted for `dist = "weibull"` and
  `dist = "multiphase"`. The 0.9.4 NEWS claimed weights were threaded
  through all distribution-specific likelihoods; in fact the
  exponential, log-logistic, and log-normal single-distribution paths
  accepted the formal but never applied it, so the fit was silently
  unweighted.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now raises an explicit error when `weights` is supplied with one of
  those distributions rather than returning an unweighted fit. Full
  support for the remaining single-dist paths is tracked in
  `inst/dev/DEVELOPMENT-PLAN.md` Phase 4e.
- **Conservation of Events is auto-disabled when weights are not all
  1.**
  [`.hzr_conserve_events()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_conserve_events.md)
  receives the weighted event count as its target but sums per-phase
  cumulative hazards across rows *without* applying weights, so Turner’s
  adjustment comes out on a mismatched scale. The multiphase optimizer
  now detects non-unit weights and skips the CoE dimension reduction,
  falling through to the (correctly weighted) full-dimensional path.
  Fits are still correct; they just don’t benefit from the one-parameter
  analytical closed-form solve. Weighted CoE wire-up is tracked
  alongside the other weights completion work in
  `inst/dev/DEVELOPMENT-PLAN.md` Phase 4e.
- **Repeating-events / counting-process notation narrowed.**
  `Surv(start, stop, event)` with `start > 0` is no longer accepted by
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md).
  The 0.9.4 NEWS claimed each epoch contributed `H(stop) - H(start)` to
  the likelihood, but downstream likelihoods only read `time_lower` for
  interval-censored rows (`status == 2`); counting-process rows
  (`status` in `{0, 1}`) were silently scored with `H(stop)` alone, so
  any fit with nonzero entry times was silently wrong.
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  now raises an explicit error. The trivial case `Surv(0, t, d)` –
  equivalent to `Surv(t, d)` – continues to work. Full wire-up of
  `H(stop) - H(start)` for all distribution paths is tracked in
  `inst/dev/DEVELOPMENT-PLAN.md` Phase 4f.

## TemporalHazard 0.9.4

### New features

- **Observation weights** — `weights` argument in
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  applies Fisher weighting to the log-likelihood for `dist = "weibull"`
  and `dist = "multiphase"`. Each observation’s contribution is
  multiplied by its weight, enabling severity-weighted event analyses.
  Implements the SAS `WEIGHT` statement. *The original 0.9.4 entry
  claimed coverage of all distribution paths; the 0.9.5 patch corrected
  the claim and fixed a gradient wire-up bug in the Weibull path.*
- **Repeating events** — `Surv(start, stop, event)` start-stop notation
  is parsed. *The original 0.9.4 entry claimed each epoch contributed
  `H(stop) - H(start)` to the likelihood, but the downstream likelihoods
  never applied the lower bound for counting-process rows; the 0.9.5
  patch narrowed the feature to the trivial `start = 0` case and added
  an explicit error for nonzero starts.*

## TemporalHazard 0.9.3

### New features

- [`hzr_deciles()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_deciles.md)
  — Decile-of-risk calibration function comparing observed vs. expected
  event counts across risk groups with chi-square GOF testing.
  Implements the SAS `deciles.hazard.sas` macro workflow.
- [`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
  — Goodness-of-fit function comparing parametric predictions against
  nonparametric (Kaplan-Meier) estimates with observed vs. expected
  event counting. Implements the SAS `hazplot.sas` macro workflow.
- [`hzr_kaplan()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_kaplan.md)
  — Kaplan-Meier survival estimator with logit-transformed confidence
  limits that respect the \[0, 1\] boundary, interval hazard rate,
  density, and restricted mean survival time (life integral). Implements
  the SAS `kaplan.sas` macro output structure.
- [`hzr_calibrate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_calibrate.md)
  — Variable calibration function for assessing functional form before
  model entry. Groups a continuous covariate into quantile bins and
  applies logit, Gompertz, or Cox link transforms. Supports
  stratification via the `by` parameter. Implements the SAS `logit.sas`
  and `logitgr.sas` macros.
- [`hzr_nelson()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_nelson.md)
  — Wayne Nelson cumulative hazard estimator with lognormal confidence
  limits. Supports weighted events for severity-adjusted repeated event
  analyses. Implements the SAS `nelsonl.sas` macro.
- [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  — Bootstrap resampling for hazard model coefficients with bagging
  support (fractional sampling). Returns per-replicate estimates and
  summary statistics (mean, SD, percentile CI). Implements the SAS
  `bootstrap.hazard.sas` macro workflow.
- [`hzr_competing_risks()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_competing_risks.md)
  — Competing risks cumulative incidence using the Aalen-Johansen
  estimator with Greenwood variance. Handles any number of competing
  event types. Implements the SAS `markov.sas` macro.
- **Conservation of Events (CoE)** — Turner’s theorem is now integrated
  into the multiphase optimizer. One phase’s log_mu scaling parameter is
  solved analytically at each iteration, reducing the optimization
  dimension by 1 and improving numerical stability and convergence.
  Enabled by default; disable with `control = list(conserve = FALSE)`.
  Implements the core algorithm from C HAZARD `setcoe.c` / `consrv.c`.
- New vignette: “Complete Clinical Analysis Walkthrough” — end-to-end
  workflow from Kaplan-Meier baseline through validated multivariable
  model, mirroring the SAS HAZARD analytical sequence.

### Improvements

- Multi-start optimizer now respects user-set RNG seeds for
  reproducibility (removed `set.seed(NULL)` that was actively breaking
  determinism).
- Vignette metadata normalized to YAML `vignette:` key across all 8
  files.
- `fit` parameter documentation corrected to state default is FALSE.
- README now includes key capabilities table and development plan link.

## TemporalHazard 0.9.1

### New features

- G3 late-phase decomposition (`hzr_phase("g3", ...)`) now fully
  integrated into the multiphase optimizer, Hessian, and prediction
  pipeline.
- `fixed = "shapes"` parameter in
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  allows fixing shape parameters during estimation (matching C/SAS
  HAZARD workflow of estimating only log-mu scale parameters).

### Bug fixes

- [`summary.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/summary.hazard.md)
  now correctly reports standard errors when some parameters are fixed.
  Previously, `anyNA(vcov)` rejected the entire variance-covariance
  matrix when fixed parameters had NA entries.
- [`print.summary.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/print.summary.hazard.md)
  coefficient table now shows the correct label for G3 phases (was
  printing empty parentheses).
- [`print.summary.hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/print.summary.hazard.md)
  phase listing now uses the phase name in CDF labels (e.g., “cdf (late
  risk)”) instead of hardcoded “early risk”.
- SAS missing value markers (`.`) in CSV datasets are now handled via
  `na.strings = c("NA", ".")` in `data-raw/make_data.R`, preventing
  numeric columns from being read as character.

### Documentation

- Seven Quarto vignettes: getting-started, fitting-hazard-models,
  prediction-visualization, inference-diagnostics,
  mathematical-foundations, package-architecture, and
  sas-to-r-migration.
- Roxygen examples now include both single-phase and multiphase models.
- README switched to self-contained CABGKUL examples with G3 late phase.
- Dataset axis labels corrected to “Months” (not “Years”).

### Infrastructure

- CI workflows updated to use
  [`roxygen2::load_pkgload`](https://roxygen2.r-lib.org/reference/load.html)
  for lazy data compatibility.
- Added lintr CI workflow with `.lintr` configuration.
- pkgdown action bumped to `peaceiris/actions-gh-pages@v4`.
- Added `use-public-rspm: true` to all CI workflows.
- Added `lintr` to Suggests.

## TemporalHazard 0.9.0

### New features

- Multiphase engine: N-phase additive cumulative hazard models via
  `dist = "multiphase"` with
  [`hzr_phase()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_phase.md)
  specification.
- [`hzr_decompos()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)
  parametric family implementing the three-parameter temporal
  decomposition of Blackstone, Naftel, and Turner (1986).
- Multi-start optimizer with Hessian-based variance-covariance
  estimation.
- C binary parity tests against the KUL CABG reference dataset.
- Five clinical reference datasets: `avc`, `cabgkul`, `omc`, `tga`,
  `valves`.

## TemporalHazard 0.1.0

### New features

- Single-phase engine: Weibull, exponential, log-logistic, and
  log-normal distributions with formula interface.
- [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  API with [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) S3 methods.
- Golden fixture regression testing system.
- Numerically stable helper primitives (`hzr_log1pexp`, `hzr_log1mexp`,
  `hzr_clamp_prob`).

## TemporalHazard 0.0.0

- Initial package scaffold.
- Added numerically stable helper primitives.
- Added baseline unit tests and CI workflow.
