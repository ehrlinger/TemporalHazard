* New function `hzr_rmst()` gives the restricted mean survival time from a
  fitted model: the area under the survival curve up to a horizon `tau`, for
  one or more covariate profiles and the difference between two, with a
  delta-method standard error of the area itself (#572). A weighted fit gets
  the area without a standard error, and one with `event_weights` other than 1
  is refused, as its curve is not a survival probability.
* The log-logistic likelihood no longer returns "not defined" for a large
  scale: it is computed in logs, so `hzr_evaluate()` reports the
  log-likelihood where it used to report `-Inf`, and a fit started far from
  the data reaches the maximum instead of stopping (#535). The same holds for
  log-logistic and log-normal interval-censored rows whose two CDF values both
  round to 1.
* `hzr_translate_sas()` no longer writes a stop for a rewritten `%REPEAT`
  dataset ahead of a `PROC HAZARD` step that SAS refuses (#824). The next step
  that reads the dataset still gets it.
* A negative `MAXSTEPS` that a later one replaces no longer stops a job
  translated by `hzr_translate_sas()`, as in SAS (#506).
* `hzr_translate_sas()` no longer tries to translate a `PROC HAZARD` step that
  contains SAS macros (#404). SAS expands them before the procedure reads the
  step. Such a step used to stop the translation, or give a call with a
  macro name in it; it now gives one message naming the macros and no fit, and
  the rest of the job is translated.
* `hzr_bootstrap()` keeps a replicate in which one phase of a multiphase fit
  had no events left to fit. It leaves out that phase's estimates and pools the
  others, where it dropped the whole replicate before. `n` in the summary is
  then the number of replicates behind each estimate, a warning names the
  phase, and `n_vanished_replicates` and `vanished_phases` hold the counts. In
  the package's `omc` data, whose early phase holds under one event, 92 of 300
  replicates lost that phase. With `scope`, such a replicate still fails (#662).
* `hazard()` searches again when a fit looks short of its maximum (#589). It
  starts from where the fit stopped, measures each parameter in units of its
  own standard error, and keeps a better fit, so some fits, with or without
  phases, reach a higher log-likelihood than before and their estimates change
  with it. A final multiphase fit can also end slightly lower, when the limit
  check settles on a different start, or when an early phase's `nu` is running
  to 0 and the new search stops sooner along that ridge. `fit$fit$settled`
  records whether the search was needed and what it found, and `print()` and
  `summary()` show it. This replaces the restart added for a small `nu` (#787).
* Whether a fit looks short of its maximum no longer depends on a covariate's
  units (#747). The gradient test is taken per standard deviation of each
  covariate, as `fit$fit$unit_gradient`, and leaves out a `nu` or `m` pressed
  against its limit of 0. The "may not be a maximum" warning and the counts in
  `hzr_bootstrap()` use it. SAS's own number is still computed, in
  `fit$fit$rel_gradient`, and is printed on a line labelled as SAS's.
