* New function `hzr_rmst()` gives the restricted mean survival time from a
  fitted model: the area under the survival curve up to a horizon `tau`, for
  one or more covariate profiles and the difference between two, with a
  delta-method standard error of the area itself (#572). A weighted fit gets
  the area without a standard error.
* The log-logistic likelihood no longer returns "not defined" for a large
  scale: it is computed in logs, so `hzr_evaluate()` reports the
  log-likelihood where it used to report `-Inf`, and a fit started far from
  the data reaches the maximum instead of stopping (#535). The same holds for
  log-logistic and log-normal interval-censored rows whose two CDF values both
  round to 1.
* `hzr_translate_sas()` no longer writes a stop for a rewritten `%REPEAT`
  dataset ahead of a `PROC HAZARD` step that SAS refuses (#824). The next step
  that reads the dataset still gets it.
* `hzr_translate_sas()` reads more of the selection syntax as SAS does (#506).
  A negative `MAXSTEPS` that a later one replaces no longer stops the job, and
  an option whose value is a macro variable, such as `SLE=&X`, is reported
  once, with the value the screen uses.
* `hzr_translate_sas()` reports a `PARMS` flag given a value, such as
  `FIXNU=&X`, as a syntax error (#431), and reads a macro call inside `%NRSTR()`
  as text (#560).
