* `hzr_translate_sas()`: a job that `PROC HAZARD` itself does not run, and
  for which no fit can stand in, now binds its fit to `NULL` under a warning
  instead of emitting `stop()`. The document then renders the file's other
  jobs. This covers a syntax error that leaves no model, no phase selected,
  no `DATA=`, and a `SETG1` or `SETG3` entry refusal whose phases
  `hzr_phase()` will not build (#435).
* A `PROC HAZPRED` block that `PROC HAZPRED` rejects, or that predicts from
  such a `NULL` fit, makes no prediction and warns instead of halting. That
  includes an invalid `CLIMITS=`, which used to draw one-SE bands for a job
  SAS rejects (#514).
* `hzr_decompos()` returns `NA` for an early phase with `m < -1022`, where
  `2^m` is subnormal. G there was a plausible but wrong number, off by up to
  3e-4 relative (#592).
* The `SETG1` "replaces this starting value" row now cites the `setg1.c`
  lines of the branch that ran, not of every branch (#607).
