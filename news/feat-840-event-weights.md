* New `event_weights` argument to `hazard()` for `dist = "multiphase"`
  (#840). It multiplies a row's log hazard on an exact event, and its
  interval density under `objective = "sas"`, and leaves the cumulative
  hazard alone: a hazard of event magnitude per unit of exposure. It
  combines with case `weights`, and is carried through `hzr_bootstrap()`,
  `hzr_stepwise()`, the score test, `hzr_evaluate()`, `hzr_deciles()` and
  `hzr_gof()`. Conservation of Events conserves the event-weighted count.
  Left-censored rows, interval-censored rows under `objective =
  "likelihood"` and the single distributions refuse it, since none has a
  separate event term to weight.
* **`hzr_translate_sas()` now writes a `WEIGHT` statement as
  `event_weights`, which changes the fit of every translated job with
  `WEIGHT`** (#840). It used to fold `WEIGHT` into `weights`, which also
  multiplied the event rows' exposure. That reproduced HAZARD source builds
  4.4.x, but not the production C-Version 4.3.0, and
  `ehrlinger/hazard#57` has since restored the 4.3.0 likelihood in the
  source. The count from `EVENT`, `ICENSOR` or `RCENSOR` stays in
  `weights`. `hz.tm123.OMC` now fits to the 4.3.0 log-likelihood,
  -576.557, in place of -581.528. Unweighted jobs are unchanged.
