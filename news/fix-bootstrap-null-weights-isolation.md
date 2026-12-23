* **`hzr_bootstrap()` keeps an unweighted fit unweighted.** When a fit's call
  said `weights = w` and `w` was `NULL`, as in a wrapper with an optional
  weights argument, the bootstrap looked `w` up again. It could then use an
  unrelated `w`, giving wrong estimates and standard errors with every
  replicate a success and no warning, or stop with `object 'w' not found`. If
  you bootstrapped such a fit, run it again.
* **`hzr_bootstrap()` resamples the model you fitted, not one that has since
  taken its name.** For a fit made at top level, with `phases = ph`,
  `dist = d` or a formula given by name, each replicate looked the name up
  again. If you had reused it for another model, the bootstrap resampled that
  model, and nothing said so; with another formula, the coefficient of one
  covariate could be reported under the name of a different one. The same happened when a
  formula read a constant, such as `cutoff` in `age > cutoff`, that had
  changed since. Replicates now use the phases, distribution and formula the
  fit was given. When something a formula reads has changed, so that it no
  longer builds the design the model was fitted to, `hzr_bootstrap()` stops
  and says which formula. If you reused a name between fitting and
  bootstrapping, run the bootstrap again.
