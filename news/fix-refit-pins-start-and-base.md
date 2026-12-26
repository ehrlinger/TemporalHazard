* **`hzr_stepwise()` stops when the base model has changed under it.** Each
  candidate is refitted from the base model's formula, evaluated again. If a
  constant or helper the formula reads, such as `cutoff` in `age > cutoff`, had
  changed since the fit, every candidate extended another base model. When that
  model fitted better, the step's gain in log-likelihood and its AIC credited
  the change to the candidate, and nothing said so. `hzr_stepwise()` now stops
  and names the formula, as `hzr_bootstrap()` does. If you changed such a value
  between fitting and selecting, run the selection again (#865).
* **`hzr_bootstrap()` starts each replicate from the starting values the fit was
  given.** For a fit made at top level with an expression, such as
  `theta = st$theta`, each replicate evaluated it again. If `st` had been
  reused since, the replicates started elsewhere and could end at another
  solution, with no warning. The fit now keeps the values, in
  `fit$spec$theta_start`. A fit saved by an earlier version did not keep them,
  so refit it, or leave `st` unchanged, before you bootstrap it.
