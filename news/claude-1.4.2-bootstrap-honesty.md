* `hzr_stepwise()` now names the candidate when a forward candidate's
  refit stops where it may not be a maximum (#531). The warning used to
  come from `hazard()` with no candidate named. The tokens of those
  candidates are also kept in `$criteria$possible_false_max_candidates`,
  so `suppressWarnings()` or a saved result cannot lose them. The rule is
  for single-distribution fits, so a multiphase screen records `NA` there
  (#595, #606).

* When `hazard()` continues a fit with `nlm()` and does not keep the
  result, because `nlm()` found no better point or stopped with an error,
  `fit$fit$polish_unkept` now says which, and `print()` and `summary()`
  show it on the gradient line. Before, such a fit printed as if no
  continuation had run (#595).

* `hzr_bootstrap()` no longer reports a Weibull `mu` below about 1e-154 as
  identical in every replicate, and its summary no longer gives that `mu`
  an `sd` of 0. Squaring such a `mu` underflows inside `sd()`, so
  replicates that moved read as unmoved. The `sd` is now computed on a
  scaled copy, and the identical-replicates check reads the range (#599).

* `test-possible-false-maximum.R` now checks that each fit it flags is a
  real false maximum, at least 100 log-likelihood units below a fit that
  passes SAS/C's gradient test (#606).
