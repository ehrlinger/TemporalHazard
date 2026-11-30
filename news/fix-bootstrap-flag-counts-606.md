* `hzr_bootstrap()` now stores the counts of flagged replicates that it used
  to report only in a warning: `n_possible_false_max_replicates`,
  `n_gradient_fail_replicates`, `n_unrep_scale_replicates`,
  `n_refit_failed_replicates`, `n_refit_stopped_replicates`,
  `n_wald_untested_replicates` and `n_declined_replicates`, and
  `n_flagged_replicates`, the number of replicates flagged for any reason,
  each counted once. Under `suppressWarnings()`, in a knitted chunk or from a
  saved `.rds`, a bootstrap whose every replicate was flagged could not be
  told from a clean one. `print()` now shows a "Flagged replicates" line,
  which reads "none" when no replicate is flagged ("not recorded" for a
  result saved by an earlier version) and names each count above zero
  (#606).
