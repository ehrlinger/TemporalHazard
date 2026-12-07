* Two internal `predict()` calls in the cumulative-hazard helper behind
  `hzr_deciles()` and `hzr_gof()` now carry the `stats::` prefix, like the
  rest of `R/diagnostics.R`. No change in results (#769).
