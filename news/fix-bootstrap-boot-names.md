* **`hzr_bootstrap()` no longer confuses your names with its own.** When the
  data of a weighted fit held a column called `boot_weights`, or the data of a
  vector-interface fit (`time =`, `status =`) held `boot_time`, `boot_status`,
  `boot_time_lower` or `boot_time_upper`, every replicate was refitted on that
  column instead of the resample. An object of yours called `boot_data`, used
  in the model's call or formula, was replaced by the resampled data. The
  estimates were wrong, and the replicates could all count as successes with no
  warning. Fits without those names are unchanged.
