* The clinical analysis walkthrough vignette now uses the `valves` data
  (death after heart valve replacement) in place of `avc`. It reads its
  starting values with `hzr_cumhaz_starts()`, selects risk factors with the
  shape held and then refits with the shape free, and plots the deaths
  expected by each time, rather than `cum_expected`, against the observed
  deaths.
