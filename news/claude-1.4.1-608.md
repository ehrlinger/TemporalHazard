* `hazard()` checks `time_lower` and `time_upper` for finite, non-negative
  values after it drops the rows at time 0, not before. A time-0 row with a
  missing bound no longer stops the fit, since PROC HAZARD deletes that row
  whatever it holds. A missing bound on a kept row is still refused. When
  rows at time 0 are dropped, `phases` is now validated before the check for
  phase formulas that read values from outside `data`, so a malformed
  `phases` gets the `hzr_phase()` message rather than "$ operator is invalid
  for atomic vectors", and a phase formula that a single-distribution fit
  ignores no longer triggers that check (#608).
