* New `hzr_cumhaz_starts()` reads starting values for an early-plus-constant
  multiphase model off the Nelson cumulative hazard, as the PROC HAZARD
  fitting procedure reads them by eye: the early scale where a straight edge
  along the later curve meets the axis, the constant scale from its slope,
  and the early `t_half`. It returns ready `phases` and `theta` for
  `hazard()`, and flags a curve with no early phase or a late rise.
  Right-censored data only; `time` may be a `Surv` object.
