* `hzr_cumhaz_starts()` now says when its constant rate reads low (#845).
  The edge's slope is the rate at the start of the window, and a bend in
  the curve pulls it below what an early-plus-constant fit finds, even when
  `late_rising` is `FALSE`. The result gains `bend_share`,
  `mu_constant_mean` (the mean rate of line and bend over the window) and a
  `constant_low` flag, set when the bend adds a quarter or more as much
  hazard as the constant phase; `print()` reports it, and offers the mean
  rate only when `late_rising` is `FALSE`, since a late rise inflates it. On `valves`, the edge
  reads 0.00218 per month and the mean rate 0.00338, inside the fits'
  0.00257 to 0.00357.
