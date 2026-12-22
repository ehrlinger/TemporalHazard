* `hzr_kaplan()` and `hzr_gof()` now give a Kaplan-Meier cumulative hazard
  of `Inf` where survival is 0. They gave 708.4, the logarithm of the
  smallest number R can hold, which reads as an estimate. Code that sums or
  plots `cumhaz` or `km_cumhaz` should leave those rows out.
