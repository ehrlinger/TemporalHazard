* An unfitted multiphase `hazard(fit = FALSE)` no longer refuses a `theta` of
  the right length when its phases have their own formulas and the global
  design has more columns than the model has coefficients (#558).
* `print.hzr_deciles()` rounds a weighted event total and the weighted
  `events` column to `digits` decimal places instead of printing them at
  seven significant digits, and `?hzr_deciles` says that `total_events` is a
  double (#547).
* The row-order check in `hzr_stepwise()` keeps the global `x` required on a
  multiphase object that has no fitted phase designs (#567).
