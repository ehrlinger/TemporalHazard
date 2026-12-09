* A second fractional-weight SAS parity fixture covers weights with repeated
  events: simulated counting-process data, one row per interval between
  events, fitted by HAZARD C-Version 4.4.6 with `LCENSOR` and `WEIGHT`.
  `hazard(Surv(start, stop, ev) ~ 1, weights = ifelse(ev > 0, wt, 1))`
  reproduces its log-likelihood, estimates and standard errors, and a new
  test asserts it (#804).
