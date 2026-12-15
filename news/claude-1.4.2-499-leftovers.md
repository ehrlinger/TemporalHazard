* `hazard()` now says what is wrong when a formula reads `data` whole
  under its own name, as `I(age > median(d$age))` does, and rows at time 0
  are dropped (#499). It used to tell you to put `d` in `data`. The
  message now says that a value computed from the whole frame includes the
  dropped rows, and to compute it into a column first.
* A translated job reading `DATA=D`, or C, T, F or I, no longer passes its
  missing-data guard through a base R object of that name, such as
  `stats::D`. The guard now looks for a data object, a list such as a data frame, not a
  function or a constant (#499).
* `?hzr_bootstrap` no longer says a select-mode replicate starts from a
  fixed-shape refit. It refits `object`'s own model, with the shapes fixed
  only where `object` fixes them. `?hzr_stepwise` and `?hzr_bootstrap` now
  say that a multiphase score screen needs numDeriv when any row is left-
  or interval-censored (#499).
