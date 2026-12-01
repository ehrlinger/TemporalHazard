- A multiphase fit given `theta` held each parameter named in
  `hzr_phase(fixed = )` at the value `theta` gave it, and never read the value
  in the phase, so editing a fixed value in `hzr_phase()` changed nothing,
  with no warning (#743). The phase is now the source of a fixed value. Code
  that passed a `theta` disagreeing with a fixed value used to run; it now
  stops with an error of class `hzr_fixed_theta_conflict`, naming each
  parameter and both values. A `theta` within 1e-8 of a fixed value is held
  at the phase's value. A shape derived by a phase's `constraint` is
  unaffected, and a g3 phase with `alpha` fixed at 1 is compared after the
  hold that folds `tau` into `mu`, so a refit from a fit's own estimates is
  not refused. `hazard(fit = FALSE)` makes no fit and does not check.
