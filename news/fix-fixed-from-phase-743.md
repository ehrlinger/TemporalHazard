- A multiphase fit given `theta` held each parameter named in
  `hzr_phase(fixed = )` at the value `theta` gave it, and never read the value
  in the phase, so editing a fixed value in `hzr_phase()` changed nothing,
  with no warning (#743). The phase is now the source of a fixed value: a
  `theta` that contradicts it stops the fit, naming each parameter and both
  values. A shape derived by a phase's `constraint` is unaffected, and a g3
  phase with `alpha` fixed at 1 is compared after the hold that folds `tau`
  into `mu`, so a refit from a fit's own estimates is not refused.
