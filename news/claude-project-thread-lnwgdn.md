* A conserved multiphase fit now records what Conservation of Events did to
  its start: `fit$fit$conserve` holds `fixmu_phase`, the phase whose `log_mu`
  CoE solved, `theta_start_used`, the start the optimizer was given, and
  `init_factor`, the common `log_mu` shift. With them a listing can print the
  `#` and `*` marks of `PROC HAZARD`'s Model Specifications. It is `NULL` when
  CoE was not applied.
