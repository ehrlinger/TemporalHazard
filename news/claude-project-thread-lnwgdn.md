* New `hzr_conserve_info()` reports what Conservation of Events did to a
  conserved multiphase fit's start: `fixmu_phase`, the phase whose `log_mu`
  CoE solved, `theta_start_used`, the base start after CoE scaling, and
  `init_factor`, the common `log_mu` shift. With them a listing can print the
  `#` and `*` marks of `PROC HAZARD`'s Model Specifications. The fit stores
  them in `fit$fit$conserve`; both are `NULL` when CoE was not applied.
