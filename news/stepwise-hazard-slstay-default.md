* `hzr_stepwise()` and `hzr_bootstrap()` now take PROC HAZARD's `SLSTAY`
  default for the direction: `slstay = 0.05` for `direction = "backward"`,
  and `0.20`, as before, for `"both"` and `"forward"`. A backward screen
  that relied on the old default of `0.20` now drops more terms; pass
  `slstay = 0.2` to keep the old behaviour. `slentry` stays at `0.30`.
