- New `hzr_score_candidates(fit, scope, data)` scores every candidate left out
  of a fitted model without refitting it: SAS `PROC HAZARD`'s "Summary of
  Variables not in the Model (Based on Q Statistics)", including the
  `SELECTION FORWARD ... MAXSTEPS=0` check of a finished model. One row per
  phase and candidate, with the one-step `estimate`, its `std_error`, the
  signed `z_stat`, `p_value`, the score statistic `q_stat` and a `reason`. A
  candidate the score test cannot evaluate keeps its row, with `NA`
  statistics and `reason` saying why; a warning of class
  `hzr_score_strong_unscored` counts those whose reason usually marks a large
  effect. SAS's "Moves Remaining" column is not reproduced.
- `hzr_stepwise()` now returns `$step_tables`, the two tables SAS prints at
  each step: for the base model and after every step, the model's estimated
  parameters ("Summary of Variables in the Model", `in_model`) and every
  candidate the next forward step scored against it ("... not in the
  Model", `not_in_model`). Before, only the accepted move of each step was
  kept. The forward step's candidate scores also gain `estimate`,
  `std_error` and `z_stat` columns.
