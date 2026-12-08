* `hzr_stepwise()`'s `max_move` now follows PROC HAZARD's `MOVE=` rule.
  It counts how often a variable leaves a phase, not its entries, and at
  the `max_move`-th exit it freezes the variable **out** of that phase, so
  a variable is never frozen in and one that enters two phases has not
  moved. The variable just dropped cannot re-enter at the next forward
  step, so an enter-and-drop cycle with nothing else moving now takes two
  steps where it took seven at the default of 4. The default stays 4.
  A `"frozen"` row no longer counts toward `max_steps`, which now limits
  entries and drops only, as PROC HAZARD's `MAXSTEPS` does.
  `max_move` must now be a whole number of at least 1 (or `Inf`), and a
  multiphase `$scope$frozen` names each variable as `"var@phase"`. Screens
  that dropped a variable can now select a different model (#584).
* `hzr_translate_sas()` now writes a job's `MOVE=` as `max_move`, PROC
  HAZARD's default of 1 included, where it used to record `MOVE=` as
  untranslated. A `MOVE` below 1, which leaves nothing movable, is refused
  (#584).
