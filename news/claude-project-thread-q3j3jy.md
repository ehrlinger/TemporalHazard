* `event_weights` at the edges of the data (#840). An event with weight 0 adds
  its follow-up and no event, even where its hazard underflows to 0. A fit
  whose weighted events are all on rows dropped for a missing covariate is
  refused, and so is an `hzr_deciles(status = )` that leaves no weighted event.
  `hzr_bootstrap()` resamples the event weights whatever columns `data` has,
  and the warning about a late phase with no finite maximum no longer depends
  on the event weights' units.
