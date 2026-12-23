* The convergence checks and `event_weights` (#840). An event with weight 0 no
  longer lowers the scale those checks use, so it gives the same findings,
  restarts and estimates as a censored row. The warning that a fit under
  Conservation of Events stopped short of a higher likelihood no longer
  depends on the event weights' units. `?hazard` now advises keeping event
  weights near 1 on average: very small ones can stop a fit early.
* `hzr_cumhaz_starts()` now says that the mean rate it offers for a low
  constant phase is a better guide only if there is no late phase (#845). A
  late phase too weak to set `late_rising` inflates it.
