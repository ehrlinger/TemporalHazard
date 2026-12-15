* `hzr_gof()` no longer stops on start/stop data with an interval only
  floating-point noise long, such as 1e-16 (#825). `hazard()` fits such a
  row, but `survival::survfit()` rounds near-equal times together and
  stopped when that left the interval with length zero. On such data the
  Kaplan-Meier curve and the tallies now both use the raw times, with none merged.
