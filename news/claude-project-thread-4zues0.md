* The maze cardioversion SAS parity tests now also fit both models from
  `hazard()`'s default starts, with the translator's PARMS starts removed, and
  check that each fit reaches the SAS listing (#681). They need the study volume,
  so they run only where `HAZARD_MAZE_DATASETS` is set.
