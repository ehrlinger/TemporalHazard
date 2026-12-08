* The limit layer's span check, which asks whether moving a cdf or hazard
  phase's `t_half` across the data's range costs nothing, now reads the
  objective's change per unit of weight, as the #779 ridge check does. A
  weighted fit's verdict no longer depends on how the weights are scaled:
  weights summing to 1 could read a well-identified `t_half` as a flat span
  and send the fit through the restart grid (#791).
