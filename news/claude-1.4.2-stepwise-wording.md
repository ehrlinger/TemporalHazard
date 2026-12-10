* `hzr_stepwise()` and `hzr_bootstrap()` warnings say more exactly what
  happened when a screen could not test its candidates (#537, #550, #582):
  * A screen that stopped untested no longer blames a score or a missing
    variance, which was wrong for a refused AIC or Wald entry. It says each
    candidate was declined before a test or could not be computed, and
    lists the reasons.
  * The counts of declined entries, and of candidates tested by neither
    criterion, now say that they count once at each step. One candidate
    declined at three steps counts three.
  * The "tested by NEITHER criterion" warning no longer calls every such
    candidate likely strong. `nuisance_singular` and
    `information_nonpositive` describe the current model, not the
    candidate.
* The screen check in a translated `SELECTION` job no longer repeats, in
  score wording, a refusal that `hzr_stepwise()` has already named with its
  own cause, such as `loglik_below_base` (#397, #550).
