* `hzr_stepwise()` and `hzr_bootstrap()` warnings say more exactly what
  happened when a screen could not test its candidates (#537, #550, #582):
  * A screen that stopped untested no longer blames a score or a missing
    variance, which was wrong for a refused AIC or Wald entry. It says each
    candidate was declined before a test, failed its refit, or could not
    be computed, and lists the reasons. In `hzr_bootstrap()` the warning
    also says that those reasons are pooled over every replicate.
  * The counts of declined entries, and of candidates tested by neither
    criterion, now say that they count once at each step. One candidate
    declined at three steps counts three.
  * The "tested by NEITHER criterion" warning no longer calls every such
    candidate likely strong. Under `nuisance_singular` the score failed at
    the current model, so it says nothing about the candidate's strength.
* The screen check in a translated `SELECTION` job no longer repeats, in
  score wording, a refusal that `hzr_stepwise()` has already named with its
  own cause, such as `loglik_below_base` (#397, #550).
