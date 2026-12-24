# stepwise.R -- user-facing driver for Phase 4b stepwise covariate
# selection.  Step 8.6 of STEPWISE-DESIGN.md.
#
# The driver combines .hzr_stepwise_forward_step() and
# .hzr_stepwise_backward_step() into a two-way loop with:
#
#   * SAS MOVE oscillation guard (#584): a variable's exits are counted
#     per phase, and at its `max_move`-th exit it is frozen out of that
#     phase (added to the force_out set used internally).  The variable
#     just dropped may not re-enter at the next forward step.
#   * `max_steps` hard cap that warns on hit.
#   * `force_in` / `force_out` user-supplied constraints.
#   * Optional console trace mirroring the sec.5 output spec.
#
# The returned object inherits from both `hzr_stepwise` and `hazard`
# so it can be passed to `predict()`, `summary()`, `coef()`, etc.
# through the same S3 infrastructure as a plain fit.

#' Stepwise covariate selection for a parametric hazard model
#'
#' Run forward, backward, or two-way stepwise selection on an existing
#' `hazard` fit using score (Q) statistics, Wald p-values, or AIC deltas as
#' the entry / retention criterion.  Phase-specific entry is supported for
#' multiphase models: a covariate can enter one phase and not another.
#'
#' @section Selection direction and criterion:
#'
#' Two arguments shape the search.  `direction` decides which moves are
#' allowed at each step; `criterion` decides how a candidate move is scored
#' and whether it is accepted.
#'
#' \describe{
#'   \item{`direction = "forward"`}{Start from the base model and only
#'     *add* variables; the best eligible candidate enters each step
#'     until none clears the entry rule.  Variables never leave once in.}
#'   \item{`direction = "backward"`}{Start from the base model, which must
#'     already hold every candidate, and only *drop* variables; the weakest
#'     term leaves each step until all survivors clear the retention rule.
#'     `scope` is not read, so a non-empty one is an error: protect terms
#'     with `force_in`.}
#'   \item{`direction = "both"` (default)}{Two-way stepwise: on every
#'     iteration, whether or not a variable entered, every term in the model,
#'     the base model's included, is re-tested and may be dropped unless it
#'     is in `force_in`.  `scope` limits what may enter, not what may leave.
#'     This is the SAS `SELECTION = STEPWISE` strategy.  `max_move` caps how
#'     often a single variable may leave a phase before it is frozen out of
#'     it (see the **The frozen set** section).}
#' }
#'
#' \describe{
#'   \item{`criterion = "score"` (default)}{Accept moves on SAS-style
#'     significance thresholds, using the score (Q) statistic of the candidate
#'     coefficient; this reproduces C/SAS HAZARD's `SELECTION` statistic.
#'     Q is evaluated at the *current* model's MLE with the candidate's
#'     coefficient pinned at zero, so **no candidate refit is needed**: the
#'     reduced-model information is inverted once per step and reused across
#'     every candidate.  Only the winner is refit.  A candidate enters if its
#'     p-value is below `slentry`.
#'
#'   Score is an *entry* criterion; the drop path never refit per candidate
#'   in the first place, so removals are tested on the current model's Wald
#'   p-value against `slstay`, as SAS does.
#'
#'   For single-distribution fits, the score criterion computes the observed
#'   information numerically via the suggested \pkg{numDeriv} package and
#'   errors with a clear message if it is not installed; a multiphase fit
#'   uses the analytic Hessian instead, and needs \pkg{numDeriv} only when
#'   any row is left- or interval-censored, where the analytic Hessian
#'   declines.
#'
#'   Following SAS, the variance used during *selection* is approximate:
#'   shaping-parameter covariances are ignored.  This affects selection only;
#'   final-model standard errors are unchanged and still come from the
#'   full Hessian.  Candidates must be single-column numeric main-effect
#'   terms; a factor is rejected with an error rather than skipped.}
#'   \item{`criterion = "wald"`}{Accept moves on SAS-style
#'     significance thresholds, using the Wald \eqn{\chi^2} of the affected
#'     coefficient(s): a candidate enters if its p-value is below `slentry`, and
#'     a term is dropped if its p-value rises above `slstay`.  Entry candidates
#'     are scored from a refit that adds the candidate (so its new coefficient
#'     can be tested); drop candidates are scored from the *current* model's
#'     Wald p-values without a per-candidate refit, and a single refit is run
#'     only after a drop is chosen.  This was the default before version 1.2.0.
#'     It differs algorithmically from C/SAS HAZARD, so the two criteria can
#'     take different step paths (and select different variable sets)
#'     even when they converge to a similar final model.}
#'   \item{`criterion = "aic"`}{Accept any move with
#'     \eqn{\Delta\mathrm{AIC} < 0} (a strictly better penalised fit), ignoring
#'     `slentry` / `slstay`.  Entry candidates use the actual
#'     \eqn{\Delta\mathrm{AIC}} from the candidate refit; drop candidates use a
#'     Wald-to-likelihood-ratio approximation,
#'     \eqn{\Delta\mathrm{AIC} \approx W - 2\,\mathrm{df}}, computed from the
#'     current model without a per-candidate refit (the chosen drop is refit
#'     afterwards).  Use this for a non-significance-based,
#'     information-criterion search.}
#' }
#'
#' @param fit A fitted `hazard` object built via the
#'   `formula = Surv(...) ~ predictors, data = df` interface, or a multiphase
#'   fit from either interface.  Each refit evaluates its formulas again.  If
#'   something they read, such as `cutoff` in `age > cutoff`, has changed since
#'   the fit so that a formula no longer builds the design `fit` was fitted to,
#'   `hzr_stepwise()` stops and names the formula.
#' @param scope Candidate set.  `NULL` (default) uses every data-frame
#'   column not already in the model for every phase.  A candidate enters
#'   as the column it names, whatever its name: a column literally named
#'   `age:mal` enters as that column, not the interaction, and a column
#'   `"age "` beside `age` enters as itself (#449).  For
#'   single-distribution fits, pass a one-sided formula
#'   (`~ age + nyha`) or a character vector of names.  Each name in a
#'   character `scope` is looked up, not parsed: a name that is exactly a
#'   column of `data` is that column, otherwise a name that is exactly a
#'   term label as `terms()` writes it (`` "`_X1`" ``, `"log(age)"`,
#'   `"age:mal"`) is that term, and any other name is ignored with a
#'   warning naming it.  The column is looked up first, so when `data` has
#'   a column literally named `age:mal`, `"age:mal"` puts that column in
#'   the scope rather than the interaction.  A candidate enters as the
#'   column or term its name resolved to, so a bare `"_X1"` enters the
#'   column `_X1` (#449, #441), and the score reads the values of that
#'   column however the name was written (#438).  For multiphase
#'   fits, pass a named list of one-sided formulas keyed by phase, naming
#'   each phase once.  `scope` lists what may enter; a drop considers every
#'   term in the model except `force_in`.  A
#'   two-sided formula is an error,
#'   since its left-hand side would never be a candidate, and so is a
#'   non-empty `scope` under `direction = "backward"`, which does not read
#'   it.  An empty scope (`~ 1`, `character()`, or a list of `NULL`s and
#'   `~ 1`s) is accepted there.
#' @param data Data frame the base fit was built on.  Required for
#'   refits.  Its rows must be the fit's rows in the same order: the score
#'   criterion reads each candidate by position, so a sorted or reordered
#'   frame is refused when the fit stored the frame it was given.  On the
#'   vector interface, and for any fit with `weights`, every criterion's
#'   refits pair `data` with vectors stored in the fit's row order, so there
#'   the frame is checked whatever the `criterion`.  Columns
#'   added after the fit, such as derived candidates, are allowed.  A
#'   vector-interface fit made without `data =`, or with a `data` of another
#'   row count used only to look names up, stores no frame to compare, and
#'   a `data` holding only columns added after the fit shares none; and
#'   shared columns with duplicate rows cannot show rows reordered among
#'   those duplicates.  For
#'   those the order is checked against a column of `data` holding the fit's
#'   event times, and refused if they are out of order.  Rows reordered
#'   within a tie leave that column unchanged, so when the times have ties
#'   the fit's other per-row inputs (status, interval bounds, weights and
#'   covariate design columns) are looked for in `data` too, each under the
#'   column it came from: the column the call named (`status = dead`,
#'   `status = d$dead`, or the event in `Surv(time, event)`), or a
#'   covariate's own name.  Rows reordered within a tie are refused.  The
#'   order is accepted when the inputs found tell every row apart, or when all
#'   of them are found: rows that could
#'   still be swapped are then identical in everything the fit reads, and
#'   the screen's answer is the same.  With no column of event times, or
#'   tied times the other inputs cannot resolve, the order cannot be
#'   checked, and a warning of class `hzr_score_rows_unverified` says so and
#'   names the inputs to add.  Column names must be unique: every check
#'   reads `data` by name, so a `data` with duplicated names is refused.
#' @param direction Search strategy: one of `"both"` (default),
#'   `"forward"`, or `"backward"`.  Controls whether variables may only
#'   enter, only leave, or both.  See the **Selection direction and
#'   criterion** section.
#' @param criterion Entry / retention rule: one of `"score"` (default),
#'   `"wald"`, or `"aic"`.  `"score"` and `"wald"` both apply SAS-style
#'   p-value thresholds (`slentry` / `slstay`) but score entry candidates
#'   differently, and can therefore select different variable sets; `"score"`
#'   reproduces C/SAS HAZARD and needs no per-candidate refit, except at a
#'   step whose information cannot be formed, where it falls back to
#'   refitting and Wald-testing each candidate.  `"aic"` adds or
#'   drops whenever it lowers the AIC.  `"score"` and `"aic"` refuse a base
#'   fit that did not converge, since both measure candidates against it, and
#'   so does `"wald"` unless `direction = "forward"`, since a removal is
#'   tested on the base's own estimates.  See the **Selection direction and
#'   criterion** section.
#' @param slentry Entry p-value threshold for the score / Wald criteria.
#'   Default `0.30` matches SAS `SLENTRY`.
#' @param slstay Retention p-value threshold for the score / Wald criteria.
#'   The default, `NULL`, takes PROC HAZARD's `SLSTAY` default for the
#'   direction: `0.20` for `"both"` and `"forward"`, `0.05` for
#'   `"backward"`.
#' @param max_steps Limit on the accepted entries and drops.  A `"frozen"`
#'   row is not a move and does not count, as PROC HAZARD's `MAXSTEPS`
#'   counts moves only.  It is checked before each iteration, so the
#'   iteration that reaches it can make two moves and pass it.  Emits a
#'   `warning()` if hit.  Default `50`.
#' @param max_move How many times a variable may leave a phase.  At its
#'   `max_move`-th exit it is frozen out of that phase for the rest of the
#'   run.  Entries are not counted.  A whole number of at least 1, or `Inf`
#'   for no limit.  Default `4`.  This is PROC HAZARD's `MOVE=`, whose
#'   default is 1; see the **The frozen set** section.
#' @param force_in Character vector of variables that must remain in
#'   the model.  Such variables are still scored and reported in the
#'   selection trace, but are never dropped.  A factor with several
#'   coefficients has no one score, so its row reads `NA`.  Each name is
#'   looked up, not parsed, once, when the screen starts: a name that is exactly
#'   a column
#'   of `data` is that column, so the bare `"_X1"` pins the column `_X1`
#'   although `terms()` labels it `` `_X1` ``, and `"TRUE"` pins a column
#'   named `TRUE`.  The exception is a column no model formula can hold,
#'   `"."` or `""`: it can never become a model term, so it cannot be
#'   pinned, and naming it warns and lists it in `unresolved`.  Otherwise a
#'   name that is exactly a term label of the model or `scope` is that term, so
#'   `` "`_X1`" `` and `"age:mal"` work
#'   too.  Any other name, `"age "` with a trailing space when there is no
#'   such column, say, matches nothing and is ignored with a warning naming
#'   it.  The column is looked up first: when `data` has a column literally
#'   named `age:mal`, `"age:mal"` resolves to that column and not to the
#'   interaction.
#' @param force_out Character vector of variables that may never be
#'   considered as candidates.  Names are looked up as for `force_in`:
#'   a column of `data` first, then a term label of the model or `scope`,
#'   and a warning for a name that is neither.
#' @param trace Logical; print step-by-step progress to the console.
#'   Default `TRUE`.
#' @param ... Passed to every candidate refit. Only `control` (e.g.
#'   `control = list(maxit = 500)`) and an `objective` equal to the base
#'   fit's are accepted. Any other name is an error: a misspelling such as
#'   `slentyr` would be stored by `hazard()` without being read, and every
#'   other `hazard()` argument (the response, `weights`, `time_windows`,
#'   `dist`, `theta`, `phases`, `fit` and so on) is set by the refit itself,
#'   from the base model and `data`, so that each candidate is compared with
#'   the model it extends. Every candidate refit, and the selected model,
#'   runs under the elements of the base fit's `control` that a fit reads
#'   (`maxit`, `reltol` and, for a multiphase fit, `n_starts`, `conserve`,
#'   `phase_share_tol` and `start_seed`), as every step of a SAS
#'   `SELECTION` runs under one `PROC HAZARD`'s options. A `control` given
#'   here overrides it entry by entry: `control = list(maxit = 500)` changes
#'   `maxit` and keeps the rest.
#'   The `print()`, `summary()` and `as.data.frame()` methods ignore `...`.
#'
#' @return An object of class `c("hzr_stepwise", "hazard")`, the
#'   final fit augmented with:
#'   \describe{
#'     \item{\code{steps}}{Data frame with one row per accepted /
#'       frozen action; see Details.}
#'     \item{\code{step_tables}}{The two tables SAS `PROC HAZARD` prints at
#'       each step of a selection. A list with one element per model the run
#'       passed through, named by step number: `"0"` for the base model, then
#'       one per row of `steps`. Each element holds `step`, `action`
#'       (`"base"`, `"enter"`, `"drop"` or `"frozen"`), `variable` and `phase`
#'       (`NA` for the base), and two data frames.
#'       `in_model` is "Summary of Variables in the Model": the model's
#'       estimated parameters, with `phase`, `parameter`, `estimate`,
#'       `std_error`, `z_stat` and `p_value`; parameters held fixed are left
#'       out. Its standard errors come from the full covariance matrix, where
#'       SAS's selection steps ignore the shape parameters' covariances, so
#'       the two differ when a shape is estimated.
#'       `not_in_model` is "Summary of Variables not in the Model": every
#'       candidate the next forward step scored against this model, one row
#'       per phase and candidate, as [hzr_score_candidates()] returns them,
#'       with `phase`, `variable`, `estimate`, `std_error`, `z_stat`,
#'       `p_value`, `stat`, `stat_type`, `df`, `delta_aic` and `reason`.
#'       Under `criterion = "score"` the statistics are the score test's
#'       one-step estimates, except on rows with `fallback = TRUE`, which the
#'       score could not evaluate and which carry the refit's Wald estimate
#'       and z instead. Under `"wald"` and `"aic"` every row carries its
#'       refit's Wald estimate. A row that could not be tested keeps its place
#'       with `NA` statistics and a `reason`, and a step with no candidate
#'       left gives a zero-row table. `not_in_model` is `NULL` where no
#'       forward step was scored against that model: under
#'       `direction = "both"`, a model the same iteration's backward step
#'       replaced; a model a freeze then relabeled, whose table is the
#'       freeze's; the final model of a run that stopped on `max_steps`; and
#'       every model of a backward run. SAS's "Moves
#'       Remaining" column is not reproduced. At about 400 candidate rows a
#'       step, each element is some 50 kilobytes.}
#'     \item{\code{scope}}{Record of the candidate scope, plus
#'       `force_in`, `force_out`, and the frozen set.  Four fields answer
#'       four different questions about the pins, and none substitutes for
#'       another: `force_in` and `force_out` are the names **as given**,
#'       including any that pinned nothing; `force_in_resolved` and
#'       `force_out_resolved` are what those names **resolved to**, as a
#'       column or term label, so a bare `"_X1"` appears there as
#'       `` "`_X1`" ``; `unresolved` is which of them resolved to nothing;
#'       and `frozen` is what the loop held out that the caller never named.
#'       The resolved fields carry the resolved names only: the frozen set
#'       is **not** merged into them, because `frozen` already records it
#'       and merging would list variables nobody asked for (#451).  Resolving
#'       is not applying: a name that resolves to a variable the model does
#'       not contain is recorded here and still pins nothing, because
#'       `force_in` only keeps a variable that is already in.  The resolved
#'       fields are **not** aligned element for element with the as-given
#'       ones, which stay longer by every name that resolved to nothing.
#'       A variable in `frozen` is out of the final model in the phase it
#'       was frozen in; see the **The frozen set** section.
#'       `unresolved` is a list with elements `force_in`, `force_out` and
#'       `scope`, each the names that could not be used and were therefore
#'       ignored (`character()` when none were). That is usually a name
#'       matching neither a column of `data` nor a term label; for `force_in`
#'       and `force_out` it also covers a name that is a column but which no
#'       model formula can hold, such as `"."` or `""`, since such a column
#'       can never become a model term and so can never be pinned.
#'       The trace, and so `print()` and `summary()`, carries a
#'       line for each non-empty one, and a screen whose character `scope`
#'       was emptied this way says so where it stops.  `candidates`,
#'       `force_in` and `force_out` here are the arguments as given, so a
#'       character `candidates` still lists the names that were ignored,
#'       as `force_in` and `force_out` do; read `unresolved` for which
#'       those were (#451).}
#'     \item{\code{criteria}}{Named list of the threshold / direction
#'       settings actually applied, plus
#'       `n_uncomputable_scores` (how many candidate scores were `NA`,
#'       counted once per step: an entry the score test could not score
#'       under `criterion = "score"`; an entry under `criterion = "wald"`, or
#'       a removal under any criterion, whose Wald statistic could not be
#'       computed for want of a variance, `wald_no_variance`; or an entry
#'       under `criterion = "aic"` whose fit had no finite objective,
#'       `nonfinite`, or was fitted on different rows from the current model
#'       because the candidate is missing on some, `rows_differ`; or an entry
#'       under `criterion = "aic"` or `"wald"`, or rescued by the Wald
#'       fallback under `"score"`, whose refit ended below the current
#'       model's log-likelihood, which it contains, so that the refit cannot
#'       have converged, `loglik_below_base`),
#'       `uncomputable_reasons` (a named integer vector of *why*),
#'       `wald_untested_removals` and `wald_untested_entries` (the
#'       `"var"` / `"var@phase"` tokens of variables kept in, or left out,
#'       on a step whose Wald test for them could not be computed; a
#'       variable tested, or refused as `loglik_below_base`, at a later step
#'       is not listed.  Entries are listed under `criterion = "wald"` only:
#'       under `"score"` an entry no test could reach is reported by its reason,
#'       such as
#'       `fallback_no_variance`) and
#'       `stopped_uncomputable` (`TRUE` when the last iteration had
#'       candidates for entry or for removal and could test none of them).
#'       Read `uncomputable_reasons` before treating
#'       an unscored candidate as a bad one: `information_indefinite` marks
#'       candidates whose effect is too large for the score test's
#'       approximation at zero, which are typically the strongest variables
#'       on offer rather than degenerate ones. Candidates with that cause,
#'       or with `coefficient_diverging`, `information_nonpositive` or
#'       `nuisance_singular`, are refit and tested by Wald
#'       automatically, counted in `n_wald_fallbacks`. `nuisance_singular`
#'       is a fault of the score test at the current model, whose
#'       information matrix could not be formed or inverted, so it applies
#'       to every candidate at that step and each of them is refitted. A
#'       candidate still reaches `uncomputable_reasons` when that refit fails,
#'       or when its
#'       cause is any other, for which no refit is attempted. Read
#'       `uncomputable_reasons` for which one it was in any given run.  For
#'       every criterion it also carries
#'       `refit_failures` (the `"var"` / `"var@phase"` tokens of candidate
#'       moves whose refit errored, failed to converge, or was refused
#'       because the move would not change the model: a drop that removes
#'       no design column, #320),
#'       `refit_failure_reasons` (why each one failed or was refused: the
#'       refit's error message, shortened to a reason such as
#'       `"limit: early.nu ran to 0"` when `hazard()` refused the refit
#'       because a shape parameter ran to a limit, that it did not converge,
#'       or that the move changes nothing; named by the same tokens),
#'       `n_refit_failures`,
#'       and `stopped_refit_failed` (`TRUE` when the run ended on an
#'       iteration in which a refit failed or a move was refused.  A refit
#'       failure is a screen that could not test its candidates, rather than
#'       one that tested them and liked none; a refusal is determinate: the
#'       move was tested and would have left the model as it was.  Read
#'       `refit_failure_reasons` for which it was).
#'       Check it before reading a zero-row `steps` as an honest null result.
#'       It also carries `possible_false_max_candidates`: the tokens of
#'       forward candidates whose refit, at any step, stopped where it may
#'       not be a maximum, each warned about by name (class
#'       `"hzr_possible_false_maximum"`). Under the score criterion only
#'       candidates that are refitted count: the Wald fallbacks and the
#'       entered winner. Such a candidate is still scored, so read its rows
#'       in `steps` with care. The rule applies to single-distribution fits
#'       only, so for a multiphase fit this is `NA`, not "none found".}
#'     \item{\code{trace_msg}}{Character vector of the trace lines,
#'       captured regardless of the `trace` flag.}
#'     \item{\code{elapsed}}{`difftime` from start to finish.}
#'     \item{\code{final_call}}{The call that produced this result.}
#'   }
#'
#' @section The frozen set:
#'
#' `max_move` follows PROC HAZARD's `MOVE=` rule (#584).  Two rules keep a
#' variable from cycling in and out of the model:
#'
#' * **The variable just dropped may not re-enter at the next forward
#'   step.**  It may re-enter once another variable has moved.  A variable
#'   that enters and is dropped again with nothing else moving therefore
#'   costs two steps, not a cycle that runs until a cap stops it.
#' * **Exits are counted, separately for each phase.**  At a variable's
#'   `max_move`-th exit from a phase it is frozen **out** of that phase for
#'   the rest of the run: it cannot re-enter it.  Entries are not counted,
#'   so a variable is never frozen in, and a variable that enters two phases
#'   has moved in neither.
#'
#' A freeze writes a `"frozen"` row to `$steps` after the drop that caused
#' it, with the phase it was frozen out of.  `$scope$frozen` lists the frozen
#' variables, as `"var@phase"` for a multiphase fit.
#'
#' PROC HAZARD's counter and its bar on re-entry are in its source
#' (`hazrd4.c:361-362`, `swvarx.c:158-159`, `swvari.c:159-160`).  One
#' difference remains: PROC HAZARD makes one move per step, a removal
#' before any entry, where a two-way iteration here makes a forward step
#' and then a backward step.
#'
#' Before 1.4.1, `max_move` counted entries and exits together, by name
#' across phases, and froze a variable in whatever state it was in, so an
#' enter-and-drop cycle took seven steps at the default of 4 where PROC
#' HAZARD takes two, and a variable could be frozen in.
#'
#' @details
#' The `steps` data frame has columns:
#'
#' \describe{
#'   \item{\code{step_num}}{Integer sequence starting at 1.}
#'   \item{\code{action}}{`"enter"`, `"drop"`, or `"frozen"`.}
#'   \item{\code{variable}}{The term entered, dropped or frozen, as the
#'     model's `terms()` label: a non-syntactic column `_X1` is recorded as
#'     `` `_X1` `` on every row, whether the scope named it `"_X1"`,
#'     `` "`_X1`" `` or in a formula.}
#'   \item{\code{phase}}{Phase name (multiphase) or `NA_character_`.}
#'   \item{\code{criterion}}{The criterion actually applied to this step:
#'     `"score"`, `"wald"`, or `"aic"`.  Under `criterion = "score"` the drop
#'     rows read `"wald"`, because score is entry-only.}
#'   \item{\code{score}}{Winning score used for the decision.}
#'   \item{\code{stat}, \code{df}}{Test statistic and degrees of freedom.}
#'   \item{\code{stat_type}}{What \code{stat} is on this row, and so which
#'     reference distribution recomputes its p-value: \code{"score_q"}
#'     (chi-square on \code{df}), \code{"wald_z"} (standard normal) or
#'     \code{"wald_chisq"} (chi-square on \code{df}).  \code{df} alone does
#'     not distinguish them; a scalar Wald is reported as a \emph{z}, not
#'     as its square, so it and a score Q are both recorded at \code{df = 1}
#'     while calling for different distributions.  It also identifies the
#'     rows the Wald fallback rescued, but only among \emph{entry} rows:
#'     under \code{criterion = "score"} those are the rows with
#'     \code{action == "enter" & stat_type == "wald_z"}.  Drop rows are
#'     always Wald-tested under that criterion (removal follows SAS and
#'     is tested on the current model's Wald p-value), so they read
#'     \code{"wald_z"} whether or not the fallback ever fired.  See
#'     \code{$criteria$n_wald_fallbacks} for the count.}
#'   \item{\code{p_value}, \code{delta_aic}}{Always populated when
#'     computable, regardless of the active criterion.}
#'   \item{\code{logLik}, \code{aic}, \code{n_coef}}{Goodness-of-fit
#'     diagnostics of the model *after* this step. Under
#'     `objective = "sas"`, on a step whose model reads an interval-censored
#'     row (one of positive weight, not dropped by a phase design), `logLik`
#'     holds PROC HAZARD's objective, not a log-likelihood, and `aic` is
#'     computed from it. A step can change which rows are read (see
#'     `n_rows`), so on a step that starts or stops reading such rows
#'     `delta_logLik` is the difference of two different quantities. The
#'     trace's final line labels the final model's value, and
#'     `criterion = "aic"` warns once (class `hzr_stepwise_sas_objective`)
#'     as soon as a step's model reads such a row.}
#'   \item{\code{n_rows}}{Number of rows in the fit's data after this step
#'     (rows given weight 0 are counted).  A multiphase fit drops every row
#'     where a variable in the model is missing, so entering a variable with
#'     missing values shrinks the sample every later step is tested on, and
#'     dropping it grows the sample back.  A step that changes the rows of
#'     positive weight raises a warning of class
#'     `hzr_stepwise_sample_changed` naming the step, the variable and the row
#'     counts before and after.  Which
#'     variables enter is not changed by this: compare `n_rows` across steps
#'     to see how many rows each test rested on.}
#' }
#'
#' @examples
#' data(avc)
#' avc <- na.omit(avc)
#' base <- hazard(survival::Surv(int_dead, dead) ~ age,
#'                data = avc, dist = "weibull", fit = TRUE,
#'                theta = c(mu = 0.01, nu = 0.5, 0))
#' \donttest{
#' sw <- hzr_stepwise(base, scope = ~ age + mal,
#'                    data = avc, direction = "forward")
#' print(sw)
#' }
#'
#' @seealso [hazard()] for the base model and [hzr_phase()] for multiphase
#'   scopes; [stepwise_trace()] to retrieve the captured selection log.
#' @export
hzr_stepwise <- function(fit,
                         scope     = NULL,
                         data,
                         direction = c("both", "forward", "backward"),
                         criterion = c("score", "wald", "aic"),
                         slentry   = 0.30,
                         slstay    = NULL,
                         max_steps = 50L,
                         max_move  = 4L,
                         force_in  = character(),
                         force_out = character(),
                         trace     = TRUE,
                         ...) {
  direction <- match.arg(direction)
  criterion <- match.arg(criterion)
  if (is.null(slstay)) slstay <- .hzr_slstay_default(direction)

  if (!inherits(fit, "hazard")) {
    stop("`fit` must be a `hazard` object.", call. = FALSE)
  }
  # PROC HAZARD reads MOVE = 0 as "not movable" (a variable with mxmove 0 can
  # neither enter nor leave), which force_in and force_out say directly.
  if (!is.numeric(max_move) || length(max_move) != 1L || is.na(max_move) ||
        max_move < 1 || (is.finite(max_move) && max_move != round(max_move))) {
    stop("`max_move` must be a whole number of at least 1, or Inf: how many ",
         "times a variable may leave a phase before it is frozen out of it. ",
         "To keep a variable in or out of the model, use `force_in` or ",
         "`force_out`.", call. = FALSE)
  }
  # An AIC screen on a SAS objective selects on a penalised quantity that is
  # not an AIC (#544): said once, as soon as the model in hand reads an
  # interval row -- at entry, or after a step that restores such rows
  # (record_step() below) -- rather than only in the trace's last line.
  sas_aic_warned <- FALSE
  warn_sas_aic <- function(model) {
    if (sas_aic_warned || !identical(criterion, "aic") ||
          !.hzr_objective_not_loglik(model)) {
      return(invisible(FALSE))
    }
    sas_aic_warned <<- TRUE
    warning(structure(
      class = c("hzr_stepwise_sas_objective", "warning", "condition"),
      list(message = paste0(
        "criterion = \"aic\" on an objective = \"sas\" model that reads ",
        "interval-censored rows: each entry is decided on ",
        "-2 * (SAS objective) + 2k, which is not an AIC, and each removal on ",
        "a Wald statistic from the SAS objective's curvature. $steps$logLik ",
        "and $steps$aic hold the SAS objective and that quantity, not a ",
        "log-likelihood and an AIC."
      ), call = NULL)
    ))
    invisible(TRUE)
  }
  warn_sas_aic(fit)
  extra_args <- .hzr_check_forwarded_dots(list(...), "hzr_stepwise",
                                          own = names(formals(hzr_stepwise)),
                                          fit = fit)
  extra_args <- .hzr_inherit_control(extra_args, fit)
  extra_args <- .hzr_validate_control_once(extra_args, fit)
  if (missing(data) || !is.data.frame(data)) {
    stop("`data` must be a data frame (typically the frame used for the base fit).",
         call. = FALSE)
  }
  data <- .hzr_align_time_zero(fit, data)
  .hzr_refuse_unhonoured_scope(scope, direction)
  # Candidates are read from `data` by position: by the score test, and by
  # every refit that pairs `data` with vectors stored on the fit (the vector
  # interface's response, or `weights`). For those fits `data` is compared
  # with the stored frame here, for every criterion; where there is no frame to
  # compare with, check what can be checked, and say so when nothing can:
  # once, here, rather than per candidate (#487).
  .hzr_check_data_row_order(fit, data,
                            score = criterion == "score" &&
                              direction != "backward")

  # Every accepted step goes through .hzr_refit_with_scope(), so a base fit
  # it cannot refit makes the entire screen a no-op.  Left to fail
  # candidate-by-candidate that produces N warnings and a zero-step result
  # indistinguishable from an honest "nothing met slentry" (#159).  Ask the
  # refit's own predicate once, up front: one message, naming the remedy,
  # before any fitting happens.  Sharing .hzr_refit_blocker() with the refit
  # is what stops the two answers drifting apart.
  # A forward screen steps only the phases its scope gives candidates; a
  # NULL entry offers none, so its phase is never refit. A backward or
  # two-way screen can drop from any phase, so it steps them all (#284).
  stepped <- if (identical(fit$spec$dist, "multiphase") &&
                   direction == "forward" && is.list(scope) &&
                   !is.null(names(scope))) {
    names(scope)[!vapply(scope, is.null, logical(1))]
  }
  refit_blocker <- .hzr_refit_blocker(fit, stepped = stepped)
  if (!is.null(refit_blocker)) {
    # The remedy is distribution-specific. Telling a multiphase caller to
    # "rebuild with the formula interface" would be wrong twice over: it is
    # not what blocked them, and for a translated SAS job it would force the
    # -1/0/1/2 -> Surv() 0/1/2/3 status round-trip this package has already
    # shipped a wrong answer through.
    remedy <- if (!is.null(.hzr_inherit_blocker(fit, stepped = stepped))) {
      # An inherited-design refusal names its own remedy; the generic one
      # below would ask for `time` and `status` the caller already gave.
      ""
    } else if (identical(fit$spec$dist, "multiphase")) {
      paste0("Refit the base model with hazard(), supplying `time` and ",
             "`status` (or a formula), and retry.")
    } else {
      paste0("Rebuild the base fit with the formula interface -- for a ",
             "forward screen that usually means an intercept-only base, ",
             "hazard(Surv(time, status) ~ 1, data = df, ...) -- and retry.")
    }
    stop("`fit` cannot be used as a stepwise base model because ",
         refit_blocker, ". No candidate could be refit as the step ",
         "describes, so the screen cannot run.",
         if (nzchar(remedy)) paste0(" ", remedy),
         call. = FALSE)
  }

  # Read the base model's terms once, before any output, so a `~ .` base
  # formula stops here with its remedy rather than after the header (#279).
  # A multiphase screen is exempt only when every phase has its own formula,
  # which hazard() has already written out (#277). A phase without one
  # inherits the global design, and each candidate refit would re-expand a
  # global `.` against the screen's data.
  own_formulas <- identical(fit$spec$dist, "multiphase") &&
    all(vapply(fit$spec$phases, function(ph) !is.null(ph$formula),
               logical(1)))
  if (!own_formulas) {
    .hzr_formula_rhs_terms(.hzr_stored_formula(fit))
  }

  # Every candidate is refitted from the base's formulas, evaluated again. If
  # `k` in `~ I(status > k)` has changed since, each one extends another base,
  # and the change in the base was credited to the candidate (#865). Checked
  # on the data the fit kept, so `data` may differ from it as before, and a
  # name that only `scope` reads keeps its present value.
  if (is.data.frame(fit$data$frame)) {
    changed <- .hzr_changed_design(fit, .hzr_stored_formula(fit),
                                   fit$data$frame)
    if (length(changed) > 0L) {
      stop("hzr_stepwise(): ", .hzr_changed_design_message(changed),
           " Each candidate would be added to, or dropped from, another ",
           "model than `fit`. Restore what changed, or refit the base model.",
           call. = FALSE)
    }
  }

  # The score (Q) statistic is evaluated at the base model's fitted MLE, so a
  # base that did not converge (or was never fitted, leaving an empty theta)
  # has nothing to score.  Catch that here with an actionable message rather
  # than letting the internal `.hzr_score_free_idx()` guard fire deep in the
  # candidate loop.
  base_unfitted <- !isTRUE(fit$fit$converged) || length(fit$fit$theta) == 0L
  if (criterion == "score" && base_unfitted) {
    stop("criterion = 'score' requires a converged base model with fitted ",
         "coefficients; this fit did not converge. Supply theta starting ",
         "values to hazard(), or use criterion = 'wald' with ",
         "direction = 'forward'.",
         call. = FALSE)
  }
  # A conserved base fit with interval or left rows under "likelihood" lies
  # below the maximum (#778). The refits each carry the same flag, and their
  # own warnings are dropped (`.hzr_refit_capture()`), so the screen says it
  # once here. Under the score criterion the base is also not stationary in
  # its nuisance parameters, so each candidate's score statistic picks up
  # the nuisance score (#754).
  if (isTRUE(fit$fit$conserve_constrained)) {
    warning(warningCondition(paste0(
      if (criterion == "score") {
        paste0("criterion = 'score' is evaluated at the base fit as if it ",
               "were the maximum, but")
      } else {
        "Every fit in this screen is constrained:"
      },
      " this fit is constrained by Conservation of Events (interval- or ",
      "left-censored rows under objective = \"likelihood\") and lies below ",
      "the maximum",
      if (criterion == "score") {
        ", so each candidate's score statistic also carries the base's own non-zero score"
      },
      ". ", .hzr_coe_constrained_alternatives(
        fit$fit$conserve_constrained_left)),
      class = "hzr_coe_constrained"))
  }
  # An AIC entry is the candidate's AIC minus the base's, so a base that
  # stopped short of its maximum credits every candidate with the shortfall:
  # each warm-starts from the base's point and finishes the climb the base
  # did not. Pure noise entered that way, with no warning.
  if (criterion == "aic" && base_unfitted) {
    stop("criterion = 'aic' requires a converged base model with fitted ",
         "coefficients; this fit did not converge, and each candidate's ",
         "delta AIC is measured against its ", .hzr_objective_name(fit),
         ". Supply theta ",
         "starting values to hazard(), or use criterion = 'wald' with ",
         "direction = 'forward'.",
         call. = FALSE)
  }
  # A Wald entry is tested at the candidate's own converged refit, so a
  # forward Wald screen does not read the base's estimates and tolerates a
  # base that stopped short. A removal is tested on the current model's own
  # estimates and variance, which at the first step are the base's.
  if (criterion == "wald" && direction != "forward" && base_unfitted) {
    stop("criterion = 'wald' with direction = '", direction, "' requires a ",
         "converged base model with fitted coefficients; this fit did not ",
         "converge, and a removal is tested on its estimates and variance. ",
         "Supply theta starting values to hazard(), or use ",
         "direction = 'forward'.",
         call. = FALSE)
  }

  # Resolve every user-supplied name ONCE, by lookup, and compare only the
  # results from here on (#437, #442). A name is a column of `data`, else a
  # term label of the model or `scope`; a name that is neither is warned
  # about and ignored, never matched by a guess. The user's own values are
  # kept for the result's `$scope` record.
  scope_given <- scope
  unresolved <- list(force_in = character(), force_out = character(),
                     scope = character())
  scope_labels <- if (inherits(scope, "formula")) {
    .hzr_formula_rhs_terms(scope)
  } else if (is.list(scope)) {
    unlist(lapply(Filter(function(s) inherits(s, "formula"), scope),
                  .hzr_formula_rhs_terms), use.names = FALSE)
  }
  if (is.character(scope) && !identical(fit$spec$dist, "multiphase")) {
    # An offset is refused before it can be resolved: `terms()` gives it no
    # label, so resolution would only warn about it and drop it.
    scope_f <- tryCatch(stats::reformulate(scope), error = function(e) NULL)
    if (!is.null(scope_f)) .hzr_refuse_offset(scope_f, "`scope`")
    resolved_scope <- .hzr_resolve_names(scope, data, arg = "`scope`",
                                         self_label = TRUE)
    scope <- resolved_scope$spelling
    scope_labels <- resolved_scope$id
    unresolved$scope <- resolved_scope$unresolved
  }
  # A column no formula can name is never offered. Say so once, here, for
  # the scopes that would offer it: the default, and a character scope that
  # names it (#449).
  unnameable <- if (is.null(scope)) {
    stored <- .hzr_stored_formula(fit)
    lhs <- if (is.null(stored) || length(stored) < 3L) character() else
      all.vars(stored[[2L]])
    cols <- setdiff(names(data), lhs)
    cols[.hzr_is_label_placeholder(.hzr_column_label(cols))]
  } else if (is.character(scope) && length(scope_labels)) {
    scope[.hzr_is_label_placeholder(scope_labels)]
  }
  if (length(unnameable)) {
    warning("Column(s) ",
            paste(encodeString(unnameable, quote = "\""), collapse = ", "),
            " of `data` cannot be a stepwise candidate: a model formula cannot ",
            "name them. Rename them to offer them.", call. = FALSE)
  }
  known_labels <- unique(c(unlist(.hzr_scope_current_vars(fit),
                                  use.names = FALSE),
                           scope_labels))
  resolved_in  <- .hzr_resolve_names(force_in, data, known_labels,
                                     arg = "`force_in`")
  resolved_out <- .hzr_resolve_names(force_out, data, known_labels,
                                     arg = "`force_out`")
  # A PIN NAMING AN UNNAMEABLE COLUMN IS NOT RESOLVED. `.hzr_column_label()`
  # gives "." and "" the placeholder `<column ".">` because `terms()` cannot
  # label them, and that is not NA -- so `.hzr_resolve_names()` reported such
  # a pin as a hit, it reached `force_in_id`, and nothing warned. The pin was
  # always inert, since no formula can name the column and the placeholder
  # can never equal a term label; what was wrong is that every signal said it
  # had resolved, and #451 publishes the value as `$scope$force_in_resolved`,
  # documented as a column or term label (#463).
  #
  # Handled HERE rather than in `.hzr_resolve_names()` deliberately. The
  # `scope` path at :459 DEPENDS on the placeholder surviving: the
  # `unnameable` block above reads it out of `scope_labels` to say
  # "Column(s) "." of `data` cannot be a stepwise candidate", which is
  # accurate. Making the resolver drop placeholders emptied `scope_labels`,
  # silenced that message, and replaced it with "neither a column of `data`
  # nor a term label" -- FALSE, because it is a column. One warning either
  # way, so a warnings-count check reads clean (stream C, #463 review).
  pin_unnameable <- function(res, x) {
    if (!length(res$id)) return(res)
    ph <- .hzr_is_label_placeholder(res$id)
    if (!any(ph)) return(res)
    # Mirrors `.hzr_resolve_names()`'s return shape: same three elements, in
    # the same order, with `spelling` and `id` filtered by the SAME mask so
    # their index alignment survives.
    #
    # `unresolved` is taken from the user's own `x`, not by appending, so it
    # keeps the order they wrote and any repeat. That is exact because the
    # resolver is a function of the string alone: every copy of a string
    # resolves the same way, so membership picks out precisely the dropped
    # positions. `c(res$unresolved, ...)` put these pins last, and union()
    # or unique() would have dropped a repeated one (#465 review).
    drop <- c(res$unresolved, res$spelling[ph])
    list(spelling = res$spelling[!ph], id = res$id[!ph],
         unresolved = x[x %in% drop])
  }
  warn_unnameable_pin <- function(res, arg) {
    ph <- if (length(res$id)) .hzr_is_label_placeholder(res$id) else logical(0)
    if (!any(ph)) return(invisible(NULL))
    # "Rename the column" only makes sense when the user named a column. The
    # placeholder text itself also reaches here, because `known` in
    # `.hzr_resolve_names()` contains every column's label including the
    # placeholders -- and there is no column called `<column ".">` to rename.
    named_a_column <- res$spelling[ph] %in% names(data)
    advice <- if (all(named_a_column)) {
      paste0(" Rename ", if (sum(ph) == 1L) "that column" else "those columns",
             " to use ", arg, ".")
    } else {
      ""
    }
    warning(arg, " names ",
            paste(encodeString(res$spelling[ph], quote = "\""),
                  collapse = ", "),
            ", which no model formula can name, so ",
            if (sum(ph) == 1L) "it cannot" else "they cannot",
            " be pinned; ",
            if (sum(ph) == 1L) "it is" else "they are", " ignored.",
            advice, call. = FALSE)
    invisible(NULL)
  }
  warn_unnameable_pin(resolved_in,  "`force_in`")
  warn_unnameable_pin(resolved_out, "`force_out`")
  resolved_in  <- pin_unnameable(resolved_in,  as.character(force_in))
  resolved_out <- pin_unnameable(resolved_out, as.character(force_out))

  force_in_id  <- resolved_in$id
  force_out_id <- resolved_out$id
  unresolved$force_in  <- resolved_in$unresolved
  unresolved$force_out <- resolved_out$unresolved
  # A character scope whose every name was unresolved offers nothing; the
  # stop line must say why rather than claim nothing met the threshold.
  scope_emptied <- is.character(scope_given) && length(scope_given) > 0L &&
    length(scope) == 0L

  ts_start <- Sys.time()
  call <- match.call()

  steps     <- list()
  trace_msg <- character()

  emit <- function(msg) {
    trace_msg[[length(trace_msg) + 1L]] <<- msg
    if (isTRUE(trace)) cat(msg, "\n", sep = "")
  }

  # The score criterion is entry-only: it exists to remove the per-candidate
  # refit from the forward step, and the drop path never had one. Following
  # SAS, removal is tested on the current model's Wald p-value.
  drop_criterion <- if (criterion == "score") "wald" else criterion

  # Header line (mirrors design sec.5).
  header <- if (criterion == "aic") {
    sprintf(
      "Stepwise selection (direction = %s, criterion = aic)",
      direction
    )
  } else {
    sprintf(
      "Stepwise selection (direction = %s, criterion = %s, slentry = %.2f, slstay = %.2f)",
      direction, criterion, slentry, slstay
    )
  }
  emit(header)
  # The warning is lost to suppressWarnings() and to a saved object, so
  # the names ignored are also recorded in the trace and on the result.
  for (arg in names(unresolved)) {
    if (length(unresolved[[arg]]) > 0L) {
      emit(sprintf("(unresolved `%s`, ignored: %s)", arg,
                   paste(encodeString(unresolved[[arg]], quote = "\""),
                         collapse = ", ")))
    }
  }
  emit("")

  # Exit counter, per (variable, phase) token: "var" for a single-
  # distribution fit, "var@phase" for a multiphase one, as PROC HAZARD keys
  # its counter by theta slot (setstat.c:15).  A named list rather than a
  # named integer vector -- `lst[[missing]]` returns NULL, whereas
  # `vec[[missing]]` errors with "subscript out of bounds".
  move_counts <- list()
  frozen      <- character()
  # The token the last backward step dropped, barred from the next forward
  # step (swvari.c:159, `lstvar != j`).  Cleared by any later move.
  last_dropped <- character()

  current <- fit
  step_no <- 0L
  # The log-likelihood the next step starts from. A forward step produces a
  # model that CONTAINS the current one, so at the optimum the objective
  # cannot fall. When it does, the refit did not converge -- provable in one
  # comparison, which nothing was doing: the objective was written at every
  # step and read at none.
  prev_objective <- current$fit$objective %||% NA_real_
  # The rows the working model was fitted on. A multiphase refit drops every
  # row where a variable in the model is missing, so entering such a variable
  # shrinks the sample every later step is tested on, and dropping it grows
  # the sample back. Nothing said so (#519); each step now records its row
  # count and warns when the rows changed.
  prev_rows <- .hzr_fit_row_mask(current)
  # One element per model the run passed through, named by step number, "0"
  # for the base: SAS's "Summary of Variables in the Model" for it and, when a
  # forward step was scored against it, the "... not in the Model" table that
  # step read.
  step_tables <- list()
  add_step_table <- function(action, variable, phase) {
    step_tables[[as.character(step_no)]] <<- list(
      step = step_no, action = action, variable = variable, phase = phase,
      in_model = .hzr_step_in_model(current), not_in_model = NULL
    )
  }
  add_step_table("base", NA_character_, NA_character_)
  n_nonmonotone_entries <- 0L
  stopped_by_max_steps <- FALSE
  # Accepted entries and drops: what max_steps limits. step_no also counts
  # the "frozen" rows, which PROC HAZARD's step counter does not
  # (hazrd2.c:86, hazrd4.c:246), so it cannot be the test (#584).
  n_moves <- 0L
  # Candidates whose score statistic could not be computed, summed over
  # steps.  Tracked so a screen that stopped because nothing was
  # computable is distinguishable from one that stopped because nothing
  # was good enough -- the two produce identical empty steps otherwise.
  n_uncomputable_scores <- 0L
  uncomputable_reasons  <- stats::setNames(integer(0), character(0))
  n_wald_fallbacks      <- 0L
  # Variables whose Wald test for entry or removal could not be computed
  # (#389), by "var" / "var@phase" token: an untested removal stays in the
  # model and an untested entry stays out, each as if it had been tested.
  wald_untested_entries  <- character()
  wald_untested_removals <- character()
  # A variable's latest step decides: one untested at step 1 and tested at
  # step 3 was tested.
  wald_tokens <- function(scores, keep) {
    scores <- scores[keep, , drop = FALSE]
    # By resolved identity, which is how a drop names the variable too: an
    # entry spelled `_X1` and a removal of `` `_X1` `` are one variable
    # (#441). A drop's `variable` already is its label.
    paste0(scores$id %||% scores$variable,
           ifelse(is.na(scores$phase), "", paste0("@", scores$phase)))
  }
  update_untested <- function(set, scores, untested) {
    setdiff(union(set, wald_tokens(scores, untested)),
            wald_tokens(scores, !is.na(scores$score)))
  }
  stopped_uncomputable  <- FALSE
  stopped_untestable    <- character()
  # Candidates whose REFIT failed, summed over steps.  The per-candidate
  # warning already fires inside the step, but nothing recorded it on the
  # result, so a screen that could not fit any candidate returned the same
  # empty object as one that fit them all and liked none (#159).  The step
  # functions have returned `refit_failures` since v1; this is the caller
  # finally reading it.
  refit_failures       <- character()
  refit_failure_reasons <- character()
  stopped_refit_failed <- FALSE

  # `crit` is the criterion actually applied to THIS step, which is not always
  # the run's `criterion`: score is entry-only, so its drops are decided by
  # Wald and must be labelled as such.
  record_step <- function(action, out, crit = criterion) {
    step_no <<- step_no + 1L
    warn_sas_aic(current)
    rows <- .hzr_fit_row_mask(current)
    rows_before <- sum(prev_rows)
    # A row of weight 0 adds nothing to the likelihood, so dropping it does
    # not change the sample a test rests on: compare only positive-weight rows.
    # A weight vector that does not line up with the rows compares them all.
    w <- current$data$weights
    counts <- if (length(w) == length(rows)) !(!is.na(w) & w <= 0) else TRUE
    used_before <- prev_rows & counts
    used_after  <- rows & counts
    rows_changed <- !identical(used_after, used_before)
    if (rows_changed) {
      direction_txt <- if (sum(used_after) < sum(used_before)) {
        "later steps are tested on fewer rows than earlier ones"
      } else if (sum(used_after) > sum(used_before)) {
        "later steps are tested on rows that earlier tests did not use"
      } else {
        "later steps are tested on different rows from earlier ones"
      }
      warning(warningCondition(paste0(
        "Stepwise step ", step_no, " (", action, " ", out$variable,
        ") changed the rows the model is fitted on, from ", rows_before,
        " to ", sum(rows), ". A multiphase fit drops every row where a ",
        "variable in the model is missing, so ", direction_txt, ". ",
        "See `$steps$n_rows`."
      ), class = "hzr_stepwise_sample_changed"))
    }
    prev_rows <<- rows
    row <- data.frame(
      step_num  = step_no,
      action    = action,
      variable  = out$variable,
      phase     = out$phase,
      criterion = crit,
      score     = out$score,
      stat      = out$stat,
      stat_type = out$stat_type %||% NA_character_,
      df        = out$df,
      p_value   = out$p_value,
      delta_aic = out$delta_aic,
      logLik    = current$fit$objective   %||% NA_real_,
      delta_logLik = (current$fit$objective %||% NA_real_) - prev_objective,
      aic       = .hzr_aic(current),
      n_coef    = length(current$fit$theta),
      n_rows    = sum(rows),
      stringsAsFactors = FALSE
    )
    prev_objective <<- current$fit$objective %||% NA_real_
    steps[[length(steps) + 1L]] <<- row
    add_step_table(action, out$variable, out$phase)

    score_fmt <- if (criterion == "aic") {
      sprintf("\u0394AIC = %+.2f", out$delta_aic)
    } else {
      sprintf("p = %.3f", out$p_value)
    }
    phase_txt <- if (is.na(out$phase)) {
      ""
    } else if (action == "enter") {
      paste0("  into  ", out$phase)
    } else {
      paste0("  from  ", out$phase)
    }
    emit(sprintf(
      "Step %d: %-6s %s%s   (%s)",
      step_no, toupper(action), out$variable, phase_txt, score_fmt
    ))
    if (rows_changed) {
      emit(sprintf("        (rows fitted changed: %d -> %d)",
                   rows_before, sum(rows)))
    }
  }

  record_freeze <- function(var, phase_hint = NA_character_) {
    step_no <<- step_no + 1L
    row <- data.frame(
      step_num  = step_no,
      action    = "frozen",
      variable  = var,
      phase     = phase_hint,
      criterion = criterion,
      score     = NA_real_,
      stat      = NA_real_,
      stat_type = NA_character_,
      df        = NA_integer_,
      p_value   = NA_real_,
      delta_aic = NA_real_,
      logLik    = current$fit$objective   %||% NA_real_,
      delta_logLik = 0,   # freezing changes no parameter
      aic       = .hzr_aic(current),
      n_coef    = length(current$fit$theta),
      n_rows    = sum(prev_rows),   # nor any row
      stringsAsFactors = FALSE
    )
    steps[[length(steps) + 1L]] <<- row
    add_step_table("frozen", var, phase_hint)
    emit(sprintf(
      "Step %d: FROZEN %s%s   (left it max_move = %s times)",
      step_no, var,
      if (is.na(phase_hint)) "" else paste0("  out of  ", phase_hint),
      format(max_move)
    ))
  }

  # PROC HAZARD's MOVE rule (#584): it counts a variable's deletions, per
  # phase (hazrd4.c:361-362; an addition counts only under NOSTEPWISE,
  # hazrd4.c:376-377), and a variable whose count has reached MOVE can
  # neither leave nor enter (swvarx.c:158-159, swvari.c:160). Counted only
  # on an exit, the count reaches the limit only as the variable leaves, so
  # it is frozen OUT, never in. The freeze is queued and applied at the end
  # of the iteration, after the backward step that caused it (#580).
  move_token <- function(var, phase) {
    if (is.null(phase) || is.na(phase)) var else paste0(var, "@", phase)
  }
  count_exit <- function(var, phase) {
    tok <- move_token(var, phase)
    move_counts[[tok]] <<- (move_counts[[tok]] %||% 0L) + 1L
    if (move_counts[[tok]] >= max_move && !tok %in% c(frozen, pending_freeze)) {
      pending_freeze <<- c(pending_freeze, tok)
      pending_phase  <<- c(pending_phase, phase %||% NA_character_)
      pending_var    <<- c(pending_var, var)
    }
  }
  apply_freezes <- function() {
    for (i in seq_along(pending_freeze)) {
      frozen <<- c(frozen, pending_freeze[[i]])
      record_freeze(pending_var[[i]], pending_phase[[i]])
    }
    pending_freeze <<- character()
    pending_phase  <<- character()
    pending_var    <<- character()
  }
  pending_freeze <- character()
  pending_phase  <- character()
  pending_var    <- character()
  # Forward candidates whose refit may not be a maximum (#531, #606). The
  # rule is for single-distribution fits only (multiphase: #589), so a
  # multiphase screen records NA, not an empty "none found".
  false_max_candidates <- if (identical(fit$spec$dist, "multiphase")) {
    NA_character_
  } else {
    character()
  }

  # Main loop
  repeat {
    if (n_moves >= max_steps) {
      warning("Stepwise selection hit max_steps = ", max_steps,
              "; stopping early.", call. = FALSE)
      stopped_by_max_steps <- TRUE
      break
    }

    add_happened  <- FALSE
    drop_happened <- FALSE
    # Per-ITERATION, not per-run: what stopped the screen is what the last
    # iteration did, and a failure three steps back is not why it ended.
    iter_refit_failures <- character()
    iter_refit_reasons  <- character()
    # Which half of this iteration had candidates and could test none:
    # "entry", "removal" or both.  Decided per iteration, so a two-way
    # screen that recovers at a later iteration is not reported as stopped.
    iter_untestable     <- character()

    # Frozen and just-dropped variables are kept out by token, so a
    # multiphase variable is kept out of the one phase it left. Neither is
    # in the model, so neither needs protecting from a drop.
    effective_force_out <- unique(c(force_out_id, frozen, last_dropped))
    effective_force_in  <- force_in_id

    if (direction %in% c("forward", "both")) {
      fwd <- withCallingHandlers(
        do.call(.hzr_stepwise_forward_step, c(list(
          current   = current,
          scope     = scope,
          data      = data,
          criterion = criterion,
          slentry   = slentry,
          force_out = effective_force_out
        ), extra_args)),
        # The warning itself goes on to the caller; this only keeps a record
        # that suppressWarnings() and a saved result cannot lose (#606).
        hzr_possible_false_maximum = function(w) {
          if (!is.null(w$token) && !identical(false_max_candidates, NA_character_)) {
            false_max_candidates <<- unique(c(false_max_candidates, w$token))
          }
        }
      )

      # Scored against the model of the latest table, before any entry.
      step_tables[[length(step_tables)]]$not_in_model <-
        .hzr_step_not_in_model(fwd$all_scores)
      n_uncomputable_scores <- n_uncomputable_scores +
        (fwd$n_uncomputable %||% 0L)
      n_wald_fallbacks <- n_wald_fallbacks + (fwd$n_wald_fallbacks %||% 0L)
      uncomputable_reasons <- .hzr_merge_reasons(
        uncomputable_reasons, fwd$uncomputable_reasons
      )
      if (identical(fwd$stop_reason, "scores_uncomputable")) {
        iter_untestable <- c(iter_untestable, "entry")
      }
      if (criterion == "wald" && nrow(fwd$all_scores) > 0L) {
        # A failed refit is reported as a refit failure, not as untested.
        # Its row is found by the spelling the failure token carries, and
        # removed by identity, as the other tokens are keyed (#441).
        sc <- fwd$all_scores
        failed <- paste0(sc$variable, ifelse(is.na(sc$phase), "",
                                             paste0("@", sc$phase))) %in%
          (fwd$refit_failures %||% character())
        # A refit that ended below its base is reported by its own reason
        # and warning, not as an entry left untested for want of a variance
        # (#538). Removed as a failed refit is, so this step's outcome also
        # clears a variance failure recorded at an earlier step: the latest
        # step decides.
        below <- (sc$reason %||% rep(NA_character_, nrow(sc))) %in%
          "loglik_below_base"
        wald_untested_entries <- setdiff(update_untested(
          wald_untested_entries, sc, is.na(sc$score)
        ), wald_tokens(sc, failed | below))
      }
      iter_refit_failures <- c(iter_refit_failures,
                               fwd$refit_failures %||% character())
      iter_refit_reasons <- c(iter_refit_reasons,
                              fwd$refit_failure_reasons %||% character())

      if (fwd$accepted) {
        # Nested models: the entered model contains the current one, so at the
        # optimum objective_new >= objective_old. A violation is not a
        # statistical result, it is proof the refit failed -- and every later
        # step is then scored against a model that is not at its own optimum.
        # The tolerance keeps optimizer noise from firing this; the cases that
        # matter are whole log-likelihood units, not 1e-10.
        entered_objective <- fwd$fit$fit$objective %||% NA_real_
        obj_tol <- 1e-8 * max(1, abs(prev_objective))
        if (is.finite(entered_objective) && is.finite(prev_objective) &&
              entered_objective < prev_objective - obj_tol) {
          n_nonmonotone_entries <- n_nonmonotone_entries + 1L
          # Named from both models: under objective = "sas" with interval
          # rows neither value is a log-likelihood (#563).
          obj_name <- .hzr_objective_name(current, fwd$fit)
          warning("Stepwise forward step ", step_no + 1L, " entered ",
                  fwd$variable,
                  if (!is.na(fwd$phase)) paste0(" (", fwd$phase, ")") else "",
                  " and the ", obj_name, " FELL, ", format(prev_objective),
                  " -> ", format(entered_objective), " (",
                  format(entered_objective - prev_objective), "). The entered ",
                  "model contains the current one, so this cannot happen at ",
                  "the optimum: the refit did not converge, and every later ",
                  "step is scored against a model that is not at its optimum. ",
                  "See `$steps$delta_logLik`",
                  if (obj_name != "log-likelihood") {
                    ", which holds the change in the SAS objective"
                  }, ".", call. = FALSE)
        }
        current <- fwd$fit
        # Recorded under the model's term label, as a drop is, so one
        # variable has one name in `$steps` whatever the scope wrote (#449).
        record_step("enter", utils::modifyList(fwd, list(variable = fwd$id)))
        # Entries are not counted (#584). Any move lifts the bar on the
        # variable dropped before it.
        last_dropped <- character()
        n_moves <- n_moves + 1L
        add_happened <- TRUE
      }
    }

    if (direction %in% c("backward", "both")) {
      bwd <- do.call(.hzr_stepwise_backward_step, c(list(
        current   = current,
        data      = data,
        criterion = drop_criterion,
        slstay    = slstay,
        force_in  = effective_force_in
      ), extra_args))

      # A removal whose Wald p-value is NA was not tested, and it stays in
      # the model as if it met `slstay` (#389).  Counted with the forward
      # step's unscored entries.
      n_uncomputable_scores <- n_uncomputable_scores +
        (bwd$n_uncomputable %||% 0L)
      uncomputable_reasons <- .hzr_merge_reasons(
        uncomputable_reasons, bwd$uncomputable_reasons
      )
      if (nrow(bwd$all_scores) > 0L) {
        wald_untested_removals <- update_untested(
          wald_untested_removals, bwd$all_scores,
          !bwd$all_scores$force_in & is.na(bwd$all_scores$score)
        )
      }
      if (identical(bwd$stop_reason, "scores_uncomputable")) {
        iter_untestable <- c(iter_untestable, "removal")
      }
      iter_refit_failures <- c(iter_refit_failures,
                               bwd$refit_failures %||% character())
      iter_refit_reasons <- c(iter_refit_reasons,
                              bwd$refit_failure_reasons %||% character())

      if (bwd$accepted) {
        current <- bwd$fit
        record_step("drop", bwd, crit = drop_criterion)
        # Counted by the term label, which is what an entry's id is (#449).
        count_exit(bwd$variable, bwd$phase)
        last_dropped <- move_token(bwd$variable, bwd$phase)
        n_moves <- n_moves + 1L
        drop_happened <- TRUE
      }
    }
    apply_freezes()

    refit_failures <- c(refit_failures, iter_refit_failures)
    refit_failure_reasons <- c(refit_failure_reasons, iter_refit_reasons)

    if (!add_happened && !drop_happened) {
      step_txt <- sprintf("%d step%s", step_no,
                          if (step_no == 1L) "" else "s")
      # "no further action" is a claim that candidates were tested and none
      # was good enough.  Say that only when it is true.
      if (length(iter_untestable) > 0L) {
        stopped_uncomputable <- TRUE
        stopped_untestable   <- iter_untestable
      }
      if (length(iter_refit_failures) > 0L) {
        stopped_refit_failed <- TRUE
        emit(sprintf(
          paste0("(stopped after %s: %d candidate move%s could not be ",
                 "completed -- a refit FAILED, or the move was REFUSED as ",
                 "changing nothing -- %s)"),
          step_txt, length(iter_refit_failures),
          if (length(iter_refit_failures) == 1L) "" else "s",
          paste(iter_refit_failures, collapse = ", ")
        ))
      } else if (length(iter_untestable) > 0L) {
        # Name the half: in a two-way screen the other half may have tested
        # its candidates and rejected them.
        emit(sprintf(
          paste0("(stopped after %s: no candidate score could be COMPUTED ",
                 "for %s -- none was tested)"),
          step_txt, paste(iter_untestable, collapse = " or ")
        ))
      } else if (scope_emptied && step_no == 0L) {
        emit(sprintf(
          paste0("(stopped after %s: the character `scope` resolved to ",
                 "no candidate -- every name in it was unresolved)"),
          step_txt
        ))
      } else {
        emit(sprintf("(no further action after %s)", step_txt))
      }
      break
    }
  }

  elapsed <- difftime(Sys.time(), ts_start, units = "secs")

  emit("")
  emit(sprintf(if (.hzr_objective_not_loglik(current)) {
                 # Not a log-likelihood under objective = "sas" with
                 # interval-censored rows (#544, #556).
                 paste0("Final model: %d covariate%s, SAS objective = %.2f, ",
                        "AIC from it = %.2f (objective = \"sas\"; not a ",
                        "log-likelihood)")
               } else {
                 "Final model: %d covariate%s, logLik = %.2f, AIC = %.2f"
               },
               max(0L, length(current$fit$theta) -
                     .hzr_stepwise_shape_count(current)),
               if (length(current$fit$theta) -
                     .hzr_stepwise_shape_count(current) == 1L) "" else "s",
               current$fit$objective %||% NA_real_,
               .hzr_aic(current)))

  steps_df <- if (length(steps) == 0L) {
    data.frame(
      step_num = integer(), action = character(),
      variable = character(), phase = character(),
      criterion = character(), score = numeric(),
      stat = numeric(), stat_type = character(), df = integer(),
      p_value = numeric(), delta_aic = numeric(),
      logLik = numeric(), delta_logLik = numeric(),
      aic = numeric(), n_coef = integer(), n_rows = integer(),
      stringsAsFactors = FALSE
    )
  } else {
    do.call(rbind, steps)
  }

  result <- current
  result$steps      <- steps_df
  result$step_tables <- step_tables
  result$scope      <- list(
    candidates = scope_given,
    force_in   = force_in,
    force_out  = force_out,
    # The RESOLVED identities, recorded beside the names as given, so a pin
    # that resolved to nothing is visible as absent here rather than only in
    # `$scope$unresolved` (#451). These are the resolved names ONLY: the
    # internal effective set also carries `frozen`, which `$scope$frozen`
    # already records, and merging the two would list variables the caller
    # never named.
    force_in_resolved  = force_in_id,
    force_out_resolved = force_out_id,
    frozen     = frozen,
    unresolved = unresolved
  )
  result$criteria   <- list(
    direction = direction,
    criterion = criterion,
    slentry   = slentry,
    slstay    = slstay,
    max_steps = max_steps,
    max_move  = max_move,
    hit_max_steps = stopped_by_max_steps,
    n_uncomputable_scores = n_uncomputable_scores,
    uncomputable_reasons  = uncomputable_reasons,
    n_wald_fallbacks      = n_wald_fallbacks,
    stopped_uncomputable  = stopped_uncomputable,
    wald_untested_removals = wald_untested_removals,
    wald_untested_entries  = wald_untested_entries,
    n_refit_failures      = length(refit_failures),
    refit_failures        = refit_failures,
    refit_failure_reasons = refit_failure_reasons,
    stopped_refit_failed  = stopped_refit_failed,
    n_nonmonotone_entries = n_nonmonotone_entries,
    possible_false_max_candidates = false_max_candidates
  )

  # Both codes mean "no criterion tested this candidate". Keying the warning
  # below on information_indefinite alone would go silent the moment the
  # rescue's own failure was labelled separately -- quieter, for a case that
  # needs to be louder.
  # Every reason the score criterion refits for is one of these: a row still
  # carrying it was refitted and the refit failed. The set is read from
  # .hzr_score_fallback_reasons, not written out, so a reason added there
  # cannot leave its failed rescue unreported here (#570).
  untested_codes <- c(.hzr_score_fallback_reasons, "fallback_no_variance")
  n_indefinite <- sum(unname(uncomputable_reasons[untested_codes]),
                      na.rm = TRUE)


  if (stopped_uncomputable) {
    warning("Stepwise selection stopped because no remaining candidate ",
            "could be tested for ", paste(stopped_untestable, collapse = " or "),
            ": each was declined before a test, its refit failed, or its ",
            "test statistic could not be computed (",
            n_uncomputable_scores, " candidate test(s) were not completed ",
            "across the run, counted once at each step that tried one; the ",
            "causes listed are counted over the whole run). ",
            "This is not the same as no candidate meeting `slentry` ",
            "or `slstay`: the screen stopped without being able to test them.",
            .hzr_format_reasons(uncomputable_reasons,
                                .hzr_objective_name(fit, current)),
            call. = FALSE)
  } else if (n_indefinite > 0L) {
    # The run finished normally, so the branch above stays quiet -- but a
    # candidate the score test could not evaluate at beta = 0 is usually one
    # with a LARGE effect, and it was passed over in favour of candidates that
    # could be scored.  A completed run is where that is least visible and
    # most misleading, so it warns on its own.
    warning("Stepwise selection completed, but ", n_indefinite,
            " candidate test(s), counted once at each step that tried one, ",
            "were done by NEITHER criterion. The score ",
            "statistic could not be computed for them, and under ",
            "`criterion = \"score\"` they are then refit and Wald-tested ",
            "automatically -- so reaching this means that rescue did not ",
            "produce a test either: it errored or did not converge (the ",
            "candidate keeps the score's reason, such as ",
            "`information_indefinite` or `nuisance_singular`, and is listed ",
            "in `$criteria$refit_failures`), or it converged but yielded no ",
            "usable variance to test with (`fallback_no_variance`, which ",
            "leaves `refit_failures` empty). Under ",
            "`information_indefinite` or `coefficient_diverging` such ",
            "candidates are often STRONG, since a large effect is what drives ",
            "them, so the selected set may omit them. Under ",
            "`nuisance_singular` the score failed at the current model, so ",
            "it says nothing about the candidate's strength, though the ",
            "failed refit may still be the candidate's own (a collinear or ",
            "duplicate column is refitted at such a step too). Re-running ",
            "with `criterion = \"wald\"` runs the same refit and fails the ",
            "same way. See `$criteria$uncomputable_reasons` for which ",
            "mechanism applied.", call. = FALSE)
  }
  # Each of these variables was decided with no test at all, which reads
  # exactly like a test it failed (#389).  A half the stop warning above
  # already reports is left out here.
  warn_removals <- if ("removal" %in% stopped_untestable) character() else
    wald_untested_removals
  warn_entries <- if ("entry" %in% stopped_untestable) character() else
    wald_untested_entries
  if (length(c(warn_removals, warn_entries)) > 0L) {
    warning("Stepwise selection decided ",
            length(c(warn_removals, warn_entries)),
            " variable(s) without a Wald test",
            if (length(warn_removals)) {
              paste0("; kept in the model with its removal untested: ",
                     paste(warn_removals, collapse = ", "))
            },
            if (length(warn_entries)) {
              paste0("; left out with its entry untested: ",
                     paste(warn_entries, collapse = ", "))
            },
            ". Cause: ", .hzr_score_reason_text("wald_no_variance"),
            ". See `$criteria$uncomputable_reasons`.", call. = FALSE)
  }
  # A completed run keeps the tally but says nothing about it, and a collision
  # is a naming mistake the user can fix, not a property of the data. The
  # stopped_uncomputable warning above already spells the reason out.
  n_duplicate <- sum(uncomputable_reasons[names(uncomputable_reasons) ==
                                            "duplicate_column"])
  if (!stopped_uncomputable && n_duplicate > 0L) {
    warning("Stepwise selection declined ", n_duplicate, " candidate ",
            "score(s), counted once at each step, without testing them: ",
            .hzr_score_reason_text("duplicate_column"), ". See ",
            "`$criteria$uncomputable_reasons`.", call. = FALSE)
  }
  # A candidate with NA was passed over untested, often in favour of a weaker
  # one, and a completed run said nothing (#686).
  n_missing <- sum(uncomputable_reasons[names(uncomputable_reasons) ==
                                          "missing_values"])
  if (!stopped_uncomputable && n_missing > 0L) {
    warning("Stepwise selection declined ", n_missing, " candidate ",
            "score(s), counted once at each step, without testing them: ",
            .hzr_score_reason_text("missing_values"), ". See ",
            "`$criteria$uncomputable_reasons`.", call. = FALSE)
  }
  # A refused AIC entry reads like a candidate that did not lower the AIC, and
  # it is not one: it was never compared (#488).
  n_rows_differ <- sum(uncomputable_reasons[names(uncomputable_reasons) ==
                                              "rows_differ"])
  if (!stopped_uncomputable && n_rows_differ > 0L) {
    warning("Stepwise selection declined ", n_rows_differ, " candidate ",
            "entr", if (n_rows_differ == 1L) "y" else "ies", ", counted ",
            "once at each step, without testing them: ",
            .hzr_score_reason_text("rows_differ", .hzr_objective_name(fit, current)),
            ". See ",
            "`$criteria$uncomputable_reasons`.", call. = FALSE)
  }
  # A refit that ended below its base was rejected on a dAIC it never earned:
  # the same silent "tested and missed" as a refused entry (#490).
  n_below_base <- sum(uncomputable_reasons[names(uncomputable_reasons) ==
                                             "loglik_below_base"])
  if (!stopped_uncomputable && n_below_base > 0L) {
    warning("Stepwise selection declined ", n_below_base, " candidate ",
            "entr", if (n_below_base == 1L) "y" else "ies", ", counted ",
            "once at each step, without testing them: ",
            .hzr_score_reason_text("loglik_below_base",
                                   .hzr_objective_name(fit, current)),
            ". See `$criteria$uncomputable_reasons`.", call. = FALSE)
  }
  if (stopped_refit_failed) {
    warning("Stepwise selection stopped after ", nrow(steps_df),
            " accepted step(s), and the iteration it stopped on had ",
            "candidate refit failure(s) (", length(refit_failures),
            " across the run: ",
            paste(unique(refit_failures), collapse = ", "),
            "). A candidate whose refit FAILED was never tested, so stopping ",
            "here is NOT evidence that nothing met the entry or retention ",
            "rule; a move that was REFUSED was tested and would not have ",
            "changed the model. See `$criteria$refit_failure_reasons` for ",
            "which each one was.", call. = FALSE)
  }
  result$trace_msg  <- trace_msg
  result$elapsed    <- elapsed
  result$final_call <- call

  class(result) <- unique(c("hzr_stepwise", class(result)))
  result
}

#' "Summary of Variables in the Model" for one stepwise state
#'
#' The fit's estimated parameters with their standard errors, z and p, from
#' `summary.hazard()`. Parameters held fixed are left out, as SAS leaves out
#' fixed shapes.
#'
#' @return Data frame with `phase` (`NA` outside a multiphase model),
#'   `parameter`, `estimate`, `std_error`, `z_stat` and `p_value`.
#' @keywords internal
#' @noRd
.hzr_step_in_model <- function(fit) {
  tab <- summary(fit)$coefficients
  if (is.null(tab)) return(NULL)
  th <- names(fit$fit$theta)
  fixed <- fit$fit$fixed_mask
  if (!is.null(th) && length(fixed) == length(th)) {
    tab <- tab[!rownames(tab) %in% th[fixed %in% TRUE], , drop = FALSE]
  }
  par <- rownames(tab)
  phase <- rep(NA_character_, length(par))
  if (identical(fit$spec$dist, "multiphase")) {
    prefix <- sub("\\..*$", "", par)
    phase <- ifelse(prefix %in% names(fit$spec$phases), prefix, NA_character_)
  }
  data.frame(phase = phase, parameter = par, tab, row.names = NULL,
             check.names = FALSE, stringsAsFactors = FALSE)
}

#' "Summary of Variables not in the Model" from a forward step's scores
#'
#' @param all_scores A forward step's `$all_scores`.
#' @return Its rows, in candidate order, with the columns a reader needs
#'   first; `NULL` when the step had no candidate.
#' @keywords internal
#' @noRd
.hzr_step_not_in_model <- function(all_scores) {
  # A step with no candidate leaves a zero-row table, not NULL: it was
  # scored, against nothing.
  if (is.null(all_scores)) return(NULL)
  keep <- c("phase", "variable", "estimate", "std_error", "z_stat",
            "p_value", "stat", "stat_type", "df", "delta_aic", "reason",
            "fallback")
  out <- all_scores[, intersect(keep, names(all_scores)), drop = FALSE]
  rownames(out) <- NULL
  out
}


#' Drop the fit's time-0 rows from `data` when it is provably the fit's frame
#'
#' Shared by [hzr_stepwise()] and [hzr_score_candidates()], which both read
#' candidates from `data` by position.
#'
#' @return `data`, without the fit's time-0 rows when it is the fit's frame.
#' @keywords internal
#' @noRd
.hzr_align_time_zero <- function(fit, data) {
  # hazard() drops rows at time 0 before fitting (#374). The data frame a
  # caller passes here is usually the one given to hazard(), so it still has
  # them; drop the same rows, by position, only when it provably IS that
  # frame: the rows left must equal the fit's stored frame AND the rows
  # dropped must equal the ones it dropped. Any other frame is left alone,
  # and the alignment checks downstream report it. Only the fit's own
  # columns are compared, and all must be present: a candidate derived after
  # the fit is an extra column, not a different frame (#487).
  dropped <- fit$data$dropped_time_zero_rows
  # By position, since a column named "" cannot be selected by name (#470).
  kept_cols <- match(names(fit$data$frame), names(data))
  if (length(dropped) && is.data.frame(fit$data$frame) &&
      is.data.frame(fit$data$dropped_time_zero_frame) &&
      !anyNA(kept_cols) &&
      nrow(data) == length(fit$data$time) + length(dropped)) {
    same <- isTRUE(all.equal(data[-dropped, kept_cols, drop = FALSE],
                             fit$data$frame, check.attributes = FALSE)) &&
      isTRUE(all.equal(data[dropped, kept_cols, drop = FALSE],
                       fit$data$dropped_time_zero_frame,
                       check.attributes = FALSE))
    if (same) data <- data[-dropped, , drop = FALSE]
  }
  # A frame with exactly the fit's rows plus the ones it dropped, that could
  # not be confirmed as the fit's (a vector-interface fit stores no frame, or
  # the dropped rows differ), is most likely the data before the drop. What
  # follows fails on a row count -- every refit of a vector-interface fit,
  # once per candidate, or the row-order check of a formula fit -- and says
  # only that (#484). Name the drop once, here.
  if (length(dropped) &&
      nrow(data) == length(fit$data$time) + length(dropped)) {
    warning("`data` has ", nrow(data), " rows: the fit's ",
            length(fit$data$time), " plus the ", length(dropped),
            " it dropped at time 0 (rows ",
            paste(utils::head(dropped, 10L), collapse = ", "),
            if (length(dropped) > 10L) ", ..." else "", " of the data it ",
            "was given). It could not be confirmed to be the fit's data, so ",
            "those rows were not dropped from it, and candidate refits will ",
            "not line up. Drop them from `data` first.", call. = FALSE)
  }
  data
}


# Every candidate refit runs under the base fit's `control`, as every step of
# a SAS SELECTION runs under one PROC HAZARD's options (#688). Without it, a
# base fit run with conserve = FALSE or a raised maxit was stepped, and its
# selected model fitted, at hazard()'s defaults. A `control` given to
# hzr_stepwise() overrides the base entry by entry. Only the names a fit
# reads are taken: spec$control also records the state the fit applied
# (conserve_applied), which a refit would warn it does not read, and
# shape_param_count, which the refit counts for itself (#489).
.hzr_inherit_control <- function(extra_args, fit) {
  base <- fit$spec$control
  base <- base[intersect(names(base), c(.hzr_control_names$all,
                                        .hzr_control_names$multiphase))]
  # A candidate can drop rows (a phase covariate missing on them), and CoE's
  # default follows the rows (#778): pin the base fit's resolved choice so
  # every candidate is the same estimator as the model it is compared with.
  pin <- .hzr_pin_conserve(fit)
  if (!is.null(pin)) base$conserve <- pin
  if (!length(base)) return(extra_args)
  # The given list is validated before the merge: modifyList() would drop an
  # unnamed element unwarned, and read `maxit = NULL` as "remove the base's
  # maxit" where hazard() refuses it. Validation is idempotent, so the
  # merged list draws no second warning.
  given <- if (is.list(extra_args$control)) {
    .hzr_validate_control(extra_args$control, fit$spec$dist)
  } else {
    list()
  }
  extra_args$control <- utils::modifyList(base, given)
  extra_args
}

# Validate a forwarded `control` ONCE, here, and forward what survives (#410).
# Since #376 an element the fit does not read draws a warning from hazard(),
# and both entry points hand `control` to every candidate refit: one warning
# became six in a three-step screen, and three in a select-mode bootstrap,
# one per candidate refit of the up-front screen (the replicate screens run
# muffled, so that count did not grow with n_boot). The result never
# changed; the harm is that past 50 warnings R prints only "There were 50 or
# more warnings", so the repeats can bury the ill-conditioned-Hessian and
# gradient-test warnings that say a fit is not trustworthy.
# .hzr_validate_control() warns and RETURNS the cleaned list, and it is
# idempotent, so passing that on leaves the refits nothing to warn about.
.hzr_validate_control_once <- function(extra_args, fit) {
  if (!"control" %in% names(extra_args)) return(extra_args)
  extra_args$control <- .hzr_validate_control(extra_args$control,
                                              fit$spec$dist)
  extra_args
}

# Check the `...` of hzr_stepwise() / hzr_bootstrap() against what a
# candidate refit may take from it, and return it with abbreviations spelled
# out (#386). Both forward `...` to every refit, and hazard()'s own `...` is
# legacy pass-through that stores any name unread, so a misspelled `slentyr`
# for `slentry` was silently dropped and the screen ran at the default.
# Only `control`, and an `objective` equal to the base fit's, may pass. Every
# other hazard() argument describes the model the candidates are compared
# with, so the refit takes it from the base fit: a forwarded one was ignored
# (time_lower on a formula refit), collided with the refit's own (dist,
# failing every candidate), or changed the estimand of the candidates alone
# (weights, time_windows), so score and AIC differences compared two models
# fitted to different likelihoods. An abbreviation R would match to `control`
# or `objective` is kept, since hazard() used to apply it by partial
# matching. `extra` names the caller consumes itself (hzr_bootstrap()'s
# `trace`).
.hzr_check_forwarded_dots <- function(dots, caller, own, fit,
                                      extra = character()) {
  if (!length(dots)) return(dots)
  nms <- names(dots) %||% rep("", length(dots))
  if (any(!nzchar(nms))) {
    stop(caller, "(): `...` holds an unnamed argument. Everything in `...` ",
         "is forwarded by name to the hazard() refits, so name it.",
         call. = FALSE)
  }
  forwardable <- c("control", "objective")
  hz <- setdiff(names(formals(hazard)), "...")
  tick <- function(x) paste0("`", x, "`", collapse = ", ")
  full <- nms
  unknown <- from_base <- character()
  candidates <- c(extra, hz)
  for (i in seq_along(nms)) {
    m <- pmatch(nms[i], candidates)
    if (is.na(m)) {
      prefixed <- candidates[startsWith(candidates, nms[i])]
      if (length(prefixed) > 1L) {
        stop(caller, "(): `", nms[i], "` abbreviates more than one ",
             "argument it could be passed to (", tick(prefixed), "). ",
             "Spell it out.", call. = FALSE)
      }
      unknown <- c(unknown, nms[i])
    } else if (candidates[m] %in% extra) {
      full[i] <- candidates[m]
    } else if (candidates[m] %in% forwardable) {
      full[i] <- candidates[m]
    } else {
      from_base <- c(from_base, nms[i])
    }
  }
  if (length(unknown)) {
    known <- unique(c(setdiff(own, "..."), forwardable, extra))
    hint <- vapply(unknown, function(nm) {
      dist <- utils::adist(nm, known)[1L, ]
      if (min(dist) > 2L) return("")
      paste0(" Did you mean `", known[which.min(dist)], "`",
             if (length(unknown) > 1L) paste0(" for `", nm, "`") else "", "?")
    }, character(1))
    stop(caller, "(): ", tick(unknown),
         if (length(unknown) > 1L) " are not arguments" else
           " is not an argument",
         " of ", caller, "() or of hazard(). Everything in `...` is forwarded ",
         "to the hazard() refits, and hazard() stores a name it does not ",
         "declare without reading it, so it would have had no effect.",
         paste(hint, collapse = ""), call. = FALSE)
  }
  if (length(from_base)) {
    stop(caller, "(): ", tick(from_base), " cannot be passed through ",
         "`...`. Every candidate refit sets these itself, from the base ",
         "model and `data`, so that each candidate is compared with the ",
         "model it would extend. ",
         "Of hazard()'s arguments, `...` forwards only `control` and an ",
         "`objective` equal to the base fit's. To change anything else, refit ",
         "the base model and screen from that.", call. = FALSE)
  }
  if (anyDuplicated(full)) {
    dup <- unique(full[duplicated(full)])
    stop(caller, "(): ", tick(dup), " is given more than once in `...`, ",
         "counting abbreviations.", call. = FALSE)
  }
  names(dots) <- full
  if ("control" %in% full && !is.list(dots$control)) {
    stop(caller, "(): `control` must be a list, as hazard() requires; ",
         "every candidate refit would have failed on it.", call. = FALSE)
  }
  # A refit may not change the estimand; refuse here rather than once per
  # candidate, where hzr_bootstrap() would tally it as a failed replicate.
  # match.arg() first, as hazard() does, so "lik" is "likelihood".
  if ("objective" %in% full) {
    fit_objective <- .hzr_fit_objective(fit)
    objective <- tryCatch(
      match.arg(dots$objective, eval(formals(hazard)$objective)),
      error = function(e) dots$objective
    )
    if (!identical(objective, fit_objective)) {
      stop(caller, "(): `objective = ", deparse1(dots$objective),
           "` differs from the base fit's objective = \"", fit_objective,
           "\", and a candidate refit cannot change the estimand. Refit the ",
           "base model under that objective and screen from there.",
           call. = FALSE)
    }
    dots$objective <- objective
  }
  dots
}


#' @rdname hzr_stepwise
#' @param x An `hzr_stepwise` object.
#' @return `print.hzr_stepwise` returns `x` invisibly.
#' @export
print.hzr_stepwise <- function(x, ...) {
  cat(paste(x$trace_msg, collapse = "\n"), "\n", sep = "")
  invisible(x)
}


#' @rdname hzr_stepwise
#' @param object An `hzr_stepwise` object.
#' @return `summary.hzr_stepwise` returns a `summary.hzr_stepwise` object
#'   (extends `summary.hazard`) with `$stepwise_steps` and `$stepwise_trace`
#'   appended.
#' @export
summary.hzr_stepwise <- function(object, ...) {
  # Strip the stepwise class so NextMethod dispatches cleanly to
  # summary.hazard.
  class(object) <- setdiff(class(object), "hzr_stepwise")
  out <- NextMethod()
  out$stepwise_steps <- object$steps
  out$stepwise_trace <- object$trace_msg
  class(out) <- unique(c("summary.hzr_stepwise", class(out)))
  out
}


#' @rdname hzr_stepwise
#' @return `print.summary.hzr_stepwise` returns `x` invisibly.
#' @export
print.summary.hzr_stepwise <- function(x, ...) {
  if (!is.null(x$stepwise_trace)) {
    cat(paste(x$stepwise_trace, collapse = "\n"), "\n\n", sep = "")
  }
  class(x) <- setdiff(class(x), "summary.hzr_stepwise")
  NextMethod()
}


#' @rdname hzr_stepwise
#' @return `as.data.frame.hzr_stepwise` returns the `$steps` data frame.
#' @export
as.data.frame.hzr_stepwise <- function(x, ...) {
  x$steps
}


#' Extract the captured console trace from an `hzr_stepwise` fit
#'
#' Every run of [hzr_stepwise()] records the header, per-step lines,
#' and final summary regardless of the `trace` flag.  This accessor
#' returns the full character vector for display or logging.
#'
#' @param fit An `hzr_stepwise` object.
#' @return Character vector, one element per console line.
#' @seealso [hzr_stepwise()], which produces the object this accessor reads.
#' @examples
#' data(avc)
#' avc <- na.omit(avc)
#' base <- hazard(survival::Surv(int_dead, dead) ~ age,
#'                data = avc, dist = "weibull", fit = TRUE,
#'                theta = c(mu = 0.01, nu = 0.5, 0))
#' \donttest{
#' sw <- hzr_stepwise(base, scope = ~ age + mal,
#'                    data = avc, direction = "forward")
#' cat(stepwise_trace(sw), sep = "\n")
#' }
#' @export
stepwise_trace <- function(fit) {
  if (!inherits(fit, "hzr_stepwise")) {
    stop("`fit` must be an `hzr_stepwise` object.", call. = FALSE)
  }
  fit$trace_msg
}


# Local shape-count helper that tolerates multiphase as well as single
# distributions (the shared `.hzr_shape_parameter_count` in
# parity-helpers only handles the latter).
.hzr_stepwise_shape_count <- function(fit) {
  if (fit$spec$dist == "multiphase") {
    # For multiphase, "coefficient count" is sum of betas across phases
    # -- i.e. theta length minus all non-beta slots.  Easiest path:
    # count columns in x_list.
    x_list <- fit$fit$x_list
    if (is.null(x_list)) return(length(fit$fit$theta))
    total_betas <- sum(vapply(x_list, function(m) {
      if (is.null(m)) 0L else ncol(m)
    }, integer(1L)))
    length(fit$fit$theta) - total_betas
  } else {
    # Without control$shape_param_count, which the likelihood ignores (#489).
    .hzr_shape_parameter_count(fit$spec$dist)
  }
}


#' The base fit's Conservation of Events choice, for a refit to keep
#'
#' Since #778 CoE's default follows the data: off under
#' `objective = "likelihood"` when an interval- or left-censored row carries
#' weight. A refit on other rows, a bootstrap resample or a stepwise
#' candidate that drops rows, can resolve it the other way and so fit a
#' different estimator from the one it is compared with. When the request
#' was left to the default this returns what the fit applied, where a refit
#' could disagree: `FALSE` for the #778 default, and `TRUE` for a fit saved
#' before #778 that conserved interval or left rows under "likelihood".
#' `NULL` otherwise: the user chose, or a refit resolves the default the
#' same way by itself.
#' @param fit A `hazard` object.
#' @return `TRUE`, `FALSE` or `NULL`.
#' @noRd
.hzr_pin_conserve <- function(fit) {
  control <- fit$spec$control
  if (!identical(fit$spec$dist, "multiphase") || !is.list(control) ||
        !is.null(control$conserve)) {
    return(NULL)
  }
  if (identical(control$conserve_disabled_reason, "interval_likelihood")) {
    return(FALSE)
  }
  status <- fit$data$status
  w <- fit$data$weights
  if (is.null(w)) w <- rep(1, length(status))
  bounded <- any(status %in% c(-1, 2) & w > 0)
  likelihood <- identical(fit$spec$objective %||% "likelihood", "likelihood")
  if (isTRUE(control$conserve_applied) && bounded && likelihood) {
    return(TRUE)
  }
  NULL
}


# PROC HAZARD's SLSTAY default: 0.2 for a forward stepwise screen, 0.05 for a
# backward one (stmtprc.c:143-149). SLENTRY is 0.3 either way.
.hzr_slstay_default <- function(direction) {
  if (identical(direction, "backward")) 0.05 else 0.20
}
