# TemporalHazard

CRAN R package. A native R implementation of the multiphase parametric
hazard model of Blackstone, Naftel and Turner (1986) — the model the
SAS/C `HAZARD` program implements. The public API is
[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
plus the `hzr_*` family (29 exports, 22 S3 methods, as declared in
`NAMESPACE`).

The package exists to **reproduce a reference implementation**. That
shapes almost every rule below: where R and SAS disagree, the
disagreement is a finding to be decided on first principles and
documented, not a bug to be papered over in either direction.

This file is the operational contract for any agent working in this
repo.

## Definition of done

A change is not done until these pass, in this order:

``` bash
Rscript -e 'devtools::document()'
Rscript -e 'lintr::lint_package()'      # must be 0 lints
Rscript -e 'devtools::test()'           # 0 failures
```

Then once per PR, not once per edit:

``` bash
mkdir -p "$TMPDIR/tree"                          # tar -C will not create it
git archive HEAD | tar -x -C "$TMPDIR/tree"      # commit first — see below
R CMD build "$TMPDIR/tree"
R CMD check --as-cran TemporalHazard_X.Y.Z.tar.gz
```

Run the commands. Reading the code is not evidence, and neither is a
subagent’s report.

Before opening the PR, and whenever the change touches an exported
function or the likelihood, run the `r-reviewer` agent
(`.claude/agents/r-reviewer.md`) over the diff. It is advisory: verify
each finding against the code rather than acting on it, and do not let a
clean report stand in for the commands above. `RELEASE.md` step 5 runs
the same agent over the accumulated diff from the previous release tag
to `main` (`git diff v1.2.2...main` at the time of writing) at release
time, because per-PR review never sees the release as a whole.

Four details there are load bearing:

- **`document()` runs first, every time.** `man/` and `NAMESPACE` are
  generated. A stale `NAMESPACE` makes the test run answer a question
  about the previous commit.
- **Lint runs before tests** because it is seconds against about a
  minute for the suite. Cheap failures first.
- **`R CMD check` does not run the whole suite.** It runs with
  `NOT_CRAN` false, so `skip_on_cran()` tests are skipped: 421 skips and
  2034 passes under check, against 12 skips and **16020** passes locally
  with `NOT_CRAN=true` (both measured 2026-11-05 at `549d3140`; the
  local figure needs the SAS fixture checkouts present under
  `~/Documents/GitHub/hazard`). **That gap is 13,986 passes.** It was
  1,031 on 2026-09-09, when the check ran 2765 passes; by the 1.3.0 cut
  the check ran 12,758, and win-builder spent 25 minutes in them. The
  100 test files that took longest under the check now carry a
  file-level `skip_on_cran()` as their first code line: 50 from \#716,
  and 50 more after CRAN’s incoming Windows check of the first 1.3.0
  submission took 11 minutes. A green check is **not** evidence that the
  skipped tests pass; only the local `devtools::test()` line is.
- **Commit before you `git archive`.** It exports the committed tree, so
  an uncommitted fix is silently absent and the check answers a question
  about the wrong code. This has already cost one wrong conclusion.
  Nothing in the output tells you.

Check with the manual — never `--no-manual`. The PDF step is the only
thing that catches raw Unicode in `Rd`.

## The one thing that destroys work

**This package’s signature defect is an output that looks like a result
and is not.** Not a crash, not a failing test: a populated summary, a
full progress bar, a green badge, over nothing. Every instance below
shipped and was caught later, usually by a production run:

| What it produced | What was actually there |
|----|----|
| 500 bootstrap replicates, `n_success = 500`, `n_failed = 0`, no warning | 500 **identical** fits; `sd` exactly 0 on every parameter |
| A parsed life table, badge PASS | **97 of 844 rows** — page one of a paginated listing |
| A fitted object with [`vcov()`](https://rdrr.io/r/stats/vcov.html) present | a bare `logical`; no standard errors, `rcond = NA` |
| `expect_true(all(status %in% c(0,1,2,3)))` passing for years | the full set of codes `Surv()` can emit — the assertion could not fail |
| A stepwise screen that stopped cleanly | it could not *score* any candidate, which is indistinguishable from finding none good enough |

The defence that works is **asserting a computation varied, or covered
what it claims** — not that it returned without error. Concretely, and
these have all earned their place:

- assert row coverage before comparing values;
- assert a free parameter actually varies across resamples;
- warn when a maximum discrepancy is exactly zero, because that means
  nothing was compared;
- compare replicates, never a summary statistic of them;
- prefer an assertion that can fail: `expect_equal(status, c(1, -1))`,
  not `expect_true(all(status %in% <every possible value>))`.

Three shapes of “absent”, in ascending danger: `NULL` (caught by
`is.null`), an empty container (defeats `is.null`), and a **hollow
object** — right shape, empty inside — which defeats both `is.null` and
a length check.

## The automated gates

Eight of these are **required status checks** on `main`: a PR cannot
merge until they pass. The rest run and report but do not block.

| Gate | When | Blocks merge | What it runs |
|----|----|----|----|
| `lint.yaml` → `lint` | PR, push | **yes** | [`lintr::lint_package()`](https://lintr.r-lib.org/reference/lint.html), `LINTR_ERROR_ON_LINT=true` |
| `lint.yaml` → `house-style` | PR, push | **yes** | fails when `.claude/house-style.md` has drifted from its vault sources |
| `lint.yaml` → `feature-matrix` | PR, push | no | `tools/test-feature-matrix.R`, the generator’s planted-fault self-test |
| `lint.yaml` → `docs-current` | PR, push | no | `git diff --exit-code man/ NAMESPACE DESCRIPTION` after `document()` |
| `spelling.yaml` | PR, push | **yes** | `spelling::spell_check_package(use_wordlist = TRUE)` |
| `R-CMD-check.yaml`, Linux | PR, push, manual | **yes** | ubuntu devel/release/oldrel-1; also ubuntu R 4.2, the declared floor, which reports but is not required |
| `R-CMD-check.yaml`, macOS and Windows | push to `main`, manual | **yes**, but see below | macOS release, Windows release |
| `test-coverage.yaml` | push to `main` | no | coverage upload |
| `pkgdown.yaml` → `build-and-deploy` | push to `main`, manual | no | docs site |
| `check-manual.yaml` | push to `main` | **cannot** | the PDF manual — the only thing that catches raw Unicode in `Rd` |
| `check-release.yaml` | manual, before submitting; release published | no | `R CMD check --as-cran` with the manual, on Windows release and devel, macOS and Ubuntu |

`check-manual` says *cannot* rather than *no*: it deliberately does not
run on pull requests, because building the manual is slow and a check
that makes every PR wait is one people learn to route around. A check
that never reports on a PR can never be required — making it one would
block every merge permanently. It runs after the merge instead, so a
raw-Unicode `Rd` is caught on `main`, not before it lands.

**macOS and Windows do not check a pull request.** Their contexts are
still required, so the jobs still run, but on a pull request they skip
every step and pass in seconds, with a notice reading “NOT CHECKED on
pull requests” in the job summary. A green macOS or Windows tick on a PR
means nothing was checked. They do the full check after each merge to
`main`, and on a manual run of the workflow. That was the maintainer’s
call on 2026-09-16: the package is used on Linux, and those two jobs
took a median 14 and 45 minutes a run, against 18 to 19 for each Linux
job. They no longer take that. On the four pushes to `main` up to
`8db74828` (measured 2026-12-07), Windows took 141 to 221 minutes, macOS
99 to 105 and the Linux jobs 46 to 87; one earlier Windows run, at
`16ac1359`, took 4 h 45 m (#768). Each job now has a `timeout-minutes`
above those worst cases (Linux 150, macOS 180, Windows 330), so a hung
run fails instead of holding `main`’s queue for GitHub’s six-hour limit.
A job that hits it is a finding, not a flake: read where its test time
went before raising the limit.

Those times are serial ones. Until \#789 only the Linux jobs ran the
tests in 4 worker processes (`TESTTHAT_PARALLEL`, \#330); macOS and
Windows ran one file at a time. With 4 workers, a manual run at
`2bf715d4` (2026-12-08) took 1 h 18 m on Windows (test step 71 min,
against 124 serial at `0d080623`) and 56 m on macOS (test step 48 min,
against 91), with identical pass counts. That is one pair per OS. The
standard `macos-latest` runner has 3 vCPUs, so 4 workers oversubscribe
it; it still paid, but a macOS run that shows memory pressure or erratic
timing should be read with that in mind. The timeouts above were left as
they were.

They are not taken out of the matrix. Removing them would need the two
contexts deleted from the ruleset at the moment of the merge, or every
open PR blocks. And the gating is per step, not per job, because a
matrix job skipped by a job-level `if:` reports under its unexpanded
name, so the required context never appears (#207).

What this costs: a macOS- or Windows-only failure now surfaces one merge
later, on `main`, and not on the PR that caused it. PR \#200 is that
shape: its `skip_on_cran()` test passed locally and failed on Linux and
Windows. Under this arrangement Linux still catches that one, but a
Windows-only version of it would land. **A red macOS or Windows run on
`main` blocks the queue** until someone understands it: the next PR’s
author checks the latest `main` run before merging, because every later
PR merges on top of the break.

This departs from the portfolio house style, whose workflow table in
`.claude/house-style.md` still lists `pull_request` for `R-CMD-check`,
`test-coverage` and `pkgdown`. That file is generated from vault
sources, so it is not edited here; where the two disagree for this repo,
the workflow files and this section are what runs.

test-coverage and pkgdown no longer run on a pull request either.
Neither blocks a merge. The cost is that a pkgdown failure, such as an
exported topic missing from `_pkgdown.yml`, is seen after the merge.

`check-release.yaml` still fires when a release is published, but
releases are tagged after CRAN accepts the package, so that run gates
nothing. The release gate is a **manual** run of it on `main` before
submitting: `RELEASE.md`, pre-submission checklist.

The rules live in the repository **ruleset** `protect main`, not in the
legacy branch-protection settings — the two are separate systems, and
the `branches/main/protection` API returns 404 here even though `main`
is protected. Alongside the required checks the ruleset blocks deletion
and force-push, requires a pull request and auto-requests Copilot
review. It does **not** require an approving review. Verified
2026-09-14:

``` bash
gh api repos/ehrlinger/TemporalHazard/rulesets/15010037 \
  --jq '.rules[] | select(.type == "pull_request") | .parameters.required_approving_review_count'
# 0
gh api repos/ehrlinger/TemporalHazard/rules/branches/main \
  --jq '.[] | select(.type == "pull_request") | .parameters.required_approving_review_count'
# 0
gh api repos/ehrlinger/TemporalHazard/rulesets/15010037 \
  --jq '.rules[] | select(.type == "required_status_checks") | .parameters.required_status_checks | length'
# 8
```

Run the second command as well as the first. `rules/branches/main`
returns the *effective* rules on the branch, combined across every
ruleset that targets it, so it is the one that answers what a merge into
`main` actually needs. The third confirms the table’s count of eight.

So the eight required checks are the whole gate: **a PR merges once they
pass.** PR \#295, at head `d3a6622` with every check green and no
approving review, read `mergeStateStatus: CLEAN`, `mergeable: MERGEABLE`
and an empty `reviewDecision`, and it then merged with a single
`COMMENTED` review. Copilot’s review is auto-requested, but it comes
back `COMMENTED`, never `APPROVED`, and nothing waits for it.

An earlier version of this section said the ruleset required one
approving review, and that a green PR sat at `mergeStateStatus: BLOCKED`
and `reviewDecision: REVIEW_REQUIRED` until someone approved it. The
ruleset’s `updated_at` is 2026-09-04, the day after the bypass check
below was stamped, and the text was not updated with it.

The same `pull_request` rule carries
`require_extra_approval_for_unattributed_changes: true`. GitHub turns it
on by default. It applies only when Copilot opens a pull request under
its own identity rather than on behalf of a person, and such a PR then
needs one more approval than the ruleset configures. At a count of 0 it
does nothing, and GitHub’s documentation says so directly: “This setting
has no effect if the ruleset requires zero approvals.” So the two
statements above and below hold for every PR, including one Copilot
opened for itself. The setting starts to bite only if the count is
raised: at 1, such a PR would need 2. Source: [Available rules for
rulesets](https://docs.github.com/en/repositories/configuring-branches-and-merges-in-your-repository/managing-rulesets/available-rules-for-rulesets),
section “Require a pull request before merging”, read 2026-09-14.

⚠️ **The maintainer can bypass all of it.** An earlier version of this
paragraph said there were no bypass actors and the rules therefore
applied to the maintainer too. That was wrong on both halves, and it
mattered, because “nobody can bypass this” is the sentence that makes
*branch, PR, stop* feel non-negotiable. Verified 2026-09-03, and
unchanged on 2026-09-14:

``` bash
gh api repos/ehrlinger/TemporalHazard/rulesets/15010037 \
  --jq '{bypass_actors, current_user_can_bypass}'
# {"bypass_actors":[{"actor_id":5,"actor_type":"RepositoryRole","bypass_mode":"always"}],
#  "current_user_can_bypass":"always"}
```

Read `current_user_can_bypass`, not `actor_id`. GitHub does not publish
what its `RepositoryRole` ids mean, and no endpoint resolves them on a
personal repo — `repos/:o/:r/roles` and
`orgs/:o/custom-repository-roles` both 404 here. The documentation says
only that a `RepositoryRole` bypass actor is an admin, a maintain or
write role, or a custom role built on write, so `5` is one of those four
and which one is not checkable from here. Naming it would be a guess
wearing the costume of a fact, which is the house failure mode.
`current_user_can_bypass` answers the question that actually matters and
is evaluated for whoever holds the token.

It is not theoretical: PR \#222 merged on 2026-09-03 with **zero**
approving reviews, a day before the ruleset’s last edit. With no
approval rule now there is not even a rule to bypass: anyone with write
access can merge a PR the moment its checks go green. So the rule is a
matter of practice, not of enforcement — which is the stronger reason to
follow it, not a licence to skip it. **An agent never merges and never
bypasses**, and that matters more now than when approval was a backstop:
the maintainer’s decision to merge is the only human review a PR is
guaranteed to get.

Required checks are *not* strict: a PR is not forced to re-run the
matrix every time `main` moves. That is a deliberate trade against a
Windows job of two hours or more (see above), and it means a branch can
merge green having never been tested against the current `main`. When a
change depends on something `main` gained after the branch was cut,
merge `main` in and re-run rather than trusting the badge.

**There are no git hooks and no Claude Code hooks in this repo.**
Nothing runs locally on your behalf. The definition of done above is
entirely manual — run it yourself.

**CI does not skip `skip_on_cran()` tests, whatever a local `--as-cran`
run does.** `r-lib/actions/check-r-package` sets `NOT_CRAN: true`
itself, so every one of them runs on every platform the job checks: the
three Linux jobs on a PR, all five after a merge. This was verified the
hard way on 2026-09-01: a `skip_on_cran()` test added in PR \#200 passed
locally and *failed* on Linux and Windows.

That matters mostly for how you read a red CI. The previous text here
claimed CI skipped those tests, which would lead you to dismiss a
CI-only test failure as impossible — and the CI-only failures are the
valuable ones, because they are the platform differences a single
machine cannot show you. CI does skip more than the local run (42
against 6 on that commit). Most of those were SAS fixture-availability
skips: the local machine has the checkouts under
`~/Documents/GitHub/hazard`, and the runners did not.

**Since 2026-09-10, one runner has them.** The **ubuntu-latest /
release** job checks out `ehrlinger/hazard` at a pinned commit and
points `HAZARD_REPO` and `HAZARD_EXAMPLES_DIR` at it
(`R-CMD-check.yaml`), so the SAS parity tests and the translator corpus
test run there, and only there. The other four jobs still skip them.
Moving the pin is a deliberate PR, because the corpus test’s floors are
measured against that commit. A step fails the job if the files those
tests read are missing, so a moved path fails CI instead of turning back
into silent skips.

The remaining CI-only skips are ones no runner can satisfy: - the
`bh.dead` parity helpers, which live in `inst/dev/`, and the built
tarball excludes it; - the C `hazard` binary; - the private maze
datasets; - the generated weighted-parity fixture.

CI is still not a substitute for the local suite, for the opposite
reason to the one previously given: it exercises *more* of the suite
than a local `--as-cran` check does, and runs it on platforms you do not
have — so a green local check and a green CI answer different questions,
and you want both.

## Before you touch code

Orient on the public API surface and where things live **before**
editing; do not infer structure from a partial file read. In Claude Code
the codemap is the fast path — see `CLAUDE.md`.

The multiphase path is where the bugs are. A fit reaches the optimizer
through
[`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
→
[`.hzr_optim_multiphase()`](https://ehrlinger.github.io/TemporalHazard/reference/dot-hzr_optim_multiphase.md)
→ the likelihood in `R/likelihood-multiphase.R`, with shape handling
split across `R/phase-spec.R` and the decomposition helpers, so the
function you found is often not the one that runs.

## Generated files: never hand-edit

| Path                     | Generated by                         |
|--------------------------|--------------------------------------|
| `man/`, `NAMESPACE`      | roxygen2, via `devtools::document()` |
| `.claude/house-style.md` | the `ehrlinger/house-style` composer |

`.claude/house-style.md` carries a `DO NOT EDIT` banner and the
`house-style` CI job **fails the build** when it drifts from its vault
sources. Editing it reddens CI and the next recompose reverts you. Edit
the sources under `~/Documents/ObsidianVault/memory/`, then:

``` bash
Rscript ~/Documents/GitHub/house-style/compose-house-style.R --repo TemporalHazard
```

## Rules for this repo

- **Censoring status is coded `-1` left, `0` right, `1` event, `2`
  interval.**
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) uses
  *different* integers for the same meanings — under `type = "interval"`
  it is `0`/`1`/`2`/`3` for right/event/left/interval. Both interfaces
  translate through `.hzr_surv_response()`: the formula path for its
  `Surv()` left-hand side, and the vector path when `status` is a `Surv`
  (#226). A plain `status` vector is read as this package’s codes. Never
  carry one coding into the other. Passing them through unchanged is a
  real bug this package shipped: `Surv(type = "left")` read
  left-censored rows as *right*-censored, a wrong answer with no error.
- **Two interfaces, not interchangeable in the details.**
  `hazard(formula, data)` stores an unevaluated call;
  `hazard(time =, status =)` stores evaluated vectors. Anything that
  rewrites or resamples a stored call has to handle both — this
  asymmetry has produced three separate defects.
- **`stats::` prefixing is the house style.** `R/diagnostics.R` alone
  uses it twelve times. An unqualified `stats` generic is an
  `R CMD check` NOTE waiting to happen; it will not fail a test, because
  it resolves fine at runtime.
- **`numDeriv` is a `Suggests`.** The analytic Hessian declines for
  left- and interval-censored rows by design and falls back to it, so on
  an install without Suggests those fits silently produce no standard
  errors. Add it to every environment audit.
- **Conservation of Events counts interval- and left-censored rows** as
  one event each, with the cumulative hazard at the interval’s upper
  bound, as HAZARD counts `ICENSOR` rows (#750; `.hzr_coe_time()`).
  Under `objective = "sas"` that is the interval term’s score equation;
  under `"likelihood"` it is not, so such a conserved fit is
  constrained, 1.2 to 1.5 log-likelihood units below the maximum on the
  \#778 example. **So CoE is off by default under `"likelihood"` when
  any interval- or left-censored row carries weight** (#778, reason
  `"interval_likelihood"`); `conserve = TRUE` forces it, flagged as
  constrained (#786). Under `"sas"`, which the translator writes for
  every `ICENSOR` job (#543), it stays on. The default follows the data,
  so
  [`hzr_bootstrap()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_bootstrap.md)
  pins the original fit’s choice for every replicate. Before \#750 any
  status outside `{0, 1}` turned CoE off.
- **The score criterion is an *entry* criterion.** The drop path never
  refits per candidate under either criterion: removals are tested on
  the current model’s Wald p-value against `slstay`, as SAS does, and
  only the accepted drop is refitted.
- Anything slow gets `skip_on_cran()`. There are 578 calls today
  (2026-11-05, `549d3140`), 100 of them file-level. A new test file that
  takes more than about a second in CRAN mode (`NOT_CRAN=false`) gets a
  file-level one.
- No [`browser()`](https://rdrr.io/r/base/browser.html), no bare
  [`print()`](https://rdrr.io/r/base/print.html), no
  [`library()`](https://rdrr.io/r/base/library.html) inside `R/`.
  [`cat()`](https://rdrr.io/r/base/cat.html) belongs only in a `print.*`
  method.
- **A file this package copies into a study for the analyst to edit
  carries a stamp:** a comment, in the file’s own syntax, naming this
  package, its version and the sha256 of the text copied, as
  hvtiRtemplates’ jobs carry
  `<!-- hvtiRtemplates: <template> <version> sha256:<hash> -->` (in an R
  file, `# TemporalHazard: <file> <version> sha256:<hash>`). Keep every
  text the package has shipped, as hvtiRtemplates’
  `inst/extdata/template-history.rds` does (rebuilt by
  `dev/template-history/build.R` at every bump), so an upgrade can find
  the base the analyst started from. Output the package generates,
  rather than text it copies, needs none. Code called at render time
  needs no stamp: `renv.lock` keeps the installed commit (or the CRAN
  version), and the run record keeps the version of each package the
  job’s setup chunk names, and a short hash of the lockfile.
  [`hzr_translate_sas()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_translate_sas.md)
  output is generated from the SAS source, not copied, so it needs no
  stamp. Its header records the source file and a hash of it, but not
  the TemporalHazard version, so keep the translated file beside the
  source it came from.

### Where the check’s time actually goes

Overall `R CMD check --as-cran` with the manual, on this Mac: **3m 14s**
(194s, at a load average of about 5), tarball **4.07 MB** (measured
2026-11-05 at `549d3140`). CRAN’s ceiling is about 10 minutes and it
rejects on that even at 0/0/0, which is what got ggRandomForests
archived in June 2026.

| Component        | Time          |
|------------------|---------------|
| Tests            | 14s / 23s     |
| Vignette rebuild | 42s / 47s     |
| Everything else  | the remainder |

⚠️ **This Mac’s time does not predict CRAN’s.** On 2026-11-05 the 1.3.0
tarball took 291s in the tests here and 1,510s to 1,529s on
win-builder’s R-release and R-devel: **5.3 times slower.** The vignette
rebuild was 57s here and 244s to 246s there. CRAN’s own checks of 1.1.0
took 528s to 623s on its Windows flavors against 56s on macOS arm64. A
local overall of 7m 18s looked safe and was a 30-minute Windows check.
**The release gate for time is win-builder’s per-step timings**, read
from its `00check.log`, not this table, and even those are optimistic:
the tarball that took 8m 30s on win-builder’s R-devel took 11 minutes in
CRAN’s incoming r-devel-windows check the same day (tests 228s against
113s), and was rejected on it. Leave win-builder’s overall well under 8
minutes.

The vignette rebuild’s largest cost was one stepwise fit in
`clinical-analysis-walkthrough`. It now loads a stored result,
`inst/extdata/vignette-fit-step.rds`, written by
`data-raw/vignette-fit-step.R`. The next largest, the
`multivariable-fit` chunk in the same vignette (8 s here, 39% of all
vignette compute on 2026-12-04), is stored the same way in
`inst/extdata/vignette-fit-mv.rds` by `data-raw/vignette-fit-mv.R`.
**Regenerate both whenever the fitting code changes:**
`test-vignette-fit-step.R` refits the vignette’s code and fails when
either stored fit differs.

Re-measure these when you change them, and stamp the commit.

⚠️ **One pair of measurements is not a trend.** Five `--as-cran` runs on
2026-09-02, on the same machine, gave **199s, 206s, 212s, 213s and
245s**: an observed range of 199s to 245s, a **46-second spread**,
around a median of 212s. Two of those runs, `d5212d9` at 245s and
`8f68f2a` at 206s, differ by 39s while their test content differs by six
assertions, so the spread is the machine and not the code. Quote the
range rather than a mean and a band; five runs do not support a
distribution. The practical consequence is that any two runs can differ
by more than a release cycle’s real growth, so read the dated series,
not the last delta:

| Measured   | Commit        | Overall           | Tests        |
|------------|---------------|-------------------|--------------|
| 2026-08-22 | (not stamped) | 2m 52s            | 53s          |
| 2026-08-23 | `c9f6c28`     | 3m 29s            | 84s          |
| 2026-09-02 | `f790c73`     | 3m 33s            | 91s          |
| 2026-09-05 | `fe57e60`     | 3m 32s            | 87s          |
| 2026-09-09 | `bd75f9f`     | 3m 41s            | 90s          |
| 2026-10-10 | `1e3da809`    | 12m 0s to 12m 12s | 508s to 511s |
| 2026-11-04 | `2b753429`    | 7m 18s            | 291s         |
| 2026-11-05 | `db86458e`    | 3m 55s            | 42s          |
| 2026-11-05 | `549d3140`    | 3m 14s            | 23s          |

Across those five the total moved about 49 seconds and the tests about
37, nearly all of it in tests, over four release cycles. Real, slow, and
still a wide margin against CRAN. The 2026-08-23 entry read the
2026-08-22 delta as a 37-second jump that “nothing flagged”; against a
46-second spread on unchanged code, a delta that size can be entirely
the machine. The direction is what is worth watching, and it only shows
against several dated points.

⚠️ **The 2026-10-10 row is over CRAN’s ceiling, and it is the code, not
the machine (#631).** The “five” above are the rows to 2026-09-09. At
the 1.2.13 cut, three runs read 720s to 732s overall at a load of about
2.7. The v1.2.12 copy of one test file, unchanged, took 39s against
v1.2.12’s code and 120s against the cut’s:
[`hzr_decompos()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_decompos.md)
costs about four times as much per call since \#578 and \#574. That is a
3x code slowdown, far outside the 46-second spread. \#631 closed on
2026-10-25. The two 2026-11-05 drops are file-level skips (50, then 50
more) and the stored vignette fit, not code changes.

⚠️ **Assertion counts and seconds are two different measurements.
Neither explains the other.** Track both, and keep the claims apart.

**What the assertion counts establish (coverage):**

- **2026-09-05: coverage fell proportionally.** The suite grew by 330
  passes locally, and the five end-to-end
  [`hazard()`](https://ehrlinger.github.io/TemporalHazard/reference/hazard.md)
  fits added that cycle carry `skip_on_cran()`. Adding skipped tests
  does **not** reduce the work the check performs — those tests never
  ran under it in the first place. What fell is the *proportion* of the
  suite the check covers.
- **2026-09-09: coverage largely held.** Under-check passes rose 2679
  -\> 2765 while the skip count held at 193 and `skip_on_cran()` calls
  held at 173, so this cycle’s additions ran inside the check. The
  check’s own workload grew.

**What the seconds do NOT establish (timing):** the overall moved 212s
-\> 221s and the tests 87s -\> 90s. Both sit far inside the 46-second
spread measured above on effectively unchanged code, so **neither can be
attributed to the coverage change, or to anything else.** Record them;
do not explain them. The same applies looking backwards: the 2026-09-05
“fall” was 213s -\> 212s — **one second** — and an earlier version of
this paragraph built a causal story on it.

The reason to keep both series is that they answer different questions.
The seconds say whether CRAN’s ceiling is in danger. The under-check
pass count in **Definition of done** says how much of the suite the
check is actually running, which is the only thing that can tell a
cheaper suite from a smaller one — and it cannot be read off the clock.

Both dominant costs are the ones that grow silently. Watch the budget
when adding a vignette chunk or an unskipped slow test.

## Change discipline

1.  **Think before coding.** Do not assume, ask. If the request is
    ambiguous or a name, path or signature is uncertain, surface the
    confusion instead of running with a guess. One good clarifying
    question beats a confident wrong edit.
2.  **Simplicity first.** Write the minimum code that solves the stated
    problem. No speculative abstractions, no “while I’m here”
    generalising. For this scientific code, prefer the plain readable
    form a future reader can follow over the clever one.
3.  **Surgical changes.** Touch only what the task requires. Do not
    refactor, reformat or re-style adjacent code, and do not reorganise
    imports or rename things that were not asked for. If you spot
    something worth changing nearby, note it separately rather than
    folding it in.
4.  **Define “done” as a passing test.** State what done looks like
    before you start. If no test covers the change, add or propose one
    rather than declaring success from inspection.

A new dependency is a CRAN cost. Ask first.

## Git and versioning

- **Never push to `main` directly.** Branch, commit, push the branch,
  open a PR, then stop. The maintainer merges. `main` is the only
  long-lived branch: there is no `dev`, and every kind of change takes
  the same route (see `RELEASE.md`, “Branch model”).
- **Never roll the MINOR or MAJOR digit.** That is the maintainer’s
  call, made when a feature set is consolidated into a release. Patch
  bumps are fine for incremental work; say so when you make one.
- **Always a plain three-digit version. No `.9000`, no fourth digit,
  ever** — not for dev snapshots, not to satisfy a version grep.
  `RELEASE.md` carries the full convention.
- ⚠️ **Unlike ggRandomForests, there is no test here that greps
  `NEWS.md` for the `DESCRIPTION` version.** Nothing will catch a
  mismatch. Keep `DESCRIPTION` `Version:` and the `NEWS.md` top heading
  in sync **by hand** on every bump.
- **A change that ships writes its NEWS entry to a file of its own,**
  `news/<branch>.md` with `/` in the branch name replaced by `-`: the
  bullet or bullets exactly as they will read in `NEWS.md`, and no
  heading. Do not edit `NEWS.md` itself; two pull requests open at once
  would conflict there. The bump moves `Version:` in `DESCRIPTION`, then
  runs `python3 .github/scripts/news.py collect`, which files the
  fragments under that version’s heading in merge order and deletes
  them. The `news-fragment` job in `lint.yaml` fails a pull request that
  ships something and adds no fragment. A change `.Rbuildignore`
  excludes in full writes none.
- **`Closes #123` fires on the normal flow.** GitHub auto-closes only on
  merge into the *default* branch, and routine work now merges to
  `main`, which is it. This inverted on 2026-08-24 when the `dev` branch
  was dropped; before that the keyword silently did nothing and issues
  had to be closed by hand.

## Prose

Documentation prose (vignettes, README, roxygen `@description` and
`@details`, release copy) follows the house style in
`.claude/house-style.md`: a specific voice, reader persona and project
context. Read it before writing user-facing text.

The default persona for this package is **(d), the public CRAN user** —
no institutional context, reading `?fn` or a vignette. The registered
secondary is **(c), the bilingual SAS-to-R migrant**, which is the
persona `sas-to-r-migration.qmd` is written for. Write for one persona
at a time, not a blend.

## Gotchas

- **Build the release tarball from a clean `git archive` export, not the
  working tree.** An empty `inst/doc` fabricates two vignette WARNINGs,
  and in a git worktree `.git` is a *file*, so `R CMD build`’s VCS
  exclusion misses it and it lands in the tarball as a spurious
  hidden-files NOTE. Both look like package defects and are not. Commit
  first.
- **The SAS `.lst` parsers encode what one study’s listings happen to
  print.** Expect roughly one gap per parser per new study: a hardcoded
  time-variable name, a missing column, a colon-terminated count line, a
  paginated table read only to page one. Read the header, do not assert
  it.
- **`.Rbuildignore` must exclude `^\.claude$`, `^CLAUDE\.md$` and
  `^AGENTS\.md$`.** These are developer files and have no business in a
  CRAN tarball. Confirm with
  `tar tzf TemporalHazard_X.Y.Z.tar.gz | grep -iE 'CLAUDE|AGENTS'` after
  building.
- The CRAN incoming aspell check is **not** run by a local `--as-cran`
  unless `aspell` is installed, so local checks under-report it.
  `devtools::check_win_devel()` is the source of truth for that NOTE,
  and `inst/WORDLIST` feeds only `devtools::spell_check()` — it has no
  effect on CRAN’s check.
- `n_starts` explores a neighbourhood, not the space. `n_starts = 5` can
  be bit-identical to `n_starts = 1` from the same start, while a
  genuinely different start finds a worse optimum. The multiphase
  likelihood is multimodal.
