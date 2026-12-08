# max_move follows PROC HAZARD's MOVE rule (#584). PROC HAZARD counts a
# variable's DELETIONS, per phase (src/hazard/hazrd4.c:361-362), gates both
# directions on the count (src/vars/swvarx.c:158-159, swvari.c:160), and bars
# the last-moved variable from re-entering (swvari.c:159, `lstvar != j`).
# So a variable is frozen only as it leaves (#580), and an enter-and-drop
# cycle with nothing else moving takes two steps.

fz_data <- function(env = parent.frame()) {
  data(avc, package = "TemporalHazard", envir = environment())
  d <- stats::na.omit(avc)
  withr::local_seed(580, .local_envir = env)
  d$noise <- stats::rnorm(nrow(d))
  d$noise2 <- stats::rnorm(nrow(d))
  d
}

fz_fit <- function(d) {
  suppressWarnings(hazard(survival::Surv(int_dead, dead) ~ 1, data = d,
                          dist = "weibull", theta = c(mu = 0.01, nu = 0.5),
                          fit = TRUE))
}

fz_screen <- function(fit, d, max_move, direction = "both", scope = ~ noise) {
  suppressWarnings(hzr_stepwise(fit, scope = scope, data = d,
                                direction = direction, criterion = "score",
                                slentry = 0.99, slstay = 0.001,
                                max_move = max_move, max_steps = 30L,
                                trace = FALSE))
}

fz_has <- function(sw, var) any(grepl(var, names(sw$fit$theta), fixed = TRUE))

test_that("a variable just dropped cannot re-enter at once (#584)", {
  skip_on_cran() # five short two-way screens
  d <- fz_data()
  fit <- fz_fit(d)
  # The premise: each noise column enters on its score (p < slentry 0.99) and
  # fails slstay 0.001 once in, so either would cycle if allowed to.
  for (v in c("noise", "noise2")) {
    q <- .hzr_score_q(fit, v, phase = NULL, data = d)
    expect_gt(q$p_value, 0.001)
    expect_lt(q$p_value, 0.99)
  }

  # One candidate: it enters, is dropped, and is barred from the next
  # forward step, so the screen stops after two steps at any limit above 1.
  # Before #584 the default of 4 ran seven steps and froze it.
  for (mm in c(2L, 4L)) {
    sw <- fz_screen(fit, d, mm)
    expect_identical(sw$steps$action, c("enter", "drop"),
                     label = paste("max_move", mm))
    expect_identical(sw$scope$frozen, character())
    expect_false(fz_has(sw, "noise"))
  }
  # At max_move = 1 the one exit reaches the limit: frozen out.
  sw <- fz_screen(fit, d, 1L)
  expect_identical(sw$steps$action, c("enter", "drop", "frozen"))
  expect_identical(sw$scope$frozen, "noise")
  expect_false(fz_has(sw, "noise"))
})

test_that("exits are counted and a variable is frozen out at max_move (#584)", {
  skip_on_cran() # three two-way screens of up to ten steps
  d <- fz_data()
  fit <- fz_fit(d)
  # Two candidates: each one's drop is followed by the other's entry, which
  # lifts the bar, so they alternate until each has left max_move times.
  for (mm in 1:3) {
    sw <- fz_screen(fit, d, mm, scope = ~ noise + noise2)
    st <- sw$steps
    lab <- paste("max_move", mm)
    drops <- table(factor(st$variable[st$action == "drop"],
                          c("noise", "noise2")))
    expect_equal(as.vector(drops), c(mm, mm), label = lab)
    # Entries are not counted, so each enters once for every exit.
    enters <- table(factor(st$variable[st$action == "enter"],
                           c("noise", "noise2")))
    expect_equal(as.vector(enters), c(mm, mm), label = lab)
    # No drop is followed by the same variable's entry.
    i <- which(st$action[-nrow(st)] == "drop")
    expect_false(any(st$action[i + 1L] == "enter" &
                       st$variable[i + 1L] == st$variable[i]), label = lab)
    # Every freeze follows that variable's own drop, and leaves it out.
    fr <- which(st$action == "frozen")
    expect_length(fr, 2L)
    expect_identical(st$action[fr - 1L], c("drop", "drop"))
    expect_identical(st$variable[fr - 1L], st$variable[fr])
    expect_setequal(sw$scope$frozen, c("noise", "noise2"))
    expect_false(fz_has(sw, "noise"))
    expect_false(fz_has(sw, "noise2"))
    expect_false(sw$criteria$hit_max_steps)
  }
})

test_that("a variable is never frozen in (#584)", {
  skip_on_cran() # three short screens
  d <- fz_data()
  fit <- fz_fit(d)
  # Known positive for the detector: forward-only, noise enters and stays.
  fwd <- fz_screen(fit, d, 4L, direction = "forward")
  expect_identical(fwd$steps$action, "enter")
  expect_true(fz_has(fwd, "noise"))

  # A strong variable that no step drops is not frozen at any limit: only an
  # exit counts. Before #584, max_move = 0 froze it in on entry.
  sw <- suppressWarnings(hzr_stepwise(fit, scope = ~ com_iv, data = d,
                                      direction = "both", criterion = "score",
                                      slentry = 0.3, slstay = 0.2,
                                      max_move = 1L, max_steps = 30L,
                                      trace = FALSE))
  expect_identical(sw$steps$action, "enter")
  expect_identical(sw$scope$frozen, character())
  expect_true(fz_has(sw, "com_iv"))
})

test_that("a frozen row does not count toward max_steps (#584)", {
  skip_on_cran() # one short two-way screen
  d <- fz_data()
  fit <- fz_fit(d)
  # PROC HAZARD's MAXSTEPS counts moves (hazrd4.c:246). Three moves: noise
  # enters and is dropped, its freeze is not a move, and noise2 enters.
  sw <- suppressWarnings(hzr_stepwise(fit, scope = ~ noise + noise2, data = d,
                                      direction = "both", criterion = "score",
                                      slentry = 0.99, slstay = 0.001,
                                      max_move = 1L, max_steps = 3L,
                                      trace = FALSE))
  expect_identical(sum(sw$steps$action == "enter"), 2L)
  expect_true("frozen" %in% sw$steps$action)
  expect_true(sw$criteria$hit_max_steps)
})

test_that("max_move must be a whole number of at least 1 (#584)", {
  d <- fz_data()
  fit <- fz_fit(d)
  # Known positives: a double and Inf are accepted.
  for (ok in list(4, Inf)) {
    expect_no_error(suppressWarnings(hzr_stepwise(
      fit, scope = ~ noise, data = d, max_move = ok, trace = FALSE)))
  }
  for (bad in list(0L, -1, 1.5, NA_real_, c(1, 2), "2")) {
    expect_error(hzr_stepwise(fit, scope = ~ noise, data = d,
                              max_move = bad, trace = FALSE),
                 "`max_move` must be a whole number of at least 1",
                 label = deparse(bad))
  }
})

test_that("a multiphase token keeps a variable out of one phase only (#584)", {
  data(avc, package = "TemporalHazard", envir = environment())
  phases <- list(
    early = hzr_phase("cdf", t_half = 0.2, nu = 1, m = 1, fixed = "shapes"),
    constant = hzr_phase("constant")
  )
  spec <- hazard(survival::Surv(int_dead, dead) ~ 1, data = avc,
                 dist = "multiphase", phases = phases, fit = FALSE)
  scope <- list(early = ~ age + mal, constant = ~ age + mal)
  key <- function(cands) {
    vapply(cands, function(cn) paste0(cn$id, "@", cn$phase), character(1))
  }
  all <- key(.hzr_stepwise_candidates(spec, scope, data = avc))
  expect_setequal(all, c("age@early", "mal@early", "age@constant",
                         "mal@constant"))
  # Frozen out of early: still a candidate for constant.
  got <- key(.hzr_stepwise_candidates(spec, scope, data = avc,
                                      force_out = "age@early"))
  expect_setequal(got, c("mal@early", "age@constant", "mal@constant"))
  # A plain name still keeps it out of every phase.
  got <- key(.hzr_stepwise_candidates(spec, scope, data = avc,
                                      force_out = "age"))
  expect_setequal(got, c("mal@early", "mal@constant"))
})
