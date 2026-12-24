# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# test-multiphase-reproducibility.R
# The multiphase multi-start must be reproducible and must not disturb the
# caller's RNG stream.  Starts after the first perturb the initial values; when
# those perturbations were drawn from the ambient stream, the identical call run
# twice returned different coefficients and a different objective, and every fit
# silently advanced the caller's stream.

mp_repro_data <- function(n = 150L) {
  set.seed(24)
  data.frame(
    t  = stats::rexp(n, 0.2),
    ev = rep(c(1, 0, 0), length.out = n)
  )
}

mp_repro_fit <- function(d, ...) {
  suppressWarnings(hazard(
    data = d, time = t, status = ev, fit = TRUE,
    dist = "multiphase",
    phases = list(hzr_phase("cdf", t_half = 0.15, nu = 1),
                  hzr_phase("constant")),
    theta = c(log(0.2), log(0.15), 1, 0, log(5e-04)),
    ...
  ))
}

# ---------------------------------------------------------------------------
# The defect: two identical calls, no set.seed() in between
# ---------------------------------------------------------------------------

test_that("two identical unseeded multiphase fits return identical theta", {
  d <- mp_repro_data()

  a <- mp_repro_fit(d)
  b <- mp_repro_fit(d)

  expect_identical(a$fit$theta, b$fit$theta)
  expect_identical(a$fit$objective, b$fit$objective)
})

test_that("a multiphase fit leaves the caller's RNG stream untouched", {
  d <- mp_repro_data()

  set.seed(99)
  before <- .Random.seed
  invisible(mp_repro_fit(d))

  expect_identical(.Random.seed, before)
})

test_that("interleaved RNG use does not change the multiphase fit", {
  d <- mp_repro_data()

  a <- mp_repro_fit(d)
  invisible(stats::rnorm(17))          # move the ambient stream
  b <- mp_repro_fit(d)

  expect_identical(a$fit$theta, b$fit$theta)
})

# ---------------------------------------------------------------------------
# control$start_seed selects the start ensemble
# ---------------------------------------------------------------------------

test_that("the same start_seed reproduces a fit and a different one may not", {
  d <- mp_repro_data()

  a  <- mp_repro_fit(d, control = list(start_seed = 7L))
  a2 <- mp_repro_fit(d, control = list(start_seed = 7L))
  b  <- mp_repro_fit(d, control = list(start_seed = 8L))

  expect_identical(a$fit$theta, a2$fit$theta)
  # #735: the limit layer restarts this fixture; a change in that fails here.
  expect_limit(b, "restarted", "phase_discontinuity")
  # A different ensemble must actually be a different ensemble.  The optimum it
  # reaches may coincide, so assert on the draws rather than on the fit.
  expect_false(identical(
    .hzr_start_perturbations(5L, 5L, seed = 7L),
    .hzr_start_perturbations(5L, 5L, seed = 8L)
  ))
})

test_that("start_seed is rejected when it is not a single whole number", {
  d <- mp_repro_data()

  expect_error(mp_repro_fit(d, control = list(start_seed = c(1L, 2L))),
               "start_seed")
  expect_error(mp_repro_fit(d, control = list(start_seed = NA_integer_)),
               "start_seed")
  expect_error(mp_repro_fit(d, control = list(start_seed = Inf)),
               "start_seed")
  expect_error(mp_repro_fit(d, control = list(start_seed = "3")),
               "start_seed")

  # Out of integer range. Left to set.seed() this raises "supplied seed is not
  # a valid integer", after a coercion warning, and names neither the argument
  # nor the fit it came from.
  expect_error(mp_repro_fit(d, control = list(start_seed = 3e9)),
               "start_seed")

  # Fractional seeds are rejected, not truncated: set.seed() truncates, so 3.9
  # and 3 would silently select the same ensemble and a seed sweep over
  # 3.1/3.5/3.9 would report three fits having tried one set of starts.
  expect_error(mp_repro_fit(d, control = list(start_seed = 3.9)),
               "start_seed")
  set.seed(3.9)
  from_fractional <- stats::rnorm(3)
  set.seed(3L)
  from_whole <- stats::rnorm(3)
  expect_identical(from_fractional, from_whole)
})

test_that("a negative start_seed is accepted and reproducible", {
  # set.seed() takes negative integers; rejecting them would remove half the
  # seed space for no reason.
  d <- mp_repro_data()

  a <- mp_repro_fit(d, control = list(start_seed = -7L))
  b <- mp_repro_fit(d, control = list(start_seed = -7L))

  expect_identical(a$fit$theta, b$fit$theta)
  expect_false(identical(
    .hzr_start_perturbations(5L, 5L, seed = -7L),
    .hzr_start_perturbations(5L, 5L, seed = 7L)
  ))
})

# ---------------------------------------------------------------------------
# .hzr_start_perturbations(): the old offsets, without R's stream
# ---------------------------------------------------------------------------

test_that(".hzr_start_perturbations is deterministic and correctly shaped", {
  p1 <- .hzr_start_perturbations(5L, 3L, seed = 1L)
  p2 <- .hzr_start_perturbations(5L, 3L, seed = 1L)

  expect_identical(p1, p2)
  expect_length(p1, 4L)                       # one per start after the first
  expect_true(all(vapply(p1, length, 1L) == 3L))
  expect_true(all(vapply(p1, function(z) all(is.finite(z)), TRUE)))
  # The draws must differ from one another, or the "multi" in multi-start is a lie.
  expect_false(identical(p1[[1L]], p1[[2L]]))
})

test_that(".hzr_mt_normal() is set.seed() and rnorm(), bit for bit", {
  # Identical offsets are the reason this generator exists: a different set
  # moves which optimum existing fits reach. 2000 deviates take 4000 draws, more
  # than one 624-word block of the state. Both ends of the seed range are here
  # because a negative seed is taken modulo 2^32.
  withr::local_preserve_seed()
  for (s in c(3L, 1L, 0L, -1L, -7L, 12345L, .Machine$integer.max,
              -.Machine$integer.max)) {
    set.seed(s, kind = "Mersenne-Twister", normal.kind = "Inversion")
    expect_identical(.hzr_mt_normal(s, 2000L), stats::rnorm(2000L))
  }
})

test_that(".hzr_start_perturbations does not follow RNGkind()", {
  # Saving and restoring .Random.seed around rnorm() passes the two stream tests
  # below and writes to the global environment twice. What separates it from
  # computing the numbers here is that rnorm() follows RNGkind().
  withr::local_preserve_seed()
  old_kind <- RNGkind()
  on.exit(RNGkind(old_kind[1L], old_kind[2L], old_kind[3L]), add = TRUE)

  RNGkind("Mersenne-Twister", "Inversion")
  a <- .hzr_start_perturbations(5L, 3L, seed = 1L)
  RNGkind("L'Ecuyer-CMRG", "Box-Muller")
  expect_identical(.hzr_start_perturbations(5L, 3L, seed = 1L), a)
})

test_that(".hzr_start_perturbations scales by sd and fills by start", {
  withr::local_preserve_seed()
  set.seed(3L, kind = "Mersenne-Twister", normal.kind = "Inversion")
  expect_identical(
    .hzr_start_perturbations(3L, 2L, seed = 3L, sd = 0.5),
    lapply(1:2, function(i) stats::rnorm(2L, sd = 0.5))
  )
})

test_that(".hzr_start_perturbations returns nothing for a single start", {
  expect_identical(.hzr_start_perturbations(1L, 3L, seed = 1L), list())
  expect_identical(.hzr_start_perturbations(0L, 3L, seed = 1L), list())
})

test_that(".hzr_start_perturbations leaves an existing .Random.seed alone", {
  set.seed(4321)
  before <- .Random.seed

  invisible(.hzr_start_perturbations(5L, 3L, seed = 1L))

  expect_identical(.Random.seed, before)
})

test_that(".hzr_start_perturbations leaves no .Random.seed where there was none", {
  # A fresh session has no .Random.seed; the helper must not create one, or the
  # first post-fit draw in that session would follow from our seed, not R's.
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    saved <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", saved, envir = globalenv()), add = TRUE)
    rm(".Random.seed", envir = globalenv())
  }

  invisible(.hzr_start_perturbations(5L, 3L, seed = 1L))

  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

# ---------------------------------------------------------------------------
# The default start_seed is a behavioral choice, not an arbitrary constant
# ---------------------------------------------------------------------------

test_that("the default start_seed converges on the reference fixture", {
  skip_on_cran()

  # The fixture from test-multiphase-gradient.R.  That test guards itself with
  # skip_if(), so a bad default would turn it into a permanent skip rather than
  # a failure.  Assert the default here, where it fails loudly instead.  Its
  # assembled start used to fail on its own -- see the n_starts = 1 test below,
  # which pins the fix that made it converge.
  set.seed(42)
  n <- 100
  time   <- stats::rexp(n, rate = 0.5) + 0.01
  status <- sample(0:1, n, replace = TRUE, prob = c(0.2, 0.8))
  phases <- list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                 const = hzr_phase("constant"))

  fit <- suppressWarnings(hazard(
    time = time, status = status, dist = "multiphase",
    phases = phases, fit = TRUE,
    control = list(n_starts = 3, maxit = 500)   # default start_seed
  ))

  expect_true(fit$fit$converged)
})


# ---------------------------------------------------------------------------
# Per-start outcomes and the diagnostics that name a discarded error
# ---------------------------------------------------------------------------

test_that("the assembled start converges on its own", {
  skip_on_cran()

  # The regression that motivated `starts`: this fixture's start 1 raised
  # "$ operator is invalid for atomic vectors" from the CoE adjustment, the
  # loop discarded it, and the fit was reported as a convergence failure.  At
  # n_starts = 1 there is nothing to hide behind.
  set.seed(42)
  n <- 100
  time   <- stats::rexp(n, rate = 0.5) + 0.01
  status <- sample(0:1, n, replace = TRUE, prob = c(0.2, 0.8))
  phases <- list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                 const = hzr_phase("constant"))

  fit <- suppressWarnings(hazard(
    time = time, status = status, dist = "multiphase",
    phases = phases, fit = TRUE,
    control = list(n_starts = 1, maxit = 500)
  ))

  expect_true(fit$fit$converged)
  expect_identical(fit$fit$starts$status, "ok")
  # converged = TRUE alone is satisfied by a clamped-penalty fit over no
  # likelihood at all, so pin the objective to a real one.
  expect_true(is.finite(fit$fit$objective) && fit$fit$objective > -1e9)
})


test_that("every start_seed converges on the reference fixture", {
  skip_on_cran()

  # Before the cumhaz guard was shape-corrected, 12 of these 50 seeds failed
  # outright, so the default seed was load-bearing.  Sweep rather than trust
  # the default: a single passing seed is not evidence.
  set.seed(42)
  n <- 100
  time   <- stats::rexp(n, rate = 0.5) + 0.01
  status <- sample(0:1, n, replace = TRUE, prob = c(0.2, 0.8))
  phases <- list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                 const = hzr_phase("constant"))

  failures <- vapply(1:50, function(s) {
    fit <- tryCatch(
      suppressWarnings(hazard(
        time = time, status = status, dist = "multiphase",
        phases = phases, fit = TRUE,
        control = list(n_starts = 3, maxit = 500, start_seed = s)
      )),
      error = function(e) NULL
    )
    is.null(fit) || !isTRUE(fit$fit$converged) ||
      !is.finite(fit$fit$objective) || fit$fit$objective <= -1e9
  }, logical(1))

  expect_equal(sum(failures), 0L)
})


test_that("starts records every start and marks the one that won", {
  skip_on_cran()

  set.seed(42)
  n <- 100
  time   <- stats::rexp(n, rate = 0.5) + 0.01
  status <- sample(0:1, n, replace = TRUE, prob = c(0.2, 0.8))
  phases <- list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                 const = hzr_phase("constant"))

  fit <- suppressWarnings(hazard(
    time = time, status = status, dist = "multiphase",
    phases = phases, fit = TRUE,
    control = list(n_starts = 5, maxit = 500)
  ))

  starts <- fit$fit$starts
  expect_s3_class(starts, "data.frame")
  expect_identical(nrow(starts), 5L)
  expect_named(starts, c("start", "status", "objective", "convergence",
                         "best", "coords", "message"))
  expect_identical(starts$start, 1:5)
  # No covariates, so no second search in standardised coordinates (#416). Only
  # a start restarted with nu rescaled (#787) is not in raw coordinates, and
  # the fit's message says whether the start that won was one.
  expect_identical(
    starts$coords[starts$best],
    if (grepl("restarted with nu rescaled", fit$fit$message, fixed = TRUE)) {
      "standardised"
    } else {
      "raw"
    }
  )
  expect_true("raw" %in% starts$coords)
  expect_true(all(starts$convergence == 0L))

  # Exactly one winner. Cross-check its objective against the separately
  # plumbed fit$fit$objective -- comparing it to max(starts$objective) instead
  # would be a tautology, since `best` is assigned by that same comparison.
  # The two are equal only where no Conservation of Events adjustment moved
  # the conserved scale after the optimizer finished. Where one did, the
  # reported objective is the likelihood of the returned estimates while this
  # column keeps the optimizer's own value, and they differ by the size of the
  # adjustment (#362); test-coe-objective-consistency.R pins that case.
  expect_identical(sum(starts$best), 1L)
  expect_equal(starts$objective[starts$best], fit$fit$objective)
})


test_that("a start that errors is named, not silently discarded", {
  skip_on_cran()

  # Force one start to throw by making the objective error on a marked theta,
  # so the discard path is exercised without waiting for a real defect.
  set.seed(42)
  n <- 100
  time   <- stats::rexp(n, rate = 0.5) + 0.01
  status <- sample(0:1, n, replace = TRUE, prob = c(0.2, 0.8))
  phases <- list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                 const = hzr_phase("constant"))

  calls <- 0L
  orig <- TemporalHazard:::.hzr_optim_generic
  stub <- function(...) {
    calls <<- calls + 1L
    if (calls == 1L) stop("synthetic start failure", call. = FALSE)
    orig(...)
  }

  fit <- testthat::with_mocked_bindings(
    suppressWarnings(hazard(
      time = time, status = status, dist = "multiphase",
      phases = phases, fit = TRUE,
      control = list(n_starts = 3, maxit = 500)
    )),
    .hzr_optim_generic = stub,
    .package = "TemporalHazard"
  )

  starts <- fit$fit$starts
  expect_identical(starts$status[1], "error")
  expect_match(starts$message[1], "synthetic start failure")
  expect_false(starts$best[1])
  expect_true(any(starts$best))

  # And it is warned about rather than absorbed.
  expect_warning(
    testthat::with_mocked_bindings(
      {
        calls <- 0L
        # Muffle only the unrelated numerical warnings; a blanket
        # suppressWarnings() would swallow the one under test.
        withCallingHandlers(
          hazard(time = time, status = status, dist = "multiphase",
                 phases = phases, fit = TRUE,
                 control = list(n_starts = 3, maxit = 500)),
          warning = function(w) {
            if (!grepl("synthetic start failure", conditionMessage(w),
                       fixed = TRUE)) {
              invokeRestart("muffleWarning")
            }
          }
        )
      },
      .hzr_optim_generic = stub,
      .package = "TemporalHazard"
    ),
    "synthetic start failure"
  )
})


test_that("failing every start names the error instead of calling it convergence", {
  skip_on_cran()

  set.seed(42)
  n <- 100
  time   <- stats::rexp(n, rate = 0.5) + 0.01
  status <- sample(0:1, n, replace = TRUE, prob = c(0.2, 0.8))
  phases <- list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                 const = hzr_phase("constant"))

  stub <- function(...) stop("synthetic total failure", call. = FALSE)

  expect_error(
    testthat::with_mocked_bindings(
      suppressWarnings(hazard(
        time = time, status = status, dist = "multiphase",
        phases = phases, fit = TRUE,
        control = list(n_starts = 3, maxit = 500)
      )),
      .hzr_optim_generic = stub,
      .package = "TemporalHazard"
    ),
    "synthetic total failure"
  )
})


test_that("a start that stops at maxit is not reported as ok", {
  skip_on_cran()

  # A finite objective is not a converged one. optim() returns code 1 when it
  # stops at maxit and attaches a perfectly ordinary value, so a status keyed
  # only on is.finite() would call every one of these "ok" -- and one of them
  # can carry the best objective and become the reported fit.
  #
  # conserve = FALSE is load-bearing: with CoE on, a parameter is fixed, which
  # turns on the Nelder-Mead warm-up. That warm-up runs at its own hardcoded
  # maxit, reaches the optimum, and leaves BFGS nothing to do, so `maxit` here
  # would not bite at all.
  set.seed(42)
  n <- 100
  time   <- stats::rexp(n, rate = 0.5) + 0.01
  status <- sample(0:1, n, replace = TRUE, prob = c(0.2, 0.8))
  phases <- list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                 const = hzr_phase("constant"))

  fit <- suppressWarnings(hazard(
    time = time, status = status, dist = "multiphase",
    phases = phases, fit = TRUE,
    control = list(n_starts = 3, maxit = 2, conserve = FALSE)
  ))

  starts <- fit$fit$starts
  expect_identical(starts$status, rep("nonconverged", 3L))
  expect_true(all(starts$convergence == 1L))
  expect_true(all(is.finite(starts$objective)))   # finite, and still not "ok"
  expect_false(fit$fit$converged)

  # The winner is still chosen on the objective, unchanged -- the point is that
  # you can now see it did not converge.
  expect_identical(sum(starts$best), 1L)
  expect_equal(starts$objective[starts$best], max(starts$objective))
})


test_that("an infeasible start is not reported as a converged fit", {
  skip_on_cran()

  # .hzr_optim_generic() clamps a non-finite log-likelihood to a large penalty,
  # so a start that begins on an infeasible shape and never leaves it returns a
  # zero gradient, convergence 0 and a finite objective -- over a likelihood
  # that does not exist there. Before this was caught, the fit came back with
  # converged = TRUE, objective -1e10, theta exactly as supplied, and every
  # start marked "ok": a populated result with nothing inside.
  set.seed(1)
  n <- 60
  time   <- stats::rexp(n, 0.5) + 1
  status <- sample(0:1, n, replace = TRUE, prob = c(0.3, 0.7))
  phases <- list(early = hzr_phase("cdf", t_half = 1, nu = 1.5, m = 0),
                 const = hzr_phase("constant"))
  theta  <- c(log(0.5), log(2), -0.5, -0.5, log(0.3))   # nu < 0 and m < 0

  expect_error(
    suppressWarnings(hazard(
      time = time, status = status, dist = "multiphase", phases = phases,
      theta = theta, fit = TRUE, control = list(n_starts = 3)
    )),
    "ended where the likelihood is not defined"
  )

  # Same under left truncation, where every phase sum is Inf - Inf. That used
  # to leave .hzr_select_fixmu_phase() returning NULL and surfaced as
  # "attempt to select less than one element in get1index".
  expect_error(
    suppressWarnings(hazard(
      time = time, status = status, time_lower = stats::runif(n, 0, 0.5),
      dist = "multiphase", phases = phases, theta = theta, fit = TRUE,
      control = list(n_starts = 2)
    )),
    "ended where the likelihood is not defined"
  )
})
