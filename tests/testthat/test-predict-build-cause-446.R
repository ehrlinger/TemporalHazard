# predict(newdata = ) names a term that does not give one value per row of
# newdata (#409). That name is a fact about row counts, not a verified cause:
# the build can fail for another reason first, and replacing that failure with
# the note hid it (#446). The note now stays first and the build's own message
# follows it, unless that message is only the same row mismatch.
#
# Five earlier designs each lost a name on a shape their tests did not vary:
# term order, whether the failure reproduces, a second defect in newdata,
# whether newdata supplies any formula variable, and a correctly supplied
# column beside a list-valued term (#456). Every one of those shapes is below,
# with the verdict main gave before this change.

# Eight fits: about 1.6 s with NOT_CRAN=false.
skip_on_cran()

.c446_setup <- function() {
  set.seed(11)
  n <- 60
  list(
    d = data.frame(t = rexp(n), s = rbinom(n, 1, 0.7),
                   mal = rbinom(n, 1, 0.4), age = rnorm(n, 60, 5),
                   grp = factor(sample(c("a", "b"), n, TRUE))),
    zz = rnorm(n),
    gg = factor(sample(c("A", "B"), n, TRUE))
  )
}

.c446_fit <- function(rhs, k, env) {
  f <- stats::as.formula(paste("survival::Surv(t, s) ~", rhs))
  environment(f) <- env
  suppressWarnings(hazard(f, data = env$d, dist = "weibull",
                          theta = c(mu = 0.5, nu = 1, rep(0, k)), fit = TRUE))
}

.c446_msg <- function(fit, newdata) {
  tryCatch({
    predict(fit, newdata = newdata, type = "linear_predictor")
    NA_character_
  }, error = conditionMessage)
}

.c446_named <- "does not give one value per row of 'newdata'"
.c446_cause <- "Rebuilding the design for 'newdata' failed with:"

# The note's first line, so a test can say what it names and nothing else.
.c446_first <- function(msg) strsplit(msg, "\n", fixed = TRUE)[[1L]][1L]

test_that("a list-valued term's own error is shown after the note (#446)", {
  # main: names zz and drops "invalid type (list)", the actual failure.
  env <- list2env(.c446_setup())
  env$ff <- function(x) if (length(x) < 5) as.list(x) else x
  msg <- .c446_msg(.c446_fit("I(ff(age)) + zz", 2, env),
                   env$d[1:2, "age", drop = FALSE])
  expect_match(.c446_first(msg), "term 'zz' of the model", fixed = TRUE)
  expect_match(msg, .c446_cause, fixed = TRUE)
  expect_match(msg, "invalid type (list) for variable 'I(ff(age))'",
               fixed = TRUE)
})

test_that("a supplied column beside a list-valued term is not blamed (#456)", {
  # The shape that parked #456: there a veto on the list-valued term dropped
  # the note and left "found for 'mal'". main names zz, and so must this.
  env <- list2env(.c446_setup())
  env$ff <- function(x) if (length(x) < 5) as.list(x) else x
  msg <- .c446_msg(.c446_fit("zz + mal + I(ff(age))", 3, env),
                   data.frame(age = c(0, 1), mal = c(0, 1)))
  expect_match(.c446_first(msg), "term 'zz' of the model", fixed = TRUE)
  expect_false(grepl("'mal'", msg, fixed = TRUE))
  expect_false(grepl(.c446_cause, msg, fixed = TRUE))
})

test_that("term order does not change which term is named (#446)", {
  # Attempt one regressed `~ mal:age + zz` and passed `~ zz + mal:age`.
  env <- list2env(.c446_setup())
  nd <- data.frame(age = c(0, 1), mal = c(0, 1))
  for (rhs in c("mal:age + zz", "zz + mal:age", "zz + mal", "mal + zz")) {
    msg <- .c446_msg(.c446_fit(rhs, 2, env), nd)
    expect_match(.c446_first(msg), "term 'zz' of the model", fixed = TRUE,
                 info = rhs)
    # model.frame()'s own length error is the same mismatch: not repeated.
    expect_false(grepl(.c446_cause, msg, fixed = TRUE), info = rhs)
    expect_false(grepl("'mal'", msg, fixed = TRUE), info = rhs)
  }
})

test_that("a second defect in newdata keeps the name (#446)", {
  # Attempt three lost zz when newdata also held an unseen factor level.
  env <- list2env(.c446_setup())
  msg <- .c446_msg(.c446_fit("grp + zz", 2, env),
                   data.frame(grp = c("a", "c")))
  expect_match(.c446_first(msg), "term 'zz' of the model", fixed = TRUE)
})

test_that("newdata supplying no formula variable keeps the name (#446)", {
  # Attempt four lost gg when no formula variable came from newdata.
  env <- list2env(.c446_setup())
  nd <- data.frame(age = c(1, 2))
  msg <- .c446_msg(.c446_fit("gg", 1, env), nd)
  expect_match(.c446_first(msg), "term 'gg' of the model", fixed = TRUE)
  msg <- .c446_msg(.c446_fit("gg + zz", 2, env), nd)
  expect_match(.c446_first(msg), "term 'gg', 'zz' of the model",
               fixed = TRUE)
})

test_that("an outside factor whose levels changed keeps the name (#446)", {
  # The build fails on xlev, not on rows. Both are true, so both are shown,
  # and the name comes first.
  env <- list2env(.c446_setup())
  fit <- .c446_fit("gg + zz", 2, env)
  env$gg <- factor(rep(c("Q", "R"), 30))
  msg <- .c446_msg(fit, data.frame(age = c(1, 2)))
  expect_match(.c446_first(msg), "term 'gg', 'zz' of the model",
               fixed = TRUE)
  expect_match(msg, .c446_cause, fixed = TRUE)
})

test_that("a model.frame() failure inside the user's term is shown (#446)", {
  # Was pinned as a known limitation: conditionCall() reads
  # model.frame.default for both, so the user's error was replaced. Its
  # variable is not one of the design's, which is how it is told apart.
  env <- list2env(.c446_setup())
  env$armed <- FALSE
  env$fn <- function(x) {
    if (armed) stats::model.frame(~ x + I(1:3)) else x
  }
  environment(env$fn) <- env
  fit <- .c446_fit("I(fn(age)) + zz", 2, env)
  env$armed <- TRUE
  msg <- .c446_msg(fit, env$d[1:2, "age", drop = FALSE])
  expect_match(.c446_first(msg), "term 'zz' of the model", fixed = TRUE)
  expect_match(msg, .c446_cause, fixed = TRUE)
  expect_match(msg, "'I(1:3)'", fixed = TRUE)
})

test_that("our own backstop is replaced, not repeated (#446)", {
  env <- list2env(.c446_setup())
  msg <- .c446_msg(.c446_fit("zz", 1, env), data.frame(zz = c(-1, 1)))
  expect_match(.c446_first(msg), "term 'zz' of the model", fixed = TRUE)
  expect_false(grepl(.c446_cause, msg, fixed = TRUE))
  expect_false(grepl("The design rebuilt for", msg, fixed = TRUE))
})

test_that("the multiphase per-phase route appends the cause too (#446)", {
  skip_on_cran()
  env <- list2env(.c446_setup())
  env$ff <- function(x) if (length(x) < 5) as.list(x) else x
  ph <- stats::as.formula("~ I(ff(age)) + zz", env = env)
  fit <- suppressWarnings(hazard(
    survival::Surv(t, s) ~ 1, data = env$d, dist = "multiphase",
    phases = list(
      early = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1,
                        fixed = "shapes", formula = ph),
      constant = hzr_phase("constant")
    ),
    fit = TRUE
  ))
  msg <- tryCatch({
    predict(fit, newdata = data.frame(time = c(1, 2), age = c(60, 61)),
            type = "survival")
    NA_character_
  }, error = conditionMessage)
  expect_match(.c446_first(msg), "term 'zz' of", fixed = TRUE)
  expect_match(msg, "invalid type (list) for variable 'I(ff(age))'",
               fixed = TRUE)
})

test_that("only the design's own length error counts as the same mismatch", {
  # Unit check of the predicate, so a change to the template match is seen
  # here rather than as a stray line in a user's error.
  tt <- stats::terms(~ zz + mal)
  mf_err <- function(v) {
    simpleError(sprintf(gettext("variable lengths differ (found for '%s')",
                                domain = "stats"), v),
                quote(model.frame.default()))
  }
  expect_true(.hzr_row_symptom(mf_err("mal"), tt))
  expect_true(.hzr_row_symptom(mf_err("zz"), tt))
  expect_false(.hzr_row_symptom(mf_err("I(1:3)"), tt))
  expect_false(.hzr_row_symptom(simpleError("factor gg has new levels Q"),
                                tt))
  backstop <- structure(class = c("hzr_design_rows_error", "error",
                                  "condition"),
                        list(message = "x", call = NULL))
  expect_true(.hzr_row_symptom(backstop, tt))
})

test_that("a condition whose message is not one string still gets the note", {
  # conditionMessage() is a generic and a caller's class can return anything.
  # The predicate must answer, not fail, or the note itself is lost.
  tt <- stats::terms(~ zz + mal)
  odd <- function(m) {
    structure(class = c("myerr", "error", "condition"),
              list(message = m, call = quote(model.frame(x))))
  }
  expect_false(.hzr_row_symptom(odd(c("a", "b")), tt))
  expect_false(.hzr_row_symptom(odd(character(0)), tt))
  expect_false(.hzr_row_symptom(odd(NA_character_), tt))

  env <- list2env(.c446_setup())
  env$gb <- function(x) {
    if (length(x) < 5) stop(odd(c("a", "b")))
    x
  }
  environment(env$gb) <- env
  env$odd <- odd
  msg <- .c446_msg(.c446_fit("I(gb(age)) + zz", 2, env),
                   env$d[1:2, "age", drop = FALSE])
  expect_match(.c446_first(msg), "term 'zz' of the model", fixed = TRUE)
})

test_that("the length error is recognised in a translated session too", {
  # The template comes from the C code's own catalogue. If the domain were
  # wrong, a translated session would append a redundant line naming 'mal'.
  tmpl <- withr::with_language("de", gettext(
    "variable lengths differ (found for '%s')", domain = "stats"
  ))
  skip_if(identical(tmpl, "variable lengths differ (found for '%s')"),
          "no German catalogue for stats in this R")
  env <- list2env(.c446_setup())
  fit <- .c446_fit("zz + mal", 2, env)
  msg <- withr::with_language(
    "de", .c446_msg(fit, data.frame(age = c(0, 1), mal = c(0, 1)))
  )
  expect_false(grepl(.c446_cause, msg, fixed = TRUE))
  expect_false(grepl("'mal'", msg, fixed = TRUE))
})
