#' Parse Surv() formula for hazard modeling
#'
#' Extracts time, status, time_lower, time_upper, and predictors from a formula
#' of the form `Surv(time, status) ~ x1 + x2 + ...`.
#' Supports right-censored, left-censored, interval-censored, and
#' counting-process (start-stop) data.
#'
#' For counting-process (start-stop) data, use `Surv(start, stop, event)`.
#' The start times are returned as `time_lower` and stop times as `time`,
#' enabling the likelihood to compute `H(stop) - H(start)` per epoch.
#'
#' `Surv()` and this package code censoring status differently, so the
#' returned `status` is translated, not passed through:
#'
#' | Meaning   | TemporalHazard | `Surv` "left" | `Surv` "interval" |
#' | --------- | -------------- | ------------- | ----------------- |
#' | left      | `-1`           | `0`           | `2`               |
#' | right     | `0`            | --            | `0`               |
#' | event     | `1`            | `1`           | `1`               |
#' | interval  | `2`            | --            | `3`               |
#'
#' Under `type = "interval"`, `Surv()` reuses the `time2` column to hold the
#' status of any non-interval row, so an upper bound is read only where the
#' row is genuinely interval-censored.
#'
#' @param formula A formula object with Surv() on the LHS.
#' @param data A data frame containing variables referenced in the formula.
#' @return A list with elements: time, status, time_lower, time_upper, x
#' @keywords internal
.hzr_parse_formula <- function(formula, data) {
  if (!is.data.frame(data)) {
    stop("'data' must be a data frame.", call. = FALSE)
  }

  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula object.", call. = FALSE)
  }

  data <- .hzr_drop_empty_names(data, formula)

  # Parse the LHS (should be Surv(...))
  lhs <- formula[[2L]]
  rhs <- formula[[3L]]

  # Extract Surv() call
  if (!is.call(lhs) || !grepl("Surv$", deparse(lhs[[1L]]))) {
    stop("Formula LHS must be a Surv() call.", call. = FALSE)
  }

  # Evaluate the Surv() call in `data`, then the formula's environment, as
  # the right-hand side and stats::lm() do (#447). list2env() without a
  # parent hung this off the parser's own frame instead, so a name the
  # response used resolved to a same-named global, or to `data` or `lhs`
  # here, and never to the caller: a silently wrong fit. A formula with no
  # environment falls back to this package's namespace and the search path.
  # `Surv` is bound so the response works without survival attached.
  env_with_surv <- list2env(
    c(as.list(data), list(Surv = survival::Surv)),
    parent = environment(formula) %||% environment(.hzr_parse_formula)
  )
  surv_obj <- eval(lhs, envir = env_with_surv)

  # Surv() returns a Surv object; extract the matrix and attributes
  if (!inherits(surv_obj, "Surv")) {
    stop("Formula LHS must return a Surv object.", call. = FALSE)
  }

  resp <- .hzr_surv_response(surv_obj)

  # Parse RHS (predictors)
  x <- NULL
  if (!is.null(rhs)) {
    .hzr_refuse_offset(formula, "the formula")
    # One-sided formula for model.matrix(), with `.` expanded against `data`
    # without the Surv() variables (#273). See .hzr_expand_rhs().
    rhs_formula <- .hzr_expand_rhs(formula, data)
    # Every distribution carries its own intercept (its baseline parameter),
    # so the design always drops one. Without an intercept in the formula, a
    # factor would code every level, collinear with that parameter (#337).
    # Build the design as if the intercept were present, and say so. The
    # phase-formula counterpart is .hzr_formula_design() (#303).
    rhs_terms <- stats::terms(rhs_formula, data = data)
    if (attr(rhs_terms, "intercept") == 0L &&
          length(attr(rhs_terms, "term.labels")) > 0L) {
      # Classed so that a refit of an already-warned fit can muffle it.
      warning(warningCondition(paste0(
        "The formula `", paste(deparse(formula), collapse = " "),
        "` removes the intercept, which a hazard model cannot do: the ",
        "distribution's baseline parameter -- the one the covariates add ",
        "to -- already plays the intercept role. The ",
        "design is built as if the intercept were present, so factors are ",
        "coded as they would be with it."
      ), class = "hzr_intercept_removed"))
      attr(rhs_terms, "intercept") <- 1L
      rhs_formula <- rhs_terms
    }
    tryCatch({
      x <- stats::model.matrix(rhs_formula, data = data)
      x_contrasts <- attr(x, "contrasts")
      # Remove intercept column if present
      if (ncol(x) > 0 && colnames(x)[1L] == "(Intercept)") {
        x <- x[, -1L, drop = FALSE]
      }
      if (ncol(x) == 0) {
        x <- NULL
      }
    }, error = function(e) {
      stop("Failed to parse formula RHS: ", e$message, call. = FALSE)
    })
  }

  # What predict(newdata = ) needs to rebuild `x` from new rows: the terms,
  # the factor levels and the contrasts seen at fit time (as predict.lm()
  # keeps them). The terms come from model.frame() so that they carry
  # `predvars`: scale(x) and poly(x, 2) then reuse the fit's centre, scale
  # and basis at new rows instead of recomputing them from those rows.
  x_design <- NULL
  if (!is.null(x)) {
    mf <- stats::model.frame(rhs_formula, data = data)
    x_terms <- attr(mf, "terms")
    x_design <- list(
      terms = x_terms,
      xlevels = stats::.getXlevels(x_terms, mf),
      contrasts = x_contrasts,
      # The formula's variables that were columns of `data`: newdata must
      # supply exactly these. Any other variable (`cutoff` in
      # I(x > cutoff)) comes from the formula's environment.
      # .hzr_mask_symbols(), not all.vars(): the name after `$` is never
      # looked up, so cfg$time must not make a `time` column required.
      data_vars = intersect(
        .hzr_mask_symbols(stats::formula(x_terms)[[2L]]), names(data)
      )
    )
  }

  list(
    time = resp$time,
    status = resp$status,
    time_lower = resp$time_lower,
    time_upper = resp$time_upper,
    x = x,
    x_design = x_design,
    surv_type = resp$surv_type
  )
}


#' Write out `.` in a model formula's right-hand side
#'
#' Returns the right-hand side of a two-sided `Surv(...) ~ ...` formula as a
#' one-sided formula, with `.` expanded to every column of `data` that the
#' left-hand side does not use, as `survival::coxph()` does: `terms()` drops
#' those columns itself. Both the global formula (`.hzr_parse_formula()`,
#' #273) and each `hzr_phase(formula = )` (`hazard()`, #277) go through here,
#' so `.` means the same thing in both.
#'
#' @param formula A two-sided formula with the `Surv()` term on the left.
#' @param data The data frame `.` is expanded against.
#' @return A one-sided formula in `environment(formula)`, with no `.` left.
#' @keywords internal
#' @noRd
.hzr_expand_rhs <- function(formula, data) {
  # `.` is written out only where it is a term of its own. Inside a call,
  # terms() leaves it alone -- or, beside a bare `.`, substitutes the SUM of
  # the columns -- and lm() stops with "object '.' not found".
  inside <- .hzr_dot_in_calls(formula[[length(formula)]])
  if (length(inside) > 0L) {
    stop("`.` can stand only as a term of its own, as in `~ .` or ",
         "`~ . - age`; it is inside a function call in ",
         paste0("`", inside, "`", collapse = ", "),
         ", where it is not written out column by column. Write those ",
         "terms out with the column names.", call. = FALSE)
  }
  rhs_formula <- stats::formula(
    stats::delete.response(stats::terms(formula, data = data))
  )
  # When the response uses every column, terms() has nothing to put in
  # place of `.` and leaves it, and model.matrix() would then expand it
  # against all of `data`, response included. Alone, `.` then stands for
  # no column and the model has no covariates. Beside other terms it is
  # refused: replacing the RHS would drop those terms without a word.
  if ("." %in% all.vars(rhs_formula)) {
    if (!identical(all.vars(rhs_formula), ".")) {
      stop("`.` in the formula stands for no column: `data` holds only ",
           "the variables of the Surv() response. Remove `.`, or add the ",
           "covariates to `data`.", call. = FALSE)
    }
    rhs_formula <- stats::reformulate("1", env = environment(rhs_formula))
  }
  rhs_formula
}

#' Find the terms of a formula that use `.` inside a function call
#'
#' Walks the formula operators (`+ - * / : ^ ( %in%`), where `.` is a term
#' of its own, and returns each other call that reaches a `.` symbol. This
#' uses `all.vars()`, not `.hzr_mask_symbols()`: `terms()` substitutes the
#' columns for the `.` in `cfg$.` too, so that is reported.
#'
#' @param e A formula right-hand side (a call or symbol).
#' @return Character vector of deparsed offending terms, possibly empty.
#' @keywords internal
#' @noRd
.hzr_dot_in_calls <- function(e) {
  if (!is.call(e)) return(character(0))
  head <- e[[1L]]
  ops <- c("+", "-", "*", "/", ":", "(", "%in%")
  if (is.symbol(head) && as.character(head) %in% ops) {
    return(unlist(lapply(as.list(e)[-1L], .hzr_dot_in_calls)))
  }
  # The exponent of `^` is a number, never a term.
  if (identical(head, as.symbol("^"))) return(.hzr_dot_in_calls(e[[2L]]))
  if ("." %in% all.vars(e)) {
    return(paste(deparse(e), collapse = " "))
  }
  character(0)
}

#' Drop the columns of `data` named ""
#'
#' A column named "" can be named by no formula, so it can play no part in a
#' model. Two base-R calls in the formula path still fail on it outright:
#' `list2env()` over the data and `terms(formula, data = data)` for a
#' two-sided formula or one containing `.`. Both stop with "attempt to use
#' zero-length variable name". That stopped every fit, and every stepwise
#' refit, on data that merely CARRIED such a column (#470). Only `.` would
#' have reached for the column, so only then is there anything to tell the
#' user. This matches the stepwise default scope, which says the same column
#' "cannot be a stepwise candidate" (#449). An NA name is left alone, because
#' nothing fails on it.
#'
#' @param data A data frame.
#' @param formula The formula about to be read against `data`, or `NULL` to
#'   drop silently, for a caller that is not expanding `.` for the user.
#' @param where Where `.` appears, for the warning, e.g. `" in phase 'early'"`.
#' @return `data` without the ""-named columns.
#' @noRd
.hzr_drop_empty_names <- function(data, formula = NULL, where = "") {
  empty <- !is.na(names(data)) & !nzchar(names(data))
  if (!any(empty)) return(data)
  if (!is.null(formula) && "." %in% all.vars(formula[[length(formula)]])) {
    one <- sum(empty) == 1L
    warning(sum(empty), if (one) " column" else " columns",
            " of `data` named \"\" ", if (one) "is" else "are",
            " left out of `.`", where, ": a model formula cannot name ",
            if (one) "it" else "them", ". Rename ", if (one) "it" else "them",
            " to include ", if (one) "it" else "them", ".", call. = FALSE)
  }
  data[!empty]
}


#' Stop on an offset() term in a model formula
#'
#' `model.matrix()` leaves an `offset()` term out of the design, and no
#' caller reads it back, so a fit with one was the fit without it. Until
#' there is a decided answer for how an offset enters each phase of the
#' multiphase hazard, it is refused. Offsets are found the way `terms()`
#' finds them, so `stats::offset(x)`, which `terms()` reads as an ordinary
#' covariate and `model.matrix()` keeps, is not refused.
#'
#' @param formula A one- or two-sided formula. `.` is allowed unexpanded.
#' @param where Where the formula came from, for the message.
#' @return `NULL`, invisibly; called for its error.
#' @keywords internal
#' @noRd
.hzr_refuse_offset <- function(formula, where) {
  tt <- stats::terms(formula, allowDotAsName = TRUE)
  off <- attr(tt, "offset")
  if (is.null(off)) return(invisible(NULL))
  # "variables" is list(v1, v2, ...), so variable i is element i + 1.
  terms_txt <- vapply(
    off,
    function(i) {
      paste(deparse(attr(tt, "variables")[[i + 1L]], width.cutoff = 500L),
            collapse = " ")
    },
    character(1L)
  )
  one <- length(terms_txt) == 1L
  stop("`", paste(terms_txt, collapse = "`, `"), "` in ", where,
       if (one) " is an offset" else " are offsets",
       ", and offsets are not supported: hazard() would fit the model ",
       "without ", if (one) "it" else "them", ". Remove the offset() ",
       if (one) "term." else "terms.", call. = FALSE)
}


#' Read a Surv object into this package's response vectors
#'
#' The one place a `survival::Surv()` object is translated, called by both
#' interfaces: `.hzr_parse_formula()` for the formula's left-hand side, and
#' `hazard()` when a `Surv` is passed as `status`. Keeping a single copy is
#' the point. The vector path used to take the second column unchanged,
#' which misread left-censored rows as right-censored, and for `"interval"`
#' and `"counting"` is not the status column at all (#226).
#'
#' The translation is driven by `attr(surv_obj, "type")`, never by the codes
#' observed: a right-censored vector and a `"left"` one both hold only 0 and
#' 1, with different meanings. `type = "interval2"` arrives here as
#' `"interval"`, because `Surv()` converts it.
#'
#' @param surv_obj A `Surv` object.
#' @return A list with `time`, `status`, `time_lower`, `time_upper` (either
#'   bound may be `NULL`) and `surv_type`.
#' @keywords internal
#' @noRd
.hzr_surv_response <- function(surv_obj) {
  surv_type <- attr(surv_obj, "type")
  surv_mat <- unclass(surv_obj)

  if (surv_type == "right") {
    # Format: [time, status]
    time <- surv_mat[, 1L]
    status <- surv_mat[, 2L]
    time_lower <- NULL
    time_upper <- NULL
  } else if (surv_type == "left") {
    # Format: [time, status], where Surv codes 1 = event, 0 = left-censored.
    # TemporalHazard codes left-censoring as -1; passing 0 through would
    # silently read these rows as right-censored.
    time <- surv_mat[, 1L]
    status <- ifelse(surv_mat[, 2L] == 0, -1, 1)
    time_lower <- NULL
    time_upper <- surv_mat[, 1L]
  } else if (surv_type == "interval") {
    # Format: [time1, time2, status], where Surv codes
    #   0 = right-censored, 1 = event, 2 = left-censored, 3 = interval.
    # Map onto TemporalHazard's 0 / 1 / -1 / 2.
    surv_status <- surv_mat[, 3L]
    status <- c(0, 1, -1, 2)[surv_status + 1L]
    time <- surv_mat[, 1L]

    # Surv stores the status in `time2` for every non-interval row, so that
    # column is a sentinel except where surv_status == 3.
    is_interval <- surv_status == 3
    time_upper <- ifelse(is_interval, surv_mat[, 2L], time)

    # `time_lower` doubles as the counting-process entry time for status
    # 0 and 1, where the likelihood forms H(stop) - H(start).  Surv
    # "interval" carries no left truncation, so entry time is 0 outside the
    # interval rows; using `time` there would cancel those rows out.
    time_lower <- ifelse(is_interval, surv_mat[, 1L], 0)
  } else if (surv_type == "counting") {
    # Start-stop (counting process) format: Surv(start, stop, event)
    # Used for repeating events / epoch-decomposed longitudinal data.
    # Each epoch contributes H(stop) - H(start) to the likelihood.
    time_lower <- surv_mat[, 1L]  # entry (start) time
    time <- surv_mat[, 2L]        # exit (stop) time
    time_upper <- NULL
    status <- surv_mat[, 3L]
  } else {
    stop("Unsupported Surv() type: ", surv_type, call. = FALSE)
  }

  list(
    time = time,
    status = status,
    time_lower = time_lower,
    time_upper = time_upper,
    surv_type = surv_type
  )
}


#' Refuse `predict(newdata = )` where `newdata`'s `time` would be misread
#'
#' A formula symbol is looked up in `newdata` first, so a model whose
#' formula uses a variable named `time` (a data column or a constant such
#' as `I(age > time)`) would read `newdata$time` for it (#270). For the
#' time-based types that column is the prediction time, so any such variable
#' is refused. For the eta-based types (no prediction time) a `time` data
#' column is a genuine covariate and is read as one; only a `time` constant
#' is refused, and only when `newdata` has a `time` column to mask it.
#'
#' @param object A fitted `hazard` object.
#' @param newdata The `newdata` data frame.
#' @param time_based `TRUE` when `newdata$time` is the prediction time.
#' @return `NULL`, invisibly; stops when `newdata$time` would be misread.
#' @keywords internal
#' @noRd
.hzr_check_time_covariate <- function(object, newdata, time_based) {
  design <- object$data$x_design
  x_cols <- colnames(object$data$x)
  from_data <- if (!is.null(design)) design$data_vars else x_cols
  # The symbols a formula looks up; .hzr_mask_symbols() skips the name after
  # `$`, so cfg$time is not a variable `time`.
  rhs_symbols <- function(f) .hzr_mask_symbols(f[[length(f)]])
  used <- if (is.null(design) || .hzr_uses_design_columns(object, newdata)) {
    # Design columns are used as they are and nothing is evaluated, so only
    # a design column literally named `time` collides.
    x_cols
  } else {
    # What model.frame() evaluates: the predvars the fit recorded (where
    # scale()'s centre is already a number), otherwise the formula.
    pv <- attr(design$terms, "predvars")
    if (is.null(pv)) {
      rhs_symbols(stats::formula(design$terms))
    } else {
      .hzr_mask_symbols(pv)
    }
  }
  phases <- object$fit$phases
  if (is.null(phases)) phases <- object$spec$phases
  for (nm in names(phases)) {
    # Only a phase the fit built from its own formula evaluates it; one the
    # fit ignored (a vector-interface fit) cannot misread `time`. The
    # routing helper decides, as it does for predict().
    ph <- phases[[nm]]
    if (!is.null(ph$formula) && !.hzr_phase_inherits_global(object, nm)) {
      used <- c(used, rhs_symbols(ph$formula))
    }
  }
  misread <- if (time_based) {
    "time" %in% used
  } else {
    "time" %in% names(newdata) && "time" %in% setdiff(used, from_data)
  }
  if (misread) {
    stop("The model uses a variable named 'time', but in 'newdata' the ",
         "column 'time' is the prediction time or would stand in for that ",
         "variable, so the model cannot be evaluated there. This stops ",
         "the survival, cumulative hazard and multiphase predictions, and ",
         "hzr_gof() and (for a single-distribution model) hzr_deciles(), ",
         "which build 'newdata' themselves. Rename the variable and refit.",
         call. = FALSE)
  }
  invisible(NULL)
}


#' Covariate design for `predict(newdata = )` on a single-distribution fit
#'
#' Matches `newdata`'s covariates to the fit by name, through
#' `.hzr_global_design()`, so their column order does not matter (#267).
#'
#' @param object A fitted `hazard` object.
#' @param newdata Data frame of new rows, possibly with a `time` column.
#' @return `NULL` when `newdata` has no covariate columns (the time-based
#'   types then evaluate the baseline, every covariate at 0) or the fit has
#'   no covariates; otherwise a numeric matrix of the fit's global columns.
#'   An object that stored no `x` but has covariate coefficients leaves
#'   position as the only mapping, so its columns are taken as given.
#' @keywords internal
#' @noRd
.hzr_newdata_design <- function(object, newdata, drop_time = TRUE) {
  covs <- newdata[, names(newdata) != "time", drop = FALSE]
  if (is.null(object$data$x)) {
    # A fit with no covariates uses none of newdata's other columns (#300).
    n_shape <- .hzr_shape_parameter_count(object$spec$dist)
    if (ncol(covs) == 0L || length(object$fit$theta) <= n_shape) {
      return(NULL)
    }
    # Position is the only mapping left, and that is worth saying out loud.
    # The columns are matched to coefficients in the order `newdata` happens
    # to supply them, so a caller who reorders or renames them, or adds one,
    # gets different numbers with nothing else changing. The fit itself is
    # what is missing a design: `hazard()` refuses to build such an object
    # now (#375), so one can only arrive from an older version or by hand.
    warning(
      "This model stored no design matrix, so 'newdata' columns are matched ",
      "to its ", length(object$fit$theta) - n_shape,
      " covariate coefficient",
      if (length(object$fit$theta) - n_shape == 1L) "" else "s",
      " BY POSITION, in the order supplied (",
      paste(utils::head(colnames(covs), 3L), collapse = ", "),
      if (ncol(covs) > 3L) ", ..." else "",
      "). Reordering or renaming them silently changes the predictions. ",
      "Refit the model so the design is stored and the mapping is by name.",
      call. = FALSE
    )
    return(as.matrix(covs))
  }
  # Where `time` is not the prediction time (the eta-based types without
  # time windows), it may itself be the covariate.
  if (!drop_time) covs <- newdata
  if (ncol(covs) == 0L) {
    return(NULL)
  }
  .hzr_global_design(object, newdata)
}


#' The newdata frame a formula design is rebuilt from
#'
#' Shared by the global and the per-phase rebuild, so the two follow one
#' rule: `newdata` supplies only the model's `data` columns. Every other
#' formula symbol (a constant such as `cutoff` in `I(age > cutoff)`, spline
#' knots, or an object kept outside `data`) resolves from the formula's
#' environment, so a same-named `newdata` column can never stand in for it.
#' A term that took row-level values from outside `data` is then refused by
#' `.hzr_check_equivariant()`, and named by `.hzr_outside_rows_term()`.
#'
#' @param newdata Data frame of new rows.
#' @param data_vars The formula's fitting-data variables.
#' @return `newdata` with only the `data_vars` columns.
#' @keywords internal
#' @noRd
.hzr_newdata_frame <- function(newdata, data_vars) {
  newdata[, intersect(names(newdata), data_vars), drop = FALSE]
}


#' Rebuild a stored formula design at new rows
#'
#' The one rebuild both `predict(newdata = )` routes use, the global design
#' (`.hzr_global_design()`) and a phase's own formula
#' (`.hzr_phase_newdata_design()`) (#271): the fit's terms, factor levels and
#' contrasts, so a factor given as a single label still codes to the fit's
#' columns. `newdata` supplies only the data columns, and a term that does
#' not follow its rows is refused; see `.hzr_newdata_frame()`,
#' `.hzr_check_equivariant()` and `.hzr_outside_rows_term()`.
#'
#' @param design A stored design: `terms`, `xlevels`, `contrasts`,
#'   `data_vars`.
#' @param newdata Data frame of new rows.
#' @param cols The fit's column names, selected in the fit's order.
#' @param where Text naming the design, for messages.
#' @return Numeric matrix with `nrow(newdata)` rows and columns `cols`.
#' @keywords internal
#' @noRd
.hzr_rebuild_design <- function(design, newdata, cols, where) {
  .hzr_warn_row_dependent(design$terms, where)
  build <- function(x) {
    nd <- .hzr_newdata_frame(x, design$data_vars)
    mf <- stats::model.frame(design$terms, data = nd, xlev = design$xlevels,
                             na.action = stats::na.pass)
    stats::model.matrix(design$terms, data = mf,
                        contrasts.arg = design$contrasts)
  }
  mm <- tryCatch(
    .hzr_check_equivariant(build, newdata,
                           attr(design$terms, "term.labels"), where),
    error = function(e) e
  )
  if (inherits(mm, "error")) {
    # Only now, with the build already failed or short, is it worth
    # evaluating the variables to name a term. Nothing extra runs on the
    # path that succeeds, so `model.frame()`'s one shared mask, its
    # evaluation count and its errors are exactly what they were (#409).
    #
    # And only for a failure that IS about row counts: a condition raised by
    # the caller's own code inside a term keeps its class, message and
    # attributes, even when some other term happens to be row-mismatched
    # (#430 review).
    if (.hzr_from_design_build(mm)) {
      term <- .hzr_outside_rows_term(
        design$terms, .hzr_newdata_frame(newdata, design$data_vars)
      )
      if (length(term)) {
        # Our own backstop says nothing the note does not. Any other build
        # failure is APPENDED, not replaced: the named term is a fact about
        # row counts, not a verified cause, and the build may have failed for
        # another reason first (a list-valued term, a model.frame() call
        # inside the user's own term). Appending keeps both true and loses
        # neither, so no test of causation is needed (#446).
        cause <- if (.hzr_row_symptom(mm, design$terms)) {
          NULL
        } else {
          conditionMessage(mm)
        }
        .hzr_stop_unmatched_rows(term, where, nrow(newdata), cause)
      }
    }
    stop(mm)
  }
  mm[, cols, drop = FALSE]
}


# Functions whose value at a row depends on the other rows they are given.
# predict(newdata = ) evaluates them over newdata's rows, as predict.lm()
# does, unless model.frame()'s predvars fixed them at fit time (#331).
.hzr_row_dependent_functions <- c(
  "mean", "weighted.mean", "median", "min", "max", "range", "quantile",
  "fivenum", "IQR", "mad", "sd", "var", "sum", "prod", "ave", "length",
  "nrow", "NROW", "rank", "order", "sort", "rev", "cumsum", "cumprod",
  "cummin", "cummax", "diff", "scale", "poly", "ns", "bs", "factor",
  "as.factor", "droplevels", "cut"
)


#' Warn when a rebuilt design computes a statistic over newdata's rows
#'
#' A term such as `I(age - min(age))` or `I(scale(age)^2)` is evaluated over
#' `newdata`'s rows, so its value at a row depends on which rows are given
#' (#331). A top-level `scale()`, `poly()`, `ns()` or `bs()` term is not:
#' `model.frame()` rewrites it in the terms' `predvars` with the fit's centre,
#' basis or knots, or leaves it unchanged when it takes nothing from the rows
#' (raw `poly()`, `scale(center = FALSE, scale = FALSE)`). A top-level
#' `factor()` term takes the fit's levels through `xlev`. `cut()` counts
#' unless its breaks are written as several numbers. The list of functions
#' is closed: a function not on it, including a user's, is not detected.
#'
#' @param terms The design's terms, carrying `predvars`.
#' @param where Text naming the design, for messages.
#' @return `NULL`, invisibly; warns once, naming every such term.
#' @keywords internal
#' @noRd
.hzr_warn_row_dependent <- function(terms, where) {
  vars <- as.list(attr(terms, "variables"))[-1L]
  pv <- attr(terms, "predvars")
  pv <- if (is.null(pv)) vars else as.list(pv)[-1L]
  head_name <- function(e) {
    h <- e[[1L]]
    if (is.symbol(h)) {
      return(as.character(h))
    }
    if (is.call(h) && length(h) == 3L && is.symbol(h[[1L]]) &&
          as.character(h[[1L]]) %in% c("::", ":::")) {
      return(as.character(h[[3L]]))
    }
    ""
  }
  found <- function(e) {
    if (!is.call(e)) {
      return(character(0))
    }
    nm <- head_name(e)
    hit <- nm %in% .hzr_row_dependent_functions
    if (nm == "cut") {
      breaks <- if ("breaks" %in% names(e)) e[["breaks"]] else e[3L][[1L]]
      several <- (is.numeric(breaks) && length(breaks) > 1L) ||
        (is.call(breaks) && identical(breaks[[1L]], as.name("c")) &&
           length(breaks) > 2L)
      hit <- !several
    }
    c(if (hit) nm, unlist(lapply(as.list(e)[-1L], found)))
  }
  terms_hit <- character(0)
  fns <- character(0)
  for (i in seq_along(vars)) {
    v <- vars[[i]]
    p <- pv[[i]]
    fixed <- is.call(p) &&
      (!identical(v, p) ||
         head_name(p) %in% c("factor", "as.factor", "scale", "poly", "ns",
                             "bs"))
    f <- if (fixed) unlist(lapply(as.list(p)[-1L], found)) else found(p)
    if (length(f) > 0L) {
      terms_hit <- c(terms_hit, paste(deparse(v), collapse = " "))
      fns <- c(fns, f)
    }
  }
  if (length(terms_hit) > 0L) {
    msg <- paste0(
      "predict(newdata =): ", paste0("'", terms_hit, "'", collapse = ", "),
      " of ", where, " computes ", paste0(unique(fns), "()", collapse = ", "),
      " over the rows of 'newdata', not the data the model was fitted to, ",
      "so a row's prediction depends on the other rows given. See ",
      "?predict.hazard."
    )
    # Classed, so predict() can gather one per phase into one warning.
    warning(structure(class = c("hzr_row_dependent", "warning", "condition"),
                      list(message = msg, call = NULL)))
  }
  invisible(NULL)
}


#' The kind of a column, as the newdata type check compares it
#'
#' @param v A column.
#' @return A single string.
#' @keywords internal
#' @noRd
.hzr_column_kind <- function(v) {
  if (inherits(v, "difftime")) {
    return(paste("difftime in", units(v)))
  }
  if (inherits(v, "Date")) {
    return("Date")
  }
  if (inherits(v, "POSIXt")) {
    return("date-time")
  }
  if (is.factor(v) || is.character(v)) {
    return("character or factor")
  }
  if (is.logical(v)) {
    return("logical")
  }
  if (is.numeric(v)) {
    return("numeric")
  }
  class(v)[1L]
}


#' Warn when a newdata column has another type than the fitting data's
#'
#' The formula is evaluated on `newdata` as given (#334): a numeric column
#' given as character compares as strings, and a `difftime` in other units
#' is used in those units. A factor given as labels, or an integer for a
#' double, is not a mismatch. Compared against the fitting data the fit
#' kept (`data$frame`, 1.1.0 onward); a fit without it is not checked.
#'
#' @param object A fitted `hazard` object.
#' @param newdata Data frame of new rows.
#' @return `NULL`, invisibly; warns once, naming every mismatched column.
#' @keywords internal
#' @noRd
.hzr_warn_newdata_types <- function(object, newdata) {
  frame <- object$data$frame
  if (!is.data.frame(frame)) {
    return(invisible(NULL))
  }
  vars <- object$data$x_design$data_vars
  phases <- object$fit$phases
  if (is.null(phases)) phases <- object$spec$phases
  for (nm in names(phases)) {
    design <- object$fit$x_design[[nm]]
    vars <- c(vars, if (!is.null(design)) {
      design$data_vars
    } else if (!is.null(phases[[nm]]$formula)) {
      all.vars(phases[[nm]]$formula)
    })
  }
  vars <- intersect(unique(vars), intersect(names(newdata), names(frame)))
  bad <- character(0)
  for (v in vars) {
    now <- .hzr_column_kind(newdata[[v]])
    was <- .hzr_column_kind(frame[[v]])
    if (!identical(now, was)) {
      bad <- c(bad, paste0("'", v, "' is ", now, " but was ", was))
    }
  }
  if (length(bad) > 0L) {
    warning("predict(newdata =): in 'newdata', ", paste(bad, collapse = ", "),
            " in the data the model was fitted to; the formula is ",
            "evaluated on 'newdata' as given. See ?predict.hazard.",
            call. = FALSE)
  }
  invisible(NULL)
}


#' Refuse formula variables given beside the design columns with some missing
#'
#' The design route would ignore any formula variable given beside the
#' design columns, and without the missing ones the variables cannot be
#' rebuilt, so a mix is refused rather than guessed (#272). A variable that
#' is itself a design column (numeric `age`) counts only if another term is
#' built from it (`I(age^2)`, `age:grp`): a changed `age` would leave those
#' columns stale. Shared by the global and the phase route (#271).
#'
#' @param vars The formula's data variables.
#' @param cols The fit's design column names.
#' @param labels The terms' labels.
#' @param newdata Data frame of new rows.
#' @param of Text naming the design after "design columns", for messages.
#' @return `NULL`, invisibly; stops on a mix.
#' @keywords internal
#' @noRd
.hzr_refuse_variable_mix <- function(vars, cols, labels, newdata, of = "") {
  missing <- setdiff(vars, names(newdata))
  feeds_derived <- unlist(lapply(labels, function(label) {
    v <- all.vars(parse(text = label)[[1L]])
    if (identical(v, label)) character(0) else v
  }))
  counted <- union(setdiff(vars, cols), intersect(vars, feeds_derived))
  given <- intersect(counted, names(newdata))
  if (length(given) > 0L) {
    stop("'newdata' gives the formula variable(s) ",
         paste0("'", given, "'", collapse = ", "), " but lacks ",
         paste0("'", missing, "'", collapse = ", "),
         ", while carrying the fitted design columns", of, ". Give all of ",
         "the formula's variables, so the design can be rebuilt from them.",
         call. = FALSE)
  }
  invisible(NULL)
}


#' Refuse newdata that lacks a covariate column
#'
#' A covariate must come from `newdata` itself: looked up in the formula's
#' environment, a stray object of its name would silently stand in for it.
#'
#' @param missing The covariate names `newdata` lacks.
#' @param who Text naming the design, for messages.
#' @return `NULL`, invisibly; stops when any is missing.
#' @keywords internal
#' @noRd
.hzr_refuse_missing_vars <- function(missing, who) {
  if (length(missing) > 0L) {
    stop("'newdata' lacks the covariate column(s) ",
         paste0("'", missing, "'", collapse = ", "),
         " that ", who, " uses. Columns are matched by name.", call. = FALSE)
  }
  invisible(NULL)
}


#' Build a newdata design, refusing terms that do not follow newdata's rows
#'
#' A term built from `newdata`'s columns is row-wise: shifting `newdata`'s
#' rows shifts the design's rows the same way. A term that took row-level
#' values from outside `data` (a vector, matrix, list or environment in the
#' formula's environment) does not move with them, so the design is rebuilt
#' with the rows cyclically shifted and any column that does not follow is
#' refused, naming its term. This does not depend on the shape of the
#' outside object. One row cannot be shifted, so the row-count backstop
#' (`.hzr_check_design_rows()`) is what refuses it, and
#' `.hzr_outside_rows_term()` then names the term.
#'
#' @param build Function of a data frame of new rows, returning the model
#'   matrix with its `assign` attribute.
#' @param newdata Data frame of new rows.
#' @param labels The terms' labels, indexed by `assign`.
#' @param where Text naming the design, for messages.
#' @return The model matrix built from `newdata`.
#' @keywords internal
#' @noRd
.hzr_check_equivariant <- function(build, newdata, labels, where) {
  mm <- build(newdata)
  .hzr_check_design_rows(mm, newdata, where)
  n <- nrow(newdata)
  if (n < 2L) {
    return(mm)
  }
  s <- c(2:n, 1L)
  ms <- build(newdata[s, , drop = FALSE])
  .hzr_check_design_rows(ms, newdata, where)
  b <- mm[s, , drop = FALSE]
  # Each column's tolerance is scaled to its spread in newdata, so a small
  # variation is still resolved, plus a few ulps of its magnitude for
  # summation-order noise (scale(age) averages reordered rows). The limit:
  # outside-data variation in a column below sqrt(eps) times its spread
  # plus ~64 ulps of its magnitude is not detected (a column wholly from
  # outside `data` is caught down to the ulps; one mixing a data column
  # with an outside part, as in I(age + zt), only down to sqrt(eps) of the
  # spread). The error then left in that column is within the same band.
  tol <- vapply(seq_len(ncol(b)), function(j) {
    f <- b[is.finite(b[, j]), j]
    if (length(f) == 0L) {
      return(0)
    }
    sqrt(.Machine$double.eps) * (max(f) - min(f)) +
      64 * .Machine$double.eps * max(abs(f))
  }, numeric(1))
  same <- abs(ms - b) <= rep(tol, each = nrow(b))
  same[is.na(ms) & is.na(b)] <- TRUE
  same[is.na(same)] <- FALSE
  bad <- which(colSums(!same) > 0L)
  if (length(bad) > 0L) {
    term <- unique(c("(Intercept)", labels)[attr(mm, "assign")[bad] + 1L])
    .hzr_stop_outside_term(term, where)
  }
  mm
}


#' Name a list of terms the same way wherever one is refused
#'
#' @param term Character vector of term labels.
#' @noRd
.hzr_term_list <- function(term) {
  paste0("'", term, "'", collapse = ", ")
}


#' Refuse model terms that take row-level values from outside `data`
#'
#' For the equivariance check (`.hzr_check_equivariant()`), which has
#' established the cause: the term did not follow a cyclic shift of
#' `newdata`'s rows, which a term built from those rows cannot do.
#' @param term Character vector of term labels.
#' @param where Text naming the design.
#' @noRd
.hzr_stop_outside_term <- function(term, where) {
  stop("term ", .hzr_term_list(term), " of ", where,
       " uses row-level values taken from outside `data`; ",
       "predict(newdata =) cannot rebuild them for new rows. Move them ",
       "into `data` as columns and refit.", call. = FALSE)
}


#' Refuse a term that does not give one value per row of `newdata`
#'
#' For the diagnosis (`.hzr_outside_rows_term()`), which has established
#' only the row count. Outside-`data` values are ONE cause; a length-changing
#' function of a `data` column, such as `unique()` or `stats::na.omit()`, is
#' another, and for that one "move it into `data`" is advice the user cannot
#' follow. The message gives both rather than asserting the first (#409).
#' @param term Character vector of term labels.
#' @param where Text naming the design.
#' @param n Number of rows in `newdata`.
#' @param cause The failed build's own message, appended after the note so
#'   the user sees what the build actually reported. The note names a term
#'   that is row-mismatched, which is true whatever the build failed on; it
#'   does not claim to explain that failure (#446). `NULL` for our own
#'   backstop, whose message the note already covers.
#' @noRd
.hzr_stop_unmatched_rows <- function(term, where, n, cause = NULL) {
  cause <- if (length(cause) && any(nzchar(cause))) {
    paste0("\nRebuilding the design for 'newdata' failed with: ",
           paste(cause, collapse = " "))
  }
  stop("term ", .hzr_term_list(term), " of ", where,
       " does not give one value per row of 'newdata' (", n, " row(s)), so ",
       "predict(newdata =) cannot rebuild it for new rows. Either the term ",
       "takes row-level values from outside `data`, such as a vector in the ",
       "formula's environment, in which case move those into `data` as ",
       "columns and refit; or it uses a length-changing function, such as ",
       "unique() or stats::na.omit(), which has no value to give for a new ",
       "row.", cause, call. = FALSE)
}


#' Is this build failure only the row mismatch the note already reports?
#'
#' True for our own backstop, and for `model.frame()`'s length error when the
#' variable it names is one of the design's own. Appending either after the
#' named-term note adds nothing but a second name, and in `~ zz + mal` that
#' name is `mal`, a column `newdata` supplied correctly (#409). Anything else
#' is appended so the user sees it (#446): a list-valued term, a factor in
#' the formula's environment whose levels changed, or a length error from a
#' `model.frame()` call inside the user's own term when its variable is not
#' one of the design's. When it is, that inner error is read as the same
#' mismatch and not appended, as before #446.
#'
#' An unseen level of a `newdata` factor is not reached here: when some term
#' is row-mismatched, `model.frame()` fails on lengths before it reads
#' `xlev`, so the note is all the user sees until that term is fixed.
#'
#' The template is read through `gettext()` in the domain the C code uses, so
#' the match follows the session's language. If it ever fails to match, the
#' message is appended: a redundant line, never a lost one.
#' @param e The condition the build raised.
#' @param terms The stored terms object.
#' @return `TRUE` when the condition says nothing beyond the note.
#' @noRd
.hzr_row_symptom <- function(e, terms) {
  if (inherits(e, "hzr_design_rows_error")) {
    return(TRUE)
  }
  tmpl <- gettext("variable lengths differ (found for '%s')",
                  domain = "stats")
  parts <- strsplit(tmpl, "%s", fixed = TRUE)[[1L]]
  # One string, or no match: a message of any other shape is appended, never
  # allowed to stop the note from being raised.
  msg <- conditionMessage(e)
  if (!is.character(msg) || length(msg) != 1L || is.na(msg)) {
    return(FALSE)
  }
  if (length(parts) != 2L || !startsWith(msg, parts[1L]) ||
        !endsWith(msg, parts[2L])) {
    return(FALSE)
  }
  found <- substr(msg, nchar(parts[1L]) + 1L,
                  nchar(msg) - nchar(parts[2L]))
  vars <- vapply(as.list(attr(terms, "variables"))[-1L],
                 function(v) paste(deparse(v, width.cutoff = 500L),
                                   collapse = " "),
                 character(1))
  found %in% vars
}


#' Did this condition come from building the design, rather than user code?
#'
#' `predict(newdata = )` replaces a build failure with a named-term refusal,
#' and must not do that to a condition the caller raised inside one of their
#' own terms: `~ I(ff(age)) + zz`, where `ff()` fails and `zz` merely happens
#' to be row-mismatched, lost the caller's class and message and blamed `zz`
#' (#430 review). The two are told apart by `conditionCall()`, which is the
#' building function for a design failure and the user's own call otherwise.
#'
#' Matching the CALL rather than the message is deliberate: both base
#' messages ("variable lengths differ", "length of 'dimnames' ...") come from
#' C and are translated, so a message test would quietly stop working outside
#' an English locale, which no CI here would catch. Our own backstop
#' carries no call and is recognised by its class instead.
#'
#' A user function that itself calls `model.frame()` or `model.matrix()` and
#' fails inside it is read as a design failure too: `conditionCall()` reports
#' the same callee for both. The user's error is still shown, after the note,
#' unless it is a length error naming one of the design's own variables,
#' which `.hzr_row_symptom()` cannot tell from the build's (#446).
#'
#' @param e A condition.
#' @return `TRUE` when the condition came from the design build.
#' @noRd
.hzr_from_design_build <- function(e) {
  if (inherits(e, "hzr_design_rows_error")) {
    return(TRUE)
  }
  cl <- conditionCall(e)
  if (!is.call(cl)) {
    return(FALSE)
  }
  fn <- paste(deparse(cl[[1L]]), collapse = "")
  fn %in% c("model.frame", "model.frame.default", "model.matrix",
            "model.matrix.default", "stats::model.frame",
            "stats::model.frame.default", "stats::model.matrix",
            "stats::model.matrix.default")
}


#' Name a term whose variable has the wrong number of rows for `newdata`
#'
#' A DIAGNOSIS, run only after `model.frame()` has already failed or
#' returned the wrong rows. It never decides whether a prediction happens:
#' it only names a term for a call that is already failing, and the caller
#' re-raises the original condition when this names nothing.
#'
#' The variables are evaluated in ONE mask, in order, as `model.frame()`
#' evaluates them, so a term that assigns into the mask (`I(zz <- age)`) is
#' visible to a later term that reads it. Evaluating them separately named
#' terms that were fine (#430 review).
#'
#' `newdata` supplies only the fit's data columns, so a model-frame
#' variable evaluated there whose row count is not `newdata`'s cannot be
#' matched to `newdata`'s rows. The usual cause is row-level values from
#' outside `data` (a vector in the formula's environment), but it is not
#' the only one: a length-changing function of a `data` column,
#' `I(unique(age))` or
#' `I(as.numeric(stats::na.omit(age)))`, lands here too. The row count alone
#' does not tell them apart, so the message names both
#' (`.hzr_stop_unmatched_rows()`). Left to `model.frame()`, either failed
#' with "variable lengths differ", naming whichever variable it compared
#' against, or reached the row-count backstop, which names no term (#409).
#' A scalar or a knot vector passed as an argument is not a model-frame
#' variable of the wrong length, so it is untouched. A variable that fails
#' to evaluate names nothing, which leaves the original error to propagate.
#' @param terms The stored terms object.
#' @param nd The newdata frame, restricted to the data columns.
#' @return Character vector of term labels, empty when nothing is wrong.
#' @noRd
.hzr_outside_rows_term <- function(terms, nd) {
  vars <- attr(terms, "predvars")
  if (is.null(vars)) vars <- attr(terms, "variables")
  vars <- as.list(vars)[-1L]
  factors <- attr(terms, "factors")
  if (!length(vars) || !length(factors)) {
    return(character(0))
  }
  env <- environment(terms)
  if (is.null(env)) env <- parent.frame()
  # ONE mask, evaluated in order, because that is what `model.frame()` does.
  # A term that assigns, `I(zz <- age)`, has to be visible to a later term
  # that reads it: evaluated in separate masks the diagnosis instead found
  # the formula environment's unrelated `zz` and named `I(zz^2)` as well as
  # the genuinely mismatched term, sending the user to repair a term that
  # was fine (#430 review). `vapply()` evaluates in order, and `mask`
  # persists across the calls, so the assignment carries.
  mask <- list2env(as.list(nd), parent = env)
  wrong <- vapply(vars, function(v) {
    val <- tryCatch(eval(v, mask), error = function(e) NULL)
    !is.null(val) && NROW(val) != nrow(nd)
  }, logical(1))
  if (!any(wrong)) {
    return(character(0))
  }
  # By POSITION, not by a deparsed string: `deparse()` breaks at 60
  # characters and indents the continuation, so a joined key never equals
  # the wide rowname `terms()` stores, and every long term went unnamed.
  # The factors matrix has one row per entry of `variables`, in order.
  rows <- rownames(factors)[wrong]
  colnames(factors)[colSums(factors[rows, , drop = FALSE] != 0) > 0]
}


#' Refuse a rebuilt design whose rows are not newdata's
#'
#' A backstop: a formula variable taken from anywhere but `newdata` (a
#' fitting-length vector in the environment, say) would give the design the
#' fitting rows, and every prediction would silently be for the wrong rows.
#'
#' @param mm The rebuilt model matrix.
#' @param newdata Data frame of new rows.
#' @param where Text naming the design, for messages.
#' @return `NULL`, invisibly; stops on a row-count mismatch.
#' @keywords internal
#' @noRd
.hzr_check_design_rows <- function(mm, newdata, where) {
  if (nrow(mm) != nrow(newdata)) {
    # Classed, not merely worded: `.hzr_rebuild_design()` has to tell this
    # failure from a user's error raised inside a term, and this one carries
    # no call to identify it by (#430 review).
    stop(structure(
      class = c("hzr_design_rows_error", "error", "condition"),
      list(
        message = paste0(
          "The design rebuilt for ", where, " has ", nrow(mm), " rows for ",
          nrow(newdata), " row(s) of 'newdata': a term uses row-level values ",
          "taken from outside `data`, which predict(newdata =) cannot rebuild ",
          "for new rows. Move them into `data` as columns and refit."
        ),
        call = NULL
      )
    ))
  }
  invisible(NULL)
}


#' Does a multiphase phase inherit the global design?
#'
#' The fit builds a phase from its own formula only on the formula
#' interface; otherwise the phase takes the global `x` (window-expanded
#' under `time_windows`). `predict(newdata = )` and `hzr_gof()` both need to
#' know which, and both call this one helper so they cannot drift.
#'
#' The fit's record, `attr(fit$x_list, "from_formula")`, decides when it is
#' there. A fit saved before that record (no tag through v1.2.9 has it)
#' falls back to its columns: a phase with no formula inherits, and a phase
#' with one inherits only if its stored design IS the inherited one: the
#' same column names and the same values as `data$x`, expanded at the stored
#' times under `time_windows`. That keeps a 1.0.3-era fit, which kept neither
#' the record nor its data, on the phase formula it was fitted with. Names
#' alone are not enough under `time_windows`: a phase formula can use
#' columns named like the expanded ones (`x1_w1`, `x1_w2`) that hold other
#' covariates, and reading it as inherited swapped them for the global ones
#' (#658). A phase formula whose design equals the inherited one in names
#' and values is read as inheriting; both routes then build the same design
#' at the fitted times.
#'
#' @param object A fitted multiphase `hazard` object.
#' @param nm Phase name.
#' @return A single logical: `TRUE` if the phase inherits the global design.
#' @keywords internal
#' @noRd
.hzr_phase_inherits_global <- function(object, nm) {
  from_formula <- attr(object$fit$x_list, "from_formula")
  if (!is.null(from_formula)) {
    return(!isTRUE(unname(from_formula[nm])))
  }
  phases <- object$fit$phases
  if (is.null(phases)) phases <- object$spec$phases
  if (is.null(phases[[nm]]$formula)) {
    return(TRUE)
  }
  time_windows <- object$spec$time_windows
  inherited <- if (!is.null(time_windows) && !is.null(object$data$x)) {
    .hzr_expand_time_varying_design(
      x = object$data$x, time = object$data$time,
      time_windows = time_windows
    )
  } else {
    object$data$x
  }
  m <- object$fit$x_list[[nm]]
  if (!identical(colnames(m), colnames(inherited))) {
    return(FALSE)
  }
  is.null(inherited) ||
    (identical(dim(m), dim(inherited)) &&
       isTRUE(all(unname(m) == unname(inherited))))
}


#' Rebuild the formula design of a fit saved before it was stored
#'
#' A formula fit from 1.2.10 or earlier kept no `data$x_design`, so
#' `predict(newdata = )` cannot tell a formula variable from an unused
#' column, and refuses any column but the design columns and `time`
#' (`.hzr_uses_design_columns()`). Such a fit usually kept what the design
#' is built from: the call's formula, the bindings that call references
#' (`call_env`) and the data frame it was fitted on (`data$frame`, stored
#' since 1.1.0). The formula is parsed again against that frame, as
#' `hazard()` parsed it, and the result is used only if the formula is
#' closed and the result reproduces the fitted design `data$x`: the same
#' columns, in the same order, with the same values. Anything missing, an
#' error, or any difference leaves the fit as it was, so the refusal stands
#' (#301).
#'
#' Closed (`.hzr_formula_closed()`): every value the right-hand side looks
#' up is a data column, and every function it calls is one of a few pure
#' design functions, the very object of base R, stats or splines. The check
#' against `data$x` sees only the fitted rows, so any other lookup (a
#' cutoff `k` in `I(age > k)`, a user's `thr()`, `get("k")`, a shadowed
#' `pi`) could have moved since the fit to a value no fitted row tells
#' from the old one, reproduce `data$x` exactly, and then predict with the
#' new value at new rows (#301 reviews). A closed formula is exactly its
#' text and carries every constant in its column names
#' (`I(age > 50)TRUE`), so reproducing
#' `data$x`'s names and values makes it the fitted design, which is also
#' why a formula found by name can be used wherever that name is bound
#' now. A computed formula (`as.formula(...)`) is not re-run.
#'
#' A vector-interface fit has no formula and is returned unchanged.
#'
#' @param object A fitted `hazard` object.
#' @return `object`, with `data$x_design` filled in when it was rebuilt.
#' @keywords internal
#' @noRd
.hzr_recover_x_design <- function(object) {
  x_fit <- object$data$x
  frame <- object$data$frame
  env <- object$call_env
  f <- object$call$formula
  # A fit saved before duplicated names were refused (#296) can carry two
  # columns of one name (factor g's dummy gB beside a numeric gB). They match
  # the rebuild, but predict() selects columns by name, so both would read
  # the first; it is not rebuilt.
  if (!is.null(object$data$x_design) || is.null(x_fit) || is.null(f) ||
        !.hzr_is_formula_fit(object, TRUE) ||
        !is.environment(env) || !is.data.frame(frame) ||
        anyDuplicated(colnames(x_fit)) > 0L) {
    return(object)
  }
  if (is.symbol(f)) {
    f <- get0(as.character(f), envir = env)
  } else if (!inherits(f, "formula")) {
    if (!is.call(f) || !identical(f[[1L]], as.name("~"))) {
      return(object)
    }
    # Evaluating a literal `~` looks nothing up: it only makes the formula.
    f <- eval(f, env)
  }
  closed <- inherits(f, "formula") &&
    .hzr_formula_closed(f, c(names(frame), "."), .hzr_rebuild_functions)
  if (!closed) {
    return(object)
  }
  # Warnings are muffled: whether the rebuild is right is decided by the
  # comparison below, not by what re-parsing said on the way.
  parsed <- tryCatch(suppressWarnings(.hzr_parse_formula(f, frame)),
                     error = function(e) NULL)
  x <- parsed$x
  reproduces <- !is.null(parsed$x_design) && is.matrix(x) &&
    identical(dim(x), dim(x_fit)) &&
    identical(colnames(x), colnames(x_fit)) &&
    isTRUE(all(x == x_fit | (is.na(x) & is.na(x_fit))))
  if (reproduces) {
    object$data$x_design <- parsed$x_design
  }
  object
}


# The functions a legacy formula may call for its design to be rebuilt,
# by the namespace each must come from: pure design functions whose result
# depends on their arguments alone. scale(), poly(), ns() and bs() take
# their centre, basis or knots from the data, which predict() reuses
# through the recorded predvars. as.numeric() is left out: of a factor it
# gives level codes, and a factor() nested inside it is rebuilt from
# newdata's own levels, so one level codes 1 whatever it is (#301).
#
# One list serves both legacy rebuilds, the global design (#301) and a
# phase design from kept data (#307): since b2b2eec (#313) the phase route
# without kept data refuses instead of rebuilding, so no route needs a
# narrower list. On the phase route a factor term, though listed, is still
# refused as coded by contrasts.
.hzr_rebuild_functions <- list(
  base = c("+", "-", "*", "/", "^", ":", "%in%", "(", "==", "!=", "<", ">",
           "<=", ">=", "&", "|", "!", "I", "log", "log2", "log10", "log1p",
           "exp", "expm1", "sqrt", "abs", "pmin", "pmax", "c", "factor",
           "as.factor", "scale"),
  stats = c("poly", "relevel"),
  splines = c("ns", "bs")
)


#' Is a formula closed: given columns and R's own design functions only?
#'
#' The one check both legacy rebuilds use before trusting a formula rebuilt
#' from a fit's kept data: the global design (`.hzr_recover_x_design()`,
#' #301) and a phase design (`.hzr_phase_design_from_frame()`, #307). Each
#' passes its own `functions` list.
#'
#' The right-hand side must be exactly its text: `deparse()` then
#' `str2lang()` gives back an identical expression, compared with
#' `num.eq = FALSE`, so no constant hides behind how it prints (-0 prints as
#' 0; a classed or pasted-in object prints as a call). Every value it looks
#' up must be one of `columns`. Every function called unqualified must be on
#' `functions` and resolve from the formula's environment to the identical
#' object in its namespace, so a user's function of that name, whose state
#' can move, is not taken for it; `c` included. A qualified `pkg::fn`, with
#' both names written as symbols, needs only to be on the list: `::` reads
#' the namespace itself, which the formula's environment cannot mask. `:::`
#' reaches a namespace's internals and is never closed.
#'
#' @param formula A formula.
#' @param columns The names a value may take.
#' @param functions A list of function names by namespace.
#' @return A single logical.
#' @keywords internal
#' @noRd
.hzr_formula_closed <- function(formula, columns, functions) {
  env <- environment(formula)
  if (!is.environment(env)) {
    return(FALSE)
  }
  rhs <- formula[[length(formula)]]
  text <- tryCatch(
    str2lang(paste(deparse(rhs, width.cutoff = 500L), collapse = " ")),
    error = function(e) NULL
  )
  if (!identical(text, rhs, num.eq = FALSE)) {
    return(FALSE)
  }
  canonical <- function(fn) {
    pkg <- names(Filter(function(fns) fn %in% fns, functions))
    if (length(pkg) != 1L) {
      return(FALSE)
    }
    want <- if (pkg == "base") {
      get(fn, envir = baseenv())
    } else {
      tryCatch(getExportedValue(pkg, fn), error = function(e) NULL)
    }
    identical(get0(fn, envir = env, mode = "function"), want)
  }
  closed <- function(e) {
    if (is.symbol(e)) {
      return(as.character(e) %in% columns)
    }
    if (!is.call(e)) {
      # A single literal: the text round-trip rules out any other object.
      return(TRUE)
    }
    fn <- e[[1L]]
    args <- as.list(e)[-1L]
    if (is.call(fn) && identical(fn[[1L]], as.name("::")) &&
          length(fn) == 3L) {
      return(is.symbol(fn[[2L]]) && is.symbol(fn[[3L]]) &&
               as.character(fn[[3L]]) %in%
                 functions[[as.character(fn[[2L]])]] &&
               all(vapply(args, closed, logical(1))))
    }
    if (!is.symbol(fn) || !canonical(as.character(fn))) {
      return(FALSE)
    }
    all(vapply(args, closed, logical(1)))
  }
  closed(rhs)
}


#' Is the global design taken from `newdata`'s design columns?
#'
#' The design is then used as it is and the formula is not re-evaluated.
#' That needs every fitted design column present by name, and then either
#' the caller declaring the columns design-level (`hzr_deciles()` and
#' `hzr_gof()` set the `hzr_design_columns` attribute: their rows are
#' fitted design rows or their means, which the formula cannot rebuild), or
#' the formula's variables being absent (a fit saved before `x_design`, or
#' newdata given as design columns only). Otherwise the variables win, so a
#' design-named column that contradicts them cannot override them (#272).
#' Some formula variables beside the design columns, with others missing,
#' is an error: neither route could honour what was given. A variable that
#' is itself a design column (numeric `age`) counts as given only when
#' another column is built from it (`I(age^2)`, `age:grpyoung`).
#' Shared by the rebuild and the `time` check so the two cannot disagree
#' about the route.
#'
#' @param object A fitted `hazard` object.
#' @param newdata Data frame of new rows.
#' @return A single logical.
#' @keywords internal
#' @noRd
.hzr_uses_design_columns <- function(object, newdata) {
  cols <- colnames(object$data$x)
  if (is.null(cols) || !all(cols %in% names(newdata))) {
    return(FALSE)
  }
  if (isTRUE(attr(newdata, "hzr_design_columns"))) {
    return(TRUE)
  }
  design <- object$data$x_design
  if (is.null(design)) {
    # No stored design: a vector-interface fit (no formula, so no variable a
    # column could contradict), or a formula fit saved before the design was
    # stored whose design predict() could not rebuild exactly
    # (.hzr_recover_x_design()). For the latter an extra column cannot be
    # told from a formula
    # variable, and taking the design columns beside a contradicting one
    # would be a silent wrong answer, so it is refused -- as it was before,
    # when such a column made the positional match fail.
    extra <- setdiff(names(newdata), c(cols, "time"))
    if (.hzr_is_formula_fit(object, !is.null(object$call$formula)) &&
          length(extra) > 0L) {
      stop("This fit was saved by an earlier version of TemporalHazard, ",
           "without a stored formula design, so 'newdata' may hold only its ",
           "design columns (", paste0("'", cols, "'", collapse = ", "),
           ") and 'time'; it also has ",
           paste0("'", extra, "'", collapse = ", "), ". Refit the model ",
           "with the current version, or pass only the design columns.",
           call. = FALSE)
    }
    return(TRUE)
  }
  missing <- setdiff(design$data_vars, names(newdata))
  if (length(missing) == 0L) {
    return(FALSE)
  }
  .hzr_refuse_variable_mix(design$data_vars, cols,
                           attr(design$terms, "term.labels"), newdata)
  TRUE
}


#' Rebuild the global design matrix at new rows
#'
#' Used by `predict()` for a multiphase phase without its own formula, which
#' inherits the global design. Returns the fit's global columns, in the fit's
#' order, whatever other columns `newdata` carries.
#'
#' @param object A fitted `hazard` object.
#' @param newdata Data frame of new rows.
#' @return Numeric matrix with `nrow(newdata)` rows and the columns of
#'   `object$data$x`.
#' @keywords internal
#' @noRd
.hzr_global_design <- function(object, newdata) {
  x_fit <- object$data$x
  cols <- colnames(x_fit)
  design <- object$data$x_design

  # Design columns taken as they are: hzr_deciles() and hzr_gof() pass them
  # (a factor as `grpyoung`, a transform as `log(age)`), and so does a
  # newdata that lacks the formula's variables. When the variables are
  # there, they are rebuilt below instead (#272).
  if (.hzr_uses_design_columns(object, newdata)) {
    return(as.matrix(newdata[, cols, drop = FALSE]))
  }

  # Otherwise newdata gives the formula's variables. A covariate must come
  # from newdata itself: were it looked up in the formula's environment, a
  # stray `mal` in the workspace would silently stand in for a missing
  # column. A fit saved by an earlier version stored no design, so its
  # design columns are all there is to match.
  needed <- if (is.null(design)) cols else design$data_vars
  missing <- setdiff(needed, names(newdata))
  .hzr_refuse_missing_vars(missing, "the model")

  if (!is.null(design)) {
    # Formula interface: the same terms, levels and contrasts as the fit, so
    # a factor given as a single label still codes to the fit's columns.
    # newdata supplies only the data columns, and a term that does not
    # follow its rows is refused; see .hzr_newdata_frame() and
    # .hzr_check_equivariant().
    return(.hzr_rebuild_design(design, newdata, cols, "the model"))
  }
  if (!is.null(cols)) {
    # Vector interface with a named `x`: select by name.
    return(as.matrix(newdata[, cols, drop = FALSE]))
  }
  # Vector interface with an unnamed `x`: position is all there is.
  nd <- newdata[, names(newdata) != "time", drop = FALSE]
  if (ncol(nd) != ncol(x_fit)) {
    stop("The fit's global design has ", ncol(x_fit), " unnamed column(s); ",
         "'newdata' has ", ncol(nd), " covariate column(s).", call. = FALSE)
  }
  as.matrix(nd)
}


#' Collect the symbols a masked argument would look up
#'
#' Like [base::all.vars()], but skips the `name` operand of `$` and `@`, which
#' `all.vars()` reports as a variable: `all.vars(quote(df$tt))` is
#' `c("df", "tt")` even though `tt` is never looked up. Counting it makes the
#' ambiguity warning name a column the fit did not use, and makes `data$col`,
#' the remedy that warning prescribes, trigger the warning.
#'
#' @param e A language object, symbol or constant.
#' @return Character vector of symbol names, possibly empty.
#' @keywords internal
#' @noRd
.hzr_mask_symbols <- function(e) {
  if (is.symbol(e)) {
    return(as.character(e))
  }
  if (!is.call(e)) {
    return(character(0))
  }
  head <- e[[1L]]
  if (is.symbol(head) && as.character(head) %in% c("$", "@") &&
        length(e) >= 3L) {
    return(.hzr_mask_symbols(e[[2L]]))
  }
  parts <- as.list(e)[-1L]
  if (!is.symbol(head)) {
    parts <- c(list(head), parts)
  }
  unique(unlist(lapply(parts, .hzr_mask_symbols), use.names = FALSE))
}

#' Is a name bound anywhere between a frame and the global environment?
#'
#' `exists(inherits = FALSE)` sees only the immediate frame, so a wrapper that
#' forwards its own argument (`g <- function(d) hazard(data = d, time = tt)`
#' with `tt` bound one frame out) looks unambiguous when it is not.
#' `inherits = TRUE` goes too far the other way, reaching package namespaces
#' and base, where a column named `c`, `t` or `df` would match on every call.
#' This walks the lexical parents up to and including [globalenv()] and stops
#' before the search path.
#'
#' @param nm Character name to look for.
#' @param env Environment to start from.
#' @return `TRUE` if `nm` is bound in `env` or a lexical parent up to the
#'   global environment, otherwise `FALSE`.
#' @keywords internal
#' @noRd
.hzr_bound_locally <- function(nm, env) {
  while (!identical(env, emptyenv())) {
    is_global <- identical(env, globalenv())
    # Namespaces, attached packages and base are named; a frame or a plain
    # local environment is not. Stop before the search path.
    if (!is_global && (isNamespace(env) || nzchar(environmentName(env)))) {
      return(FALSE)
    }
    if (exists(nm, envir = env, inherits = FALSE)) {
      return(TRUE)
    }
    if (is_global) {
      return(FALSE)
    }
    env <- parent.env(env)
  }
  FALSE
}


#' Warn when a legacy design was rebuilt under non-default contrasts
#'
#' A fit saved before `data$x_design` kept no record of its contrasts, so
#' `.hzr_recover_x_design()` rebuilds it under this session's
#' `options(contrasts =)`. A contrasts function that names its columns as
#' treatment coding does, but codes some level differently, reproduces every
#' fitted value when that level's rows are multiplied by 0 in a term, then
#' predicts new rows with the other code (#335). Every contrasts entry the
#' rebuild records by a name other than `contr.treatment` or `contr.poly`
#' is named in one warning. A user who masks `contr.treatment` itself is
#' not detected.
#'
#' @param contrasts The rebuilt design's `contrasts` list.
#' @return `NULL`, invisibly.
#' @keywords internal
#' @noRd
.hzr_warn_rebuilt_contrasts <- function(contrasts) {
  default <- vapply(contrasts, function(k) {
    is.character(k) && length(k) == 1L &&
      k %in% c("contr.treatment", "contr.poly")
  }, logical(1))
  other <- contrasts[!default]
  if (length(other) > 0L) {
    shown <- vapply(other, function(k) {
      if (is.character(k)) k[1L] else "a contrasts matrix"
    }, character(1))
    warning("predict(newdata =): this fit was saved without its formula ",
            "design, which was rebuilt under this session's contrasts (",
            paste0("'", names(other), "' by '", shown, "'", collapse = ", "),
            "); the fit did not record its own, so a level coded ",
            "differently from the fit is not detected. See ?predict.hazard.",
            call. = FALSE)
  }
  invisible(NULL)
}
