# translate-sas.R -- the public entry point that wires the SAS lexer, block
# extraction, PROC HAZARD/HAZPRED parsers and the Quarto renderer together.
#
# This is the feature's only export. Everything upstream (sas-lex.R,
# sas-parse-job.R, sas-parse-parms.R, sas-render-qmd.R, sas-job.R) is
# internal and reachable only through here.

#' Reserve a stable, unique name for a chunk/call.
#'
#' The first block of a kind keeps the bare name (`fit`, `pred`, ...), so
#' existing chunk labels, `job$calls$fit` accesses and tests are unaffected;
#' a second block of the same kind becomes `fit_2`, a third `fit_3`, and so
#' on. `sas-render-qmd.R` uses `names(job$calls)` directly as chunk labels,
#' and Quarto rejects duplicate labels, so this is the single source of
#' truth for both the `calls` list key and the label.
#' @noRd
.hzr_next_call_name <- function(calls, base) {
  if (is.null(calls[[base]])) return(base)
  i <- 2L
  while (!is.null(calls[[paste0(base, "_", i)]])) i <- i + 1L
  paste0(base, "_", i)
}

#' Point a `predict()` call at a different fitted-model variable.
#'
#' `.hzr_parse_hazpred()` always builds `predict(fit, ...)`; the literal
#' name `fit` is a placeholder, first positional argument. With more than
#' one fit in a job, a given `PROC HAZPRED` block's `INHAZ=` may resolve to
#' `fit_2` instead; this swaps the placeholder for the resolved name without
#' having to thread the name through `.hzr_parse_hazpred()` itself.
#' @noRd
.hzr_retarget_fit <- function(call, fit_ref) {
  if (is.null(call)) return(NULL)
  # A refused grid makes this a stop() chunk, whose first argument is the
  # message, not the fit. Overwriting it would replace the explanation with
  # a bare symbol -- a refusal that no longer says what it refused.
  if (!identical(call[[1L]], as.name("predict"))) return(call)
  call[[2L]] <- as.name(fit_ref)
  call
}

#' Translate a SAS HAZARD job into a Quarto document
#'
#' Reads a SAS program containing `PROC HAZARD` and/or `PROC HAZPRED` blocks and
#' emits a Quarto document of the equivalent [hazard()] and [predict.hazard()]
#' calls.
#'
#' **Experimental:** a job that translates does render (the emitted
#' `hazard()` chunk binds its fit and asks for an actual fit), but this is a
#' translation aid, not a turnkey reproduction, and some SAS constructs are
#' refused rather than translated. See the Experimental section below.
#'
#' Constructs the translator does not cover are recorded on the returned object
#' and rendered as visible callouts, never dropped. A `PROC HAZPRED` job whose
#' `INHAZ=` fitted model cannot be located emits a `stop()`, so the document
#' fails to render rather than reporting over a model it did not load.
#'
#' A phase-statement variable that `PROC HAZARD` cannot read as a name, such
#' as `AGE*SEX`, `LOG(AGE)` or `B SEX`, is left out of the model. (`LOG()`
#' is read as `LOG`, as `PROC HAZARD` reads it: its lexer treats `)` as
#' whitespace and `(` as a change of state, `hazard_l.l:32` and `:56`.) A phase
#' variable must be a NAME, `[_A-Z][_A-Z0-9]*` (`hazard_l.l:39`;
#' `phasevar : NAME`, `hazard_y.y:213`), so `PROC HAZARD` rejects such a job
#' at parse. The document raises a `warning()` above the fit, and the operand
#' is recorded in `$untranslated`.
#'
#' Two more syntax errors take the same route. A value on a `PROC HAZARD`
#' option that takes none, such as `NOCOV=1` (`hazard_y.y:65-76`), is
#' ignored in the fit. A `TIME`, `EVENT`, `RCENSOR`, `LCENSOR` or `WEIGHT`
#' statement with more than one operand, which takes exactly one name
#' (`hazard_y.y:106-127`), is fitted on the first. Both are warned about
#' above the fit and recorded in `$untranslated`. `TIME` or `EVENT` with no
#' operand, and no other statement supplying the variable, leaves nothing to
#' fit, so that job's fit is `NULL`.
#'
#' A job `PROC HAZARD` itself does not run, and for which no fit can stand in,
#' binds its fit to `NULL` under a `warning()` naming the reason, so the
#' document renders the other jobs rather than halting at it: a syntax error
#' that leaves no model, no phase selected, no `DATA=`, and a `SETG1` or
#' `SETG3` entry refusal whose phases `hzr_phase()` will not build. A `PROC HAZPRED`
#' block `PROC HAZPRED` rejects (a syntax error, an invalid `CLIMITS=`, a
#' missing `DATA=`, `INHAZ=`, `OUT=` or `TIME`), or one that predicts from
#' such a `NULL` fit, emits the same warning and no prediction.
#'
#' A job may contain more than one `PROC HAZARD` and/or `PROC HAZPRED` block.
#' Every block is preserved: the first of a kind keeps the bare chunk name
#' (`fit`, `pred`, `pred_haz`), later ones get `fit_2`, `fit_3`, `pred_2`, and
#' so on, so the emitted document contains every model, not just the last one
#' seen. `job$outhaz` is therefore a character vector, one element per `PROC
#' HAZARD` block that set `OUTHAZ=` (in the order the blocks appear). Each
#' `PROC HAZPRED` block's `INHAZ=` is resolved independently against that
#' vector, matching the most recently written `OUTHAZ=` at that point in the
#' file, mirroring SAS itself, where a later `OUTHAZ=` write overwrites the
#' dataset an earlier one wrote under the same name. If a job's own `OUTHAZ=`
#' values don't cover it, `librefs` is tried next; distinct external
#' `INHAZ=` values each get their own loaded-fit chunk. When neither
#' resolves and the job holds more than one local fit, which fit a
#' `predict()` call belongs to is genuinely unknown; the emitted call falls
#' back to referencing `fit` and the ambiguity is recorded in
#' `untranslated`, never guessed at silently.
#'
#' @param path Path to a `.sas` file.
#' @param out_dir Directory to write the `.qmd` into. `NULL` (default) parses
#'   without writing.
#' @param librefs Optional named character vector mapping SAS librefs to
#'   directories, e.g. `c(EX = "estimates")`, used to resolve `INHAZ=`. The
#'   resolved member is read as `<member>.sas7bdat`; give a librefs value
#'   that already ends in `.rds` or `.sas7bdat` (a specific file, not a
#'   directory) to name an already-converted fit directly, e.g.
#'   `c(EX = "estimates/hzdeath.rds")`.
#' @return An `hzr_sas_job` object, invisibly. `$calls` holds the emitted
#'   calls keyed by chunk label, `$grid` the last prediction grid seen and
#'   `$inhaz` the first unresolved `INHAZ=` (not all of each, when a job has
#'   several), `$untranslated` the recorded gaps, `$coverage` the token
#'   counts, `$notes` any callout attached to a chunk by label, emitted
#'   immediately above that chunk in the rendered document, and `$not_run`
#'   the chunks SAS never ran, named by label, each holding the `%MACRO` the
#'   job defines but never calls around it. Those chunks are rendered with
#'   `eval: false`; a caller evaluating `$calls` itself should skip them.
#'
#' @section What the emitted document needs to run:
#' Base R at the version this package declares in `DESCRIPTION` (`Depends`),
#' plus TemporalHazard itself. The emitted chunks never reach into this
#' package's internals, so the document renders in your session, and in a
#' colleague's, without anything further installed, with one exception. A
#' translated `SELECTION` screen on a multiphase job with interval-censored
#' rows (an `ICENSOR` job; `LCENSOR` is left truncation and does not need
#' it) needs the suggested package \pkg{numDeriv}. Without it a screen that
#' tests an entry stops and says so. A screen that completes but cannot test
#' a removal (a `BACKWARD` screen, whose base has no usable variance) is
#' caught by the emitted check, which warns and names the variables.
#'
#' @section Experimental:
#' The emitted document renders: the `hazard()` chunk binds its fit to a name
#' and passes `fit = TRUE`, so the `predict()` chunks have something to
#' predict from. A `SELECTION` statement is translated into an
#' `hzr_stepwise()` call carrying the job's own candidates, per-variable
#' flags and thresholds (#160); the screen is real, and may select a
#' different model than `PROC HAZARD` did, which the emitted document says
#' in a callout above the chunk. `SELECTION` options with no faithful
#' translation are refused outright rather than mistranslated, emitting a
#' `stop()` in place of the fit: `FAST`, `MAXVARS`, `RESTRICT`, a
#' per-variable `MOVE=` or `ORDER=`, a `MOVE` below 1 (which leaves no
#' variable movable), and a variable held by
#' `/I` in one phase but movable in another. So is `LCENSOR`
#' combined with `ICENSOR`, which one `time_lower` argument cannot express
#' (#155). A job with `ICENSOR` is fitted with `objective = "sas"`, the
#' interval term `PROC HAZARD` accumulates, so it reproduces `PROC HAZARD`'s
#' estimates; the value it reports is then `PROC HAZARD`'s objective, not a
#' log-likelihood, and a callout above the chunk says so (#543). Degenerate
#' intervals are resolved as `PROC HAZARD` does before its fit: a lower bound
#' equal to the time makes the row an exact event, and one that is missing,
#' negative or after the time drops the row from the fit (not from your data
#' frame); the status chunk warns with both counts. Likewise a row where
#' any phase-statement variable is missing is dropped from the fit, as
#' `PROC HAZARD`'s `readobs.c` deletes it, whether or not the variable is
#' estimated (`/E`, a `SELECTION` candidate); the status chunk warns with the
#' number dropped and the missing values by variable (#395). Prediction
#' grids the parser cannot resolve are refused whole, and
#' the `predict()` chunks that would have read such a grid become a `stop()`
#' naming it, rather than a `predict(newdata = )` over a name no chunk
#' builds. An unresolved `INHAZ=` stops the render on purpose.
#'
#' On a fit loaded from an external `INHAZ=` dataset, point predictions work
#' but `se.fit = TRUE` is refused when `PROC HAZARD` estimated a late shape
#' parameter on a composite scale (the generic unconstrained three-phase
#' case, not an exotic one). A translated `PROC HAZPRED` block asks for
#' confidence limits unless the SAS job says `NOCL`, so such a job stops at
#' its `predict()` chunks.
#'
#' @section SAS macros:
#' SAS expands macros before `PROC HAZARD` reads its statements, from
#' definitions and `%LET` values that often live outside the job file. The
#' translator does not expand them. A `PROC HAZARD` step holding a macro
#' reference (`&VARS`, `%SCREEN(...)`) gets one warning that names the
#' references, a row in `$untranslated`, and `NULL` in place of its fit; the
#' rest of the file is translated. Run the job once in SAS with
#' `options mprint;` and translate the expanded step from its log. An `&`
#' with no space after it (`AGE>5&MALE=1`) reads as a macro reference, so put
#' spaces around an `&` that means AND. A step runs to `RUN;` or the next
#' step, so a macro call after a step with no `RUN;` counts as part of it. The
#' `%HAZARD( )` and `%HAZPRED( )` wrappers do not count as macros here.
#'
#' @section Repeated events:
#' A job that builds its fit input with the SAS macro `%repeat` has that call
#' translated to [hzr_repeated_events()]. The emitted chunk renames the
#' function's output columns to the names the job gives them, upper-cased like
#' every name the translator emits, so the fit reads them. An input column named
#' like one of those outputs is dropped first, with a warning, because the macro
#' overwrites it. The macro's input is built by the job's own DATA steps, which
#' are not translated, so the document stops until that input is assigned.
#' Any step between the macro and the fit that names the macro's output, or
#' uses a macro variable that might, is not translated either; a plain
#' `PROC SORT` that only reorders rows is the one step let through. Its chunk
#' stops and quotes the step, for the reader to replace with R code or to delete
#' if the step leaves the output unchanged. The same holds between two
#' `%repeat` calls when the second reads the first's output. A step that changes
#' the output without naming it, such as a macro that writes it internally, is
#' not detected.
#'
#' @section Comparing a translated fit against a SAS listing:
#' The emitted `hzr_phase("g3", ...)` call carries the `TAU`, `GAMMA`,
#' `ALPHA` and `ETA` that `PARMS` specified. `PROC HAZARD` does not always
#' report the values it was given: when `ALPHA` is fixed at 1 it rewrites the
#' late phase before fitting, pinning `TAU` at 1 and folding the two shape
#' parameters into one exponent, because at `alpha = 1, tau = 1` the G3 form
#' collapses to \eqn{t^{\gamma\eta}} and only that product is identified.
#' With `ETA` fixed it reports `GAMMA` as \eqn{\gamma\eta} and `ETA` as 1;
#' otherwise it reports `ETA` as \eqn{\gamma\eta} and `GAMMA` as 1.
#'
#' So a listing can print a `GAMMA`/`ETA` pair that differs from the job's own
#' `PARMS` text, and from the emitted call, while describing the same fitted
#' model. Compare the **product** \eqn{\gamma\eta}, not the two parameters
#' separately, and expect `TAU` to read 1 and fixed. The log-likelihood,
#' `MUL` and every prediction agree regardless. Most jobs are unaffected in
#' practice: `GAMMA = 1 FIXGAMMA` is the usual companion to `ALPHA = 1
#' FIXALPHA`, and it makes the rewrite an identity.
#'
#' The one case that is a genuine model difference (`ALPHA` fixed at 1 with
#' `GAMMA` and `ETA` *both* estimated, where `PROC HAZARD` fixes `ETA` and
#' fits one parameter fewer than [hazard()] would) is recorded in
#' `$untranslated` rather than left to be discovered in the comparison.
#'
#' A `MAXITER=` of 1 or more is emitted as `control = list(maxit = )`, but
#' the two limits count different steps: `PROC HAZARD` counts its own
#' Newton iterations, and `maxit` counts those of [hazard()]'s BFGS
#' optimizer. The same limit can let one converge and stop the other short,
#' in which case the fit reports `converged = FALSE`.
#'
#' `$coverage` counts tokens the parser recognised; it is not evidence that
#' the emitted calls execute, and a job can report full coverage with an
#' empty `$untranslated` while its document still errors on render. See the
#' 1.2.2 `NEWS.md` entry. The function's API, the `hzr_sas_job` field layout
#' and the emitted document format are all expected to change.
#' @examples
#' job <- hzr_translate_sas(
#'   system.file("extdata", "hz-example.sas", package = "TemporalHazard")
#' )
#' @export
hzr_translate_sas <- function(path, out_dir = NULL, librefs = NULL) {
  stopifnot(is.character(path), length(path) == 1L)
  if (!file.exists(path)) stop("no such file: ", path, call. = FALSE)
  # anyNA() is a separate term from the nzchar() check on purpose: nzchar()
  # defaults to keepNA = FALSE, so nzchar(NA_character_) is TRUE and an NA
  # name would otherwise pass a check whose message promises a named vector.
  if (!is.null(librefs) &&
      (!is.character(librefs) || is.null(names(librefs)) ||
       anyNA(names(librefs)) || any(!nzchar(names(librefs))))) {
    stop('librefs must be a named character vector, e.g. c(EX = "estimates").',
         call. = FALSE)
  }

  txt <- .hzr_sas_normalise(readLines(path, warn = FALSE))
  blocks <- .hzr_sas_blocks(txt)
  # A %repeat call alone is a dataset-building job (the tp.bd.* templates),
  # not a HAZARD job, and there is nothing to fit.
  if (!any(vapply(blocks, function(b) b$proc != "REPEAT", logical(1L)))) {
    stop("no HAZARD or HAZPRED block found in ", path, call. = FALSE)
  }

  calls <- list()
  untr <- .hzr_untranslated_frame()
  # A `* ... ;` comment does not stop SAS's macro processor, which runs a
  # macro call inside one. Removed with the comment, the call vanished from
  # the translation with no row (#687).
  star <- .hzr_sas_star_comments(readLines(path, warn = FALSE))
  for (cm in grep("%(HAZARD|HAZPRED|REPEAT) *[(]", star, value = TRUE)) {
    mac <- regmatches(cm, regexpr("%(HAZARD|HAZPRED|REPEAT)", cm))
    untr <- rbind(untr, .hzr_untranslated_frame(
      NA_integer_, paste0("* comment holding ", mac, "("),
      paste("SAS's macro processor runs a macro call inside a `*` statement",
            "comment, so this call runs in SAS, or fails there, while this",
            "translation drops it with the comment. Delete it, or make it a",
            "/* */ comment, and translate again")
    ))
  }
  # Whether each block runs once where it stands (#687).
  macro_st <- .hzr_sas_statements(txt)
  macro_defs <- .hzr_sas_macro_defs(macro_st$text)
  # What the rewrite scans read: the job text without never-called macros.
  scan_txt <- .hzr_sas_blank_uncalled(txt, macro_st, macro_defs, star)
  # Under macro control SAS may run a block never, once, or many times. The
  # usual case is a macro called once, so the block is still translated, with
  # a row here and the returned warning text for a chunk above it. NULL when
  # the block runs once in open code.
  macro_flag <- function(b, what, runs) {
    ctl <- .hzr_sas_macro_control_at(macro_st, macro_defs, b$start)
    if (is.null(ctl)) return(NULL)
    never <- .hzr_sas_uncalled_macro_at(macro_st, macro_defs, b$start, star)
    if (!is.null(never)) {
      untr <<- rbind(untr, .hzr_untranslated_frame(
        NA_integer_, paste(ctl, "around", what),
        paste0("this ", what, " stands inside %MACRO ", never, ", which this ",
               "file never calls, so SAS does not run it; this translation ",
               "emits its chunks with eval: false. A call from an %INCLUDEd ",
               "file, or one built from macro variables, is not seen")
      ))
      return(paste0("This ", what, " stands inside %MACRO ", never, ", which ",
                    "this file never calls, so SAS does not run it."))
    }
    why <- if (identical(ctl, "%MACRO")) {
      paste("stands inside a %MACRO definition, so SAS runs it once for",
            "each call of the macro, and not at all if it is never called")
    } else {
      paste("stands under an open-code %IF or %DO, so SAS runs it only",
            "when the condition holds, or once per iteration")
    }
    untr <<- rbind(untr, .hzr_untranslated_frame(
      NA_integer_, paste(ctl, "around", what),
      paste0("this ", what, " ", why, "; this translation does not ",
             "evaluate macro control flow and ", runs, " once")
    ))
    paste0("This ", what, " ", why, ". The translation ", runs, " once, as ",
           "the job text shows it: check how many times, and on what data, ",
           "SAS runs it.")
  }
  macro_warning <- function(msg) {
    if (!is.null(msg)) {
      calls[[.hzr_next_call_name(calls, "refusal")]] <<- as.call(
        list(quote(warning), msg, call. = FALSE))
    }
  }
  # Callouts attached to a named chunk, rendered immediately ABOVE it.
  notes <- list()
  seen <- 0L
  mapped <- 0L
  grid <- NULL

  fits <- list()             # list(list(slot = <chr>, outhaz = <chr|NULL>))
  guarded_data <- character(0L)
  loaded_ext <- list()       # raw INHAZ string -> loaded chunk's slot name
  first_unresolved_inhaz <- NULL
  n_unresolved_inhaz <- 0L
  repeat_scan <- list()      # %repeat OUT= -> offset its rewrite scan resumes from
  not_run <- character(0)    # chunk label -> the uncalled macro it stands in (#708)

  for (b in blocks) {
    # A block in a macro this file never calls is emitted, so the model stays
    # in the document, but SAS never ran it (#708). Its chunks are marked not
    # run, and what it set for the blocks after it is put back: a later fit
    # gets its own data guard, and a later PROC HAZPRED does not predict from
    # a fit SAS never made.
    never <- .hzr_sas_uncalled_macro_at(macro_st, macro_defs, b$start, star)
    if (!is.null(never)) {
      kept <- list(calls = names(calls), guarded_data = guarded_data, grid = grid,
                   repeat_scan = repeat_scan, fits = fits, loaded_ext = loaded_ext,
                   first_unresolved_inhaz = first_unresolved_inhaz,
                   n_unresolved_inhaz = n_unresolved_inhaz)
    }
    if (identical(b$proc, "REPEAT")) {
      r <- .hzr_parse_repeat(b)
      macro_warning(macro_flag(b, "%REPEAT call", "builds its dataset"))
      # A %repeat whose IN= is an earlier %repeat's OUT= reads that dataset as
      # the job left it, so a step between the two that changes it is the same
      # untranslated rewrite a fit would read; stop on it here, ahead of the
      # second macro's chunk.
      if (!is.null(r$in_name) && !is.null(repeat_scan[[r$in_name]])) {
        rs <- .hzr_rewrite_stops(substring(scan_txt, repeat_scan[[r$in_name]] + 1L, b$start - 1L), r$in_name)
        for (cl in rs$calls) calls[[.hzr_next_call_name(calls, "rewrite")]] <- cl
        untr <- rbind(untr, rs$untranslated)
        repeat_scan[[r$in_name]] <- b$end
      }
      # Each guard looks for a data object (mode "list", so not stats::D or
      # T) in the chunk's own environment or the global one, and not along
      # the search path, where `datasets` would answer DATA=CO2 or BOD
      # (#499).
      # The macro's input is built by the job's own DATA steps, which this
      # translator does not translate: the same loud guard a PROC HAZARD
      # DATA= gets, once per name.
      if (!is.null(r$in_name) && !(r$in_name %in% guarded_data)) {
        calls[[.hzr_next_call_name(calls, "data")]] <- bquote(
          if (!exists(.(r$in_name), mode = "list", inherits = FALSE) &&
              !exists(.(r$in_name), envir = globalenv(), mode = "list",
                      inherits = FALSE)) {
            stop("This job built ", .(r$in_name), " in SAS DATA steps, which ",
                 "hzr_translate_sas() does not translate. Assign ", .(r$in_name),
                 " as it stood at the job's %repeat call, with its columns named ",
                 "as the job spells them, in upper case, before rendering.")
          }
        )
        guarded_data <- c(guarded_data, r$in_name)
      }
      calls[[.hzr_next_call_name(calls, "repeated")]] <- r$call
      # OUT= is now built by a chunk, so a fit reading it needs no guard.
      if (!is.null(r$out_name)) {
        guarded_data <- c(guarded_data, r$out_name)
        repeat_scan[[r$out_name]] <- b$end
      }
    } else if (identical(b$proc, "HAZARD")) {
      r <- tryCatch(.hzr_macro_step(b) %||% .hzr_parse_hazard(b), error = function(e) {
        stop("failed to parse PROC HAZARD block in ", basename(path), ": ",
             conditionMessage(e), call. = FALSE)
      })

      # The fit's own refusal chunk carries the macro-control warning (#687).
      r$refusal_warnings <- c(r$refusal_warnings,
                              macro_flag(b, "PROC HAZARD", "fits it"))

      # A step between %repeat and this fit that may change the macro's
      # OUT= is job code this translator does not fold in. Fitting without it
      # fits data SAS did not fit, so stop here -- ahead of the status chunk,
      # which writes into the same data frame. The scan resumes where the
      # last one ended, so one rewrite stops once however many fits follow.
      # The data argument is the dataset's name, or for an ICENSOR job or one
      # with phase variables the rows of it PROC HAZARD keeps
      # (`D[D$.hzr_keep, , drop = FALSE]`, #543, #395).
      dvars <- all.vars(r$call[["data"]])
      dname <- r$data_name %||% if (length(dvars)) dvars[[1L]] else NULL
      # A job SAS refuses fits nothing, so it gets no stop (#824). The scan is
      # not moved past it, so the next job that reads the data still gets the
      # stop; the refused job's own text is blanked, as it names the data too.
      # A macro call around the step can hold a DATA step before it, which
      # SAS runs, so the blanking starts at the PROC statement.
      if (isTRUE(r$sas_refused)) {
        at <- b$start - 1L +
          regexpr("PROC HAZARD", substring(txt, b$start, b$end), fixed = TRUE)
        substr(scan_txt, at, b$end) <- strrep(" ", b$end - at + 1L)
      } else if (!is.null(dname) && !is.null(repeat_scan[[dname]])) {
        rs <- .hzr_rewrite_stops(substring(scan_txt, repeat_scan[[dname]] + 1L, b$start - 1L), dname)
        for (cl in rs$calls) calls[[.hzr_next_call_name(calls, "rewrite")]] <- cl
        untr <- rbind(untr, rs$untranslated)
        repeat_scan[[dname]] <- b$end
      }

      # A hazard() call that reads a SAS DATA= dataset by name cannot
      # actually run: the DATA step that built it is out of scope for this
      # translator. Rather than let the document fail later with an obscure
      # "object 'AVCS' not found", insert a chunk that fails loudly and
      # explains what the reader still has to supply, right before this
      # fit -- once per distinct dataset name, however many fits reference it.
      # A job SAS does not run fits nothing, so it needs neither its data nor
      # its status chunk: either could still halt the render (#435 review).
      if (!is.null(dname) && !isTRUE(r$sas_refused)) {
        if (!(dname %in% guarded_data)) {
          guard_slot <- .hzr_next_call_name(calls, "data")
          calls[[guard_slot]] <- bquote(
            if (!exists(.(dname), mode = "list", inherits = FALSE) &&
              !exists(.(dname), envir = globalenv(), mode = "list",
                      inherits = FALSE)) {
              stop("This job read ", .(dname), " from a SAS DATA step, which ",
                   "hzr_translate_sas() does not translate. Assign ", .(dname),
                   " before rendering.")
            }
          )
          guarded_data <- c(guarded_data, dname)
        }
      }

      if (!is.null(r$status_call) && !isTRUE(r$sas_refused)) {
        status_slot <- .hzr_next_call_name(calls, "status")
        calls[[status_slot]] <- r$status_call
      }
      # A reason PROC HAZARD would refuse this job, or fit a different model,
      # is raised by the DOCUMENT rather than by translation: its own chunk
      # immediately above the fit, so a render completes and carries the
      # warning in its output instead of halting on it. Kept out of the fit
      # chunk so `job$calls$fit` stays a bare assignment.
      fit_slot <- .hzr_next_call_name(calls, "fit")
      # A job PROC HAZARD itself does not run, and for which no fit can stand
      # in, binds its slot to NULL under a warning, so the document renders
      # the other jobs instead of halting here (#435, John's 2026-12-11
      # decision). A stop() call carries its message as its unnamed args.
      if (isTRUE(r$sas_refused)) {
        if (identical(r$call[[1L]], quote(stop))) {
          a <- as.list(r$call)[-1L]
          a <- a[is.null(names(a)) | names(a) != "call."]
          r$refusal_warnings <- c(r$refusal_warnings,
                                  paste0(unlist(a), collapse = ""))
        }
        r$refusal_warnings <- c(r$refusal_warnings, paste0(
          "This document emits no fit for this job: `", fit_slot,
          "` is NULL, and a prediction from it is not made."))
      }
      if (length(r$refusal_warnings)) {
        warn_slot <- .hzr_next_call_name(calls, "refusal")
        # warning() pastes its arguments with NO separator, so two reasons
        # ran together as "...by hand.This translation cannot emit..."
        # (#433 review). Joined here, so the emitted call carries one
        # readable string however many classes the job trips.
        calls[[warn_slot]] <- as.call(c(
          quote(warning),
          list(paste(r$refusal_warnings, collapse = "\n\n")),
          list(call. = FALSE)))
      }
      # Bind the fit: predict() chunks reference the fit by its slot name, and
      # a bare hazard(...) call binds nothing, so those chunks failed with
      # "object 'fit' not found" -- or worse, silently used an unrelated
      # object of that name already in the rendering session (#151).
      if (isTRUE(r$sas_refused)) {
        calls[[fit_slot]] <- call("<-", as.name(fit_slot), NULL)
      } else if (is.null(r$stepwise_call)) {
        calls[[fit_slot]] <- call("<-", as.name(fit_slot), r$call)
      } else {
        # A SELECTION job is two chunks: the shape-fixed base fit, then the
        # screen. `fit <- hzr_stepwise(fit, ...)` would be self-referential,
        # so the base is bound under <slot>_base and the screen's RESULT
        # takes the slot name every predict() chunk already references.
        base_slot <- paste0(fit_slot, "_base")
        calls[[base_slot]] <- call("<-", as.name(base_slot), r$call)
        sw <- r$stepwise_call
        sw[[2L]] <- as.name(base_slot)
        calls[[fit_slot]] <- call("<-", as.name(fit_slot), sw)
        notes[[fit_slot]] <- .hzr_selection_divergence_note(
          direction = r$stepwise_call[["direction"]])
        if (!is.null(r$screen_check_call)) {
          chk <- do.call(substitute,
                         list(r$screen_check_call,
                              list(fit = as.name(fit_slot),
                                   fit_label = fit_slot)))
          calls[[.hzr_next_call_name(calls, "screen_check")]] <- chk
        }
      }
      # An ICENSOR job is fitted on PROC HAZARD's interval objective (#543).
      # The note goes on the chunk that calls hazard(): the fit itself, or a
      # SELECTION job's base fit, whose own slot carries the screen's note.
      if (isTRUE(r$sas_objective) && !isTRUE(r$sas_refused)) {
        obj_slot <- if (is.null(r$stepwise_call)) fit_slot else
          paste0(fit_slot, "_base")
        notes[[obj_slot]] <- .hzr_sas_objective_note()
      }
      fits[[length(fits) + 1L]] <- list(slot = fit_slot, outhaz = r$outhaz,
                                        refused = isTRUE(r$sas_refused),
                                        not_translated = isTRUE(r$not_translated),
                                        outhaz_unknown = isTRUE(r$outhaz_unknown))
    } else {
      r <- tryCatch(.hzr_parse_hazpred(b, txt), error = function(e) {
        stop("failed to parse PROC HAZPRED block in ", basename(path), ": ",
             conditionMessage(e), call. = FALSE)
      })
      macro_warning(macro_flag(b, "PROC HAZPRED", "predicts from it"))

      # --- which fit does this predict() belong to? --------------------
      # 1. this job's own OUTHAZ, most-recently-written match wins (mirrors
      #    SAS: a later OUTHAZ= write overwrites the dataset an earlier one
      #    wrote under the same name, and blocks are visited in file order).
      # 2. else librefs, one loaded-fit chunk per distinct external INHAZ.
      # 3. else: unresolved. With more than one local fit this is genuinely
      #    ambiguous -- record it rather than guess. With 0 or 1 local fits
      #    it is the pre-existing "unresolved INHAZ" case, reported via
      #    job$inhaz/job$inhaz_resolved and the stop() chunk in the render.
      # The first fit that runs: a fit from a macro the file never calls can
      # hold the bare `fit` slot (#708 review).
      fit_ref <- if (length(fits)) fits[[1L]]$slot else "fit"
      # A block PROC HAZPRED rejects reads no model, so its INHAZ= is not
      # resolved: neither a load that can fail nor an unresolved-INHAZ stop
      # may halt the document ahead of its warning (#822 review).
      this_inhaz <- if (isTRUE(r$refused)) NULL else r$inhaz
      if (!is.null(this_inhaz)) {
        match_slot <- NULL
        refused_slot <- NULL
        has_libref <- !is.null(librefs) &&
          sub("[.].*$", "", this_inhaz) %in% names(librefs)
        if (length(fits)) {
          for (fi in rev(seq_along(fits))) {
            # A step skipped for its macros still ran in SAS and wrote its
            # OUTHAZ=. Reading an earlier fit of that name, or of a name the
            # macros hide, would predict from the wrong model (#404).
            # The dataset it left on disk is the right one, where the caller
            # says where that is.
            hidden <- isTRUE(fits[[fi]]$outhaz_unknown) ||
              (isTRUE(fits[[fi]]$not_translated) &&
                 identical(.hzr_sas_ds(fits[[fi]]$outhaz %||% ""),
                           .hzr_sas_ds(this_inhaz)))
            if (hidden) {
              if (!has_libref) match_slot <- fits[[fi]]$slot
              break
            }
            if (is.null(fits[[fi]]$outhaz) ||
                  !identical(.hzr_sas_ds(fits[[fi]]$outhaz),
                             .hzr_sas_ds(this_inhaz))) {
              next
            }
            # A job PROC HAZARD did not run wrote no OUTHAZ=, so an
            # earlier job's dataset of that name is the one read (#435).
            if (isTRUE(fits[[fi]]$refused)) {
              if (is.null(refused_slot)) refused_slot <- fits[[fi]]$slot
              next
            }
            match_slot <- fits[[fi]]$slot
            break
          }
        }
        # A refused job writes no OUTHAZ=, so SAS reads whatever dataset of
        # that name is already on disk: a libref the caller mapped comes
        # first, and only without one does the block fall back to the NULL
        # fit below (#822 review).
        if (!is.null(match_slot)) {
          fit_ref <- match_slot
        } else if (!is.null(refused_slot) && !has_libref) {
          # Only a job SAS did not run names this dataset: the block reads
          # nothing this file writes, and predicts from the NULL fit below,
          # which warns, rather than counting as unresolved and stopping.
          fit_ref <- refused_slot
        } else if (has_libref) {
          if (!is.null(loaded_ext[[this_inhaz]])) {
            fit_ref <- loaded_ext[[this_inhaz]]
          } else {
            lib <- sub("[.].*$", "", this_inhaz)
            mem <- tolower(sub("^[^.]*[.]", "", this_inhaz))
            dir <- unname(librefs[[lib]])
            # A libref names a directory of SAS datasets, so the member's
            # on-disk form is <member>.sas7bdat -- a bare member name
            # matches neither branch hzr_read_outhaz() dispatches on and
            # cannot run. If the librefs value already carries a recognised
            # extension, an analyst who has already converted the fit (e.g.
            # to .rds) is naming that file directly, verbatim.
            read_expr <- if (grepl("[.](rds|sas7bdat)$", dir,
                                    ignore.case = TRUE)) {
              bquote(hzr_read_outhaz(.(dir)))
            } else {
              bquote(hzr_read_outhaz(
                file.path(.(dir), .(paste0(mem, ".sas7bdat")))))
            }
            fit_ref <- .hzr_next_call_name(calls, "fit")
            calls[[fit_ref]] <- call("<-", as.name(fit_ref), read_expr)
            loaded_ext[[this_inhaz]] <- fit_ref
          }
        } else {
          n_unresolved_inhaz <- n_unresolved_inhaz + 1L
          if (is.null(first_unresolved_inhaz)) {
            first_unresolved_inhaz <- this_inhaz
          }
          if (length(fits) > 1L) {
            untr <- rbind(untr, .hzr_untranslated_frame(
              NA_integer_, paste0("INHAZ=", this_inhaz),
              sprintf(paste("does not match any of this job's %d OUTHAZ",
                             "values; ambiguous which fit() this predict()",
                             "belongs to, defaulting to `%s`"),
                      length(fits), fit_ref)
            ))
          }
        }
      }

      pred_call <- .hzr_retarget_fit(r$call, fit_ref)
      pred_haz_call <- .hzr_retarget_fit(r$call_haz, fit_ref)
      # The fit it predicts from is NULL, because PROC HAZARD did not run
      # that job: SAS predicts nothing from it, and neither does this (#435).
      ref <- Filter(function(f) identical(f$slot, fit_ref), fits)
      # A block PROC HAZPRED itself rejects keeps its own reason (#822 review).
      if (length(ref) && isTRUE(ref[[1L]]$refused) && !isTRUE(r$refused) &&
            !is.null(pred_call)) {
        pred_call <- as.call(list(quote(warning), paste0(
          "This PROC HAZPRED block predicts from `", fit_ref, "`, which is ",
          "NULL because ",
          if (isTRUE(ref[[1L]]$outhaz_unknown)) {
            paste0("that step uses SAS macros, is not translated, and may ",
                   "have written the INHAZ= dataset")
          } else if (isTRUE(ref[[1L]]$not_translated)) {
            "that step uses SAS macros and is not translated"
          } else {
            "PROC HAZARD did not run that job"
          },
          ", so this document makes no prediction for it."), call. = FALSE))
        pred_haz_call <- NULL
      }

      # The grid is an assignment, placed right before the predict() chunk
      # that uses it.
      if (!is.null(r$grid) && !is.null(pred_call[["newdata"]])) {
        nm <- as.character(pred_call[["newdata"]])
        grid_slot <- .hzr_next_call_name(calls, "grid")
        calls[[grid_slot]] <- call("<-", as.name(nm), r$grid)
        grid <- r$grid
      }

      calls[[.hzr_next_call_name(calls, "pred")]] <- pred_call
      if (!is.null(pred_haz_call)) {
        calls[[.hzr_next_call_name(calls, "pred_haz")]] <- pred_haz_call
      }
    }
    untr <- rbind(untr, r$untranslated)
    seen <- seen + r$tokens_seen
    mapped <- mapped + r$tokens_mapped
    if (!is.null(never)) {
      made <- setdiff(names(calls), kept$calls)
      not_run[made] <- never
      for (v in setdiff(names(kept), "calls")) assign(v, kept[[v]])
    }
  }

  outhaz_vec <- unlist(lapply(fits, function(x) x$outhaz))
  if (!length(outhaz_vec)) outhaz_vec <- NULL

  job <- .hzr_sas_job(
    source = list(path = path,
                  checksum = unname(tools::md5sum(path))),
    calls = calls, grid = grid, inhaz = first_unresolved_inhaz,
    outhaz = outhaz_vec, untranslated = untr,
    coverage = list(tokens_seen = seen, tokens_mapped = mapped),
    notes = notes, not_run = not_run
  )
  job$inhaz_resolved <- is.null(first_unresolved_inhaz)
  .hzr_validate_sas_job(job)

  if (!is.null(first_unresolved_inhaz)) {
    msg <- if (n_unresolved_inhaz > 1L) {
      sprintf(paste("%d unresolved INHAZ values (first: %s) in %s;",
                     "the emitted document will stop() rather than render."),
              n_unresolved_inhaz, first_unresolved_inhaz, basename(path))
    } else {
      sprintf(paste("unresolved INHAZ=%s in %s;",
                     "the emitted document will stop() rather than render."),
              first_unresolved_inhaz, basename(path))
    }
    warning(msg, call. = FALSE)
  }
  if (nrow(untr)) {
    warning(nrow(untr), " untranslated construct(s) in ", basename(path), ": ",
            paste(unique(untr$construct), collapse = ", "), call. = FALSE)
  }

  if (!is.null(out_dir)) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    writeLines(
      .hzr_render_qmd(job),
      file.path(out_dir, sub("[.]sas$", ".qmd", basename(path)))
    )
  }
  invisible(job)
}


#' The callout a translated ICENSOR job carries, above its fit (#543).
#'
#' The fit uses `objective = "sas"`, so the value it reports is PROC HAZARD's
#' objective rather than a log-likelihood. The reader meets this before the
#' code, as for the SELECTION note below.
#' @noRd
.hzr_sas_objective_note <- function() {
  list(
    title = "ICENSOR: fitted on PROC HAZARD's objective, not a log-likelihood",
    body = paste(
      "This job has ICENSOR, so the chunk below uses `objective = \"sas\"`:",
      "the interval-censored rows enter as PROC HAZARD accumulates them, the",
      "interval-mean hazard over (lower bound, time], rather than as the",
      "probability of an event in the interval. That reproduces PROC",
      "HAZARD's estimates. The value it reports as the objective is PROC",
      "HAZARD's, not a log-likelihood, so do not compare it with a",
      "log-likelihood from another fit or use it in a likelihood-ratio test.",
      "See ?hazard, argument `objective`.")
  )
}

#' The callout a translated SELECTION job carries, above its screen.
#'
#' `hzr_stepwise()` runs the job's own candidates, flags and thresholds, but
#' it cannot be expected to reach `PROC HAZARD`'s selected set: SAS uses
#' approximate variances during selection, which the entry statistic here
#' reproduces (except for a candidate refitted because its information is
#' indefinite) but the Wald removal tests do not, and `force_in` is not
#' phase-keyed where SAS's `/I` is. The
#' divergence is recorded against a real fixture in
#' `tests/testthat/test-sas-parity.R` (hm.death.AVC). The reader meets this
#' before the code, which is why it is a note on the chunk rather than a row
#' in `$untranslated` (#160).
#' @noRd
.hzr_selection_divergence_note <- function(direction = "both") {
  # Only what this screen's direction does: a BACKWARD screen never enters,
  # and a forward-only (NOSTEPWISE) screen never removes, so neither the
  # entry statistic nor re-entry applies to both.
  enters <- !identical(direction, "backward")
  removes <- !identical(direction, "forward")
  list(
    title = paste("SELECTION: this screen may select a different model than",
                  "PROC HAZARD did"),
    body = paste(c(
      "This job's SELECTION statement is translated into hzr_stepwise() with",
      "the job's own candidates, per-variable flags and SLENTRY/SLSTAY",
      "thresholds. The screen is real, and the selected model may still",
      "differ from the one PROC HAZARD chose, for reasons that cannot be",
      "tuned away. PROC HAZARD uses approximate variances during selection",
      "(it ignores the shaping-parameter covariances).",
      if (enters) c(
        "The entry statistic here reproduces that approximation, except for",
        "a candidate whose information is indefinite, which is refitted and",
        "Wald-tested instead."),
      if (removes) c(
        "The Wald tests behind the drop decisions use the full Hessian, so",
        "removals can differ."),
      "SAS's /I holds a variable in ONE phase, while hzr_stepwise()'s",
      "force_in is keyed by variable name across every phase, which is why a",
      "job whose /I variable is movable in another phase is refused rather",
      "than screened here.",
      if (enters && removes) c(
        "And PROC HAZARD makes one move a step, a removal before any entry,",
        "where hzr_stepwise() makes an entry and then a removal in each",
        "iteration, so the moves can come in a different order. The MOVE",
        "limit itself is the same: max_move counts a variable's exits from",
        "each phase, as MOVE does."),
      "The divergence is recorded against the hm.death.AVC fixture in",
      "tests/testthat/test-sas-parity.R. Read the selected model as this",
      "package's screen of this job's candidates, not as a reproduction of",
      "the SAS run, and compare it against the SAS listing before relying on",
      "it. A candidate the screen could not test is reported: by",
      "hzr_stepwise() itself when that stopped the screen or left a",
      "variable untested for want of a variance, and otherwise by the",
      "uncomputable-score check below it."
    ), collapse = " ")
  )
}
