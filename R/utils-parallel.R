#' Evaluate an expression with the parallel backend requested by `ncores`
#'
#' DynForest relies on the `future` framework. The backend is chosen as
#' follows:
#' * `ncores` is a positive integer: `ncores` background R sessions
#'   (`future::multisession`) are used, or sequential processing when
#'   `ncores = 1`. The user's plan is restored on exit.
#' * `ncores = NULL` and the user has set a non-sequential `future::plan()`:
#'   the user's plan is used as is (e.g. a cluster or an HPC scheduler).
#' * `ncores = NULL` and the current plan is sequential (the default): all
#'   available cores but one (`parallelly::availableCores(omit = 1)`), which
#'   respects limits set by job schedulers and `mc.cores`.
#'
#' @param ncores Number of cores, or `NULL`.
#' @param expr Expression to evaluate.
#'
#' @return The value of `expr`.
#'
#' @keywords internal
#' @noRd
with_ncores <- function(ncores, expr) {
  if (!is.null(ncores)) {
    valid <- is.numeric(ncores) && length(ncores) == 1L && !is.na(ncores)
    if (!valid || ncores < 1) {
      cli_abort("{.arg ncores} must be a single positive integer or NULL.")
    }
    ncores <- as.integer(ncores)
    old_plan <- if (ncores == 1L) {
      future::plan(future::sequential)
    } else {
      future::plan(future::multisession, workers = ncores)
    }
    on.exit(future::plan(old_plan), add = TRUE)
  } else if (inherits(future::plan(), "sequential")) {
    n_available <- parallelly::availableCores(omit = 1L)
    if (n_available > 1L) {
      old_plan <- future::plan(future::multisession, workers = n_available)
      on.exit(future::plan(old_plan), add = TRUE)
    }
  }
  force(expr)
}

#' Evaluate an expression without altering the caller's random number stream
#'
#' @keywords internal
#' @noRd
preserve_rng <- function(expr) {
  genv <- globalenv()
  had_seed <- exists(".Random.seed", envir = genv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = genv, inherits = FALSE)
  }
  on.exit(
    {
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = genv)
      } else if (exists(".Random.seed", envir = genv, inherits = FALSE)) {
        rm(".Random.seed", envir = genv)
      }
    },
    add = TRUE
  )
  force(expr)
}

#' Evaluate an expression with a given seed, leaving the caller's RNG intact
#'
#' @keywords internal
#' @noRd
with_seed <- function(seed, expr) {
  preserve_rng({
    set.seed(seed)
    expr
  })
}

#' Parallel lapply used throughout the package
#'
#' Thin wrapper around `future.apply::future_lapply()` that
#' * leaves the caller's random number stream untouched,
#' * optionally reports progress through `progressr`,
#' * lifts the size limit on exported globals (the forest object can be large).
#'
#' @param X Vector to iterate over.
#' @param FUN Function applied to each element of `X`.
#' @param seed Passed to `future.seed`: `FALSE` when `FUN` uses no random
#'   numbers, `TRUE`, a single integer seed, or a list of `.Random.seed`
#'   values (one per element of `X`).
#' @param progress Logical, display a progress bar?
#'
#' @keywords internal
#' @noRd
parallel_lapply <- function(X, FUN, seed = FALSE, progress = FALSE) {
  old_opts <- options(future.globals.maxSize = Inf)
  on.exit(options(old_opts), add = TRUE)

  run <- function() {
    tick <- if (progress) progressr::progressor(along = X) else function(...) NULL
    future.apply::future_lapply(X, function(x) {
      out <- FUN(x)
      tick()
      out
    }, future.seed = seed)
  }

  preserve_rng(if (progress) progressr::with_progress(run()) else run())
}

#' Number of workers used by the current plan (for reporting)
#'
#' @keywords internal
#' @noRd
n_workers <- function() {
  as.integer(future::nbrOfWorkers())
}
