# The start search: which starts a fit tries, and how it chooses among them.
#
# `search = "kmeans"` is the search of latents 0.96.1 and earlier: `n_starts`
# starts (Ward's clustering first, then k-means from random centres; group
# classes from k-means of the group compositions or from random compositions),
# each run to the end. `search = "emEM"` screens a larger pool by short EM
# runs and runs only the best `n_starts` to the end (Biernacki, Celeux &
# Govaert, 2003); the pool begins with the kmeans search's own starts, drawn
# in the same order, followed by random partitions and random centres.

#' Settings of the emEM search that are not arguments
#'
#' Chosen by the start-search benchmark (SEARCH-PLAN.md, section 6): ten
#' screening iterations found a lower maximum than twenty on 9 of 200 EEE
#' datasets and a higher one on none.
#'
#' @return A list of `pool_factor` (the pool is this many times `n_starts`
#'   when `n_screen` is `NULL`), `iterations` (the screening budget) and
#'   `protect_first` (whether start 1, Ward's, always runs to the end).
#' @noRd
.latents_search_defaults <- function() {
  list(pool_factor = 5L, iterations = 20L, protect_first = TRUE)
}

#' Validate a requested start search
#'
#' @param search `NULL` (the default, chosen from the covariance structure by
#'   `.latents_default_search()`), `"kmeans"` or `"emEM"`.
#' @return `search`, unchanged.
#' @noRd
.latents_check_search <- function(search) {
  if (is.null(search)) return(NULL)
  if (!is.character(search) || length(search) != 1L || is.na(search) ||
      !search %in% c("kmeans", "emEM")) {
    stop(errorCondition(paste(
      "`search` must be \"kmeans\", \"emEM\" or NULL (the default, which",
      "chooses by the covariance structure)."),
      class = "latents_bad_argument", call = NULL))
  }
  search
}

#' The default start search of a profile model
#'
#' Sharing a covariance matrix (EII, EEI, EEE) removes the isolated-component
#' collapse mechanism of profile-specific covariance models (McLachlan & Peel,
#' 2000, section 3.8). The screened emEM search is the default for these models.
#' Degenerate data or excessive class counts can still put a shared covariance
#' on its floor, so boundary checks remain necessary; a higher likelihood does
#' not guarantee a substantively better classification. With
#' profile-specific covariances a higher maximum can be such a collapse, and
#' the kmeans search stays the default.
#'
#' @param structure The resolved covariance structure code.
#' @param continuous The continuous indicators.
#' @return `"emEM"` or `"kmeans"`.
#' @noRd
.latents_default_search <- function(structure, continuous) {
  stopifnot(is.character(structure), length(structure) == 1L,
            is.character(continuous))
  if (length(continuous) > 0L && structure %in% c("EII", "EEI", "EEE")) "emEM" else "kmeans"
}

#' Validate `n_screen` and resolve the screening plan of a fit
#'
#' @param search `"kmeans"` or `"emEM"`.
#' @param n_starts Starts run to the end.
#' @param n_screen `NULL` or the pool size.
#' @param max_iter The fit's iteration budget.
#' @param supplied Whether the caller supplied a `start`.
#' @param screen_iter `NULL` or the EM iterations of each screened start
#'   (`.latents_search_defaults()$iterations` when `NULL`), capped at
#'   `max_iter`.
#' @return `NULL` when nothing is screened (`"kmeans"`, or a supplied start
#'   that runs alone), otherwise the `screen` list for
#'   `.latents_run_starts()`, which also keeps `screen_iter` as supplied.
#' @noRd
.latents_search_screen <- function(search, n_starts, n_screen, max_iter,
                                   supplied = FALSE, screen_iter = NULL) {
  if (!is.null(n_screen)) {
    if (!is.numeric(n_screen) || length(n_screen) != 1L || !is.finite(n_screen) ||
        n_screen != round(n_screen) || n_screen < n_starts ||
        n_screen > .Machine$integer.max) {
      stop(errorCondition(sprintf(paste(
        "`n_screen` must be a single whole number no smaller than `n_starts`",
        "(%d): it is the number of starts screened, of which `n_starts` are run",
        "to the end."), as.integer(n_starts)),
        class = "latents_bad_argument", call = NULL))
    }
    if (identical(search, "kmeans")) {
      stop(errorCondition(paste(
        "`n_screen` sets the pool of the emEM search; `search = \"kmeans\"`",
        "screens nothing. Drop `n_screen`, or use `search = \"emEM\"`."),
        class = "latents_bad_argument", call = NULL))
    }
  }
  if (!is.null(screen_iter)) {
    if (!is.numeric(screen_iter) || length(screen_iter) != 1L ||
        !is.finite(screen_iter) || screen_iter != round(screen_iter) ||
        screen_iter < 1 || screen_iter > .Machine$integer.max) {
      stop(errorCondition(paste(
        "`screen_iter` must be a single whole number of at least 1: it is the",
        "number of EM iterations each screened start runs."),
        class = "latents_bad_argument", call = NULL))
    }
    if (identical(search, "kmeans")) {
      stop(errorCondition(paste(
        "`screen_iter` sets the screening of the emEM search; `search =",
        "\"kmeans\"` screens nothing. Drop `screen_iter`, or use",
        "`search = \"emEM\"`."),
        class = "latents_bad_argument", call = NULL))
    }
    screen_iter <- as.integer(screen_iter)
  }
  if (identical(search, "kmeans")) return(NULL)
  # A supplied start that is the only start is evaluated as it is.
  if (supplied && n_starts == 1L) return(NULL)
  defaults <- .latents_search_defaults()
  n_pool <- as.integer(n_screen %||% (defaults$pool_factor * n_starts))
  list(n_pool = n_pool,
       iterations = min(screen_iter %||% defaults$iterations, max_iter),
       protect = if (supplied || defaults$protect_first) 1L else integer(),
       screen_iter = screen_iter)
}

#' The kind of start at a position of the pool
#'
#' Positions up to `n_starts` are the kmeans search's starts; after them the
#' pool alternates random partitions and random centres.
#'
#' @param start_index Position in the pool.
#' @param n_starts Starts run to the end.
#' @return `"kmeans"`, `"partition"` or `"centres"` (`"kmeans"` also for
#'   start 1, which the caller initializes by Ward's clustering).
#' @noRd
.latents_start_kind <- function(start_index, n_starts) {
  if (start_index <= n_starts) return("kmeans")
  if ((start_index - n_starts) %% 2L == 1L) "partition" else "centres"
}

#' The label of a start's kind in the starts table
#' @inheritParams .latents_start_kind
#' @return `"ward"`, `"kmeans"`, `"partition"` or `"centres"`.
#' @noRd
.latents_start_kind_label <- function(start_index, n_starts) {
  if (start_index == 1L) "ward" else .latents_start_kind(start_index, n_starts)
}

#' The search controls a fit records
#'
#' Kept separately from what the search found, so a refit (bootstrap,
#' sensitivity) repeats the search that was requested.
#'
#' @param search `"kmeans"` or `"emEM"`.
#' @param n_starts Starts run to the end.
#' @param screen The resolved screening plan, or `NULL`.
#' @param select_start The requested selection rule.
#' @param boundary_policy The requested `boundary` (the fit's own `boundary`
#'   field is whether the selected solution is at the bound).
#' @return A list of `search`, `n_starts`, `n_screen` (`NULL` when nothing
#'   was screened), `select_start` and `boundary_policy`, and `screen_iter`
#'   when the screening iterations were supplied (a fit with the default
#'   screening keeps the fields it had before `screen_iter` existed), and
#'   `second_pool` (`after`, the size of the first pool, and `n_starts`, the
#'   starts of the second run to the end) when a second pool was screened.
#' @noRd
.latents_search_record <- function(search, n_starts, screen, select_start,
                                   boundary_policy) {
  c(list(search = search, n_starts = as.integer(n_starts),
         n_screen = screen$n_pool, select_start = select_start,
         boundary_policy = boundary_policy),
    if (!is.null(screen$screen_iter)) list(screen_iter = screen$screen_iter),
    # The second pool of fmm()'s default search: `n_screen` counts both pools,
    # and a refit needs the first pool's size to screen the two again.
    if (!is.null(screen$second)) list(second_pool = screen$second))
}

#' The fitting controls a bootstrap refit of a model uses
#'
#' A refit repeats the search and the stopping rule the model was fitted
#' with, so the statistic and its reference distribution come from the same
#' procedure; an explicit `n_starts`, `max_iter` or `tol` overrides them for
#' every model. A fit made before these controls were recorded falls back to
#' the values `bootstrap_lrt()` used to apply to every refit (10 starts, 1000
#' iterations, `1e-8`, the default search, selection and acceleration).
#'
#' @param model A fitted model.
#' @param n_starts,max_iter,tol `NULL` to inherit, or an override.
#' @return A named list of `search`, `n_starts`, `n_screen`, `screen_iter`,
#'   `max_iter`, `tol`, `acceleration`, `select_start` and `boundary`.
#' @noRd
.latents_refit_controls <- function(model, n_starts = NULL, max_iter = NULL,
                                    tol = NULL) {
  recorded <- !is.null(model$search)
  starts <- as.integer(n_starts %||% (if (recorded) model$n_starts) %||% 10L)
  search <- model$search %||% "kmeans"
  # A changed number of starts takes the default pool for that number.
  # A fit with a second pool (fmm()'s default search with three or more
  # profiles) recorded both pools in `n_screen`: its refit is given the first
  # pool, and fmm() adds the second (`.latents_fmm_refit_arguments()`). Given
  # the 500 of both, the refit screened one pool of 500 and ran 30 starts
  # where the fit ran 50, without the starts that vary the factor parameters.
  n_screen <- if (identical(search, "emEM") &&
                  identical(starts, as.integer(model$n_starts))) {
    model$second_pool$after %||% model$n_screen
  }
  # The screening iterations do not depend on the number of starts.
  screen_iter <- if (identical(search, "emEM")) model$screen_iter
  list(search = search, n_starts = starts, n_screen = n_screen,
       screen_iter = screen_iter,
       max_iter = as.integer(max_iter %||% (if (recorded) model$max_iter) %||% 1000L),
       tol = tol %||% (if (recorded) model$tol) %||% 1e-8,
       acceleration = model$acceleration %||% "squarem",
       select_start = model$select_start %||% "likelihood",
       boundary = model$boundary_policy %||% "allow")
}

#' The refit controls of a bootstrap, one row per model
#' @param controls A named list (`null`, `alternative`) from
#'   `.latents_refit_controls()`.
#' @return A data frame, one row per model, with the role and every control
#'   (`n_screen` is `NA` when nothing is screened, `screen_iter` when the
#'   default screening iterations are used).
#' @noRd
.latents_refit_controls_frame <- function(controls) {
  rows <- lapply(names(controls), function(role) {
    control <- controls[[role]]
    data.frame(role = role, search = control$search, n_starts = control$n_starts,
               n_screen = control$n_screen %||% NA_integer_,
               screen_iter = control$screen_iter %||% NA_integer_,
               max_iter = control$max_iter, tol = control$tol,
               acceleration = control$acceleration,
               select_start = control$select_start, boundary = control$boundary,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' Add the emEM columns to a starts table
#'
#' Under emEM every start of the pool has a row: its kind, whether it was run
#' to the end, and its likelihood after screening (for a start run to the end,
#' `log_likelihood` is its final one). A kmeans table is returned unchanged.
#'
#' @param table The engine's starts table, one row per start.
#' @param found The result of `.latents_run_starts()`.
#' @param n_starts Starts run to the end.
#' @param supplied Whether start 1 was supplied by the caller.
#' @param objective What the starts were screened on: `"log_likelihood"`, or
#'   `"log_posterior"` under the Bayes constants (review E9).
#' @return The table, with `kind`, `stage` and `screened_log_likelihood` (or
#'   `screened_log_posterior`) under emEM.
#' @noRd
.latents_search_columns <- function(table, found, n_starts, supplied = FALSE,
                                    objective = c("log_likelihood", "log_posterior")) {
  objective <- match.arg(objective)
  if (is.null(found$stage)) return(table)
  table$kind <- vapply(seq_len(nrow(table)), function(start_index) {
    if (start_index == 1L && supplied) "supplied" else
      .latents_start_kind_label(start_index, n_starts)
  }, character(1))
  table$stage <- found$stage
  table[[paste0("screened_", objective)]] <- found$screened_scores
  table
}

#' Whether each start was run to the end
#' @param found The result of `.latents_run_starts()`.
#' @return A logical vector, one per start; all `TRUE` for the kmeans search.
#' @noRd
.latents_final_stage <- function(found) {
  if (is.null(found$stage)) rep(TRUE, length(found$attempts)) else
    found$stage == "final"
}


#' The second pool of a factor mixture's default search
#'
#' With three or more profiles the likelihood of a factor mixture has more
#' local maxima than the first pool reaches: in the search sweep of 2026-12-23
#' (48 data sets against Mplus `STARTS = 500 125` and Latent GOLD) the search
#' of latents 1.8.13 (150 starts screened, 30 run to the end) ended below a
#' maximum both programs found in models of three and four profiles, and in
#' none of two. A second pool of 350 random starts is therefore screened and
#' its best 20 are run to the end with the 30 of the first: 500 screened and
#' 50 run, the first 30 chosen as before, so that no fit ends lower than it
#' did. Every other start of the second pool also varies the factor
#' parameters (`.latents_fmm_vary_start()`). It is added only where the search is the default one: `n_starts` and
#' `n_screen` not given.
#' @param screen The screening controls (`.latents_search_screen()`).
#' @param n_profiles The number of profiles.
#' @return `screen`, with `second` and the larger `n_pool` when a second pool
#'   is screened.
#' @noRd
.latents_fmm_second_pool <- function(screen, n_profiles) {
  if (is.null(screen) || n_profiles < 3L) return(screen)
  screen$second <- list(after = screen$n_pool, n_starts = 20L)
  screen$n_pool <- screen$n_pool + 350L
  screen
}
