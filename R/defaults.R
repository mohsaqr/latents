# Presets of another program's defaults: `defaults = "mplus"` or
# in lpa(), lca(), their enumerations and growth mixtures.
#
# A preset only fills in arguments the caller left out, so a preset fit is
# exactly the fit of the call with those arguments written out; an argument the
# caller gives wins. A setting enters a preset only when a comparison kit shows
# that, with it, latents reproduces that program's default run
# (equivalence/presets/README.md has the audit of every candidate setting).

#' The settings of each preset, by verb
#'
#' One row per argument a preset sets for a verb (`"lpa"`, `"lca"`,
#' `"growth"`). Every value is a character string, the value of that argument.
#' Latent GOLD's Cluster module fits by default the model latents fits by
#' default; what differs (posterior-mode estimates under its Bayes constants,
#' listwise deletion) no argument reproduces, so it sets nothing.
#' @return A data frame: `preset`, `verb`, `argument`, `value`.
#' @noRd
.latents_preset_settings <- function() {
  data.frame(
    preset = "mplus",
    verb = c("lpa", "lpa", "lca", "growth", "growth", "growth"),
    argument = c("variance_model", "missing", "missing", "variance",
                 "random_covariance", "missing"),
    value = c("equal", "fiml", "fiml", "occasion", "equal", "omit"),
    stringsAsFactors = FALSE)
}

#' The program and version each preset mirrors
#' @return A named character vector.
#' @noRd
.latents_preset_programs <- function() {
  c(mplus = "Mplus 9.1")
}

#' Arguments that state the covariance structure in place of `variance_model`
#'
#' `model`, `volume`, `shape` and `orientation` name the whole structure, and
#' `multilpa()` refuses them together with `variance_model`; a caller who gives
#' one has stated the variances, so the preset's `variance_model` gives way.
#' @return A character vector.
#' @noRd
.latents_preset_structure_arguments <- function() {
  c("model", "volume", "shape", "orientation")
}

#' Resolve a preset for one verb
#'
#' @param defaults The preset, already matched.
#' @param verb `"lpa"`, `"lca"` or `"growth"`.
#' @param given The names of the arguments the caller gave.
#' @return A list: `arguments`, a named list of the arguments the preset adds
#'   (empty for `"latents"`), and `record`, `NULL` for `"latents"` and
#'   otherwise what the fit stores as `$defaults`: `preset`, `program` and
#'   `settings`, a data frame with one row per argument the preset sets for
#'   the verb (`argument`, `value`, `applied`, `FALSE` where the caller's own
#'   argument won).
#' @noRd
.latents_preset_resolve <- function(defaults, verb, given) {
  stopifnot("`defaults` must be one preset name" =
              is.character(defaults) && length(defaults) == 1L,
            "`verb` must be one of the verbs presets cover" =
              verb %in% c("lpa", "lca", "growth"))
  if (identical(defaults, "latents")) return(list(arguments = list(), record = NULL))
  settings <- .latents_preset_settings()
  rows <- settings[settings$preset == defaults & settings$verb == verb,
                   c("argument", "value")]
  replaced <- rows$argument == "variance_model" &
    any(.latents_preset_structure_arguments() %in% given)
  applied <- !rows$argument %in% given & !replaced
  record <- list(preset = defaults, program = .latents_preset_programs()[[defaults]],
                 settings = data.frame(argument = rows$argument, value = rows$value,
                                       applied = applied, stringsAsFactors = FALSE,
                                       row.names = NULL))
  list(arguments = stats::setNames(as.list(rows$value[applied]), rows$argument[applied]),
       record = record)
}

#' Refuse a preset a growth or regression mixture does not have
#'
#' Mplus's defaults are audited for growth mixtures only: its regression
#' mixtures and latent class growth models share slopes and occasion variances
#' by conventions `mixture_regression()` cannot state without random effects.
#' Latent GOLD has no growth mixture default (one is a Regression model the user
#' builds from continuous factors).
#' @param defaults The matched preset.
#' @param random The caller's `random`.
#' @return `NULL`, invisibly, or `latents_bad_argument`.
#' @noRd
.latents_preset_growth_check <- function(defaults, random) {
  if (identical(defaults, "latents") || (identical(defaults, "mplus") && !is.null(random))) {
    return(invisible(NULL))
  }
  stop(errorCondition(paste(
    "`defaults = \"mplus\"` covers growth mixtures (`random`) only. Mplus's",
    "regression mixtures share their slopes and residual variance across the",
    "classes unless told otherwise; state that with `common` and",
    "`variance = \"equal\"`."),
    class = "latents_bad_argument", call = NULL))
}

#' The table of a fit's preset settings
#'
#' @param x A fit made with `defaults = "mplus"`.
#' @return A data frame with one row per argument the preset sets: `preset`,
#'   `program`, `argument`, `value`, `applied`.
#' @noRd
.latents_defaults_frame <- function(x) {
  record <- x$defaults
  settings <- record$settings
  data.frame(preset = rep(record$preset, nrow(settings)),
             program = rep(record$program, nrow(settings)),
             settings, stringsAsFactors = FALSE, row.names = NULL)
}

#' Print the line naming a fit's preset
#' @param x A fit.
#' @return `NULL`, invisibly; prints one line for a fit made with a preset,
#'   nothing otherwise.
#' @noRd
.latents_print_defaults <- function(x) {
  record <- x$defaults
  if (is.null(record)) return(invisible(NULL))
  settings <- record$settings
  used <- settings[settings$applied, , drop = FALSE]
  described <- if (nrow(settings) == 0L) {
    "the model latents fits by default, by maximum likelihood (no Bayes constants)"
  } else if (nrow(used) == 0L) {
    "every argument it sets was given in the call"
  } else paste(sprintf("%s = \"%s\"", used$argument, used$value), collapse = ", ")
  cat(sprintf("Defaults of %s (`defaults = \"%s\"`): %s%s\n", record$program,
              record$preset, described,
              if (nrow(settings) == 0L) "" else "; get_results(x, \"defaults\")"))
  invisible(NULL)
}

#' Record a preset on an enumeration grid and on each of its candidates
#' @param grid An enumeration grid.
#' @param preset The resolved preset.
#' @return The grid; unchanged without a preset.
#' @noRd
.latents_preset_grid <- function(grid, preset) {
  if (is.null(preset$record)) return(grid)
  grid[["fits"]] <- lapply(.subset2(grid, "fits"), function(fit) {
    if (is.null(fit)) return(fit)
    fit$defaults <- preset$record
    fit
  })
  grid[["defaults"]] <- preset$record
  grid
}

#' Fit a single-level profile or class model under a preset
#'
#' The preset's arguments are added to the caller's, and the model is the one
#' that call with them written out would fit.
#' @param fitter `multilpa` or `multilca`.
#' @param arguments The fitting arguments, without the preset's.
#' @param preset The resolved preset.
#' @return The fit.
#' @noRd
.latents_preset_fit <- function(fitter, arguments, preset) {
  do.call(fitter, c(arguments, preset$arguments))
}
