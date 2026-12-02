# Single-level latent profile and latent class analysis.
#
# The package's models are two-level: observations nested in groups, with
# latent classes at both levels. A single-level model is the special case with
# one observation per unit and no group classes. `multilpa(id = NULL)` fits it;
# these two verbs name it, so that the ordinary analysis reads as what it is.

#' Fit a latent profile model that groups observations by their pattern on
#' continuous indicators
#'
#' @description
#' `lpa()` fits a latent profile model, which describes heterogeneity in
#' continuous indicators through a specified number of latent profiles. Each
#' profile represents a pattern of indicator means and within-profile variation,
#' estimated as a finite mixture of multivariate normal distributions.
#'
#' By default, indicators are independent within profiles and their variances
#' differ across profiles. Alternative covariance structures allow associations
#' between indicators within profiles and equality constraints across profiles.
#' The fitted model provides profile means, variances, proportions, and
#' posterior membership probabilities for each observation, together with
#' model-fit and classification summaries.
#'
#' The model treats observations as independent. For observations nested within
#' groups, use [multilpa()]. Additional measurement options support mixed
#' continuous and discrete indicators.
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the indicator columns. Numeric columns are continuous
#'   indicators; categorical ones are named in `categorical`.
#' @param n_profiles Number of profiles; a positive integer.
#' @param ... Further arguments, passed to [multilpa()], which documents all
#'   of them. The ones used most often:
#'   * `variance_model`: `"varying"` (default) gives each profile its own
#'     variances; `"equal"` gives all profiles the same variances.
#'   * `covariance_model`: `"diagonal"` (default) treats the indicators as
#'     uncorrelated within a profile; `"full"` estimates their within-profile
#'     covariances.
#'   * `model`: the covariance structure as one of mclust's fourteen codes
#'     (`"EII"`, `"VII"`, `"EEI"`, `"VEI"`, `"EVI"`, `"VVI"`, `"EEE"`,
#'     `"VEE"`, `"EVE"`, `"VVE"`, `"EEV"`, `"VEV"`, `"EVV"`, `"VVV"`),
#'     instead of `variance_model` and `covariance_model`. The default
#'     structure is `"VVI"`.
#'   * `missing`: `"error"` (default) stops when an indicator has a missing
#'     value; `"fiml"` keeps every row and uses the values it has.
#'   * `categorical`, `ordinal`, `count`: indicators in `vars` that are not
#'     continuous.
#'   * `n_starts` (default 10) and `seed`: the number of starts and the seed
#'     that makes them reproducible.
#'   * `boundary`: `"allow"` (default) or `"exclude"`, whether a solution
#'     with a variance at its lower bound may be reported.
#'   * `prior`, `noise` and `profile_covariates`: a prior on the Gaussian
#'     parameters, a noise component for outliers, and covariates that
#'     predict profile membership.
#'   * `direct_effects`: covariates that act on an indicator within the
#'     profiles, written `"indicator ~ covariate"`, shifting a continuous
#'     indicator's mean (or a categorical indicator's log odds) by the same
#'     amount in every profile. [multilpa()] documents the argument and
#'     [lca()] the model on categorical indicators.
#'
#'   `id` and `n_group_classes` are not accepted: they belong to the
#'   two-level model.
#' @param known_class `NULL` (default), or the name of a column of `data`
#'   holding an observed grouping (gender, country, cohort) without missing
#'   values: a class variable whose membership is known, Mplus's
#'   `KNOWNCLASS`. Its values are the known classes. See *Known classes*.
#' @param invariance With `known_class`, what is equal across the known
#'   classes:
#'   * `"measurement"` (default): the profile means and variances, so the
#'     profiles are the same in every known class and only their sizes
#'     differ;
#'   * `"full"`: the profile sizes too;
#'   * `"means"`: the profile means only; the variances (covariances) and
#'     sizes differ (a diagonal structure only);
#'   * `"none"`: nothing, a separate mixture in every known class.
#' @return A fitted model of class `multilpa`, or `multilpa_covariates` when
#'   `profile_covariates` is given, or `multilpa_known_class` with
#'   `known_class`. Printing it shows the log likelihood,
#'   convergence, profile sizes and profile means; `summary()` prints every
#'   table. [get_results()] returns the tables by name, among them:
#'   * `"profiles"` (also `as.data.frame(fit)`): one row per profile and
#'     indicator, with the mean, variance and their standard errors;
#'   * `"profile_probabilities"`: the proportion of each profile;
#'   * `"assignments"`: the data with each row's most likely profile and its
#'     posterior probabilities;
#'   * `"classification"` and `"entropy"`: how clearly the rows are
#'     classified;
#'   * `"information_criteria"`: the log likelihood, AIC, BIC and related
#'     criteria;
#'   * `"starts"`: the log likelihood and convergence of every start.
#'
#'   `get_results(fit, "all")` returns every table. The fit's `call` records
#'   the original `lpa()` call.
#' @section Conditions:
#'   Errors: `latents_bad_argument` when `id` or `n_group_classes` is passed
#'   or an argument has a value that is not accepted; `latents_bad_data` when
#'   a column is missing from `data` or an indicator has missing values under
#'   `missing = "error"`; `latents_unidentified` when there are more profiles
#'   than distinct rows. Warnings: `latents_unconverged` when the reported
#'   start did not converge, `latents_boundary` when a variance is at its
#'   lower bound, and `latents_small_classes` when a profile is nearly empty.
#'   [multilpa()] raises the others, and [latents-conditions] lists them all.
#' @section Known classes:
#'   With `known_class` the model has two class variables, the observed one
#'   and the profiles: a multiple-group mixture. Its likelihood is
#'   `prod_i P(g_i) sum_k P(k | g_i) f(y_i | k, g_i)`, with `P(g)` the
#'   observed proportions; as in Mplus, the log likelihood includes their
#'   multinomial term and the parameter count their `G - 1` proportions, so
#'   both equal Mplus's. The levels are nested (`"full"` within
#'   `"measurement"` within `"means"` within `"none"`), and
#'   `compare_models(..., test = "lrt")` tests one against the next, the
#'   likelihood-ratio test of measurement invariance. Every table has a
#'   `known_class` column; under `"none"` the profiles are numbered separately
#'   in each known class. `"known_classes"` lists the known classes and their
#'   sizes, and [parameter_inference()] gives Wald standard errors
#'   (`known_class` is `NA` for a parameter shared by every known class).
#'
#'   `known_class` takes the structure arguments, `missing`, `categorical`,
#'   the start and convergence controls; `ordinal` and `count` only under
#'   `"none"`. Covariates, weights, `prior`, `noise`, `start`, `fixed`,
#'   `local_dependence`, `direct_effects`, centring and scaling are refused
#'   (`latents_bad_argument`), as are a column with missing values or a single
#'   value (`latents_bad_data`). `coef()`, `vcov()` and `confint()`
#'   ([known-class-coefficients]) agree with [parameter_inference()];
#'   [diagnostics()] reports classification and local independence in every
#'   known class and over all units; [label_profiles()] names the profiles
#'   except under `"none"`. [enumerate_lpa()], [three_step()], [r3step()],
#'   [bootstrap_lrt()], [sensitivity()] and the bootstrap of
#'   [parameter_inference()] refuse the fit, saying why; `plot()` draws the
#'   profile means in every known class.
#' @seealso [lca()] for categorical indicators; [multilpa()] for the two-level
#'   model; [enumerate_lpa()] to compare numbers of profiles.
#' @examples
#' fit <- lpa(srl, c("cognitive_strategies", "intrinsic_value",
#'                   "self_efficacy", "self_regulation", "test_anxiety"),
#'            n_profiles = 2, variance_model = "equal",
#'            covariance_model = "full", n_starts = 3, seed = 1)
#' fit
#' get_results(fit, "profile_probabilities")
#' plot(fit, what = "raincloud")
#'
#' # Profiles in two known classes: equal measurement, then equal means only.
#' scores <- transform(srl, half = ifelse(intrinsic_value > 6.2, "high", "low"))
#' vars <- c("cognitive_strategies", "self_efficacy", "test_anxiety")
#' same <- lpa(scores, vars, n_profiles = 2, model = "EEI",
#'             known_class = "half", n_starts = 2, seed = 1)
#' means <- lpa(scores, vars, n_profiles = 2, model = "EEI",
#'              known_class = "half", invariance = "means", n_starts = 2,
#'              seed = 1)
#' get_results(same, "profile_probabilities")
#' compare_models(same, means, test = "lrt")
#' @export
lpa <- function(data, vars, n_profiles, ..., known_class = NULL,
                invariance = c("measurement", "full", "means", "none")) {
  .latents_check_data_frame(data, substitute(data))
  .multilpa_single_level_call("lpa", "multilpa", list(...))
  if (!is.null(known_class)) {
    return(.latents_known_class_fit(
      data, vars, n_profiles, list(...), known_class,
      .latents_match_arg(invariance, c("measurement", "full", "means", "none"),
                         "invariance"), "lpa", match.call()))
  }
  .latents_known_unused(!missing(invariance))
  fit <- .multilpa_quiet_single_level(
    multilpa(data, vars, id = NULL, n_profiles = n_profiles, ...))
  # The call the caller wrote, so that `update()` refits from the caller's
  # objects rather than from this function's argument names.
  fit$call <- match.call()
  fit
}

#' Fit a latent class model that groups observations by their pattern of
#' categorical responses
#'
#' @description
#' `lca()` fits a latent class model, which describes heterogeneity in
#' categorical response patterns through a specified number of latent classes.
#' Each class is characterized by the probabilities of the response categories
#' for each indicator, which describe how response patterns differ between
#' classes.
#'
#' `lca()` estimates the class-specific response probabilities and class
#' proportions, together with posterior membership probabilities for each
#' observation. Indicators are assumed independent conditional on class
#' membership unless associations between selected indicators are explicitly
#' specified. The posterior probabilities describe uncertainty in
#' classification; an observation's assigned class is a summary of these
#' probabilities.
#'
#' The model treats observations as independent. For observations nested within
#' groups, use [multilca()]. Ordinal and count indicators can also be fitted
#' using the structured measurement models described in [multilpa()].
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the discrete indicator columns. Numeric, integer,
#'   logical, character and factor columns are accepted, and every distinct
#'   value of a column is one category. Columns named in `ordinal` or `count`
#'   (through `...`) are modelled as such; the rest are categorical.
#' @param n_classes Number of classes; a positive integer.
#' @param ... Further arguments, passed through [multilca()] to [multilpa()],
#'   which documents all of them. The ones used most often:
#'   * `missing`: `"error"` (default) stops when an indicator has a missing
#'     value; `"fiml"` keeps every row and uses the responses it has.
#'   * `ordinal`, `count`: indicators in `vars` modelled as ordered categories
#'     or as counts instead of as unordered categories.
#'   * `local_dependence`: pairs of indicators, written `"item1:item2"`,
#'     that stay associated within a class; a named list,
#'     `list("item1:item2" = 1)`, keeps a pair associated in the classes it
#'     names only. See *Local dependence in chosen classes*.
#'   * `n_starts` (default 10) and `seed`: the number of starts and the seed
#'     that makes them reproducible.
#'   * `min_probability`: the lower bound on a response probability (default
#'     `1e-10`).
#'   * `profile_covariates`: covariates that predict class membership.
#'   * `direct_effects`: covariates that act on an indicator within the
#'     classes, written `"indicator ~ covariate"`: the covariate moves the
#'     log odds of each category against the first by the same amount in
#'     every class (item bias), and `"responses"` reports the probabilities
#'     at covariate zero; `get_results(fit, "direct_effects")` has the
#'     effects. See *Direct effects on categorical indicators*.
#'
#'   `id` and `n_group_classes` are not accepted (they belong to the
#'   two-level model), and neither is `n_profiles`: the number of classes is
#'   `n_classes`.
#' @param known_class `NULL` (default), or the name of a column of `data`
#'   holding an observed grouping without missing values: a class variable
#'   whose membership is known, Mplus's `KNOWNCLASS`. See *Known classes* in
#'   [lpa()], which applies here with response probabilities in place of
#'   means and variances.
#' @param invariance With `known_class`, what is equal across the known
#'   classes: `"measurement"` (default), the response probabilities;
#'   `"full"`, the class sizes too; `"none"`, nothing (a separate latent
#'   class model in every known class).
#' @param constraints `NULL` (default), or a data frame of fixed and equal
#'   response probabilities, one row per probability: `class` (or
#'   `profile`), `indicator`, `category` (a label as in the `"responses"`
#'   table), and either `value`, the number the probability is fixed at, or
#'   `equal`, a label shared by probabilities held equal. See *Fixed and
#'   equal response probabilities*.
#' @return A fitted model of class `multilpa`, or `multilpa_covariates` when
#'   `profile_covariates` is given, or `multilpa_known_class` with
#'   `known_class`. The classes are numbered 1, 2, and so on
#'   in the `profile` column of its tables. [get_results()] returns the
#'   tables by name, among them:
#'   * `"responses"` (also `as.data.frame(fit)`): one row per class,
#'     indicator and category, with the response probability and its
#'     standard error;
#'   * `"constraints"` (with `constraints` only): one row per constrained
#'     probability, `profile`, `indicator`, `category`, `constraint`
#'     (`"fixed"` or `"equal"`), `set`, `value` and the estimate
#'     `probability`;
#'   * `"profile_probabilities"`: the proportion of each class;
#'   * `"assignments"`: the data with each row's most likely class and its
#'     posterior probabilities;
#'   * `"classification"` and `"entropy"`: how clearly the rows are
#'     classified;
#'   * `"residuals"`: bivariate residuals, which show pairs of indicators
#'     the classes do not explain;
#'   * `"information_criteria"` and `"starts"`.
#'
#'   The fit's `call` records the original `lca()` call.
#' @section Conditions:
#'   Errors: `latents_bad_argument` when `id`, `n_group_classes` or
#'   `n_profiles` is passed; `latents_bad_data` when a column is missing from
#'   `data` or an indicator has missing values under `missing = "error"`;
#'   `latents_bad_categorical` when `categorical` names a column not in
#'   `vars`. Warnings: `latents_unidentified` when the model has more free
#'   parameters than the table of response patterns has free cells,
#'   `latents_unconverged` when the reported start did not converge, and
#'   `latents_small_classes` when a class is nearly empty. [multilpa()]
#'   raises the others, and [latents-conditions] lists them all.
#' @section Fixed and equal response probabilities:
#'   `constraints` restricts chosen response probabilities, as Mplus does
#'   with `@` and equality labels on thresholds (User's Guide example 7.13)
#'   and Latent GOLD with `=` restrictions. A row with `value` fixes one
#'   probability (between `min_probability` and one minus it: a practical
#'   zero is `plogis(-15)`, Mplus's threshold of 15); rows sharing an
#'   `equal` label are equal, across items, classes or categories
#'   (`P(u = 0 | 2) = P(u = 1 | 1)` is example 7.13's `p2 = -p1`). Each
#'   class's probabilities still sum to one, so a binary item's other
#'   category follows a fixed one. Functions of parameters (Mplus's general
#'   `MODEL CONSTRAINT`, ratios, inequalities) are not offered.
#'   * Class numbers: the class a row names is the class of that number in
#'     every table. Every start begins on the constraints and fitting never
#'     renumbers classes; [align_labels()], the bootstrap and seed
#'     sensitivity swap only classes the constraints treat alike.
#'   * Estimation: the restrictions are linear in the probabilities, so the
#'     M-step is the exact maximum over an affine set: closed form for a
#'     fixed probability and for one probability equal across items or
#'     classes (the pooled proportion), Newton's method on the convex dual
#'     otherwise. The parameter count is the dimension of that set. Standard
#'     errors use the observed (or robust) information in it; a fixed or
#'     determined probability has none (`NA` in `"responses"`, named in the
#'     `fixed_by_constraints` attribute of [parameter_inference()]), equal
#'     probabilities share one.
#'   * `compare_models(constrained, free, test = "lrt")` tests the
#'     constraints; the second fit's constraints must hold in the first.
#'   * Constraints take `missing`, weights and the start controls; not
#'     `known_class`, covariates, `direct_effects`, `local_dependence`,
#'     `fixed`, `prior`, `noise`, ordinal, count or continuous indicators
#'     (`latents_bad_argument`). A table that is malformed, names an unknown
#'     class, indicator or category, fixes a value out of range, names a
#'     probability twice, has a set of one, or cannot be met by any
#'     probabilities is refused with `latents_bad_constraints`.
#'
#'   Compared with Mplus example 7.13 (log likelihood -2208.165, 5
#'   parameters), Latent GOLD 6.1 and the Mplus Demo on a nominal item
#'   (`equivalence/mplus-ug-constraints`).
#' @section Direct effects on categorical indicators:
#'   `direct_effects = "u ~ z"` makes a covariate act on an item within the
#'   classes, by the same amount in every class, so that what the covariate
#'   explains is not read as a difference between the classes (differential
#'   item functioning; Bandeen-Roche et al. 1997). For an item with
#'   categories `1..C` (binary or nominal),
#'   `log P(u = c | k, z) / P(u = 1 | k, z) = a_kc + b_c' z`: the first
#'   category is the reference, with one effect per covariate and
#'   non-reference category. Covariates are numeric and observed in every row.
#'
#'   * A binary item's effect is the slope of `glm(u ~ z, family = binomial)`
#'     and of Mplus's `u ON z` for a `CATEGORICAL` item; Mplus's threshold is
#'     `tau_k = -a_k2`, the `threshold` column of `"responses"`. For an Mplus
#'     `NOMINAL` item, measured against its last category, `u#c ON z` is
#'     `b_c - b_C`.
#'   * `"responses"` reports the probabilities at `z = 0`, as the profile
#'     means of a continuous indicator with a direct effect are at `z = 0`;
#'     posteriors, assignments, residuals and [predict()] use each row's own
#'     covariate values. `"direct_effects"` has one row per effect with a
#'     `category` column, the category whose log odds against the first the
#'     effect moves.
#'   * The effects combine with `profile_covariates` (Mplus User's Guide
#'     example 7.12), two-level fits, `missing = "fiml"` (an unobserved item
#'     contributes nothing), sampling weights, `local_dependence` between
#'     other items and continuous indicators; not with `time`, `prior`,
#'     `noise`, `fixed` or `start` (`latents_bad_argument`), and ordinal and
#'     count items take none.
#'   * Each item's M-step is a weighted multinomial logistic regression with
#'     class intercepts and common slopes, solved by Newton steps that never
#'     lower the expected log likelihood. An effect beyond 20 logits per
#'     standard deviation of its covariate, or a class logit at the
#'     covariates' means beyond 15, is at the edge of the parameter space: the
#'     fit warns (`latents_extreme_coefficients`) and Wald inference is
#'     refused (`latents_boundary_fit`). A covariate whose zero lies so far
#'     from its values that the probabilities at zero underflow (a logit
#'     beyond 700) fails every start (`latents_all_starts_failed`); centre it.
#'
#'   Bandeen-Roche, K., Miglioretti, D. L., Zeger, S. L., & Rathouz, P. J.
#'   (1997). Latent variable regression for multiple discrete outcomes.
#'   *Journal of the American Statistical Association*, 92, 1375-1386.
#' @section Local dependence in chosen classes:
#'   `local_dependence = list("u2:u3" = 1)` gives the two items a free joint
#'   distribution in class 1 and keeps them independent in the other
#'   classes: Mplus's `u2 WITH u3` under `%c#1%` (User's Guide example 7.16,
#'   `PARAMETERIZATION = RESCOVARIANCES`, the same model) and Latent GOLD's
#'   association restricted to chosen clusters. Each value lists the classes
#'   in which its pair is dependent (`1:2`, every class of two, is
#'   `"u2:u3"` exactly; an empty `integer()`, no class, is the model without
#'   the dependence). Several pairs are named in one list.
#'
#'   * The class numbers are the fit's own: the restriction is part of the
#'     model, so the class in which the pair is free is class 1 of every
#'     start and of the reported fit (`profile_1` in the tables). Which
#'     group of respondents it describes is whatever the maximum finds; a
#'     different choice of class is a different model, compared on its log
#'     likelihood. [align_labels()] renumbers the restriction with the classes.
#'   * In the other classes the pair's probabilities in `"responses"` are the
#'     products of its two items' probabilities, and the `ratio` column of
#'     `get_results(fit, "local_dependence")` is 1 there. Each such class
#'     has `(C1 - 1)(C2 - 1)` parameters fewer, `C1` and `C2` the items'
#'     categories.
#'   * Wald inference charts the pair log-linearly: its coordinates on the
#'     unconstrained scale are the items' logits against their last
#'     categories (`response_logit`) and the log odds ratios
#'     (`response_association`), held at zero where the items are
#'     independent; Mplus's WITH estimate is that log odds ratio.
#'     The bootstrap of [parameter_inference()], [bootstrap_lrt()] and seed
#'     sensitivity refuse such a fit (`latents_unsupported_inference`).
#'   * Only categorical pairs; not combined with membership covariates or
#'     `fixed`. A class beyond `n_classes`, a value that is not distinct
#'     whole numbers, or a continuous pair raises `latents_bad_argument`.
#' @seealso [lpa()] for continuous indicators; [multilca()] for the
#'   two-level model; [enumerate_lca()] to compare numbers of classes.
#' @examples
#' fit <- lca(student_esm, c("time_with_friends", "on_social_media",
#'                           "tv_video_games", "sports"),
#'            n_classes = 2, n_starts = 3, seed = 1)
#' fit
#' get_results(fit, "profile_probabilities")
#' plot(fit, what = "heatmap")
#'
#' # The same classes early and late in the study, with sizes that may differ.
#' timing <- transform(student_esm, period = ifelse(day <= 3, "early", "late"))
#' periods <- lca(timing, c("time_with_friends", "on_social_media",
#'                          "tv_video_games", "sports"),
#'                n_classes = 2, known_class = "period", n_starts = 2, seed = 1)
#' get_results(periods, "profile_probabilities")
#'
#' # Two items associated in class 1 only, independent in class 2.
#' paired <- lca(student_esm, c("time_with_friends", "on_social_media",
#'                              "tv_video_games", "sports"), n_classes = 2,
#'               local_dependence = list("on_social_media:tv_video_games" = 1),
#'               n_starts = 2, seed = 1)
#' get_results(paired, "local_dependence")
#'
#' # Class 1 never uses social media (a practical zero), and time with friends
#' # is as likely in both classes; tested against the free model.
#' rules <- data.frame(class = c(1, 1, 2),
#'                     indicator = c("on_social_media", "time_with_friends",
#'                                   "time_with_friends"),
#'                     category = "yes", value = c(plogis(-15), NA, NA),
#'                     equal = c(NA, "friends", "friends"))
#' constrained <- lca(student_esm, c("time_with_friends", "on_social_media",
#'                                   "tv_video_games", "sports"),
#'                    n_classes = 2, constraints = rules, n_starts = 3, seed = 1)
#' get_results(constrained, "constraints")
#' compare_models(constrained, fit, test = "lrt")
#' @export
lca <- function(data, vars, n_classes, ..., known_class = NULL,
                invariance = c("measurement", "full", "none"), constraints = NULL) {
  .latents_check_data_frame(data, substitute(data))
  .multilpa_single_level_call("lca", "multilca", list(...))
  if ("n_profiles" %in% names(list(...))) {
    stop(errorCondition(
      "`lca()` takes the number of classes as `n_classes`, not `n_profiles`.",
      class = "latents_bad_argument", call = NULL))
  }
  if (!is.null(known_class)) {
    .latents_check_constraint_conflicts(c("known classes" = !is.null(constraints)))
    return(.latents_known_class_fit(
      data, vars, n_classes, list(...), known_class,
      .latents_match_arg(invariance, c("measurement", "full", "none"), "invariance"),
      "lca", match.call()))
  }
  .latents_known_unused(!missing(invariance))
  # Passed on only when given, so a fit without constraints is the call it
  # always was.
  fit <- .multilpa_quiet_single_level(if (is.null(constraints)) {
    multilca(data, vars, id = NULL, n_profiles = n_classes, ...)
  } else {
    multilca(data, vars, id = NULL, n_profiles = n_classes, ...,
             constraints = constraints)
  })
  fit$call <- match.call()
  fit
}

#' Fit latent profile models with different numbers of profiles and covariance
#' structures, and compare them
#'
#' @description
#' `enumerate_lpa()` fits latent profile models with different numbers of
#' profiles and specified covariance structures. It brings together evidence
#' about fit, classification, and estimation stability to support selection
#' of the number of profiles and their covariance specification. Each fitted
#' candidate remains available for detailed examination.
#'
#' @details
#' This is the single-level interface to [enumerate_classes()].
#' For observations nested in groups, use [enumerate_classes()] with the
#' grouping column as `id`, which also varies the number of group classes.
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the indicator columns.
#' @param n_profiles Numbers of profiles to compare, specified as positive
#'   integers. Default `1:4`.
#' @param model The covariance structures to fit at every number of
#'   profiles; each structure with each number of profiles is one candidate.
#'   * `"basic"` (default): four structures. `"EEI"`: the profiles share
#'     their variances and the indicators are uncorrelated within a profile.
#'     `"VVI"`: each profile has its own variances, still uncorrelated.
#'     `"EEE"`: the profiles share one covariance matrix. `"VVV"`: each
#'     profile has its own covariance matrix.
#'   * `"all"`: all fourteen structures of mclust.
#'   * One or more of the codes `"EII"`, `"VII"`, `"EEI"`, `"VEI"`, `"EVI"`,
#'     `"VVI"`, `"EEE"`, `"VEE"`, `"EVE"`, `"VVE"`, `"EEV"`, `"VEV"`,
#'     `"EVV"`, `"VVV"`: those structures only. [multilpa()] explains the
#'     three letters.
#'   * `NULL`: no structures are crossed, and every candidate has the
#'     structure [multilpa()] fits by default (`"VVI"`).
#'
#'   Giving `variance_model`, `covariance_model`, `volume`, `shape` or
#'   `orientation` in `...` sets one structure for every candidate; `model`
#'   must then be left out.
#' @param ... Further arguments for [multilpa()], used for every candidate,
#'   such as `missing` (`"error"` or `"fiml"`), `n_starts`, `seed`,
#'   `boundary` (`"allow"` or `"exclude"`) and `categorical`. `id` and
#'   `n_group_classes` are not accepted.
#' @return An object of class `multilpa_enumeration`, as [enumerate_classes()]
#'   returns. [get_candidates()] (also [as.data.frame()]) gives one row per
#'   candidate with its log likelihood, information criteria, entropy,
#'   convergence and replication; [get_best()] and [summary()] the candidate
#'   with the lowest value of each criterion; [plot()] the criteria against
#'   the number of profiles; and [get_candidate()] one fitted candidate, a
#'   `multilpa` fit. A candidate that could not be fitted keeps its row,
#'   with `NA` values.
#' @section Conditions:
#'   `latents_bad_argument` when `id`, `n_group_classes` or `known_class`
#'   is passed, when `model` names an unknown structure, and when `model` is given together
#'   with `variance_model`, `covariance_model`, `volume`, `shape` or
#'   `orientation`. A `latents_single_start` message names the candidates
#'   whose best log likelihood was reached from one start only.
#' @seealso [lpa()] to fit one model; [enumerate_lca()] for categorical
#'   indicators; [bootstrap_lrt()] to test one number of profiles against
#'   another.
#' @examples
#' models <- enumerate_lpa(srl, c("cognitive_strategies", "intrinsic_value",
#'                                "self_efficacy", "self_regulation",
#'                                "test_anxiety"),
#'                         n_profiles = 1:3, n_starts = 2, seed = 1)
#' summary(models)
#' plot(models)
#' @export
enumerate_lpa <- function(data, vars, n_profiles = 1:4, model = "basic", ...) {
  .multilpa_single_level_call("enumerate_lpa", "enumerate_classes", list(...))
  # Preserve omission: the default gives way to legacy covariance switches
  # and to all-categorical data, whereas an explicit model does not.
  data_expression <- substitute(data)
  .latents_check_data_frame(data, data_expression)
  if (missing(model)) {
    return(.latents_candidate_data(.multilpa_quiet_single_level(
      enumerate_classes(data, vars, id = NULL, n_profiles = n_profiles, ...)),
      data_expression))
  }
  .latents_candidate_data(.multilpa_quiet_single_level(
    enumerate_classes(data, vars, id = NULL, n_profiles = n_profiles,
                      model = model, ...)), data_expression)
}

#' Fit latent class models with different numbers of classes, and compare them
#'
#' @description
#' `enumerate_lca()` fits latent class models with different numbers of classes
#' to examine heterogeneity in categorical response patterns. It brings
#' together evidence about fit, classification, and estimation stability to
#' support selection of the number of classes. Each fitted candidate remains
#' available for examination of its class-specific response probabilities and
#' class proportions.
#'
#' @details
#' This is the single-level interface to [enumerate_classes()] for categorical
#' indicators. Every indicator is categorical unless named in `ordinal` or
#' `count`, as in [lca()].
#'
#' For observations nested in groups, use [enumerate_classes()] with the
#' grouping column as `id` and the indicators as `categorical`.
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the categorical indicator columns.
#' @param n_classes Numbers of classes to compare, specified as positive
#'   integers. Default `1:4`.
#' @param ... Further arguments for [multilca()], used for every candidate,
#'   such as `missing` (`"error"` or `"fiml"`), `n_starts`, `seed` and
#'   `min_probability`. `id` and `n_group_classes` are not accepted, and
#'   neither is `model`: a latent class model has no covariance structure.
#'   Every indicator is categorical unless named in `ordinal` or `count`.
#'   `categorical` is accepted but has no further effect; its names must be
#'   in `vars`.
#' @return An object of class `multilpa_enumeration`, as [enumerate_classes()]
#'   returns. [get_candidates()] (also [as.data.frame()]) gives one row per
#'   candidate with its log likelihood, information criteria, entropy,
#'   convergence and replication; [get_best()] and [summary()] the candidate
#'   with the lowest value of each criterion; [plot()] the criteria against
#'   the number of classes; and [get_candidate()] one fitted candidate. The
#'   number of classes is in the `n_profiles` column of the candidates table,
#'   and [get_candidate()] selects it through its `n_profiles` argument. A
#'   candidate that could not be fitted keeps its row, with `NA` values.
#' @section Conditions:
#'   `latents_bad_argument` when `id`, `n_group_classes` or `known_class`
#'   is passed, or when `model` is passed (no indicator is continuous); `latents_bad_categorical`
#'   when `categorical` names a column not in `vars`. A candidate with more
#'   free parameters than the table of response patterns has free cells
#'   warns with class `latents_unidentified`. A `latents_single_start`
#'   message names the candidates whose best log likelihood was reached from
#'   one start only.
#' @seealso [lca()] to fit one model; [enumerate_lpa()] for continuous
#'   indicators.
#' @examples
#' models <- enumerate_lca(student_esm, c("time_with_friends",
#'                                        "on_social_media", "tv_video_games",
#'                                        "sports"),
#'                         n_classes = 1:3, n_starts = 2, seed = 1)
#' summary(models)
#' @export
enumerate_lca <- function(data, vars, n_classes = 1:4, ...) {
  .latents_check_data_frame(data, substitute(data))
  extra <- list(...)
  .multilpa_single_level_call("enumerate_lca", "enumerate_classes", extra)
  # As in multilca(), a `categorical` adds to the set; every indicator stays
  # categorical.
  categorical <- .latents_lca_categorical(vars, extra)
  extra$categorical <- NULL
  .latents_candidate_data(.multilpa_quiet_single_level(
    do.call(enumerate_classes, c(list(data = data, vars = vars, id = NULL,
                                      n_profiles = n_classes,
                                      categorical = categorical), extra))),
    substitute(data))
}

#' Refuse the two-level arguments in a single-level verb
#' @param verb,two_level The verb's name and the two-level verb to point to.
#' @param extra `list(...)` as the verb received it.
#' @return `NULL`, invisibly.
#' @noRd
.multilpa_single_level_call <- function(verb, two_level, extra) {
  # `lpa()` and `lca()` take `known_class` as their own argument, so it reaches
  # `...` only from the enumeration verbs, which do not fit it.
  known <- intersect(c("known_class", "invariance"), names(extra))
  if (length(known) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`%s()` does not fit known classes (%s). Fit each number of classes",
      "with lpa() or lca() and `known_class`, and compare the fits with",
      "compare_models()."), verb, paste(sprintf("`%s`", known), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  refused <- intersect(c("id", "n_group_classes"), names(extra))
  if (length(refused) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`%s()` fits a single-level model, which has no %s. For observations",
      "nested in groups use `%s()` with the grouping column as `id`."),
      verb, paste(sprintf("`%s`", refused), collapse = " or "), two_level),
      class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' Evaluate a single-level fit without its single-level notice
#'
#' The notice tells a caller of `multilpa(id = NULL)` that the model has one
#' level. A caller of `lpa()` or `lca()` asked for exactly that by name.
#' @param expr The fitting call.
#' @return Its value.
#' @noRd
.multilpa_quiet_single_level <- function(expr) {
  withCallingHandlers(expr, latents_single_level = function(notice) {
    invokeRestart("muffleMessage")
  })
}
