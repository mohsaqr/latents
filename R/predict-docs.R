#' Predict class membership or outcomes from a fitted model, and simulate data
#' from it
#'
#' @description
#' `predict()` applies a fitted model to the original sample or new
#' observations to obtain class membership probabilities or predicted outcomes.
#'
#' For latent profile and class models, it estimates each observation's
#' probability of belonging to each class, given its observed indicators, and
#' identifies the most probable class. These probabilities express uncertainty
#' in classification; the assigned class provides a discrete summary of that
#' uncertainty.
#'
#' For mixture regression models, it predicts outcomes from the relationships
#' estimated within each class, either separately by class or averaged over
#' class membership probabilities. Growth mixture models also provide
#' individual trajectories informed by the person's observed outcomes.
#'
#' `simulate()` generates replicate outcomes under a fitted mixture regression
#' or growth mixture model, preserving the original predictors and grouping
#' structure. The simulations reflect the model's assumed variation in class
#' membership and outcomes while holding the estimated parameters fixed.
#'
#' @details
#' For [multilpa()] and
#' [multilca()] models, it evaluates the E-step
#' at the estimated parameters using the fitted categorical levels, centering,
#' and missing-data rules. Applying it to the estimation data reproduces the
#' fitted posterior probabilities for classified observations. In a two-level
#' model, groups in `newdata` are treated as new groups and classified using
#' their supplied observations.
#' With membership covariates, a row's prior class probabilities are those
#' its covariates in `newdata` give under the fitted membership regression.
#' For a latent transition model, each row of `newdata` is one occasion of a
#' unit (`id` and `time` as in the fit), and the probabilities are the
#' filtered ones of [get_filtered()]: of each profile given the unit's rows
#' up to and including that occasion.
#' With the default `drop_empty = TRUE`, rows with every indicator missing
#' retain their position but have `NA` for the predicted profile and its
#' probabilities. A group is unclassified only when none of its rows has an
#' observed indicator. Fitted rows with zero sampling weight keep their
#' predicted profile and probabilities under either setting of `drop_empty`,
#' as in `get_results(x, "assignments")`. New-data prediction does not apply
#' sampling weights. These exclusions apply to classification output;
#' density predictions retain each row's evaluated log density.
#' For a model with a noise component, prediction supports complete rows and,
#' under `missing = "fiml"`, rows with every indicator missing. Partially
#' observed rows are unsupported because the fitted noise hypervolume does
#' not specify their marginal density. An entirely missing row has log
#' density zero, including under the noise component.
#'
#' For growth mixtures (`mixture_regression(random = )`),
#' individuals and clusters in `newdata` are treated as new units. Class mean
#' trajectories require only predictors; posterior class probabilities,
#' individual trajectories, and empirical Bayes random effects also require
#' observed outcomes.
#'
#' `simulate()` draws new outcomes on the fitted design of a mixture
#' regression or growth mixture: class memberships from the fitted mixing
#' model (group classes first in a two-level model), random effects from
#' each class's covariance, then outcomes from each row's class regression.
#' A regression with known classes (`known_class`) keeps each person's
#' known class and draws from that known class's mixture. A two-part growth
#' mixture draws, for every fitted row, whether there is any amount and the
#' amount, with the random effects of the two parts drawn jointly; under
#' `positive = "normal"` a draw with an amount that is not positive is
#' refused (`latents_unsupported_simulation`). A regression with several
#' outcomes draws every outcome in the unit's class, the Gaussian outcomes
#' with random effects or a residual covariance jointly within the unit.
#'
#' A survival mixture describes the time to the event and not the
#' censoring. Its draws take the censoring times of the conditional
#' bootstrap for censored data (Davison and Hinkley, 1997, Algorithm 3.1): a
#' row whose fitted time is censored keeps that time as its censoring time,
#' and a row with an event has a censoring time drawn from the product-limit
#' estimate of the censoring distribution, given that it is later than the
#' row's time (mass beyond the last censored time is placed at the largest
#' fitted time). The drawn time is the earlier of the event's and the
#' censoring time. A Cox mixture draws its event times from the fitted step
#' function of the baseline hazard, so they are fitted event times; a draw
#' beyond the last of them is censored. A piecewise exponential mixture
#' draws its event times by inverting the fitted piecewise-linear cumulative
#' baseline hazard. A discrete-time survival mixture draws, period by
#' period, whether the event happens, at the class's hazard of the period;
#' without an event in the fitted periods the draw is censored. These
#' methods return the draws stacked: `sim`, `row` (the row of the data),
#' `time`, `status` and `true_class`.
#'
#' A joint model of a trajectory and a time to an event draws each person's
#' class, the repeated outcome on the person's fitted rows from the class's
#' mixed model, and the time from the class's survival regression, censored
#' as above; it returns `sim`, `row`, the repeated outcome under its name,
#' the person's `time` and `status`, and `true_class`. The model conditions
#' on the measurement times and has no rule by which measurement stops at
#' the event, so the rows of a draw are the fitted rows whatever the drawn
#' time. A mixture with a class variable per outcome (`n_classes` with
#' several numbers) draws each person's pair of classes from the fitted
#' table of the pairs and returns the class of each process,
#' `true_<outcome>_class`. A mixture with random effects of the clusters
#' (`random_membership`, or `random` with rows classified within the units)
#' draws each cluster's effects from the standard normal distribution, the
#' classes given them, and the outcomes with the cluster's intercept.
#'
#' @param object A fitted model with a prediction method:
#'   * a profile or class model from [lpa()], [lca()], [multilpa()] or
#'     [multilca()], with or without membership covariates;
#'   * a latent transition model from [lta()];
#'   * a mixture regression from [mixture_regression()];
#'   * a growth mixture (`mixture_regression(random = )`).
#'
#'   An [lta()] fit with covariates, occasion-specific transitions or
#'   measurement, or known classes raises
#'   `latents_unsupported_prediction`; the additive, dispersion and
#'   cross-level families of [multilpa()] have no `predict()` method.
#'   `simulate()` takes a mixture regression (with one outcome or several,
#'   with known classes, of survival times, a joint model with a time to an
#'   event, or with random effects of the clusters) or a growth mixture (a
#'   two-part one included); the profile, class and transition models are
#'   drawn by their own method, [simulate.multilpa()].
#' @param newdata `NULL` (default) for the fitted rows, or a data frame with
#'   the indicator or predictor columns (and `id` and membership covariates
#'   where the model uses them).
#' @param type What to predict. The first value listed for each kind of
#'   model is its default.
#'
#'   For a profile or class model:
#'   * `"class"` (default): each row's most probable profile and its
#'     posterior probability, and in a two-level model the group's most
#'     probable group class and its posterior probability;
#'   * `"posterior"`: the same, plus the posterior probability of every
#'     profile;
#'   * `"density"`: each row's log density under the fitted model, marginal
#'     over profiles and group classes, for scoring or a held-out
#'     likelihood.
#'   * `"known_class"`, for a fit with known classes ([lpa()] or [lca()]
#'     with `known_class`): each row's most probable known class given its
#'     indicators alone, and the probability of every known class, the known
#'     class's fitted proportion times the density of the indicators in it.
#'     The known-class column is not read, so rows whose class is unknown
#'     are classified: a discriminant analysis by a mixture within each
#'     class (under `invariance = "none"`, the model of `mclust::MclustDA()`).
#'
#'   For a mixture regression:
#'   * `"response"` (default): the mean outcome averaged over the classes
#'     with their prior probabilities (expected successes for a binomial
#'     count response);
#'   * `"class_response"`: the mean outcome under each class, one row per
#'     observation and class;
#'   * `"posterior"`: each row's class probabilities given its outcome,
#'     which `newdata` must contain, and the most probable class;
#'   * `"probabilities"`: the probability of each outcome category under
#'     each class; ordinal family only.
#'
#'   For a growth mixture:
#'   * `"response"` (default): the class mean trajectories averaged with
#'     each person's prior class probabilities;
#'   * `"class_response"`: each class's mean trajectory, with random effects
#'     set to zero, one row per observation and class;
#'   * `"posterior"`: each person's class probabilities given the observed
#'     outcomes, one row per person;
#'   * `"class_conditional"`: one row per observation and class: the class
#'     trajectory plus the person's random effects predicted under that
#'     class, E(b | y, class);
#'   * `"conditional"`: the `"class_conditional"` trajectories averaged with
#'     the posterior class probabilities, one row per observation;
#'   * `"random_effects"`: the predicted random effects, one row per person
#'     and class with its posterior probability; their posterior-weighted
#'     mean is `lcmm::predictRE()`.
#'
#'   The last four use the outcomes, which `newdata` must then contain.
#' @param trials For binomial mixture-regression predictions, the number of
#'   trials: one non-negative whole number, a vector with one value per row,
#'   or a column name in the prediction data. `NULL` uses the fitted trials
#'   when `newdata = NULL`, or infers them from the response columns when
#'   present. A count response otherwise requires `trials`; a Bernoulli fit
#'   defaults to one trial. For `type = "posterior"`, any explicit value must
#'   agree with the observed response. Predictions remain on the expected
#'   success-count scale; `trials = 1` requests probabilities for each trial.
#' @param nsim Number of simulated outcome vectors (default 1).
#' @param seed `NULL` (default) uses and advances the caller's random
#'   stream. An integer makes the simulation reproducible and restores the
#'   caller's `.Random.seed`.
#'   R does not store the cached Box-Muller normal draw in `.Random.seed`, so
#'   the next normal draw is not preserved when that generator has a cached draw.
#' @param ... Unused. A profile, class or growth mixture `predict()` warns
#'   with `latents_unused_argument` for an argument it does not take.
#' @return A base `data.frame`. Its rows and columns depend on the model and
#'   `type`; `row` is the row's position in `newdata` (or in the fitted
#'   data).
#'
#'   Profile or class model, one row per row of the data:
#'   * `"class"`: `row`, the group identifier (two-level models), `profile`
#'     (the most probable profile; 0 for the noise component), `posterior`
#'     (its probability) and, with more than one group class, `group_class`
#'     and `group_posterior`;
#'   * `"posterior"`: the same, plus `probability_profile_1`,
#'     `probability_profile_2` and so on (a latent transition model has
#'     these two types, with the `id` and `time` columns after `row`);
#'   * `"density"`: `row` and `log_density`.
#'   * `"known_class"`: `row`, `known_class` (the most probable known
#'     class), `posterior` (its probability) and one
#'     `probability_<known class>` column per known class.
#'
#'   Mixture regression:
#'   * `"response"`: `row` and `fitted`, one row per observation;
#'   * `"class_response"`: `row`, `class`, `prior` (the class's prior
#'     probability for the row) and `fitted`, one row per observation and
#'     class;
#'   * `"posterior"`: `row`, the `id` column (when classes are assigned to
#'     groups), `class` (the most probable class), `posterior` (its
#'     probability) and `probability_class_1`, `probability_class_2` and so
#'     on, one row per observation;
#'   * `"probabilities"`: `row`, `class`, `category` and `probability`, one
#'     row per observation, class and category.
#'
#'   Growth mixture:
#'   * `"response"` and `"conditional"`: `row` and `fitted`, one row per
#'     observation;
#'   * `"class_response"`: `row`, `class`, `prior` and `fitted`, one row per
#'     observation and class;
#'   * `"class_conditional"`: `row`, `class`, `posterior` (the person's
#'     posterior probability of the class) and `fitted`, one row per
#'     observation and class;
#'   * `"posterior"`: the `id` column, `class` (the most probable class),
#'     `probability` (its probability) and `posterior_class_1`,
#'     `posterior_class_2` and so on, one row per person;
#'   * `"random_effects"`: the `id` column, `class`, `posterior` and one
#'     column per random effect, one row per person and class.
#'
#'   `simulate()` returns one row per fitted row and one column per
#'   simulation, `sim_1`, `sim_2`, ... A survival mixture and a regression
#'   with several outcomes return the simulations stacked instead, one row
#'   per fitted row of each: `sim` (the simulation), `row` (the row of the
#'   data), the drawn `time` and `status` (1 an event, 0 a censored time) or
#'   one column per outcome (`NA` where the row has no observation of the
#'   outcome), and `true_class`, the class the row was drawn from.
#' @references Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap methods
#'   and their application*. Cambridge University Press.
#'
#'   Hastie, T., & Tibshirani, R. (1996). Discriminant analysis by Gaussian
#'   mixtures. *Journal of the Royal Statistical Society B, 58*, 155-176.
#' @section Conditions: `latents_bad_data` when `newdata` lacks an indicator
#'   or the `id` column, contains a category absent from the estimation data,
#'   contains unsupported missing values, or does not allow evaluation of the
#'   regression design.
#'   Binomial count predictions without trial counts also raise
#'   `latents_bad_data`; `latents_bad_argument` for `"probabilities"`
#'   outside the ordinal family; `latents_unsupported_prediction` for
#'   `predict()` on a latent transition fit with covariates,
#'   occasion-specific transitions or measurement, or known classes.
#'   `latents_unsupported_noise` for partially observed prediction rows in a
#'   model with a noise component. A profile or class model's `predict()`
#'   raises `latents_bad_argument` for a `type` it does not offer and warns
#'   with `latents_unused_argument` for arguments it ignores, such as `data =`
#'   in place of `newdata =`.
#'   A growth mixture prediction raises `latents_bad_data` when `newdata`
#'   lacks `id`, the cluster column or (for the outcome-based types) the
#'   outcome, and warns with `latents_unused_argument` for arguments it
#'   ignores.
#' @examples
#' # Classify new observations with a fitted profile model.
#' profiles <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'                 n_starts = 2, seed = 1)
#' predict(profiles, data.frame(eruptions = c(2, 4.5), waiting = c(55, 80)),
#'         type = "posterior")
#'
#' # The mean outcome under each class of a mixture regression.
#' fit <- mixture_regression(score ~ hours, data = study_hours, n_classes = 2,
#'                           n_starts = 2, seed = 1)
#' predict(fit, data.frame(hours = c(2, 10)), type = "class_response")
#' head(simulate(fit, nsim = 2, seed = 1))
#'
#' # Predict an individual trajectory conditional on observed scores.
#' growth <- mixture_regression(score ~ wave, data = subset(growth_scores, student <= 60),
#'                              n_classes = 2, id = "student", class_level = "group",
#'                              random = ~ 1, n_starts = 1, seed = 1)
#' predict(growth, subset(growth_scores, student == 61), type = "conditional")
#' @name latents-predict
NULL
