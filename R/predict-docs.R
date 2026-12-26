#' Predict class membership or outcomes from a fitted model, and simulate data from it
#'
#' @description
#' `predict()` applies a fitted model to the original sample or to new
#' observations. It returns class membership probabilities, predicted outcomes,
#' or log densities for scoring.
#'
#' For latent profile and class models, `predict()` estimates each
#' observation's probability of belonging to each class given its indicators.
#' It also identifies the most probable class. These probabilities show
#' classification uncertainty, and the assigned class summarizes that
#' uncertainty in one label.
#'
#' For mixture regression models, `predict()` computes outcomes from the
#' class-specific relationships, either per class or averaged over class
#' membership probabilities. Growth mixture models also return individual
#' trajectories informed by the person's observed outcomes.
#'
#' `simulate()` draws replicate outcomes from a fitted mixture regression or
#' growth mixture model while keeping the original predictors and grouping
#' structure. The draws reflect assumed variation in class membership and
#' outcomes with estimated parameters held fixed.
#'
#' @details
#' ## Classification and density predictions
#'
#' For [multilpa()] and [multilca()] models, `predict()` evaluates the E-step
#' at the estimated parameters using the fitted categorical levels, centering,
#' and missing-data rules. Running it on the training data reproduces the
#' fitted posterior probabilities for classified rows. In a two-level model,
#' groups in `newdata` are treated as new groups and classified from their
#' supplied rows. When membership covariates are present, prior class
#' probabilities come from those covariates in `newdata` under the fitted
#' membership regression.
#'
#' For a latent transition model, each row of `newdata` is one occasion of a
#' unit (`id` and `time` as in the fit). The returned probabilities are
#' filtered probabilities from [get_filtered()]: each profile given the unit's
#' rows up to and including that occasion. A row with all indicators missing
#' also has filtered probabilities, from the unit's earlier rows.
#'
#' In a profile or class model with `drop_empty = TRUE` (the default), rows
#' with all indicators missing stay in place with `NA` for the predicted
#' profile and probabilities. A group stays unclassified only when none of its
#' rows has an observed indicator. Fitted rows with zero sampling weight keep
#' their predicted profile and probabilities under either `drop_empty` setting,
#' matching `get_results(x, "assignments")`. New-data prediction does not apply
#' sampling weights.
#'
#' These exclusions apply to classification outputs, whereas density
#' predictions keep each row's evaluated log density. For models with a noise
#' component, prediction supports complete rows and, under `missing = "fiml"`,
#' rows with all indicators missing. Partially observed rows are not supported
#' because the noise hypervolume does not define their marginal density. A
#' completely missing row has log density `0`, including under a noise
#' component.
#'
#' ## Growth mixtures
#'
#' For growth mixtures (`mixture_regression(random = )`), individuals and
#' clusters in `newdata` are treated as new units, so `newdata` needs the `id`
#' column and any cluster column. Class mean trajectories need only predictors.
#' Posterior class probabilities, individual trajectories, and empirical Bayes
#' random effects also need observed outcomes.
#'
#' ## Simulation mechanics
#'
#' `simulate()` draws new outcomes on the fitted design of a mixture regression
#' or growth mixture. It draws class memberships from the fitted mixing model
#' (group classes first in a two-level model), random effects from each class's
#' covariance, and then outcomes from each row's class regression. A regression
#' with `known_class` keeps each person's known class and draws from that
#' class's mixture. A two-part growth mixture draws occurrence and amount for
#' every fitted row with joint random effects across both parts; under
#' `positive = "normal"`, a simulation with an amount that is not positive is
#' refused. A multi-outcome regression draws every outcome in the unit's class,
#' with Gaussian outcomes drawn jointly within the unit when random effects or
#' a residual covariance are present.
#'
#' Survival mixtures model event time rather than censoring and use conditional
#' bootstrap censoring times (Davison and Hinkley, 1997, Algorithm 3.1). A
#' censored fitted row keeps its time as the censoring time; an event row draws
#' a censoring time from the product-limit censoring distribution conditional
#' on being later than the row's time (mass past the last censored time sits at
#' the largest fitted time). The simulated time is the earlier of event and
#' censoring times. Cox mixtures draw from the fitted step function of the
#' baseline hazard, so the drawn times are fitted event times (a draw past the
#' last of them is censored), piecewise exponential mixtures invert the
#' piecewise-linear cumulative baseline hazard, and discrete-time mixtures
#' draw, period by period, whether the event happens at the class's hazard of
#' the period (censoring if no event occurs in the fitted periods). Stacked
#' outputs contain `sim`, `row`, `time`, `status`, and `true_class`.
#'
#' Joint trajectory and event-time models draw each person's class, repeated
#' outcomes on the fitted rows from the class mixed model, and survival time
#' from the class survival regression, censored as above. They return `sim`,
#' `row`, the outcome column, `time`, `status`, and `true_class`. The model
#' conditions on the measurement times and has no rule by which measurement
#' stops at the event, so all fitted rows are kept whatever the drawn time.
#' Models with per-outcome class variables (`n_classes` with multiple values)
#' draw class pairs from the fitted table and return `true_<outcome>_class`.
#' Models with cluster random effects (`random_membership`, or `random` with
#' rows classified within units) draw standard normal cluster effects, classes
#' given those effects, and outcomes with the cluster intercept.
#'
#' @param object A fitted model with a prediction or simulation method.
#'   Supported inputs include profile or class models from [lpa()], [lca()],
#'   [multilpa()], or [multilca()] (with or without membership covariates),
#'   latent transition models from [lta()], mixture regressions from
#'   [mixture_regression()], and growth mixtures from
#'   `mixture_regression(random = )`. Latent transition fits with covariates, a
#'   stayer class, occasion-specific or second-order transitions,
#'   occasion-specific measurement, ordinal or count indicators, or known classes
#'   are not supported for prediction, and additive, dispersion, or cross-level
#'   [multilpa()] families have no `predict()` method. `simulate()` accepts
#'   mixture regressions (single or multiple outcomes, known classes, survival
#'   times, joint event-time models, or cluster random effects) and growth
#'   mixtures (including two-part models), while profile, class, and transition
#'   models use their own simulation method (see [simulate.multilpa()]). A
#'   mixture regression with `known_class` has a `simulate()` but no `predict()`
#'   method.
#' @param newdata `NULL` (default) uses the fitted rows. Supply a data frame
#'   with the indicator or predictor columns (plus `id` and membership covariates
#'   where the model uses them) to predict on new observations. A categorical
#'   indicator may hold only categories of the estimation data, and missing
#'   indicators are accepted only when the model was fitted with
#'   `missing = "fiml"`.
#' @param type What `predict()` returns; the first listed value is the default
#'   for each model family.
#'   * Profile or class models:
#'     * `"class"` (default): each row's most probable profile and its posterior
#'       probability, plus the group's most probable group class and posterior
#'       probability in a two-level model.
#'     * `"posterior"`: everything in `"class"`, plus the posterior probability
#'       for every profile.
#'     * `"density"`: each row's log density marginal over profiles and group
#'       classes, useful for scoring or held-out likelihoods. It is not available
#'       for a model with membership covariates or a latent transition model.
#'     * `"known_class"`: for [lpa()] or [lca()] fits with `known_class`, each
#'       row's most probable known class from indicators alone and the
#'       probability of every known class (fitted proportion times indicator
#'       density). The known-class column is ignored so rows with unknown class
#'       are classified as discriminant analysis by a mixture within each class
#'       (under `invariance = "none"`, the model of `mclust::MclustDA()`).
#'   * Mixture regression:
#'     * `"response"` (default): the outcome averaged over classes with prior
#'       probabilities (expected successes for binomial counts; for nominal
#'       outcomes, category probabilities under the class mixture).
#'     * `"class_response"`: the outcome under each class, one row per
#'       observation and class (for nominal outcomes, category probabilities
#'       under each class).
#'     * `"posterior"`: each row's class probabilities given its outcome (which
#'       `newdata` must include) and the most probable class.
#'     * `"probabilities"`: category probabilities under each class for ordinal
#'       or nominal outcomes.
#'   * Growth mixture:
#'     * `"response"` (default): class mean trajectories averaged with each
#'       person's prior class probabilities.
#'     * `"class_response"`: each class's mean trajectory with random effects set
#'       to zero, one row per observation and class.
#'     * `"posterior"`: each person's class probabilities given observed
#'       outcomes, one row per person.
#'     * `"class_conditional"`: class trajectory plus random effects predicted
#'       under that class, `E(b | y, class)`, one row per observation and class.
#'     * `"conditional"`: `"class_conditional"` trajectories averaged with
#'       posterior class probabilities, one row per observation.
#'     * `"random_effects"`: predicted random effects per person and class with
#'       posterior probability; their posterior-weighted mean matches
#'       `lcmm::predictRE()`. The last four types require observed outcomes in
#'       `newdata`.
#' @param ... Unused. `predict()` for a profile, class, transition, or growth
#'   mixture model warns when given arguments it does not take.
#' @param trials Number of trials for binomial mixture-regression predictions,
#'   given as one non-negative whole number, a vector per row, or a column name
#'   in the prediction data. It is accepted for binomial outcomes only. `NULL`
#'   reuses fitted trials when `newdata = NULL` or infers them from response
#'   columns when present; otherwise count responses require `trials`, and
#'   Bernoulli fits default to one trial. For `type = "posterior"`, any explicit
#'   value must match the observed response, and predictions stay on the expected
#'   success-count scale (`trials = 1` gives per-trial probabilities).
#' @param nsim Number of simulated outcome vectors to generate; the default is
#'   `1`. Increasing it adds more replicate columns or stacked simulation blocks.
#' @param seed `NULL` (default) uses and advances the caller's random stream.
#'   An integer makes simulation reproducible and restores `.Random.seed`, though
#'   R does not store cached Box-Muller normal draws in `.Random.seed`, so the
#'   next normal draw can differ when that generator has a cached draw.
#' @return
#' A base `data.frame` whose rows and columns depend on the model and `type`;
#' `row` gives each row's position in `newdata` or in the fitted data.
#'
#' * Profile or class models (one row per row of data):
#'   * `"class"`: `row`, group identifier (two-level models), `profile` (`0`
#'     for noise component), `posterior`, and `group_class` plus
#'     `group_posterior` when there is more than one group class.
#'   * `"posterior"`: the columns above plus `probability_profile_1`,
#'     `probability_profile_2`, and so on, and `probability_noise` for a model
#'     with a noise component. Latent transition models have these two types,
#'     with `id` and `time` after `row`.
#'   * `"density"`: `row` and `log_density`.
#'   * `"known_class"`: `row`, `known_class`, `posterior`, and one
#'     `probability_<known class>` column per known class.
#' * Mixture regression:
#'   * `"response"`: `row` and `fitted`, one row per observation.
#'   * `"class_response"`: `row`, `class`, `prior`, and `fitted`, one row per
#'     observation and class.
#'   * `"posterior"`: `row`, `id` (when classes are assigned to groups),
#'     `class`, `posterior`, and `probability_class_1`, `probability_class_2`,
#'     and so on, one row per observation.
#'   * `"probabilities"`: `row`, `class`, `category`, `prior`, and
#'     `probability`, one row per observation, class, and category.
#'   * For a nominal outcome, `"response"` has `row`, `category`, and
#'     `probability`, and `"class_response"` is the `"probabilities"` table.
#' * Growth mixture:
#'   * `"response"` and `"conditional"`: `row` and `fitted`, one row per
#'     observation.
#'   * `"class_response"`: `row`, `class`, `prior`, and `fitted`, one row per
#'     observation and class.
#'   * `"class_conditional"`: `row`, `class`, `posterior`, and `fitted`, one
#'     row per observation and class.
#'   * `"posterior"`: `id`, `class`, `probability`, and `posterior_class_1`,
#'     `posterior_class_2`, and so on, one row per person.
#'   * `"random_effects"`: `id`, `class`, `posterior`, and one column per
#'     random effect, one row per person and class.
#' * `simulate()`: one row per fitted row and columns `sim_1`, `sim_2`, and so
#'   on. Survival mixtures and multi-outcome regressions stack simulations with
#'   `sim`, `row`, `time` and `status` (`1` for event, `0` for censored) or one
#'   column per outcome (`NA` where unobserved), plus `true_class`, the class
#'   the row was drawn from.
#' @references
#' Davison, A. C., & Hinkley, D. V. (1997). _Bootstrap methods and their
#' application_. Cambridge University Press.
#'
#' Hastie, T., & Tibshirani, R. (1996). Discriminant analysis by Gaussian
#' mixtures. _Journal of the Royal Statistical Society B, 58_, 155-176.
#' @seealso
#' [get_filtered()], [get_results()], [lpa()], [lca()], [multilpa()],
#' [multilca()], [lta()], [mixture_regression()].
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
