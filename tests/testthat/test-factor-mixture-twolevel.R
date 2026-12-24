# fmm(cluster =): two-level factor mixtures (R/factor-mixture-twolevel.R).

two_level_data <- function(n_clusters = 60, size = 12, seed = 3) withr::with_seed(seed, {
  cluster <- rep(seq_len(n_clusters), each = size)
  kind <- stats::rbinom(n_clusters, 1, 0.5)[cluster]
  # The share of the second profile differs between the clusters.
  share <- stats::plogis(stats::rnorm(n_clusters, -0.4, 1.3))[cluster]
  profile <- stats::rbinom(length(cluster), 1, share)
  factor <- stats::rnorm(length(cluster))
  level <- stats::rnorm(n_clusters, sd = 0.6)[cluster]
  noise <- \() stats::rnorm(length(cluster), sd = 0.5)
  answer <- \(x) stats::rbinom(length(cluster), 1, stats::plogis(x))
  data.frame(
    school = paste0("s", cluster), kind, profile, x = profile + noise(),
    y1 = 3 * profile + level + 0.6 * factor + noise(),
    y2 = 2.4 * profile + 0.8 * level + 0.5 * factor + noise(),
    y3 = 2.7 * profile + 0.9 * level + 0.7 * factor + noise(),
    u1 = answer(factor + 3 * profile - 1.5), u2 = answer(factor + 3 * profile - 1.5),
    u3 = answer(factor - 3 * profile + 1.5), u4 = answer(factor + 2 * kind - 1),
    u5 = answer(factor + 2 * kind - 1), u6 = answer(factor - 2 * kind + 1))
})
frame <- two_level_data()
y <- c("y1", "y2", "y3")
u <- paste0("u", 1:6)
by_factor <- fmm(frame, y, n_profiles = 2, intercepts = "equal", cluster = "school",
                 n_starts = 4, seed = 1)
by_class <- fmm(frame, u, n_profiles = 2, categorical = u, cluster = "school",
                n_group_classes = 2, n_starts = 8, seed = 1)

test_that("the scores are the derivative of the likelihood in every design", {
  check <- function(vars, family, ...) {
    spec <- .ftl_spec(vars, family, ...)
    values <- as.matrix(frame[vars])
    values[cbind(1:10, rep(1:2, 5))] <- NA
    data <- .ftl_data(values, match(frame$school, unique(frame$school)), spec)
    rules <- lapply(c(person = 21, factor = 21, logit = 11), .ftl_rule)
    theta <- withr::with_seed(5, .ftl_start(spec, data) + stats::rnorm(spec$n, sd = 0.1))
    exact <- colSums(.ftl_evaluate(spec, theta, data, rules, scores = TRUE)$scores)
    numeric <- vapply(seq_len(spec$n), \(j) {
      step <- replace(numeric(spec$n), j, 1e-5)
      (.ftl_evaluate(spec, theta + step, data, rules)$value -
         .ftl_evaluate(spec, theta - step, data, rules)$value) / 2e-5
    }, numeric(1))
    expect_equal(unname(exact), numeric, tolerance = 1e-6)
  }
  check(y, "gaussian", 2, 1, "equal", "equal")
  check(y, "gaussian", 3, 1, "varying", "varying")
  check(y, "gaussian", 1, 1, "varying", "equal")
  check(y, "gaussian", 2, 3, "varying", "varying")
  check(u, "binary", 2, 2, "varying", "varying")
})

test_that("the likelihood of a cluster factor is the double integral it stands for", {
  parts <- .ftl_unpack(by_factor$spec, coef(by_factor))
  school <- as.matrix(frame[frame$school == "s1", y])
  given <- function(b, v) {
    prior <- exp(.ftl_log_prior(parts$logit, parts$member, NULL, 1, v, parts$slope))[1, ]
    by_profile <- vapply(1:2, \(k) {
      centre <- parts$nu[k, 1, ] + parts$between * (parts$alpha[k] + b)
      covariance <- parts$psi[k] * tcrossprod(parts$within) + diag(parts$theta[k, ])
      apart <- sweep(school, 2, centre)
      exp(-0.5 * (rowSums((apart %*% solve(covariance)) * apart) +
                    log(det(2 * pi * covariance))))
    }, numeric(nrow(school)))
    prod(by_profile %*% prior)
  }
  inner <- \(v) stats::integrate(Vectorize(\(b) given(b, v) * stats::dnorm(b, sd = parts$sd)),
                                 -6 * parts$sd, 6 * parts$sd, rel.tol = 1e-9)$value
  direct <- stats::integrate(Vectorize(\(v) inner(v) * stats::dnorm(v)), -7, 7,
                             rel.tol = 1e-9)$value
  evaluated <- .ftl_evaluate(by_factor$spec, by_factor$theta, by_factor$data, by_factor$rules)
  first <- match("s1", by_factor$cluster_values)
  own <- nrow(school) * sum(log(by_factor$data$scale))
  expect_equal(evaluated$cluster[[first]] - own, log(direct), tolerance = 1e-6)
})

test_that("the fits recover the design and converge", {
  expect_true(by_factor$converged && by_class$converged)
  expect_identical(attr(logLik(by_factor), "df"), 15L)
  expect_identical(attr(logLik(by_class), "df"), 32L)
  assigned <- get_results(by_factor, "assignments")
  agreement <- mean((assigned$profile == 2) == (frame$profile == 1))
  expect_gt(max(agreement, 1 - agreement), 0.9)
  clusters <- get_results(by_class, "clusters")
  kinds <- frame$kind[match(clusters$school, frame$school)]
  agreement <- mean((clusters$group_class == 2) == (kinds == 1))
  expect_gt(max(agreement, 1 - agreement), 0.9)
})

test_that("the fit does not depend on the units of the indicators or the row order", {
  moved <- frame
  moved$y1 <- 10 * frame$y1 + 50
  moved <- moved[rev(seq_len(nrow(moved))), ]
  other <- fmm(moved, y, n_profiles = 2, intercepts = "equal", cluster = "school",
               n_starts = 4, seed = 2)
  expect_equal(as.numeric(logLik(other)), as.numeric(logLik(by_factor)) - nrow(frame) * log(10),
               tolerance = 1e-7)
  unique_variance <- \(fit) get_results(fit, "unique_variances")$variance
  expect_equal(unique_variance(other), unique_variance(by_factor) * c(100, 1, 1),
               tolerance = 1e-4)
})

test_that("the tables, the methods and the comparison work", {
  expect_identical(names(get_results(by_factor, "all")), .ftl_tables(by_factor))
  expect_identical(names(get_results(by_class, "all")), .ftl_tables(by_class))
  shares <- get_results(by_class, "group_classes")
  expect_equal(sum(shares$probability), 1)
  expect_equal(sum(shares$expected_size), 60)
  expect_identical(nrow(get_results(by_class, "responses")), 24L)
  expect_identical(nrow(as.data.frame(by_factor)), 15L)
  expect_true(all(is.finite(vcov(by_factor))))
  expect_identical(nobs(by_factor), 720L)
  expect_output(print(by_factor), "a cluster factor")
  expect_output(print(summary(by_class)), "2 classes of clusters")
  expect_s3_class(plot(by_factor), "ggplot")
  expect_s3_class(plot(by_class), "ggplot")
  free <- fmm(frame, y, n_profiles = 2, cluster = "school", n_starts = 4, seed = 1)
  expect_gte(as.numeric(logLik(free)), as.numeric(logLik(by_factor)) - 1e-6)
  table <- compare_models(equal = by_factor, free = free)
  expect_identical(table$n_parameters, c(15L, 17L))
  expect_error(compare_models(by_factor, by_class), class = "latents_incomparable_models")
  # A draw: the fitted persons' clusters, the indicators and the profiles.
  drawn <- simulate(by_factor, seed = 1)
  expect_named(drawn, c("sim", "school", y, "true_class"))
  expect_identical(nrow(drawn), 720L)
})

test_that("missing answers are refused, or used under missing = \"fiml\"", {
  holes <- frame
  holes$u1[1:20] <- NA
  expect_error(fmm(holes, u, categorical = u, cluster = "school", n_group_classes = 2),
               class = "latents_bad_data")
  fit <- fmm(holes, u, categorical = u, cluster = "school", n_group_classes = 2,
             n_starts = 8, seed = 1, missing = "fiml")
  expect_true(fit$converged)
  expect_gt(as.numeric(logLik(fit)), as.numeric(logLik(by_class)))
})

test_that("what the model does not take is refused", {
  bad <- function(...) {
    expect_error(fmm(frame, y, cluster = "school", ...), class = "latents_bad_argument")
  }
  bad(loadings = "varying")
  bad(variance_model = "isotropic")
  bad(factor_variances = "zero")
  # Three indicators do not determine two factors of the person.
  bad(n_factors = 2)
  bad(direct_effects = "kind ~ y1")
  bad(group_covariates = "kind")
  bad(factor_regressions = "ability ~ kind")
  bad(factor_regressions = list("factor_1 ~ kind" = "varying"))
  bad(profile_covariates = "kind", n_profiles = 1)
  bad(group_covariates = "x", n_group_classes = 2)
  bad(rotation = "varimax")
  bad(intercepts = "equal", n_group_classes = 2)
  bad(n_group_classes = 1.5)
  bad(search = "emEM")
  expect_error(fmm(frame, y, n_group_classes = 2), class = "latents_bad_argument")
  expect_error(fmm(frame, u, categorical = u[-1], cluster = "school"),
               class = "latents_bad_argument")
  expect_error(fmm(frame, u, categorical = u, cluster = "school", variance_model = "varying"),
               class = "latents_bad_argument")
  expect_error(fmm(frame, u, categorical = u, cluster = "school",
                   factor_regressions = "factor_1 ~ x"), class = "latents_bad_argument")
  expect_error(fmm(frame, y, group_covariates = "kind"), class = "latents_bad_argument")
  gaps <- transform(frame, x = replace(x, 3, NA))
  expect_error(fmm(gaps, y, cluster = "school", profile_covariates = "x"),
               class = "latents_bad_data")
  expect_error(fmm(frame, y, cluster = "y1"), class = "latents_bad_argument")
  alone <- transform(frame, person = seq_len(nrow(frame)))
  expect_error(fmm(alone, y, cluster = "person"), class = "latents_bad_data")
})

# ---- unique variances by profile, covariates, ordinal and count indicators ----

small <- withr::with_seed(8, {
  cluster <- rep(1:12, each = 8)
  answers <- cbind(a = stats::rbinom(96, 1, 0.5), b = sample(0:3, 96, TRUE),
                   c = sample(0:2, 96, TRUE), d = stats::rpois(96, 2))
  answers[sample(length(answers), 12)] <- NA
  scores <- matrix(stats::rnorm(96 * 4), 96, dimnames = list(NULL, letters[1:4]))
  scores[sample(length(scores), 12)] <- NA
  above <- cbind(w = stats::rnorm(12, 5, 2))
  list(cluster = cluster, answers = answers, scores = scores, above = above,
       x = cbind(x1 = stats::rnorm(96, 3, 2), x2 = stats::rnorm(96)),
       w = above[cluster, , drop = FALSE])
})
small_model <- function(gaussian, n_profiles, n_group_classes, intercepts, cumulative) {
  covariates <- Filter(Negate(is.null), list(
    member = if (n_profiles > 1) cbind(small$x, small$w),
    group = if (n_group_classes > 1) small$above,
    within = if (gaussian) small$x, between = if (gaussian && n_group_classes == 1) small$w))
  spec <- .ftl_spec(letters[1:4], if (gaussian) "gaussian" else "items", n_profiles,
                    n_group_classes, intercepts, "varying", if (gaussian) "varying" else "equal",
                    if (gaussian) rep("gaussian", 4) else c("binary", "ordinal", "ordinal", "count"),
                    if (gaussian) rep(NA_integer_, 4) else c(2L, 4L, 3L, NA), cumulative,
                    lapply(covariates, colnames))
  data <- .ftl_data(if (gaussian) small$scores else small$answers, small$cluster, spec, covariates)
  list(spec = spec, data = data, theta = withr::with_seed(
    4, .ftl_start(spec, data) + stats::rnorm(spec$n, sd = 0.15)))
}
each_model <- function(check) {
  cases <- expand.grid(gaussian = c(TRUE, FALSE), n_profiles = 1:3, n_group_classes = 1:2,
                       intercepts = c("varying", "equal"), cumulative = c(FALSE, TRUE),
                       stringsAsFactors = FALSE)
  cases <- cases[!(cases$gaussian & cases$cumulative) &
                   !(cases$n_group_classes == 2 & cases$intercepts == "equal"), ]
  invisible(lapply(seq_len(nrow(cases)), \(row) check(do.call(small_model, as.list(cases[row, ])))))
}
slopes_of <- function(f, theta, step = 1e-5) {
  matrix(vapply(seq_along(theta), \(j) {
    moved <- replace(numeric(length(theta)), j, step)
    (f(theta + moved) - f(theta - moved)) / (2 * step)
  }, numeric(length(f(theta)))), ncol = length(theta))
}
few <- lapply(c(person = 15, factor = 13, logit = 9), .ftl_rule)

test_that("the scores of every kind of indicator and covariate are derivatives", {
  each_model(\(m) {
    exact <- colSums(.ftl_evaluate(m$spec, m$theta, m$data, few, scores = TRUE)$scores)
    value <- \(theta) .ftl_evaluate(m$spec, theta, m$data, few)$value
    expect_equal(unname(exact), drop(slopes_of(value, m$theta)), tolerance = 1e-6)
  })
})

test_that("the reported estimates have their Jacobian and lead back to the search's", {
  each_model(\(m) {
    reported <- .ftl_report(m$spec, m$data, m$theta)
    expect_equal(.ftl_unreport(m$spec, m$data, reported$coefficients), m$theta, tolerance = 1e-10)
    expect_equal(reported$jacobian, slopes_of(
      \(theta) unname(.ftl_report(m$spec, m$data, theta)$coefficients), m$theta),
      tolerance = 1e-6, ignore_attr = TRUE)
  })
})

test_that("relabelling the classes does not move the likelihood", {
  each_model(\(m) {
    evaluation <- .ftl_evaluate(m$spec, m$theta, m$data, few, posterior = TRUE)
    moved <- .ftl_relabel(m$spec, m$theta, evaluation)
    expect_equal(.ftl_evaluate(m$spec, moved, m$data, few)$value, evaluation$value,
                 tolerance = 1e-10)
  })
})

test_that("covariates enter at the level they vary at, in any units", {
  arguments <- list(y, n_profiles = 2, intercepts = "equal", cluster = "school",
                    profile_covariates = "x", factor_regressions = "factor_1 ~ x + kind",
                    n_starts = 4, seed = 1)
  fit <- do.call(fmm, c(list(frame), arguments))
  expect_true(all(c("logit.profile_2.x", "factor_regression.within.x",
                    "factor_regression.between.kind") %in% names(coef(fit))))
  effects <- get_results(fit, "covariate_effects")
  expect_identical(effects$outcome, c("factor", "factor", "profile"))
  expect_identical(effects$level[1:2], c("within", "between"))
  expect_true(all(is.finite(effects$standard_error)))
  moved <- do.call(fmm, c(list(transform(frame, x = 10 * x + 300)), arguments))
  expect_equal(as.numeric(logLik(moved)), as.numeric(logLik(fit)), tolerance = 1e-8)
  expect_equal(10 * get_results(moved, "covariate_effects")$estimate[c(1, 3)],
               effects$estimate[c(1, 3)], tolerance = 1e-4)
  expect_equal(get_results(moved, "responses")$mean, get_results(fit, "responses")$mean,
               tolerance = 1e-4)
  expect_equal(get_results(fit, "profile_probabilities")$probability |> sum(), 1)
  drawn <- simulate(fit, seed = 1)
  expect_named(drawn, c("sim", "school", "x", "kind", y, "true_class"))
  expect_equal(drawn$x, frame$x)
})

test_that("a covariate times 1e4 or 1e-4 is the same model, whatever it predicts", {
  models <- list(
    profile_covariates = list(vars = y, profile_covariates = "x", intercepts = "equal"),
    group_covariates = list(vars = u, categorical = u, group_covariates = "size",
                            n_group_classes = 2),
    factor_regressions = list(vars = y, factor_regressions = "factor_1 ~ age",
                              intercepts = "equal"),
    `factor_regressions, cluster factor` =
      list(vars = y, factor_regressions = "factor_1 ~ size", intercepts = "equal"),
    `profile_covariates, binary indicators` =
      list(vars = u, categorical = u, profile_covariates = "x", n_group_classes = 2))
  # `size` has one value per cluster, related to its class but not deciding it;
  # `age` is related to the factor but not to the profile.
  data <- withr::with_seed(8, transform(
    frame, size = kind + stats::rnorm(60)[as.integer(sub("s", "", school))],
    age = y1 - 3 * profile + stats::rnorm(nrow(frame))))
  invisible(lapply(names(models), function(name) {
    call <- models[[name]]
    column <- intersect(c("x", "size", "age"), unlist(strsplit(unlist(
      call[c("profile_covariates", "group_covariates", "factor_regressions")]), " ")))
    fitted <- function(times) {
      changed <- replace(data, column, data[[column]] * times)
      # A warning (not identified, on a bound) fails the test.
      expect_no_warning(fit <- do.call(fmm, c(
        list(changed, n_profiles = 2, cluster = "school", n_starts = 4, seed = 1), call)))
      fit
    }
    before <- fitted(1)
    effect <- grepl(paste0("\\.", column, "$"), names(coef(before)))
    expect_true(any(effect), info = name)
    invisible(lapply(c(1e4, 1e-4), function(times) {
      after <- fitted(times)
      back <- ifelse(effect, times, 1)
      expect_equal(as.numeric(logLik(after)), as.numeric(logLik(before)), tolerance = 1e-9,
                   info = name)
      expect_equal(coef(after) * back, coef(before), tolerance = 1e-6, info = name)
      invisible(lapply(c("observed", "robust"), function(type) {
        errors <- sqrt(diag(vcov(after, vcov_type = type)))
        expect_true(all(is.finite(errors)), info = name)
        expect_equal(errors * back, sqrt(diag(vcov(before, vcov_type = type))),
                     tolerance = 1e-6, info = name)
      }))
    }))
  }))
})

test_that("mixed binary, ordinal and count indicators have their tables, plot and draws", {
  mixed <- withr::with_seed(5, transform(
    frame, o1 = pmin(u1 + u2, 2) + 1, o2 = factor(c("low", "mid", "high")[u3 + u4 + 1],
                                                  c("low", "mid", "high"), ordered = TRUE),
    n1 = stats::rpois(nrow(frame), exp(0.8 * profile + 0.3 * kind))))
  vars <- c("u5", "u6", "o1", "o2", "n1")
  expect_error(fmm(mixed, vars, categorical = c("u5", "u6"), ordinal = c("o1", "o2"),
                   count = "n1", cluster = "school", n_group_classes = 2,
                   group_covariates = "absent"), class = "latents_bad_data")
  fit <- withCallingHandlers(
    fmm(mixed, vars, n_profiles = 2, categorical = c("u5", "u6"), ordinal = c("o1", "o2"),
        count = "n1", cluster = "school", n_group_classes = 2, n_starts = 4, seed = 1),
    latents_boundary = \(condition) invokeRestart("muffleWarning"))
  expect_identical(names(get_results(fit, "all")), .ftl_tables(fit))
  shares <- get_results(fit, "ordinal")
  expect_equal(unname(tapply(shares$probability, paste(shares$group_class, shares$profile,
                                                       shares$indicator), sum)), rep(1, 8),
               ignore_attr = TRUE)
  expect_setequal(shares$category, c("1", "2", "3", "low", "mid", "high"))
  expect_identical(nrow(get_results(fit, "thresholds")), 24L)
  expect_true(all(get_results(fit, "count_means")$mean > 0))
  expect_s3_class(plot(fit), "ggplot")
  expect_output(print(fit), "binary, ordinal and count")
  drawn <- simulate(fit, seed = 1)
  expect_identical(levels(drawn$o2), c("low", "mid", "high"))
  expect_true(all(drawn$o1 %in% 1:3))
})

test_that("a category that a profile never uses has its threshold on the bound", {
  # Profile 1 answers 1 or 2 to `o`, profile 2 answers 2 or 3.
  data <- withr::with_seed(6, {
    school <- rep(1:40, each = 15)
    second <- stats::rbinom(600, 1, 0.4)
    kind <- stats::rbinom(40, 1, 0.4)[school]
    push <- 4 * second - 2 + stats::rnorm(600, sd = 0.8)
    item <- function(shift) as.integer(push + shift + stats::rlogis(600) > 0)
    data.frame(school, o = 1L + second + stats::rbinom(600, 1, stats::plogis(0.5 * push)),
               a = item(0), b = item(3 * kind), c = item(0), d = item(-3 * kind))
  })
  invisible(lapply(c("cumulative", "adjacent"), function(model) {
    expect_warning(fit <- fmm(data, c("o", "a", "b", "c", "d"), n_profiles = 2, ordinal = "o",
                              categorical = c("a", "b", "c", "d"), ordinal_model = model,
                              cluster = "school", n_group_classes = 2, n_starts = 4, seed = 1),
                   class = "latents_boundary")
    expect_true(any(grepl("\\.o\\.", fit$spec$names[fit$held])))
    errors <- sqrt(diag(vcov(fit)))
    expect_true(all(is.na(errors[fit$held])))
    expect_true(all(is.finite(errors[!fit$held])))
    # Every estimate at the edge is named, with its indicator.
    rows <- .ftl_bound_rows(fit)
    expect_identical(nrow(rows), sum(fit$held))
    expect_true(any(grepl("^threshold \\(cut [12], group class [12]\\)$",
                          rows$parameter[rows$indicator == "o"])))
    # The delta method on the search's own scale, where nothing follows a held one.
    free <- !fit$held
    slopes <- .inference_numeric_jacobian(function(theta) {
      .ftl_natural(fit, .ftl_report(fit$spec, fit$data, theta)$coefficients)$estimate
    }, unname(fit$theta))[, free]
    wanted <- sqrt(rowSums((slopes %*% solve(fit$information[free, free])) * slopes))
    table <- .ftl_inference(fit, 0.95, "observed")
    told <- !is.na(table$std_error)
    expect_gt(sum(told & table$block == "ordinal"), 0)
    expect_equal(table$std_error[told], wanted[told], tolerance = 1e-5)
    # A second time nothing moves.
    again <- .ftl_follow(fit$spec, fit$theta, .ftl_bounds(fit$spec, 1e-4), function(at) {
      .ftl_evaluate(fit$spec, at, fit$data, fit$rules)$value
    })
    expect_identical(again[fit$held], fit$theta[fit$held])
  }))
})

test_that("a cumulative threshold on its bound leaves the next one where it was", {
  spec <- .ftl_spec(c("o", "p", "q"), "items", 1L, 2L, "varying", "equal",
                    kind = rep("ordinal", 3), n_categories = rep(3L, 3), cumulative = TRUE)
  bounds <- .ftl_bounds(spec, 1e-4)
  first <- spec$index$nu[1, 1, 1]
  gap <- spec$index$cut[1, 1, 1]
  theta <- replace(numeric(spec$n), c(first, gap), c(-9, log(10)))
  # Flat below in the first threshold; the second one has its maximum at 1.
  second <- function(at) at[[first]] + exp(at[[gap]])
  value <- function(at) {
    -(second(at) - 1)^2 - exp(at[[first]]) - sum(at[-c(first, gap)]^2)
  }
  moved <- .ftl_follow(spec, theta, bounds, value)
  expect_identical(moved[[first]], -15)
  expect_equal(second(moved), 1)
  expect_identical(moved[-c(first, gap)], theta[-c(first, gap)])
})

test_that("an empty profile has no information on its own effects and unique variances", {
  spec <- .ftl_spec(c("a", "b", "c"), "gaussian", 2L, 2L, "varying", "equal", "varying",
                    covariates = list(member = "x", group = "z"))
  bounds <- .ftl_bounds(spec, 1e-4)
  empty <- .ftl_edge(spec, replace(numeric(spec$n), spec$index$logit[[2L]], -15), bounds)
  expect_identical(which(empty$edge), as.integer(spec$index$logit[[2L]]))
  expect_true(all(empty$idle[c(spec$index$member[2, ], spec$index$theta[2, ],
                               spec$index$nu[2, , ])]))
  expect_false(any(empty$idle[c(spec$index$theta[1, ], spec$index$group[2, ])]))
  # Unless a covariate brings people into it.
  lifted <- replace(numeric(spec$n), c(spec$index$logit[[2L]], spec$index$member[2, ]), c(-15, 10))
  expect_false(any(.ftl_edge(spec, lifted, bounds)$idle))
  vacant <- .ftl_edge(spec, replace(numeric(spec$n), spec$index$omega[[2L]], -15), bounds)
  expect_true(all(vacant$idle[c(spec$index$group[2, ], spec$index$nu[, 2, ])]))
  expect_false(any(vacant$idle[spec$index$member[2, ]]))
})

test_that("profiles with unique variances of their own fit no worse", {
  equal <- fmm(frame, y, n_profiles = 2, cluster = "school", n_group_classes = 2, n_starts = 4,
               seed = 1)
  own <- fmm(frame, y, n_profiles = 2, cluster = "school", n_group_classes = 2, n_starts = 4,
             seed = 1, variance_model = "varying")
  expect_gte(as.numeric(logLik(own)), as.numeric(logLik(equal)) - 1e-6)
  expect_identical(attr(logLik(own), "df") - attr(logLik(equal), "df"), 3L)
  expect_identical(get_results(own, "unique_variances")$profile, rep(1:2, each = 3))
})

test_that("a random effect estimated at zero stays there whatever the covariate's units", {
  fitted <- lapply(c(1, 1e4, 1e-4), function(times) {
    expect_warning(fit <- fmm(transform(frame, x = x * times), y, n_profiles = 2,
                              intercepts = "equal", cluster = "school",
                              factor_regressions = "factor_1 ~ x", n_starts = 4, seed = 1),
                   class = "latents_boundary")
    expect_identical(fit$spec$names[fit$held], "logit_effect.profile_2")
    # In the units of the covariate as it was.
    back <- ifelse(names(coef(fit)) == "factor_regression.within.x", times, 1)[!fit$held]
    errors <- \(type) sqrt(diag(vcov(fit, vcov_type = type)))
    expect_identical(which(is.na(errors("observed"))), which(stats::setNames(fit$held, names(coef(fit)))))
    list(log_likelihood = as.numeric(logLik(fit)), estimates = coef(fit)[!fit$held] * back,
         observed = errors("observed")[!fit$held] * back,
         robust = errors("robust")[!fit$held] * back)
  })
  expect_equal(fitted[[2L]], fitted[[1L]], tolerance = 1e-6)
  expect_equal(fitted[[3L]], fitted[[1L]], tolerance = 1e-6)
})

test_that("a threshold a held gap above another is not taken as fixed in the category probabilities", {
  # Profile 1 answers 1 or 3 to `o` and never 2, profile 2 gives every answer.
  data <- withr::with_seed(9, {
    school <- rep(1:40, each = 15)
    second <- stats::rbinom(600, 1, 0.4)
    kind <- stats::rbinom(40, 1, 0.5)[school]
    push <- 4 * second - 2 + stats::rnorm(600, sd = 0.8)
    item <- function(shift) as.integer(push + shift + stats::rlogis(600) > 0)
    high <- stats::rbinom(600, 1, stats::plogis(push + 2))
    data.frame(school, o = ifelse(second == 1, sample(1:3, 600, TRUE), 1L + 2L * high),
               a = item(0), b = item(3 * kind), c = item(0), d = item(-3 * kind))
  })
  expect_warning(fit <- fmm(data, c("o", "a", "b", "c", "d"), n_profiles = 2, ordinal = "o",
                            categorical = c("a", "b", "c", "d"), ordinal_model = "cumulative",
                            cluster = "school", n_group_classes = 2, n_starts = 4, seed = 1),
                 class = "latents_boundary")
  bounds <- .ftl_bounds(fit$spec, 1e-4)
  gaps <- as.vector(fit$spec$index$cut)
  expect_true(any(fit$held[gaps] & fit$theta[gaps] < bounds$lower[gaps] + 1e-3))
  table <- .ftl_inference(fit, 0.95, "observed")
  table <- table[table$block == "ordinal", ]
  cells <- split(table, list(table$profile, table$group_class))
  shut <- Filter(\(cell) cell$estimate[cell$cut == 2] < 1e-4, cells)
  expect_gt(length(shut), 0)
  # Categories 1 and 3 share all of it: one is what the other leaves, so their
  # errors are one number. With the upper threshold taken as fixed they differ.
  invisible(lapply(shut, function(cell) {
    expect_false(anyNA(cell$std_error[cell$cut != 2]))
    expect_equal(cell$std_error[cell$cut == 3], cell$std_error[cell$cut == 1], tolerance = 1e-3)
  }))
  # The two thresholds that meet have one error; the upper one is marked.
  cuts <- .ftl_inference(fit, 0.95, "observed")
  cuts <- cuts[cuts$block == "threshold" & cuts$indicator == "o", ]
  met <- which(cuts$boundary & cuts$cut == 2 & !is.na(cuts$std_error))
  expect_identical(length(met), sum(fit$edge$tied))
  expect_gt(length(met), 0)
  expect_equal(cuts$std_error[met], cuts$std_error[met - 1L], tolerance = 1e-6)
  expect_true(all(is.finite(diag(vcov(fit))[fit$edge$tied])))
  # What a covariance of zero for the held threshold gives: another number.
  fixed <- .ftl_vcov(fit, held = FALSE)
  fixed[fit$held, ] <- fixed[, fit$held] <- 0
  slopes <- .inference_numeric_jacobian(function(theta) .ftl_natural(fit, theta)$estimate,
                                        unname(fit$coefficients))
  wrong <- sqrt(rowSums((slopes %*% fixed) * slopes))[.ftl_natural(fit)$block == "ordinal"]
  upper <- match(paste(shut[[1L]]$profile, shut[[1L]]$group_class, 3)[1L],
                 paste(table$profile, table$group_class, table$cut))
  expect_gt(abs(wrong[[upper]] / table$std_error[[upper]] - 1), 0.05)
})

test_that("the effects on the logits are at an edge at their bound, or all at zero", {
  spec <- .ftl_spec(c("a", "b", "c"), "gaussian", 3L, 1L, "varying", "equal")
  bounds <- .ftl_bounds(spec, 1e-4)
  slope <- spec$index$slope[-1L]
  edge_at <- function(values) {
    .ftl_edge(spec, replace(rep(0.5, spec$n), slope, values), bounds)$edge[slope]
  }
  expect_identical(edge_at(c(15, 1)), c(TRUE, FALSE))
  expect_identical(edge_at(c(-15, 1)), c(TRUE, FALSE))
  expect_identical(edge_at(c(0, 1)), c(FALSE, FALSE))
  expect_identical(edge_at(c(1, 0)), c(FALSE, FALSE))
  expect_identical(edge_at(c(0, 0)), c(TRUE, TRUE))
})

test_that("the last Newton steps stay inside the bounds, and a score pointing inside counts", {
  # Two coordinates; the log likelihood of the first rises up to 16, past its
  # bound of 15, or has its maximum just inside, at 14.5, very curved.
  finish <- function(value, slope, start) {
    .latents_newton_finish(
      c(a = start, b = 1), value = function(at) value(at[[1L]]) - (at[[2L]] - 2)^2,
      # Four units, whose scores add up to the slopes.
      scores = function(at) {
        outer(c(1, -1, 1, -1), c(1, 1)) +
          matrix(c(slope(at[[1L]]), -2 * (at[[2L]] - 2)) / 4, 4L, 2L, byrow = TRUE)
      },
      held = function(at) unname(at >= c(15, Inf) - 1e-3), lower = c(-15, -Inf),
      upper = c(15, Inf))
  }
  outside <- finish(\(x) -(x - 16)^2, \(x) -2 * (x - 16), 14)
  expect_equal(outside$theta, c(a = 15, b = 2), tolerance = 1e-6)
  expect_identical(outside$held, c(TRUE, FALSE))
  expect_lt(outside$max_score, 1e-6)
  # On the bound, with a maximum inside: no maximum is claimed there.
  inner <- finish(\(x) -(x - 14.5)^2, \(x) -2 * (x - 14.5), 15)
  expect_equal(inner$max_score, 1, tolerance = 1e-6)
})

test_that("the starts are counted against the maximum that is reported", {
  values <- c(-100, -100.00001, -90, -120)
  completed <- c(TRUE, TRUE, TRUE, FALSE)
  expect_identical(.ftl_replicated(values, completed, 1L, -100.00002, 1e-3), 2L)
  # The last climb took start 1 to the maximum of start 3, or to one of its own.
  expect_identical(.ftl_replicated(values, completed, 1L, -90, 1e-3), 2L)
  expect_identical(.ftl_replicated(values, completed, 1L, -80, 1e-3), 1L)
})

test_that("a chain of closed gaps is tied to a free threshold, not to one at infinity", {
  spec <- .ftl_spec(c("o", "p", "q"), "items", 1L, 2L, "varying", "equal",
                    kind = rep("ordinal", 3), n_categories = rep(4L, 3), cumulative = TRUE)
  bounds <- .ftl_bounds(spec, 1e-4)
  at <- spec$index
  closed <- at$cut[1, 1, 1:2]
  theta <- replace(numeric(spec$n), closed, log(1e-4))
  expect_identical(which(.ftl_edge(spec, theta, bounds)$tied), as.integer(closed))
  theta[at$nu[1, 1, 1]] <- -15
  expect_false(any(.ftl_edge(spec, theta, bounds)$tied))
})

test_that("a start the finer grid takes to a bound gives way to one that stays inside", {
  ends <- list(c(out = TRUE), c(out = TRUE), c(out = FALSE), c(out = FALSE))
  asked <- integer()
  refine <- function(start) {
    asked <<- c(asked, start)
    c(ends[[start]], start = start)
  }
  outside <- function(found) found[["out"]] == 1
  expect_identical(.ftl_first_inside(c(1L, 2L, 3L, 4L), refine, outside)[["start"]], 3L)
  expect_identical(asked, 1:3)
  expect_identical(.ftl_first_inside(c(4L, 1L), refine, outside)[["start"]], 4L)
  expect_identical(.ftl_first_inside(c(1L, 2L), refine, outside)[["start"]], 1L)
})

test_that("a comparison sees an answer that is missing in one of the fits", {
  spec <- .ftl_spec(c("a", "b"), "items", 1L, 2L, "varying", "equal",
                    kind = c("ordinal", "binary"), n_categories = c(3L, 2L))
  # The middle answer of the first person, given and missing.
  given <- cbind(a = c(1, 0, 2, 0), b = c(0, 1, 1, 0))
  fit_of <- function(values) {
    data <- .ftl_data(values, c(1L, 1L, 2L, 2L), spec)
    list(vars = spec$vars, spec = spec, cluster = "g", cluster_values = 1:2, data = data)
  }
  complete <- fit_of(given)
  missing <- fit_of(replace(given, 1L, NA))
  expect_identical(complete$data$y, missing$data$y)
  expect_error(.ftl_compare(list(complete, missing), c("one", "two"), "none"),
               class = "latents_incomparable_models")
})

test_that("a fit that does not say which thresholds are tied has its covariance", {
  # As fits saved by an earlier version.
  earlier <- by_factor
  earlier$edge <- NULL
  expect_identical(vcov(earlier), vcov(by_factor))
  expect_equal(get_results(earlier, "loadings")$std_error,
               get_results(by_factor, "loadings")$std_error)
})

test_that("a fit with a singular information gives its tables without standard errors", {
  # Two profiles that coincide leave their logit undetermined: no curvature in
  # it (found by the recovery study of equivalence/fmm-recovery, 50 clusters).
  singular <- by_factor
  singular$information[1L, ] <- 0
  singular$information[, 1L] <- 0
  expect_error(vcov(singular), class = "latents_singular_information")
  expect_message(get_results(singular, "loadings"), class = "latents_no_standard_errors")
  # summary() says it once for all its tables.
  said <- testthat::capture_messages(summary(singular))
  expect_length(grep("No standard errors in this table", said), 1L)
  quiet <- function(expr) suppressMessages(expr, classes = "latents_no_standard_errors")
  # Every table keeps its estimates and loses only the errors.
  invisible(lapply(c("coefficients", "loadings", "intercepts", "factor_means",
                     "factor_variances", "unique_variances"), function(what) {
    full <- as.data.frame(get_results(by_factor, what))
    bare <- as.data.frame(quiet(get_results(singular, what)))
    errors <- c("std_error", "conf_low", "conf_high")
    expect_identical(bare[setdiff(names(bare), errors)], full[setdiff(names(full), errors)],
                     info = what)
    expect_true(all(is.na(unlist(bare[errors]))), info = what)
  }))
  # The tables say it too for a fit that is known to be singular.
  singular$singular_information <- TRUE
  expect_message(get_results(singular, "loadings"), class = "latents_no_standard_errors")
  # A regular fit says nothing.
  expect_no_message(get_results(by_factor, "loadings"))
})
