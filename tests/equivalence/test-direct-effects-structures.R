# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Class-varying direct effects of a covariate on every continuous indicator,
# lpa(model = <structure>, direct_effects = list("y ~ z" = "varying")), under
# the eight covariance structures test-direct-effects-m3.R does not reach:
# VII VEI EVI VEE EVE VVE EEV EVV (ledger row REG-12). Two datasets: s2
# (data/direct-m3-v3.csv, n = 600, two classes) and s3
# (data/direct-structures-s3.csv, n = 900, three classes), y1 y2 on z.
# References:
#   Mplus 9.1.1        TYPE = MIXTURE, `y1 y2 ON z` in every class, the
#                      residual covariance matrix of class k written by MODEL
#                      CONSTRAINT as volume_k R(angle_k) diag(shape_k,
#                      1 / shape_k) R(angle_k)', each of the three shared by
#                      the classes (E) or not (V); ML with the observed
#                      information on both datasets, MLR on s2; the kit
#                      equivalence/direct-effects-covariance-structures,
#                      fixtures/direct-effects-structures-mplus.json.
#   MoEClust 1.6       MoE_clust(expert = ~ z, modelNames = <structure>).
#   stats::nlminb()    the same model written from its definition in this
#                      file and maximised from the generating values;
#                      stats::optimHess() for the standard errors.
# Tolerances: Mplus half a unit of its third printed decimal plus 1e-6 of
# the value, parameter counts exactly; Mplus's MLR errors against latents'
# robust errors times sqrt((n - 1) / n) (Mplus's sandwich has no CR1
# factor). MoEClust 1e-8 on the log likelihood where its EM stops at the
# maximum, degrees of freedom exactly; its VVE stops below the maximum (its
# orientation step is not monotone, LEARNINGS "MoEClust VVE"), declared as a
# known difference. The definition 1e-6 on the log likelihood, 1e-4 on the
# effects and their errors. Classes are matched to the reference's by the
# order that brings the effects closest.

mplus <- reference_fixture("fixtures/direct-effects-structures-mplus.json")

structures <- c("VII", "VEI", "EVI", "VEE", "EVE", "VVE", "EEV", "EVV")
datasets <- list(
  s2 = list(
    data = utils::read.csv(reference_data("data/direct-m3-v3.csv")),
    # The generating values of the kit's make-kit.R, the definition's start.
    shares = c(0.55, 0.45), intercept = rbind(c(0, 1), c(3, 3)),
    slope = rbind(c(0.7, -0.4), c(-0.6, 0.5)),
    covariance = list(matrix(c(1, 0.5, 0.5, 1), 2L), matrix(c(1.5, -0.3, -0.3, 0.7), 2L))),
  s3 = list(
    data = utils::read.csv(reference_data("data/direct-structures-s3.csv")),
    shares = c(0.3, 0.4, 0.3), intercept = rbind(c(0, 0), c(4, 1), c(2, 5)),
    slope = rbind(c(0.8, -0.5), c(-0.6, 0.4), c(0.1, 0.9)),
    covariance = list(matrix(c(1, 0.4, 0.4, 0.8), 2L), matrix(c(0.6, -0.2, -0.2, 1.2), 2L),
                      matrix(c(1.4, 0.6, 0.6, 0.9), 2L))))

grid <- expand.grid(dataset = names(datasets), structure = structures, stringsAsFactors = FALSE)
grid$name <- paste(grid$dataset, grid$structure)
fits <- Map(function(dataset, structure) {
  lpa(datasets[[dataset]]$data, c("y1", "y2"), length(datasets[[dataset]]$shares),
      model = structure,
      direct_effects = list("y1 ~ z" = "varying", "y2 ~ z" = "varying"),
      n_starts = 20L, seed = 1L, tol = 1e-12)
}, grid$dataset, grid$structure) |> stats::setNames(grid$name)

covers <- c("lpa()", "parameter_inference.multilpa()")

# Every order of the classes.
orders_of <- function(classes) {
  if (classes == 1L) return(list(1L))
  unlist(lapply(orders_of(classes - 1L), function(order) {
    lapply(seq_len(classes), \(at) append(order, classes, after = at - 1L))
  }), recursive = FALSE)
}

# latents' effects of z as a classes x 4 matrix (y1 and y2 estimates, then
# their errors), the classes in latents' order.
latents_effects <- function(fit, vcov_type, scale = 1) {
  inference <- parameter_inference(fit, vcov_type = vcov_type)
  inference <- inference[inference$parameter == "direct_effect", ]
  indicator <- sub(":z$", "", inference$term)
  class <- as.integer(sub("^profile_([0-9]+).*$", "\\1", inference$outcome))
  stopifnot("one effect per class and indicator" =
              !anyNA(class) && all(table(class, indicator) == 1L))
  pick <- function(name, column) {
    rows <- indicator == name
    inference[[column]][rows][order(class[rows])]
  }
  cbind(y1 = pick("y1", "estimate"), y2 = pick("y2", "estimate"),
        y1_se = scale * pick("y1", "standard_error"),
        y2_se = scale * pick("y2", "standard_error"))
}

# latents' effects in the reference's class order: `reference` a classes x 2
# matrix of the reference's estimates.
aligned <- function(ours, reference) {
  orders <- orders_of(nrow(reference))
  gaps <- vapply(orders, \(order) max(abs(ours[order, 1:2] - reference)), numeric(1))
  ours[orders[[which.min(gaps)]], , drop = FALSE]
}

compare_mplus <- function(dataset, structure, estimator) {
  fit <- fits[[paste(dataset, structure)]]
  at <- function(table) {
    table[table$dataset == dataset & table$structure == structure &
            table$estimator == estimator, ]
  }
  expected_fit <- at(mplus$fit)
  rows <- at(mplus$effects)
  rows <- rows[order(rows$indicator, rows$class), ]
  label <- sprintf("%s %s, Mplus (%s)", dataset, structure, estimator)
  expect_reference(as.integer(fit$n_parameters), as.integer(expected_fit$n_parameters),
                   reference = mplus, covers = covers, tolerance = 0,
                   quantity = sprintf("number of free parameters, %s", label))
  expect_reference(fit$log_likelihood, expected_fit$log_likelihood, reference = mplus,
                   covers = covers, quantity = sprintf("log likelihood, %s", label),
                   tolerance = 0.5e-3 + 1e-6 * abs(expected_fit$log_likelihood))
  robust <- identical(estimator, "MLR")
  n <- fit$n_observations
  classes <- max(rows$class)
  reference <- matrix(rows$estimate, classes, 2L)
  ours <- aligned(latents_effects(fit, if (robust) "robust" else "observed",
                                  if (robust) sqrt((n - 1) / n) else 1), reference)
  key <- sprintf("%s class %d", rows$indicator, rows$class)
  expect_reference(data.frame(key = key, estimate = as.vector(ours[, 1:2])),
                   data.frame(key = key, estimate = rows$estimate),
                   reference = mplus, covers = covers, key = "key",
                   quantity = sprintf("direct effects, %s", label),
                   tolerance = 0.5e-3 + 1e-6 * max(abs(rows$estimate)))
  expect_reference(data.frame(key = key, se = as.vector(ours[, 3:4])),
                   data.frame(key = key, se = rows$se),
                   reference = mplus, covers = covers, key = "key",
                   quantity = sprintf("direct-effect standard errors, %s", label),
                   tolerance = 0.5e-3 + 1e-6)
}

test_that("class-varying effects under the eight structures are Mplus 9.1.1's (ML)", {
  invisible(Map(compare_mplus, grid$dataset, grid$structure, "ML"))
})

test_that("their robust errors are Mplus 9.1.1's MLR errors", {
  invisible(lapply(structures, \(structure) compare_mplus("s2", structure, "MLR")))
})

test_that("class-varying effects under the eight structures are MoEClust's expert network", {
  skip_without_reference("MoEClust")
  invisible(Map(function(dataset, structure) {
    fit <- fits[[paste(dataset, structure)]]
    data <- datasets[[dataset]]$data
    reference <- MoEClust::MoE_clust(
      data[c("y1", "y2")], G = length(datasets[[dataset]]$shares), expert = ~ z,
      network.data = data, modelNames = structure,
      control = MoEClust::MoE_control(tol = c(1e-12, 1e-12, 1e-12),
                                      itmax = c(5000L, 1000L, 1000L), verbose = FALSE))
    theirs <- utils::tail(reference$loglik, 1L)
    quantity <- sprintf("%s log likelihood, %s expert network", dataset, structure)
    if (identical(structure, "VVE")) {
      expect_known_difference(
        fit$log_likelihood, theirs, reference = "MoEClust", covers = "lpa()",
        tolerance = 1e-8, quantity = quantity,
        reason = paste("MoEClust's VVE orientation step is not monotone and its EM stops",
                       "below the maximum; latents' log likelihood is the higher one."),
        agrees_with = "Mplus 9.1.1 and the maximum of the model's definition (this file)")
      expect_gt(fit$log_likelihood, theirs)
    } else {
      expect_reference(fit$log_likelihood, theirs, reference = "MoEClust", covers = "lpa()",
                       tolerance = 1e-8, quantity = quantity)
    }
    expect_reference(as.integer(fit$n_parameters), as.integer(reference$df),
                     reference = "MoEClust", covers = "lpa()", tolerance = 0,
                     quantity = sprintf("%s free parameters, %s expert network", dataset,
                                        structure))
  }, grid$dataset, grid$structure))
})

# The model from its definition, two indicators. theta: K - 1 class logits
# (the last class the reference), then for each class two intercepts and two
# slopes, then the log volumes, the log shapes and the angles the structure
# leaves free (one for all classes under E, one per class under V; no shape
# and no angle for a sphere, no angle for a diagonal matrix).
definition <- function(structure, data, classes) {
  letters <- strsplit(structure, "")[[1L]]
  count <- function(letter, present) if (!present) 0L else if (identical(letter, "V")) classes else 1L
  sphere <- identical(letters[[2L]], "I")
  n_volume <- count(letters[[1L]], TRUE)
  n_shape <- count(letters[[2L]], !sphere)
  n_angle <- count(letters[[3L]], !identical(letters[[3L]], "I"))
  at_volume <- classes - 1L + 4L * classes + seq_len(n_volume)
  at_shape <- max(at_volume) + seq_len(n_shape)
  at_angle <- max(c(at_volume, at_shape)) + seq_len(n_angle)
  y <- as.matrix(data[c("y1", "y2")])
  of_class <- function(values, k, none) {
    if (!length(values)) none else values[[min(k, length(values))]]
  }
  covariance <- function(theta, k) {
    volume <- exp(of_class(theta[at_volume], k, 0))
    shape <- exp(of_class(theta[at_shape], k, 0))
    angle <- of_class(theta[at_angle], k, 0)
    rotation <- matrix(c(cos(angle), sin(angle), -sin(angle), cos(angle)), 2L)
    volume * rotation %*% diag(c(shape, 1 / shape)) %*% t(rotation)
  }
  log_likelihood <- function(theta) {
    weights <- c(theta[seq_len(classes - 1L)], 0)
    weights <- weights - log(sum(exp(weights)))
    joint <- vapply(seq_len(classes), function(k) {
      regression <- theta[classes - 1L + 4L * (k - 1L) + 1:4]
      residual <- y - cbind(regression[[1L]] + regression[[3L]] * data$z,
                            regression[[2L]] + regression[[4L]] * data$z)
      sigma <- covariance(theta, k)
      weights[[k]] - log(2 * pi) - 0.5 * log(det(sigma)) -
        0.5 * rowSums((residual %*% solve(sigma)) * residual)
    }, numeric(nrow(y)))
    top <- apply(joint, 1L, max)
    sum(top + log(rowSums(exp(joint - top))))
  }
  list(log_likelihood = log_likelihood,
       slopes = classes - 1L + as.vector(outer(3:4, 4L * (seq_len(classes) - 1L), `+`)),
       pool = function(values, letter, present = TRUE) {
         if (!present) numeric() else if (identical(letter, "V")) values else mean(values)
       },
       letters = letters, sphere = sphere)
}

definition_start <- function(model, truth) {
  classes <- length(truth$shares)
  parts <- lapply(truth$covariance, function(sigma) {
    spectrum <- eigen(sigma, symmetric = TRUE)
    volume <- sqrt(prod(spectrum$values))
    c(log(volume), log(spectrum$values[[1L]] / volume),
      atan2(spectrum$vectors[2L, 1L], spectrum$vectors[1L, 1L]))
  })
  part <- function(at) vapply(parts, `[[`, numeric(1), at)
  c(log(truth$shares[-classes] / truth$shares[[classes]]),
    as.vector(t(cbind(truth$intercept, truth$slope))),
    model$pool(part(1L), model$letters[[1L]]),
    model$pool(part(2L), model$letters[[2L]], !model$sphere),
    model$pool(part(3L), model$letters[[3L]], !identical(model$letters[[3L]], "I")))
}

test_that("class-varying effects under the eight structures are the maximum of the definition", {
  invisible(Map(function(dataset, structure) {
    fit <- fits[[paste(dataset, structure)]]
    truth <- datasets[[dataset]]
    classes <- length(truth$shares)
    model <- definition(structure, truth$data, classes)
    objective <- function(theta) -model$log_likelihood(theta)
    optimum <- stats::nlminb(definition_start(model, truth), objective,
                             control = list(rel.tol = 1e-14, x.tol = 1e-12, iter.max = 5000L,
                                            eval.max = 10000L))
    label <- sprintf("%s %s", dataset, structure)
    reference <- "independent: stats::nlminb() on the model's definition"
    expect_reference(as.integer(fit$n_parameters), length(optimum$par), reference = reference,
                     covers = "lpa()", tolerance = 0,
                     quantity = sprintf("number of free parameters, %s, the definition", label))
    expect_reference(fit$log_likelihood, -optimum$objective, reference = reference,
                     covers = "lpa()", tolerance = 1e-6,
                     quantity = sprintf("log likelihood, %s, the definition", label))
    errors <- sqrt(diag(solve(stats::optimHess(optimum$par, objective))))
    theirs <- matrix(optimum$par[model$slopes], classes, 2L, byrow = TRUE)
    ours <- aligned(latents_effects(fit, "observed"), theirs)
    key <- sprintf("%s class %d", rep(c("y1", "y2"), each = classes), seq_len(classes))
    expect_reference(data.frame(key = key, estimate = as.vector(ours[, 1:2])),
                     data.frame(key = key, estimate = as.vector(theirs)),
                     reference = reference, covers = covers, key = "key", tolerance = 1e-4,
                     quantity = sprintf("direct effects, %s, the definition", label))
    expect_reference(data.frame(key = key, se = as.vector(ours[, 3:4])),
                     data.frame(key = key,
                                se = as.vector(matrix(errors[model$slopes], classes, 2L,
                                                      byrow = TRUE))),
                     reference = reference, covers = covers, key = "key", tolerance = 1e-4,
                     quantity = sprintf("direct-effect standard errors, %s, the definition",
                                        label))
  }, grid$dataset, grid$structure))
})
