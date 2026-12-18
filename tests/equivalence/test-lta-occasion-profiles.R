# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lta(n_profiles = c(...)): transition models with a different number of
# profiles at each occasion. Every occasion has its own profiles, its own
# measurement and, from each occasion to the next, a transition matrix with
# a row per profile left and a column per profile entered. Mplus is in
# test-occasion-profiles.R; here are the other layers:
#
#   independent code   the likelihood written from the definition: for each
#                      unit the sum, over every sequence of profiles, of the
#                      sequence's probability times the density of the
#                      unit's observations along it, at the fit's coef().
#   Latent GOLD 6.1    the model in wide format as a path model of one
#                      nominal latent variable per occasion
#                      (fixtures/make-occasion-profiles-latentgold.R).
#   recovery           data drawn in base R from known parameters, two
#                      designs of three seeds.
#
# Designs (equivalence/lta-occasion-profiles): a, two continuous indicators
# at three occasions, profiles 2, 3, 2, n = 600, variances free; b, the same
# with variances equal within an occasion, 15% of the occasions and 5% of
# the values missing; c, five binary indicators at two occasions, profiles
# 2, 3, n = 1500.

latentgold <- reference_fixture("fixtures/occasion-profiles-latentgold.json")
read_long <- function(design, stub, n_occasions, n_items) {
  wide <- utils::read.table(reference_data(file.path("data", "occasion-profiles",
                                                     paste0(design, ".dat"))),
                            na.strings = "-99")
  do.call(rbind, lapply(seq_len(n_occasions), function(t) {
    stats::setNames(data.frame(seq_len(nrow(wide)), t,
                               wide[(t - 1L) * n_items + seq_len(n_items)]),
                    c("id", "time", paste0(stub, seq_len(n_items))))
  }))
}
data <- list(a = read_long("a", "y", 3, 2), b = read_long("b", "y", 3, 2),
             c = read_long("c", "u", 2, 5))
sizes <- list(a = c(2L, 3L, 2L), b = c(2L, 3L, 2L), c = c(2L, 3L))
fits <- list(
  a = lta(data$a, c("y1", "y2"), id = "id", time = "time", n_profiles = sizes$a, seed = 1),
  b = lta(data$b, c("y1", "y2"), id = "id", time = "time", n_profiles = sizes$b, seed = 1,
          variance_model = "equal", missing = "fiml"),
  c = lta(data$c, paste0("u", 1:5), id = "id", time = "time", n_profiles = sizes$c, seed = 1,
          categorical = paste0("u", 1:5)))
covers <- c("lta()", "coef.latents_occasion_profiles()")
covers_fit <- c("lta()", "logLik.latents_occasion_profiles()")

# ---- the likelihood from the definition ---------------------------------------

#' Log likelihood of each unit by a sum over every sequence of profiles
#'
#' The parameters are read from a named vector by the names of coef():
#' `mean.occasion_t.profile_k.<item>`, `variance.occasion_t.profile_k.<item>`
#' (or `.shared.`), `response.occasion_t.profile_k.<item>.<level>`,
#' `initial.profile_k`, `transition.occasion_t.profile_k.to_profile_l`.
#' @param data Long data: `id`, `time` (1, 2, ...) and the indicators; a
#'   missing value contributes a factor of one.
#' @param theta The named parameters.
#' @param sizes Number of profiles at each occasion.
#' @param continuous,categorical Indicator names.
#' @return One log likelihood per unit, in order of `id`.
path_log_likelihoods <- function(data, theta, sizes, continuous = character(),
                                 categorical = character()) {
  occasions <- seq_along(sizes)
  get <- function(...) {
    name <- sprintf(...)
    stopifnot("coef() names the parameter" = all(name %in% names(theta)))
    unname(theta[name])
  }
  variance <- function(t, k, item) {
    shared <- sprintf("variance.occasion_%d.shared.%s", t, item)
    if (shared %in% names(theta)) theta[[shared]] else
      get("variance.occasion_%d.profile_%d.%s", t, k, item)
  }
  # density[[t]]: units x profiles of occasion t.
  ids <- sort(unique(data$id))
  density <- lapply(occasions, \(t) {
    rows <- data[data$time == t, ]
    rows <- rows[match(ids, rows$id), ]
    vapply(seq_len(sizes[t]), \(k) {
      gaussian <- lapply(continuous, \(item) {
        d <- stats::dnorm(rows[[item]], get("mean.occasion_%d.profile_%d.%s", t, k, item),
                          sqrt(variance(t, k, item)))
        replace(d, is.na(d), 1)
      })
      response <- lapply(categorical, \(item) {
        answer <- as.character(rows[[item]])
        d <- rep(1, length(answer))
        seen <- !is.na(answer)
        d[seen] <- get("response.occasion_%d.profile_%d.%s.%s", t, k, item, answer[seen])
        d
      })
      Reduce(`*`, c(gaussian, response), rep(1, length(ids)))
    }, numeric(length(ids)))
  })
  paths <- as.matrix(expand.grid(lapply(sizes, seq_len)))
  path_probability <- apply(paths, 1L, \(path) {
    get("initial.profile_%d", path[1L]) *
      prod(get("transition.occasion_%d.profile_%d.to_profile_%d", occasions[-length(sizes)],
               path[-length(sizes)], path[-1L]))
  })
  along <- vapply(seq_len(nrow(paths)), \(row) {
    Reduce(`*`, lapply(occasions, \(t) matrix(density[[t]], length(ids))[, paths[row, t]]))
  }, numeric(length(ids)))
  log(as.vector(matrix(along, length(ids)) %*% path_probability))
}
indicators <- list(a = list(continuous = c("y1", "y2")), b = list(continuous = c("y1", "y2")),
                   c = list(categorical = paste0("u", 1:5)))
path_log_likelihood <- function(design, fit = fits[[design]], panel = data[[design]]) {
  sum(path_log_likelihoods(panel, coef(fit), sizes[[design]],
                           continuous = indicators[[design]]$continuous %||% character(),
                           categorical = indicators[[design]]$categorical %||% character()))
}

test_that("the log likelihood is the sum over every sequence of profiles", {
  designs <- names(fits)
  # Both sides are sums of the same products of doubles in a different
  # order: 1e-10 relative.
  expect_reference(
    data.frame(design = designs,
               log_likelihood = vapply(fits, \(fit) as.numeric(logLik(fit)), numeric(1))),
    data.frame(design = designs,
               log_likelihood = vapply(designs, path_log_likelihood, numeric(1))),
    reference = "independent: sum over every sequence of profiles, base R, at coef()",
    covers = covers_fit, quantity = "log likelihood at the estimates", tolerance = 1e-10,
    measure = "relative", key = "design",
    note = "Designs a (continuous), b (continuous, equal variances, missing values) and c (binary).")
  expect_reference(
    data.frame(design = designs,
               n_units = vapply(fits, \(fit) as.numeric(nobs(fit)), numeric(1))),
    data.frame(design = designs,
               n_units = vapply(data, \(panel) length(unique(panel$id)), numeric(1))),
    reference = "independent: number of distinct units of the data, base R",
    covers = c("lta()", "nobs.latents_occasion_profiles()"), quantity = "number of units",
    tolerance = 0, key = "design")
})

test_that("the estimates are a stationary point of the path likelihood", {
  # The derivative of the path likelihood along each free direction of the
  # probabilities and in each mean and log variance, by central differences
  # (step 1e-5), is zero at a maximum. Its size is judged against the
  # curvature: a score of s with standard error e moves the estimate by
  # about s * e^2, so s * e is the distance from the maximum in standard
  # errors. 1e-4 standard errors.
  scores <- do.call(rbind, lapply(c("a", "c"), \(design) {
    fit <- fits[[design]]
    theta <- coef(fit)
    error <- sqrt(diag(vcov(fit)))
    location <- grep("^mean\\.", names(theta), value = TRUE)
    stopifnot("continuous designs have means" = design == "c" || length(location) > 0L)
    names_of <- if (design == "c") grep("^initial\\.", names(theta), value = TRUE) else location
    values <- vapply(names_of, \(name) {
      moved <- function(step) {
        shifted <- theta
        if (startsWith(name, "initial.")) {
          # Mass moved to this initial probability from the others in proportion.
          others <- setdiff(grep("^initial\\.", names(theta), value = TRUE), name)
          shifted[others] <- theta[others] * (1 - (theta[[name]] + step)) / (1 - theta[[name]])
        }
        shifted[name] <- theta[[name]] + step
        sum(path_log_likelihoods(data[[design]], shifted, sizes[[design]],
                                 continuous = indicators[[design]]$continuous %||% character(),
                                 categorical = indicators[[design]]$categorical %||% character()))
      }
      (moved(1e-5) - moved(-1e-5)) / 2e-5 * error[[name]]
    }, numeric(1))
    data.frame(parameter = paste(design, names_of), score = unname(values))
  }))
  expect_reference(scores, transform(scores, score = 0),
                   reference = "independent: central differences of the path likelihood, base R",
                   covers = c("lta()", "coef.latents_occasion_profiles()",
                              "vcov.latents_occasion_profiles()"),
                   quantity = "score times standard error at the estimates", tolerance = 1e-4,
                   key = "parameter",
                   note = "Means of design a and initial probabilities of design c; zero at a maximum.")
})

# ---- Latent GOLD --------------------------------------------------------------

# Latent GOLD's class numbers in latents' order: latents numbers the profiles
# of an occasion by the mean of the first indicator (for a binary one by the
# probability of its second category), and so does the rank of Latent GOLD's
# mean or logit of that indicator.
class_order <- function(case) {
  rows <- latentgold$measurement
  first <- rows[rows$design == case & rows$kind %in% c("mean", "logit") &
                  rows$indicator %in% c("y1", "u1"), ]
  first$profile <- as.integer(stats::ave(first$estimate, first$occasion, FUN = rank))
  first[c("occasion", "class", "profile")]
}
profile_of <- function(order, occasion, class) {
  order$profile[match(paste(occasion, class), paste(order$occasion, order$class))]
}

test_that("log likelihoods and parameter counts match Latent GOLD", {
  ours <- data.frame(design = names(fits),
                     log_likelihood = vapply(fits, \(fit) as.numeric(logLik(fit)), numeric(1)),
                     n_parameters = vapply(fits, \(fit) attr(logLik(fit), "df"), numeric(1)))
  # Both maximise the same likelihood, with no integration; Latent GOLD stops
  # at a tolerance of 1e-10 and its write file holds full precision. 2e-5
  # absolute on values of 3000 to 6000.
  expect_reference(ours[c("design", "log_likelihood")],
                   latentgold$fit[c("design", "log_likelihood")], reference = "Latent GOLD",
                   covers = covers_fit, quantity = "log likelihood, profiles differing by occasion",
                   tolerance = 2e-5, key = "design")
  expect_reference(ours[c("design", "n_parameters")],
                   latentgold$fit[c("design", "n_parameters")], reference = "Latent GOLD",
                   covers = covers_fit, quantity = "number of free parameters", tolerance = 0,
                   key = "design")
})

test_that("the initial and transition probabilities match Latent GOLD", {
  theirs <- do.call(rbind, lapply(names(fits), \(case) {
    order <- class_order(case)
    rows <- latentgold$chain[latentgold$chain$design == case, ]
    to <- profile_of(order, rows$occasion, rows$to)
    from <- profile_of(order, rows$occasion - 1L, rows$from)
    data.frame(parameter = paste(case, ifelse(
      rows$occasion == 1L, sprintf("initial.profile_%d", to),
      sprintf("transition.occasion_%d.profile_%d.to_profile_%d", rows$occasion - 1L, from, to))),
      probability = rows$probability)
  }))
  ours <- do.call(rbind, lapply(names(fits), \(case) {
    theta <- coef(fits[[case]])
    chain <- theta[grepl("^(initial|transition)\\.", names(theta))]
    data.frame(parameter = paste(case, names(chain)), probability = unname(chain))
  }))
  # 1e-5: probabilities at two maxima found to a tolerance of 1e-10.
  expect_reference(ours, theirs, reference = "Latent GOLD", covers = covers,
                   quantity = "initial and transition probabilities", tolerance = 1e-5,
                   key = "parameter")
  # The same numbers through the tables of the fit and of its summary.
  tables <- list(
    "get_results.latents_occasion_profiles()" = \(fit) get_results(fit, "transitions"),
    "as.data.frame.latents_occasion_profiles()" = \(fit) as.data.frame(fit),
    "as.data.frame.summary_latents_occasion_profiles()" = \(fit) as.data.frame(summary(fit)),
    "get_results.summary_latents_occasion_profiles()" =
      \(fit) get_results(summary(fit), "transitions"))
  moves <- theirs[grepl(" transition\\.", theirs$parameter), ]
  invisible(lapply(names(tables), \(method) {
    table <- do.call(rbind, lapply(names(fits), \(case) {
      rows <- tables[[method]](fits[[case]])
      data.frame(parameter = sprintf("%s transition.occasion_%d.profile_%d.to_profile_%d", case,
                                     rows$occasion, rows$from, rows$to),
                 probability = rows$probability)
    }))
    expect_reference(table, moves, reference = "Latent GOLD",
                     covers = c(method, if (grepl("summary", method))
                       "summary.latents_occasion_profiles()"),
                     quantity = sprintf("transition probabilities of %s", method),
                     tolerance = 1e-5, key = "parameter")
  }))
})

test_that("the measurement and its standard errors match Latent GOLD", {
  theirs <- do.call(rbind, lapply(names(fits), \(case) {
    order <- class_order(case)
    rows <- latentgold$measurement[latentgold$measurement$design == case, ]
    owner <- ifelse(is.na(rows$class), "shared",
                    sprintf("profile_%d", profile_of(order, rows$occasion, rows$class)))
    data.frame(parameter = sprintf("%s %s.occasion_%d.%s.%s", case, rows$kind, rows$occasion,
                                   owner, rows$indicator),
               kind = rows$kind, estimate = rows$estimate, se = rows$se)
  }))
  ours <- do.call(rbind, lapply(names(fits), \(case) {
    fit <- fits[[case]]
    theta <- coef(fit)
    error <- sqrt(diag(vcov(fit)))
    gaussian <- grepl("^(mean|variance)\\.", names(theta))
    # A binary indicator: the logit of its second category and, by the delta
    # method, its standard error.
    second <- grepl("^response\\..*\\.1$", names(theta))
    p <- theta[second]
    rbind(
      data.frame(parameter = sprintf("%s %s", rep(case, sum(gaussian)), names(theta)[gaussian]),
                 estimate = unname(theta[gaussian]), se = unname(error[gaussian])),
      data.frame(parameter = sprintf("%s %s", rep(case, length(p)),
                                     sub("\\.1$", "", sub("^response", "logit", names(p)))),
                 estimate = unname(stats::qlogis(p)),
                 se = unname(error[second] / (p * (1 - p)))))
  }))
  ours <- ours[match(theirs$parameter, ours$parameter), ]
  stopifnot("both sides hold the same measurement parameters" = !anyNA(ours$parameter) &&
              nrow(ours) == sum(vapply(fits, \(fit) {
                sum(grepl("^(mean|variance)\\.|^response\\..*\\.1$", names(coef(fit))))
              }, numeric(1))))
  logit <- theirs$kind == "logit"
  # 1e-5 on means and variances; 1e-4 on a logit, whose derivative in the
  # probability is 1 / (p (1 - p)), 4 to 20 on these data.
  expect_reference(ours[!logit, c("parameter", "estimate")],
                   theirs[!logit, c("parameter", "estimate")], reference = "Latent GOLD",
                   covers = covers, quantity = "means and variances by occasion",
                   tolerance = 1e-5, key = "parameter")
  expect_reference(ours[logit, c("parameter", "estimate")],
                   theirs[logit, c("parameter", "estimate")], reference = "Latent GOLD",
                   covers = covers, quantity = "logits of the binary indicators by occasion",
                   tolerance = 1e-4, key = "parameter")
  # Both invert the observed information at the same maximum: 1e-4 relative.
  expect_reference(ours[c("parameter", "se")], theirs[c("parameter", "se")],
                   reference = "Latent GOLD",
                   covers = c("lta()", "vcov.latents_occasion_profiles()"),
                   quantity = "standard errors of the measurement, observed information",
                   tolerance = 1e-4, measure = "relative", key = "parameter")
})

# ---- recovery -----------------------------------------------------------------
# Data drawn here from the model's definition (not by the package's
# simulate()). Each estimate of coef() must lie within four of its standard
# errors (observed information) of the parameter that generated the data, a
# two-sided test at about 6e-5 per parameter, fixed before the first run.
# The generating profiles of an occasion are in the order of the first
# indicator, which is latents' numbering. Of a probability distribution every
# entry but the last is compared.
recovery_designs <- list(
  continuous = list(
    label = "2 continuous indicators, profiles 2, 3, 2, n = 1000", n = 1000L,
    sizes = c(2L, 3L, 2L), items = c("y1", "y2"),
    means = list(rbind(c(-1.5, -1), c(1.5, 1)), rbind(c(-2, -2), c(0, 1.5), c(2, -0.5)),
                 rbind(c(-1, 1.5), c(1.5, -1))),
    sds = list(rbind(c(1, 0.8), c(0.7, 1)), rbind(c(0.8, 1), c(0.6, 0.9), c(1, 0.7)),
               rbind(c(0.9, 1), c(1, 0.8))),
    initial = c(0.45, 0.55),
    transitions = list(rbind(c(0.6, 0.3, 0.1), c(0.1, 0.3, 0.6)),
                       rbind(c(0.8, 0.2), c(0.5, 0.5), c(0.2, 0.8)))),
  binary = list(
    label = "5 binary indicators, profiles 2, 3, n = 2000", n = 2000L,
    sizes = c(2L, 3L), items = paste0("u", 1:5),
    yes = list(rbind(rep(0.15, 5L), rep(0.85, 5L)),
               rbind(c(0.1, 0.15, 0.1, 0.85, 0.9), c(0.5, 0.9, 0.85, 0.15, 0.1),
                     c(0.9, 0.85, 0.9, 0.9, 0.85))),
    initial = c(0.5, 0.5), transitions = list(rbind(c(0.6, 0.3, 0.1), c(0.1, 0.3, 0.6)))))

draw_rows <- function(probabilities) {
  # One category per row of a matrix of probabilities, by inversion.
  cumulative <- t(apply(probabilities, 1L, cumsum))
  1L + rowSums(stats::runif(nrow(probabilities)) > cumulative[, -ncol(cumulative), drop = FALSE])
}
draw_occasion_panel <- function(design, seed) {
  set.seed(seed)
  n <- design$n
  first <- draw_rows(matrix(design$initial, n, length(design$initial), byrow = TRUE))
  states <- Reduce(\(state, transition) draw_rows(transition[state, , drop = FALSE]),
                   design$transitions, accumulate = TRUE, init = first)
  do.call(rbind, lapply(seq_along(design$sizes), \(t) {
    state <- states[[t]]
    values <- if (is.null(design$yes)) {
      matrix(stats::rnorm(n * length(design$items), design$means[[t]][state, ],
                          design$sds[[t]][state, ]), n)
    } else {
      matrix(stats::rbinom(n * length(design$items), 1L, design$yes[[t]][state, ]), n)
    }
    data.frame(id = seq_len(n), time = t, `colnames<-`(values, design$items))
  }))
}
# The generating parameters under the names of coef().
occasion_truth <- function(design) {
  occasions <- seq_along(design$sizes)
  cells <- function(kind, values, t) {
    stats::setNames(as.vector(values),
                    sprintf("%s.occasion_%d.profile_%d.%s", kind, t, as.vector(row(values)),
                            design$items[as.vector(col(values))]))
  }
  measurement <- unlist(lapply(occasions, \(t) {
    if (is.null(design$yes)) return(c(cells("mean", design$means[[t]], t),
                                      cells("variance", design$sds[[t]]^2, t)))
    yes <- cells("response", design$yes[[t]], t)
    stats::setNames(yes, paste0(names(yes), ".1"))
  }))
  free_initial <- seq_len(design$sizes[1L] - 1L)
  moves <- unlist(lapply(seq_along(design$transitions), \(t) {
    kept <- design$transitions[[t]][, -design$sizes[t + 1L], drop = FALSE]
    stats::setNames(as.vector(kept),
                    sprintf("transition.occasion_%d.profile_%d.to_profile_%d", t,
                            as.vector(row(kept)), as.vector(col(kept))))
  }))
  c(measurement, stats::setNames(design$initial[free_initial],
                                 sprintf("initial.profile_%d", free_initial)), moves)
}

test_that("lta(n_profiles = c(...)) recovers the parameters that generated the data", {
  invisible(lapply(names(recovery_designs), \(name) {
    design <- recovery_designs[[name]]
    truth <- occasion_truth(design)
    invisible(lapply(c(301L, 302L, 303L), \(seed) {
      panel <- draw_occasion_panel(design, seed)
      fit <- if (is.null(design$yes)) {
        lta(panel, design$items, id = "id", time = "time", n_profiles = design$sizes, seed = 1)
      } else {
        lta(panel, design$items, id = "id", time = "time", n_profiles = design$sizes, seed = 1,
            categorical = design$items)
      }
      estimates <- coef(fit)
      errors <- sqrt(diag(vcov(fit)))
      stopifnot("coef() names every generating parameter" = all(names(truth) %in% names(estimates)))
      invisible(lapply(names(truth), \(parameter) {
        expect_reference(
          estimates[[parameter]], truth[[parameter]],
          reference = "independent: recovery of the parameters of data drawn in base R from the model",
          covers = covers, quantity = sprintf("%s: %s, seed %d", design$label, parameter, seed),
          tolerance = 4 * errors[[parameter]],
          note = "Four standard errors of the estimate (observed information), fixed before the run.")
      }))
    }))
  }))
})
