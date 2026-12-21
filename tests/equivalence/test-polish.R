# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# polish(): the quasi-Newton finish of a fit. Four mixtures of the package's
# own data sets are fitted at the default tolerance and polished:
#
#   srl_eei3     srl, five scales, three profiles, variances equal across
#                the classes (lpa(model = "EEI"))
#   course_vvi3  course_engagement, five indicators, three profiles with
#                their own variances (lpa(model = "VVI"))
#   esm_lca2     student_esm, eight yes/no items, two classes (lca())
#   study_reg2   study_hours, score on hours and sleep in two classes with
#                their own residual variances (mixture_regression())
#
# References:
#   mclust        the M step and E step of mclust::meEEI() and meVVI(),
#                 started at the polished fit's posterior probabilities and
#                 run until the log likelihood stops changing in double
#                 precision: a maximum is a fixed point of EM
#   independent   each model's log likelihood written here in base R from its
#                 definition, differentiated by numDeriv::grad(): the scores
#                 vanish at the polished estimates and not at the fitted ones
#   Mplus 9.1.1   the four models with tight criteria, estimates in full
#                 precision from SAVEDATA: RESULTS (fixtures/polish-mplus.json,
#                 kit equivalence/p2-polish-mplus); at the end of this file
#
# Every estimate is read from coef() as classes by quantities (means,
# variances, thresholds or coefficients, and the class share).

srl_vars <- names(latents::srl)
course_vars <- c("browse", "lectures", "forum_read", "forum_post", "attendance")
esm_items <- c("time_with_friends", "on_social_media", "tv_video_games", "listened_music",
               "sports", "walking", "reading", "part_time_job")
esm <- as.data.frame(lapply(latents::student_esm[esm_items], \(x) as.integer(x == "yes")))

fitted <- list(
  srl_eei3 = lpa(latents::srl, srl_vars, n_profiles = 3, model = "EEI", seed = 1),
  course_vvi3 = lpa(latents::course_engagement, course_vars, n_profiles = 3, model = "VVI",
                    seed = 1),
  esm_lca2 = lca(esm, esm_items, n_classes = 2, seed = 1),
  study_reg2 = mixture_regression(score ~ hours + sleep, latents::study_hours, n_classes = 2,
                                  seed = 1))
polished <- lapply(fitted, polish)

# The estimates of a fit as classes by quantities.
profile_classes <- function(fit, vars, variances) {
  theta <- coef(fit)
  profiles <- seq_len(fit$n_profiles)
  cbind(
    t(vapply(profiles, \(k) theta[sprintf("measurement.mean.profile_%d.%s", k, vars)],
             numeric(length(vars)))),
    t(vapply(profiles, \(k) {
      theta[paste0("measurement.variance.", if (variances == "shared") "shared" else
        sprintf("profile_%d", k), ".", vars)]
    }, numeric(length(vars)))),
    share = theta[sprintf("profile.probability.profile_%d.group_class_1", profiles)])
}
class_classes <- function(fit, items) {
  theta <- coef(fit)
  profiles <- seq_len(fit$n_profiles)
  # A threshold is the logit of the first category.
  cbind(t(vapply(profiles, \(k) {
    stats::qlogis(theta[sprintf("measurement.response.profile_%d.%s:0", k, items)])
  }, numeric(length(items)))),
  share = theta[sprintf("profile.probability.profile_%d.group_class_1", profiles)])
}
regression_classes <- function(fit) {
  theta <- coef(fit)
  membership <- theta[["membership.class_2.(Intercept)"]]
  cbind(t(vapply(1:2, \(k) {
    c(theta[sprintf("coefficient.class_%d.%s", k, c("hours", "sleep", "(Intercept)"))],
      exp(2 * theta[[sprintf("log_sigma.class_%d", k)]]))
  }, numeric(4))), share = c(1 - stats::plogis(membership), stats::plogis(membership)))
}

cases <- list(
  srl_eei3 = list(ours = \(fit) profile_classes(fit, srl_vars, "shared"), verb = "lpa()"),
  course_vvi3 = list(ours = \(fit) profile_classes(fit, course_vars, "profile"), verb = "lpa()"),
  # Thresholds: the logits of the first category.
  esm_lca2 = list(ours = \(fit) class_classes(fit, esm_items), verb = "lca()"),
  # Slopes of hours and sleep, the intercept and the residual variance.
  study_reg2 = list(ours = \(fit) regression_classes(fit), verb = "mixture_regression()"))

# mclust: the two profile models by mclust::meEEI() and meVVI(), the EM started
# at the polished fit's posterior probabilities and run until the log
# likelihood stops changing in double precision (tol 1e-15). EM started at a
# maximum stays there: mclust's estimates are then the polished ones. Shown:
# 1.3e-14 and 2.0e-15 after polish(); the fits before it are 2.6e-6 and
# 2.7e-5 from the same points.
test_that("the polished profile fits are the points mclust's EM stays at", {
  skip_without_reference("mclust")
  profile_cases <- list(
    list(case = "srl_eei3", data = latents::srl[srl_vars], vars = srl_vars, model = "EEI",
         variances = "shared"),
    list(case = "course_vvi3", data = latents::course_engagement[course_vars],
         vars = course_vars, model = "VVI", variances = "profile"))
  invisible(lapply(profile_cases, \(this) {
    fit <- polished[[this$case]]
    table <- as.data.frame(get_results(fit, "posteriors"))
    z <- vapply(sort(unique(table$profile)), \(k) {
      of_profile <- table[table$profile == k, ]
      of_profile$posterior[order(of_profile$row)]
    }, numeric(nrow(this$data)))
    em <- list(EEI = mclust::meEEI, VVI = mclust::meVVI)[[this$model]]
    theirs <- em(as.matrix(this$data), z = z,
                 control = mclust::emControl(tol = c(1e-15, 1e-15),
                                             itmax = c(100000L, 100000L)))
    reference <- cbind(t(theirs$parameters$mean),
                       t(apply(theirs$parameters$variance$sigma, 3L, diag)),
                       share = theirs$parameters$pro)
    ours <- profile_classes(fit, this$vars, this$variances)
    covers <- c("polish()", "lpa()")
    expect_reference(as.numeric(logLik(fit)), theirs$loglik, reference = "mclust",
                     covers = covers, tolerance = 1e-8,
                     quantity = sprintf("log likelihood of the polished fit, %s", this$case))
    expect_reference(as.vector(unname(ours)), as.vector(unname(reference)), reference = "mclust",
                     covers = covers, tolerance = 1e-10,
                     quantity = sprintf("means, variances and shares of the polished fit, %s", this$case))
    before <- max(abs(profile_classes(fitted[[this$case]], this$vars, this$variances) - reference))
    expect_gt(before, 1e5 * max(abs(ours - reference)))
  }))
})

# Independent code: each model's log likelihood written here in base R from
# its definition, on unconstrained coordinates (means and coefficients as
# they are, log variances, logits of response probabilities and of class
# shares against the last class). numDeriv::grad() differentiates it at the
# fitted and at the polished estimates: the scores vanish at a maximum, and
# at EM's stopping point they do not. Shown: largest score 1.2e-3 to 1.4e-2
# before polish(), 4.6e-9 to 4.9e-8 after it.
log_sum_exp_rows <- function(values) {
  top <- apply(values, 1L, max)
  top + log(rowSums(exp(values - top)))
}
share_logits <- function(shares) log(shares[-length(shares)] / shares[[length(shares)]])
shares_of <- function(logits) exp(c(logits, 0)) / sum(exp(c(logits, 0)))
definitions <- list(
  profiles = function(data, n_classes, shared) {
    y <- as.matrix(data)
    cells <- n_classes * ncol(y)
    # Variances equal across the classes are one coordinate each.
    spread <- if (shared) ncol(y) else cells
    list(
      point = \(matrix) {
        variances <- matrix[, ncol(y) + seq_len(ncol(y)), drop = FALSE]
        c(matrix[, seq_len(ncol(y))], log(if (shared) variances[1L, ] else variances),
          share_logits(matrix[, "share"]))
      },
      log_likelihood = \(point) {
        means <- matrix(point[seq_len(cells)], n_classes)
        variances <- matrix(exp(point[cells + seq_len(spread)]), n_classes, ncol(y),
                            byrow = shared)
        shares <- shares_of(point[-seq_len(cells + spread)])
        sum(log_sum_exp_rows(vapply(seq_len(n_classes), \(k) {
          log(shares[[k]]) + rowSums(stats::dnorm(y, rep(means[k, ], each = nrow(y)),
                                                  rep(sqrt(variances[k, ]), each = nrow(y)),
                                                  log = TRUE))
        }, numeric(nrow(y)))))
      })
  },
  classes = function(data, n_classes) {
    u <- as.matrix(data)
    cells <- n_classes * ncol(u)
    list(
      # The matrix holds the thresholds, the logits of P(item = 0).
      point = \(matrix) c(matrix[, seq_len(ncol(u))], share_logits(matrix[, "share"])),
      log_likelihood = \(point) {
        zero <- matrix(stats::plogis(point[seq_len(cells)]), n_classes)
        shares <- shares_of(point[-seq_len(cells)])
        sum(log_sum_exp_rows(vapply(seq_len(n_classes), \(k) {
          log(shares[[k]]) + u %*% log(1 - zero[k, ]) + (1 - u) %*% log(zero[k, ])
        }, numeric(nrow(u)))))
      })
  },
  regression = function(data, n_classes) {
    design <- cbind(data$hours, data$sleep, 1)
    list(
      # The matrix holds the slopes, the intercept and the residual variance.
      point = \(matrix) c(matrix[, 1:3], log(matrix[, 4L]), share_logits(matrix[, "share"])),
      log_likelihood = \(point) {
        coefficients <- matrix(point[seq_len(3L * n_classes)], n_classes)
        variances <- exp(point[3L * n_classes + seq_len(n_classes)])
        shares <- shares_of(point[-seq_len(4L * n_classes)])
        sum(log_sum_exp_rows(vapply(seq_len(n_classes), \(k) {
          log(shares[[k]]) + stats::dnorm(data$score, design %*% coefficients[k, ],
                                          sqrt(variances[[k]]), log = TRUE)
        }, numeric(nrow(data)))))
      })
  })
defined <- list(
  srl_eei3 = definitions$profiles(latents::srl[srl_vars], 3L, shared = TRUE),
  course_vvi3 = definitions$profiles(latents::course_engagement[course_vars], 3L, shared = FALSE),
  esm_lca2 = definitions$classes(esm, 2L),
  study_reg2 = definitions$regression(latents::study_hours, 2L))

test_that("the scores of the independent log likelihood vanish at the polished estimates", {
  skip_without_reference("numDeriv")
  invisible(lapply(names(cases), \(case) {
    covers <- c("polish()", cases[[case]]$verb)
    model <- defined[[case]]
    after <- model$point(cases[[case]]$ours(polished[[case]]))
    before <- model$point(cases[[case]]$ours(fitted[[case]]))
    expect_reference(as.numeric(logLik(polished[[case]])), model$log_likelihood(after),
                     reference = "independent: log likelihood from the model's definition, base R",
                     covers = covers, tolerance = 1e-10, measure = "relative",
                     quantity = sprintf("log likelihood of the polished fit, %s", case))
    scores <- numDeriv::grad(model$log_likelihood, after)
    expect_reference(scores, rep(0, length(scores)), reference = "numDeriv", covers = covers,
                     tolerance = 1e-6,
                     quantity = sprintf("scores of the independent log likelihood at the polished estimates, %s", case))
    started <- max(abs(numDeriv::grad(model$log_likelihood, before)))
    expect_gt(started, 1000 * max(abs(scores)))
    expect_gte(as.numeric(logLik(polished[[case]])), as.numeric(logLik(fitted[[case]])))
  }))
})

# ---- Mplus 9.1.1 at full precision ---------------------------------------------
#
# The four models run in Mplus with tight criteria (STARTS = 200 50,
# MCONVERGENCE 1e-10, LOGCRITERION 1e-12, RLOGCRITERION 1e-13; srl_eei3 with
# 1e-8, 1e-8 and 1e-11, since none of its 50 final runs ends under tighter
# ones in 100000 iterations), their
# estimates read from the file Mplus writes with SAVEDATA: RESULTS, which
# holds about ten significant digits (fixtures/polish-mplus.json, written by
# fixtures/make-polish-mplus.R from the kit equivalence/p2-polish-mplus). An
# Mplus threshold is the logit of the first category, and its class logits
# give the shares. The classes are matched by the nearest estimates.

mplus_polish <- reference_fixture("fixtures/polish-mplus.json")
mplus_cases <- names(cases)
polish_rows <- function(case) mplus_polish$parameters[mplus_polish$parameters$case == case, ]
polish_fit_row <- function(case) mplus_polish$fit[mplus_polish$fit$case == case, ]
variables <- sprintf("Y%d", 1:5)
mplus_quantities <- list(
  srl_eei3 = c(paste("Means", variables), paste("Variances", variables)),
  course_vvi3 = c(paste("Means", variables), paste("Variances", variables)),
  esm_lca2 = paste("Thresholds", sprintf("U%d$1", 1:8)),
  study_reg2 = c("SCORE ON HOURS", "SCORE ON SLEEP", "Intercepts SCORE",
                 "Residual Variances SCORE"))

# Mplus's rows of a case as classes by quantities, with the class shares
# from its logits (the last class the reference).
mplus_classes <- function(case) {
  rows <- polish_rows(case)
  quantities <- mplus_quantities[[case]]
  classes <- sort(unique(rows$class[rows$class != "Categorical Latent Variables"]))
  values <- t(vapply(classes, \(class) {
    of_class <- rows[rows$class == class, ]
    at <- match(quantities, paste(of_class$header, of_class$name))
    stopifnot("every quantity is printed for the class" = !anyNA(at))
    of_class$estimate[at]
  }, numeric(length(quantities))))
  logits <- rows[rows$class == "Categorical Latent Variables", ]
  cbind(values, share = shares_of(logits$estimate[order(logits$name)]))
}
# latents' classes in the order nearest Mplus's.
orders_of <- function(n) {
  if (n == 1L) return(list(1L))
  unlist(lapply(seq_len(n), \(first) {
    lapply(orders_of(n - 1L), \(rest) c(first, seq_len(n)[-first][rest]))
  }), recursive = FALSE)
}
compared <- lapply(stats::setNames(nm = mplus_cases), \(case) {
  theirs <- mplus_classes(case)
  after <- cases[[case]]$ours(polished[[case]])
  orders <- orders_of(nrow(after))
  order <- orders[[which.min(vapply(orders, \(order) sum((after[order, , drop = FALSE] - theirs)^2),
                                    numeric(1)))]]
  list(theirs = unname(theirs), polished = unname(after[order, , drop = FALSE]),
       fitted = unname(cases[[case]]$ours(fitted[[case]])[order, , drop = FALSE]),
       key = as.vector(outer(sprintf("class %d", seq_len(nrow(theirs))),
                             c(mplus_quantities[[case]], "share"), paste)))
})

test_that("the polished fits have Mplus's log likelihood and parameter count", {
  invisible(lapply(mplus_cases, \(case) {
    covers <- c("polish()", cases[[case]]$verb)
    printed <- polish_fit_row(case)
    expect_reference(as.numeric(logLik(polished[[case]])), printed$log_likelihood,
                     reference = mplus_polish, covers = covers,
                     quantity = sprintf("log likelihood of the polished fit, %s", case),
                     tolerance = 5e-4 + 1e-6)
    expect_reference(attr(logLik(polished[[case]]), "df"), printed$n_parameters,
                     reference = mplus_polish, covers = covers,
                     quantity = sprintf("free parameters of the polished fit, %s", case),
                     tolerance = 0)
  }))
})

test_that("the polished estimates are Mplus's full-precision estimates", {
  invisible(lapply(mplus_cases, \(case) {
    values <- compared[[case]]
    message(sprintf("polish %s vs Mplus: before %.3g, after %.3g", case,
                    max(abs(values$fitted - values$theirs)), max(abs(values$polished - values$theirs))))
    expect_reference(as.vector(values$polished), as.vector(values$theirs),
                     reference = mplus_polish, covers = c("polish()", cases[[case]]$verb),
                     quantity = sprintf("estimates of the polished fit, %s", case),
                     tolerance = 1e-6, key = values$key)
  }))
})
