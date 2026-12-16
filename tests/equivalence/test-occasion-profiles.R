# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Transition models with a different number of profiles at each occasion
# (LTA-14), lta(n_profiles = c(...)), against Mplus with one class variable
# per occasion. fixtures/occasion-profiles-mplus.json holds the full Mplus
# 9.1.1 runs of equivalence/lta-occasion-profiles, whose README fixes the
# designs and the tolerances.

mplus <- reference_fixture("fixtures/occasion-profiles-mplus.json")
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
fits <- list(
  a = lta(data$a, c("y1", "y2"), id = "id", time = "time", n_profiles = c(2, 3, 2), seed = 1),
  b = lta(data$b, c("y1", "y2"), id = "id", time = "time", n_profiles = c(2, 3, 2), seed = 1,
          variance_model = "equal", missing = "fiml"),
  c = lta(data$c, paste0("u", 1:5), id = "id", time = "time", n_profiles = c(2, 3), seed = 1,
          categorical = paste0("u", 1:5)))

# Mplus's class numbers in latents' order: by the first indicator.
class_order <- function(case) {
  first <- subset(mplus$measurement, design == case &
                    section %in% c("Means", "Thresholds") &
                    grepl("^[YU][0-9]1(\\$1)?$", parameter))
  key <- ifelse(first$section == "Means", first$estimate, -first$estimate)
  first$occasion <- as.integer(substr(first$class, 2L, 2L))
  first$profile <- stats::ave(key, first$occasion, FUN = rank)
  first[c("class", "occasion", "profile")]
}

test_that("log likelihoods and parameter counts match Mplus", {
  ours <- do.call(rbind, lapply(names(fits), function(design) {
    data.frame(design = design, log_likelihood = as.numeric(logLik(fits[[design]])),
               n_parameters = attr(logLik(fits[[design]]), "df"))
  }))
  expect_reference(ours[c("design", "log_likelihood")], mplus$fit[c("design", "log_likelihood")],
                   reference = mplus, covers = "lta()", tolerance = 2e-3, key = "design",
                   quantity = "log likelihood, profiles differing by occasion")
  expect_equal(ours$n_parameters, mplus$fit$n_parameters)
})

test_that("the measurement and its standard errors match Mplus", {
  for (design in names(fits)) {
    fit <- fits[[design]]
    order <- class_order(design)
    theirs <- mplus$measurement[mplus$measurement$design == design, ]
    theirs$occasion <- substr(theirs$parameter, 2L, 2L)
    # A variance every class shares stands under no class.
    theirs$profile <- ifelse(is.na(theirs$class), "shared",
                             order$profile[match(theirs$class, order$class)])
    theirs$indicator <- sub("^([YU])[0-9]([0-9]).*$", "\\1\\2", theirs$parameter) |> tolower()
    theirs$key <- paste(theirs$section, theirs$occasion, theirs$profile, theirs$indicator)
    ours <- if (design == "c") {
      table <- subset(get_results(fit, "responses"), category == "0")
      p <- table$probability
      data.frame(key = paste("Thresholds", table$occasion, table$profile, table$indicator),
                 estimate = stats::qlogis(p), se = table$standard_error / (p * (1 - p)))
    } else {
      table <- get_results(fit, "profiles")
      rbind(data.frame(key = paste("Means", table$occasion, table$profile, table$indicator),
                       estimate = table$mean, se = table$standard_error),
            unique(data.frame(key = paste("Variances", table$occasion,
                                          if (design == "b") "shared" else table$profile,
                                          table$indicator),
                              estimate = table$variance, se = table$variance_standard_error)))
    }
    expect_setequal(ours$key, theirs$key)
    theirs <- theirs[match(ours$key, theirs$key), ]
    expect_reference(ours[c("key", "estimate")], theirs[c("key", "estimate")], reference = mplus,
                     covers = "lta()", tolerance = 2e-3, key = "key",
                     quantity = sprintf("measurement by occasion, design %s", design))
    # 2e-3, or 2% where that is larger.
    expect_true(all(abs(ours$se - theirs$se) <= pmax(2e-3, 0.02 * theirs$se)))
  }
})

test_that("the initial and transition probabilities and their standard errors match Mplus", {
  for (design in names(fits)) {
    fit <- fits[[design]]
    order <- class_order(design)
    sizes <- as.integer(table(order$occasion))
    # latents' profile that Mplus calls class k of the variable at occasion t.
    profile_of <- function(t, k) order$profile[match(sprintf("C%d#%d", t, k), order$class)]
    logits <- mplus$logits[mplus$logits$design == design, ]
    outcome <- ifelse(logits$section == "Means", logits$parameter, sub(" .*$", "", logits$section))
    t <- as.integer(substr(outcome, 2L, 2L))
    k <- as.integer(substr(outcome, 4L, 4L))
    origin <- ifelse(logits$section == "Means", NA, as.integer(substr(logits$parameter, 4L, 4L)))
    name <- function(t, from, to) ifelse(
      t == 1L, sprintf("initial.profile_%d", profile_of(1L, to)),
      sprintf("transition.occasion_%d.profile_%d.to_profile_%d", t - 1L,
              profile_of(pmax(t - 1L, 1L), from), profile_of(t, to)))
    last <- sizes[t]
    before <- sizes[pmax(t - 1L, 1L)]
    # A mean is the logit out of the last class; a slope the difference from it.
    log_ratio <- function(theta, from) {
      log(theta[name(t, from, k)]) - log(theta[name(t, from, last)])
    }
    transform <- function(theta) {
      base <- log_ratio(theta, before)
      unname(ifelse(is.na(origin), base, log_ratio(theta, ifelse(is.na(origin), before, origin)) - base))
    }
    theta <- coef(fit)
    jacobian <- vapply(seq_along(theta), function(j) {
      step <- replace(numeric(length(theta)), j, 1e-6)
      (transform(theta + step) - transform(theta - step)) / 2e-6
    }, numeric(nrow(logits)))
    se <- sqrt(diag(jacobian %*% vcov(fit) %*% t(jacobian)))
    key <- paste(logits$section, logits$parameter)
    expect_reference(data.frame(key = key, estimate = transform(theta)),
                     data.frame(key = key, estimate = logits$estimate), reference = mplus,
                     covers = "lta()", tolerance = 2e-3, key = "key",
                     quantity = sprintf("logits of the class variables, design %s", design))
    expect_true(all(abs(se - logits$se) <= pmax(2e-3, 0.02 * logits$se)))
  }
})

test_that("equal numbers of profiles are the occasion-specific model of the released engine", {
  own <- lta(data$a, c("y1", "y2"), id = "id", time = "time", n_profiles = c(2, 2, 2), seed = 1)
  released <- lta(data$a, c("y1", "y2"), id = "id", time = "time", n_profiles = 2, seed = 1,
                  transitions = "occasion", measurement = "occasion")
  expect_equal(as.numeric(logLik(own)), as.numeric(logLik(released)), tolerance = 1e-5 / 6281)
  expect_identical(attr(logLik(own), "df"), attr(logLik(released), "df"))
})
