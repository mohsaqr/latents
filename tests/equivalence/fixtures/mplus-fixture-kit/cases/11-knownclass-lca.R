# A multiple-group latent class model: Mplus TYPE = MIXTURE with
# CLASSES = g(H) c(K) and KNOWNCLASS = g (grp = 1 grp = 2 ...), the observed
# group grp as the known class g (User's Guide examples 7.21, 8.8), against
# lca(known_class = "grp"). Models of one dataset:
#   invariant:    the response probabilities equal across the groups (stated
#                 under MODEL c), the class sizes free in every group (Mplus's
#                 default c ON g) -- lca(invariance = "measurement");
#   noninvariant: the response probabilities free in every (g, c) pattern, so
#                 a separate latent class model in every group plus the
#                 multinomial term of the group -- lca(invariance = "none").
# Mplus's log likelihood and parameter count include the known class's
# multinomial term and its logits; so do latents' (../../mplus-known-class).
#
# The full case is three groups, three classes and eight binary items (2400
# units: at 1500 the non-invariant model put a class's P(u1 = 1) of the
# smallest group on its bound, where neither program gives Wald errors).
# The Mplus Demo counts a KNOWNCLASS model's dependent variables as the items
# plus H x K (probed with Mplus 9.1.1 Demo: 6 items with g(3) c(3)
# count 15, 4 items with g(2) c(2) count 8), so at most two items with g(2)
# c(2) run on it. The Demo twin is two three-category items, two groups and
# two classes (1000 units): a two-indicator latent class model is identified
# only through the known class acting as a third indicator under equal
# measurement, so the twin has the invariant model alone; its non-invariant
# model (a two-indicator latent class model in every group) is not
# identified. The comparison is written for any number of groups, classes and
# categories, so the twin exercises the invariant model's code on real Mplus
# output; the non-invariant model's comparison is checked on real output only
# when the full case returns.
#
# Conventions compared, not loosened:
# - Mplus's MLR standard errors of a single-level mixture carry no
#   small-sample factor; latents' robust errors treat every unit as its own
#   cluster, CR1 with G = n, so latents' are compared times sqrt((n - 1) / n)
#   (../../mplus-known-class). The known-class logits are the exception:
#   latents gives the group proportions the multinomial covariance
#   (diag(q) - q q') / n, whose logit errors sqrt(1 / n_h + 1 / n_H) are Mplus's
#   MLR errors exactly (the sandwich of a saturated multinomial is its
#   information), so they are compared as they are.
# - Mplus prints cumulative-logit thresholds, logit(P(u <= j-th category)),
#   and multinomial class logits; latents reports probabilities with the
#   covariance of their estimates (vcov()). The logit-scale errors follow by
#   the delta method from that covariance, exactly to first order (a sandwich
#   covariance transforms with the Jacobian of the reparametrisation).

make_case <- function(size = c("full", "demo")) {
  size <- match.arg(size)
  full <- identical(size, "full")
  n <- if (full) 2400L else 1000L
  n_known <- if (full) 3L else 2L
  n_classes <- if (full) 3L else 2L
  n_items <- if (full) 8L else 2L
  items <- paste0("u", seq_len(n_items))
  group_shares <- if (full) c(0.40, 0.35, 0.25) else c(0.55, 0.45)
  # P(c | g): the groups differ in which class dominates.
  class_shares <- if (full) rbind(c(0.55, 0.30, 0.15), c(0.25, 0.50, 0.25), c(0.20, 0.25, 0.55)) else
    rbind(c(0.7, 0.3), c(0.3, 0.7))
  # Response probabilities: one items x categories matrix per class, equal in
  # every group. u1 orders the classes (the pairing key).
  responses <- if (full) {
    yes <- list(c(0.90, 0.85, 0.80, 0.85), c(0.50, 0.80, 0.20, 0.70), c(0.10, 0.20, 0.15, 0.25))
    lapply(yes, \(p) { p <- rep_len(p, n_items); cbind(1 - p, p) })
  } else {
    list(rbind(c(0.2, 0.2, 0.6), c(0.1, 0.15, 0.75)), rbind(c(0.7, 0.2, 0.1), c(0.6, 0.3, 0.1)))
  }

  simulate <- function() {
    with_seed(111L, {
      grp <- sample(seq_len(n_known), n, replace = TRUE, prob = group_shares)
      class <- vapply(grp, \(h) sample(seq_len(n_classes), 1L, prob = class_shares[h, ]), integer(1))
      values <- vapply(seq_len(n_items), \(j) {
        cumulative <- t(vapply(class, \(k) cumsum(responses[[k]][j, ]), numeric(ncol(responses[[1]]))))
        as.integer(rowSums(stats::runif(n) > cumulative))
      }, integer(n))
      colnames(values) <- items
      data.frame(grp = grp, values)
    })
  }

  model <- function(invariant) {
    thresholds <- sprintf("[%s$%d-%s$%d];", items[1], seq_len(ncol(responses[[1]]) - 1L),
                          items[n_items], seq_len(ncol(responses[[1]]) - 1L))
    measurement <- if (invariant) {
      c("MODEL c:", unlist(lapply(seq_len(n_classes), \(k) c(sprintf("%%c#%d%%", k), thresholds))))
    } else {
      patterns <- expand.grid(k = seq_len(n_classes), h = seq_len(n_known))
      unlist(lapply(seq_len(nrow(patterns)), \(i)
        c(sprintf("%%g#%d.c#%d%%", patterns$h[i], patterns$k[i]), thresholds)))
    }
    \(names) {
      input <- mplus_input(
        title = sprintf("%s, %s, g(%d) c(%d)", if (full) "knownclass-lca" else "knownclass-lca-small",
                        if (invariant) "measurement invariant" else "measurement free by group",
                        n_known, n_classes),
        names = names, use = items,
        variable = c(sprintf("CATEGORICAL = %s-%s;", items[1], items[n_items]),
                     sprintf("CLASSES = g(%d) c(%d);", n_known, n_classes),
                     sprintf("KNOWNCLASS = g (%s);",
                             paste(sprintf("grp = %d", seq_len(n_known)), collapse = " "))),
        analysis = c("TYPE = MIXTURE;", "ESTIMATOR = MLR;",
                     if (invariant) "STARTS = 200 50;" else "STARTS = 400 100;",
                     "PROCESSORS = 1;",
                     # Converge past Mplus's defaults so its estimates sit at the
                     # maximum to more than the printed digits (README).
                     "LOGCRITERION = 0.0000000001;", "RLOGCRITERION = 0.000000000001;",
                     "MCONVERGENCE = 0.000000001;", "MITERATIONS = 5000;"),
        model = c("%OVERALL%", "c ON g;", measurement),
        output = "TECH1")
      # MODEL c: is a command of its own, not a MODEL line.
      sub("^    (MODEL c:)$", "\\1", input)
    }
  }

  fit <- function(data) {
    # tol = 1e-14, as in ../../mplus-known-class: at 1e-10 the invariant twin
    # stopped 3.2e-5 (a threshold) short of Mplus's saved estimates, at 1e-14
    # within 1.8e-7.
    one <- \(invariance) latents::lca(data, items, n_classes = n_classes, known_class = "grp",
                                      invariance = invariance, n_starts = 50, seed = 1,
                                      tol = 1e-14, max_iter = 20000)
    fits <- list(invariant = one("measurement"))
    if (full) fits$noninvariant <- one("none")
    fits
  }

  compare <- function(outputs, fits, data) {
    do.call(rbind, lapply(names(fits), \(name) compare_known(outputs[[name]], fits[[name]], data,
                                                             name, items)))
  }

  models <- list(invariant = model(TRUE))
  if (full) models$noninvariant <- model(FALSE)
  mplus_fixture(
    id = if (full) "knownclass-lca" else "knownclass-lca-small",
    title = sprintf(paste("Multiple-group LCA (KNOWNCLASS, MLR), g(%d) c(%d), %d %s items,",
                          "measurement invariant%s"), n_known, n_classes, n_items,
                    if (full) "binary" else "three-category", if (full) " and free by group" else ""),
    covers = c("lca(known_class =, invariance = \"measurement\")",
               if (full) "lca(known_class =, invariance = \"none\")",
               "parameter_inference(vcov_type = \"robust\") and vcov() of a known-class fit",
               "get_results(fit, \"information_criteria\" / \"profile_probabilities\")"),
    demo = !full, data = simulate, models = models, fit = fit, compare = compare)
}

# One model: fit summary; thresholds and response probabilities with robust
# errors; the logits of c ON g and of g with robust errors; P(c | g); the
# latent class pattern proportions.
compare_known <- function(output, fit, data, name, items) {
  n <- nrow(data)
  cr0 <- sqrt((n - 1) / n)
  basis_se <- "printed; MLR has no small-sample factor: latents' CR1 (G = n) times sqrt((n - 1) / n)"
  summary <- mplus_summary(output)
  criteria <- latents::get_results(fit, "information_criteria")
  ours <- as.data.frame(latents::parameter_inference(fit, vcov_type = "robust"))
  covariance <- stats::vcov(fit, vcov_type = "robust")
  stopifnot("one covariance row per estimate" = nrow(covariance) == nrow(ours),
            "the covariance is the inference's" =
              isTRUE(all.equal(sqrt(diag(covariance)), ours$standard_error, check.attributes = FALSE)))
  levels <- as.character(sort(unique(data$grp)))
  n_known <- length(levels)
  n_classes <- fit$n_profiles
  shared <- identical(fit$invariance, "measurement")
  # Mplus's class label "C#k" (shared measurement) or "h.k" (a pattern):
  # known class h (NA when shared) and class k.
  parse_class <- \(label) {
    pattern <- grepl("^[0-9]+[.][0-9]+$", label)
    data.frame(h = ifelse(pattern, as.integer(sub("[.].*$", "", label)), NA_integer_),
               k = as.integer(ifelse(pattern, sub("^.*[.]", "", label), sub("^C#", "", label))))
  }

  # latents' response rows of item, class (profile) and known class h (NA: shared).
  response_rows <- \(item, profile, h) {
    hit <- which(ours$parameter == "response" & startsWith(ours$term, paste0(item, ":")) &
                   ours$outcome == profile &
                   (if (is.na(h)) is.na(ours$known_class) else ours$known_class %in% levels[h]))
    values <- as.numeric(sub("^.*:", "", ours$term[hit]))
    hit[order(values)]
  }
  # The j-th cumulative logit of an item and its gradient in latents' estimates.
  threshold <- \(item, profile, h, j) {
    hit <- response_rows(item, profile, h)[seq_len(j)]
    s <- sum(ours$estimate[hit])
    gradient <- numeric(nrow(ours))
    gradient[hit] <- 1 / (s * (1 - s))
    list(estimate = stats::qlogis(s), gradient = gradient)
  }
  wald <- \(term) sqrt(drop(crossprod(term$gradient, covariance %*% term$gradient)))

  theirs <- output$parameters$unstandardized
  thresholds <- theirs[theirs$paramHeader == "Thresholds", ]
  thresholds <- cbind(thresholds, parse_class(thresholds$LatentClass))
  thresholds$item <- tolower(sub("\\$[0-9]+$", "", thresholds$param))
  thresholds$j <- as.integer(sub("^.*\\$", "", thresholds$param))
  stopifnot("Mplus prints the measurement once per class (shared) or per pattern (free)" =
              identical(shared, all(is.na(thresholds$h))))

  # Pair classes by u1's first threshold, in every known class when free.
  scopes <- if (shared) NA_integer_ else seq_len(n_known)
  pairs <- lapply(scopes, \(h) {
    key <- thresholds[thresholds$item == items[1] & thresholds$j == 1L &
                        (if (is.na(h)) is.na(thresholds$h) else thresholds$h %in% h), ]
    ours_key <- vapply(seq_len(n_classes), \(k)
      threshold(items[1], sprintf("profile_%d", k), h, 1L)$estimate, numeric(1))
    pair_classes(stats::setNames(key$est, key$k), stats::setNames(ours_key, seq_len(n_classes)))
  })
  # latents' profile for Mplus class k in known class h.
  profile <- \(h, k) {
    found <- pairs[[if (shared) 1L else h]]
    sprintf("profile_%d", found[[as.character(k)]])
  }
  where <- \(h) if (is.na(h)) "" else sprintf(", g = %d", h)

  fit_rows <- rbind(
    compare_rows(sprintf("%s, log likelihood", name), summary[["log_likelihood"]],
                 criteria$log_likelihood, decimals = 3),
    compare_rows(sprintf("%s, free parameters", name), summary[["parameters"]],
                 criteria$n_parameters, decimals = 0),
    compare_rows(sprintf("%s, %s", name, c("AIC", "BIC", "sample-size adjusted BIC")),
                 c(output$summaries$AIC, output$summaries$BIC, output$summaries$aBIC),
                 c(criteria$aic, criteria$bic, criteria$sabic), decimals = 3))

  threshold_rows <- lapply(seq_len(nrow(thresholds)), \(i) {
    row <- thresholds[i, ]
    h <- if (shared) NA_integer_ else row$h
    term <- threshold(row$item, profile(h, row$k), h, row$j)
    label <- sprintf("%s, class %d%s, threshold %s$%d", name, row$k, where(h), row$item, row$j)
    rbind(compare_rows(label, row$est, term$estimate, decimals = 3),
          compare_rows(paste(label, "robust SE"), row$se, cr0 * wald(term), decimals = 3,
                       basis = paste(basis_se, "and the delta method")))
  })

  probabilities <- mplus_probability_scale(output$output)
  probability_rows <- lapply(seq_len(nrow(probabilities)), \(i) {
    row <- probabilities[i, ]
    h <- if (shared) NA_integer_ else row$h
    hit <- response_rows(row$item, profile(h, row$k), h)[row$category]
    stopifnot("one latents probability per Mplus category" = length(hit) == 1L && !is.na(hit))
    label <- sprintf("%s, class %d%s, P(%s = category %d)", name, row$k, where(h), row$item,
                     row$category)
    rbind(compare_rows(label, row$est, ours$estimate[hit], decimals = 3),
          compare_rows(paste(label, "robust SE"), row$se, cr0 * ours$standard_error[hit],
                       decimals = 3, basis = basis_se))
  })

  # Class logits. Mplus: [c#k] in the last group, c#k ON g#h the shift of
  # group h, [g#h]; the last class and the last group are the references.
  size_row <- \(h, k) {
    hit <- which(ours$parameter == "probability" & ours$level == "profile" &
                   ours$known_class %in% levels[h] & ours$outcome == profile(h, k))
    stopifnot("one latents class size" = length(hit) == 1L)
    hit
  }
  group_row <- \(h) {
    hit <- which(ours$parameter == "probability" & ours$level == "known_class" &
                   ours$outcome == levels[h])
    stopifnot("one latents group proportion" = length(hit) == 1L)
    hit
  }
  logit <- \(numerator, denominator) {
    gradient <- numeric(nrow(ours))
    gradient[numerator] <- 1 / ours$estimate[numerator]
    gradient[denominator] <- gradient[denominator] - 1 / ours$estimate[denominator]
    list(estimate = log(ours$estimate[numerator] / ours$estimate[denominator]), gradient = gradient)
  }
  difference <- \(a, b) list(estimate = a$estimate - b$estimate, gradient = a$gradient - b$gradient)
  pick <- \(header, param) {
    hit <- theirs[theirs$paramHeader == header & theirs$param == param, ]
    stopifnot("one Mplus logit" = nrow(hit) == 1L)
    hit
  }
  class_logit <- \(h, k) logit(size_row(h, k), size_row(h, n_classes))
  logit_rows <- lapply(seq_len(n_classes - 1L), \(k) {
    intercept <- class_logit(n_known, k)
    mplus_intercept <- pick("Means", sprintf("C#%d", k))
    slopes <- lapply(seq_len(n_known - 1L), \(h) {
      slope <- difference(class_logit(h, k), intercept)
      mplus_slope <- pick(sprintf("C#%d.ON", k), sprintf("G#%d", h))
      rbind(compare_rows(sprintf("%s, c#%d ON g#%d", name, k, h), mplus_slope$est, slope$estimate,
                         decimals = 3),
            compare_rows(sprintf("%s, c#%d ON g#%d robust SE", name, k, h), mplus_slope$se,
                         cr0 * wald(slope), decimals = 3,
                         basis = paste(basis_se, "and the delta method")))
    })
    rbind(compare_rows(sprintf("%s, [c#%d]", name, k), mplus_intercept$est, intercept$estimate,
                       decimals = 3),
          compare_rows(sprintf("%s, [c#%d] robust SE", name, k), mplus_intercept$se,
                       cr0 * wald(intercept), decimals = 3,
                       basis = paste(basis_se, "and the delta method")),
          do.call(rbind, slopes))
  })
  known_rows <- lapply(seq_len(n_known - 1L), \(h) {
    term <- logit(group_row(h), group_row(n_known))
    mplus_mean <- pick("Means", sprintf("G#%d", h))
    rbind(compare_rows(sprintf("%s, [g#%d]", name, h), mplus_mean$est, term$estimate, decimals = 3),
          compare_rows(sprintf("%s, [g#%d] SE", name, h), mplus_mean$se, wald(term), decimals = 3,
                       basis = "printed; multinomial errors, equal to MLR's"))
  })

  # P(c | g) as Mplus prints it (LATENT TRANSITION PROBABILITIES), and the
  # latent class pattern proportions from the estimated model, as count / n:
  # the count carries five decimals of a number n times larger (case
  # twolevel-mixture).
  transition <- mplus_known_transitions(output$output, n_known, n_classes)
  conditional_rows <- lapply(seq_len(n_known), \(h)
    compare_rows(sprintf("%s, P(c = %d | g = %d)", name, seq_len(n_classes), h), transition[h, ],
                 vapply(seq_len(n_classes), \(k) ours$estimate[size_row(h, k)], numeric(1)),
                 decimals = 3))
  patterns <- mplus_pattern_counts(output$output)
  pattern_rows <- compare_rows(
    sprintf("%s, pattern (g = %d, c = %d) proportion (model, count / n)", name, patterns$h, patterns$k),
    patterns$count / n,
    vapply(seq_len(nrow(patterns)), \(i) ours$estimate[group_row(patterns$h[i])] *
             ours$estimate[size_row(patterns$h[i], patterns$k[i])], numeric(1)),
    decimals = 5)

  rbind(fit_rows, do.call(rbind, threshold_rows), do.call(rbind, probability_rows),
        do.call(rbind, logit_rows), do.call(rbind, known_rows), do.call(rbind, conditional_rows),
        pattern_rows)
}

# RESULTS IN PROBABILITY SCALE, read from the output text: one row per class
# block ("Latent Class C#k" when the measurement is shared, "Latent Class
# Pattern h k" when free), item (lower case) and category (1, 2, ...), with
# est and se.
mplus_probability_scale <- function(lines) {
  start <- grep("^RESULTS IN PROBABILITY SCALE", lines)
  stopifnot("the output has a probability-scale section" = length(start) == 1L)
  end <- start + grep("^[A-Z][A-Z ]+[A-Z]$", lines[-seq_len(start)])[1L]
  section <- lines[start:end]
  heading <- grepl("^Latent Class (C#[0-9]+|Pattern [0-9]+ [0-9]+)\\s*$", section)
  label <- Reduce(\(previous, i) if (heading[i]) trimws(sub("^Latent Class ", "", section[i])) else
    previous, seq_along(section), accumulate = TRUE, "")[-1L]
  item_line <- grepl("^ [A-Z][A-Z0-9_]*\\s*$", section)
  item <- Reduce(\(previous, i) if (item_line[i]) trimws(section[i]) else previous,
                 seq_along(section), accumulate = TRUE, "")[-1L]
  rows <- grepl("^\\s+Category [0-9]+\\s", section)
  fields <- strsplit(trimws(section[rows]), "\\s+")
  pattern <- grepl("^Pattern", label[rows])
  numbers <- strsplit(sub("^(Pattern |C#)", "", label[rows]), " ")
  data.frame(h = ifelse(pattern, as.integer(vapply(numbers, `[`, "", 1L)), NA_integer_),
             k = as.integer(vapply(numbers, \(x) x[length(x)], "")),
             item = tolower(item[rows]),
             category = vapply(fields, \(f) as.integer(f[2L]), integer(1)),
             est = vapply(fields, \(f) as.numeric(f[3L]), numeric(1)),
             se = vapply(fields, \(f) as.numeric(f[4L]), numeric(1)))
}

# LATENT TRANSITION PROBABILITIES BASED ON THE ESTIMATED MODEL, G classes
# (rows) by C classes (columns): an H x K matrix.
mplus_known_transitions <- function(lines, n_known, n_classes) {
  heading <- grep("^LATENT TRANSITION PROBABILITIES BASED ON THE ESTIMATED MODEL$", lines)[1]
  stopifnot("the output has P(c | g)" = !is.na(heading))
  title <- grep("^  G Classes \\(Rows\\) by C Classes \\(Columns\\)$", lines)
  title <- title[title > heading][1]
  body <- lines[title + 3L + seq_len(n_known)]
  values <- do.call(rbind, lapply(strsplit(trimws(body), " +"), \(cell) as.numeric(cell[-1])))
  stopifnot("an H x K table" = identical(dim(values), as.integer(c(n_known, n_classes))))
  values
}

# FINAL CLASS COUNTS AND PROPORTIONS FOR THE LATENT CLASS PATTERNS BASED ON
# THE ESTIMATED MODEL: h, k, count, proportion.
mplus_pattern_counts <- function(lines) {
  start <- grep("^FINAL CLASS COUNTS AND PROPORTIONS FOR THE LATENT CLASS PATTERNS$", lines)
  start <- start[lines[start + 1L] == "BASED ON THE ESTIMATED MODEL"][1]
  stopifnot("the output has the model-estimated pattern counts" = !is.na(start))
  block <- lines[(start + 2L):length(lines)]
  block <- block[seq_len(match(TRUE, grepl("^[A-Z]", block)) - 1L)]
  cells <- strsplit(trimws(grep("^ +[0-9]+ +[0-9]+ +[0-9.]+ +[0-9.]+$", block, value = TRUE)), " +")
  data.frame(h = as.integer(vapply(cells, `[`, "", 1L)), k = as.integer(vapply(cells, `[`, "", 2L)),
             count = as.numeric(vapply(cells, `[`, "", 3L)),
             proportion = as.numeric(vapply(cells, `[`, "", 4L)))
}

cases <- list(make_case("full"), make_case("demo"))
