# Three-level models, multilpa(cluster = ) and multilca(cluster = ): the cases
# of the kit equivalence/three-level (make-data.R there draws the data, base R
# with fixed seeds), each fitted once a session.
#   p222  y1, y2 continuous, variances by profile; 2 profiles, 2 group classes,
#         2 cluster classes; 60 clusters of 5 groups of 4 rows
#   c222  u1, u2, u3 binary; 2, 2, 2; 80 clusters of 5 groups of 4 rows
#   p322  y1, y2, y3 continuous, one variance an indicator; 3, 2, 2; 80
#         clusters of 3 to 7 groups of 2 to 6 rows
#   m232  y1, y2 continuous, u1 binary, u2 with three categories; 2 profiles,
#         3 group classes, 2 cluster classes; 90 clusters of 4 to 8 groups of
#         3 to 6 rows

three_level_cases <- list(
  p222 = list(vars = c("y1", "y2"), categorical = character(), classes = c(2L, 2L, 2L),
              variance_model = "varying"),
  c222 = list(vars = c("u1", "u2", "u3"), categorical = c("u1", "u2", "u3"),
              classes = c(2L, 2L, 2L), variance_model = "varying"),
  p322 = list(vars = c("y1", "y2", "y3"), categorical = character(), classes = c(3L, 2L, 2L),
              variance_model = "equal"),
  m232 = list(vars = c("y1", "y2", "u1", "u2"), categorical = c("u1", "u2"),
              classes = c(2L, 3L, 2L), variance_model = "varying"))

three_level_data <- function(case) {
  utils::read.csv(reference_data(sprintf("data/three-level-%s.csv", case)))
}

# The fit of a case, at a tolerance that leaves the estimates within 1e-6 of
# the maximum; the all-categorical case goes through multilca().
three_level_fit <- local({
  made <- list()
  function(case) {
    if (is.null(made[[case]])) {
      spec <- three_level_cases[[case]]
      data <- three_level_data(case)
      common <- list(id = "group", cluster = "cluster", n_profiles = spec$classes[[1L]],
                     n_group_classes = spec$classes[[2L]],
                     n_cluster_classes = spec$classes[[3L]], n_starts = 20L, seed = 1L,
                     tol = 1e-12, max_iter = 20000L)
      made[[case]] <<- if (identical(spec$categorical, spec$vars)) {
        do.call(multilca, c(list(data, spec$vars), common))
      } else {
        do.call(multilpa, c(list(data, spec$vars, categorical = spec$categorical,
                                 variance_model = spec$variance_model), common))
      }
    }
    made[[case]]
  }
})

three_level_orders <- function(k) {
  if (k == 1L) return(list(1L))
  do.call(c, lapply(seq_len(k), \(first) {
    lapply(three_level_orders(k - 1L), \(rest) c(first, setdiff(seq_len(k), first)[rest]))
  }))
}

# The order of `ours` (one row a class) nearest to `theirs` (one row a class):
# element c is the row of `ours` that is their class c.
three_level_match <- function(ours, theirs) {
  orders <- three_level_orders(nrow(theirs))
  distance <- vapply(orders, \(order) sum((ours[order, , drop = FALSE] - theirs)^2), numeric(1))
  orders[[which.min(distance)]]
}

# ---- The model written out in base R, apart from the package's code --------
# Rows i in groups j in clusters c; cluster class m with probability omega_m,
# group class h given m with probability tau_mh, profile k given h with
# probability pi_hk, indicators independent given the profile. A missing
# value contributes no factor.

# The parameters of a fit as plain arrays, read from its tables.
three_level_parameters <- function(fit) {
  tables <- get_results(fit, "all")
  number <- function(labels) as.integer(sub(".*_", "", labels))
  profiles <- as.data.frame(tables$profiles)
  responses <- as.data.frame(tables$responses)
  pi <- as.data.frame(tables$profile_probabilities)
  tau <- as.data.frame(tables$group_class_probabilities)
  omega <- as.data.frame(tables$cluster_classes)
  fill <- function(rows, columns, values, n_rows, n_columns) {
    result <- matrix(NA_real_, n_rows, n_columns)
    result[cbind(rows, columns)] <- values
    result
  }
  continuous <- unique(profiles$indicator)
  list(
    continuous = continuous, categorical = unique(responses$indicator),
    means = fill(number(profiles$profile), match(profiles$indicator, continuous),
                 profiles$mean, fit$n_profiles, length(continuous)),
    variances = fill(number(profiles$profile), match(profiles$indicator, continuous),
                     profiles$variance, fit$n_profiles, length(continuous)),
    responses = lapply(split(responses, factor(responses$indicator, unique(responses$indicator))),
                       \(item) {
                         categories <- unique(item$category)
                         table <- fill(number(item$profile), match(item$category, categories),
                                       item$probability, fit$n_profiles, length(categories))
                         colnames(table) <- categories
                         table
                       }),
    pi = fill(number(pi$group_class), number(pi$profile), pi$probability,
              fit$n_group_classes, fit$n_profiles),
    tau = fill(number(tau$cluster_class), number(tau$group_class), tau$probability,
               fit$n_cluster_classes, fit$n_group_classes),
    omega = omega$probability[order(number(omega$cluster_class))])
}

# Density of every row under every profile: rows by profiles.
three_level_row_density <- function(data, p) {
  vapply(seq_len(nrow(p$pi) * 0L + ncol(p$pi)), function(k) {
    gaussian <- vapply(seq_along(p$continuous), function(v) {
      y <- data[[p$continuous[[v]]]]
      ifelse(is.na(y), 1, stats::dnorm(y, p$means[k, v], sqrt(p$variances[k, v])))
    }, numeric(nrow(data)))
    nominal <- vapply(p$categorical, function(item) {
      u <- as.character(data[[item]])
      ifelse(is.na(u), 1, p$responses[[item]][k, match(u, colnames(p$responses[[item]]))])
    }, numeric(nrow(data)))
    apply(cbind(gaussian, nominal), 1L, prod)
  }, numeric(nrow(data)))
}

# For every group and group class, the density of the group's rows: the
# product over its rows of the mixture over profiles.
three_level_group_density <- function(data, p) {
  mixed <- three_level_row_density(data, p) %*% t(p$pi)
  group <- match(paste(data$cluster, data$group), unique(paste(data$cluster, data$group)))
  list(density = exp(rowsum(log(mixed), group, reorder = TRUE)), group = group,
       cluster_of_group = data$cluster[!duplicated(group)], mixed = mixed)
}

# The log likelihood: clusters are independent; within a cluster the sum over
# its class of the product over its groups of the sum over their class.
three_level_log_likelihood <- function(data, p) {
  groups <- three_level_group_density(data, p)
  by_cluster_class <- exp(rowsum(log(groups$density %*% t(p$tau)), groups$cluster_of_group))
  sum(log(by_cluster_class %*% p$omega))
}

# Posterior class probabilities by enumeration: every configuration of the
# cluster's class and its groups' classes is listed with its probability and
# the density of the cluster's rows, and the configurations are summed.
three_level_enumerated_posteriors <- function(data, p) {
  groups <- three_level_group_density(data, p)
  n_group_classes <- ncol(p$tau)
  clusters <- unique(groups$cluster_of_group)
  per_cluster <- lapply(clusters, function(cluster) {
    members <- which(groups$cluster_of_group == cluster)
    configurations <- as.matrix(expand.grid(c(list(seq_along(p$omega)),
                                              rep(list(seq_len(n_group_classes)), length(members)))))
    weight <- vapply(seq_len(nrow(configurations)), function(row) {
      m <- configurations[row, 1L]
      h <- configurations[row, -1L]
      p$omega[[m]] * prod(p$tau[m, h] * groups$density[cbind(members, h)])
    }, numeric(1))
    weight <- weight / sum(weight)
    list(cluster = vapply(seq_along(p$omega), \(m) sum(weight[configurations[, 1L] == m]), numeric(1)),
         groups = t(vapply(seq_along(members), function(j) {
           vapply(seq_len(n_group_classes), \(h) sum(weight[configurations[, j + 1L] == h]), numeric(1))
         }, numeric(n_group_classes))))
  })
  group_posteriors <- do.call(rbind, lapply(per_cluster, `[[`, "groups"))
  # A row's profile: over its group's classes, the profile's share of the
  # row's mixture in that class.
  row_density <- three_level_row_density(data, p)
  row_posteriors <- Reduce(`+`, lapply(seq_len(n_group_classes), function(h) {
    group_posteriors[groups$group, h] * sweep(row_density, 2L, p$pi[h, ], "*") / groups$mixed[, h]
  }))
  list(clusters = do.call(rbind, lapply(per_cluster, `[[`, "cluster")), cluster_ids = clusters,
       groups = group_posteriors, rows = row_posteriors)
}

# The parameters as plain arrays from the free vector of coef(scale =
# "unconstrained"): means, log variances and logits against the last class or
# category, read by name.
three_level_from_free <- function(theta, template) {
  p <- template
  softmax <- function(logits) exp(c(logits, 0)) / sum(exp(c(logits, 0)))
  pick <- function(pattern) theta[grep(pattern, names(theta))]
  n_profiles <- ncol(p$pi)
  p$means <- t(vapply(seq_len(n_profiles), \(k) {
    unname(theta[sprintf("measurement.mean.profile_%d.%s", k, p$continuous)])
  }, numeric(length(p$continuous))))
  if (length(p$continuous) == 1L) p$means <- t(p$means)
  shared <- any(grepl("log_variance.shared", names(theta), fixed = TRUE))
  p$variances <- t(vapply(seq_len(n_profiles), \(k) {
    exp(unname(theta[sprintf("measurement.log_variance.%s.%s",
                             if (shared) "shared" else sprintf("profile_%d", k), p$continuous)]))
  }, numeric(length(p$continuous))))
  if (length(p$continuous) == 1L) p$variances <- t(p$variances)
  p$responses <- stats::setNames(lapply(p$categorical, function(item) {
    categories <- colnames(template$responses[[item]])
    table <- t(vapply(seq_len(n_profiles), \(k) {
      softmax(theta[sprintf("measurement.response_logit.profile_%d.%s:%s", k, item,
                            categories[-length(categories)])])
    }, numeric(length(categories))))
    colnames(table) <- categories
    table
  }), p$categorical)
  rows <- function(n_rows, n_columns, name) {
    t(vapply(seq_len(n_rows), \(row) softmax(theta[name(row, seq_len(n_columns - 1L))]),
             numeric(n_columns)))
  }
  p$pi <- rows(nrow(p$pi), n_profiles,
               \(g, k) sprintf("profile.logit.profile_%d.group_class_%d", k, g))
  p$tau <- rows(nrow(p$tau), ncol(p$tau),
                \(h, g) sprintf("group.logit.group_class_%d.cluster_class_%d", g, h))
  p$omega <- softmax(theta[sprintf("cluster.logit.cluster_class_%d",
                                   seq_len(length(p$omega) - 1L))])
  p
}

# The natural parameters in the order and with the names of coef().
three_level_natural <- function(p, names) {
  values <- c(
    stats::setNames(as.vector(p$means), as.vector(outer(seq_len(nrow(p$means)), p$continuous,
      \(k, v) sprintf("measurement.mean.profile_%d.%s", k, v)))),
    stats::setNames(as.vector(p$variances), as.vector(outer(seq_len(nrow(p$variances)), p$continuous,
      \(k, v) sprintf("measurement.variance.profile_%d.%s", k, v)))),
    stats::setNames(p$variances[1L, ], sprintf("measurement.variance.shared.%s", p$continuous)),
    unlist(lapply(p$categorical, \(item) {
      table <- p$responses[[item]]
      stats::setNames(as.vector(table), as.vector(outer(seq_len(nrow(table)), colnames(table),
        \(k, category) sprintf("measurement.response.profile_%d.%s:%s", k, item, category))))
    })),
    stats::setNames(as.vector(p$pi), as.vector(outer(seq_len(nrow(p$pi)), seq_len(ncol(p$pi)),
      \(g, k) sprintf("profile.probability.profile_%d.group_class_%d", k, g)))),
    stats::setNames(as.vector(p$tau), as.vector(outer(seq_len(nrow(p$tau)), seq_len(ncol(p$tau)),
      \(h, g) sprintf("group.probability.group_class_%d.cluster_class_%d", g, h)))),
    stats::setNames(p$omega, sprintf("cluster.probability.cluster_class_%d", seq_along(p$omega))))
  stopifnot("every natural parameter is written out" = all(names %in% names(values)))
  values[names]
}
