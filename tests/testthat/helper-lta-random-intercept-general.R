# A base-R reference of the random-intercept latent transition model with its
# options, written from the model's definition and independent of the
# package: it reads the coefficients by their names and sums, for every
# person, over every class of persons and every sequence of states, at each
# node of a Gauss-Hermite rule for the intercept. Binary indicators (0/1),
# every person at every occasion.
#
#   logit P(u_itd = 1 | s, eta_i) = b[t, s, d] + gamma[t, s, d] z_it + lambda[d] eta_i
#
# with b per occasion for an indicator measured per occasion; the initial
# logits against the last profile and the logits of a move against staying
# linear in their designs (an intercept, or one per occasion moved into, and
# covariates); at order 2 the moves after the first with a logit per pair of
# the profile before and the current one; several group classes of persons,
# each with its chain, whose logits against the first are linear in the
# group covariates; and a stayer class, last, whose persons keep the profile
# they start in, with initial logits of its own.

#' Log likelihood of the model with options at named coefficients
#' @param theta Named coefficients, as `coef()` of the fit gives them.
#' @param data Long data: `id`, `time`, the items (0/1) and the covariates.
#' @param items Item names.
#' @param n_profiles Number of profiles.
#' @param transitions `"homogeneous"` or `"occasion"`.
#' @param initial_covariates,transition_covariates,group_covariates Covariate
#'   names (the first read at a person's first occasion, the second at the
#'   occasion moved into, the third constant within a person).
#' @param occasion_items Items measured per occasion.
#' @param direct `NULL`, or a data frame with `indicator`, `covariate` and
#'   `varying` (whether the effect is per profile).
#' @param n_group_classes Number of group classes.
#' @param mover_stayer Whether a stayer class is added.
#' @param order 1 or 2.
#' @param n_nodes Number of Gauss-Hermite nodes.
#' @return The log likelihood. A coefficient the model needs and `theta`
#'   does not hold raises an error, and so does one `theta` holds that the
#'   model never read.
ri_general_loglik <- function(theta, data, items, n_profiles, transitions = "homogeneous",
                              initial_covariates = character(),
                              transition_covariates = character(),
                              group_covariates = character(), occasion_items = character(),
                              direct = NULL, n_group_classes = 1L, mover_stayer = FALSE,
                              order = 1L, n_nodes = 201L) {
  data <- data[order(data$id, data$time), ]
  n_occasions <- length(unique(data$time))
  n_persons <- length(unique(data$id))
  stopifnot("every person must have every occasion" =
              nrow(data) == n_persons * n_occasions && all(table(data$id) == n_occasions),
            "the items must be 0/1 without missing values" =
              all(as.matrix(data[items]) %in% 0:1))
  occasion_of <- rep(seq_len(n_occasions), times = n_persons)
  profiles <- seq_len(n_profiles)
  profile_name <- paste0("profile_", profiles)
  read <- new.env(parent = emptyenv())
  value <- function(name) {
    if (!name %in% names(theta)) stop(sprintf("no coefficient named `%s`", name))
    assign(name, TRUE, envir = read)
    theta[[name]]
  }
  # A linear predictor of a design: the terms are named, each with a value
  # per person or one for all.
  linear <- function(prefix, terms, cell) {
    Reduce(`+`, lapply(names(terms), function(term) {
      label <- if (identical(term, "(Intercept)")) "" else paste0(term, ".")
      value(paste0(prefix, ".", label, cell)) * terms[[term]]
    }))
  }
  at <- function(occasion, column) data[[column]][occasion_of == occasion]
  # Gauss-Hermite nodes and weights of a standard normal (Golub & Welsch
  # 1969): the eigenvalues of the Jacobi matrix of the Hermite polynomials.
  index <- seq_len(n_nodes - 1L)
  jacobi <- matrix(0, n_nodes, n_nodes)
  jacobi[cbind(index, index + 1L)] <- sqrt(index)
  jacobi[cbind(index + 1L, index)] <- sqrt(index)
  decomposition <- eigen(jacobi, symmetric = TRUE)
  quadrature <- list(nodes = decomposition$values, weights = decomposition$vectors[1L, ]^2)
  eta <- quadrature$nodes
  # P(responses of occasion t | profile s, eta): persons by nodes.
  emission <- lapply(seq_len(n_occasions), function(occasion) {
    lapply(profiles, function(profile) {
      Reduce(`*`, lapply(items, function(item) {
        stem <- if (item %in% occasion_items) sprintf("occasion_%d.", occasion) else ""
        level <- value(sprintf("intercept.%s%s.%s", stem, profile_name[profile], item))
        effects <- direct[direct$indicator == item, , drop = FALSE]
        shift <- Reduce(`+`, lapply(seq_len(nrow(effects) %||% 0L), function(row) {
          owner <- if (effects$varying[row]) paste0(profile_name[profile], ".") else ""
          value(sprintf("direct.%s%s%s.%s", stem, owner, item, effects$covariate[row])) *
            at(occasion, effects$covariate[row])
        }), numeric(n_persons))
        probability <- stats::plogis(outer(level + shift, value(paste0("loading.", item)) * eta,
                                           `+`))
        answered <- at(occasion, item)
        answered * probability + (1 - answered) * (1 - probability)
      }))
    })
  })
  softmax <- function(logits) {
    raised <- exp(logits - apply(logits, 1L, max))
    raised / rowSums(raised)
  }
  per_person <- function(values) rep_len(values, n_persons)
  covariates <- function(names_of, occasion) {
    stats::setNames(lapply(names_of, function(name) at(occasion, name)), names_of)
  }
  initial_terms <- c(list("(Intercept)" = 1), covariates(initial_covariates, 1L))
  move_terms <- function(occasion) {
    c(stats::setNames(list(1), if (identical(transitions, "occasion")) {
      sprintf("occasion_%d", occasion)
    } else "(Intercept)"), covariates(transition_covariates, occasion))
  }
  group_terms <- c(list("(Intercept)" = 1), covariates(group_covariates, 1L))
  paths <- as.matrix(expand.grid(rep(list(profiles), n_occasions)))
  along <- function(path) {
    Reduce(`*`, lapply(seq_len(n_occasions), function(occasion) {
      emission[[occasion]][[path[occasion]]]
    }))
  }
  # The likelihood of a mover of one group class: persons by nodes.
  mover <- function(class) {
    stem <- if (n_group_classes > 1L) sprintf("group_class_%d.", class) else ""
    initial <- softmax(cbind(vapply(profiles[-n_profiles], function(profile) {
      per_person(linear("initial", initial_terms, paste0(stem, profile_name[profile])))
    }, numeric(n_persons)), 0))
    # Persons by destinations, from one origin (and, at order 2, the profile
    # before it) into the occasion.
    move <- function(occasion, origin, before = NULL) {
      softmax(vapply(profiles, function(destination) {
        if (destination == origin) return(numeric(n_persons))
        cell <- sprintf("%s%s%s->%s", stem,
                        if (is.null(before)) "" else paste0(profile_name[before], "."),
                        profile_name[origin], profile_name[destination])
        per_person(linear(if (is.null(before)) "transition" else "transition2",
                          move_terms(occasion), cell))
      }, numeric(n_persons)))
    }
    Reduce(`+`, lapply(seq_len(nrow(paths)), function(row) {
      path <- paths[row, ]
      probability <- Reduce(`*`, lapply(seq_len(n_occasions)[-1L], function(occasion) {
        second <- order == 2L && occasion > 2L
        move(occasion, path[occasion - 1L],
             if (second) path[occasion - 2L])[, path[occasion]]
      }), initial[, path[1L]])
      probability * along(path)
    }))
  }
  stayers <- function() {
    initial <- softmax(cbind(vapply(profiles[-n_profiles], function(profile) {
      per_person(linear("stayer.initial", initial_terms, profile_name[profile]))
    }, numeric(n_persons)), 0))
    Reduce(`+`, lapply(profiles, function(profile) {
      initial[, profile] * along(rep(profile, n_occasions))
    }))
  }
  n_total <- n_group_classes + as.integer(mover_stayer)
  share <- softmax(cbind(0, vapply(seq_len(n_total)[-1L], function(class) {
    per_person(if (class > n_group_classes) linear("stayer", group_terms, "class") else
      linear("group", group_terms, sprintf("group_class_%d", class)))
  }, numeric(n_persons))))
  conditional <- Reduce(`+`, lapply(seq_len(n_total), function(class) {
    share[, class] * if (class > n_group_classes) stayers() else mover(class)
  }))
  unread <- setdiff(names(theta), ls(read))
  if (length(unread) > 0L) {
    stop(sprintf("coefficients the definition never read: %s", paste(unread, collapse = ", ")))
  }
  sum(log(drop(conditional %*% quadrature$weights)))
}
