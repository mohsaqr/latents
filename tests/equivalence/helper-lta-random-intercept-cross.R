# Mplus's quantities of a random-intercept transition model with a
# second-order chain or a stayer class, as linear combinations of latents'
# coefficients. The Mplus runs (kit equivalence/ri-lta-cross/) define every
# compared quantity as a NEW parameter, so that the fixture holds it with
# Mplus's standard error; the quantities are named
#
#   loading.u<j>                           loading of item j
#   threshold[.t<t>].c<k>.u<j>             threshold of item j in class k (at occasion t)
#   direct.u1.z                            regression of u1 on z
#   initial[.x][.g<c>|.stayers]            logit of class 1 at the first occasion (its
#                                          slope on x), of group class c or the stayers
#   move[.t<t>].from<j>[.g<c>]             logit of class 1 at t from class j at t - 1
#   move.z.from<j>                         its slope on z
#   move2[.t<t>].before<i>.from<j>[.g<c>]  the same from class i at t - 2 and j at t - 1
#   move2.z.before<i>.from<j>              its slope on z
#   move2gap.before<i>.g<c>                that logit from class 1 at t - 1 less the
#                                          one from class 2
#   class[.w].<c>                          logit of class c of persons against the last
#                                          (the stayers when there are any), its slope on w
#
# Two profiles. latents holds the logit of leaving a profile against staying
# in it, and the logit of a class of persons against the first.

#' One of Mplus's quantities as weights on latents' coefficients
#' @param key The quantity's name (above).
#' @param names_of Names of the fit's coefficients.
#' @param classes The profile that is Mplus's class 1 and class 2: a vector,
#'   or a list of one per occasion (measurement per occasion).
#' @param groups The group class of latents that is each of Mplus's classes
#'   of movers.
#' @return Named weights (a quantity negated has weight -1).
cross_weights <- function(key, names_of, classes, groups = 1L) {
  parts <- strsplit(key, ".", fixed = TRUE)[[1L]]
  at <- function(occasion) if (is.list(classes)) classes[[occasion]] else classes
  field <- function(prefix) {
    found <- grep(paste0("^", prefix, "[0-9]+$"), parts, value = TRUE)
    if (length(found) == 0L) NA_integer_ else as.integer(sub(prefix, "", found))
  }
  occasion <- field("t")
  group <- field("g")
  group_stem <- if (is.na(group) || length(groups) == 1L) "" else {
    sprintf("group_class_%d.", groups[group])
  }
  covariate <- intersect(parts, c("x", "z", "w"))
  # The first name that the fit has.
  pick <- function(candidates) {
    found <- candidates[candidates %in% names_of]
    stopifnot("the fit must hold the coefficient of every compared quantity" =
                length(found) >= 1L)
    found[1L]
  }
  # The logit of Mplus's class 1 at an occasion from `origin`: the logit of
  # leaving the origin when class 1 is the other profile, and less it when
  # class 1 is the origin.
  move <- function(block, into, origin, before = NULL) {
    target <- at(into)[1L]
    cell <- sprintf("%s%sprofile_%d->profile_%d", group_stem,
                    if (is.null(before)) "" else sprintf("profile_%d.", before),
                    origin, 3L - origin)
    term <- if (length(covariate) == 1L) paste0(covariate, ".") else {
      c(sprintf("occasion_%d.", into), "")
    }
    stats::setNames(if (target == origin) -1 else 1, pick(paste0(block, ".", term, cell)))
  }
  term <- if (length(covariate) == 1L) paste0(covariate, ".") else ""
  switch(
    parts[1L],
    loading = stats::setNames(1, key),
    threshold = {
      time <- if (is.na(occasion)) 1L else occasion
      stem <- if (is.na(occasion)) "" else sprintf("occasion_%d.", occasion)
      stats::setNames(-1, sprintf("intercept.%sprofile_%d.%s", stem, at(time)[field("c")],
                                  parts[length(parts)]))
    },
    direct = stats::setNames(1, key),
    initial = {
      stem <- if ("stayers" %in% parts) "stayer.initial." else "initial."
      stats::setNames(if (at(1L)[1L] == 1L) 1 else -1,
                      paste0(stem, term, group_stem, "profile_1"))
    },
    move = {
      into <- if (is.na(occasion)) 2L else occasion
      move("transition", into, at(into - 1L)[field("from")])
    },
    move2 = {
      into <- if (is.na(occasion)) 3L else occasion
      move("transition2", into, at(into - 1L)[field("from")], at(into - 2L)[field("before")])
    },
    move2gap = {
      into <- if (is.na(occasion)) 3L else occasion
      before <- at(into - 2L)[field("before")]
      c(move("transition2", into, at(into - 1L)[1L], before),
        -move("transition2", into, at(into - 1L)[2L], before))
    },
    class = {
      class <- as.integer(parts[length(parts)])
      stayers <- paste0("stayer.", term, "class")
      # The logit, against latents' first class, of a class of movers.
      mover <- function(class, weight) {
        if (groups[class] == 1L) return(numeric())
        stats::setNames(weight, sprintf("group.%sgroup_class_%d", term, groups[class]))
      }
      if (stayers %in% names_of) c(mover(class, 1), stats::setNames(-1, stayers)) else {
        c(mover(class, 1), mover(length(groups), -1))
      }
    },
    stop(sprintf("no reading of the quantity `%s`", key)))
}

#' Mplus's quantities from a fit: estimates and standard errors
#' @param fit A fit of `lta(random_intercept = TRUE)`.
#' @param keys Names of the quantities.
#' @param classes,groups As in `cross_weights()`.
#' @return A list with `estimate` and `error`, named by `keys`.
cross_quantities <- function(fit, keys, classes, groups = 1L) {
  theta <- coef(fit)
  weights <- t(vapply(keys, function(key) {
    row <- stats::setNames(numeric(length(theta)), names(theta))
    held <- cross_weights(key, names(theta), classes, groups)
    stopifnot("a quantity must combine coefficients of the fit" =
                all(names(held) %in% names(theta)))
    row[names(held)] <- held
    row
  }, numeric(length(theta))))
  list(estimate = stats::setNames(drop(weights %*% theta), keys),
       error = stats::setNames(sqrt(diag(weights %*% vcov(fit) %*% t(weights))), keys))
}

#' The profiles and group classes of a fit that are Mplus's classes
#' @param fit A fit of `lta(random_intercept = TRUE)`.
#' @param estimate Mplus's estimates, named by quantity.
#' @return A list with `classes` (per occasion when the thresholds are) and
#'   `groups`: the labelling under which the fit's thresholds, and then its
#'   chains, are nearest to Mplus's.
cross_labels <- function(fit, estimate) {
  keys <- names(estimate)
  theta <- coef(fit)
  orders <- list(1:2, 2:1)
  nearest <- function(candidates, keys, value) {
    distance <- vapply(candidates, function(candidate) {
      weights <- lapply(keys, value, candidate = candidate)
      sum((vapply(weights, function(held) sum(held * theta[names(held)]), numeric(1)) -
             estimate[keys])^2)
    }, numeric(1))
    candidates[[which.min(distance)]]
  }
  thresholds <- grep("^threshold", keys, value = TRUE)
  timed <- grepl("^threshold\\.t[0-9]+\\.", thresholds)
  classes <- if (any(timed)) {
    occasions <- sort(unique(as.integer(sub("^threshold\\.t([0-9]+)\\..*$", "\\1",
                                            thresholds[timed]))))
    lapply(occasions, function(occasion) {
      own <- grep(sprintf("^threshold\\.t%d\\.", occasion), thresholds, value = TRUE)
      nearest(orders, own, function(key, candidate) {
        cross_weights(key, names(theta), rep(list(candidate), max(occasions)))
      })
    })
  } else {
    nearest(orders, thresholds, function(key, candidate) {
      cross_weights(key, names(theta), candidate)
    })
  }
  chains <- grep("^(move|move2|initial)\\..*g[0-9]+$", keys, value = TRUE)
  groups <- if (!any(grepl("group_class_2", names(theta), fixed = TRUE))) 1L else {
    nearest(orders, chains, function(key, candidate) {
      cross_weights(key, names(theta), classes, candidate)
    })
  }
  list(classes = classes, groups = groups)
}
