# Writes the four datasets of test-pseudo-class.R
# (tests/equivalence/data/pseudo-class-*.csv). The data are drawn here in base
# R; the srl case is the package's own data. The references of the test are
# computed live (tidySEM, sandwich, mice, nnet), so there is no fixture.
#
#   pc-a  300 units, 2 indicators (a, b), 2 profiles with their own variances
#   pc-b  600 units, 3 indicators (a, b, c), 3 profiles with equal variances
#   pc-c  500 units, 5 binary items (u1-u5), 2 classes
#   srl   the 300 respondents of `srl`: the four strategy and motivation
#         scores (cs, iv, se, sr) for 2 profiles; y and z are test anxiety
#
# In the simulated cases the class follows a multinomial logit on z, and y has
# a class mean and unit variance.
#
# Mplus 9.1.1 no longer has the pseudo-class analyses: AUXILIARY = y (e) and
# AUXILIARY = z (r) stop with "The E type in the AUXILIARY option is no longer
# available." and the same for R (inputs and outputs kept in
# equivalence/pseudo-class-references/).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-pseudo-class-data.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
data_dir <- file.path("tests", "equivalence", "data")

# The class follows a multinomial logit on z; y has a class mean and unit
# variance.
draw_class <- function(n, intercepts, slopes) {
  z <- stats::rnorm(n)
  scores <- cbind(0, outer(z, slopes) + rep(intercepts, each = n))
  shares <- exp(scores) / rowSums(exp(scores))
  cumulative <- t(apply(shares, 1L, cumsum))
  list(z = z, class = 1L + rowSums(stats::runif(n) > cumulative[, -ncol(cumulative), drop = FALSE]))
}
datasets <- list(
  "pc-a" = {
    set.seed(20261223)
    drawn <- draw_class(300L, 0.4, 0.8)
    centre <- c(-1.2, 1.2)[drawn$class]
    data.frame(a = stats::rnorm(300L, centre, c(1, 1.3)[drawn$class]),
               b = stats::rnorm(300L, centre, c(1, 0.8)[drawn$class]),
               y = stats::rnorm(300L, c(0, 3)[drawn$class]), z = drawn$z)
  },
  "pc-b" = {
    set.seed(20261224)
    drawn <- draw_class(600L, c(0.3, -0.3), c(0.7, -0.6))
    means <- rbind(c(0, 0, 0), c(2, 0.5, -1.5), c(3.5, 2.5, 1))[drawn$class, ]
    values <- means + matrix(stats::rnorm(1800L), 600L)
    data.frame(a = values[, 1L], b = values[, 2L], c = values[, 3L],
               y = stats::rnorm(600L, c(0, 1, 2.5)[drawn$class]), z = drawn$z)
  },
  "pc-c" = {
    set.seed(20261225)
    drawn <- draw_class(500L, 0.3, 0.9)
    yes <- rbind(c(0.8, 0.75, 0.8, 0.7, 0.75), c(0.25, 0.2, 0.3, 0.2, 0.25))[drawn$class, ]
    items <- (matrix(stats::runif(2500L), 500L) < yes) + 0L
    data.frame(stats::setNames(as.data.frame(items), paste0("u", seq_len(5L))),
               y = stats::rnorm(500L, c(0, 1.5)[drawn$class]), z = drawn$z)
  },
  "srl" = {
    frame <- new.env()
    load(file.path("data", "srl.rda"), envir = frame)
    scores <- stats::setNames(frame$srl, c("cs", "iv", "se", "sr", "ta"))
    data.frame(scores[c("cs", "iv", "se", "sr")], y = scores$ta, z = scores$ta)
  })
datasets <- lapply(datasets, \(data) {
  continuous <- vapply(data, is.double, logical(1))
  data[continuous] <- lapply(data[continuous], round, 8L)
  data
})
targets <- vapply(names(datasets), \(name) {
  target <- file.path(data_dir, sprintf("pseudo-class-%s.csv", name))
  utils::write.csv(datasets[[name]], target, row.names = FALSE)
  target
}, character(1))
