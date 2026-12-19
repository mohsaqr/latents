# Writes fixtures/lpa-distribution-mplus.json, the Mplus reference of
# test-lpa-distribution.R, and the four datasets it is fitted to
# (tests/equivalence/data/lpa-distribution-{t1,t2,sn1,sn2}.csv). The data are
# drawn here in base R, the Mplus inputs are written and run here (TYPE =
# MIXTURE with DISTRIBUTION = TDIST or SKEWNORMAL, ESTIMATOR = ML), and
# SAVEDATA RESULTS is read (8 significant digits).
#
#   t1   300 units, 3 indicators, two classes of 150: multivariate t with 5
#        degrees of freedom, a correlation of 0.3 between a and b (the design
#        of test-packages-lpa-distribution.R)
#   t2   500 units, classes of 0.4 and 0.6 with 4 and 12 degrees of freedom
#        and their own diagonal scale matrices
#   sn1  300 units, two classes of 150: y = location + skew |u| + e, e normal
#        with standard deviation 0.7 (the design of
#        test-packages-lpa-distribution.R)
#   sn2  500 units, classes of 0.45 and 0.55, e with standard deviation 0.6
#
# Mplus's t and skew-normal distributions are those of Asparouhov and Muthen
# (2016): its "Variances" and "WITH" are the scale matrix, its skew parameters
# the vector that multiplies the half-normal variable.
#
#   cases       case, data, distribution, covariance_model, variance_model, df:
#               the arguments of lpa() that fit the same model
#   fit         case, log_likelihood, n_parameters, bic
#   parameters  case, parameter (location, scale, skew, df, proportion), class
#               (Mplus's), indicator, indicator_2, estimate
#
# Run from the package root, Mplus at /Applications/Mplus/mplus:
#   Rscript tests/equivalence/fixtures/make-lpa-distribution-mplus.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
mplus <- "/Applications/Mplus/mplus"
stopifnot("Mplus is installed" = file.exists(mplus))
data_dir <- file.path("tests", "equivalence", "data")
work <- file.path(tempdir(), "lpa-distribution-mplus")
dir.create(work, showWarnings = FALSE)
vars <- c("a", "b", "c")

draw_t1 <- function() {
  set.seed(20261214)
  n <- 300L
  sigma <- diag(3L)
  sigma[1L, 2L] <- sigma[2L, 1L] <- 0.3
  normal <- matrix(stats::rnorm(n * 3L), n, 3L) %*% chol(sigma)
  heavy <- normal / sqrt(stats::rchisq(n, 5) / 5)
  heavy + rbind(c(0, 0, 0), c(4, 3, -3))[rep(1:2, each = n / 2L), ]
}
draw_t2 <- function() {
  set.seed(20261221)
  n <- 500L
  class <- sample(1:2, n, replace = TRUE, prob = c(0.4, 0.6))
  noise <- matrix(stats::rnorm(n * 3L), n, 3L) * rbind(c(1, 0.7, 1.2), c(0.8, 1.1, 0.9))[class, ]
  noise / sqrt(stats::rchisq(n, c(4, 12)[class]) / c(4, 12)[class]) +
    rbind(c(0, 0, 0), c(3, -2.5, 3))[class, ]
}
draw_sn1 <- function() {
  set.seed(20261215)
  n <- 300L
  class <- rep(1:2, each = n / 2L)
  rbind(c(0, 0, 0), c(5, 4, -4))[class, ] +
    rbind(c(2, 1, 0), c(-1.5, 0, 2))[class, ] * abs(stats::rnorm(n)) +
    matrix(stats::rnorm(n * 3L, sd = 0.7), n, 3L)
}
draw_sn2 <- function() {
  set.seed(20261222)
  n <- 500L
  class <- sample(1:2, n, replace = TRUE, prob = c(0.45, 0.55))
  rbind(c(0, 0, 0), c(5, -4, 4))[class, ] +
    rbind(c(1.5, -1, 2), c(-2, 1.5, 1))[class, ] * abs(stats::rnorm(n)) +
    matrix(stats::rnorm(n * 3L, sd = 0.6), n, 3L)
}
datasets <- lapply(list(t1 = draw_t1(), t2 = draw_t2(), sn1 = draw_sn1(), sn2 = draw_sn2()), \(values) {
  stats::setNames(as.data.frame(round(values, 8L)), vars)
})
targets <- vapply(names(datasets), \(name) {
  target <- file.path(data_dir, sprintf("lpa-distribution-%s.csv", name))
  utils::write.csv(datasets[[name]], target, row.names = FALSE)
  utils::write.table(datasets[[name]], file.path(work, sprintf("%s.dat", name)), row.names = FALSE,
                     col.names = FALSE)
  target
}, character(1))

cases <- data.frame(
  case = c("t1-full", "t1-diagonal", "t1-equal-df", "t1-equal-scale", "t2-full", "t2-diagonal",
           "sn1-full", "sn1-diagonal", "sn2-full", "sn2-diagonal"),
  data = c("t1", "t1", "t1", "t1", "t2", "t2", "sn1", "sn1", "sn2", "sn2"),
  distribution = rep(c("t", "skew_normal"), c(6L, 4L)),
  covariance_model = c("full", "diagonal", "full", "full", "full", "diagonal", "full", "diagonal",
                       "full", "diagonal"),
  variance_model = c("varying", "varying", "varying", "equal", "varying", "varying", "varying",
                     "varying", "varying", "varying"),
  df = c("varying", "varying", "equal", "varying", "varying", "varying", NA, NA, NA, NA))

input <- function(case) {
  full <- identical(case$covariance_model, "full")
  shape <- if (identical(case$distribution, "skew_normal")) "{a b c};" else
    if (identical(case$df, "equal")) "{DF} (d);" else "{DF};"
  scale <- if (identical(case$variance_model, "equal")) NULL else
    c("a b c;", if (full) "a WITH b c; b WITH c;")
  in_class <- sprintf("  %s", c("[a b c];", scale, shape))
  c(sprintf("TITLE: %s;", case$case), sprintf("DATA: FILE = %s.dat;", case$data),
    "VARIABLE: NAMES = a b c;", "  CLASSES = k (2);", "ANALYSIS: TYPE = MIXTURE;",
    sprintf("  DISTRIBUTION = %s;", if (identical(case$distribution, "t")) "TDIST" else "SKEWNORMAL"),
    "  ESTIMATOR = ML;", "  PROCESSORS = 1;", "  STARTS = 40 10;", "  CONVERGENCE = 0.00000001;",
    "  LOGCRITERION = 0.0000000001;", "  RLOGCRITERION = 0.000000000001;",
    "  MCONVERGENCE = 0.0000001;", "  MITERATIONS = 10000;", "MODEL:", "  %OVERALL%",
    if (full) "  a WITH b c; b WITH c;", "  %k#1%", in_class, "  %k#2%", in_class, "OUTPUT: TECH1;",
    sprintf("SAVEDATA: RESULTS = %s-results.dat;", case$case))
}
case_list <- lapply(seq_len(nrow(cases)), \(row) as.list(cases[row, ]))
names(case_list) <- cases$case
inputs <- lapply(case_list, input)

run <- function(case) {
  stopifnot("Mplus input lines are under 90 characters" = all(nchar(inputs[[case]]) < 90L))
  writeLines(inputs[[case]], file.path(work, paste0(case, ".inp")))
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  unlink(paste0(case, c(".out", "-results.dat")))
  status <- system2(mplus, paste0(case, ".inp"), stdout = FALSE)
  stopifnot("Mplus ran" = status == 0L)
  lines <- readLines(paste0(case, ".out"))
  stopifnot("the best log likelihood was replicated" =
              any(grepl("BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED", lines)),
            "the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  list(lines = lines, results = scan(paste0(case, "-results.dat"), quiet = TRUE))
}

# The printed MODEL RESULTS as one row per estimate: class, section, name,
# estimate (three decimals). The skew and degrees-of-freedom block follows the
# class logit under its own "Latent Class" headings.
read_printed <- function(lines) {
  from <- grep("^MODEL RESULTS", lines)[[1L]]
  to <- grep("^QUALITY OF NUMERICAL RESULTS", lines)[[1L]]
  body <- lines[seq(from + 1L, to - 1L)]
  body <- body[nzchar(trimws(body))]
  numeric_row <- grepl("^\\s+\\S+\\s+-?[0-9.]+\\s+[0-9.]+\\s+-?[0-9.]+\\s+[0-9.]+\\s*$", body)
  class_row <- grepl("^Latent Class [0-9]+", body)
  block_row <- grepl("^(Categorical Latent Variables|Skew and Df Parameters)", body)
  section_row <- !numeric_row & !class_row & !block_row & !grepl("Two-Tailed|Estimate", body)
  last <- function(is_heading) c(NA_character_, trimws(body[is_heading]))[cumsum(is_heading) + 1L]
  # A block heading ends the section above it.
  section <- ifelse(cumsum(block_row) > 0L & last(block_row) == "Skew and Df Parameters", "Skew",
                    gsub("\\s+", " ", last(section_row | block_row)))
  fields <- strsplit(trimws(body[numeric_row]), "\\s+")
  data.frame(class = as.integer(sub("Latent Class ", "", last(class_row)))[numeric_row],
             section = section[numeric_row],
             name = vapply(fields, `[[`, character(1), 1L),
             estimate = as.numeric(vapply(fields, `[[`, character(1), 2L)))
}
# RESULTS: per class the means, the scale matrix by rows of its lower triangle
# (the variances alone when diagonal), then the skews or the degrees of
# freedom; then the class logit; then the standard errors; then the number of
# parameters, the log likelihood, AIC, BIC and three more values. The order is
# checked against the printed results (three decimals) on every run.
read_case <- function(case) {
  output <- run(case$case)
  printed <- read_printed(output$lines)
  full <- identical(case$covariance_model, "full")
  lower <- if (full) which(upper.tri(diag(3L), diag = TRUE), arr.ind = TRUE) else cbind(row = 1:3, col = 1:3)
  per_class <- function(class) {
    rbind(
      data.frame(parameter = "location", class = class, indicator = vars, indicator_2 = NA_character_,
                 section = "Means", name = toupper(vars)),
      data.frame(parameter = "scale", class = class, indicator = vars[lower[, "row"]],
                 indicator_2 = vars[lower[, "col"]],
                 section = ifelse(lower[, "row"] == lower[, "col"], "Variances",
                                  sprintf("%s WITH", toupper(vars[lower[, "row"]]))),
                 name = toupper(vars[lower[, "col"]])),
      if (identical(case$distribution, "skew_normal")) {
        data.frame(parameter = "skew", class = class, indicator = vars, indicator_2 = NA_character_,
                   section = "Skew", name = toupper(vars))
      } else {
        data.frame(parameter = "df", class = class, indicator = NA_character_,
                   indicator_2 = NA_character_, section = "Skew", name = "DF")
      })
  }
  layout <- rbind(per_class(1L), per_class(2L))
  # A parameter held equal across the classes is in RESULTS once, at class 1.
  shared <- layout$class == 2L &
    ((layout$parameter == "df" & identical(case$df, "equal")) |
       (layout$parameter == "scale" & identical(case$variance_model, "equal")))
  n_own <- sum(!shared)
  own <- output$results[seq_len(n_own)]
  logit_estimate <- output$results[[n_own + 1L]]
  tail_values <- output$results[2L * (n_own + 1L) + 1:4]
  cell <- paste(layout$parameter, layout$indicator, layout$indicator_2)
  estimates <- numeric(nrow(layout))
  estimates[!shared] <- own
  estimates[shared] <- estimates[match(cell[shared], cell)]
  shown <- printed$estimate[match(paste(layout$class, layout$section, layout$name),
                                  paste(printed$class, printed$section, printed$name))]
  logit <- printed$estimate[printed$name == "K#1"]
  stopifnot("RESULTS has the length the layout implies" = length(output$results) == 2L * (n_own + 1L) + 7L,
            "every estimate of RESULTS is found in the printed results" = !anyNA(shown),
            "RESULTS has the estimates in the assumed order" = all(abs(shown - estimates) < 5.1e-4),
            "the class logit follows the classes' estimates" = abs(logit - logit_estimate) < 5.1e-4,
            "RESULTS gives the printed number of free parameters" =
              tail_values[[1L]] == as.numeric(sub(".*\\s([0-9]+)\\s*$", "\\1", grep(
                "Number of Free Parameters", output$lines, value = TRUE)[[1L]])))
  first <- stats::plogis(logit_estimate)
  parameters <- rbind(
    data.frame(case = case$case, layout[c("parameter", "class", "indicator", "indicator_2")],
               estimate = estimates),
    data.frame(case = case$case, parameter = "proportion", class = 1:2, indicator = NA_character_,
               indicator_2 = NA_character_, estimate = c(first, 1 - first)))
  list(parameters = parameters,
       fit = data.frame(case = case$case, log_likelihood = tail_values[[2L]],
                        n_parameters = tail_values[[1L]], bic = tail_values[[4L]]),
       version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
                     grep("^Mplus VERSION", output$lines, value = TRUE)[[1L]]))
}
results <- lapply(case_list, read_case)
version <- unique(vapply(results, `[[`, character(1), "version"))
stopifnot("one Mplus version" = length(version) == 1L)
bind <- function(part) {
  table <- do.call(rbind, lapply(results, `[[`, part))
  rownames(table) <- NULL
  table
}

content <- list(
  cases = cases, fit = bind("fit"), parameters = bind("parameters"),
  inputs = lapply(inputs, paste, collapse = "\n"),
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-lpa-distribution-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(targets), \(target) {
      list(path = target, sha256 = unname(tools::sha256sum(target)))
    }),
    source = paste("Mplus", version, "(full), TYPE = MIXTURE, ESTIMATOR = ML, DISTRIBUTION = TDIST and",
                   "SKEWNORMAL, STARTS = 40 10; estimates from SAVEDATA RESULTS (8 significant digits);",
                   "inputs in `inputs`, written and run by the generating script")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "lpa-distribution-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
