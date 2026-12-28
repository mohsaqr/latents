# Writes fixtures/three-level-mplus.json, the stored Mplus reference of
# test-three-level-mplus.R, from the Mplus 9.1.1 outputs of the kit
# equivalence/three-level (make-mplus.R, run-mplus.sh; ledger row ML-06), and
# checks that the kit's wide data are the files in
# tests/equivalence/data/three-level-<data>.csv.
#
# The runs (make-mplus.R says why they are these):
#   p222, c222  the three-level model as a two-level mixture on wide data,
#               the rows' class probabilities given the group class held at
#               latents' estimates, the rest estimated
#   single      p222 with one level: the model with a single cluster class,
#               every parameter estimated
#   free14      p222 with every parameter free, in which the first row's
#               regression on the group class escapes its equality label
#               (14 parameters where the model has 13); kept as a record
#   threelevel  TYPE = THREELEVEL MIXTURE, which Mplus refuses; its message
#
#   fit         case, log likelihood, number of free parameters, as printed
#   parameters  case, key, estimate, standard error (null where the value was
#               held). Keys: `mean <indicator> | k<class>`, `variance ...`,
#               `threshold ...` of the rows' classes; `k#1 intercept` and
#               `k#1 on cg#1` (the rows' class given the group's);
#               `cg#1 intercept` and `cg#1 on cb#1`, or `cg#1 mean` with one
#               level; `cb#1 mean`
#   refusal     Mplus's message for a mixture with three levels
#
# Run from the package root, with the kit in equivalence/:
#   Rscript tests/equivalence/fixtures/make-three-level-mplus.R

kit <- file.path("equivalence", "three-level", "mplus")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit's outputs are there" = file.exists(file.path(kit, "p222.out")))
indicators <- list(p222 = c(a = "y1", b = "y2"), c222 = c(a = "u1", b = "u2", d = "u3"))
data_of <- c(p222 = "p222", c222 = "c222", single = "p222", free14 = "p222")
data_files <- file.path("tests", "equivalence", "data", sprintf("three-level-%s.csv", names(indicators)))

# The wide file is the stored file, a group a record.
same_data <- vapply(names(indicators), function(name) {
  stored <- utils::read.csv(file.path("tests", "equivalence", "data",
                                      sprintf("three-level-%s.csv", name)))
  sent <- as.matrix(utils::read.table(file.path(kit, sprintf("%s.dat", name))))
  group <- match(paste(stored$cluster, stored$group), unique(paste(stored$cluster, stored$group)))
  size <- nrow(stored) / max(group)
  rebuilt <- do.call(cbind, lapply(indicators[[name]], \(v) matrix(stored[[v]], ncol = size, byrow = TRUE)))
  isTRUE(all.equal(unname(sent[, -1L]), unname(rebuilt), tolerance = 0)) &&
    identical(as.integer(sent[, 1L]), stored$cluster[!duplicated(group)])
}, logical(1))
stopifnot("the kit's data are the stored files" = all(same_data))

read_case <- function(case) {
  lines <- readLines(file.path(kit, paste0(case, ".out")), warn = FALSE)
  stopifnot("the run ended normally" = !any(grepl("NOT TERMINATE|\\*\\*\\* ERROR", lines)))
  number <- function(pattern) {
    as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", grep(pattern, lines, value = TRUE)[[1L]]))
  }
  results <- lines[seq(which(lines == "MODEL RESULTS"), grep("^QUALITY OF NUMERICAL RESULTS", lines)[[1L]])]
  two_level <- any(grepl("^Between Level", results))
  names_of <- indicators[[data_of[[case]]]]
  value <- "^\\s+(\\S+)\\s+(-?[0-9.]+)\\s+([0-9.]+)\\s+(-?[0-9.]+)\\s+([0-9.]+)\\s*$"
  row <- function(line, key) {
    held <- as.numeric(sub(value, "\\4", line)) == 999
    data.frame(case = case, key = key, estimate = as.numeric(sub(value, "\\2", line)),
               se = if (held) NA_real_ else as.numeric(sub(value, "\\3", line)),
               stringsAsFactors = FALSE)
  }
  # The measurement of the first row's class. With two levels Mplus lists it
  # by pattern of all the class variables: the one in which k1 is that class
  # and every other class variable is in its first. With one level it lists
  # the class-specific parts of k1 themselves.
  pattern_of <- function(class) {
    if (two_level) sprintf("^Latent Class Pattern 1 1 %d 1 1 1\\s*$", class) else
      sprintf("^Latent Class K1#%d\\s*$", class)
  }
  measurement <- do.call(rbind, lapply(1:2, function(class) {
    start <- grep(pattern_of(class), results)[[1L]]
    end <- start + grep("^Latent Class |^Categorical Latent Variables|^Between Level|^Parameters for",
                        results[-seq_len(start)])[[1L]]
    block <- results[seq(start, end)]
    header <- cumsum(grepl("^ (Means|Variances|Thresholds)\\s*$", block))
    kinds <- tolower(sub("s\\s*$", "", trimws(block[grepl("^ (Means|Variances|Thresholds)\\s*$", block)])))
    at <- which(grepl(value, block) & grepl("^\\s+[A-Z]1(\\$1)?\\s", block))
    do.call(rbind, lapply(at, function(i) {
      letter <- tolower(substr(trimws(block[[i]]), 1L, 1L))
      row(block[[i]], sprintf("%s %s | k%d", kinds[[header[[i]]]], names_of[[letter]], class))
    }))
  }))
  classes <- results[seq(grep("^Categorical Latent Variables", results)[[1L]], length(results))]
  header <- vapply(seq_along(classes), function(i) {
    heads <- classes[seq_len(i)][grepl("^ \\S", classes[seq_len(i)])]
    if (length(heads)) trimws(heads[[length(heads)]]) else ""
  }, character(1))
  pick <- function(head, name, key) {
    at <- which(grepl(head, header) & grepl(sprintf("^\\s+%s\\s", name), classes) & grepl(value, classes))
    row(classes[[at[[1L]]]], key)
  }
  class_part <- rbind(
    pick("^K1#1\\s+ON$", "CG#1", "k#1 on cg#1"),
    pick("^(Intercepts|Means)$", "K1#1", "k#1 intercept"),
    if (two_level) rbind(pick("^Intercepts$", "CG#1", "cg#1 intercept"),
                         pick("^CG#1\\s+ON$", "CB#1", "cg#1 on cb#1"),
                         pick("^Means$", "CB#1", "cb#1 mean"))
    else pick("^Means$", "CG#1", "cg#1 mean"))
  list(fit = data.frame(case = case, log_likelihood = number("H0 Value"),
                        n_parameters = number("Number of Free Parameters")),
       parameters = rbind(measurement, class_part))
}
cases <- c("p222", "c222", "single", "free14")
all_cases <- lapply(cases, read_case)
bind <- function(part) do.call(rbind, lapply(all_cases, `[[`, part))
refusal <- readLines(file.path(kit, "threelevel.out"), warn = FALSE)
refusal <- trimws(refusal[grep("\\*\\*\\* ERROR in ANALYSIS", refusal)[[1L]] + 1L])
content <- list(
  fit = bind("fit"), parameters = bind("parameters"), refusal = refusal,
  provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-three-level-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_files, \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("equivalence/three-level/mplus/*.out: Mplus 9.1.1 (Mac), TYPE = TWOLEVEL",
                   "MIXTURE on wide data (a group a record, a class variable a row, the",
                   "cluster's class a between-level class), ESTIMATOR = ML, 40 random starts;",
                   "in p222 and c222 the rows' class probabilities are held at latents'",
                   "estimates; single is TYPE = MIXTURE, every parameter estimated")))
stopifnot("no estimate is missing" = !anyNA(content$parameters$estimate),
          "the message of the refusal was read" = grepl("THREELEVEL", refusal))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "three-level-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
print(content$fit, row.names = FALSE)
print(content$parameters[content$parameters$case %in% c("c222", "single"), ], row.names = FALSE)
cat(refusal, "\n")
