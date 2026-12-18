# Writes fixtures/response-style-mplus.json and
# fixtures/response-style-latentgold.json, the stored references of
# test-response-style.R: the latent class model of ordinal items with a
# response-style class, lca(response_style = ).
#
# The model. For item j with categories k = 1..K, content class c and style
# class s (independent of c),
#
#   log P(y_j = k | c, s) = a_jk + (k - 1) b_jc + d_s e_k - log(normaliser),
#
# a_j1 = 0, b_jC = 0, d_1 = 0; e_k = 1 on the two end categories ("extreme") or
# on the middle category, the two middle ones when K is even ("midpoint").
#
# Three datasets, drawn here in base R from that definition and written to
# tests/equivalence/data/response-style-<name>.dat (tab-delimited, a header):
#
#   r1  extreme, n = 1200, 6 items of 5 categories, 2 content classes
#   r2  midpoint, n = 1000, 5 items of 4 categories, 2 content classes
#   r3  extreme, n = 1500, 6 items of 5 categories, 3 content classes
#
# Mplus 9.1.1 has no adjacent-category model and no response-style option.
#   The same likelihood is reached with NOMINAL items, two class variables
#   (PARAMETERIZATION = LOGLINEAR without a WITH statement: independent), a
#   label on every nominal logit of every class combination, and MODEL
#   CONSTRAINT writing each logit against the last category as
#   (a_m - a_K) + (m - K) b_c + d_s (e_m - e_K) in NEW parameters a, b, d.
#   ML, 200 random starts around the generating values (STARTS = 200 50).
#   Stored as printed: log likelihood, free parameters, the NEW parameters and
#   the class proportions.
# Latent GOLD 6.1 fits the model as written: ordinal (adjacent-category)
#   dependents, a nominal Cluster, and a nominal Style whose effect is the
#   `~ers` or `~mrs` term, equal across the items. Stored as printed: log
#   likelihood, number of parameters, the style parameter (of Style 2, dummy
#   coded against Style 1) and the logit of Style 2 against Style 1.
#
# Inputs and outputs are kept in equivalence/class-trees-response-styles/parity.
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-response-style.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
source(file.path("tests", "equivalence", "fixtures", "parity-programs.R"))
kit <- file.path("equivalence", "class-trees-response-styles", "parity")
dir.create(kit, showWarnings = FALSE, recursive = TRUE)

style_scores <- function(k, style) {
  position <- seq_len(k)
  if (identical(style, "extreme")) as.numeric(position %in% c(1L, k)) else
    as.numeric(position %in% c(floor((k + 1) / 2), ceiling((k + 1) / 2)))
}

# `intercepts`: items x categories (first column 0); `locations`: items x
# content classes (last column 0); `effect`: d of the second style class.
draw <- function(seed, n, style, intercepts, locations, effect, class_share, style_share) {
  set.seed(seed)
  k <- ncol(intercepts)
  class <- sample(seq_along(class_share), n, replace = TRUE, prob = class_share)
  styled <- sample(1:2, n, replace = TRUE, prob = style_share)
  score <- style_scores(k, style)
  items <- lapply(seq_len(nrow(intercepts)), function(j) {
    logits <- matrix(intercepts[j, ], n, k, byrow = TRUE) +
      outer(locations[j, class], seq_len(k) - 1) + outer(c(0, effect)[styled], score)
    cumulative <- t(apply(exp(logits) / rowSums(exp(logits)), 1L, cumsum))
    1L + rowSums(stats::runif(n) > cumulative[, -k, drop = FALSE])
  })
  stats::setNames(as.data.frame(items), paste0("q", seq_along(items)))
}

designs <- list(
  r1 = list(seed = 20261218, n = 1200L, style = "extreme",
            intercepts = matrix(c(0, 0.6, 0.9, 0.6, 0), 6, 5, byrow = TRUE),
            locations = cbind(rep(0.8, 6), 0), effect = 2,
            class_share = c(0.5, 0.5), style_share = c(0.6, 0.4)),
  r2 = list(seed = 20261219, n = 1000L, style = "midpoint",
            intercepts = matrix(c(0, 0.3, 0.2, -0.2), 5, 4, byrow = TRUE),
            locations = cbind(c(0.9, 0.7, 1.1, 0.8, 1.0), 0), effect = 1.5,
            class_share = c(0.45, 0.55), style_share = c(0.65, 0.35)),
  # Class 1 is high on the first three items and class 2 on the last three. (A
  # first draft with three classes ordered on one line, locations near 1.3,
  # 0.6 and 0 on every item, had several local maxima; it was replaced before
  # any comparison was stored.)
  r3 = list(seed = 20261220, n = 1500L, style = "extreme",
            intercepts = matrix(c(0, 0.5, 0.8, 0.5, 0), 6, 5, byrow = TRUE),
            locations = cbind(c(1.5, 1.3, 1.4, 0, 0, 0), c(0, 0, 0, 1.4, 1.5, 1.3), 0),
            effect = 1.8, class_share = c(0.3, 0.4, 0.3), style_share = c(0.55, 0.45)))

data_path <- function(name) {
  file.path("tests", "equivalence", "data", sprintf("response-style-%s.dat", name))
}
data <- lapply(designs, function(design) {
  do.call(draw, design[c("seed", "n", "style", "intercepts", "locations", "effect",
                         "class_share", "style_share")])
})
invisible(lapply(names(designs), function(name) {
  stopifnot("every category of every item is observed" =
              all(vapply(data[[name]], function(item) length(unique(item)), integer(1L)) ==
                    ncol(designs[[name]]$intercepts)))
  utils::write.table(data[[name]], data_path(name), sep = "\t", quote = FALSE,
                     row.names = FALSE)
  utils::write.table(data[[name]], file.path(kit, paste0(name, ".dat")), quote = FALSE,
                     row.names = FALSE, col.names = FALSE)
}))

# ---- Mplus ------------------------------------------------------------------

number <- function(value) formatC(value, format = "f", digits = 4)

# A linear combination as Mplus's MODEL CONSTRAINT reads it.
combination <- function(terms) {
  kept <- terms[vapply(terms, function(term) term$weight != 0, logical(1L))]
  if (length(kept) == 0L) return("0")
  paste(vapply(kept, function(term) {
    sprintf("%s %s*%s", if (term$weight < 0) "-" else "+", number(abs(term$weight)), term$name)
  }, character(1L)), collapse = " ")
}

mplus_input <- function(name) {
  design <- designs[[name]]
  n_items <- nrow(design$intercepts)
  k <- ncol(design$intercepts)
  n_classes <- length(design$class_share)
  score <- style_scores(k, design$style)
  cells <- expand.grid(logit = seq_len(k - 1L), item = seq_len(n_items),
                       style = 1:2, class = seq_len(n_classes))
  cells$label <- sprintf("l%d", seq_len(nrow(cells)))
  statements <- unlist(lapply(seq_len(n_classes), function(class) {
    unlist(lapply(1:2, function(style) {
      rows <- cells[cells$class == class & cells$style == style, ]
      c(sprintf("  %%c#%d.s#%d%%", class, style),
        sprintf("  [q%d#%d] (%s);", rows$item, rows$logit, rows$label))
    }))
  }))
  # Logit m against the last category K:
  # (a_m - a_K) + (m - K) b_c + d_s (e_m - e_K), a_1 = 0, b_C = 0, d_1 = 0.
  constraints <- vapply(seq_len(nrow(cells)), function(index) {
    row <- cells[index, ]
    terms <- list(
      list(weight = as.numeric(row$logit > 1L), name = sprintf("a%d_%d", row$item, row$logit)),
      list(weight = -1, name = sprintf("a%d_%d", row$item, k)),
      list(weight = if (row$class < n_classes) row$logit - k else 0,
           name = sprintf("b%d_%d", row$item, row$class)),
      list(weight = if (row$style == 2L) score[[row$logit]] - score[[k]] else 0, name = "d"))
    sprintf("  %s = %s;", row$label, combination(terms))
  }, character(1L))
  new <- c(
    unlist(lapply(seq_len(n_items), function(j) {
      sprintf("a%d_%d*%s", j, 2:k, number(design$intercepts[j, -1L]))
    })),
    unlist(lapply(seq_len(n_items), function(j) {
      sprintf("b%d_%d*%s", j, seq_len(n_classes - 1L), number(design$locations[j, -n_classes]))
    })),
    sprintf("d*%s", number(design$effect)))
  c(sprintf("TITLE: response style, %s, %s", name, design$style),
    sprintf("DATA: FILE IS %s.dat;", name),
    sprintf("VARIABLE: NAMES ARE q1-q%d;", n_items),
    sprintf("  NOMINAL = q1-q%d;", n_items),
    sprintf("  CLASSES = c (%d) s (2);", n_classes),
    "ANALYSIS: TYPE = MIXTURE;",
    "  ESTIMATOR = ML;",
    "  PARAMETERIZATION = LOGLINEAR;",
    "  STARTS = 200 50;",
    "  PROCESSORS = 1;",
    "  MCONVERGENCE = 0.0000001;",
    "  LOGCRITERION = 0.00000001;",
    "  MITERATIONS = 5000;",
    "MODEL:",
    "  %OVERALL%",
    sprintf("  [c#%d*%s];", seq_len(n_classes - 1L),
            number(log(design$class_share[-n_classes] / design$class_share[[n_classes]]))),
    sprintf("  [s#1*%s];", number(log(design$style_share[[1L]] / design$style_share[[2L]]))),
    statements,
    "MODEL CONSTRAINT:",
    sprintf("  NEW(%s);", new),
    constraints,
    "OUTPUT: TECH1;")
}

mplus_new <- function(lines) {
  from <- grep("^New/Additional Parameters", lines)[[1L]]
  ends <- which(!nzchar(trimws(lines)))
  block <- lines[seq.int(from + 1L, min(ends[ends > from]) - 1L)]
  data.frame(parameter = tolower(sub("^ +([A-Z0-9_]+) .*$", "\\1", block)),
             estimate = vapply(block, function(row) printed_numbers(row)[[1L]], numeric(1L),
                               USE.NAMES = FALSE))
}

# Class proportions of each class variable, based on the estimated model.
mplus_proportions <- function(lines) {
  from <- grep("^FINAL CLASS COUNTS AND PROPORTIONS FOR EACH LATENT CLASS VARIABLE", lines)[[1L]]
  stopifnot("the first table is of the estimated model" =
              grepl("^BASED ON THE ESTIMATED MODEL", lines[[from + 1L]]))
  to <- grep("^FINAL CLASS COUNTS AND PROPORTIONS FOR THE LATENT CLASS PATTERNS", lines)[[1L]]
  block <- lines[seq.int(from + 2L, to - 1L)]
  rows <- grep("^ +([A-Z]+ +)?[0-9]+ +[0-9.]+ +[0-9.]+ *$", block)
  named <- grep("^ +[A-Z]+ +[0-9]+ ", block)
  variable <- sub("^ +([A-Z]+) .*$", "\\1", block[named])[findInterval(rows, named)]
  fields <- strsplit(trimws(sub("^ +[A-Z]+", "", block[rows])), " +")
  data.frame(class_variable = tolower(variable),
             class = vapply(fields, function(field) as.integer(field[[1L]]), integer(1L)),
             proportion = vapply(fields, function(field) as.numeric(field[[3L]]), numeric(1L)))
}

mplus <- lapply(names(designs), function(name) {
  writeLines(mplus_input(name), file.path(kit, paste0(name, ".inp")))
  lines <- run_mplus(kit, name)
  stopifnot("the best log likelihood was replicated" =
              !any(grepl("BEST LOGLIKELIHOOD VALUE WAS NOT REPLICATED", lines)))
  label <- data.frame(data = name, style = designs[[name]]$style)
  list(version = mplus_version(lines), fit = cbind(label, mplus_fit(lines)),
       parameters = cbind(label, mplus_new(lines)),
       proportions = cbind(label, mplus_proportions(lines)))
})
versions <- unique(vapply(mplus, `[[`, character(1L), "version"))
stopifnot("one Mplus version" = length(versions) == 1L)
bind <- function(results, part) do.call(rbind, lapply(results, `[[`, part))
write_fixture(list(
  fit = bind(mplus, "fit"), parameters = bind(mplus, "parameters"),
  proportions = bind(mplus, "proportions"),
  provenance = list(
    program = "Mplus", version = versions,
    generated_by = "tests/equivalence/fixtures/make-response-style.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data_record(data_path(names(designs))),
    source = paste(
      "Mplus", versions, "run by the generator: NOMINAL items, two independent class",
      "variables (PARAMETERIZATION = LOGLINEAR), every nominal logit written in MODEL",
      "CONSTRAINT as the adjacent-category model with a response-style term; ML,",
      "STARTS = 200 50 around the generating values, PROCESSORS = 1; inputs and outputs in",
      "equivalence/class-trees-response-styles/parity/<data>"))),
  "response-style-mplus.json")

# ---- Latent GOLD ------------------------------------------------------------

latentgold_input <- function(name) {
  design <- designs[[name]]
  items <- names(data[[name]])
  term <- if (identical(design$style, "extreme")) "ers" else "mrs"
  c("//LG6.1//", "version = 6.1", sprintf("infile '%s.txt'", name), "", "model",
    sprintf("title '%s';", name),
    "options",
    "   maxthreads=1;",
    "   algorithm",
    "      tolerance=1e-010 emtolerance=1e-010 emiterations=5000 nriterations=500;",
    "   startvalues",
    "      seed=1 sets=100 tolerance=1e-005 iterations=250;",
    "   bayes",
    "      categorical=0 variances=0 latent=0 poisson=0;",
    "   missing includeall;",
    "   output",
    "      parameters=first standarderrors profile;",
    "variables",
    sprintf("   dependent %s;", paste(sprintf("%s ordinal", items), collapse = ", ")),
    sprintf("   latent Cluster nominal %d, Style nominal 2;", length(design$class_share)),
    "equations",
    "   Cluster <- 1;",
    "   Style <- 1;",
    # One label on the style term of every item: one parameter for all.
    sprintf("   %s <- 1 + Cluster + (d~%s) Style;", items, term),
    "end model")
}

latentgold <- lapply(names(designs), function(name) {
  writeLines(latentgold_input(name), file.path(kit, paste0(name, ".lgs")))
  text <- file.path(kit, paste0(name, ".txt"))
  stopifnot(file.copy(data_path(name), text, overwrite = TRUE))
  lines <- run_latentgold(kit, name, text)
  # "q1 <- Style(2)": the one style parameter, printed under every item.
  field <- function(pattern) {
    as.numeric(strsplit(grep(pattern, lines, value = TRUE)[[1L]], "\t")[[1L]][[4L]])
  }
  cbind(data.frame(data = name, style = designs[[name]]$style), latentgold_fit(lines),
        style_effect = field("^q1\t<-\tStyle\\(2\\)\t"),
        style_logit = field("^Style\\(2\\)\t<-\t1\t"))
})
write_fixture(list(
  fit = do.call(rbind, latentgold),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-response-style.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data_record(data_path(names(designs))),
    source = paste(
      "Latent GOLD 6.1 Syntax module under Wine, run by the generator: ordinal",
      "dependents, a nominal Cluster and a nominal Style with one ~ers or ~mrs",
      "parameter for all items; ML (Bayes constants 0), tolerance 1e-10, 100 start",
      "sets; syntax and listings in equivalence/class-trees-response-styles/parity/<data>"))),
  "response-style-latentgold.json")
