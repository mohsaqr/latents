# The data sets and two-class fits of equivalence/mplus-fixtures case 16 (probit and
# nominal regression mixtures), read from data/probit-nominal.dat. Used by
# test-probit-nominal-regression.R (references in R) and
# test-probit-nominal-programs.R (Mplus 9.1.1 and Latent GOLD 6.1).

# The four latents data sets of the file: rows (o, x, z, m), the binary panel
# (id, wave, u) and the nominal panel (id, wave, y). The file codes latents'
# nominal a, b, c as 2, 0, 1 (Mplus's reference is its last category).
probit_nominal_data <- function() {
  path <- reference_data("data/probit-nominal.dat")
  data <- stats::setNames(utils::read.table(path, na.strings = "."),
                          c("o", "x", "m", "z", paste0("b", 1:5), paste0("n", 1:4)))
  category <- \(code) factor(c("b", "c", "a")[code + 1L], levels = c("a", "b", "c"))
  long <- function(columns) {
    wide <- as.matrix(data[!is.na(data[[columns[[1L]]]]), columns])
    data.frame(id = rep(seq_len(nrow(wide)), each = length(columns)),
               wave = rep(seq_along(columns) - 1L, nrow(wide)), value = as.vector(t(wide)))
  }
  binary <- long(paste0("b", 1:5))
  nominal <- long(paste0("n", 1:4))
  list(rows = data.frame(o = data$o, x = data$x, z = data$z, m = category(data$m)),
       binary = data.frame(id = binary$id, wave = binary$wave, u = binary$value),
       nominal = data.frame(id = nominal$id, wave = nominal$wave, y = category(nominal$value)))
}

# The two-class fits of case 16, as it states them; fitted once.
probit_nominal_fits <- local({
  fits <- NULL
  function() {
    if (!is.null(fits)) return(fits)
    sets <- probit_nominal_data()
    control <- list(n_starts = 20, seed = 1, tol = 1e-12, max_iter = 5000)
    call <- \(...) do.call(mixture_regression, c(list(...), control))
    fits <<- list(
      ordprobit = call(formula = o ~ x, data = sets$rows, n_classes = 2, family = "ordinal",
                       link = "probit"),
      binprobit = call(formula = u ~ wave, data = sets$binary, n_classes = 2, family = "binomial",
                       link = "probit", id = "id", class_level = "group"),
      nominal = call(formula = m ~ x + z, data = sets$rows, n_classes = 2, family = "nominal",
                     common = "z"),
      nominaltraj = call(formula = y ~ wave, data = sets$nominal, n_classes = 2, family = "nominal",
                         id = "id", class_level = "group"))
    fits
  }
})

# A fit's coefficient table with a category column ("" for probit).
coefficient_table <- function(fit) {
  table <- as.data.frame(get_results(fit, "coefficients"))
  if (!"category" %in% names(table)) table$category <- ""
  table
}
