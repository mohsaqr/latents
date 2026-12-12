# Writes fixtures/growth-integrated-latentgold.json, the Latent GOLD 6.1
# reference of test-growth-integrated.R, from the write files of the kit
# equivalence/growth-integrated/latentgold (syntax in kit/, listings and write
# files in returned/):
#
#   cens, at 10 and 30 nodes   User's Guide example 8.3's data and model with one
#                              residual variance: censored normal from below at
#                              0, Class <- 1 + x, two correlated case-level
#                              factors (random intercept and slope)
#   zip, at 10, 50 and 100     example 8.5 part 1 (Mplus's model): zero-inflated
#                              Poisson with the structural zero per record
#                              (Cluster nominal 1 zeroinflated, Cluster <- 1 +
#                              time + time2), GClass group nominal 2 on x, one
#                              group-level factor (random intercept)
#
# Latent GOLD integrates the factors with a non-adaptive Gauss-Hermite product
# rule of `nodes` points a factor. Each run's parameters are the write file's
# Parameters line in its order (stated in `order`) and the factor covariances.
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-growth-integrated-latentgold.R

kit <- file.path("equivalence", "growth-integrated", "latentgold")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/growth-integrated/latentgold is restored" = dir.exists(kit))

read_write <- function(name) {
  lines <- readLines(file.path(kit, "returned", paste0(name, "_write.txt")))
  field <- function(label) {
    line <- grep(sprintf(",%s,", label), lines, value = TRUE, fixed = TRUE)[[1L]]
    as.numeric(utils::tail(strsplit(line, ",", fixed = TRUE)[[1L]], -5L))
  }
  list(log_likelihood = field("Statistics")[[1L]], parameters = field("Parameters"),
       standard_errors = field("Parameters-SE"), covariance = field("(Co)variancesLatent"))
}

runs <- data.frame(run = c("censq", "cens30", "zipq", "zip50", "zip100"),
                   model = c("cens", "cens", "zip", "zip", "zip"),
                   nodes = c(10L, 30L, 10L, 50L, 100L))
content <- list(
  runs = lapply(seq_len(nrow(runs)), \(i) {
    c(as.list(runs[i, ]), read_write(runs$run[[i]]))
  }),
  order = list(
    cens = c("class 2 logit", "class 2 logit x", "chol F0", "chol F1", "chol F0 F1",
             "class 1 intercept", "class 2 intercept", "class 1 time", "class 2 time",
             "x", "timex", "residual variance"),
    zip = c("class 2 logit", "class 2 logit x", "chol GF0", "inflation logit",
            "inflation time", "inflation time2", "class 1 intercept", "class 2 intercept",
            "class 1 time", "class 2 time", "class 1 time2", "class 2 time2", "x", "timex")),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-growth-integrated-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(c("tests/equivalence/data/growth-integrated-ex8.3.dat",
                    "tests/equivalence/data/growth-integrated-ex8.5a.dat"),
                  \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("Latent GOLD 6.1 Syntax module under Wine, kit",
                   "equivalence/growth-integrated/latentgold (kit/cens*.lgs, kit/zip*.lgs;",
                   "returned/*_write.txt); long data written from the Mplus files")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "growth-integrated-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
