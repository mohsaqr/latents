# Writes fixtures/growth-two-part-latentgold.json, the Latent GOLD 6.1
# reference of test-growth-two-part.R, from the write file of the kit
# equivalence/growth-two-part/latentgold (syntax in kit/, listing and write
# file in returned/):
#
#   tp30   tp3.dat in long form with two dependent variables, the indicator u
#          of a positive amount (nominal, logit) and its log ly (continuous,
#          missing where u = 0; missing includeall): two classes, class-specific
#          intercepts and time slopes in each, a case-level factor in each
#          (F0 in u, F1 in ly, correlated), one residual variance; 30 nodes
#
# Latent GOLD integrates the factors with a non-adaptive Gauss-Hermite product
# rule of `nodes` points a factor, and its log likelihood is that of u and ly
# (no Jacobian of the log). The parameters are the write file's Parameters
# line in its order (stated in `order`) and the factor covariances (F0, F0
# with F1, F1).
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-growth-two-part-latentgold.R

kit <- file.path("equivalence", "growth-two-part", "latentgold")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/growth-two-part/latentgold is restored" = dir.exists(kit))

lines <- readLines(file.path(kit, "returned", "tp30_write.txt"))
field <- function(label) {
  line <- grep(sprintf(",%s,", label), lines, value = TRUE, fixed = TRUE)[[1L]]
  as.numeric(utils::tail(strsplit(line, ",", fixed = TRUE)[[1L]], -5L))
}
data_path <- "tests/equivalence/data/growth-two-part-tp3.dat"
content <- list(
  run = "tp30", nodes = 30L, log_likelihood = field("Statistics")[[1L]],
  parameters = field("Parameters"), standard_errors = field("Parameters-SE"),
  covariance = field("(Co)variancesLatent"), covariance_se = field("(Co)variancesLatent-SE"),
  order = c("class 2 logit", "chol F0", "chol F1", "chol F0 F1", "u class 1 intercept",
            "u class 2 intercept", "u class 1 time", "u class 2 time", "ly class 1 intercept",
            "ly class 2 intercept", "ly class 1 time", "ly class 2 time", "residual variance"),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-growth-two-part-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(path = data_path, sha256 = unname(tools::sha256sum(data_path))),
    source = paste("Latent GOLD 6.1 Syntax module under Wine, kit",
                   "equivalence/growth-two-part/latentgold (kit/tp30.lgs,",
                   "returned/tp30_write.txt); long data written from the Mplus file")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "growth-two-part-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
