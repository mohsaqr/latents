# Reference values of lta(random_intercept = TRUE, weights = ): Mplus Demo
# 9.1.1 on data set e of the ri-lta kit (10000 persons, two occasions of two
# binary items) with a sampling weight per person,
# w = 0.5 + ((7919 * id) mod 1000) / 500. Run from the package root, after
# the kit's run (equivalence/ri-lta-weights/mplus-demo/e_ri_weighted.inp,
# `mpdemo e_ri_weighted.inp e_ri_weighted.out`):
#   Rscript tests/equivalence/fixtures/make-lta-random-intercept-weights.R
# Reads the saved results (e_ri_weighted.res: estimates, standard errors,
# then the fit statistics, in TECH1 order) and writes the long data and the
# fixture.

kit <- file.path("equivalence", "ri-lta-weights", "mplus-demo")
wide <- utils::read.table(file.path(kit, "e-weighted.dat"),
                          col.names = c("id", "u11", "u12", "u21", "u22", "w"))
long <- stats::reshape(
  wide, direction = "long", idvar = "id", timevar = "time", times = 1:2,
  varying = list(u1 = c("u11", "u21"), u2 = c("u12", "u22")), v.names = c("u1", "u2"))
long <- long[order(long$id, long$time), c("id", "time", "u1", "u2", "w")]
data_path <- file.path("tests", "equivalence", "data", "lta-random-intercept-weights-e.dat")
utils::write.table(long, data_path, row.names = FALSE, quote = FALSE)

saved <- scan(file.path(kit, "e_ri_weighted.res"), quiet = TRUE)
names_of <- c("loading_u1", "loading_u2", "threshold_c1_u1", "threshold_c1_u2",
              "threshold_c2_u1", "threshold_c2_u2", "c1_mean", "c2_mean", "c2_on_c1")
stopifnot("the saved results hold 9 estimates, 9 errors and the fit" =
            length(saved) >= 21L && isTRUE(all.equal(saved[[19L]], 9)))
fixture <- list(
  provenance = list(
    program = "Mplus Demo", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-lta-random-intercept-weights.R",
    generated_at = format(Sys.Date()),
    data = list(list(path = data_path,
                     sha256 = unname(tools::sha256sum(data_path)))),
    source = paste("equivalence/ri-lta-weights/mplus-demo/e_ri_weighted.res: TYPE = MIXTURE,",
                   "ESTIMATOR = MLR, WEIGHT = w, ALGORITHM = INTEGRATION,",
                   "INTEGRATION = GAUSSHERMITE(30), STARTS = 400 100")),
  estimate = as.list(stats::setNames(saved[1:9], names_of)),
  standard_error = as.list(stats::setNames(saved[10:18], names_of)),
  n_parameters = saved[[19L]], log_likelihood = saved[[20L]],
  scaling_correction = saved[[21L]])
jsonlite::write_json(fixture, file.path("tests", "equivalence", "fixtures",
                                        "lta-random-intercept-weights-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE)
