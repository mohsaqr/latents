# equivalence/latentgold-step-one, case s03: the GitHub runner (R 4.6.2, x86_64) regenerated latents'
# modal assignments W with other class numbers than the kit's (written on ci, arm64). How many of the
# ten starts reach the maximum, and how close are they? Then the kit's renumbering (common.R).
# Run on ci: R CMD INSTALL . && Rscript validation/ci-diagnostics-2026-11-29/step-one-s03.R
suppressPackageStartupMessages(library(latents))
setwd("equivalence")
source(file.path("latentgold", "compare-functions.R"))
source(file.path("latentgold-step-one", "common.R"))
made <- step_case("s03")
starts <- as.data.frame(get_results(made$fit, "starts"))
print(starts, digits = 15, row.names = FALSE)
best <- max(starts$log_likelihood, na.rm = TRUE)
cat(sprintf("starts within 1e-6 of the best: %d of %d; spread among them %.3e\n",
            sum(starts$log_likelihood >= best - 1e-6, na.rm = TRUE), nrow(starts),
            diff(range(starts$log_likelihood[starts$log_likelihood >= best - 1e-6], na.rm = TRUE))))
kept <- utils::read.delim(file.path("latentgold-step-one", "kit", "s03.dat"))$W
cat("regenerated (after renumbering) vs kit W:\n")
print(table(regenerated = made$fit$subject_profiles, kit = kept))
print(sessionInfo()$platform); print(extSoftVersion()[["BLAS"]])
