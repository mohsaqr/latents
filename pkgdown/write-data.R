# Writes every dataset of latents as a CSV file, and all of them in one ZIP
# file, into a folder of the pkgdown site's assets. The pkgdown workflow runs it
# before building the site, so the downloads always match the package data.

#' Write the package datasets as CSV files
#'
#' @param dir The folder to write into, created when missing.
#' @return The paths written, invisibly: one CSV per dataset and the ZIP file.
write_data_csv <- function(dir = file.path("pkgdown", "assets", "data")) {
  stopifnot("`dir` must be a single path" = is.character(dir) && length(dir) == 1L)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  names <- utils::data(package = "latents")$results[, "Item"]
  stopifnot("latents has datasets" = length(names) > 0L)
  csv <- vapply(names, \(name) {
    path <- file.path(dir, paste0(name, ".csv"))
    utils::write.csv(getExportedValue("latents", name), path, row.names = FALSE,
                     fileEncoding = "UTF-8")
    path
  }, character(1))
  zip_path <- file.path(dir, "latents-data.zip")
  unlink(zip_path)
  status <- utils::zip(zip_path, csv, flags = "-j -q")
  stopifnot("the ZIP file was written" = identical(as.integer(status), 0L))
  invisible(c(unname(csv), zip_path))
}
