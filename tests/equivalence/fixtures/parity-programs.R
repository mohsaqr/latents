# Shared by the make-*.R generators of the response-style, lasso DIF,
# class-variable and sample-size fixtures: run Mplus and Latent GOLD on an
# input written by the generator, read the printed results, and record the
# data files. Sourced by those generators; not a test helper.
#
# Mplus 9.1.1 is /Applications/Mplus/mplus; Latent GOLD 6.1 runs under Wine
# from a folder inside the prefix's drive_c (its batch mode reads and writes
# beside the syntax file). Every run uses one thread.

mplus_program <- "/Applications/Mplus/mplus"
wine_program <- file.path(Sys.getenv("HOME"), "Applications", "Wine Devel.app", "Contents",
                          "Resources", "wine", "bin", "wine")
wine_prefix <- file.path(Sys.getenv("HOME"), ".wine-latentgold")

# Runs `<name>.inp` in `folder` and returns the lines of `<name>.out`.
run_mplus <- function(folder, name) {
  stopifnot("Mplus is installed" = file.exists(mplus_program),
            "the input exists" = file.exists(file.path(folder, paste0(name, ".inp"))),
            "input lines are under 90 characters" =
              all(nchar(readLines(file.path(folder, paste0(name, ".inp")))) < 90L))
  system2("sh", c("-c", shQuote(sprintf("cd %s && %s %s.inp", shQuote(folder),
                                         shQuote(mplus_program), name))),
          stdout = FALSE, stderr = FALSE)
  lines <- readLines(file.path(folder, paste0(name, ".out")), warn = FALSE)
  stopifnot("Mplus terminated normally" = any(grepl("^MODEL FIT INFORMATION", lines)))
  lines
}

# Runs `<name>.lgs` (with the data files it names) in a folder of the Wine
# prefix and copies the listing back; returns the listing's lines (UTF-8).
run_latentgold <- function(folder, name, data_files, work = "parity-gap") {
  stopifnot("Wine is installed" = file.exists(wine_program),
            "the Latent GOLD prefix exists" = dir.exists(wine_prefix))
  target <- file.path(wine_prefix, "drive_c", work, name)
  unlink(target, recursive = TRUE)
  dir.create(target, recursive = TRUE)
  stopifnot(file.copy(c(file.path(folder, paste0(name, ".lgs")), data_files), target))
  command <- sprintf("cd %s && WINEPREFIX=%s %s %s %s.lgs /b /o %s.lst", shQuote(target),
                     shQuote(wine_prefix), shQuote(wine_program),
                     shQuote("C:\\Program Files\\LatentGOLD6.1\\lg61.exe"), name, name)
  system2("sh", c("-c", shQuote(command)), stdout = FALSE, stderr = FALSE)
  listing <- file.path(target, paste0(name, ".lst"))
  stopifnot("Latent GOLD wrote a listing" = file.exists(listing))
  stopifnot(file.copy(listing, file.path(folder, paste0(name, ".lst")), overwrite = TRUE))
  iconv(readLines(listing, warn = FALSE), "latin1", "UTF-8")
}

mplus_version <- function(lines) {
  sub("^Mplus VERSION ([0-9.]+).*$", "\\1", grep("^Mplus VERSION", lines, value = TRUE)[[1L]])
}

# The numbers printed on a line.
printed_numbers <- function(line) {
  as.numeric(regmatches(line, gregexpr("-?[0-9]*[.][0-9]+(E[-+]?[0-9]+)?", line))[[1L]])
}

# Log likelihood, free parameters and information criteria of an Mplus output.
mplus_fit <- function(lines) {
  first <- function(pattern) printed_numbers(grep(pattern, lines, value = TRUE)[[1L]])[[1L]]
  data.frame(
    log_likelihood = first("^ +H0 Value"),
    n_parameters = as.integer(sub(".* ", "", grep("^Number of Free Parameters", lines,
                                                   value = TRUE)[[1L]])),
    aic = first("Akaike \\(AIC\\)"), bic = first("Bayesian \\(BIC\\)"))
}

# The value Latent GOLD prints after a label of its listing.
latentgold_value <- function(lines, label) {
  hit <- grep(label, lines, fixed = TRUE, value = TRUE)
  stopifnot("the listing has the label" = length(hit) >= 1L)
  as.numeric(strsplit(hit[[1L]], "\t", fixed = TRUE)[[1L]][[2L]])
}

latentgold_fit <- function(lines) {
  data.frame(log_likelihood = latentgold_value(lines, "Log-likelihood (LL)"),
             n_parameters = as.integer(latentgold_value(lines, "Number of parameters (Npar)")))
}

data_record <- function(paths) {
  lapply(paths, \(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
}

write_fixture <- function(content, name) {
  jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", name),
                       auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}
