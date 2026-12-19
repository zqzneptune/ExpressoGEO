# R/utils_cdf.R

# Base URL of the BrainArray (University of Michigan) Custom CDF repository.
# It serves the `pd.*` platform design packages required by oligo. The BrainArray
# archive on Zenodo (doi:10.5281/zenodo.21986597) only holds `*probe` packages,
# so it cannot be used here. The host does not answer over HTTPS.
.CUSTOM_CDF_BASE_URL <- "http://brainarray.mbni.med.umich.edu/customcdf"

# Stop unless `x` is a single string that fully matches `pattern`.
check_cdf_arg <- function(x, arg, pattern, example) {
  if (!is.character(x) || length(x) != 1 || is.na(x) || !grepl(pattern, x)) {
    stop("'", arg, "' must be a single string like '", example, "'.", call. = FALSE)
  }
  invisible(x)
}

# Name of the custom CDF package, e.g. "pd.hgu133plus2.hs.ensg".
custom_cdf_pkg_name <- function(platform_name, species_code, cdf_gene_map) {
  check_cdf_arg(platform_name, "platform_name", "^[A-Za-z0-9.]+$", "hugene10st")
  check_cdf_arg(species_code, "species_code", "^[a-z]{2}$", "hs")
  check_cdf_arg(cdf_gene_map, "cdf_gene_map", "^[A-Za-z0-9]+$", "ensg")
  paste("pd", platform_name, species_code, cdf_gene_map, sep = ".")
}

# Download URL of the source tarball of a custom CDF package.
custom_cdf_url <- function(cdf_pkg_name, cdf_version, cdf_gene_map) {
  check_cdf_arg(cdf_version, "cdf_version", "^[0-9]+\\.[0-9]+\\.[0-9]+$", "25.0.0")
  paste0(.CUSTOM_CDF_BASE_URL, "/", cdf_version, "/", cdf_gene_map, ".download/",
         cdf_pkg_name, "_", cdf_version, ".tar.gz")
}

#' Install Custom CDF Package
#'
#' Installs a custom CDF package from mbni.org if not already installed.
#'
#' @param platform_name Cleaned platform name (e.g., "hugene10st").
#' @param species_code Two-letter species code (e.g., "hs", "mm").
#' @param cdf_version Version of the CDF (e.g., "25.0.0").
#' @param cdf_gene_map Gene mapping type (e.g., "ensg").
#' @return The name of the CDF package.
#' @importFrom utils install.packages
#' @keywords internal
install_custom_cdf <- function(platform_name, species_code, cdf_version, cdf_gene_map) {
  cdf_pkg_name <- custom_cdf_pkg_name(platform_name, species_code, cdf_gene_map)
  url_pkg <- custom_cdf_url(cdf_pkg_name, cdf_version, cdf_gene_map)

  if (requireNamespace(cdf_pkg_name, quietly = TRUE)) {
    message("Custom CDF package ", cdf_pkg_name, " is already installed.")
    return(cdf_pkg_name)
  }

  message("Custom CDF package ", cdf_pkg_name, " not found. Attempting installation.")
  message("Installing from: ", url_pkg)

  download_dir <- tempfile("custom_cdf_")
  dir.create(download_dir)
  on.exit(unlink(download_dir, recursive = TRUE), add = TRUE)
  local_pkg <- file.path(download_dir, basename(url_pkg))

  # These packages are often larger than 10 MB; the default timeout is 60 seconds.
  old_options <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(old_options), add = TRUE)

  # A warning here means a failed or incomplete download, so treat it as an error.
  download_failed <- function(e) {
    stop("Failed to download custom CDF package ", cdf_pkg_name, " from ", url_pkg,
         ": ", conditionMessage(e), call. = FALSE)
  }
  status <- tryCatch(
    download.file(url_pkg, local_pkg, mode = "wb", quiet = TRUE),
    error = download_failed,
    warning = download_failed
  )
  if (status != 0) {
    download_failed(simpleError(paste("download.file() returned status", status)))
  }

  tryCatch(
    install.packages(local_pkg, repos = NULL, type = "source"),
    error = function(e) {
      stop("Error installing custom CDF package ", cdf_pkg_name, " from ", url_pkg,
           ": ", conditionMessage(e), call. = FALSE)
    }
  )
  # install.packages() only warns when an installation fails.
  if (!requireNamespace(cdf_pkg_name, quietly = TRUE)) {
    stop("Failed to install and load custom CDF package ", cdf_pkg_name, " from ",
         url_pkg, call. = FALSE)
  }

  message("Successfully installed ", cdf_pkg_name)
  cdf_pkg_name
}
