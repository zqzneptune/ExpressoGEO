# All tests run offline: download.file() and install.packages() are always mocked.

test_that("custom_cdf_pkg_name() follows the BrainArray naming scheme", {
  expect_identical(custom_cdf_pkg_name("hgu133plus2", "hs", "ensg"), "pd.hgu133plus2.hs.ensg")
  expect_identical(custom_cdf_pkg_name("mogene10st", "mm", "entrezg"), "pd.mogene10st.mm.entrezg")
})

test_that("custom_cdf_url() maps version and gene map to the download path", {
  expect_identical(
    custom_cdf_url("pd.hgu133plus2.hs.ensg", "25.0.0", "ensg"),
    paste0("http://brainarray.mbni.med.umich.edu/customcdf/25.0.0/ensg.download/",
           "pd.hgu133plus2.hs.ensg_25.0.0.tar.gz")
  )
  expect_identical(
    custom_cdf_url("pd.rat2302.rn.entrezg", "24.0.0", "entrezg"),
    paste0("http://brainarray.mbni.med.umich.edu/customcdf/24.0.0/entrezg.download/",
           "pd.rat2302.rn.entrezg_24.0.0.tar.gz")
  )
})

test_that("invalid CDF arguments are rejected before any download", {
  local_mocked_bindings(
    download.file = function(...) stop("download attempted"),
    install.packages = function(...) stop("install attempted")
  )
  expect_error(install_custom_cdf("../evil", "hs", "25.0.0", "ensg"), "'platform_name'")
  expect_error(install_custom_cdf(NA_character_, "hs", "25.0.0", "ensg"), "'platform_name'")
  expect_error(install_custom_cdf("hugene10st", "human", "25.0.0", "ensg"), "'species_code'")
  expect_error(install_custom_cdf("hugene10st", "hs", "25", "ensg"), "'cdf_version'")
  expect_error(install_custom_cdf("hugene10st", "hs", 25, "ensg"), "'cdf_version'")
  expect_error(install_custom_cdf("hugene10st", "hs", "25.0.0", c("ensg", "entrezg")), "'cdf_gene_map'")
})

test_that("download problems raise an error that names the URL and skip installation", {
  url <- "customcdf/25.0.0/ensg.download/pd.notachip.hs.ensg_25.0.0.tar.gz"
  installed <- FALSE
  failures <- list(
    function(...) stop("cannot open URL"),
    function(...) warning("downloaded length 10 != reported length 20"),
    function(...) 1L
  )
  for (failure in failures) {
    local_mocked_bindings(
      download.file = failure,
      install.packages = function(...) installed <<- TRUE
    )
    expect_error(
      suppressMessages(install_custom_cdf("notachip", "hs", "25.0.0", "ensg")),
      paste0("Failed to download .*", url)
    )
  }
  expect_false(installed)
})

test_that("a failed installation raises an error", {
  requested <- NULL
  local_mocked_bindings(
    download.file = function(url, destfile, ...) {
      requested <<- url
      0L
    },
    install.packages = function(...) invisible(NULL)
  )
  expect_error(
    suppressMessages(install_custom_cdf("notachip", "hs", "25.0.0", "ensg")),
    "Failed to install and load custom CDF package pd.notachip.hs.ensg"
  )
  expect_identical(requested, custom_cdf_url("pd.notachip.hs.ensg", "25.0.0", "ensg"))
})
