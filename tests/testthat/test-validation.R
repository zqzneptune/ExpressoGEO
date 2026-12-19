test_that("process_gse() rejects invalid arguments", {
  expect_error(process_gse("GDS123"), "Invalid GSE accession")
  expect_error(process_gse(c("GSE1", "GSE2")), "Invalid GSE accession")
  expect_error(process_gse(123), "Invalid GSE accession")
  expect_error(process_gse("GSE1", output_dir = 1), "'output_dir'")
})

test_that("download_and_extract_raw_geo() rejects invalid accessions", {
  expect_error(download_and_extract_raw_geo("GSE12x", tempdir()), "Invalid GSE accession format")
})

test_that("get_geo_prefix() builds GEO series folder names", {
  expect_identical(unname(get_geo_prefix("GSE123")), "GSEnnn")
  expect_identical(unname(get_geo_prefix("GSE1234")), "GSE1nnn")
  expect_identical(unname(get_geo_prefix("GSE65656")), "GSE65nnn")
})

test_that("validate_path() checks its input", {
  expect_error(validate_path(1), "single character string")
  expect_error(validate_path(c("a", "b")), "single character string")
  expect_error(validate_path(tempfile(), must_exist = TRUE), "Path does not exist")
})
