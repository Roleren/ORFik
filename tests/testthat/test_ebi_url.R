context("EBI url lookup")
library(ORFik)

test_that("find_url_ebi_safe retries a failing ENA API and then succeeds", {
  calls <- 0
  testthat::local_mocked_bindings(
    ebi_filereport_read = function(url) {
      calls <<- calls + 1
      if (calls < 3) stop("cannot open URL '", url, "'")
      data.table::data.table(run_accession = "SRR1", sra_ftp = "ftp.sra.ebi.ac.uk/vol1/srr/SRR1")
    }, .package = "ORFik")
  testthat::local_mocked_bindings(Sys.sleep = function(time) invisible(NULL), .package = "base")
  res <- ORFik:::find_url_ebi_safe("SRR1", ebi_file_format = "sra_ftp", convert_to_ascp = TRUE)
  expect_equal(calls, 3)
  expect_equal(res, "era-fasp@fasp.sra.ebi.ac.uk:vol1/srr/SRR1")
})

test_that("persistent ENA failure returns no urls (or errors with stop.on.error)", {
  testthat::local_mocked_bindings(
    ebi_filereport_read = function(url) stop("cannot open URL '", url, "'"), .package = "ORFik")
  testthat::local_mocked_bindings(Sys.sleep = function(time) invisible(NULL), .package = "base")
  expect_warning(res <- ORFik:::find_url_ebi_safe("SRR1", ebi_file_format = "sra_ftp"),
                 "ENA filereport failed")
  expect_identical(res, character())
  expect_error(ORFik:::find_url_ebi_safe("SRR1", stop.on.error = TRUE), "after 4 attempts")
})

test_that("empty sra_ftp or empty ENA answer gives no urls", {
  testthat::local_mocked_bindings(
    ebi_filereport_read = function(url) data.table::data.table(run_accession = "SRR31521213",
                                                               sra_aspera = NA, sra_ftp = NA),
    .package = "ORFik")
  expect_identical(ORFik:::find_url_ebi_safe("SRR31521213", ebi_file_format = "sra_ftp",
                                             convert_to_ascp = TRUE), character())
  testthat::local_mocked_bindings(ebi_filereport_read = function(url) data.table::data.table(),
                                  .package = "ORFik")
  expect_identical(ORFik:::find_url_ebi_safe("SRR1"), character())
  expect_identical(ORFik:::find_url_ebi_safe("PRJ1", SRR = "SRR1"), character())
})

test_that("download.SRA falls back to fastq-dump when ENA lookup fails", {
  testthat::local_mocked_bindings(
    ebi_filereport_read = function(url) stop("cannot open URL"), .package = "ORFik")
  testthat::local_mocked_bindings(Sys.sleep = function(time) invisible(NULL), .package = "base")
  outdir <- tempfile(); dir.create(outdir)
  fake_dump <- file.path(outdir, "fake-fastq-dump.sh")
  writeLines(c("#!/bin/sh", paste0("touch ", outdir, "/$1.fastq.gz")), fake_dump)
  Sys.chmod(fake_dump, "755")
  res <- suppressWarnings(download.SRA("SRR1", outdir, rename = FALSE, fastq.dump.path = fake_dump,
                                       BPPARAM = BiocParallel::SerialParam()))
  expect_equal(basename(res), "SRR1.fastq.gz")
})
