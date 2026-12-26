context("shift footprints")
library(ORFik)
df <- ORFik.template.experiment()
df_z <- ORFik.template.experiment.zf()

test_that("import ofst works", {
  reads <- fimport(filepath(df[1,], "default"))
  reads2 <- import.ofst(filepath(df[1,], "default"))
  expect_is(reads, "GRanges")
  expect_equal(length(reads), 102)
  expect_identical(reads, reads2)
})

test_that("import bam works", {
  reads <- fimport(filepath(df_z[1,], "default"))
  reads2 <- readBam(filepath(df_z[1,], "default"))
  expect_is(reads, "GAlignments")
  expect_equal(length(reads), 16649)
  expect_identical(reads, reads2)
})


test_that("fimport: data.table input with forward and reverse columns", {
  dir <- system.file("extdata/Homo_sapiens_sample/bigwig", "", package = "ORFik")
  fw <- file.path(dir, "RFP_Mutant_rep1_forward.bigWig")
  rv <- file.path(dir, "RFP_Mutant_rep1_reverse.bigWig")
  expected <- fimport(c(fw, rv))
  expect_identical(fimport(data.table::data.table(forward = fw, reverse = rv)), expected)
  expect_error(fimport(data.table::data.table(a = fw, b = rv)), "2 columns")
  expect_error(fimport(data.table::data.table(forward = fw)), "2 columns")
})
