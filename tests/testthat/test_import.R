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

test_that("export.ofst / getGRanges: strand factors with other level order keep their strands", {
  tf <- tempfile(fileext = ".ofst")
  d <- data.frame(seqnames = "1", start = 1:3, width = 1L,
                  strand = factor(c("+", "-", "*")))
  export.ofst(d, tf)
  expect_identical(as.character(strand(import.ofst(tf))), c("+", "-", "*"))
  d2 <- data.frame(seqnames = "1", start = 1:2, width = 1L,
                   strand = factor(c("-", "+"), levels = c("-", "+")))
  export.ofst(d2, tf)
  expect_identical(as.character(strand(import.ofst(tf))), c("-", "+"))
  g <- ORFik:::getGRanges(data.table::data.table(seqnames = "1", start = 1:2,
    strand = factor(c("-", "+"), levels = c("-", "+"))))
  expect_true(validObject(g))
  expect_identical(as.character(strand(g)), c("-", "+"))
})

test_that("getGAlignments / pairs: meta columns by name, any column order", {
  d <- data.table::data.table(seqnames = "1", start = c(1L, 5L), score = c(3L, 7L),
                              cigar = "3M", strand = c("+", "-"))
  ga <- ORFik:::getGAlignments(d)
  expect_identical(mcols(ga)$score, c(3L, 7L))
  expect_identical(as.character(strand(ga)), c("+", "-"))
  expect_identical(colnames(mcols(ga)), "score")
  tf <- tempfile(fileext = ".ofst")
  ref <- GenomicAlignments::GAlignments(c("1", "1"), c(1L, 5L), c("3M", "2M"), strand = c("+", "-"),
                                        score = c(3L, 7L), size = c(30L, 31L))
  export.ofst(ref, tf)
  expect_identical(import.ofst(tf), ref)
  p <- data.frame(seqnames = "1", score = 2L, start1 = 1L, start2 = 10L,
                  cigar1 = "3M", cigar2 = "3M", strand = "+")
  gp <- ORFik:::getGAlignmentsPairs(p)
  expect_identical(mcols(gp)$score, 2L)
  expect_identical(start(GenomicAlignments::first(gp)), 1L)
})

test_that("import.ofst: seqinfo with other chromosome order gives valid objects", {
  tf <- tempfile(fileext = ".ofst")
  si <- Seqinfo(c("1", "2", "3"), c(100L, 200L, 300L))
  gr <- GRanges(c("2", "1"), IRanges(c(5, 6), width = 1), "+", score = 1:2)
  export.ofst(gr, tf)
  x <- import.ofst(tf, seqinfo = si)
  expect_true(validObject(x))
  expect_identical(as.character(seqnames(x)), c("2", "1"))
  expect_identical(unname(seqlengths(x)[as.character(seqnames(x))]), c(200L, 100L))
  ga <- GenomicAlignments::GAlignments(c("2", "1"), c(5L, 6L), c("3M", "3M"),
                                       strand = c("+", "-"))
  export.ofst(ga, tf)
  y <- import.ofst(tf, seqinfo = si)
  expect_true(validObject(y))
  expect_identical(as.character(seqnames(y)), c("2", "1"))
  expect_error(import.ofst(tf, seqinfo = Seqinfo("1", 100L)), "missing chromosomes")
})
