context("txSeqsFromFa with codons split over exons")
library(ORFik)

test_that("txSeqsFromFa works on startCodons/stopCodons split over exons", {
  set.seed(7)
  genome <- Biostrings::DNAStringSet(c(chr1 = paste(sample(c("A","C","G","T"), 200, TRUE), collapse = "")))
  fa <- tempfile(fileext = ".fa")
  Biostrings::writeXStringSet(genome, fa)
  Rsamtools::indexFa(fa)
  # + strand cds: first exon 2 nt, last exon 1 nt (both codons split)
  # - strand cds: same structure mirrored
  cds <- GRangesList(
    txp = GRanges("chr1", IRanges(c(11, 21, 61), c(12, 40, 61)), "+", exon_rank = 1:3),
    txm = GRanges("chr1", IRanges(c(161, 121, 101), c(162, 140, 101)), "-", exon_rank = 1:3))
  seqlevels(cds) <- "chr1"
  sc <- startCodons(cds, is.sorted = TRUE)
  ec <- stopCodons(cds, is.sorted = TRUE)
  expect_true(anyNA(mcols(unlist(sc))$exon_rank)) # the input that used to fail
  g <- genome[[1]]
  exp_start <- c(txp = paste0(as.character(g[11:12]), as.character(g[21])),
                 txm = as.character(Biostrings::reverseComplement(g[c(140, 161, 162)])))
  exp_stop <- c(txp = paste0(as.character(g[39:40]), as.character(g[61])),
                txm = as.character(Biostrings::reverseComplement(g[c(101, 121, 122)])))
  expect_identical(as.character(txSeqsFromFa(sc, fa, is.sorted = TRUE)), exp_start)
  expect_identical(as.character(txSeqsFromFa(ec, fa, is.sorted = TRUE)), exp_stop)
  # Unchanged for normal input
  full <- txSeqsFromFa(cds, fa, is.sorted = TRUE)
  expect_identical(width(full), c(23L, 23L))
  expect_identical(substr(as.character(full), 1, 3), exp_start)
})
