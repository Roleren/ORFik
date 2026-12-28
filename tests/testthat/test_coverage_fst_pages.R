context("coverageByTranscriptFST pages")
library(ORFik)
library(data.table)

# Two 10 bp pages on chromosome 1, values = genomic position (reverse file + 100)
cov_fst_two_pages <- function() {
  td <- tempfile("fst_pages_"); dir.create(td)
  f <- file.path(td, paste0("coverage_1_part", c(1, 2, 1, 2), "_",
                            rep(c("forward", "reverse"), each = 2), ".fst"))
  fst::write_fst(data.table(S1 = 1:10, S2 = -(1:10)), f[1])
  fst::write_fst(data.table(S1 = 11:20, S2 = -(11:20)), f[2])
  fst::write_fst(data.table(S1 = 101:110, S2 = -(101:110)), f[3])
  fst::write_fst(data.table(S1 = 111:120, S2 = -(111:120)), f[4])
  index <- data.table(chr = "1", start = c(1L, 11L), end = c(10L, 20L),
                      file_forward = f[1:2], file_reverse = f[3:4])
  fst::write_fst(index, file.path(td, "coverage_index.fst"))
  file.path(td, "coverage_index.fst")
}

expected_pages <- list(plus = c(8:13), minus = c(113:108),
                       minus2 = c(116, 115, 103, 102),
                       plus2 = c(2, 3, 15, 16))
grl_pages <- GRangesList(plus = GRanges("1:8-13:+"), minus = GRanges("1:8-13:-"),
                         minus2 = GRanges(c("1:15-16:-", "1:2-3:-")),
                         plus2 = GRanges(c("1:2-3:+", "1:15-16:+")))

test_that("coverageByTranscriptFST: minus strand exon over a page boundary is reversed as a whole", {
  index <- cov_fst_two_pages()
  res <- coverageByTranscriptFST(grl_pages, index)
  expect_equal(lapply(res, function(x) x$S1), expected_pages)
  expect_equal(res$minus$S2, -expected_pages$minus)
  # Single transcript and column subset
  expect_equal(coverageByTranscriptFST(grl_pages["minus"], index, "S1")[[1]]$S1,
               expected_pages$minus)
})

test_that("coverageByTranscriptFST: page boundary order also in the single range reader", {
  index <- cov_fst_two_pages()
  testthat::local_mocked_bindings(.fst_multi_range_available = function() FALSE,
                                  .package = "ORFik")
  res <- coverageByTranscriptFST(grl_pages, index)
  expect_equal(lapply(res, function(x) x$S1), expected_pages)
})
