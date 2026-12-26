context("coverage / windows / counts review 2026-12-26")
library(ORFik)

test_that("scaledWindowPositions caps each window at its own scaleTo (vector scaleTo)", {
  # width 41 with 14 codons: ceiling((14 / 41) * 41) is 15 in floating point
  grl <- GRangesList(a = GRanges("chr1", IRanges(1, 30), "+"),
                     b = GRanges("chr1", IRanges(101, 141), "+"))
  reads <- GRanges("chr1", IRanges(c(1:30, 101:141), width = 1), "+", score = 1L)
  scaleTo <- c(10, 14)
  d <- scaledWindowPositions(grl, reads, scaleTo, scoring = NULL)
  expect_equal(d[, max(position), by = genes]$V1, scaleTo)
  # gene a is untouched: same as scaling it alone
  a <- scaledWindowPositions(grl[1], reads, 10, scoring = NULL)
  expect_equal(d[genes == 1]$position, a$position)
  # every position of b is ceiling(14 / 41 * p), capped at 14
  expect_equal(d[genes == 2]$position, pmin(ceiling((14 / 41) * seq_len(41)), 14))
})
