context("Coverage Helpers")
library(ORFik)

ORF1 <- GRanges("1", IRanges(21, 49), "+")
ORF2 <- GRanges("1", IRanges(30, 49), "+")
grl <- GRangesList("tx1_1" = ORF1, "tx1_2" = ORF2)
tx <- resize(resize(grl[1], width = 50), width = 70, fix = "end")
names(tx) <- "tx1"
footprintsGood <- GRanges("1", IRanges(seq.int(21, 49, 3), width = 1), "+")
seqlengths(footprintsGood) <- 100
footprintsGood$size <- 29
footprintsBad <- GRanges()
footprintsMiss <- GRanges("1", IRanges(500, width = 1), "+")
footprintsMiss$size <- 29

ga1 <- GAlignments(seqnames = c("1"), pos = as.integer(22), cigar = "1M1S",
                   strand = factor(c("+"), levels = c("+", "-", "*")))
ga2 <- GAlignments(seqnames = c("2"), pos = as.integer(170), cigar = "1M1S",
                   strand = factor(c("-"), levels = c("+", "-", "*")))
ga <- suppressWarnings(c(ga1, ga2))

test_that("coveragePerTiling: Input checks", {
  rle <- coveragePerTiling(grl, footprintsGood)
  expect_equal(as.integer(sum(runValue(rle))), c(10, 7))
  rle <- coveragePerTiling(grl, ga)
  expect_equal(as.integer(sum(runValue(rle))), c(1, 0))
})

test_that("coverageScorings works as intended", {
  # no reads hit
  coverage <- coveragePerTiling(grl, footprintsGood, is.sorted = TRUE,
                                as.data.table = TRUE)
  expect_is(coverage, "data.table")
  coverage2 <- coveragePerTiling(grl, footprintsGood, is.sorted = TRUE,
                                as.data.table = TRUE, drop.zero.dt = TRUE,
                                fraction = 28)
  expect_equal(nrow(coverage[count > 0,]), nrow(coverage2))
  expect_equal(unique(coverage2$fraction), 28)

  # fracPos
  dt <- coverageScorings(coverage, "fracPos")
  expect_equal(sum(dt$score), length(grl))

  # Sum
  dt <- coverageScorings(coverage, "sum")
  expect_equal(sum(dt$score), sum(countOverlaps(grl, footprintsGood)))

  # log2 sum
  dt <- coverageScorings(coverage, "log2sum")
  expect_equal(sum(dt$score[is.finite(dt$score)]),
               7)

  # Mean
  dt <- coverageScorings(coverage, "mean")
  expect_equal(sum(dt$score), 10)

  # Zscore
  dt <- coverageScorings(coverage, "zscore")
  expect_equal(round(sum(dt$score), 2), -0.11)

  # Transcript Normalized
  dt <- coverageScorings(coverage, "transcriptNormalized")
  expect_equal(round(sum(dt$score), 2), length(grl))

})

test_that("windowPerReadLength works as intended", {
  # per group coverage
  grltest <- windowPerReadLength(grl, tx, footprintsGood,
                                 scoring = "fracPos")
  expect_is(grltest, "data.table")
  expect_equal(nrow(grltest), 52)
  expect_equal(grltest$fraction[1], 29)
  expect_equal(c(min(grltest$position), max(grltest$position)), c(-5, 20))
  expect_equal(round(grltest$score[6], 3) , 0.143)
  # meta coverage
  grltest <- windowPerReadLength(grl, tx, footprintsGood)
  expect_is(grltest, "data.table")
  expect_equal(nrow(grltest), 26)
  expect_equal(round(grltest$score[6], 3) , 0.268)

  # - strand
  strand(grl) <- "-"
  strand(tx) <- "-"
  strand(footprintsGood) <- "-"
  grltest <- windowPerReadLength(grl, tx, footprintsGood,
                                 scoring = "fracPos")
  # Optimization works
  expect_equal(windowPerReadLength(grl, tx, footprintsGood,
                                   scoring = "transcriptNormalized"),
               windowPerReadLength(grl, tx, footprintsGood,
                                   scoring = "transcriptNormalized",
                                   drop.zero.dt = TRUE, append.zeroes = TRUE))
  expect_equal(windowPerReadLength(grl, tx, footprintsBad,
                                   scoring = "transcriptNormalized"),
               windowPerReadLength(grl, tx, footprintsBad,
                                   scoring = "transcriptNormalized",
                                   drop.zero.dt = TRUE, append.zeroes = TRUE))
  expect_equal(windowPerReadLength(grl, tx, footprintsMiss,
                                   scoring = "transcriptNormalized"),
               suppressWarnings(windowPerReadLength(grl, tx, footprintsMiss,
                                   scoring = "transcriptNormalized",
                                   drop.zero.dt = TRUE, append.zeroes = TRUE)))

})

test_that("windowPerReadLength works as intended strange cases", {
  # no reads hit
  grltest <- windowPerReadLength(grl, tx, footprintsBad,
                                 scoring = "fracPos")
  expect_is(grltest, "data.table")
  expect_equal(nrow(grltest), 0)
  # no grl
  grltest <- windowPerReadLength(GRangesList(), tx, footprintsGood)
  expect_is(grltest, "data.table")
  expect_equal(nrow(grltest), 0)
})

test_that("regionPerReadLength works as intended", {
  # Per frame
  grltest <- regionPerReadLength(grl, footprintsGood, scoring = "frameSumPerLG",
                                 drop.zero.dt = FALSE)
  expect_is(grltest, "data.table")
  expect_equal(nrow(grltest), 6)
  expect_equal(grltest$score[1], 10)
  expect_equal(grltest$score[4], 7)
  grltest <- regionPerReadLength(grl, footprintsGood, scoring = "frameSumPerL",
                                 drop.zero.dt = TRUE)
  expect_equal(nrow(grltest), 1)
  expect_equal(grltest$score[1], 17)
  grltest <- regionPerReadLength(grl, footprintsBad, scoring = "frameSumPerL",
                                 drop.zero.dt = TRUE)
  suppressWarnings(grltest <- regionPerReadLength(grl, footprintsMiss, scoring = "frameSumPerL",
                                 drop.zero.dt = TRUE))
  expect_is(grltest, "data.table")
  expect_equal(nrow(grltest), 0)
  expect_equal(ncol(grltest), 3)
})

test_that("coverageByTranscriptC works as intended", {
  cov <- covRleFromGR(footprintsGood)
  coverage <- ORFik:::coverageByTranscriptC(cov, grl)
  expect_is(coverage, "RleList")
  expect_equal(length(coverage), length(grl))

  # Speedup works
  grl_5k <- rep(grl, 2501)
  coverage <- ORFik:::coverageByTranscriptC(cov, grl_5k)
  expect_is(coverage, "RleList")
  expect_equal(length(coverage), length(grl_5k))
  # Missing chromosome grl is added correctly
  fp <- suppressWarnings(c(footprintsGood,
                           GRanges("2", 1, "+", seqlengths = c("2" = 10), size = 29)))
  cov <- covRleFromGR(fp)
  coverage <- ORFik:::coverageByTranscriptC(cov, grl_5k)
  expect_is(coverage, "RleList")
  expect_equal(length(coverage), length(grl_5k))
  # Unstranded (single)
  cov <- covRle(f(cov), reverse = RleList())
  coverage <- ORFik:::coverageByTranscriptC(cov, grl_5k)
  expect_is(coverage, "RleList")
  expect_equal(length(coverage), length(grl_5k))

})

test_that("coverageByTranscriptSum works as intended", {
  cov <- covRleFromGR(footprintsGood)
  coverage <- ORFik:::coverageByTranscriptSum(cov, grl)
  expect_is(coverage, "integer")
  expect_equal(length(coverage), length(grl))
  expect_equal(coverage, c(tx1_1 = 10, tx1_2 = 7))

  # Unstranded (single)
  cov <- covRle(f(cov), reverse = RleList())
  coverage <- ORFik:::coverageByTranscriptSum(cov, grl)
  expect_is(coverage, "integer")
  expect_equal(coverage, c(tx1_1 = 10, tx1_2 = 7))
})


test_that("countOverlaps(GRangesList > 5000, covRle) fast path is identical to coverageByTranscriptSum", {
  set.seed(42)
  chrs <- paste0("scaf", 1:300)
  len <- setNames(rep(5000L, length(chrs)), chrs)
  reads <- GRanges(sample(chrs, 2e4, TRUE), IRanges(sample(4900L, 2e4, TRUE), width = 1),
                   strand = sample(c("+", "-"), 2e4, TRUE), score = sample(1:5, 2e4, TRUE))
  seqlengths(reads) <- len[seqlevels(reads)]
  cov <- covRleFromGR(reads, weight = "score")
  n <- 6000
  ex <- GRanges(sample(chrs, 2 * n, TRUE), IRanges(sample(4000L, 2 * n, TRUE), width = sample(1:900, 2 * n, TRUE)),
                strand = rep(sample(c("+", "-"), n, TRUE), each = 2))
  seqlevels(ex) <- seqlevels(cov@forward)
  grl <- split(ex, rep(paste0("tx", seq_len(n)), each = 2))
  expected <- coverageByTranscriptSum(cov, grl)
  expect_identical(countOverlaps(grl, cov), expected)
  expect_identical(countOverlapsW(grl, cov), expected)
  # a double coverage strand on one chromosome gives a double result, as before
  cov2 <- cov; cov2@forward[[1]] <- S4Vectors::Rle(as.numeric(cov2@forward[[1]]))
  expect_identical(countOverlaps(grl, cov2), coverageByTranscriptSum(cov2, grl))
  # fractional coverage falls back to coverageByTranscriptSum
  cov3 <- cov; cov3@forward[[2]] <- cov3@forward[[2]] * 0.5
  expect_identical(countOverlaps(grl, cov3), coverageByTranscriptSum(cov3, grl))
})

test_that("coveragePerTiling point-read fast path gives the genome-coverage table", {
  set.seed(7)
  chrs <- paste0("chr", 1:5)
  n_r <- 5e4
  reads <- GRanges(sample(chrs, n_r, TRUE), IRanges(sample(9900L, n_r, TRUE), width = 1),
                   strand = sample(c("+", "-"), n_r, TRUE))
  seqlengths(reads) <- setNames(rep(10000L, 5), chrs)[seqlevels(reads)]
  reads$score <- sample(1:4, n_r, TRUE)
  # multi-exon windows of equal total width (60), both strands, sorted per group
  mk <- function(chr, st, s) {
    if (st == "+") GRanges(chr, IRanges(c(s, s + 50), width = c(20, 40)), st)
    else GRanges(chr, IRanges(c(s + 50, s), width = c(40, 20)), st)
  }
  grl <- GRangesList(lapply(seq_len(300), function(i) mk(sample(chrs, 1), sample(c("+", "-"), 1), sample(9000L, 1))))
  names(grl) <- paste0("w", seq_along(grl))
  old_path <- function(r, w = "score", ...) {
    cov <- coverageByTranscriptW(r, grl, weight = w, seqinfo.x.is.correct = FALSE); names(cov) <- NULL
    coverage_to_dt(cov, keep.names = FALSE, weight = w, ...)
  }
  expect_false(is.null(coverage_points_per_tiling(grl, reads, "score")))
  expect_identical(coveragePerTiling(grl, reads, is.sorted = TRUE, keep.names = FALSE, as.data.table = TRUE),
                   old_path(reads))
  expect_identical(coveragePerTiling(grl, reads, is.sorted = TRUE, keep.names = FALSE, as.data.table = TRUE,
                                     drop.zero.dt = TRUE), old_path(reads, drop.zero.dt = TRUE))
  reads$score <- as.numeric(reads$score)   # double weights give a double table
  expect_identical(coveragePerTiling(grl, reads, is.sorted = TRUE, keep.names = FALSE, as.data.table = TRUE),
                   old_path(reads))
  expect_identical(coveragePerTiling(grl, reads, is.sorted = TRUE, keep.names = FALSE, as.data.table = TRUE, weight = 1L),
                   old_path(reads, w = 1L))
  # unknown seqlengths (inferred by the genome path) give the same table
  r_na <- reads; seqlengths(r_na) <- NA
  expect_false(is.null(coverage_points_per_tiling(grl, r_na, "score")))
  expect_identical(coveragePerTiling(grl, r_na, is.sorted = TRUE, keep.names = FALSE, as.data.table = TRUE),
                   old_path(r_na))
  # not applicable: wider reads, "*" reads
  expect_null(coverage_points_per_tiling(grl, suppressWarnings(resize(reads, 2)), "score"))
  r2 <- reads; strand(r2)[1] <- "*"; expect_null(coverage_points_per_tiling(grl, r2, "score"))
})
