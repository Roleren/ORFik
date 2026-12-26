context("collapseDuplicatedReads GRanges (integer key fast path)")
library(ORFik)

collapse_reference <- function(x, addSizeColumn = FALSE, reuse = TRUE) {
  dt <- data.table::data.table(seqnames = as.character(seqnames(x)), start = start(x), end = end(x),
                               strand = as.character(strand(x)))
  if (addSizeColumn) dt[, size := mcols(x)$size]
  by <- c("seqnames", "start", "end", "strand", if (addSizeColumn) "size")
  dt <- if (reuse && !is.null(mcols(x)$score)) {
    dt[, score := mcols(x)$score][, .(score = sum(score)), by = by]
  } else dt[, .(score = .N), by = by]
  makeGRangesFromDataFrame(dt, keep.extra.columns = TRUE, seqinfo = seqinfo(x))
}

test_that("collapseDuplicatedReads GRanges gives the same result as the character key version", {
  set.seed(1)
  n <- 5000
  si <- Seqinfo(c("chrB", "chrA", "chrM"), c(1e4, 2e4, 500))
  x <- GRanges(sample(c("chrB", "chrA", "chrM"), n, TRUE),
               IRanges(sample(400, n, TRUE), width = 1),
               sample(c("+", "-", "*"), n, TRUE), seqinfo = si)
  x$size <- sample(25:30, n, TRUE)
  x$score <- sample(1:3, n, TRUE)
  for (sz in c(TRUE, FALSE)) for (re in c(TRUE, FALSE)) {
    expect_identical(collapseDuplicatedReads(x, addSizeColumn = sz, reuse.score.column = re),
                     collapse_reference(x, sz, re))
  }
  expect_identical(collapseDuplicatedReads(x, addScoreColumn = FALSE),
                   { r <- collapse_reference(x); mcols(r) <- NULL; r })
  # unused seqlevels, no score column
  y <- x[seqnames(x) != "chrM"]; mcols(y) <- NULL
  expect_identical(collapseDuplicatedReads(y), collapse_reference(y))
  expect_identical(collapseDuplicatedReads(y[0]), collapse_reference(y[0]))
  # convertToOneBasedRanges on alignments (detectRibosomeShifts input)
  ga <- GAlignments(seqnames = c("1", "1", "2", "1"), pos = c(10L, 10L, 5L, 10L), cigar = c("28M", "28M", "3S30M", "27M"),
                    strand = factor(c("+", "+", "-", "+"), levels = c("+", "-", "*")), score = c(2L, 1L, 4L, 1L))
  res <- convertToOneBasedRanges(ga, addSizeColumn = TRUE, addScoreColumn = TRUE, along.reference = TRUE)
  expect_equal(start(res), c(10L, 34L, 10L))
  expect_equal(res$score, c(3L, 4L, 1L))
  expect_equal(res$size, c(28L, 30L, 27L))
})

test_that("convertToOneBasedRanges 5prime / 3prime equal resize()", {
  set.seed(2)
  n <- 300
  si <- Seqinfo(c("1", "2"), c(5000, 5000))
  x <- GRanges(sample(c("1", "2"), n, TRUE), IRanges(sample(4000, n, TRUE), width = sample(1:40, n, TRUE)),
               sample(c("+", "-", "*"), n, TRUE), seqinfo = si)
  names(x) <- paste0("r", seq_len(n)); x$score <- seq_len(n)
  expect_identical(convertToOneBasedRanges(x), resize(x, 1, fix = "start"))
  expect_identical(convertToOneBasedRanges(x, method = "3prime"), resize(x, 1, fix = "end"))
  names(x) <- NULL
  expect_identical(convertToOneBasedRanges(x[0]), resize(x[0], 1, fix = "start"))
  ga <- GAlignments(seqnames = c("1", "1"), pos = c(10L, 20L), cigar = c("2S10M5N10M", "10M"),
                    strand = factor(c("-", "+"), levels = c("+", "-", "*")), seqinfo = si)
  expect_identical(convertToOneBasedRanges(ga), resize(granges(ga), 1, fix = "start"))
  expect_identical(convertToOneBasedRanges(ga, method = "3prime"), resize(granges(ga), 1, fix = "end"))
})
