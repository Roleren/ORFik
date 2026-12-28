context("shiftFootprints fast P-site placement")
library(ORFik)

test_that("shiftFootprints places P-sites as the cigar based narrow, all cigar types and strands", {
  set.seed(3)
  n <- 4000
  cig_pool <- c("28M", "29M", "30M", "1S28M", "28M2S", "2S27M1S", "10M200N18M", "5M2D23M", "12M1I16M",
                "3S10M50N16M", "20M1000N9M1S", "28M")
  cig <- sample(cig_pool, n, TRUE)
  si <- Seqinfo(c("2", "1"), c(1e6, 1e6))
  ga <- GAlignments(seqnames = sample(c("1", "2"), n, TRUE), pos = sample(1e5, n, TRUE), cigar = cig,
                    strand = factor(sample(c("+", "-"), n, TRUE), levels = c("+", "-", "*")),
                    score = sample(1:5, n, TRUE), seqinfo = si)
  lens <- readWidths(ga, along.reference = TRUE)
  shifts <- data.frame(fraction = sort(unique(lens)), offsets_start = -c(11L, 12L, 13L, 12L, 14L)[seq_along(unique(lens))])
  res <- shiftFootprints(ga, shifts, sort = FALSE)
  valid <- lens %in% shifts$fraction
  s <- -shifts$offsets_start[match(lens[valid], shifts$fraction)] + 1
  ref <- resize(GRanges(ORFik:::shift_narrow(ga[valid], s)), width = 1)
  ref$size <- lens[valid]
  ref <- sortSeqlevels(ref)
  expect_identical(res, ref)
  expect_identical(shiftFootprints(ga, shifts), sort(ref))
  # hand checked positions: + strand, - strand, junction, soft clip
  g2 <- GAlignments(seqnames = rep("1", 4), pos = rep(101L, 4), cigar = c("30M", "30M", "10M100N20M", "3S30M"),
                    strand = factor(c("+", "-", "-", "-"), levels = c("+", "-", "*")), score = 1:4)
  r2 <- shiftFootprints(g2, data.frame(fraction = 30L, offsets_start = -12L), sort = FALSE)
  expect_equal(start(r2), c(113L, 118L, 218L, 118L))
  expect_equal(r2$score, 1:4)
})

test_that("shiftFootprints accepts GRanges reads", {
  gr <- GRanges("1", IRanges(c(100, 100), width = 30), c("+", "-"), score = c(1L, 2L))
  r <- shiftFootprints(gr, data.frame(fraction = 30L, offsets_start = -12L), sort = FALSE)
  expect_equal(start(r), c(112L, 117L))
  expect_equal(r$size, c(30L, 30L))
  expect_equal(r$score, c(1L, 2L))
})
