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

test_that("scaledWindowPositions / splitIn3Tx: drop.zero.dt = TRUE gives the same bin means as FALSE", {
  grl <- GRangesList(a = GRanges("chr1", IRanges(c(1, 101), c(80, 320)), "+"),
                     b = GRanges("chr1", IRanges(c(1001, 1501), c(1300, 1567)), "-"),
                     c = GRanges("chr2", IRanges(1, 61), "+"))
  set.seed(7)
  pos <- c(sample(c(1:80, 101:320), 50, TRUE), sample(c(1001:1300, 1501:1567), 80, TRUE))
  reads <- GRanges(c(rep("chr1", 130), rep("chr2", 20)),
                   IRanges(c(pos, sample(1:61, 20, TRUE)), width = 1),
                   c(rep("+", 50), rep("-", 80), rep("+", 20)), score = sample(1:5, 150, TRUE))
  for (scaleTo in list(100, 40, c(30, 50, 100))) {
    full <- scaledWindowPositions(grl, reads, scaleTo, drop.zero.dt = FALSE)
    drop <- scaledWindowPositions(grl, reads, scaleTo, drop.zero.dt = TRUE)
    m <- merge(full, drop, by = c("genes", "position"), suffixes = c(".full", ".drop"))
    expect_equal(nrow(m), nrow(drop))
    expect_equal(nrow(drop), nrow(full[score > 0]))
    expect_equal(m$score.drop, m$score.full)
  }
  a <- ORFik:::splitIn3Tx(grl, grl, grl, reads, drop.zero.dt = FALSE)
  b <- ORFik:::splitIn3Tx(grl, grl, grl, reads, drop.zero.dt = TRUE)
  sa <- coverageScorings(a, "transcriptNormalized")
  sb <- coverageScorings(b, "transcriptNormalized")
  m <- merge(sa, sb, by = c("fraction", "position", "feature"), suffixes = c(".full", ".drop"))
  expect_equal(m$score.drop, m$score.full)
})

test_that("windowPerReadLength: all windows too short warns and returns an empty table", {
  grl <- GRangesList(a = GRanges("chr1", IRanges(c(10, 30), width = 5), "+"))
  reads <- GRanges("chr1", IRanges(c(11, 31), width = 1), "+", score = 1L)
  f <- function(cds, r) windowPerReadLength(cds, reads = r, upstream = 0, downstream = 50)
  # the helper printed 'grl', a variable it does not have: worked only if the caller's global env had one
  environment(f) <- new.env(parent = asNamespace("ORFik"))
  expect_warning(res <- suppressMessages(capture.output(x <- f(grl, reads))), "valid width")
  expect_equal(nrow(x), 0)
})

test_that("metaWindow withFrames with drop.zero.dt and append.zeroes", {
  grl <- GRangesList(a = GRanges("chr1", IRanges(1, 12), "+"), b = GRanges("chr1", IRanges(21, 32), "+"))
  reads <- GRanges("chr1", IRanges(c(2, 5, 25), width = 1), "+", score = c(1L, 2L, 3L))
  full <- metaWindow(reads, grl, withFrames = TRUE, zeroPosition = 3)
  drop <- metaWindow(reads, grl, withFrames = TRUE, zeroPosition = 3, drop.zero.dt = TRUE, append.zeroes = TRUE)
  expect_equal(full$position, -3:8)
  expect_equal(full$frame, c(0, 1, 2, rep(0:2, 3)))
  expect_equal(drop$score, full$score)
  expect_equal(drop$frame, full$frame)
})

count_test_experiment <- function() {
  df <- ORFik.template.experiment()[9:10, ]
  df@envir <- new.env()
  tx <- GRangesList(t1 = GRanges("chr1", IRanges(1, 100), "+"), t2 = GRanges("chr1", IRanges(201, 300), "+"))
  libs <- bamVarName(df)
  # library 1 has no score column, library 2 has one
  assign(libs[1], GRanges("chr1", IRanges(c(10, 20, 250), width = 1), "+"), envir = df@envir)
  assign(libs[2], GRanges("chr1", IRanges(c(10, 250), width = 1), "+", score = c(5L, 7L)), envir = df@envir)
  list(df = df, tx = tx, libs = libs)
}

test_that("makeSummarizedExperimentFromBam: a library without scores does not switch weights off for the next", {
  x <- count_test_experiment()
  se <- suppressMessages(ORFik:::makeSummarizedExperimentFromBam(x$df, region = x$tx, libraries = NULL,
                                                                 library.names = x$libs))
  m <- SummarizedExperiment::assay(se)
  expect_equal(unname(m[, 1]), c(2, 1))
  expect_equal(unname(m[, 2]), c(5, 7))
})

test_that("countTable_regions passes weight on", {
  x <- count_test_experiment()
  df <- x$df
  df@txdb <- ORFik.template.experiment()@txdb
  txdb <- loadTxdb(df)
  cds <- loadRegion(txdb, "cds")[1]
  st <- start(unlist(cds))[1]; ch <- as.character(seqnames(unlist(cds)))[1]; sd <- as.character(strand(unlist(cds)))[1]
  assign(x$libs[1], GRanges(ch, IRanges(st, width = 1), sd, score = 9L), envir = df@envir)
  assign(x$libs[2], GRanges(ch, IRanges(st, width = 1), sd, score = 4L), envir = df@envir)
  w <- suppressMessages(countTable_regions(df, out.dir = NULL, regions = "cds", libraries = NULL,
                                           weight = NULL, library.names = x$libs,
                                           BPPARAM = BiocParallel::SerialParam()))
  s <- suppressMessages(countTable_regions(df, out.dir = NULL, regions = "cds", libraries = NULL,
                                           library.names = x$libs, BPPARAM = BiocParallel::SerialParam()))
  i <- which(names(loadRegion(txdb, "cds")) == names(cds))
  expect_equal(unname(SummarizedExperiment::assay(s$cds)[i, ]), c(9, 4))
  expect_equal(unname(SummarizedExperiment::assay(w$cds)[i, ]), c(1, 1))
})

test_that("coveragePerTiling point-read fast path: same RleList and table as the genome coverage path", {
  set.seed(3)
  grl <- GRangesList(a = GRanges("chr1", IRanges(c(5, 40, 90), c(20, 60, 99)), "+"),
                     b = GRanges("chr1", IRanges(c(30, 70), c(50, 85)), "-"),
                     c = GRanges("chr2", IRanges(10, 30), "+"),
                     d = GRanges("chr2", IRanges(200, 230), "-"))
  mcols(grl)$id <- 1:4
  n <- 300
  reads <- GRanges(sample(c("chr1", "chr2"), n, TRUE), IRanges(sample(1:120, n, TRUE), width = 1),
                   sample(c("+", "-"), n, TRUE), score = sample(1:9, n, TRUE))
  reads$dscore <- reads$score / 2
  grl_s <- sortPerGroup(grl)
  for (w in list("score", "dscore", 1L)) {
    fast <- coveragePerTiling(grl_s, reads, is.sorted = TRUE, weight = w)
    slow <- ORFik:::coverageByTranscriptW(reads, grl_s, weight = w)
    expect_identical(fast, slow)
    dt_fast <- coveragePerTiling(grl_s, reads, is.sorted = TRUE, weight = w, as.data.table = TRUE, withFrames = TRUE)
    dt_slow <- ORFik:::coverage_to_dt(slow, keep.names = TRUE, withFrames = TRUE)
    dt_ref <- data.table::data.table(count = unlist(lapply(slow, as.vector), use.names = FALSE))
    dt_ref[, genes := rep(seq_along(slow), lengths(slow))]
    dt_ref[, position := unlist(lapply(lengths(slow), seq_len))]
    dt_ref[, frame := (position - 1) %% 3]
    expect_identical(dt_fast, dt_slow)
    expect_equal(as.data.frame(dt_fast), as.data.frame(dt_ref))
    drop <- coveragePerTiling(grl_s, reads, is.sorted = TRUE, weight = w, as.data.table = TRUE,
                              drop.zero.dt = TRUE, withFrames = TRUE, keep.names = FALSE)
    expect_equal(drop$count, dt_ref[count > 0]$count)
    expect_equal(drop$position, dt_ref[count > 0]$position)
    expect_equal(drop$frame, dt_ref[count > 0]$frame)
  }
})

test_that("windowPerReadLength / regionPerReadLength: same tables after dropping reads outside the windows", {
  set.seed(11)
  tx <- GRangesList(a = GRanges("chr1", IRanges(c(1, 200), c(150, 400)), "+"),
                    b = GRanges("chr1", IRanges(c(1000, 1300), c(1200, 1500)), "-"),
                    c = GRanges("chr2", IRanges(1, 300), "+"))
  cds <- GRangesList(a = GRanges("chr1", IRanges(c(50, 200), c(150, 350)), "+"),
                     b = GRanges("chr1", IRanges(c(1100, 1300), c(1200, 1400)), "-"),
                     c = GRanges("chr2", IRanges(40, 250), "+"))
  tx <- sortPerGroup(tx); cds <- sortPerGroup(cds)
  expect_true(all(widthPerGroup(startRegion(cds, tx, TRUE, 5, 20)) == 26))
  n <- 3000
  reads <- GRanges(sample(c("chr1", "chr2"), n, TRUE), IRanges(sample(1:5000, n, TRUE), width = 1),
                   sample(c("+", "-"), n, TRUE), score = sample(1:5, n, TRUE), size = sample(26:30, n, TRUE))
  # reference: the per length loop on all reads (the algorithm without the read filter)
  ref_window <- function(reads, scoring, ...) {
    windows <- startRegion(cds, tx, TRUE, 5, 20)
    data.table::rbindlist(lapply(sort(unique(reads$size)), function(l)
      metaWindow(reads[reads$size == l], windows, scoring = scoring, zeroPosition = 5,
                 forceUniqueEven = FALSE, fraction = l, ...)))
  }
  for (s in list("transcriptNormalized", "sum", NULL)) {
    expect_identical(windowPerReadLength(cds, tx, reads, scoring = s), ref_window(reads, s))
  }
  expect_identical(windowPerReadLength(cds, tx, reads, drop.zero.dt = TRUE, append.zeroes = TRUE, scoring = "sum"),
                   ref_window(reads, "sum", drop.zero.dt = TRUE, append.zeroes = TRUE))
  un <- reads; attr(un, "rna_strand") <- "unstranded"
  expect_identical(windowPerReadLength(cds, tx, un, scoring = "sum"), ref_window(un, "sum"))
  expect_false(identical(windowPerReadLength(cds, tx, un, scoring = "sum"), ref_window(reads, "sum")))
  ref_region <- function(reads, scoring) {
    g <- cds[ORFik:::hasHits(cds, reads)]
    data.table::rbindlist(lapply(sort(unique(reads$size)), function(l) {
      d <- coveragePerTiling(g, reads[reads$size == l], as.data.table = TRUE, withFrames = TRUE,
                             is.sorted = TRUE, drop.zero.dt = TRUE)
      d[, fraction := l]
      coverageScorings(d, scoring, copy.dt = FALSE)
    }))
  }
  for (s in c("frameSumPerL", "frameSumPerLG", "transcriptNormalized")) {
    expect_identical(regionPerReadLength(cds, reads, scoring = s, BPPARAM = BiocParallel::SerialParam()),
                     ref_region(reads, s))
  }
})
