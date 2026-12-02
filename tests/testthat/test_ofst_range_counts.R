context("Read counts of aligned reads (.ofst_regions_counts)")
library(ORFik)

old_counts <- function(...) {
  # old path warns about sequence levels only in one object (chrX / chr3 are there on purpose)
  op <- options(ORFik.fast_range_counts = FALSE); on.exit(options(op))
  suppressWarnings(countOverlapsW(...))
}

random_reads <- function(n, seed, chrs = c("chr1", "chr2"), len = 5000) {
  set.seed(seed)
  cig_pool <- c("30M", "50M", "10M200N20M", "5S25M", "15M2D15M", "12M3I15M", "10M50N10M300N10M",
                "20M1N20M", "8M", "25M5S", "3H27M", "10=2X10=")
  GAlignments(seqnames = factor(sample(chrs, n, TRUE), levels = c(chrs, "chrX")),
              pos = sample.int(len, n, TRUE), cigar = sample(cig_pool, n, TRUE),
              strand = factor(sample(c("+", "-", "*"), n, TRUE, prob = c(0.45, 0.45, 0.1)), levels = c("+", "-", "*")),
              score = sample.int(50L, n, TRUE))
}

random_tx <- function(n, seed, chrs = c("chr1", "chr2", "chr3"), len = 5000) {
  set.seed(seed)
  grl <- lapply(seq_len(n), function(i) {
    k <- sample(1:4, 1); st <- sample(c("+", "-", "*"), 1, prob = c(0.45, 0.45, 0.1))
    s <- sort(sample.int(len, k)); w <- sample(5:300, k, TRUE)
    e <- pmin(s + w, c(s[-1] - 1L, len + 400L)); e <- pmax(e, s)
    GRanges(sample(chrs, 1), IRanges(s, e), strand = st)
  })
  grl <- GRangesList(grl)
  seqlevels(grl) <- c("chr1", "chr2", "chr3")
  names(grl) <- paste0("tx", seq_len(n))
  grl
}

test_that("fast read counts equal countOverlapsW on random spliced reads", {
  reads <- random_reads(20000, 1)
  tx <- random_tx(400, 2)
  for (w in list(NULL, "score")) {
    fast <- countOverlapsW(tx, reads, weight = w)
    expect_identical(fast, old_counts(tx, reads, weight = w))
    expect_identical(countOverlapsW(tx, reads, weight = w, ignore.strand = TRUE),
                     old_counts(tx, reads, weight = w, ignore.strand = TRUE))
  }
  # double (whole number) weights give doubles, as sum(<NumericList>)
  mcols(reads)$score <- as.numeric(mcols(reads)$score)
  expect_identical(countOverlapsW(tx, reads, weight = "score"), old_counts(tx, reads, weight = "score"))
  expect_type(countOverlapsW(tx, reads, weight = "score"), "double")
  # numeric weight vector
  expect_identical(countOverlapsW(tx, reads, weight = 2), old_counts(tx, reads, weight = 2))
  # GRanges query (one exon per element), with and without names
  gr <- unlist(tx, use.names = FALSE)
  expect_identical(countOverlapsW(gr, reads), old_counts(gr, reads))
  names(gr) <- paste0("e", seq_along(gr))
  expect_identical(countOverlapsW(gr, reads, weight = "score"), old_counts(gr, reads, weight = "score"))
  # unnamed GRangesList with empty elements
  tx2 <- tx; names(tx2) <- NULL; tx2[c(3, 7)] <- GRangesList(GRanges(), GRanges())
  seqlevels(tx2) <- seqlevels(tx)
  expect_identical(countOverlapsW(tx2, reads, weight = "score"), old_counts(tx2, reads, weight = "score"))
})

test_that("unstranded RNA libraries ignore strand like countOverlapsW", {
  reads <- random_reads(5000, 3); tx <- random_tx(200, 4)
  attr(reads, "rna_strand") <- "unstranded"
  expect_identical(countOverlapsW(tx, reads), old_counts(tx, reads))
  expect_identical(countOverlapsW(tx, reads, weight = "score"), old_counts(tx, reads, weight = "score"))
  expect_identical(countOverlapsW(tx, reads, weight = "score", ignore.strand = FALSE),
                   old_counts(tx, reads, weight = "score", ignore.strand = FALSE))
})

test_that("one pass over several regions equals per-region counts; fallbacks", {
  reads <- random_reads(8000, 5); tx <- random_tx(300, 6)
  regions <- list(mrna = tx, part = tx[1:50], single = unlist(tx[51:60], use.names = FALSE))
  res <- ORFik:::.ofst_regions_counts(regions, reads, weight = "score")
  expect_identical(names(res), names(regions))
  for (r in names(regions)) expect_identical(res[[r]], old_counts(regions[[r]], reads, weight = "score"))
  expect_identical(ORFik:::.ofst_regions_counts(tx, reads), old_counts(tx, reads))
  # zero-width exons and fractional weights go to the old path, same result
  z <- tx; z[[1]] <- GRanges("chr1", IRanges(100, width = 0), "+"); seqlevels(z) <- seqlevels(tx)
  expect_identical(suppressWarnings(countOverlapsW(z, reads)), old_counts(z, reads))
  mcols(reads)$score <- mcols(reads)$score + 0.25
  expect_identical(suppressWarnings(countOverlapsW(tx, reads, weight = "score")), old_counts(tx, reads, weight = "score"))
  # extra findOverlaps arguments go to the old path
  expect_identical(suppressWarnings(countOverlapsW(tx, reads, type = "within")), old_counts(tx, reads, type = "within"))
})

test_that("fast read counts equal countOverlapsW on the template RNA-seq libraries", {
  df <- ORFik.template.experiment()
  df <- df[df$libtype == "RNA", ][1:2, ]
  txdb <- loadTxdb(df)
  regions <- list(mrna = loadRegion(txdb, "mrna"), cds = loadRegion(txdb, "cds"),
                  leaders = loadRegion(txdb, "leaders"))
  for (f in filepath(df, "default")) {
    reads <- fimport(f)
    expect_s4_class(reads, "GAlignments")
    res <- ORFik:::.ofst_regions_counts(regions, reads)
    for (r in names(regions)) expect_identical(res[[r]], old_counts(regions[[r]], reads))
    expect_gt(sum(res$mrna), 0)
  }
})
