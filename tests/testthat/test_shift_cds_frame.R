context("P-shift detection: frame class from the CDS body (ORFik 1.29.23)")
library(ORFik)
library(data.table)

# Synthetic library on a synthetic transcriptome (n transcripts: 5' UTR, CDS, 3' UTR on one chromosome), one read
# length. Elongating ribosomes have their P-site on every codon (5' ends at codon start + off), initiating ribosomes
# give a peak at off, and 5' UTR reads sit in frame class utr_class (e.g. upstream initiation or footprint noise),
# which can dominate the 40 nt start codon window.
syn_library <- function(n = 200, utr5 = 60L, cds_len = 600L, utr3 = 60L, off = -12L, len = 28L,
                        utr_class = 1L, utr_reads = 15, peak = 50, elong = 2, gap = 200L) {
  starts <- (seq_len(n) - 1L) * (utr5 + cds_len + utr3 + gap) + 1L
  tx <- GRanges("chrS", IRanges(starts, width = utr5 + cds_len + utr3), "+")
  cds <- GRanges("chrS", IRanges(starts + utr5, width = cds_len), "+")
  gr <- c(tx, cds)
  gr$type <- rep(c("exon", "CDS"), each = n)
  gr$transcript_id <- rep(paste0("tx", seq_len(n)), 2); gr$gene_id <- rep(paste0("g", seq_len(n)), 2)
  gr$exon_id <- rep(paste0("e", seq_len(n)), 2)
  seqlengths(gr) <- c(chrS = max(end(tx)) + 1000L)
  txdb <- suppressWarnings(txdbmaker::makeTxDbFromGRanges(gr))
  codons <- seq(0L, cds_len - 3L, by = 3L)
  utr <- seq(-utr5 + 1L, -1L); utr <- utr[(utr %% 3L) == utr_class]
  rel <- c(codons + off, off, utr)
  sc <- c(rep(elong, length(codons)), peak, rep(utr_reads, length(utr)))
  keep <- rel >= -utr5 & rel + len <= cds_len + utr3
  rel <- rel[keep]; sc <- sc[keep]
  reads <- GRanges("chrS", IRanges(rep(starts + utr5, each = length(rel)) + rel, width = len), "+",
                   score = rep(sc, n))
  seqlengths(reads) <- seqlengths(gr)
  list(txdb = txdb, reads = reads)
}

test_that("changePointAnalysis: the frame class argument decides the class, only a rise counts", {
  pos <- -30:29
  v <- rep(1, 60); v[pos >= -12] <- 3; v[(pos %% 3) == 0 & pos >= -12] <- 10; v[pos == -12] <- 60
  expect_equal(ORFik:::changePointAnalysis(v, frame = 0L), -12)
  # 5' UTR in class 1 dominates the 40 nt start window: legacy (frame = NULL) picks class 1
  v2 <- v; v2[pos < -12 & (pos %% 3) == 1] <- 40
  expect_true((ORFik:::changePointAnalysis(v2) %% 3) == 1)
  expect_equal(ORFik:::changePointAnalysis(v2, frame = 0L), -12)
  for (true in -13:-11) {
    w <- rep(1, 60); w[pos >= true & (pos %% 3) == (true %% 3)] <- 10; w[pos == true] <- 50
    expect_equal(ORFik:::changePointAnalysis(w, frame = true %% 3), true)
  }
  # junk path: a drop at the edge of the search range (high upstream, low downstream) never wins
  d <- rep(1, 60); d[pos < -15 & (pos %% 3) == 1] <- 200; d[pos >= -11 & (pos %% 3) == 1] <- 5; d[pos == -11] <- 30
  expect_equal(ORFik:::changePointAnalysis(d, frame = 1L), -11)
  # no rise at all: typical offset of the class
  expect_equal(ORFik:::changePointAnalysis(rep(1, 60), frame = 2L), -13)
  expect_equal(ORFik:::changePointAnalysis(rep(1, 60), frame = 1L), -11)
})

test_that("shift_frame_class: dominant CDS body class, NA when shallow or flat", {
  fr <- data.table(fraction = rep(c(28L, 29L, 30L), each = 3), frame = rep(0:2, 3),
                   norm = c(100, 600, 100,  50, 40, 30,  400, 390, 380))
  expect_equal(unname(ORFik:::shift_frame_class(fr, c(28L, 29L, 30L, 31L))), c(1L, NA, NA, NA))
})

test_that("detectRibosomeShifts: start window frame differs from the CDS body frame", {
  skip_if_not_installed("txdbmaker")
  x <- syn_library()
  legacy <- detectRibosomeShifts(x$reads, x$txdb, accepted.lengths = 28, minFiveUTR = 30,
                                 check.shifts = FALSE, cds.frame = FALSE)
  expect_false((legacy$offsets_start %% 3) == 0)          # ORFik <= 1.29.22 frame choice: wrong class
  new <- detectRibosomeShifts(x$reads, x$txdb, accepted.lengths = 28, minFiveUTR = 30, check.shifts = FALSE)
  expect_equal(as.integer(new$offsets_start), -12L)
  chk <- detectRibosomeShifts(x$reads, x$txdb, accepted.lengths = 28, minFiveUTR = 30)
  expect_equal(as.integer(chk$offsets_start), -12L)
  expect_false(any(attr(chk, "shift_check")$log$changed))
  # other true offsets / classes
  for (true in c(-11L, -13L)) {
    y <- syn_library(off = true, utr_class = (true + 1L) %% 3L)
    r <- detectRibosomeShifts(y$reads, y$txdb, accepted.lengths = 28, minFiveUTR = 30, check.shifts = FALSE)
    expect_equal(as.integer(r$offsets_start), true)
  }
})

test_that("shift_is_prokaryote and frame.only default", {
  expect_true(shift_is_prokaryote("Escherichia coli"))
  expect_true(shift_is_prokaryote("escherichia_coli"))
  expect_false(shift_is_prokaryote("Homo sapiens"))
  expect_false(shift_is_prokaryote(NULL))
  expect_false(shift_is_prokaryote(NA))
  expect_equal(shift_plausible_offsets("bacillus_subtilis"), c(-22L, -6L))
})
