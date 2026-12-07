register_library <- function(offsets = -12L, periodic = TRUE, stop_delta = 0L,
                             ramp = 0, hotspot = FALSE, start_score = 50, stop_score = 40) {
  n <- 6L
  left <- seq_len(n) * 1000L
  direction <- rep(c("+", "-"), length.out = n)
  exon <- GRanges("chrS", IRanges(left, width = 420L), direction)
  cds <- GRanges("chrS", IRanges(left + 60L, width = 300L), direction)
  annotation <- c(exon, cds)
  annotation$type <- rep(c("exon", "CDS"), each = n)
  annotation$transcript_id <- rep(paste0("tx", seq_len(n)), 2L)
  annotation$gene_id <- rep(paste0("gene", seq_len(n)), 2L)
  annotation$exon_id <- rep(paste0("exon", seq_len(n)), 2L)
  txdb <- suppressWarnings(txdbmaker::makeTxDbFromGRanges(annotation))

  reads <- Map(function(offset, len, start, stop) {
    body <- if (periodic) seq(45L, 240L, by = 3L) else 45L:242L
    ramp_pos <- (15L:30L)[(15L:30L) %% 3L == offset %% 3L]
    pos <- c(body + offset, offset, 294L + offset + stop_delta, ramp_pos)
    sc <- c(rep(3, length(body)), start, stop, rep(ramp, length(ramp_pos)))
    read_vs_locus <- lapply(seq_len(n), function(i) {
      plus <- direction[i] == "+"
      first <- if (plus) left[i] + 60L + pos else left[i] + 359L - pos
      if (hotspot && i != 1L) sc[length(body) + 1L] <- 0
      GRanges("chrS", IRanges(if (plus) first else first - len + 1L, width = len),
              direction[i], score = sc)
    })
    do.call(c, read_vs_locus)
  }, offsets, 23L + seq_along(offsets), start_score, stop_score)
  list(txdb = txdb, reads = do.call(c, reads))
}

test_that("register recovers +3/-3 and +6/-6 errors relative to a nominal -12", {
  skip_if_not_installed("txdbmaker")
  offsets <- -12L + c(-6L, -3L, 3L, 6L)
  x <- register_library(offsets)
  shifts <- detectRibosomeShifts(x$reads, x$txdb, accepted.lengths = 24:27, method = "register")
  evidence <- attr(shifts, "shift_register")
  expect_equal(shifts$fraction, 24:27)
  expect_equal(shifts$offsets_start, offsets)
  expect_true(all(evidence$confidence >= 1))
  expect_equal(evidence$tis_offset, evidence$tts_offset)
  expect_equal(evidence$tis_reads, rep(300, 4))
  expect_equal(evidence$tts_reads, rep(240, 4))

  aligned <- GenomicAlignments::GAlignments(seqnames(x$reads), start(x$reads),
                                           paste0(width(x$reads), "M"), strand(x$reads))
  mcols(aligned)$score <- x$reads$score
  shifted <- shiftFootprints(aligned, shifts)
  tis <- shifted[shifted$score == 50]
  expected <- sort(rep((1:6) * 1000L + rep(c(60L, 359L), 3L), each = 4L))
  expect_equal(sort(start(tis)), expected)
})

test_that("register abstains on a non-periodic library even with two peaks", {
  skip_if_not_installed("txdbmaker")
  x <- register_library(periodic = FALSE)
  result <- detectRibosomeShifts(x$reads, x$txdb, accepted.lengths = 24, method = "register")
  evidence <- attr(result, "shift_register")
  expect_equal(nrow(result), 0L)
  expect_equal(evidence$status, "undecidable")
  expect_lt(evidence$confidence, 1)
  expect_match(evidence$reason, "ambiguous_cds_frame")
})

test_that("register rejects conflicting anchors, a start ramp, and a single-locus peak", {
  skip_if_not_installed("txdbmaker")
  fixtures <- list(tis_tts_disagree = register_library(stop_delta = 3L),
                   tis_ramp = register_library(ramp = 75),
                   tis_loci = register_library(hotspot = TRUE))
  for (reason in names(fixtures)) {
    x <- fixtures[[reason]]
    shifts <- detectRibosomeShifts(x$reads, x$txdb, accepted.lengths = 24, method = "register")
    expect_equal(nrow(shifts), 0L)
    expect_match(attr(shifts, "shift_register")$reason, reason)
  }
})

test_that("a downstream stop peak can support the unshifted CDS phase", {
  skip_if_not_installed("txdbmaker")
  x <- register_library(stop_delta = 1L)
  tx_names <- filterTranscripts(x$txdb, minThreeUTR = NULL)
  evidence <- collect_shift_register_evidence(x$reads, x$txdb, tx_names, NULL, 24L)
  exact <- shift_register_metrics(24L, evidence$depth$w, 1000, evidence$counts, 0L)
  tolerant <- shift_register_metrics(24L, evidence$depth$w, 1000, evidence$counts, 1L)
  expect_equal(shift_register_decide(list(exact), 20, 1.25, 1, 0L)$status, "undecidable")
  call <- shift_register_decide(list(tolerant), 20, 1.25, 1, 0L)
  expect_equal(call$status, "accepted")
  expect_equal(call$tis_offset, -12L)
  expect_equal(call$tts_offset, -12L)
  expect_equal(detectRibosomeShifts(x$reads, x$txdb, accepted.lengths = 24L,
                                  method = "register")$offsets_start, -12L)
})

test_that("the tuned cutoff still rejects tied start peaks in the same CDS phase", {
  skip_if_not_installed("txdbmaker")
  x <- register_library()
  start_reads <- x$reads[x$reads$score == 50]
  tied <- IRanges::shift(start_reads, ifelse(as.character(strand(start_reads)) == "+", 3L, -3L))
  shifts <- detectRibosomeShifts(c(x$reads, tied), x$txdb, accepted.lengths = 24L,
                                method = "register")
  expect_equal(nrow(shifts), 0L)
  expect_match(attr(shifts, "shift_register")$reason, "ambiguous_anchor")
})

test_that("neighboring lengths supply depth only when their registers agree", {
  skip_if_not_installed("txdbmaker")
  x <- register_library(c(-12L, -12L, -9L), start_score = c(2, 50, 2), stop_score = c(2, 40, 2))
  tx_names <- filterTranscripts(x$txdb, minThreeUTR = NULL)
  evidence <- collect_shift_register_evidence(x$reads, x$txdb, tx_names, NULL, 24:26)
  metrics <- Map(shift_register_metrics, evidence$depth$fraction, evidence$depth$w,
                 MoreArgs = list(min_reads = 1000, evidence = evidence$counts, stop_tolerance = 1L))
  direct <- shift_register_decide(metrics, 20, 1.25, 1, 0L)
  pooled <- shift_register_decide(metrics, 20, 1.25, 1, 1L)
  expect_equal(direct[status == "accepted"]$fraction, 25L)
  expect_equal(pooled[status == "accepted"]$fraction, 24:25)
  expect_equal(pooled[fraction == 24L]$tis_reads, 12)
})

test_that("experiment register path logs abstentions and skips the shifted export", {
  df <- ORFik.template.experiment.zf()
  out <- tempfile("register-")
  on.exit(unlink(out, recursive = TRUE))
  # The example GTF triggers standard TxDb warnings about stop phase and genome metadata.
  suppressWarnings(suppressMessages(
    shiftFootprintsByExperiment(df, out.dir = out, output_format = "ofst",
                                accepted.lengths = 28, min_reads = Inf,
                                method = "register", BPPARAM = BiocParallel::SerialParam())
  ))
  expect_length(list.files(out, pattern = "\\.ofst$"), 0L)
  saved <- shifts_load(df, file.path(out, "shifting_table.rds"))[[1L]]
  expect_equal(nrow(saved), 0L)
  expect_equal(attr(saved, "shift_register")$status, "undecidable")
})
