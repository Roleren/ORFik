context("P-shift mis-shift check")
library(ORFik)
library(data.table)

# Synthetic per-length evidence (hit maps of unshifted 5' ends) for a read length whose true P-site offset is
# `true`: CDS frame mass concentrated in class true %% 3, a TIS 5' end peak at `true` and a TTS peak at true - 3.
syn_ev <- function(l, true, frame = 0.6, tis = 20, tts = 20, reads = 1e5) {
  f <- rep((1 - frame) / 2, 3); f[(true %% 3) + 1] <- frame
  tp <- rep(1, 60); if (tis > 0) tp[true + 31] <- tis
  sp <- rep(1, 33); if (tts > 0) sp[true - 3 + 31] <- tts
  data.table(fraction = l, cds_reads = reads, f0 = f[1], f1 = f[2], f2 = f[3], tis = list(tp), tts = list(sp))
}
chk <- function(det, ev, ...) {
  ORFik:::shift_check(data.table(fraction = as.integer(names(det)), offsets_start = as.integer(det)), ev, ...)
}

test_that("correct offsets are kept unchanged", {
  ev <- rbindlist(list(syn_ev(28, -12), syn_ev(29, -12), syn_ev(30, -13)))
  r <- chk(c(`28` = -12, `29` = -12, `30` = -13), ev)
  expect_equal(r$shifts$offsets_start, c(-12L, -12L, -13L))
  expect_true(all(r$log$flags == ""))
  expect_false(any(r$log$changed))
})

test_that("frame constraint: an out-of-frame offset is moved to the in-class TIS peak", {
  for (true in c(-11L, -12L, -13L)) {
    det <- true + 1L # one nt off: wrong residue class
    ev <- rbindlist(list(syn_ev(27, -12), syn_ev(28, true)))
    r <- chk(c(`27` = -12, `28` = det), ev)
    expect_match(r$log[fraction == 28]$flags, "wrong_frame")
    expect_equal(r$shifts[fraction == 28]$offsets_start, true)
    expect_match(r$log[fraction == 28]$method, "^frame_class_tis")
  }
})

test_that("frame constraint: candidates are restricted to the residue class even if the raw TIS peak is elsewhere", {
  # true offset -12 (frame class 0), raw TIS maximum at -13 (other class): the constraint overrides the raw peak
  ev <- syn_ev(28, -12, tis = 0, tts = 0)
  ev$tis[[1]][-13 + 31] <- 50; ev$tis[[1]][-12 + 31] <- 20
  r <- chk(c(`28` = -13), ev)
  expect_equal(r$shifts$offsets_start, -12L)
  expect_equal(r$log$frame_class, 0L)
})

test_that("implausible offsets in the right class (25:-17 / 29:-17 junk) are corrected", {
  # SRR9651905-like: true -11 (class 1) and -12 (class 0); detected -17 for both
  ev <- rbindlist(list(syn_ev(25, -12), syn_ev(27, -12), syn_ev(28, -12), syn_ev(29, -11)))
  r <- chk(c(`25` = -17, `27` = -12, `28` = -12, `29` = -17), ev)
  expect_equal(r$shifts$offsets_start, c(-12L, -12L, -12L, -11L))
  expect_match(r$log[fraction == 29]$flags, "implausible")
  expect_match(r$log[fraction == 25]$flags, "wrong_frame")
})

test_that("weak TIS and TTS: tie-break to the in-class offset nearest the typical offset", {
  ev <- rbindlist(list(syn_ev(28, -12), syn_ev(29, -12), syn_ev(25, -11, tis = 0, tts = 0, frame = 0.5)))
  r <- chk(c(`28` = -12, `29` = -12, `25` = -17), ev)
  expect_equal(r$shifts[fraction == 25]$offsets_start, -11L)
  expect_equal(r$log[fraction == 25]$method, "frame_class_nearest_typical")
})

test_that("TIS and TTS peaks agreeing on another codon flag a non-periodic length", {
  ev <- syn_ev(31, -13, frame = 0.34)
  r <- chk(c(`31` = -16), ev)
  expect_match(r$log$flags, "implausible")
  expect_equal(r$shifts$offsets_start, -13L)
  ev <- syn_ev(31, -13, frame = 0.34)
  r <- chk(c(`31` = -10), ev)
  expect_match(r$log$flags, "tis_tts_disagree")
  expect_equal(r$shifts$offsets_start, -13L)
})

test_that("low contrast: never rewritten without evidence (not by library or sibling consensus)", {
  ev <- rbindlist(list(syn_ev(28, -12), syn_ev(29, -12), syn_ev(21, -12, tis = 0, tts = 0, frame = 0.34)))
  r <- chk(c(`28` = -12, `29` = -12, `21` = -16), ev)
  expect_match(r$log[fraction == 21]$flags, "low_contrast")
  expect_equal(r$shifts[fraction == 21]$offsets_start, -16L)
  expect_equal(r$log[fraction == 21]$method, "kept_no_evidence")
  r <- chk(c(`28` = -12, `29` = -12, `21` = -16), ev, consensus = c(`21` = -11L))
  expect_equal(r$shifts[fraction == 21]$offsets_start, -16L)
  # a noise TIS peak alone (no TTS, not periodic) is no evidence either
  ev2 <- syn_ev(21, -12, tis = 0, tts = 0, frame = 0.34); ev2$tis[[1]][-14 + 31] <- 200
  r <- chk(c(`21` = -12), ev2)
  expect_equal(r$shifts$offsets_start, -12L)
  # sibling consensus picks the codon of a periodic wrong-frame length within 2 nt
  ev3 <- rbindlist(list(syn_ev(28, -12), syn_ev(29, -12), syn_ev(30, -11, tis = 0, tts = 0)))
  r <- chk(c(`28` = -12, `29` = -12, `30` = -12), ev3, consensus = c(`30` = -14L))
  expect_equal(r$shifts[fraction == 30]$offsets_start, -14L)
  expect_equal(r$log[fraction == 30]$method, "sibling_consensus")
})

test_that("low-count lengths: no frame call below min.cds.reads, no clear peak below min.peak.reads", {
  # wrong class by 1 nt, but only 5,000 CDS reads and an 8 read TIS peak: kept
  ev <- syn_ev(26, -11, reads = 5000, tis = 8, tts = 8, frame = 0.45)
  r <- chk(c(`26` = -12), ev)
  expect_false(r$log$periodic)
  expect_equal(r$shifts$offsets_start, -12L)
  expect_false(r$log$changed)
  # same with depth: corrected
  r <- chk(c(`26` = -12), syn_ev(26, -11, reads = 50000))
  expect_equal(r$shifts$offsets_start, -11L)
  # a strong frame (>= 0.5, >= 2x the second) is called from 2,000 reads
  r <- chk(c(`26` = -12), syn_ev(26, -11, reads = 5000, frame = 0.7, tis = 0, tts = 0))
  expect_true(r$log$periodic)
  expect_equal(r$shifts$offsets_start, -11L)
  # the depth gate is a parameter
  r <- chk(c(`26` = -12), ev, min.cds.reads = 1000)
  expect_true(r$log$periodic)
  expect_equal(r$shifts$offsets_start, -11L)
})

test_that("true offset outside the plausible range is chosen only with a clear peak", {
  # true -17 (class 1), detected -12 (class 0): clear TIS and TTS peaks at -17 -> -17
  ev <- syn_ev(33, -17, tis = 40, tts = 40)
  r <- chk(c(`33` = -12), ev)
  expect_match(r$log$flags, "wrong_frame")
  expect_equal(r$shifts$offsets_start, -17L)
  # no clear peak: frame-only fix inside the plausible range, within 2 nt (-11)
  r <- chk(c(`33` = -12), syn_ev(33, -17, tis = 0, tts = 0))
  expect_equal(r$shifts$offsets_start, -11L)
  expect_equal(r$log$method, "frame_class_nearest_typical")
  # the candidate range is a parameter
  r <- chk(c(`33` = -12), ev, candidate.offsets = c(-15L, -9L))
  expect_true(r$shifts$offsets_start %in% c(-14L, -11L))
})

test_that("prokaryotes: frame-only correction, no codon choice from 5' end peaks", {
  ev <- syn_ev(28, -17, tis = 60, tts = 60)                 # clear peaks at -17 (class 1)
  pl <- shift_plausible_offsets("Escherichia coli")
  r <- chk(c(`28` = -12), ev, plausible.offsets = pl, frame.only = TRUE)
  expect_equal(r$shifts$offsets_start, -11L)               # nearest in-class offset, not the TIS peak
  expect_equal(r$log$method, "frame_only_nearest")
  r <- chk(c(`28` = -12), ev, plausible.offsets = pl, frame.only = FALSE)
  expect_equal(r$shifts$offsets_start, -17L)
  # in frame: never moved to another codon, even with agreeing peaks
  r <- chk(c(`28` = -14), ev, plausible.offsets = pl, frame.only = TRUE)
  expect_equal(r$shifts$offsets_start, -14L)
  expect_false(grepl("tis_tts_disagree", r$log$flags))
  # not periodic: kept
  r <- chk(c(`28` = -12), syn_ev(28, -17, frame = 0.34), plausible.offsets = pl, frame.only = TRUE)
  expect_equal(r$shifts$offsets_start, -12L)
})

test_that("frame guard: a correction never lowers frame 0", {
  # non-periodic length (weak frame, class 1 slightly ahead) with a strong TTS peak for -12: keep -11
  ev <- rbindlist(list(syn_ev(28, -12), syn_ev(29, -12), syn_ev(21, -11, frame = 0.37, tis = 0, tts = 0)))
  ev[fraction == 21, tts := list(list(replace(rep(1, 33), -15 + 31, 40)))]
  r <- chk(c(`28` = -12, `29` = -12, `21` = -11), ev)
  expect_equal(r$shifts[fraction == 21]$offsets_start, -11L)
  expect_match(r$log[fraction == 21]$method, "^kept_")
  # periodic length: a TIS peak in another class can not win against the frame
  ev <- syn_ev(28, -12, tis = 0, tts = 0)
  r <- chk(c(`28` = -12), ev)
  expect_equal(r$shifts$offsets_start, -12L)
})

test_that("periodic lengths are frame corrected, lengths without own evidence are kept", {
  # every periodic length is one class off (as after a realign that moved 5' ends by 1 nt)
  ev <- rbindlist(list(syn_ev(28, -11, tis = 0, tts = 0), syn_ev(29, -11, tis = 0, tts = 0),
                       syn_ev(30, -11, frame = 0.36, tis = 0, tts = 0)))
  r <- chk(c(`28` = -12, `29` = -12, `30` = -12), ev)
  expect_equal(r$shifts$offsets_start, c(-11L, -11L, -12L))
  expect_equal(r$log[fraction == 30]$method, "kept_no_evidence")
})

test_that("sibling consensus is the most common unflagged offset of the other libraries", {
  lg <- function(o, fl = "") data.table(fraction = 21L, detected = o, flags = fl)
  cons <- ORFik:::shift_sibling_consensus(list(lg(-16L, "implausible"), lg(-11L), lg(-11L), lg(-12L)), 1)
  expect_equal(unname(cons["21"]), -11L)
  expect_null(ORFik:::shift_sibling_consensus(list(lg(-12L)), 1))
})

test_that("plausible range is wider for prokaryotes", {
  expect_equal(shift_plausible_offsets(), c(-15L, -9L))
  expect_equal(shift_plausible_offsets("Homo sapiens"), c(-15L, -9L))
  expect_equal(shift_plausible_offsets("Escherichia coli"), c(-22L, -6L))
})

test_that("mito mode detection uses the first '_' token of fraction", {
  df <- data.frame(fraction = c("mito_12h_chx_chloram", "mito_2d", "Mitochondria__chl", "mito_auto_1",
                                "MitoticArrest", "mitosis_enrichment", "chx_chloram", NA))
  expect_equal(ORFik:::shift_is_mito(df), c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
})

test_that("mito offsets: dominant mt CDS frame gives the offset in 11..13", {
  ft <- data.table(fraction = 26:29, reads = c(5000, 5000, 5000, 10), best_frame = c(2L, 1L, 0L, 0L),
                   frame_frac = c(0.5, 0.5, 0.5, 0.9))
  r <- ORFik:::shift_mito_offsets_from_frames(ft)
  expect_equal(r$shifts$offsets_start, c(-13L, -11L, -12L))
  expect_equal(r$method, "mito_frame")
  r <- ORFik:::shift_mito_offsets_from_frames(ft[0])
  expect_equal(r$method, "mito_fallback")
  expect_true(all(r$shifts$offsets_start == -12L))
})

test_that("real failure cases (saved evidence) are corrected", {
  dir <- test_path("fixtures", "pshift_check")
  skip_if_not(dir.exists(dir))
  # SRR9651905 (PRJNA553160, mouse): weak-FFT auto detection gave 25:-17 29:-17; the 14 Nov offsets -11/-12 were right
  x <- readRDS(file.path(dir, "SRR9651905.rds"))
  expect_equal(x$detected$offsets_start, c(-17L, -17L))
  r <- ORFik:::shift_check(x$detected, x$evidence)
  expect_equal(r$shifts$offsets_start, x$expected$offsets_start[match(r$shifts$fraction, x$expected$fraction)])
  expect_equal(r$shifts$offsets_start, c(-12L, -11L))
  expect_true(all(r$log$frame0_final > 0.55))
  # PRJNA453915 SRR7073121: frame 0 fell 40 -> 31% after a realign; all -12, data in class 1 at every length
  x <- readRDS(file.path(dir, "SRR7073121.rds"))
  r <- ORFik:::shift_check(x$detected, x$evidence)
  expect_true(all(r$log$frame0_final >= r$log$frame0_detected))
  expect_equal(r$shifts[fraction %in% c(26, 29, 32)]$offsets_start, c(-11L, -11L, -11L))
  # weakly periodic lengths without a clear peak are no longer moved by the library consensus (1.29.23)
  expect_true(all(r$log[!(fraction %in% c(26, 29, 32))]$changed == FALSE))
  # PRJNA924679 SRR27474969 MitoIP: mito frame table gives the pipeline's mito offsets
  m <- readRDS(file.path(dir, "PRJNA924679_mito.rds"))
  expect_true(all(ORFik:::shift_is_mito(data.frame(fraction = m$fraction)) == m$is_mito))
  ft <- m$mito$log[, .(fraction, reads, best_frame, frame_frac)]
  r <- ORFik:::shift_mito_offsets_from_frames(ft)
  expect_equal(r$shifts$offsets_start, m$ref$offset[match(r$shifts$fraction, m$ref$len)])
})

test_that("detectRibosomeShifts: check keeps a good library unchanged and logs per length", {
  df <- ORFik.template.experiment.zf()
  f <- filepath(df[1, ], "ofst")
  a <- detectRibosomeShifts(f, loadTxdb(df), check.shifts = FALSE)
  b <- detectRibosomeShifts(f, loadTxdb(df))
  expect_equal(b$offsets_start, a$offsets_start)
  expect_equal(b$fraction, a$fraction)
  log <- attr(b, "shift_check")$log
  expect_equal(log$fraction, a$fraction)
  expect_false(any(log$changed))
  expect_null(attr(a, "shift_check"))
})

test_that("shiftFootprintsByExperiment with check: same offsets on a good library, decisions written", {
  df <- ORFik.template.experiment.zf()[1, ]
  out <- file.path(tempfile(), "pshifted/")
  shiftFootprintsByExperiment(df, out.dir = out, output_format = "ofst", BPPARAM = BiocParallel::SerialParam())
  s1 <- readRDS(file.path(out, "shifting_table.rds"))
  expect_null(attr(s1[[1]], "shift_check"))
  expect_true(file.exists(file.path(out, "shift_check.csv")))
  out2 <- file.path(tempfile(), "pshifted/")
  shiftFootprintsByExperiment(df, out.dir = out2, output_format = "ofst", check.shifts = FALSE,
                              BPPARAM = BiocParallel::SerialParam())
  s2 <- readRDS(file.path(out2, "shifting_table.rds"))
  expect_equal(as.data.frame(s1[[1]]), as.data.frame(s2[[1]]))
  expect_false(file.exists(file.path(out2, "shift_check.csv")))
})

test_that("SRR9651905 end to end on the server (unshifted ofst)", {
  skip_on_cran(); skip_on_ci()
  csv <- "/home/rstudio/livemount/Bio_data/ORFik_experiments_local/PRJNA553160-mus_musculus.csv"
  skip_if_not(file.exists(csv))
  df <- read.experiment(csv)
  f <- grep("SRR9651905", filepath(df[df$libtype == "RFP", ], "ofst"), value = TRUE)[1]
  skip_if_not(file.exists(f))
  b <- detectRibosomeShifts(f, loadTxdb(df), accepted.lengths = c(20L, 21L, 25:33))
  expect_false(any(b$offsets_start == -17L))
  expect_true(all(b$offsets_start %in% c(-11L, -12L)))
})

test_that("fast periodicity window and TTS profile equal the windowPerReadLength results", {
  df <- ORFik.template.experiment.zf()
  txdb <- loadTxdb(df)
  txn <- filterTranscripts(txdb, 30, 150, NULL)
  cds <- loadRegion(txdb, "cds", names.keep = txn)
  tx <- loadRegion(txdb, "tx")[txn]
  r5 <- convertToOneBasedRanges(fimport(filepath(df[1, ], "ofst")), addSizeColumn = TRUE,
                                addScoreColumn = TRUE, along.reference = TRUE)
  a <- windowPerReadLength(cds, tx, r5, pShifted = FALSE, upstream = 0, downstream = 149, zeroPosition = 0,
                           scoring = "transcriptNormalized", acceptedLengths = 28:30,
                           drop.zero.dt = TRUE, append.zeroes = TRUE)
  b <- ORFik:::shift_window_tn(startRegion(cds, tx, TRUE, 0, 149), r5, 28:30, 150L)
  expect_equal(as.data.frame(a)[, c("position", "score", "fraction")], as.data.frame(b),
               tolerance = 1e-12, ignore_attr = TRUE)
  old <- windowPerReadLength(stopCodons(cds, TRUE), tx, r5, pShifted = FALSE, upstream = 30, downstream = 2,
                             acceptedLengths = 28:30, scoring = "sum")
  ev <- ORFik:::shift_evidence_tts(data.table(fraction = 28:30, tts = rep(list(numeric(0)), 3)), 28:30, r5, cds, tx)
  for (l in 28:30) {
    v <- rep(0, 33); y <- old[fraction == l]; v[y$position + 31] <- y$score
    expect_equal(as.numeric(ev$tts[[which(ev$fraction == l)]]), v)
  }
})
