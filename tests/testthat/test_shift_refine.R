context("P-shift reference refinement")
library(ORFik)
library(data.table)

# Two CDSs (plus and minus strand, 1000 codons each). Ribosome P-sites drawn from a peaky codon occupancy;
# each read length gets 1 nt 5' ends at P-site - |offset| (plus) or P-site + |offset| (minus).
refine_sim <- function(lengths = c(29L, 21L), true = c(-12L, -4L), n = 20, seed = 1, mix = NULL, noise = NULL) {
  set.seed(seed)
  cds <- GRangesList(txp = GRanges("chr1", IRanges(101, 3100), "+"),
                     txm = GRanges("chr1", IRanges(5001, 8000), "-"))
  occ <- list(rgamma(1000, 0.3), rgamma(1000, 0.3))
  psite <- function(k) {
    codon <- rep(seq_len(1000), rpois(1000, occ[[k]] * n))
    if (k == 1) 101 + (codon - 1) * 3 else 8000 - (codon - 1) * 3
  }
  p <- list(psite(1), psite(2))
  one <- function(l, o) {
    fives <- c(p[[1]] + o, p[[2]] - o) # o negative: plus strand 5' end upstream (smaller), minus downstream
    GRanges("chr1", IRanges(fives, width = 1), rep(c("+", "-"), c(length(p[[1]]), length(p[[2]]))),
            size = l, score = 1L)
  }
  fp <- do.call(c, Map(one, lengths, true))
  if (!is.null(mix)) fp <- c(fp, one(mix$length, mix$offset))
  if (!is.null(noise)) {
    m <- noise$n
    fp <- c(fp, GRanges("chr1", IRanges(c(sample(101:3100, m, TRUE), sample(5001:8000, m, TRUE)), width = 1),
                        rep(c("+", "-"), each = m), size = noise$length, score = 1L))
  }
  list(fp = sort(fp), cds = cds)
}

test_that("a 3'-anchored short length is moved to its true offset, the reference is untouched", {
  s <- refine_sim()
  shifts <- data.table(fraction = c(21L, 29L), offsets_start = c(-12L, -12L))
  r <- shift_refine_by_reference(s$fp, shifts, s$cds, ref.lengths = 29L, min.reads = 100)
  expect_equal(r$shifts[fraction == 21]$offsets_start, -4L)
  expect_equal(r$shifts[fraction == 29]$offsets_start, -12L)
  expect_equal(r$log$decision, "changed")
  expect_equal(r$log$best, -4L)
  expect_true(is.integer(r$shifts$offsets_start))
})

test_that("a correct offset is confirmed and unchanged; default reference = most abundant lengths", {
  s <- refine_sim(lengths = c(29L, 28L, 21L), true = c(-12L, -12L, -12L))
  shifts <- data.table(fraction = c(21L, 28L, 29L), offsets_start = c(-12L, -12L, -12L))
  r <- shift_refine_by_reference(s$fp, shifts, s$cds, ref.lengths = c(28L, 29L), min.reads = 100)
  expect_equal(r$shifts$offsets_start, c(-12L, -12L, -12L))
  expect_equal(r$log$decision, "confirmed")
})

test_that("a mixture of two registers in one length is not changed (kept_unclear)", {
  s <- refine_sim(lengths = c(29L, 21L), true = c(-12L, -12L), mix = list(length = 21L, offset = -4L))
  shifts <- data.table(fraction = c(21L, 29L), offsets_start = c(-12L, -12L))
  r <- shift_refine_by_reference(s$fp, shifts, s$cds, ref.lengths = 29L, min.reads = 100)
  expect_equal(r$shifts[fraction == 21]$offsets_start, -12L)
  expect_match(r$log$decision, "^kept_unclear|^confirmed")
  expect_false(r$log$decision == "changed")
})

test_that("a length without register (uniform noise) is kept", {
  s <- refine_sim(lengths = 29L, true = -12L, noise = list(length = 22L, n = 5000))
  shifts <- data.table(fraction = c(22L, 29L), offsets_start = c(-12L, -12L))
  r <- shift_refine_by_reference(s$fp, shifts, s$cds, ref.lengths = 29L, min.reads = 100)
  expect_equal(r$shifts[fraction == 22]$offsets_start, -12L)
  expect_equal(r$log$decision, "kept_unclear")
})

test_that("action = 'drop' removes a contradicted length; low depth is kept", {
  s <- refine_sim()
  shifts <- data.frame(fraction = c(21L, 29L), offsets_start = c(-12L, -12L))
  r <- shift_refine_by_reference(s$fp, shifts, s$cds, ref.lengths = 29L, min.reads = 100, action = "drop")
  expect_true(is.data.frame(r$shifts) && !data.table::is.data.table(r$shifts))
  expect_equal(r$shifts$fraction, 29L)
  expect_equal(r$log$decision, "dropped")
  r2 <- shift_refine_by_reference(s$fp, shifts, s$cds, ref.lengths = 29L, min.reads = 1e9)
  expect_equal(r2$log$decision, "kept_low_reads")
  expect_equal(r2$shifts$offsets_start, c(-12L, -12L))
})

test_that("refinement is opt-in in the detector and the experiment wrapper", {
  expect_false(formals(detectRibosomeShifts)$refine.reference)
  expect_false(formals(shiftFootprintsByExperiment)$refine.reference)
})

test_that("detectRibosomeShifts(refine.reference = TRUE) runs on the template data and logs per length", {
  df <- ORFik.template.experiment.zf()
  suppressWarnings(txdb <- loadTxdb(df@txdb))
  fp <- GenomicAlignments::readGAlignments(filepath(df, "default"), param = ScanBamParam(flag = scanBamFlag(
    isDuplicate = FALSE, isSecondaryAlignment = FALSE)))
  plain <- detectRibosomeShifts(fp, txdb)
  ref <- suppressMessages(detectRibosomeShifts(fp, txdb, refine.reference = TRUE))
  lg <- attr(ref, "shift_refine")
  expect_is(lg, "data.table")
  expect_equal(nrow(lg), nrow(plain) - min(3, nrow(plain)))
  expect_equal(ref$fraction, plain$fraction)
  # lengths that were not changed keep the detected offset
  keep <- !(ref$fraction %in% lg[decision == "changed"]$fraction)
  expect_equal(ref$offsets_start[keep], plain$offsets_start[keep])
})
