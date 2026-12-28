# Reference-length refinement of per read length P-site offsets.
#
# detectRibosomeShifts() and its check decide each read length from start / stop codon 5' end peaks inside the
# footprint geometry range (plausible.offsets, -15..-9 for eukaryotes). Short footprints (20-24 nt) of many
# libraries are 3'-anchored fragments: they share the 3' end of the 28-30 nt footprints, so their P-site sits
# only 3-5 nt from the 5' end. Such lengths have little or no initiation peak, fall back to the typical -12 and
# land 2-3 codons downstream of every elongating ribosome. The refinement below measures the register of each
# length directly in the CDS bodies: it cross-correlates the length's candidate P-sites with the P-sites of
# the well-determined reference lengths over the best covered CDSs (all sharp pauses and peaks, not only the
# start and stop codon).

#' Refine P-site offsets of read lengths against reference lengths
#'
#' For each non-reference read length, the 5' ends are placed at every candidate offset and the
#' resulting P-sites are cross-correlated with the P-sites of the reference lengths (already shifted
#' with their own offsets) over the CDS bodies of the best covered transcripts. Both tracks are
#' normalised per CDS, so every CDS weighs the same. The candidate with the highest score wins;
#' the current offset is replaced only when the winner is clear:
#' at least code{min.ratio} times the score at the current offset, at least code{min.ratio}
#' times the best candidate outside +-1 nt of the winner (no mixture of two registers), and at
#' least code{min.strength} times the median score over all candidates.
#' This is opt-in (argument code{refine.reference} of code{link{detectRibosomeShifts}});
#' defaults of the detector are unchanged.
#' @param footprints GRanges / GAlignments of unshifted reads (as given to detectRibosomeShifts),
#' or the 1 nt 5' end GRanges with code{size} and code{score} columns from
#' code{convertToOneBasedRanges(..., addSizeColumn = TRUE, addScoreColumn = TRUE)}
#' @param shifts data.frame / data.table with columns fraction (read length) and offsets_start
#' @param cds GRangesList of CDSs (the best covered ones are selected here)
#' @param ref.lengths integer, reference read lengths, default NULL: the (up to) 3 lengths of
#' code{shifts} with the most reads in the CDSs.
#' @param lengths integer, lengths to refine, default: all lengths of shifts that are not references
#' @param candidates integer, candidate offsets, default -20:-1 (a candidate o is used for length l
#' only if -o < l)
#' @param top_tx integer, number of best covered CDSs used, default 300
#' @param trim integer, nt excluded at both CDS ends (initiation / termination peaks), default 45
#' @param min.ratio numeric, default 1.5
#' @param min.strength numeric, default 2
#' @param min.reads numeric, default 2000, minimum reads of a length inside the used CDS bodies
#' @param action character, "change" (default, replace the offset) or "drop" (remove lengths whose
#' current offset is contradicted, i.e. not P-shift them at all)
#' @return a list: shifts (refined table, same columns as input; with action = "drop" contradicted
#' lengths are removed) and log (one row per length: fraction, current, best, score_current,
#' score_best, score_second, ratio_current, strength, reads, decision)
#' @family pshifting
#' @export
#' @examples
#' # Synthetic example: 29 nt reads with offset -12, 21 nt reads 3'-anchored (true offset -4)
#' gr <- GRanges("chr1", IRanges(1, 4000), "+")
#' cds <- GRangesList(tx1 = GRanges("chr1", IRanges(101, 3100), "+"))
#' set.seed(1)
#' occ <- rgamma(1000, 0.3) # codon occupancy
#' p <- 100 + (rep(seq_len(1000), rpois(1000, occ * 20)) - 1) * 3 + 1 # P-site positions
#' fp <- GRanges("chr1", IRanges(c(p - 12, p - 4), width = 1), "+",
#'               size = rep(c(29L, 21L), each = length(p)), score = 1L)
#' shifts <- data.frame(fraction = c(21L, 29L), offsets_start = c(-12L, -12L))
#' shift_refine_by_reference(fp, shifts, cds, ref.lengths = 29L, min.reads = 100)$log
shift_refine_by_reference <- function(footprints, shifts, cds, ref.lengths = NULL, lengths = NULL,
                                      candidates = -20:-1, top_tx = 300L, trim = 45L, min.ratio = 1.5,
                                      min.strength = 2, min.reads = 2000, action = c("change", "drop")) {
  action <- match.arg(action)
  shifts_in <- shifts
  shifts <- as.data.table(shifts)
  shifts[, fraction := as.integer(fraction)]
  if (!all(c("size", "score") %in% colnames(mcols(footprints))) || !all(width(footprints) == 1)) {
    footprints <- convertToOneBasedRanges(footprints, addSizeColumn = TRUE, addScoreColumn = TRUE,
                                          along.reference = TRUE)
  }
  footprints <- footprints[footprints$size %in% shifts$fraction]
  empty_log <- data.table(fraction = integer(), current = integer(), best = integer(), score_current = numeric(),
                          score_best = numeric(), score_second = numeric(), ratio_current = numeric(),
                          strength = numeric(), reads = numeric(), decision = character())
  if (!length(footprints) || !length(cds)) return(list(shifts = shifts_in, log = empty_log))
  cw_all <- widthPerGroup(cds, FALSE)
  cds <- cds[cw_all > 2 * trim + 60]
  if (!length(cds)) return(list(shifts = shifts_in, log = empty_log))
  # pre-select the best covered CDSs (all lengths, score weighted) before mapping to transcript coordinates
  nc <- countOverlapsW(cds, footprints, "score")
  cds <- cds[utils::head(order(-nc), 2L * top_tx)]
  cds <- cds[nc[match(names(cds), names(nc))] > 0]
  if (!length(cds)) return(list(shifts = shifts_in, log = empty_log))
  footprints <- footprints[footprints %over% cds]
  m <- GenomicFeatures::mapToTranscripts(granges(footprints), cds, ignore.strand = FALSE)
  if (!length(m)) return(list(shifts = shifts_in, log = empty_log))
  d <- data.table(g = mcols(m)$transcriptsHits, p = start(m) - 1L,
                  size = footprints$size[mcols(m)$xHits], w = as.numeric(footprints$score[mcols(m)$xHits]))
  d[, cw := widthPerGroup(cds, FALSE)[g]]
  d <- d[, .(w = sum(w)), by = .(g, p, size, cw)]
  if (is.null(ref.lengths)) {
    ab <- d[, .(n = sum(w)), by = size][order(-n)]
    ref.lengths <- utils::head(ab$size, 3)
  }
  ref.lengths <- intersect(as.integer(ref.lengths), shifts$fraction)
  if (!length(ref.lengths)) stop("No reference length in the shift table")
  if (is.null(lengths)) lengths <- setdiff(shifts$fraction, ref.lengths)
  lengths <- intersect(as.integer(lengths), shifts$fraction)
  off <- stats::setNames(shifts$offsets_start, shifts$fraction)
  # reference P-sites (transcript coordinates), interior only, per CDS normalised; best covered CDSs
  ref <- d[size %in% ref.lengths][, P := p - off[as.character(size)]][P >= trim & P < cw - trim]
  ref <- ref[, .(r = sum(w)), by = .(g, P, cw)]
  gs <- ref[, .(n = sum(r), len = cw[1] - 2L * trim), by = g][order(-n)]
  gs <- utils::head(gs[n >= 20], top_tx)
  ref <- ref[g %in% gs$g]
  ref[, r := r / (sum(r) / gs$len[match(g, gs$g)]), by = g]
  rows <- lapply(lengths, function(l) {
    cand <- candidates[-candidates < l]
    x <- d[size == l & g %in% gs$g]
    cur <- as.integer(off[as.character(l)])
    if (!(cur %in% cand)) cand <- sort(unique(c(cand, cur)))
    reads <- sum(x[p >= trim & p < cw - trim]$w)
    sc <- vapply(cand, function(o) {
      y <- x[, .(g, P = p - o, w, cw)][P >= trim & P < cw - trim]
      if (!nrow(y)) return(0)
      y[, w := w / (sum(w) / gs$len[match(g, gs$g)]), by = g]
      j <- ref[y, on = .(g, P), nomatch = NULL]
      sum(j$r * j$w) / sum(gs$len)
    }, numeric(1))
    b <- which.max(sc); best <- cand[b]
    far <- abs(cand - best) > 1
    second <- if (any(far)) max(sc[far]) else 0
    s_cur <- sc[cand == cur]
    med <- stats::median(sc)
    eps <- 1e-6 * max(sc, 1e-12)
    ratio_cur <- (sc[b] + eps) / (s_cur + eps)
    strength <- (sc[b] + eps) / (med + eps)
    clear <- reads >= min.reads && strength >= min.strength && (sc[b] + eps) >= min.ratio * (second + eps)
    decision <- if (reads < min.reads) "kept_low_reads" else if (best == cur) {
      if (clear) "confirmed" else "kept_unclear"
    } else if (clear && ratio_cur >= min.ratio) {
      if (action == "change") "changed" else "dropped"
    } else "kept_unclear"
    data.table(fraction = l, current = cur, best = best, score_current = s_cur, score_best = sc[b],
               score_second = second, ratio_current = ratio_cur, strength = strength, reads = reads,
               decision = decision)
  })
  log <- rbindlist(c(list(empty_log), rows), use.names = TRUE)
  out <- copy(shifts)
  ch <- log[decision == "changed"]
  if (nrow(ch)) out[match(ch$fraction, fraction), offsets_start := ch$best]
  if (action == "drop") out <- out[!(fraction %in% log[decision == "dropped"]$fraction)]
  if (is.integer(shifts$offsets_start)) out[, offsets_start := as.integer(offsets_start)]
  out <- out[, colnames(shifts), with = FALSE]
  if (inherits(shifts_in, "data.table")) list(shifts = out, log = log) else list(shifts = as.data.frame(out), log = log)
}
