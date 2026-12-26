# Mis-shift detection and per read length correction of detected P-site offsets.
#
# detectRibosomeShifts() picks one offset per read length from a change point in the start codon (TIS)
# meta-profile of 5' ends. On some libraries that change point lands on junk (offsets far from the footprint
# geometry, an offset that puts the P-sites out of the CDS frame, or a codon that neither the initiation nor the
# termination peak supports). The check below measures, per read length, three independent pieces of evidence on
# the unshifted 5' ends and only touches lengths whose detected offset contradicts them:
#  - CDS frame: share of 5' ends per frame class in the CDS body (transcript normalised). The offset decides which
#    class becomes frame 0, so a periodic length fixes the offset modulo 3.
#  - TIS peak: initiating ribosomes have their P-site on the start codon, so the 5' end peak sits at the offset.
#  - TTS peak: terminating ribosomes have the stop codon in the A-site, so the 5' end peak sits at offset - 3.
# Unflagged lengths keep the detected offset unchanged.

#' Plausible range of 5' P-site offsets
#'
#' Range of offsets (negative, ORFik convention: P-site = 5' end - offset)
#' accepted by the mis-shift check of \code{\link{detectRibosomeShifts}}
#' for a cytosolic 80S / 70S monosome footprint. Footprints protect about
#' 12 nt 5' of the P-site (observed -9 to -15 over read lengths 20 - 36 nt).
#' Prokaryotes (MNase digestion) give more variable 5' ends, so their range is wider.
#' @param organism character, default NULL (eukaryote range). Scientific name, used to
#' widen the range for bacteria and archaea.
#' @return integer vector of length 2, c(min, max), e.g. c(-15L, -9L)
#' @family pshifting
#' @export
#' @examples
#' shift_plausible_offsets()
#' shift_plausible_offsets("Escherichia coli")
shift_plausible_offsets <- function(organism = NULL) {
  if (shift_is_prokaryote(organism)) return(c(-22L, -6L))
  c(-15L, -9L)
}

#' Is an organism a prokaryote (for P-site offset checks)
#'
#' Genus list of bacteria and archaea with Ribo-seq data. Prokaryote footprints (MNase digestion) have
#' variable 5' ends, so the P-site offset check of \code{\link{detectRibosomeShifts}} only corrects the
#' frame for them (argument \code{frame.only}) and uses a wider plausible range.
#' @inheritParams shift_plausible_offsets
#' @return logical(1)
#' @family pshifting
#' @export
#' @examples
#' shift_is_prokaryote("Escherichia coli")
#' shift_is_prokaryote("Homo sapiens")
shift_is_prokaryote <- function(organism = NULL) {
  prok <- c("Escherichia", "Bacillus", "Mycobacterium", "Mycolicibacterium", "Staphylococcus", "Streptococcus",
            "Salmonella", "Pseudomonas", "Vibrio", "Caulobacter", "Listeria", "Haloferax", "Methanosarcina",
            "Sulfolobus", "Saccharolobus", "Zymomonas", "Synechocystis", "Synechococcus", "Klebsiella",
            "Thermus", "Clostridium", "Clostridioides", "Streptomyces", "Halobacterium", "Enterococcus",
            "Mycoplasma", "Mycoplasmoides", "Shewanella", "Acinetobacter", "Yersinia", "Shigella", "Borrelia",
            "Chlamydia", "Campylobacter", "Helicobacter", "Lactococcus", "Lactobacillus", "Corynebacterium",
            "Agrobacterium", "Sinorhizobium", "Rhodobacter", "Anabaena", "Nostoc", "Prochlorococcus",
            "Methanococcus", "Methanocaldococcus", "Thermococcus", "Pyrococcus", "Haloarcula", "Deinococcus")
  !is.null(organism) && length(organism) == 1 && !is.na(organism) &&
    tolower(sub("[ _].*$", "", trimws(organism))) %in% tolower(prok)
}

#' Frame class of 5' ends in the CDS body per read length
#'
#' The class (5' end CDS position modulo 3, 0 = first base of the start codon) with the most 5' ends;
#' a P-site offset o puts P-sites in frame 0 when o \%\% 3 equals it.
#' @param frames data.table(fraction, frame, norm), from shift_cds_frames
#' @param lengths integer, read lengths
#' @param min.reads numeric, default 200, fewer 5' ends in the CDS body: NA
#' @param min.ratio numeric, default 1.1, top class / second class, else NA
#' @return integer vector named by lengths, NA where the class is not determined
#' @keywords internal
shift_frame_class <- function(frames, lengths, min.reads = 200, min.ratio = 1.1) {
  res <- vapply(lengths, function(l) {
    x <- frames[frames$fraction == l]
    f <- c(0, 0, 0); f[x$frame + 1L] <- x$norm
    if (sum(f) < min.reads) return(NA_integer_)
    srt <- sort(f, decreasing = TRUE)
    if (srt[1] < min.ratio * srt[2]) return(NA_integer_)
    as.integer(which.max(f) - 1L)
  }, integer(1))
  stats::setNames(res, lengths)
}

#' CDS frame mass of 5' ends per read length over whole CDS bodies
#'
#' One mapping of the (collapsed) 5' ends to CDS coordinates; 5' ends at CDS positions
#' 18 .. width - 30 (0-based, P-sites inside the CDS body) count, weighted by score.
#' @param footprints GRanges of one based 5' ends with size and score columns
#' @param cds GRangesList
#' @param lengths integer
#' @param max.positions numeric, default 1e5, at most this many CDS 5' end positions per read length are mapped
#' @return data.table(fraction, frame, norm)
#' @keywords internal
shift_cds_frames <- function(footprints, cds, lengths, max.positions = 1e5) {
  x <- footprints[footprints$size %in% lengths]
  x <- x[x %over% cds]
  # frame shares need no full depth: per read length, at most max.positions 5' end positions (even stride
  # over genome sorted positions, unbiased); low depth lengths keep all positions
  n <- tabulate(match(x$size, lengths), length(lengths))
  if (any(n > max.positions)) {
    keep <- unlist(lapply(seq_along(lengths), function(k) {
      idx <- which(x$size == lengths[k])
      if (length(idx) > max.positions) idx[unique(round(seq(1, length(idx), length.out = max.positions)))] else idx
    }), use.names = FALSE)
    x <- x[sort(keep)]
  }
  m <- GenomicFeatures::mapToTranscripts(granges(x), cds, ignore.strand = FALSE)
  if (!length(m)) return(data.table(fraction = integer(), frame = integer(), norm = numeric()))
  xi <- mcols(m)$xHits
  p <- start(m) - 1L
  cw <- widthPerGroup(cds, FALSE)[mcols(m)$transcriptsHits]
  d <- data.table(fraction = x$size[xi], w = x$score[xi], p = p)[p >= 18L & p < cw - 30L]
  d[, .(norm = sum(w)), by = .(fraction, frame = p %% 3L)]
}

#' Per read length evidence for P-site offsets
#'
#' Unshifted 5' end evidence used by the mis-shift check, built from the tables
#' detectRibosomeShifts already computes (no extra pass over the reads):
#' CDS frame shares from the periodicity window (CDS positions >= 18, transcript normalised)
#' and the start codon 5' end profile (-30..29, top transcripts). The stop codon profile
#' (-30..2, 0 = first base of the stop codon) is added later by \code{shift_evidence_tts}
#' only for the lengths that need it.
#' @param period data.table (fraction, position, score) of 5' ends in CDS positions 0..firstN-1,
#' or a frame table (fraction, frame, norm) from shift_cds_frames
#' @param tis data.table (fraction, position, score) of 5' ends in -30..29 around start codons
#' @param lengths integer, read lengths
#' @param cds_reads named numeric (names = lengths), CDS reads per length (depth gate), default:
#' sum of the frame table
#' @return a data.table, one row per read length: fraction, cds_reads, f0, f1, f2 (frame mass of
#' 5' ends at CDS positions p, p \%\% 3 == 0/1/2), tis (list, 60 values), tts (list, NULL until added)
#' @keywords internal
shift_evidence <- function(period, tis, lengths, cds_reads = NULL) {
  lengths <- sort(unique(as.integer(lengths)))
  fr <- if (all(c("frame", "norm") %in% colnames(period))) period else
    period[position >= 18 & fraction %in% lengths, .(norm = sum(score)), by = .(fraction, frame = position %% 3)]
  ev <- data.table(fraction = lengths)
  for (k in 0:2) {
    x <- fr[frame == k]
    data.table::set(ev, j = paste0("f", k), value = as.numeric(x$norm[match(ev$fraction, x$fraction)]))
    data.table::set(ev, which(is.na(ev[[paste0("f", k)]])), paste0("f", k), 0)
  }
  if (is.null(cds_reads)) cds_reads <- fr[, .(n = sum(norm)), by = fraction][, stats::setNames(n, fraction)]
  ev[, cds_reads := as.numeric(cds_reads[as.character(fraction)])]
  ev[is.na(cds_reads), cds_reads := 0]
  ev[, tis := lapply(fraction, function(l) {
    v <- rep(0, 60); x <- tis[fraction == l & position >= -30 & position <= 29]
    v[x$position + 31L] <- x$score; v })]
  ev[, tts := rep(list(numeric(0)), .N)]
  ev[]
}

#' Add stop codon 5' end profiles to shift evidence
#' @param ev data.table from shift_evidence
#' @param need integer, read lengths to measure
#' @inheritParams shift_evidence
#' @param footprints GRanges of one based 5' ends with size and score columns
#' @param cds,tx GRangesList
#' @return ev with the tts column filled for need
#' @keywords internal
shift_evidence_tts <- function(ev, need, footprints, cds, tx) {
  need <- intersect(as.integer(need), ev$fraction)
  if (!length(need)) return(ev)
  # 33 nt windows (-30..2 around the first stop codon base) in transcript coordinates; only reads inside
  # a window are mapped (one overlap + one mapping for all lengths, instead of a coverage pass per length)
  win <- startRegion(stopCodons(cds, is.sorted = TRUE), tx, TRUE, upstream = 30, downstream = 2)
  win <- win[widthPerGroup(win, FALSE) == 33L]
  x <- footprints[footprints$size %in% need]
  x <- x[x %over% win]
  prof <- data.table(fraction = integer(), position = integer(), score = numeric())
  if (length(x) > 0) {
    m <- GenomicFeatures::mapToTranscripts(granges(x), win, ignore.strand = FALSE)
    if (length(m) > 0) {
      xi <- mcols(m)$xHits
      prof <- data.table(fraction = x$size[xi], position = start(m) - 31L, score = x$score[xi])[
        , .(score = sum(score)), by = .(fraction, position)]
    }
  }
  for (l in need) {
    v <- rep(0, 33); y <- prof[fraction == l & position >= -30 & position <= 2]
    v[y$position + 31L] <- y$score
    data.table::set(ev, which(ev$fraction == l), "tts", list(list(v)))
  }
  ev
}

#' Check detected P-site offsets per read length and correct mis-shifts
#'
#' For every read length, the detected offset is compared with the evidence from
#' \code{\link{shift_evidence}}. A length is flagged when\cr
#' - implausible: the offset is outside \code{plausible.offsets},\cr
#' - wrong_frame: the length is periodic in the CDS (at least \code{min.cds.reads} 5' ends in the CDS body,
#' max frame share >= \code{min.frame} and >= \code{min.frame.ratio} times the second; or a strong frame,
#' share >= 0.5 and >= 2 times the second, from \code{min.cds.reads.strong} 5' ends) and the offset puts
#' the P-sites out of frame 0,\cr
#' - tis_tts_disagree: clear start (TIS) and stop (TTS) 5' end peaks agree on another offset
#' (in the frame class when periodic; not tested with \code{frame.only}),\cr
#' - low_contrast: no clear TIS peak and no CDS periodicity, i.e. nothing supports the offset.\cr
#' A peak is clear when it is >= \code{min.peak} times the profile median and has >= \code{min.peak.reads} reads.\cr
#' Flagged lengths are only changed with evidence for the new offset (since ORFik 1.29.23):\cr
#' - candidates are \code{candidate.offsets} (default -18..-6, always covering the plausible range),
#' restricted to the CDS frame class when periodic; a candidate outside \code{plausible.offsets} can only be
#' chosen by a clear peak,\cr
#' - TIS and TTS peaks agreeing on a candidate: that candidate (periodic or not),\cr
#' - periodic lengths: a clear TIS peak not contradicted by the TTS peak; otherwise a frame-only fix: the
#' in-class plausible candidate within 2 nt of the detected offset (any in-class plausible candidate when the
#' detected offset is implausible) chosen by the TTS peak, the sibling (study) consensus or the typical offset,\cr
#' - not periodic and no agreeing peaks (e.g. low_contrast, low depth): kept ("kept_no_evidence"),\cr
#' - \code{frame.only = TRUE} (prokaryotes: 5' end start codon peaks do not identify the codon): only the
#' frame is corrected, to the in-class plausible candidate nearest the detected offset.\cr
#' A frame guard keeps the detected offset when the new one lowers frame 0 by more than 2 points.
#' If the new offset equals the detected one the length is kept (logged as confirmed).\cr
#' The check works per library and mapper branch. Callers with several mapper branches of one library
#' (all / unique mappers) should decide once and reuse the table for the other branch
#' (massiveNGSpipe copies the all-mapper offsets to the unique-mapper branch).
#' @param shifts data.table with fraction and offsets_start (detected offsets)
#' @param evidence data.table from \code{\link{shift_evidence}}
#' @param plausible.offsets integer(2), see \code{\link{shift_plausible_offsets}}
#' @param consensus named integer vector (names = read lengths), sibling / study consensus
#' offsets per read length, default NULL.
#' @param min.frame numeric, default 0.40, minimum share of the dominant frame
#' @param min.frame.ratio numeric, default 1.25, dominant / second frame share
#' @param min.peak numeric, default 5, peak / median of the profile for a clear TIS or TTS peak
#' @param min.cds.reads numeric, default 20000, fewer 5' ends in the CDS body: no frame call
#' (was 200 in ORFik <= 1.29.22), unless the frame is strong (see min.cds.reads.strong)
#' @param min.cds.reads.strong numeric, default 2000, a strong frame (dominant share >= 0.5 and >= 2 times
#' the second) is called from this many CDS body 5' ends
#' @param min.cand.ratio numeric, default 1.5, a TIS / TTS candidate wins when its peak is at least this
#' times the next candidate of the same frame class
#' @param min.peak.reads numeric, default 20, minimum reads at a peak for it to be clear
#' @param candidate.offsets integer(2), default c(-18L, -6L), range of candidate offsets for a correction
#' (extended to cover plausible.offsets)
#' @param frame.only logical, default FALSE. TRUE (prokaryotes, see \code{\link{shift_is_prokaryote}}):
#' frame-only correction, no codon choice from 5' end peaks.
#' @return a list: shifts (corrected, same columns as input) and log (one row per length)
#' @keywords internal
shift_check <- function(shifts, evidence, plausible.offsets = shift_plausible_offsets(),
                        consensus = NULL, min.frame = 0.40, min.frame.ratio = 1.25, min.peak = 5,
                        min.cds.reads = 20000, min.cand.ratio = 1.5, min.peak.reads = 20,
                        candidate.offsets = c(-18L, -6L), frame.only = FALSE, min.cds.reads.strong = 2000) {
  shifts <- as.data.table(shifts)
  lo <- min(plausible.offsets); hi <- max(plausible.offsets)
  clo <- min(c(candidate.offsets, lo)); chi <- max(c(candidate.offsets, hi))
  pos_tis <- -30:29; pos_tts <- -30:2
  peak <- function(v, p, from, to) {
    s <- p >= from & p <= to
    if (!length(v) || sum(v[s]) <= 0) return(list(pos = NA_integer_, strength = 0, reads = 0))
    list(pos = as.integer(p[s][which.max(v[s])]), strength = max(v[s]) / max(stats::median(v), 1),
         reads = max(v[s]))
  }
  rows <- lapply(seq_len(nrow(shifts)), function(i) {
    l <- as.integer(shifts$fraction[i]); o <- as.integer(shifts$offsets_start[i])
    e <- evidence[fraction == l]
    if (!nrow(e)) {
      return(data.table(fraction = l, detected = o, periodic = FALSE, frame_class = NA_integer_, max_frame = NA_real_,
                        frame0_detected = NA_real_, tis_offset = NA_integer_, tis_strength = 0,
                        tts_offset = NA_integer_, tts_strength = 0, cds_reads = 0, flags = "no_evidence"))
    }
    f <- c(e$f0, e$f1, e$f2); fs <- if (sum(f) > 0) f / sum(f) else c(0, 0, 0)
    srt <- sort(fs, decreasing = TRUE)
    ratio <- srt[1] / max(srt[2], 1e-9)
    periodic <- (e$cds_reads >= min.cds.reads && srt[1] >= min.frame && ratio >= min.frame.ratio) ||
      (e$cds_reads >= min.cds.reads.strong && srt[1] >= 0.5 && ratio >= 2)
    cls <- which.max(fs) - 1L
    pt <- peak(e$tis[[1]], pos_tis, clo, chi)
    ps <- peak(e$tts[[1]], pos_tts, clo - 3L, chi - 3L)
    o_tts <- if (is.na(ps$pos)) NA_integer_ else ps$pos + 3L
    clear_tis <- pt$strength >= min.peak && pt$reads >= min.peak.reads
    clear_tts <- ps$strength >= min.peak && ps$reads >= min.peak.reads
    flags <- character()
    if (o < lo || o > hi) flags <- c(flags, "implausible")
    if (periodic && (o %% 3L) != cls) flags <- c(flags, "wrong_frame")
    if (!frame.only && clear_tis && clear_tts && !is.na(o_tts) && pt$pos == o_tts && pt$pos != o &&
        (!periodic || (pt$pos %% 3L) == cls)) flags <- c(flags, "tis_tts_disagree")
    if (!clear_tis && !periodic) flags <- c(flags, "low_contrast")
    data.table(fraction = l, detected = o, periodic = periodic, frame_class = cls, max_frame = srt[1],
               frame0_detected = fs[(o %% 3L) + 1L], tis_offset = pt$pos, tis_strength = pt$strength,
               tts_offset = o_tts, tts_strength = ps$strength, cds_reads = e$cds_reads,
               flags = paste(flags, collapse = ","))
  })
  log <- rbindlist(rows)
  ok <- log$flags == ""
  lib_consensus <- if (any(ok)) as.integer(round(stats::median(log$detected[ok]))) else NA_integer_
  log[, `:=`(final = detected, method = fifelse(ok, "detected", NA_character_))]
  # Lengths with own frame evidence are decided first; the typical offset of the others then uses the library
  # consensus of the unflagged and the frame-corrected lengths.
  todo <- which(!ok)
  todo <- c(todo[log$periodic[todo]], todo[!log$periodic[todo]])
  for (i in todo) {
    r <- log[i]
    if (!r$periodic) {
      keep <- ok | (log$periodic & !is.na(log$method))
      if (any(keep)) lib_consensus <- as.integer(round(stats::median(log$final[keep])))
    }
    if (r$flags == "no_evidence") { log[i, method := "detected_no_evidence"]; next }
    o <- r$detected
    cand <- clo:chi
    if (r$periodic) cand <- cand[(cand %% 3L) == r$frame_class]
    inner <- cand[cand >= lo & cand <= hi]             # plausible candidates
    e <- evidence[fraction == r$fraction]
    sib <- if (!is.null(consensus)) consensus[as.character(r$fraction)] else NA
    sib <- if (length(sib) && !is.na(sib)) as.integer(sib) else NA_integer_
    ref <- if (!is.na(sib)) sib else if (!is.na(lib_consensus)) lib_consensus else -12L
    nearest <- function(x, to) if (length(x)) x[order(abs(x - to), abs(x - ref), abs(x + 12L))][1] else NA_integer_
    typical <- nearest(inner, ref)
    pick <- function(v, p) {
      # winner among the candidates: >= min.cand.ratio x the runner-up, >= min.peak.reads reads, and (unless it is
      # the typical plausible candidate) >= min.peak x the profile median; outside the plausible range always clear
      if (is.null(v) || !length(v) || !length(cand)) return(NA_integer_)
      sc <- v[match(cand + p, seq_along(v) - 31L)]
      sc[is.na(sc)] <- 0
      if (max(sc) <= 0) return(NA_integer_)
      oo <- order(-sc, abs(cand - ref)); best <- cand[oo[1]]; s1 <- sc[oo[1]]
      s2 <- if (length(sc) > 1) sc[oo[2]] else 0
      if (s1 < min.cand.ratio * s2 || s1 < min.peak.reads) return(NA_integer_)
      if (!identical(best, typical) && s1 < min.peak * max(stats::median(v), 1)) return(NA_integer_)
      best
    }
    new <- NA_integer_; how <- NA_character_
    if (frame.only) {
      # prokaryotes: frame only, the in-class plausible candidate nearest the detected offset
      if (r$periodic && length(inner) && (grepl("wrong_frame", r$flags) || grepl("implausible", r$flags))) {
        new <- nearest(inner, o); how <- "frame_only_nearest"
      } else {
        new <- o; how <- "kept_no_evidence"
      }
    } else {
      c_tis <- pick(e$tis[[1]], 0L)
      c_tts <- pick(e$tts[[1]], -3L)
      if (!is.na(c_tis) && !is.na(c_tts) && c_tis == c_tts) {
        new <- c_tis; how <- if (r$periodic) "frame_class_tis_tts_peak" else "tis_tts_peak"
      } else if (r$periodic) {
        near <- if (o < lo || o > hi) inner else inner[abs(inner - o) <= 2L]
        if (!is.na(c_tis) && is.na(c_tts)) {
          new <- c_tis; how <- "frame_class_tis_peak"
        } else if (!(grepl("wrong_frame", r$flags) || grepl("implausible", r$flags))) {
          new <- o; how <- "kept_no_evidence"                      # in frame and plausible: nothing to fix
        } else if (!is.na(c_tts) && c_tts %in% near) {
          new <- c_tts; how <- "frame_class_tts_peak"
        } else if (!is.na(sib) && sib %in% near) {
          new <- sib; how <- "sibling_consensus"
        } else if (length(near)) {
          new <- nearest(near, ref); how <- "frame_class_nearest_typical"
        } else {
          new <- o; how <- "unresolved_kept"
        }
      } else {
        new <- o; how <- "kept_no_evidence"
      }
    }
    # Frame guard: never accept a new offset that puts fewer P-sites in frame 0 than the detected one
    fr3 <- c(e$f0, e$f1, e$f2)
    if (new != o && sum(fr3) > 0 &&
        fr3[(new %% 3L) + 1L] / sum(fr3) < fr3[(o %% 3L) + 1L] / sum(fr3) - 0.02) {
      new <- o; how <- paste0("kept_frame_guard_", how)
    }
    if (new == o && !grepl("^unresolved_kept|^kept_", how)) how <- paste0("confirmed_", how)
    log[i, `:=`(final = new, method = how)]
  }
  log[, frame0_final := mapply(function(l, o) {
    e <- evidence[fraction == l]
    if (!nrow(e)) return(NA_real_)
    f <- c(e$f0, e$f1, e$f2); if (sum(f) == 0) NA_real_ else f[(o %% 3L) + 1L] / sum(f)
  }, fraction, final)]
  log[, changed := final != detected]
  out <- copy(shifts)
  out[, offsets_start := log$final[match(fraction, log$fraction)]]
  if (is.integer(shifts$offsets_start)) out[, offsets_start := as.integer(offsets_start)] else
    out[, offsets_start := as.numeric(offsets_start)]
  list(shifts = out, log = log)
}

#' Sibling consensus offsets per read length
#'
#' Most common unflagged offset per read length over the other libraries of a study.
#' @param logs list of shift_check logs (one per library)
#' @param exclude index of the library to leave out
#' @return named integer vector (names = read lengths)
#' @keywords internal
shift_sibling_consensus <- function(logs, exclude) {
  others <- logs[-exclude]
  others <- others[!vapply(others, is.null, logical(1))]
  if (!length(others)) return(NULL)
  d <- rbindlist(others)
  d <- d[flags == ""]
  if (!nrow(d)) return(NULL)
  m <- d[, .N, by = .(fraction, detected)][order(fraction, -N, abs(detected + 12L))][, .SD[1], by = fraction]
  stats::setNames(as.integer(m$detected), m$fraction)
}

#' Is an experiment row mitoribosome profiling (from its fraction)
#'
#' The experiment fraction column joins FRACTION with other varying columns by "_"
#' (e.g. "mito_12h_chx_chloram", "mito__chl"), and curated values can carry a tag
#' ("mito_auto_1"); the first "_" token is compared with known mitoribosome terms.
#' @param df an ORFik experiment
#' @return logical, one per row
#' @keywords internal
shift_is_mito <- function(df) {
  terms <- c("mito", "mitochondrial", "mitochondria", "mitoribosome", "mitoribosomes", "mitoriboseq")
  fr <- if ("fraction" %in% colnames(df)) as.character(df$fraction) else rep("", nrow(df))
  fr[is.na(fr)] <- ""
  tolower(sub("_.*$", "", fr)) %in% terms
}

#' Mitochondrial CDSs (>= 150 nt) of an annotation
#' @param txdb a TxDb
#' @return GRangesList (empty if no mitochondrial chromosome is found)
#' @keywords internal
shift_mito_cds <- function(txdb) {
  cds <- loadRegion(txdb, "cds")
  mt <- intersect(seqlevels(cds), c("MT", "chrM", "M", "Mt", "mitochondrion", "Mito", "chrMT", "mitochondrion_genome"))
  if (!length(mt)) return(cds[0])
  chr <- as.character(seqnames(unlist(range(cds))))
  cds <- cds[chr %in% mt]
  cds <- cds[widthPerGroup(cds, FALSE) >= 150]
  cds[!duplicated(names(cds))]
}

#' P-site offsets for mitoribosome footprints from mitochondrial CDS frames
#'
#' Mitoribosomes translate the (mostly leaderless) mtDNA ORFs, so the nuclear start codon
#' profile used by detectRibosomeShifts measures cytosolic contamination. Offsets are taken
#' per read length from the frame of 5' ends on mitochondrial CDS bodies: the offset in
#' 11..13 nt that puts the dominant frame on codon position 1 (measured mito offsets are -12 to -13).
#' Lengths need >= min_reads mt CDS reads and a dominant frame share >= min_frame_frac. When no
#' length passes, fallback_offset is used for fallback_lengths.
#' @param footprints reads (GAlignments / GRanges / path), score = multiplicity
#' @param mt_cds GRangesList from shift_mito_cds
#' @param lengths integer, read lengths to test
#' @return a list: shifts (data.table fraction, offsets_start), log
#' @keywords internal
shift_mito_offsets <- function(footprints, mt_cds, lengths = 25:40, min_reads = 1000, min_frame_frac = 0.42,
                               fallback_lengths = 28:34, fallback_offset = -12L) {
  ft <- data.table(fraction = integer(), reads = numeric(), best_frame = integer(), frame_frac = numeric())
  if (length(mt_cds) && length(footprints)) {
    reads <- footprints[as.character(seqnames(footprints)) %in% seqlevels(mt_cds)]
    if (length(reads)) {
      w <- mcols(reads)$score
      if (is.null(w)) w <- rep(1, length(reads))
      len <- readWidths(reads)
      keep <- len %in% lengths
      reads <- reads[keep]; w <- w[keep]; len <- len[keep]
      if (length(reads)) {
        five <- resize(granges(reads), 1L, fix = "start")
        ft <- shift_mito_frame_table(five, w, len, mt_cds)
      }
    }
  }
  r <- shift_mito_offsets_from_frames(ft, min_reads, min_frame_frac, fallback_lengths, fallback_offset)
  shifts <- r$shifts; method <- r$method
  log <- merge(data.table(fraction = shifts$fraction, final = shifts$offsets_start, method = method),
               ft, by = "fraction", all.x = TRUE)
  list(shifts = shifts, log = log)
}

#' Frame table of 5' ends on mitochondrial CDS bodies
#' @return data.table(fraction, reads, best_frame, frame_frac)
#' @keywords internal
shift_mito_frame_table <- function(five, w, len, mt_cds) {
  empty <- data.table(fraction = integer(), reads = numeric(), best_frame = integer(), frame_frac = numeric())
  pos <- GenomicFeatures::mapToTranscripts(five, mt_cds)
  if (!length(pos)) return(empty)
  xi <- mcols(pos)$xHits
  cw <- widthPerGroup(mt_cds, TRUE)[as.character(seqnames(pos))]
  dt <- data.table(fraction = len[xi], w = w[xi], p = start(pos), cdsw = cw)
  dt <- dt[p > 30 & p < cdsw - 60]
  if (!nrow(dt)) return(empty)
  fr <- dt[, .(w = sum(w)), by = .(fraction, frame = (p - 1L) %% 3L)]
  fr[, `:=`(reads = sum(w), frac = w / sum(w)), by = fraction]
  best <- fr[order(-frac), .SD[1], by = fraction]
  best[, .(fraction, reads, best_frame = as.integer(frame), frame_frac = frac)][order(fraction)]
}

#' Run the mis-shift check on one library inside detectRibosomeShifts
#'
#' Builds the evidence from the tables detection already computed, adds stop codon
#' profiles only for the lengths that need them (flagged, or whose TIS peak differs from
#' the detected offset), corrects flagged lengths and attaches the log as attribute "shift_check".
#' @param frames data.table(fraction, frame, norm) from shift_cds_frames, default NULL (computed here)
#' @param frame.only logical, see \code{\link{shift_check}}
#' @param ... further arguments to \code{\link{shift_check}} (e.g. min.cds.reads, min.peak.reads)
#' @return offset table (same columns), with attribute shift_check = list(log, evidence)
#' @keywords internal
shift_check_library <- function(offset, tis_dt, tab, footprints, cds, tx,
                                plausible.offsets = shift_plausible_offsets(), verbose = FALSE,
                                consensus = NULL, frames = NULL, frame.only = FALSE, ...) {
  cols <- c("fraction", "offsets_start")
  if (is.null(frames)) frames <- shift_cds_frames(footprints, cds, offset$fraction)
  ev <- shift_evidence(frames, tis_dt, offset$fraction)
  run <- function(ev) shift_check(offset[, cols, with = FALSE], ev, plausible.offsets, consensus = consensus,
                                  frame.only = frame.only, ...)
  first <- run(ev)
  # stop codon profiles only where they can matter: flagged lengths, and lengths whose TIS peak points to
  # another offset that the frame cannot exclude (tis_tts_disagree candidates)
  need <- first$log[flags != "" | (!is.na(tis_offset) & tis_offset != detected & tis_strength >= 5 &
                                     (!periodic | (tis_offset %% 3L) == frame_class))]$fraction
  if (length(need) && !frame.only) {
    ev <- shift_evidence_tts(ev, need, footprints, cds, tx)
    first <- run(ev)
  }
  log <- first$log
  res <- copy(offset)
  res[, offsets_start := first$shifts$offsets_start]
  changed <- log[changed == TRUE]
  if (nrow(changed) > 0) {
    message("P-shift check corrected read lengths: ",
            paste0(changed$fraction, ": ", changed$detected, " -> ", changed$final, " (", changed$flags, "; ",
                   changed$method, ")", collapse = ", "))
  }
  if (verbose) {
    message("P-shift check (per read length):")
    print(log)
  }
  setattr(res, "shift_check", list(log = log, evidence = ev))
  res
}

#' shiftFootprintsByExperiment with the mis-shift check (two passes)
#'
#' Pass 1 detects offsets per library (checked per read length, mitoribosome rows on
#' mitochondrial CDSs), shifts and exports; then lengths that only had a consensus fallback are
#' re-decided with the sibling consensus of the study, and only libraries whose offsets change
#' are shifted and exported again.
#' Libraries in shift.list are used as given. Decisions are written to
#' out.dir/shift_check.csv (rows of re-shifted libraries are replaced).
#' @return list of shift tables, as shiftFootprintsByExperiment
#' @keywords internal
shift_experiment_checked <- function(df, rfpFiles, path, start, stop, top_tx, minFiveUTR, minCDS,
                                     minThreeUTR, firstN, min_reads, min_reads_TIS, accepted.lengths,
                                     output_format, heatmap, tx, shift.list, must.be.periodic, txNames,
                                     strict.fft, verbose, check.shifts, plausible.offsets, mito,
                                     log, BPPARAM, frame.only = FALSE, refine.reference = FALSE) {
  is_mito <- if (mito) shift_is_mito(df) else rep(FALSE, nrow(df))
  names(is_mito) <- rfpFiles
  export_one <- function(rfp, file, tab) {
    tab <- as.data.table(tab); setattr(tab, "shift_check", NULL)
    shifted <- shiftFootprints(rfp, tab)
    pshifts_export(shifted, paste0(path, remove.file_ext(file, basename = TRUE)), df, output_format)
  }
  # Pass 1 (one import per library): detect + check, shift and export
  detected <- bplapply(rfpFiles, function(file, df, shift.list, is_mito, frame.only, refine.reference) {
    message(file)
    rfp <- fimport(file)
    shifts <- shift.list[file][[1]]
    if (is.null(shifts) && is_mito[file]) {
      mt <- shift_mito_cds(loadTxdb(df))
      if (length(mt) > 0) {
        m <- shift_mito_offsets(rfp, mt)
        message("Mito P-shift ", basename(file), ": ", m$log$method[1], ", ",
                paste0(m$shifts$fraction, ":", m$shifts$offsets_start, collapse = " "))
        shifts <- m$shifts
        setattr(shifts, "shift_check", list(log = m$log, evidence = NULL, mito = TRUE))
      } else message("Mito P-shift ", basename(file), ": no mitochondrial CDS in annotation, using cytosolic detection")
    }
    if (is.null(shifts)) {
      shifts <- detectRibosomeShifts(rfp, txdb = loadTxdb(df), start = start, stop = stop, top_tx = top_tx,
                         minFiveUTR = minFiveUTR, minCDS = minCDS, minThreeUTR = minThreeUTR,
                         txNames = txNames, firstN = firstN, min_reads = min_reads,
                         min_reads_TIS = min_reads_TIS, accepted.lengths = accepted.lengths,
                         heatmap = heatmap, tx = tx, must.be.periodic = must.be.periodic,
                         strict.fft = strict.fft, verbose = verbose, check.shifts = check.shifts,
                         plausible.offsets = plausible.offsets, frame.only = frame.only,
                         refine.reference = refine.reference)
    }
    export_one(rfp, file, shifts)
    shifts
  }, df = df, shift.list = shift.list, is_mito = is_mito, frame.only = frame.only,
     refine.reference = refine.reference, BPPARAM = BPPARAM)
  names(detected) <- rfpFiles
  checks <- lapply(detected, function(x) attr(x, "shift_check"))
  # Sibling consensus: lengths that fell back to a consensus inside their library are re-decided with the
  # most common unflagged offset of that length in the other (non-mito) libraries of the study; only
  # libraries whose offsets change this way are shifted again.
  logs <- lapply(seq_along(checks), function(i)
    if (is.null(checks[[i]]) || isTRUE(checks[[i]]$mito)) NULL else checks[[i]]$log)
  fallback <- c("frame_class_nearest_typical", "unresolved_kept")
  redo <- integer()
  for (i in seq_along(logs)) {
    lg <- logs[[i]]
    if (is.null(lg) || !any(sub("^confirmed_", "", lg$method) %in% fallback)) next
    cons <- shift_sibling_consensus(logs, i)
    if (is.null(cons)) next
    ch <- shift_check(lg[, .(fraction, offsets_start = detected)], checks[[i]]$evidence, plausible.offsets,
                      consensus = cons, frame.only = frame.only)
    upd <- ch$log$fraction[sub("^confirmed_", "", ch$log$method) == "sibling_consensus" &
                             !(sub("^confirmed_", "", lg$method) %in% c("tis_peak", "tts_peak", "frame_class_tis_peak",
                                                                        "frame_class_tts_peak", "tis_tts_peak",
                                                                        "frame_class_tis_tts_peak", "detected"))]
    rf <- attr(detected[[i]], "shift_refine")
    if (!is.null(rf)) upd <- setdiff(upd, rf[rf$decision == "changed"]$fraction) # reference refinement wins
    if (!length(upd)) next
    new <- ch$log$final[match(upd, ch$log$fraction)]
    old <- lg$final[match(upd, lg$fraction)]
    lg[match(upd, fraction), c("final", "method", "frame0_final", "changed") :=
         ch$log[match(upd, fraction), .(final, method, frame0_final, changed)]]
    checks[[i]]$log <- lg
    if (all(new == old)) next
    tab <- detected[[i]]
    tab$offsets_start[match(upd, tab$fraction)] <- new
    detected[[i]] <- tab
    redo <- c(redo, i)
    message("P-shift check, sibling consensus for ", basename(rfpFiles[i]), ": ",
            paste0(upd, ":", new, collapse = " "))
  }
  refines <- lapply(detected, function(x) attr(x, "shift_refine"))
  detected <- lapply(detected, function(x) {
    x <- as.data.table(x); setattr(x, "shift_check", NULL); setattr(x, "shift_refine", NULL); x })
  if (length(redo)) {
    bplapply(rfpFiles[redo], function(file, detected) {
      export_one(fimport(file), file, detected[[file]])
      invisible(NULL)
    }, detected = detected, BPPARAM = BPPARAM)
  }
  shifts <- unname(detected)
  if (log) {
    rows <- lapply(seq_along(checks), function(i) {
      if (is.null(checks[[i]]) || is.null(checks[[i]]$log)) return(NULL)
      x <- copy(checks[[i]]$log)
      x[, file := basename(rfpFiles[i])]
      x
    })
    rows <- rbindlist(rows, fill = TRUE)
    if (nrow(rows) > 0) {
      data.table::setcolorder(rows, "file")
      f <- file.path(path, "shift_check.csv")
      if (file.exists(f)) {
        old <- tryCatch(fread(f), error = function(e) NULL)
        if (!is.null(old) && "file" %in% colnames(old))
          rows <- rbindlist(list(old[!(file %in% rows$file)], rows), fill = TRUE)
      }
      fwrite(rows, f)
    }
    rrows <- rbindlist(lapply(seq_along(refines), function(i)
      if (is.null(refines[[i]])) NULL else copy(refines[[i]])[, file := basename(rfpFiles[i])]), fill = TRUE)
    if (nrow(rrows) > 0) {
      data.table::setcolorder(rrows, "file")
      f <- file.path(path, "shift_refine.csv")
      if (file.exists(f)) {
        old <- tryCatch(fread(f), error = function(e) NULL)
        if (!is.null(old) && "file" %in% colnames(old))
          rrows <- rbindlist(list(old[!(file %in% rrows$file)], rrows), fill = TRUE)
      }
      fwrite(rrows, f)
    }
  }
  shifts
}

#' Mito offsets from a frame table (offset in 11..13 putting the dominant frame on codon position 1)
#' @param ft data.table(fraction, reads, best_frame, frame_frac); best_frame = (p - 1) \%\% 3 of
#' 1-based CDS positions p of 5' ends
#' @return list(shifts, method)
#' @keywords internal
shift_mito_offsets_from_frames <- function(ft, min_reads = 1000, min_frame_frac = 0.42,
                                           fallback_lengths = 28:34, fallback_offset = -12L) {
  ok <- ft[reads >= min_reads & frame_frac >= min_frame_frac]
  if (nrow(ok)) {
    off <- vapply(ok$best_frame, function(f) (11:13)[((f + 11:13) %% 3L) == 0L], integer(1))
    return(list(shifts = data.table(fraction = as.integer(ok$fraction), offsets_start = -as.integer(off)),
                method = "mito_frame"))
  }
  list(shifts = data.table(fraction = as.integer(fallback_lengths),
                           offsets_start = rep(as.integer(fallback_offset), length(fallback_lengths))),
       method = "mito_fallback")
}

#' Transcript normalised 5' end meta profile per read length (fast path of windowPerReadLength)
#'
#' Same result as \code{windowPerReadLength(grl, tx, reads, pShifted = FALSE, upstream = 0,
#' downstream = width - 1, zeroPosition = 0, scoring = "transcriptNormalized", acceptedLengths = lengths,
#' drop.zero.dt = TRUE, append.zeroes = TRUE)} for windows of equal width: only reads inside a window are
#' mapped, once for all lengths, instead of one coverage pass over all windows per read length.
#' @param windows GRangesList of windows, all of width \code{width}
#' @param reads GRanges of one based 5' ends with size and score columns
#' @param lengths integer, read lengths (output in sorted order, only lengths present in reads)
#' @return data.table(position, score, fraction), positions 0..width-1 per length
#' @keywords internal
shift_window_tn <- function(windows, reads, lengths, width) {
  lengths <- sort(unique(as.integer(lengths)))
  lengths <- lengths[lengths %in% reads$size]
  x <- reads[reads$size %in% lengths]
  x <- x[x %over% windows]
  hits <- data.table(genes = integer(), position = integer(), fraction = integer(), count = numeric())
  if (length(x) > 0) {
    m <- GenomicFeatures::mapToTranscripts(granges(x), windows, ignore.strand = FALSE)
    if (length(m) > 0) {
      xi <- mcols(m)$xHits
      hits <- data.table(genes = mcols(m)$transcriptsHits, position = start(m) - 1L,
                         fraction = x$size[xi], count = x$score[xi])
      hits <- hits[, .(count = sum(count)), by = .(fraction, genes, position)]
    }
  }
  hits[, gene_sum := sum(count), by = .(fraction, genes)]
  sc <- hits[, .(score = sum(count / gene_sum)), by = .(fraction, position)]
  grid <- data.table(position = rep(seq.int(0L, width - 1L), length(lengths)),
                     fraction = rep(lengths, each = width))
  out <- merge(grid, sc, by = c("fraction", "position"), all.x = TRUE, sort = TRUE)
  out[is.na(score), score := 0]
  out[, .(position, score, fraction)]
}

#' One P-site register per study x read length from the stop codon (draft, not used by the pipeline yet)
#'
#' The frame check of \code{\link{shift_check}} fixes the offset modulo 3 (the residue class of the CDS frame),
#' but not the codon: offsets 3 nt apart (e.g. -14 and -11) have identical frame shares. The register within the
#' class is chosen here from the stop codon: terminating ribosomes have the last sense codon in the P-site
#' (stop codon in the A-site), so the 5' ends of a length with offset o pile up at stop position o - 3. Per read length:
#' \enumerate{
#'  \item frame: the study residue class is the top class of the pooled (equal weight) CDS frame shares; it must beat the
#'   second class by \code{min.frame.ratio.study} and be the top class in at least \code{min.periodic} of the libraries
#'   with the length (reproducible; weakly periodic libraries count), else hold;
#'  \item candidates: plausible offsets in that class;
#'  \item stop register: per library, the share of 5' ends at each candidate's last-sense bin (o - 3), pooled over
#'   libraries with equal weight; the best candidate must beat the runner-up by \code{min.ratio}, be a local peak
#'   (\code{min.peak} times the median of the pooled stop profile) and be the best candidate in at least
#'   \code{min.support} of the libraries (reproducible across independently prepared libraries), else hold
#'   (weak contrast: "hold_weak_stop_contrast"; not reproducible: "hold_stop_not_reproducible");
#'  \item start check: the pooled start codon bin (5' end at o) must not favour another candidate by
#'   \code{min.ratio} (anchors disagree: hold for adjudication).
#' }
#' Ties: a library supports a class or candidate only when it is its unique maximum (ties give no support), and
#' the start check only reports agreement when the start bin of the chosen register is the unique maximum (flat start
#' evidence gives method "stop_register", not "stop_register_start_agrees").
#' Held lengths keep each library's current offset.
#'
#' Cytosolic ribosomes only: the rule assumes cytosolic footprints, cytosolic start/stop codon anchors and the
#' cytosolic plausible offsets. Mitoribosome libraries (FRACTION mito) are not supported and are not detected here:
#' filter them out before calling (their offsets come from \code{shift_mito_offsets} on mitochondrial CDSs).
#' @param libs named list (one element per library of one study and mapper branch) of
#'   list(detected = data.table(fraction, offsets_start), evidence = data.table from \code{\link{shift_evidence}} with the
#'   tts column filled for every length, see \code{\link{shift_evidence_tts}})
#' @inheritParams shift_check
#' @param min.ratio numeric, default 1.25
#' @param min.peak numeric, default 3
#' @param min.support numeric, default 0.5
#' @param min.periodic numeric, default 0.5
#' @param min.frame.ratio.study numeric, default 1.1, pooled top / second frame share
#' @param min.cds.reads numeric, default 200, libraries with fewer CDS body 5' ends do not vote on the frame
#' @return data.table(fraction, n_libs, frame_class, register, method, stop_best, stop_ratio, lib_support, start_best, start_ratio)
#'   with register NA for held lengths; zero rows (same columns) when no library has evidence
#' @keywords internal
shift_study_register <- function(libs, plausible.offsets = shift_plausible_offsets(), min.ratio = 1.25,
                                 min.peak = 3, min.support = 0.5, min.periodic = 0.5,
                                 min.frame.ratio.study = 1.1, min.cds.reads = 200) {
  lo <- min(plausible.offsets); hi <- max(plausible.offsets)
  empty <- data.table(fraction = integer(), n_libs = integer(), frame_class = integer(), register = integer(),
                      method = character(), stop_best = integer(), stop_ratio = numeric(), lib_support = numeric(),
                      start_best = integer(), start_ratio = numeric())
  # index of the unique maximum (> 0), NA on ties or all zero: tied libraries give no support
  uniq_max <- function(s) { m <- max(s); w <- which(s == m); if (m > 0 && length(w) == 1L) w else NA_integer_ }
  lengths <- sort(unique(unlist(lapply(libs, function(x) x$evidence$fraction))))
  if (!length(lengths)) return(empty)
  res <- rbindlist(lapply(lengths, function(l) {
    ev <- rbindlist(lapply(libs, function(x) x$evidence[fraction == l]), fill = TRUE)
    out <- data.table(fraction = l, n_libs = nrow(ev), frame_class = NA_integer_, register = NA_integer_,
                      method = NA_character_, stop_best = NA_integer_, stop_ratio = NA_real_, lib_support = NA_real_,
                      start_best = NA_integer_, start_ratio = NA_real_)
    # frame class of the study: pooled (equal weight) CDS frame shares of the libraries with enough CDS reads; it must
    # dominate the pooled profile (min.frame.ratio.study) and be the top class in at least min.periodic of the libraries.
    # Weakly periodic libraries (max frame share < min.frame) count: the class must be reproducible, not strong.
    use <- which(ev$cds_reads >= min.cds.reads & (ev$f0 + ev$f1 + ev$f2) > 0)
    if (!length(use)) return(out[, method := "hold_no_periodic_library"])
    shares <- t(vapply(use, function(i) { f <- c(ev$f0[i], ev$f1[i], ev$f2[i]); f / sum(f) }, numeric(3)))
    if (length(use) == 1) shares <- matrix(shares, nrow = 1)
    pooled_f <- colMeans(shares); sf <- sort(pooled_f, decreasing = TRUE)
    if (sf[1] / max(sf[2], 1e-9) < min.frame.ratio.study) return(out[, method := "hold_no_periodic_library"])
    k <- which.max(pooled_f) - 1L
    out[, frame_class := k]
    if (sum(apply(shares, 1, uniq_max) - 1L == k, na.rm = TRUE) / nrow(ev) < min.periodic)
      return(out[, method := "hold_frame_not_supported"])
    cand <- (lo:hi)[((lo:hi) %% 3L) == k]
    if (!length(cand)) return(out[, method := "hold_no_candidate"])
    has_tts <- vapply(ev$tts, length, integer(1)) == 33L
    if (!any(has_tts)) return(out[, method := "hold_no_stop_profile"])
    # per library shares at each candidate's last-sense bin (5' end at o - 3; tts positions -30..2 -> index + 31)
    stop_share <- t(vapply(which(has_tts), function(i) {
      v <- ev$tts[[i]]; tot <- sum(v); if (tot <= 0) return(rep(0, length(cand)))
      idx <- cand - 3L + 31L; s <- rep(0, length(cand)); ok <- idx >= 1 & idx <= 33; s[ok] <- v[idx[ok]] / tot; s
    }, numeric(length(cand))))
    if (length(cand) == 1) stop_share <- matrix(stop_share, ncol = 1)
    pooled <- colSums(stop_share)
    o <- order(-pooled); best <- cand[o[1]]
    ratio <- if (length(cand) > 1) pooled[o[1]] / max(pooled[o[2]], 1e-12) else Inf
    prof <- Reduce(`+`, lapply(ev$tts[has_tts], function(v) if (sum(v) > 0) v / sum(v) else v))
    localized <- pooled[o[1]] >= min.peak * max(stats::median(prof), 1e-12)
    support <- mean(apply(stop_share, 1, function(s) isTRUE(cand[uniq_max(s)] == best)))
    out[, `:=`(stop_best = best, stop_ratio = round(ratio, 3), lib_support = round(support, 3))]
    # start check: 5' end at o (tis positions -30..29 -> index + 31)
    start_pooled <- Reduce(`+`, lapply(ev$tis, function(v) {
      tot <- sum(v); s <- rep(0, length(cand)); if (tot > 0) s <- v[cand + 31L] / tot; s }))
    sb <- if (is.null(start_pooled)) NA_integer_ else cand[uniq_max(start_pooled)]
    sr <- if (is.na(sb)) NA_real_ else if (sb != best)
      start_pooled[cand == sb] / max(start_pooled[cand == best], 1e-12) else 1
    out[, `:=`(start_best = sb, start_ratio = round(sr, 3))]
    if (ratio < min.ratio || !localized) return(out[, method := "hold_weak_stop_contrast"])
    if (support < min.support) return(out[, method := "hold_stop_not_reproducible"])
    if (!is.na(sb) && sb != best && sr >= min.ratio) return(out[, method := "hold_anchors_disagree"])
    out[, `:=`(register = best, method = if (isTRUE(sb == best)) "stop_register_start_agrees" else "stop_register")]
  }), fill = TRUE)
  rbindlist(list(empty, res), fill = TRUE)
}

#' Apply a study register to the libraries' offset tables (draft)
#'
#' Lengths with a register get it in every library that has the length; held lengths keep each library's offset.
#' A library whose current offset is NA for a length with a register gets the register (recorded as a change with
#' old = NA). Cytosolic libraries only, as \code{\link{shift_study_register}}.
#' @param libs as in \code{\link{shift_study_register}}
#' @param register output of \code{\link{shift_study_register}}
#' @return list(shifts = named list of data.table(fraction, offsets_start), changes = data.table(library, fraction,
#'   old, new, method)), changes has zero rows (same columns) when nothing changes
#' @keywords internal
shift_register_apply <- function(libs, register) {
  reg <- register[!is.na(register)]
  changes <- list()
  shifts <- lapply(names(libs), function(n) {
    d <- copy(as.data.table(libs[[n]]$detected))
    i <- match(reg$fraction, d$fraction); ok <- !is.na(i)
    if (any(ok)) {
      old <- d$offsets_start[i[ok]]
      d[i[ok], offsets_start := as.integer(reg$register[ok])]
      ch <- is.na(old) | old != reg$register[ok]
      if (any(ch)) changes[[n]] <<- data.table(library = n, fraction = reg$fraction[ok][ch], old = old[ch],
                                              new = as.integer(reg$register[ok][ch]), method = reg$method[ok][ch])
    }
    d
  })
  names(shifts) <- names(libs)
  empty <- data.table(library = character(), fraction = integer(), old = integer(), new = integer(),
                      method = character())
  list(shifts = shifts, changes = rbindlist(c(list(empty), changes), fill = TRUE))
}
