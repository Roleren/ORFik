# Map score-weighted 5' ends to spliced CDS coordinates in one pass. Each end
# must map to exactly one selected locus on its strand to count as evidence.
shift_register_evidence <- function(ends, windows, cds_width, upstream = 20L) {
  exons <- unlist(windows, use.names = FALSE)
  locus_of_exon <- rep.int(seq_along(windows), lengths(windows))
  exon_width <- as.numeric(width(exons))
  bases_before <- cumsum(exon_width) - exon_width
  first_exon <- cumsum(c(1L, head(lengths(windows), -1L)))
  exon_offset <- bases_before - rep.int(bases_before[first_exon], lengths(windows))
  minus <- as.character(strand(exons)) == "-"
  index <- GNCList(exons)

  # Bound overlap and aggregation work space for large libraries.
  chunks <- lapply(seq.int(1L, length(ends), by = 250000L), function(first) {
    x <- ends[first:min(first + 249999L, length(ends))]
    hits <- findOverlaps(x, index, ignore.strand = FALSE)
    query <- queryHits(hits)
    keep <- !(duplicated(query) | duplicated(query, fromLast = TRUE))
    exon <- subjectHits(hits)[keep]
    query <- query[keep]
    locus <- locus_of_exon[exon]
    coord <- start(x)[query]
    p <- exon_offset[exon] + ifelse(minus[exon], end(exons)[exon] - coord,
                                  coord - start(exons)[exon]) - upstream
    d <- data.table(fraction = x$size[query], locus = locus, p = p, w = x$score[query],
                    stop_pos = p - (cds_width[locus] - 3L))
    list(
      body = d[p >= 18L & p < cds_width[locus] - 30L, .(w = sum(w)),
               by = .(fraction, locus, frame = p %% 3L)],
      tis = d[p <= 30L, .(w = sum(w)), by = .(fraction, locus, position = p)],
      tts = d[stop_pos >= -23L & stop_pos <= -6L, .(w = sum(w)),
              by = .(fraction, locus, position = stop_pos)]
    )
  })
  evidence <- lapply(c("body", "tis", "tts"), function(region) {
    counts <- rbindlist(lapply(chunks, `[[`, region))
    setkey(counts, fraction)
    counts
  })
  stats::setNames(evidence, c("body", "tis", "tts"))
}

# Anchor offsets share a scale. A TTS candidate at o - 3 (relative to the
# first stop base) can also account for a peak one nucleotide downstream.
shift_register_peak <- function(d, positions, candidates, phase, stop_shift = 0L,
                                stop_tolerance = 0L) {
  profile <- numeric(length(positions))
  counts <- d[, .(w = sum(w)), by = position]
  profile[match(counts$position, positions)] <- counts$w
  at <- match(candidates - stop_shift, positions)
  alternative <- at + stop_tolerance
  best_bin <- ifelse(profile[at] >= profile[alternative], at, alternative)
  same <- candidates %% 3L == phase
  winner <- which(same)[which.max(profile[best_bin[same]])]
  i <- best_bin[winner]
  peak <- profile[i]
  locus_counts <- d[position == positions[i], .(w = sum(w)), by = locus]$w
  background <- mean(profile[i + c(-2L, -1L, 1L, 2L)])
  runner_up <- max(c(1, profile[best_bin[same & seq_along(at) != winner]]))
  ratios <- c(loci = length(locus_counts) / 3,
              locus_balance = if (peak > 0) 0.5 * peak / max(locus_counts) else 0,
              contrast = peak / (2.5 * max(1, background)),
              margin = peak / (1.25 * runner_up))
  if (stop_shift == 0L) {
    ramp <- stats::median(profile[positions >= 15L & positions %% 3L == phase])
    ratios <- c(ratios, ramp = peak / max(1, ramp))
  }
  other_bins <- setdiff(c(at[!same], alternative[!same]), c(at[winner], alternative[winner]))
  other_phase <- max(c(0, profile[other_bins]))
  list(offset = candidates[winner], reads = peak, loci = length(locus_counts), ratios = ratios,
       phase_conflict = other_phase > 0 && other_phase >= peak)
}

shift_register_metrics <- function(len, total, min_reads, evidence, stop_tolerance) {
  result <- data.table(fraction = len, confidence = 0, status = "undecidable", reason = "",
                       total_reads = total, cds_reads = 0, frame = NA_integer_, frame_share = NA_real_,
                       tis_offset = NA_integer_, tts_offset = NA_integer_, tis_reads = NA_real_,
                       tts_reads = NA_real_, tis_loci = NA_integer_, tts_loci = NA_integer_)
  candidates <- (-18L):(-6L)
  candidates <- candidates[-candidates <= len - 6L]
  if (!length(candidates)) {
    result$reason <- "no_plausible_offset"
    return(list(result = result))
  }
  if (is.null(evidence)) {
    result$reason <- "no_annotated_loci"
    return(list(result = result))
  }
  body <- evidence$body[list(len), nomatch = 0L][, .(w = sum(w)), by = .(locus, frame)]
  fr <- body[, .(w = sum(w)), by = frame]
  frame_mass <- numeric(3L)
  frame_mass[fr$frame + 1L] <- fr$w
  depth <- sum(frame_mass)
  result$cds_reads <- depth
  if (depth == 0 || sum(frame_mass == max(frame_mass)) != 1L) {
    result$reason <- if (depth == 0) "no_cds_body_reads" else "ambiguous_cds_frame"
    return(list(result = result))
  }

  phase <- which.max(frame_mass) - 1L
  frame_share <- frame_mass[phase + 1L] / depth
  result$frame <- phase
  result$frame_share <- frame_share
  if (!any(candidates %% 3L == phase)) {
    result$reason <- "no_frame_consistent_offset"
    return(list(result = result))
  }
  votes <- body[, .(supported = sum(w == max(w)) == 1L && frame[which.max(w)] == phase), by = locus]
  ratios <- c(library_depth = total / max(1, min_reads), cds_depth = depth / 200,
              cds_frame_share = frame_share / 0.55,
              cds_frame_margin = max(frame_mass) / (1.5 * max(1, frame_mass[-(phase + 1L)])),
              cds_frame_loci = sum(votes$supported) / 3,
              cds_locus_share = mean(votes$supported) / 0.5)

  tis <- shift_register_peak(evidence$tis[list(len), nomatch = 0L], -20L:30L, candidates, phase)
  tts <- shift_register_peak(evidence$tts[list(len), nomatch = 0L], -23L:-6L, candidates,
                             phase, stop_shift = 3L, stop_tolerance = stop_tolerance)
  result$tis_offset <- tis$offset
  result$tts_offset <- tts$offset
  result$tis_reads <- tis$reads
  result$tts_reads <- tts$reads
  result$tis_loci <- tis$loci
  result$tts_loci <- tts$loci
  ratios <- c(ratios, stats::setNames(tis$ratios, paste0("tis_", names(tis$ratios))),
              stats::setNames(tts$ratios, paste0("tts_", names(tts$ratios))))
  conflicts <- c(if (tis$phase_conflict) "tis_frame_conflict",
                 if (tts$phase_conflict) "tts_frame_conflict",
                 if (tis$offset != tts$offset) "tis_tts_disagree")
  list(result = result, ratios = ratios, conflicts = conflicts)
}

shift_register_decide <- function(metrics, peak_reads, ramp_ratio, cutoff, pool_radius) {
  # A confidence cutoff below one must still give an unambiguous peak.
  passes_margin <- function(ratios) {
    all(ratios[c("tis_margin", "tts_margin")] > 1 / 1.25)
  }
  if (pool_radius > 0L) {
    combined <- rbindlist(lapply(metrics, `[[`, "result"))
    supported <- vapply(metrics, function(x) {
      length(x$ratios) && !length(x$conflicts) && passes_margin(x$ratios) &&
        x$ratios[["library_depth"]] >= max(1, cutoff) &&
        min(x$ratios[!names(x$ratios) %in% c("tis_ramp", "library_depth")]) >= cutoff &&
        x$ratios[["tis_ramp"]] / ramp_ratio >= cutoff
    }, logical(1))
  }

  rbindlist(lapply(seq_along(metrics), function(i) {
    x <- metrics[[i]]
    result <- copy(x$result)
    if (!length(x$ratios)) return(result)
    peaks <- c(tis_reads = result$tis_reads, tts_reads = result$tts_reads)
    # Borrow only depth from neighbors with the same independently supported
    # register. The focal peaks must each have at least five reads.
    if (pool_radius > 0L && supported[i] && min(peaks) >= 5 && min(peaks) < peak_reads * cutoff) {
      distance <- abs(combined$fraction - result$fraction)
      neighbors <- supported & distance > 0L & distance <= pool_radius &
        combined$tis_offset %in% result$tis_offset
      peaks <- peaks + c(sum(combined$tis_reads[neighbors]), sum(combined$tts_reads[neighbors]))
    }
    ratios <- x$ratios
    ratios[["tis_ramp"]] <- ratios[["tis_ramp"]] / ramp_ratio
    ratios <- c(ratios, peaks / peak_reads)
    result$confidence <- min(ratios)
    limits <- rep(cutoff, length(ratios))
    limits[names(ratios) == "library_depth"] <- max(1, cutoff)
    reasons <- c(names(ratios)[ratios < limits], x$conflicts)
    if (!passes_margin(ratios)) reasons <- c(reasons, "ambiguous_anchor")
    result$reason <- paste(reasons, collapse = ",")
    if (!length(reasons)) result$status <- "accepted"
    result
  }))
}

collect_shift_register_evidence <- function(footprints, txdb, txNames, tx, accepted.lengths) {
  cds <- loadRegion(txdb, part = "cds", names.keep = txNames)
  footprints <- fimport(footprints, cds)
  ends <- convertToOneBasedRanges(footprints, addSizeColumn = TRUE, along.reference = TRUE)
  rm(footprints)
  if (is.null(ends$score)) ends$score <- rep(1, length(ends))
  ends <- ends[ends$size %in% accepted.lengths & is.finite(ends$score) & ends$score > 0 &
                 as.character(strand(ends)) %in% c("+", "-")]
  depth <- data.table(fraction = as.integer(ends$size), w = as.numeric(ends$score))[
    , .(w = sum(w)), by = fraction]
  setorder(depth, fraction)

  evidence <- NULL
  if (length(ends) && length(cds)) {
    if (is.null(tx)) tx <- loadRegion(txdb, part = "tx")
    cds <- cds[names(cds) %in% names(tx) & !duplicated(names(cds))]
    cds_width <- widthPerGroup(cds, FALSE)
    keep <- cds_width > 48L & cds_width %% 3L == 0L
    cds <- cds[keep]
    cds_width <- cds_width[keep]
    if (length(cds)) {
      windows <- startRegion(cds, tx[names(cds)], TRUE, upstream = 20L, downstream = cds_width - 1L)
      complete <- widthPerGroup(windows, FALSE) == cds_width + 20L
      if (any(complete)) evidence <- shift_register_evidence(ends, windows[complete], cds_width[complete])
    }
  }

  list(depth = depth, counts = evidence)
}

detect_shift_register <- function(footprints, txdb, txNames, tx, min_reads, accepted.lengths, verbose) {
  evidence <- collect_shift_register_evidence(footprints, txdb, txNames, tx, accepted.lengths)
  depth <- evidence$depth
  diagnostics <- if (nrow(depth)) {
    metrics <- Map(shift_register_metrics, depth$fraction, depth$w,
                   MoreArgs = list(min_reads = min_reads, evidence = evidence$counts, stop_tolerance = 1L))
    shift_register_decide(metrics, peak_reads = 5, ramp_ratio = 1.25, cutoff = 0.65, pool_radius = 0L)
  } else shift_register_metrics(0L, 0, min_reads, NULL, 0L)$result[0L]
  shifts <- diagnostics[status == "accepted", .(fraction, offsets_start = tis_offset)]
  setattr(shifts, "shift_register", diagnostics)
  if (verbose) print(diagnostics)
  shifts
}
