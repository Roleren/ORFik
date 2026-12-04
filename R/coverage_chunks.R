# Internal helpers for coverage of CIGAR expansions beyond short-vector limits.

.coverage_cigar_ranges <- function(x) {
  # Same parser/default deletion handling as GenomicAlignments::rglist().
  GenomicAlignments::extractAlignmentRangesOnReference(cigar(x), start(x))
}

.coverage_alignment_irl <- function(x, weight, ignore.strand,
                                    rows.per.chunk = getOption("ORFik.coverage.rows.per.chunk", 5e7)) {
  # CIGARs are expanded per chromosome in row chunks: GenomicAlignments
  # stores all expanded ranges of one call in a single int-indexed buffer, so
  # expanding > 2^31-1 ranges at once fails ("_IntAE_insert_at(): ... invalid
  # buffer position"), e.g. merged RNA masters at the 2^31-2 row cap.
  # Chunk coverages are summed (numeric Rle, exact for integer weights < 2^53).
  rows.per.chunk <- max(1, floor(rows.per.chunk))
  si <- seqinfo(x)
  # Coverage below has explicit chromosome widths. Summing Seqinfo lengths
  # is O(number of chromosomes), independent of reads and coverage runs.
  compress_list <- sum(as.double(seqlengths(si))) <= .Machine$integer.max
  scalar_w <- length(weight) == 1L
  # Row indices per chromosome from the seqnames runs (no per-row character
  # vector: reads are usually sorted by chromosome, so there are few runs).
  sn <- seqnames(x)
  run_rng <- IRanges(start = start(sn), width = runLength(sn))
  run_chr <- as.character(runValue(sn))
  rm(sn)
  add <- function(a, b) if (is.null(a)) b else a + b
  one_chr <- function(ch) {
    width <- seqlengths(si)[[ch]]
    rr <- run_rng[run_chr == ch]
    i_all <- sequence(width(rr), from = start(rr))
    empty <- coverage(IRanges(), width = width,
                      weight = if (scalar_w) as.numeric(weight) else numeric())
    f <- r <- NULL
    starts <- seq.int(1, max(1, length(i_all)), by = rows.per.chunk)
    if (length(i_all)) for (from in starts) {
      i <- i_all[seq.int(from, min(length(i_all), from + rows.per.chunk - 1))]
      xi <- x[i]
      irl <- .coverage_cigar_ranges(xi)
      counts <- lengths(irl, use.names = FALSE)
      rg <- unlist(irl, use.names = FALSE)
      rm(irl)
      w <- if (scalar_w) as.numeric(weight) else rep(as.numeric(weight[i]), counts)
      cov_part <- function(keep) {
        if (is.null(keep)) return(coverage(rg, width = width, weight = w))
        k <- rep(keep, counts)
        coverage(rg[k], width = width, weight = if (scalar_w) w else w[k])
      }
      if (ignore.strand) {
        f <- add(f, cov_part(NULL))
      } else {
        s <- as.integer(S4Vectors::decode(strand(xi))) # levels "+", "-", "*"
        f <- add(f, cov_part(s != 2L))
        r <- add(r, cov_part(s != 1L))
      }
      rm(xi, rg, w)
    }
    list(f = if (is.null(f)) empty else f, r = if (is.null(r)) empty else r)
  }
  res <- lapply(seqlevels(si), one_chr)
  to_list <- function(which) {
    ans <- lapply(res, `[[`, which)
    names(ans) <- seqlevels(si)
    # Above INT_MAX, each chromosome still remains run-length encoded.
    ans <- RleList(ans, compress = compress_list)
    seqinfo(ans) <- si
    ans
  }
  if (ignore.strand) covRle(to_list("f")) else covRle(to_list("f"), to_list("r"))
}

.coverage_alignment_weight <- function(x, weight) {
  if (is.character(weight) && length(weight) == 1L && !is.na(weight)) {
    if (weight == "AUTO") weight <- if ("score" %in% colnames(mcols(x))) "score" else 1L
    if (is.character(weight)) {
      if (!(weight %in% colnames(mcols(x))))
        stop("ORFik coverage: weight column not found: ", weight, call. = FALSE)
      weight <- mcols(x)[[weight]]
    }
  }
  if (!(is.integer(weight) || is.double(weight)) || is.object(weight) ||
      !is.null(dim(weight)) || !(length(weight) %in% c(1L, length(x))))
    stop("ORFik coverage: alignment weights must be numeric, with length 1 or one per alignment/pair.",
         call. = FALSE)
  weight
}

.coverage_size_error <- function(e) {
  grepl(paste(c("long vectors? (are )?not supported", "negative length vectors",
                "cannot allocate (vector|memory)",
                "subsetting a Vector derivative of length 2\\^31",
                "cumulated length of its list elements",
                "too many (ranges|elements)",
                "maximum.*buffer.*size", "buffer.*size.*maximum",
                "invalid buffer position", "_IntAE_insert_at"), collapse = "|"),
        gsub("[[:space:]]+", " ", conditionMessage(e)), ignore.case = TRUE)
}

.coverage_try <- function(fun) {
  tryCatch(fun(), error = function(e) {
    if (.coverage_size_error(e)) return(e)
    stop(e)
  })
}

.coverage_alignment_chunks <- function(x, weight, ignore.strand, chunk.size) {
  n <- length(x)
  if (!n) return(.covRleFromGR_once(x, weight, ignore.strand))
  from <- 1
  answer <- NULL
  while (from <= n) {
    to <- min(n, from + chunk.size - 1)
    # Keep failed chunk allocations out of this frame: the error handler runs
    # after unwinding .covRleFromGR_once, so a retry need not retain its ranges.
    part <- .coverage_try(function() {
      i <- seq.int(from, to)
      w <- if (length(weight) == 1L) weight else weight[i]
      .covRleFromGR_once(x[i], as.numeric(w), ignore.strand)
    })
    if (inherits(part, "error")) {
      if (to == from)
        stop("ORFik coverage: cannot expand even one alignment/pair at index ",
             from, "; chunking cannot resolve this limit. ",
             conditionMessage(part), call. = FALSE)
      chunk.size <- max(1, floor((to - from + 1) / 2))
      message("ORFik coverage: reducing chunk size to ", chunk.size,
              " alignments/pairs after size-limit error: ", conditionMessage(part))
      rm(part)
      gc(FALSE)
      next
    }
    if (is.null(answer)) answer <- part else {
      # Numeric weights make both operands numeric Rles: adding large counts
      # must not silently overflow at 2^31-1. Retain the original Seqinfo.
      answer@forward <- answer@forward + part@forward
      if (!ignore.strand) answer@reverse <- answer@reverse + part@reverse
    }
    message("ORFik coverage: completed alignments/pairs ", from, "-", to, " of ", n, ".")
    rm(part)
    from <- to + 1
  }
  seqinfo(answer@forward) <- seqinfo(x)
  if (!ignore.strand) seqinfo(answer@reverse) <- seqinfo(x)
  answer
}
