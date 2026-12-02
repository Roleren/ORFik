# Read counts of regions from aligned reads (RNA-seq count tables), one C++ sweep per library.

#' Count tables of aligned reads: counts of several region sets in one pass
#'
#' Same vectors as \code{countOverlapsW(region, reads, weight)} for every region (identical
#' values, type and names), for single-end aligned reads (\code{GAlignments}, e.g. an imported
#' RNA-seq OFST): a read counts once per transcript when one of its reference blocks (CIGAR M, =,
#' X, D; N splits blocks) overlaps an exon of that transcript, strand aware ("*" matches both
#' strands; libraries whose \code{rna_strand} attribute is "unstranded" ignore strand, as
#' countOverlapsW). With weights (e.g. "score" of collapsed reads) a read adds its weight.\cr
#' All region sets share one exon index, so a library is swept once for e.g. the four count table
#' regions. Elements where the fast path does not apply (paired-end alignments, fractional
#' weights, zero-width exons, unusual CIGARs, integer sums above the integer range) are computed
#' with countOverlapsW. \code{options(ORFik.fast_range_counts = FALSE)} switches it off.
#' @param regions a GRangesList / GRanges, or a (named) list of them
#' @param reads a GAlignments (other classes go to countOverlapsW)
#' @param weight NULL, a column name of mcols(reads) or a numeric vector (as countOverlapsW)
#' @param ignore.strand logical, default: TRUE for "unstranded" RNA libraries, else FALSE
#' @return a list of count vectors (one per region set, named as regions); a vector when regions
#'  was a single GRangesList / GRanges
#' @keywords internal
#' @noRd
.ofst_regions_counts <- function(regions, reads, weight = NULL,
                                 ignore.strand = identical(attr(reads, "rna_strand"), "unstranded")) {
  single <- !is.list(regions) || is.gr_or_grl(regions)
  if (single) regions <- list(regions)
  slow <- function(x) {
    if (isTRUE(ignore.strand) != identical(attr(reads, "rna_strand"), "unstranded")) {
      countOverlapsW(x, reads, weight = weight, ignore.strand = ignore.strand)
    } else countOverlapsW(x, reads, weight = weight)
  }
  out <- .ofst_regions_counts_fast(regions, reads, weight, ignore.strand)
  if (is.null(out)) out <- vector("list", length(regions))
  for (i in which(vapply(out, is.null, logical(1)))) out[[i]] <- slow(regions[[i]])
  names(out) <- names(regions)
  if (single) out[[1]] else out
}

# list of count vectors, NULL (or NULL elements) where the fast path does not apply
.ofst_regions_counts_fast <- function(regions, reads, weight, ignore.strand) {
  if (!isTRUE(getOption("ORFik.fast_range_counts", TRUE))) return(NULL)
  if (!is(reads, "GAlignments") || length(reads) == 0) return(NULL)
  if (!all(vapply(regions, function(x) is(x, "GRangesList") || is(x, "GRanges"), logical(1)))) return(NULL)
  w <- NULL
  if (!is.null(weight)) {
    w <- getWeights(reads, weight)
    if (is.logical(w)) return(NULL)
    if (is.double(w) && (anyNA(w) || any(w != trunc(w)) || any(abs(w) >= 2^53))) return(NULL)
    if (is.integer(w) && anyNA(w)) return(NULL)
    if (!is.integer(w) && !is.double(w)) return(NULL)
  }
  rl <- seqlevels(reads)
  ok <- logical(length(regions))
  ex_chr <- ex_str <- ex_s <- ex_e <- ex_t <- vector("list", length(regions))
  n_tx <- integer(length(regions))
  base <- 0L
  for (i in seq_along(regions)) {
    x <- regions[[i]]
    grl <- is(x, "GRangesList")
    ex <- if (grl) unlist(x, use.names = FALSE) else x
    # zero-width exons follow IRanges' special overlap rules: leave them to countOverlapsW
    if (length(ex) > 0 && any(width(ex) == 0L)) next
    ok[i] <- TRUE
    n_tx[i] <- length(x)
    ex_t[[i]] <- base + (if (grl) rep.int(seq_along(x), lengths(x)) else seq_along(x)) - 1L
    ex_chr[[i]] <- match(seqlevels(ex), rl)[as.integer(seqnames(ex))]
    ex_str[[i]] <- as.integer(strand(ex))
    ex_s[[i]] <- start(ex); ex_e[[i]] <- end(ex)
    base <- base + n_tx[i]
  }
  if (!any(ok)) return(NULL)
  sn <- seqnames(reads); st <- strand(reads)
  st_val <- as.integer(factor(as.character(runValue(st)), levels = c("+", "-", "*")))
  if (anyNA(st_val)) return(NULL)
  counts <- ofst_range_counts_cpp(unlist(ex_chr, use.names = FALSE), unlist(ex_str, use.names = FALSE),
                                  unlist(ex_s, use.names = FALSE), unlist(ex_e, use.names = FALSE),
                                  unlist(ex_t, use.names = FALSE), base, length(rl),
                                  as.integer(runValue(sn)), runLength(sn), st_val, runLength(st),
                                  start(reads), cigar(reads), w, isTRUE(ignore.strand))
  if (is.null(counts)) return(NULL)
  # result type as countOverlaps (integer) / sum(<IntegerList>) (integer) / sum(<NumericList>)
  as_int <- is.null(w) || is.integer(w)
  out <- vector("list", length(regions))
  ends <- cumsum(n_tx)
  for (i in which(ok)) {
    v <- counts[seq_len(n_tx[i]) + ends[i] - n_tx[i]]
    if (as_int) {
      if (any(abs(v) > .Machine$integer.max)) next
      v <- as.integer(v)
    }
    names(v) <- names(regions[[i]])
    out[[i]] <- v
  }
  out
}
