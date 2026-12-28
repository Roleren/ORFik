context("Fast paths of sortPerGroup and first/last exon reassignment")
library(ORFik)

fast_path_grl <- function(ng = 60, seed = 1, circular = FALSE) {
  set.seed(seed)
  ne <- sample(1:5, ng, TRUE)
  grp <- rep(seq_len(ng), ne)
  gr <- GRanges(sample(c("chr1", "chr2"), ng, TRUE)[grp],
                IRanges(sample(1e3:1e6, sum(ne)), width = sample(1:300, sum(ne), TRUE)),
                sample(c("+", "-"), ng, TRUE)[grp])
  seqlevels(gr) <- c("chr1", "chr2")
  seqlengths(gr) <- c(chr1 = 1000500, chr2 = 2e6)
  if (circular) isCircular(gr) <- c(TRUE, TRUE)
  gr$exon_rank <- sample.int(9, length(gr), TRUE)
  gr$label <- as.character(gr$exon_rank)
  split(gr, factor(paste0("tx", grp), levels = paste0("tx", seq_len(ng))))
}

# The data.table rebuild path used before the fast paths (ORFik <= 1.29.43)
sort_rebuild <- function(grl) {
  pos <- strandBool(grl)
  grl[pos] <- ORFik:::gSort(grl[pos])
  grl[!pos] <- ORFik:::gSort(grl[!pos], decreasing = TRUE, byStarts = FALSE)
  grl
}
assign_rebuild <- function(grl, new_sites, first = TRUE) {
  pos <- strandBool(grl)
  dt <- ORFik:::grDT(grl)
  group <- NULL
  idx <- if (first) dt[, .I[1L], by = group]$V1 else dt[, .I[.N], by = group]$V1
  change_start <- if (first) pos else !pos
  sl <- seqlengths(grl)[seqnamesPerGroup(grl, FALSE)]
  dt[idx[change_start], start := new_sites[change_start]]
  if (all(isCircular(grl) %in% TRUE)) {
    dt[idx[!change_start], end := new_sites[!change_start]]
  } else dt[idx[!change_start], end := pmin(new_sites[!change_start], sl[!change_start])]
  res <- GenomicRanges::makeGRangesListFromDataFrame(dt, split.field = "group",
    names.field = "group_name", keep.extra.columns = TRUE, seqinfo = seqinfo(grl))
  names(res) <- names(grl)
  res
}

test_that("sortPerGroup fast path gives the rebuild path output", {
  grl <- fast_path_grl()
  expect_identical(sortPerGroup(grl), sort_rebuild(grl))
  expect_identical(sortPerGroup(grl[1]), sort_rebuild(grl[1]))
  sorted <- sortPerGroup(grl)
  expect_identical(sortPerGroup(sorted), sort_rebuild(sorted))
  # Fast path is used for plain annotation, falls back for empty groups
  expect_false(is.null(ORFik:::sortPerGroupFast(grl, strandBool(grl))))
  with_empty <- grl
  with_empty[[2]] <- GRanges(seqinfo = seqinfo(grl))
  expect_null(ORFik:::sortPerGroupFast(with_empty, rep(TRUE, length(with_empty))))
  # minus strand: decreasing ends
  minus <- sortPerGroup(grl)[!strandBool(grl)]
  expect_true(all(vapply(end(minus), function(e) !is.unsorted(rev(e)), logical(1))))
})

test_that("extendLeaders / extendTrailers fast path gives the rebuild path output", {
  for (circular in c(FALSE, TRUE)) {
    grl <- sortPerGroup(fast_path_grl(circular = circular))
    pos <- strandBool(grl)
    for (e in c(0L, 1L, 600L)) {
      starts <- ifelse(pos, firstStartPerGroup(grl, FALSE) - e, firstEndPerGroup(grl, FALSE) + e)
      stops <- ifelse(pos, lastExonEndPerGroup(grl, FALSE) + e, lastExonStartPerGroup(grl, FALSE) - e)
      expect_identical(extendLeaders(grl, e), assign_rebuild(grl, starts, TRUE))
      expect_identical(extendTrailers(grl, e), assign_rebuild(grl, stops, FALSE))
    }
  }
  # Extension past the chromosome end is capped at the seqlength (not circular)
  grl <- sortPerGroup(fast_path_grl())
  ext <- suppressWarnings(extendTrailers(grl, 5e6))
  expect_true(all(end(unlist(ext)) <= 2e6))
  expect_false(is.null(ORFik:::assignTerminalExonSite(grl, startSites(grl), strandBool(grl), FALSE)))
})

test_that("startSites / stopSites fast path gives the per strand subset output", {
  grl <- fast_path_grl(seed = 4)
  ref_sites <- function(g, first) {
    g <- sortPerGroup(g); pos <- strandBool(g); res <- rep(NA, length(g))
    if (first) {
      res[pos] <- firstStartPerGroup(g[pos], FALSE); res[!pos] <- firstEndPerGroup(g[!pos], FALSE)
    } else {
      res[pos] <- lastExonEndPerGroup(g[pos], FALSE); res[!pos] <- lastExonStartPerGroup(g[!pos], FALSE)
    }
    res
  }
  for (sorted in c(FALSE, TRUE)) {
    input <- if (sorted) sortPerGroup(grl) else grl
    expect_identical(startSites(input, is.sorted = sorted), ref_sites(grl, TRUE))
    expect_identical(stopSites(input, is.sorted = sorted), ref_sites(grl, FALSE))
  }
  expect_identical(names(startSites(grl, keep.names = TRUE)), names(grl))
  gr <- startSites(grl, asGR = TRUE, keep.names = TRUE)
  expect_identical(start(gr), ref_sites(grl, TRUE))
  expect_identical(seqinfo(gr), seqinfo(grl))
  expect_null(ORFik:::terminalSitesFast(GRangesList(), logical(0)))
  expect_identical(ORFik:::terminalSitesFast(sortPerGroup(grl), strandBool(grl), TRUE),
                   ref_sites(grl, TRUE))
})

test_that("terminalRangePerGroup equals unlist(first/lastExonPerGroup)", {
  grl <- sortPerGroup(fast_path_grl(seed = 9))
  expect_identical(ORFik:::terminalRangePerGroup(grl, TRUE),
                   unlist(firstExonPerGroup(grl), use.names = FALSE))
  expect_identical(ORFik:::terminalRangePerGroup(grl, FALSE),
                   unlist(lastExonPerGroup(grl), use.names = FALSE))
  # per group extension vector
  ext <- seq_along(grl)
  pos <- strandBool(grl)
  starts <- ifelse(pos, firstStartPerGroup(grl, FALSE) - ext, firstEndPerGroup(grl, FALSE) + ext)
  expect_identical(extendLeaders(grl, ext), assign_rebuild(grl, starts, TRUE))
})

test_that("startCodons / stopCodons fast path gives the replacement path output", {
  ref_codons <- function(grl, first) {
    term <- if (first) firstExonPerGroup(grl) else lastExonPerGroup(grl)
    valid <- widthPerGroup(term) >= 3L
    if (!all(valid)) {
      fix <- grl[!valid]
      grl[!valid] <- if (first) reduceKeepAttr(ORFik:::downstreamN(fix, 3L)) else
        reduceKeepAttr(tails(ORFik:::tile1(fix, matchNaming = FALSE), 3L))
    }
    term <- term[valid]
    pos <- strandBool(term)
    if (first) {
      end(term[pos]) <- start(term[pos]) + 2L
      start(term[!pos]) <- end(term[!pos]) - 2L
    } else {
      start(term[pos]) <- end(term[pos]) - 2L
      end(term[!pos]) <- start(term[!pos]) + 2L
    }
    grl[valid] <- term
    grl
  }
  grl <- sortPerGroup(fast_path_grl(seed = 12))
  expect_identical(startCodons(grl, TRUE), ref_codons(grl, TRUE))
  expect_identical(stopCodons(grl, TRUE), ref_codons(grl, FALSE))
  split_cds <- GRangesList(
    a = GRanges("chr1", IRanges(c(11, 21), c(12, 40)), "+", exon_rank = 1:2),
    b = GRanges("chr1", IRanges(c(161, 121), c(162, 140)), "-", exon_rank = 1:2),
    c = GRanges("chr1", IRanges(c(51, 70), c(60, 70)), "+", exon_rank = 1:2))
  seqlevels(split_cds) <- "chr1"
  expect_identical(startCodons(split_cds, TRUE), ref_codons(split_cds, TRUE))
  expect_identical(stopCodons(split_cds, TRUE), ref_codons(split_cds, FALSE))
  expect_identical(as.integer(widthPerGroup(startCodons(split_cds, TRUE))), c(3L, 3L, 3L))
  expect_identical(as.integer(widthPerGroup(stopCodons(split_cds, TRUE))), c(3L, 3L, 3L))
})
