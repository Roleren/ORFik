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

