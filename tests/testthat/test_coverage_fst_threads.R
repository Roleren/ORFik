# coverageByTranscriptFST() row subsets run with fewer data.table threads (ORFik 1.29.43): same output at
# every data.table thread setting, the caller's setting is restored, also after an error.
fst_threads_fixture <- function(n_rows = 70000L, n_cols = 40L) {
  root <- tempfile("fst_threads_"); dir.create(root)
  index <- file.path(root, "coverage_index.fst")
  set.seed(7)
  mk <- function() data.table::setnames(data.table::setDT(lapply(seq_len(n_cols), function(j)
    sample(c(0L, 0L, 0L, 1L, 5L), n_rows, replace = TRUE))), paste0("L", seq_len(n_cols)))
  pages <- data.table::data.table(chr = c("1", "1"), start = c(1L, n_rows + 1L), end = c(n_rows, 2L * n_rows),
    file_forward = file.path(root, c("coverage_1_part1_forward.fst", "coverage_1_part2_forward.fst")),
    file_reverse = file.path(root, c("coverage_1_part1_reverse.fst", "coverage_1_part2_reverse.fst")))
  for (f in c(pages$file_forward, pages$file_reverse)) fst::write_fst(mk(), f)
  fst::write_fst(pages, index)
  list(root = root, index = index, n_rows = n_rows)
}

test_that("coverageByTranscriptFST() output does not depend on data.table threads; threads are restored", {
  f <- fst_threads_fixture(); on.exit(unlink(f$root, recursive = TRUE), add = TRUE)
  old <- data.table::getDTthreads(); on.exit(data.table::setDTthreads(old), add = TRUE)
  n <- f$n_rows
  grl <- GRangesList(
    short_minus = GRanges("1", IRanges(c(900, 100), c(1200, 300)), "-"),
    across_pages_minus = GRanges("1", IRanges(c(n + 50, n - 500), c(n + 400, n - 10)), "-"),
    long_minus = GRanges("1", IRanges(c(n + 5000, 1000), c(2L * n - 10L, n - 100L)), "-"),   # > 65,536 rows
    long_plus = GRanges("1", IRanges(c(10, n + 1), c(n - 1, n + 30000)), "+"),
    short_plus = GRanges("1", IRanges(c(5, 40), c(20, 60)), "+"))
  res <- lapply(c(1L, 2L, 4L), function(th) {
    data.table::setDTthreads(th)
    out <- list(all = coverageByTranscriptFST(grl, f$index),
      single = lapply(seq_along(grl), function(i) coverageByTranscriptFST(grl[i], f$index, c("L3", "L1"))[[1]]))
    expect_identical(data.table::getDTthreads(), th)
    out
  })
  for (r in res[-1]) expect_identical(lapply(r$all, as.list), lapply(res[[1]]$all, as.list))
  for (r in res[-1]) expect_identical(lapply(r$single, as.list), lapply(res[[1]]$single, as.list))
  # independent reference: per-column vectors read directly from the page files
  idx <- fst::read_fst(f$index)
  page_rows <- function(file, from, to) fst::read_fst(file, from = from, to = to)
  ref_short_minus <- rbind(page_rows(idx$file_reverse[1], 900, 1200)[301:1, ], page_rows(idx$file_reverse[1], 100, 300)[201:1, ])
  expect_identical(as.list(res[[2]]$all$short_minus), as.list(data.table::as.data.table(ref_short_minus)))
  expect_identical(nrow(res[[1]]$all$long_minus), (2L * n - 10L) - (n + 5000L) + 1L + (n - 100L) - 1000L + 1L)
  ref_long_plus <- rbind(page_rows(idx$file_forward[1], 10, n - 1), page_rows(idx$file_forward[2], 1, 30000))
  expect_identical(as.list(res[[3]]$all$long_plus), as.list(data.table::as.data.table(ref_long_plus)))
  # restored after an error inside the subset helper
  data.table::setDTthreads(3L)
  expect_error(ORFik:::.dt_row_subset(data.table::data.table(a = 1:3), "not_a_key"))
  expect_identical(data.table::getDTthreads(), 3L)
  expect_identical(ORFik:::.dt_row_subset(data.table::data.table(a = 1:3), 3:1)$a, 3:1)
})
