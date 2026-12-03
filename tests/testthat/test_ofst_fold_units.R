context("OFST fold units engine equals the bounded-batch fold")

units_tables <- function(seed = 1L) {
  set.seed(seed)
  mk <- function(n) {
    st <- sample(c("+", "-"), n, TRUE)
    data.table::data.table(seqnames = sample(c("chr1", "chr2", "chrM"), n, TRUE, prob = c(.6, .35, .05)),
                           start = sample(100:400, n, TRUE), strand = st,
                           cigar = sample(c("10M", "12M", "3S10M", "10M2S", "5M100N5M", "2S8M", "9M1I2M", "11M"), n, TRUE),
                           score = sample(c(1L, 1L, 1L, 2L, 3L, 10L), n, TRUE))
  }
  list(mk(3000), mk(2000), mk(500))
}

units_merge <- function(tables, engine, ..., char = c(FALSE, TRUE, FALSE)) {
  root <- tempfile("units-test-"); dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  paths <- file.path(root, paste0("lib", seq_along(tables), ".ofst"))
  for (i in seq_along(tables)) {
    x <- data.table::copy(tables[[i]])
    if (!char[i]) x[, cigar := factor(cigar)]     # factor and character CIGAR pools
    x <- x[order(seqnames, start)]
    fst::write_fst(x, paths[i])
  }
  old <- options(ORFik.ofst_fold_engine = engine, ORFik.ofst_fold_unit_rows = 900, ORFik.ofst_fold_exchange_rows = 700,
                 ORFik.ofst_merge_workers = 2L, ORFik.ofst_fold_unit_workers = 2L)
  on.exit(options(old), add = TRUE)
  suppressMessages(ORFik:::ofst_merge(paths, keep_all_scores = FALSE, filter_method = "fold", filter_tmpdir = root,
                                      filter_chunk_rows = 2000, ...))
}

plain_df <- function(x) { x <- data.table::copy(x); data.table::setattr(x, "removal_summary", NULL); as.data.frame(x) }

strip_summary <- function(s) s[setdiff(names(s), c("merge_strategy", "batches", "scratch_parent", "units", "unit_rows",
                                                     "exchange_rows", "by_input", "requested_chunk_rows"))]

test_that("units engine gives the batch fold result: fold, ties, soft clips", {
  tabs <- units_tables()
  for (sc in c(TRUE, FALSE)) for (target in c(1200, 900)) {
    a <- units_merge(tabs, "batch", remove_softclips = sc, filter_target_rows = target)
    b <- units_merge(tabs, "units", remove_softclips = sc, filter_target_rows = target)
    expect_identical(names(b), names(a))
    expect_identical(lapply(b, class), lapply(a, class))
    expect_identical(plain_df(b), plain_df(a))
    sa <- attr(a, "removal_summary"); sb <- attr(b, "removal_summary")
    expect_equal(sb$merge_strategy, "fold_units")
    expect_equal(strip_summary(sb), strip_summary(sa))
  }
})

test_that("units engine fallback equals the batch fallback", {
  tabs <- units_tables(2L)
  a <- units_merge(tabs, "batch", remove_softclips = TRUE, filter_target_rows = 300)
  b <- units_merge(tabs, "units", remove_softclips = TRUE, filter_target_rows = 300)
  expect_gt(attr(a, "removal_summary")$rows_removed_fallback, 0)
  expect_identical(plain_df(b), plain_df(a))
  expect_equal(strip_summary(attr(b, "removal_summary")), strip_summary(attr(a, "removal_summary")))
})

test_that("units engine below the target folds nothing and returns all rows", {
  tabs <- units_tables(3L)
  a <- units_merge(tabs, "batch", remove_softclips = TRUE, filter_target_rows = 4000)
  b <- units_merge(tabs, "units", remove_softclips = TRUE, filter_target_rows = 4000)
  expect_identical(plain_df(b), plain_df(a))
})

test_that("strip on unique strings equals .ofst_remove_softclips", {
  cg <- c("3S10M", "10M", "10M2S", "2H3S5M", "3S10M")
  s <- ORFik:::.ofst_strip_unique(cg, TRUE)
  expect_equal(s$values[s$code], ORFik:::.ofst_remove_softclips(data.table::data.table(cigar = cg))$cigar)
  f <- ORFik:::.ofst_strip_unique(factor(cg), TRUE)
  expect_equal(f$values[f$code], s$values[s$code])
})
