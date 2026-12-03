context("OFST fold rescue: fold rare rows into the top row of their strand-aware 5' end")

fold_tables <- function() {
  a <- data.table::data.table(
    seqnames = c("chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr2"),
    strand = c("+", "+", "+", "+", "-", "-", "-", "-", "+"),
    start = c(100L, 100L, 100L, 100L, 211L, 213L, 201L, 211L, 5L),
    cigar = c("10M", "8M", "5S10M", "4M100N6M", "10M", "8M", "5M5N10M", "12M", "10M"),
    score = c(30L, 3L, 2L, 1L, 20L, 4L, 1L, 5L, 7L))
  # minus strand 5' ends: 220, 220, 220 (spliced), 222 (same start 211 as '10M', other 5' end)
  b <- data.table::data.table(seqnames = c("chr1", "chr1", "chr1"), strand = c("+", "-", "-"),
                              start = c(100L, 211L, 213L), cigar = c("10M", "10M", "8M3S"),
                              score = c(20L, 20L, 2L))
  list(a, b)
}

fold_merge <- function(tables, ..., names = paste0("lib", seq_along(tables))) {
  root <- tempfile("fold-test-"); dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  paths <- file.path(root, paste0(names, ".ofst"))
  for (i in seq_along(tables)) fst::write_fst(tables[[i]], paths[i])
  suppressMessages(ORFik:::ofst_merge(paths, lib_names = names, filter_tmpdir = root, ...))
}

five_totals <- function(x) {
  x <- data.table::as.data.table(x)
  x[, five := ORFik:::.ofst_five_prime(x)]
  x[, .(score = sum(as.double(score))), by = .(seqnames = as.character(seqnames), strand = as.character(strand), five)][
    order(seqnames, strand, five)]
}

plain <- function(x) {
  x <- data.table::copy(x); data.table::setattr(x, "removal_summary", NULL)
  for (column in names(x)) if (is.factor(x[[column]])) data.table::set(x, j = column, value = as.character(x[[column]]))
  data.table::setorderv(x, setdiff(names(x), "score")); as.data.frame(x)
}

test_that("5' end is strand aware: alignment end on the minus strand, incl. splices", {
  dt <- data.table::data.table(seqnames = "1", strand = factor(c("+", "-", "-", "*"), levels = c("+", "-", "*")),
                               start = c(10L, 10L, 10L, 10L), cigar = c("5M", "5M", "2M10N3M", "5M"))
  expect_equal(ORFik:::.ofst_five_prime(dt), c(10L, 14L, 24L, 10L))
  dt[, end := c(99L, 50L, 60L, 99L)]
  expect_equal(ORFik:::.ofst_five_prime(dt), c(10L, 50L, 60L, 10L))
  expect_equal(ORFik:::.ofst_five_prime(data.table::data.table(seqnames = "1", start = 3L, strand = "-")), 3L)
  # softclips do not move the 5' end
  expect_equal(ORFik:::.ofst_five_prime(data.table::data.table(seqnames = "1", strand = "-", start = 10L,
                                                               cigar = c("3S5M", "5M2S"))), c(14L, 14L))
})

test_that("factor cigars give the same 5' ends and top rows as character cigars", {
  dt <- data.table::data.table(seqnames = "1", strand = c("-", "-", "-", "+"), start = c(10L, 12L, 5L, 10L),
                               cigar = c("5M", "3M", "2M5N3M", "5M"), score = c(1, 1, 1, 4))
  f <- data.table::copy(dt); f[, cigar := factor(cigar, levels = sort(unique(cigar), method = "radix"))]
  expect_equal(ORFik:::.ofst_five_prime(f), ORFik:::.ofst_five_prime(dt))
  keys <- c("seqnames", "start", "strand", "cigar")
  a <- ORFik:::.ofst_fold_rows(data.table::copy(dt), keys, NULL)
  b <- ORFik:::.ofst_fold_rows(f, keys, NULL)
  expect_equal(as.character(b$cigar), a$cigar); expect_equal(b$.top, a$.top); expect_equal(b$.gscore, a$.gscore)
})

test_that("five_prime partitioning keeps every row of a minus-strand 5' end in one leaf", {
  set.seed(1)
  n <- 4000L
  dt <- data.table::data.table(seqnames = "1", strand = "-", start = sample(1000:1100, n, TRUE),
                               cigar = paste0(sample(20:40, n, TRUE), "M"))
  five <- ORFik:::.ofst_five_prime(dt)
  for (depth in 0:4) {
    leaf <- ORFik:::.ofst_partition_id(dt, 0L, 2^(depth + 1), partition = "five_prime")
    expect_true(all(tapply(leaf, five, function(x) length(unique(x))) == 1L))
  }
  # the C++ site hash depends on chromosome names, not factor coding
  h1 <- ORFik:::.ofst_site_hash(factor(dt$seqnames, levels = c("x", "1")), five)
  expect_identical(h1, ORFik:::.ofst_site_hash(dt$seqnames, five))
  expect_identical(ORFik:::.ofst_site_hash(dt$seqnames, five, depth = 2L, bins = 2), as.integer(h1 %/% 4 %% 2))
  # the old position hash would split them (sanity: the test can fail)
  pos <- ORFik:::.ofst_partition_id(dt, 0L, 4, partition = "position")
  expect_true(any(tapply(pos, five, function(x) length(unique(x))) > 1L))
})

test_that("fold after softclip removal preserves totals, per-library totals and 5' ends", {
  tabs <- fold_tables()
  for (keep in c(FALSE, TRUE)) {
    full <- fold_merge(tabs, keep_all_scores = keep, remove_softclips = TRUE, allow_filtering = FALSE)
    # softclips removed: '5S10M' joins '10M' at + 100 and '8M3S' joins '8M' at - 213
    expect_equal(nrow(full), 8L)
    got <- fold_merge(tabs, keep_all_scores = keep, remove_softclips = TRUE, filter_method = "fold",
                      filter_target_rows = 5, filter_chunk_rows = 6)
    expect_equal(nrow(got), 5L)
    expect_equal(sum(got$score), sum(full$score))
    expect_equal(five_totals(got), five_totals(full))
    s <- attr(got, "removal_summary", exact = TRUE)
    expect_s3_class(s, "ofst_removal_summary")
    expect_equal(s$filter_method, "fold")
    expect_equal(c(s$rows_before, s$rows_after, s$rows_folded, s$rows_removed_fallback), c(8, 5, 3, 0))
    expect_equal(s$five_prime_keys_before, 4)
    # the three lowest non-top rows: +100 4M100N6M (1), -220 5M5N10M (1), +100 8M (3)
    expect_equal(s$score_moved, 5)
    expect_equal(c(s$score_before, s$score_after, s$score_removed), c(115, 115, 0))
    expect_equal(sum(s$by_chromosome$rows_folded), 3)
    if (keep) {
      expect_equal(sum(got$lib1, na.rm = TRUE), 73)
      expect_equal(sum(got$lib2, na.rm = TRUE), 42)
      expect_equal(s$by_input$score_removed, c(0, 0))
    }
    g <- data.table::as.data.table(got)
    # the minus-strand row with the same LEFTMOST start but another 5' end (222) is untouched
    expect_equal(g[strand == "-" & cigar == "12M"]$score, 5)
    # + strand 100: top row 10M got 8M (3) and the spliced row (1) folded in
    expect_equal(g[strand == "+" & start == 100L & cigar == "10M"]$score, 30 + 2 + 20 + 3 + 1)
    expect_false(any(g$cigar == "4M100N6M"))
    # - strand end 220: spliced row (start 201) folded into the top row 211 10M; 213 8M (6) still separate
    expect_equal(g[strand == "-" & start == 211L & cigar == "10M"]$score, 41)
    expect_equal(g[strand == "-" & start == 213L & cigar == "8M"]$score, 6)
    expect_false(any(g$start == 201L))
  }
})

test_that("fold is independent of chunking, input order and needs no folding under the target", {
  tabs <- fold_tables()
  a <- fold_merge(tabs, keep_all_scores = FALSE, remove_softclips = TRUE, filter_method = "fold",
                  filter_target_rows = 7, filter_chunk_rows = 6)
  b <- fold_merge(rev(tabs), keep_all_scores = FALSE, remove_softclips = TRUE, filter_method = "fold",
                  filter_target_rows = 7, filter_chunk_rows = 100, names = c("x", "y"))
  expect_equal(plain(a), plain(b))
  same <- fold_merge(tabs, keep_all_scores = FALSE, remove_softclips = TRUE, filter_method = "fold",
                     filter_target_rows = 9, filter_chunk_rows = 6)
  expect_equal(nrow(same), 8L)
  expect_null(attr(same, "removal_summary"))
})

test_that("ties are broken exactly to the target, deterministically", {
  n <- 60L
  x <- data.table::data.table(seqnames = "1", strand = rep(c("+", "-"), each = n / 2),
                              start = rep(c(500L, 400L), each = n / 2),
                              cigar = paste0(rep(1:(n / 2), 2), "M"), score = 1L)
  x[c(1L, n / 2 + 1L), score := 2L]   # one top row per + start; the - rows have different 5' ends
  run <- function(seed, chunk) fold_merge(list(x), keep_all_scores = FALSE, filter_method = "fold",
                                          filter_target_rows = 45, filter_seed = seed, filter_chunk_rows = chunk)
  r1 <- run(3L, 32); r2 <- run(3L, 200)
  expect_equal(nrow(r1), 45L)
  expect_equal(plain(r1), plain(r2))
  expect_equal(sum(r1$score), sum(x$score))
  expect_equal(five_totals(r1), five_totals(x))
  expect_false(identical(plain(r1), plain(run(4L, 32))))
})

test_that("fallback removes the lowest folded rows when 5' end keys exceed the target", {
  tabs <- fold_tables()
  for (keep in c(FALSE, TRUE)) {
    got <- fold_merge(tabs, keep_all_scores = keep, remove_softclips = TRUE, filter_method = "fold",
                      filter_target_rows = 3, filter_chunk_rows = 6)
    expect_equal(nrow(got), 3L)
    s <- attr(got, "removal_summary")
    expect_equal(s$fallback, "lowest_row_score_after_full_fold")
    # keys: +100 (56), -220 (47), -222 (5), chr2 +5 (7): the -222 key is removed
    expect_equal(c(s$rows_folded, s$rows_removed_fallback, s$five_prime_keys_removed), c(4, 1, 1))
    expect_equal(s$score_moved, 11)
    expect_equal(c(s$score_removed, s$score_after), c(5, 110))
    expect_equal(sum(got$score), 110)
    expect_equal(sort(got$score), c(7, 47, 56))
    expect_false(any(got$cigar == "12M"))
    expect_equal(sum(s$by_chromosome$rows_after), 3)
    # max_filter_score protects the fallback step
    expect_error(fold_merge(tabs, keep_all_scores = keep, remove_softclips = TRUE, filter_method = "fold",
                            filter_target_rows = 3, max_filter_score = 4), "max_filter_score")
  }
})

test_that("default stays positional, invalid methods and allow_filtering = FALSE abort", {
  tabs <- fold_tables()
  got <- fold_merge(tabs, keep_all_scores = FALSE, filter_target_rows = 6)
  expect_equal(attr(got, "removal_summary")$method, "lowest_pooled_position_score")
  expect_error(fold_merge(tabs, filter_method = "folds", filter_target_rows = 6), "filter_method")
  expect_error(fold_merge(tabs, filter_method = "fold", filter_target_rows = 6, allow_filtering = FALSE),
               "allow_filtering=FALSE")
})
