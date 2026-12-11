progress_fixture <- function(seed, chrs = c("1", "2", "10", "X", "MT"), n = 400) {
  set.seed(seed)
  d <- data.table::data.table(seqnames = factor(sample(chrs, n, TRUE), levels = chrs),
                              start = sample.int(300L, n, TRUE),
                              strand = factor(sample(c("+", "-", "*"), n, TRUE), levels = c("+", "-", "*")),
                              size = sample(26:30, n, TRUE), score = sample.int(5L, n, TRUE))
  d <- d[, .(score = sum(score)), keyby = .(seqnames, start, strand, size)]
  data.table::setkey(d, NULL)
  d
}

progress_paths <- function(n = 4) {
  paths <- vapply(seq_len(n), function(i) tempfile(fileext = ".ofst"), "")
  for (i in seq_len(n)) fst::write_fst(progress_fixture(i), paths[i])
  paths
}

test_that("sorted merge writes one progress line per unit and identical output", {
  paths <- progress_paths()
  keys <- c("seqnames", "start", "strand", "size")
  for (workers in c(1L, 2L)) {
    log <- tempfile(fileext = ".tsv")
    plain <- .ofst_merge_sorted(paths, keys, unit_rows = 150, workers = workers, verbose = FALSE)
    restore <- .ofst_progress_open(log, label = "test", verbose = FALSE, truncate = TRUE)
    logged <- .ofst_merge_sorted(paths, keys, unit_rows = 150, workers = workers, verbose = FALSE)
    restore()
    expect_false(.ofst_progress_active())
    expect_identical(logged[], plain[])
    p <- data.table::fread(log, sep = "\t", colClasses = list(character = "chromosomes"))
    expect_identical(names(p), .ofst_progress_columns)
    n_units <- nrow(.ofst_chr_units(data.table::rbindlist(lapply(paths, .ofst_chr_blocks)), 150)[, .N, by = unit])
    expect_gt(n_units, 2)
    expect_equal(nrow(p), n_units)
    expect_true(all(p$phase == "sorted_merge"))
    expect_identical(p$unit, seq_len(n_units))
    expect_true(all(p$n_units == n_units))
    expect_setequal(p$unit_id, seq_len(n_units))
    expect_true(is.numeric(p$eta_s) && is.numeric(p$elapsed_s))
    expect_equal(tail(p$eta_s, 1), 0)
    expect_equal(tail(p$rows_done, 1), p$rows_total[1])
    expect_true(all(diff(p$rows_done) > 0))
  }
})

test_that("mergeLibs writes Log.progress.tsv in out_dir, NULL disables it, outputs identical", {
  df <- ORFik.template.experiment()[9:10, ]   # dummy experiment, inputs given as paths
  paths <- progress_paths(2)
  out_a <- file.path(tempdir(), "progress_a"); out_b <- file.path(tempdir(), "progress_b")
  unlink(c(out_a, out_b), recursive = TRUE)
  suppressMessages({
    mergeLibs(df, out_a, mode = "all", keep_all_scores = FALSE, paths = paths)
    mergeLibs(df, out_b, mode = "all", keep_all_scores = FALSE, paths = paths, progress_file = NULL)
  })
  expect_identical(fst::read_fst(file.path(out_a, "all.ofst")), fst::read_fst(file.path(out_b, "all.ofst")))
  expect_false(file.exists(file.path(out_b, "Log.progress.tsv")))
  log <- file.path(out_a, "Log.progress.tsv")
  expect_true(file.exists(log))
  p <- data.table::fread(log, sep = "\t", colClasses = list(character = "chromosomes"))
  expect_identical(p$phase, c("sorted_merge", "write"))
  expect_true(all(p$label == "all"))
  expect_identical(p$unit_id[2], "all.ofst")
  expect_equal(p$rows_done[2], nrow(fst::read_fst(file.path(out_a, "all.ofst"))))
  expect_true(is.numeric(p$eta_s))
  # a new call starts a fresh log
  suppressMessages(mergeLibs(df, out_a, mode = "all", keep_all_scores = FALSE, paths = paths))
  expect_equal(nrow(data.table::fread(log, sep = "\t")), 2L)
  expect_false(.ofst_progress_active())
})

test_that("progress logging adds no measurable memory", {
  paths <- progress_paths(6)
  keys <- c("seqnames", "start", "strand", "size")
  peak <- function(log) {
    if (!is.null(log)) { restore <- .ofst_progress_open(log, verbose = FALSE, truncate = TRUE); on.exit(restore()) }
    gc(reset = TRUE)
    x <- .ofst_merge_sorted(paths, keys, unit_rows = 200, workers = 1L, verbose = FALSE)
    x <- NULL
    sum(gc()[, 6])   # max used (Mb), Ncells + Vcells
  }
  peak(NULL); peak(tempfile(fileext = ".tsv"))   # warm-up (byte compilation of both paths)
  without <- peak(NULL)
  with <- peak(tempfile(fileext = ".tsv"))
  expect_lt(abs(with - without), 2)   # constant ~1 Mb of R code/cons cells, independent of data size
})

test_that("worker errors and killed workers keep their mclapply semantics under progress", {
  restore <- .ofst_progress_open(tempfile(), verbose = FALSE)
  on.exit(restore())
  seen <- integer()
  r <- suppressWarnings(.ofst_progress_lapply(1:4, function(i) {
    if (i == 2L) stop("boom")
    if (i == 3L) tools::pskill(Sys.getpid(), tools::SIGKILL)
    i * 10
  }, 2L, function(i, r) seen <<- c(seen, i)))
  expect_setequal(seen, 1:4)
  expect_identical(r[[1]], 10)
  expect_true(inherits(r[[2]], "try-error"))
  expect_null(r[[3]])
  expect_identical(r[[4]], 40)
})

test_that("filter, fold and fold-units paths log their units without changing the output", {
  set.seed(5)
  mk <- function(n) data.table::data.table(seqnames = sample(c("chr1", "chr2", "chrM"), n, TRUE),
    start = sample(100:400, n, TRUE), strand = sample(c("+", "-"), n, TRUE),
    cigar = factor(sample(c("10M", "12M", "3S10M", "11M"), n, TRUE)), score = sample(1:3, n, TRUE))[order(seqnames, start)]
  root <- tempfile("progress-filter-"); dir.create(root); on.exit(unlink(root, recursive = TRUE))
  paths <- file.path(root, paste0("lib", 1:3, ".ofst"))
  for (i in 1:3) fst::write_fst(mk(1500), paths[i])
  old <- options(ORFik.ofst_fold_unit_rows = 900, ORFik.ofst_fold_exchange_rows = 700,
                 ORFik.ofst_merge_workers = 2L, ORFik.ofst_fold_unit_workers = 2L)
  on.exit(options(old), add = TRUE)
  cases <- list(position = list("position", "batch", "filter"), fold = list("fold", "batch", "fold"),
                units = list("fold", "units", c("fold_exchange", "fold_units", "fold_apply")))
  for (case in cases) {
    options(ORFik.ofst_fold_engine = case[[2]])
    run <- function(log) suppressMessages(ofst_merge(paths, keep_all_scores = FALSE, filter_method = case[[1]],
      filter_tmpdir = root, filter_chunk_rows = 2000, filter_target_rows = 1000, progress_file = log))
    log <- file.path(root, paste0(case[[2]], case[[1]], ".tsv"))
    plain <- function(x) { data.table::setattr(x, "removal_summary", NULL); as.data.frame(x) }
    expect_identical(plain(run(log)), plain(run(NULL)))
    p <- data.table::fread(log, sep = "\t", colClasses = list(character = "chromosomes"))
    # the sorted merge runs first and hands over to the filtering path when its output is over the target
    expect_identical(unique(p$phase), c("sorted_merge", case[[3]]))
    expect_true(is.numeric(p$eta_s))
    for (ph in case[[3]]) expect_identical(p[phase == ph]$unit, seq_len(p[phase == ph]$n_units[1]))
  }
  expect_false(.ofst_progress_active())
})
