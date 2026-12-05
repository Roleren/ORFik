incremental_fixture <- function(seed, chrs = c("1", "2", "10", "X", "MT"), n = 400) {
  set.seed(seed)
  d <- data.table::data.table(seqnames = factor(sample(chrs, n, TRUE), levels = chrs),
                              start = sample.int(300L, n, TRUE),
                              strand = factor(sample(c("+", "-", "*"), n, TRUE), levels = c("+", "-", "*")),
                              size = sample(26:30, n, TRUE), score = sample.int(5L, n, TRUE))
  d <- d[, .(score = sum(score)), keyby = .(seqnames, start, strand, size)]
  data.table::setkey(d, NULL)
  d
}

incremental_write <- function(tables) {
  paths <- vapply(seq_along(tables), function(i) tempfile(fileext = ".ofst"), "")
  for (i in seq_along(tables)) fst::write_fst(tables[[i]], paths[i])
  paths
}

test_that("adding inputs to an existing merged base equals a full merge", {
  tabs <- lapply(1:8, incremental_fixture)
  tabs[[8]] <- incremental_fixture(8, chrs = c("2", "Y", "KI270"))   # chromosomes missing from the base
  paths <- incremental_write(tabs)
  full <- ofst_merge(paths, keep_all_scores = FALSE)
  base <- tempfile(fileext = ".ofst")
  fst::write_fst(ofst_merge(paths[1:5], keep_all_scores = FALSE), base)
  got <- ofst_merge(paths[6:8], keep_all_scores = FALSE, base = base)
  expect_identical(got[], full[])
  # small units and several workers: same result
  keys <- c("seqnames", "start", "strand", "size")
  for (unit_rows in c(1, 300)) for (workers in 1:2) {
    d <- .ofst_finalize(.ofst_merge_sorted(paths[6:8], keys, unit_rows = unit_rows, workers = workers,
                                           verbose = FALSE, base = base, subtract = rep(FALSE, 3)))
    expect_identical(d[], full[])
  }
})

incremental_save <- function(paths, out_dir = tempfile("merge_inc"), ...) {
  df <- data.frame(rep = seq_along(paths))
  suppressMessages(mergeLibs(df, out_dir, paths = paths, keep_all_scores = FALSE,
                             lib_names_full = paste0("lib", seq_along(paths)), ...))
  file.path(out_dir, "all.ofst")
}

test_that("verified removal and replacement restore the full rebuild result", {
  paths <- incremental_write(lapply(1:6, incremental_fixture, n = 30))
  full <- incremental_save(paths[1:5])
  got <- ofst_merge(paths[6], keep_all_scores = FALSE, base = full, subtract = paths[4:5])
  expect_identical(got[], ofst_merge(paths[c(1:3, 6)], keep_all_scores = FALSE)[])

  # Add a new library to the base, then replace it with a different snapshot.
  incremental_save(paths[6], dirname(full), base = full)
  new_path <- incremental_write(list(incremental_fixture(99, n = 30)))
  incremental_save(new_path, dirname(full), base = full, subtract = paths[6])
  expect_identical(fst::read_fst(full, as.data.table = TRUE)[],
                   ofst_merge(c(paths[1:5], new_path), keep_all_scores = FALSE)[])
  expect_error(ofst_merge(paths[6], keep_all_scores = FALSE, base = full, subtract = paths[6]),
               "distinct")
  expect_error(ofst_merge(new_path, keep_all_scores = FALSE, base = full, subtract = paths[6]),
               "not recorded")
})

test_that("subtraction refuses aliases, duplicate requests, and overwritten inputs", {
  input <- incremental_fixture(1, n = 5)
  paths <- incremental_write(list(input, input, input))
  base <- incremental_save(paths[1:2])
  alias <- tempfile(fileext = ".ofst")
  skip_if_not(file.symlink(paths[1], alias), "symlinks are unavailable")
  expect_error(incremental_save(alias, dirname(base), base = base, subtract = paths[1]), "distinct")
  expect_error(ofst_merge(paths[3], keep_all_scores = FALSE, base = base,
                          subtract = c(paths[1], alias)), "unique")
  expect_error(ofst_merge(paths[2], keep_all_scores = FALSE, base = base, subtract = paths[3]),
               "not recorded")
  original <- tools::md5sum(base)
  stamp <- file.info(paths[1])$mtime
  old_size <- file.size(paths[1])
  input[, score := score + 1L]
  fst::write_fst(input, paths[1])
  expect_true(Sys.setFileTime(paths[1], stamp))
  expect_equal(file.size(paths[1]), old_size)
  expect_error(incremental_save(paths[3], dirname(base), base = base, subtract = paths[1]),
               "changed since the base")
  expect_identical(tools::md5sum(base), original)
})

test_that("subtraction requires current lossless provenance and compatible options", {
  paths <- incremental_write(lapply(1:3, incremental_fixture, n = 30))
  legacy <- incremental_write(list(ofst_merge(paths[1:2], keep_all_scores = FALSE)))
  filtered <- suppressWarnings(incremental_save(paths[1:2], filter_target_rows = 5))
  expect_false(is.null(readRDS(paste0(filtered, ".removal_summary.rds"))))
  for (base in c(legacy, filtered)) {
    expect_error(ofst_merge(paths[3], keep_all_scores = FALSE, base = base, subtract = paths[1]),
                 "verified lossless base provenance")
  }
  base <- incremental_save(paths[1:2])
  expect_error(ofst_merge(paths[3], keep_all_scores = FALSE, keepCigar = FALSE,
                          base = base, subtract = paths[1]), "parameters do not match")
  expect_error(ofst_merge(paths[3], keep_all_scores = FALSE, subtract = paths[1]), "requires a base")
  fst::write_fst(incremental_fixture(7, n = 5), base)
  expect_error(ofst_merge(paths[3], keep_all_scores = FALSE, base = base, subtract = paths[1]),
               "verified lossless base provenance")
})

test_that("additions cannot mask excess subtraction and invalid scores are rejected", {
  input <- incremental_fixture(1, n = 1)
  input[, score := 5L]
  paths <- incremental_write(list(input, input, input))
  base <- incremental_save(paths[1:2])
  sidecar <- .ofst_merge_inputs_path(base)
  manifest <- readRDS(sidecar)
  # Simulate a base that carries provenance but has an inconsistent pooled score.
  bad_base <- data.table::copy(input)
  bad_base[, score := 2L]
  .ofst_save_merge(bad_base, base, manifest)
  expect_error(ofst_merge(paths[3], keep_all_scores = FALSE, base = base, subtract = paths[1]),
               "negative")
  for (bad_score in c(-1, Inf, NA_real_)) {
    bad_input <- data.table::copy(input)
    bad_input[, score := bad_score]
    bad_path <- incremental_write(list(bad_input))
    base <- incremental_save(c(paths[1], bad_path))
    expect_error(ofst_merge(paths[3], keep_all_scores = FALSE, base = base, subtract = bad_path),
                 "finite and non-negative")
  }
})

test_that("adding to an unsorted base groups its rows", {
  paths <- incremental_write(lapply(1:2, incremental_fixture, n = 30))
  # a base that is not in merge order (strand "+" < "-" < "*" here) is grouped, not trusted
  raw <- incremental_fixture(7)
  expect_identical(ofst_merge(paths[1:2], keep_all_scores = FALSE, base = incremental_write(list(raw)))[],
                   ofst_merge(c(paths[1:2], incremental_write(list(raw))), keep_all_scores = FALSE)[])
})

test_that("mergeLibs adds libraries to an existing all.ofst in place", {
  paths <- incremental_write(lapply(1:5, incremental_fixture))
  df <- data.frame(libtype = "RFP", rep = 1:5)
  out_dir <- tempfile("merge_inc"); dir.create(out_dir)
  # a plain data.frame is enough: lib_names_full and paths are given explicitly
  mergeLibs(df[1:3, ], out_dir, mode = "all", keep_all_scores = FALSE, paths = paths[1:3],
            lib_names_full = paste0("l", 1:3))
  out <- file.path(out_dir, "all.ofst")
  mergeLibs(df[4:5, ], out_dir, mode = "all", keep_all_scores = FALSE, paths = paths[4:5],
            lib_names_full = paste0("l", 4:5), base = out)
  expect_identical(fst::read_fst(out, as.data.table = TRUE)[],
                   fst::read_fst({ fst::write_fst(ofst_merge(paths, keep_all_scores = FALSE), f <- tempfile()); f },
                                 as.data.table = TRUE)[])
  expect_error(mergeLibs(df[4:5, ], out_dir, mode = "all", keep_all_scores = TRUE, paths = paths[4:5],
                         lib_names_full = paste0("l", 4:5), base = out), "keep_all_scores")
})

test_that("incremental merge refuses unsorted inputs and non-pooled modes", {
  paths <- incremental_write(lapply(1:3, incremental_fixture))
  expect_error(ofst_merge(paths[2:3], keep_all_scores = TRUE, base = paths[1]), "keep_all_scores = FALSE")
  # chromosome split over two blocks in the base
  b <- incremental_fixture(5)
  b <- rbind(b[seqnames == "1"][1:5], b[seqnames == "2"], b[seqnames == "1"][-(1:5)])
  bad <- incremental_write(list(b))
  expect_error(ofst_merge(paths[2:3], keep_all_scores = FALSE, base = bad), "contiguous")
})
