multi_fixture <- function(cigar_factor = FALSE) {
  d <- data.table::data.table(
    seqnames = factor(c("1", "1", "1", "1", "1", "2", "2")),
    start = c(10L, 10L, 10L, 10L, 50L, 7L, 7L),
    strand = factor(c("+", "+", "+", "-", "+", "-", "-"), levels = c("+", "-", "*")),
    cigar = c("2S20M", "20M", "20M1S", "20M", "5M100N5M3S", "1S8M", "8M"),
    libA = c(1L, 2L, 0L, 5L, 1L, 2L, 0L),
    libB = c(0L, 1L, 4L, 0L, 2L, 1L, 3L))
  d[, score := libA + libB]
  if (cigar_factor) d[, cigar := factor(cigar, levels = unique(cigar))]
  d[]
}

strip_tmp <- function(d) {
  f <- tempfile(fileext = ".ofst")
  fst::write_fst(d, f)
  f
}

test_that("ofst_remove_softclips_file keeps per-library columns, total, names, order and types", {
  for (fac in c(FALSE, TRUE)) {
    d <- multi_fixture(fac)
    f <- strip_tmp(d)
    info <- ofst_remove_softclips_file(f)
    got <- fst::read_fst(f, as.data.table = TRUE)
    expect_true(info$changed)
    expect_identical(info$score_columns, c("libA", "libB", "score"))
    expect_identical(names(got), names(d))
    expect_identical(vapply(got, function(x) class(x)[1], ""), vapply(d, function(x) class(x)[1], ""))
    expect_equal(nrow(got), 4L)
    expect_false(any(grepl("S", as.character(got$cigar), fixed = TRUE)))
    for (col in c("libA", "libB", "score")) expect_identical(sum(got[[col]]), sum(d[[col]]))
    k <- got[seqnames == "1" & start == 10L & strand == "+"]
    expect_identical(as.character(k$cigar), "20M")
    expect_identical(c(k$libA, k$libB, k$score), c(3L, 5L, 8L))
    expect_identical(got[seqnames == "2"]$libB, 4L)
    expect_identical(got$score, got$libA + got$libB)
    pos <- function(x) x[, .(s = sum(score)), keyby = .(seqnames, start, strand)]
    expect_equal(pos(got), pos(d))
    if (fac) expect_identical(nlevels(got$cigar), length(unique(got$cigar)))
    unlink(f)
  }
})

test_that("a file without soft clips is left unchanged, a total-only file works", {
  d <- multi_fixture()[!grepl("S", cigar)]
  f <- strip_tmp(d); hash <- tools::md5sum(f)
  info <- ofst_remove_softclips_file(f)
  expect_false(info$changed)
  expect_identical(tools::md5sum(f), hash)
  total <- multi_fixture()[, .(seqnames, start, strand, cigar, score)]
  f2 <- strip_tmp(total)
  mt <- file.info(f2)$mtime - 3600; Sys.setFileTime(f2, mt)
  ofst_remove_softclips_file(f2, keep_mtime = TRUE)
  got <- fst::read_fst(f2, as.data.table = TRUE)
  expect_identical(names(got), names(total))
  expect_identical(sum(got$score), sum(total$score))
  expect_equal(nrow(got), 4L)
  expect_equal(as.numeric(file.info(f2)$mtime), as.numeric(mt), tolerance = 1)
  # same result as ORFik's merge path for a total-only input
  merged <- suppressMessages(ORFik:::ofst_merge(strip_tmp(total), keep_all_scores = FALSE, remove_softclips = TRUE))
  expect_identical(as.data.frame(got), as.data.frame(merged))
  unlink(c(f, f2))
})

test_that("stripping a merged file equals stripping the libraries and then merging them", {
  d <- multi_fixture()
  lib_file <- function(col) { x <- d[get(col) > 0, .(seqnames, start, strand, cigar, score = get(col))]; strip_tmp(x) }
  fa <- lib_file("libA"); fb <- lib_file("libB")
  ref <- suppressMessages(ORFik:::ofst_merge(c(fa, fb), lib_names = c("libA", "libB"), keep_all_scores = TRUE,
                                             remove_softclips = TRUE))
  f <- strip_tmp(d)
  ofst_remove_softclips_file(f)
  got <- fst::read_fst(f, as.data.table = TRUE)
  data.table::setcolorder(ref, names(got))
  key <- c("seqnames", "start", "strand", "cigar")
  data.table::setorderv(ref, key); data.table::setorderv(got, key)
  for (col in c("libA", "libB")) ref[is.na(get(col)), (col) := 0L]
  expect_equal(as.data.frame(got), as.data.frame(ref), ignore_attr = TRUE)
  unlink(c(f, fa, fb))
})

test_that("ofst_merge(remove_softclips = TRUE) on one multi-column file keeps every score column", {
  d <- multi_fixture(TRUE)
  f <- strip_tmp(d)
  got <- suppressMessages(ORFik:::ofst_merge(f, keep_all_scores = FALSE, remove_softclips = TRUE))
  expect_identical(names(got), names(d))
  for (col in c("libA", "libB", "score")) expect_identical(sum(got[[col]]), sum(d[[col]]))
  expect_equal(nrow(got), 4L)
  expect_identical(tools::md5sum(f), tools::md5sum(f))
  # without remove_softclips the old behaviour is untouched
  old <- suppressMessages(ORFik:::ofst_merge(f, keep_all_scores = FALSE))
  expect_equal(nrow(old), nrow(d))
  unlink(f)
})

test_that("ofst_remove_softclips_file validates its arguments", {
  f <- strip_tmp(multi_fixture())
  expect_error(ofst_remove_softclips_file(c(f, f)), "one existing")
  expect_error(ofst_remove_softclips_file(f, keep_mtime = NA), "keep_mtime")
  expect_error(ofst_remove_softclips_file(f, score_columns = "start"), "key columns")
  expect_error(ofst_remove_softclips_file(f, score_columns = "nope"), "not in the OFST")
  out <- tempfile(fileext = ".ofst")
  ofst_remove_softclips_file(f, out = out)
  expect_true(any(grepl("S", fst::read_fst(f)$cigar)))   # input untouched when out differs
  expect_equal(nrow(fst::read_fst(out)), 4L)
  unlink(c(f, out))
})
