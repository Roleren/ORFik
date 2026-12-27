context("fst count tables")
library(ORFik)

ct_toy <- function(n_tx = 7L, n_lib = 5L, double = FALSE) {
  set.seed(1)
  m <- matrix(rpois(n_tx * n_lib, 3), n_tx, n_lib,
              dimnames = list(paste0("tx", seq_len(n_tx)), c("RFP_r1", "RFP_r1", paste0("RFP_x", seq_len(n_lib - 2L)))))
  storage.mode(m) <- if (double) "double" else "integer"
  cd <- S4Vectors::DataFrame(libtype = factor(rep("RFP", n_lib)), Run = paste0("SRR", 100 + seq_len(n_lib)),
                             study = rep(c("A", "B"), length.out = n_lib))
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = m), colData = cd)
  list(m = m, se = se, genes = c("g2", "g1", "g2", "g3", "g3", "g3", "g1")[seq_len(n_tx)])
}

test_that("countTable_fst_write + countTable_fst round trip exactly (both layouts)", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  man <- countTable_fst_write(x$se, dir, "cds", gene_ids = x$genes, chunk_size = 3L)
  expect_true(man$validated)
  expect_equal(man$n_transcripts, 7L); expect_equal(man$n_libraries, 5L)
  expect_identical(countTable_fst(dir, "cds", layout = "library"), x$m)
  expect_identical(countTable_fst(dir, "cds", layout = "gene"), x$m)
  # genes keep table order inside a gene, query order between genes
  expect_identical(countTable_fst(dir, "cds", genes = c("g3", "g1")), x$m[c(4, 5, 6, 2, 7), ])
  expect_identical(countTable_fst(dir, "cds", genes = "g1", layout = "library"), x$m[c(2, 7), ])
  # isoforms of one gene share a chunk file
  tx <- countTable_fst_index(dir, "cds")
  expect_true(all(tapply(tx$chunk, tx$gene_id, function(v) length(unique(v))) == 1L))
  expect_true(all(table(tx$chunk) <= 3L))
})

test_that("libraries are selected by Run, position or unique name; colData is kept", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes)
  libs <- countTable_fst_index(dir, "mrna", "libraries")
  # duplicated column labels: fst names fall back to Run
  expect_identical(libs$fst_name, x$se$Run)
  expect_identical(libs$colname, colnames(x$m))
  expect_identical(as.character(libs$libtype), as.character(x$se$libtype))
  expect_identical(countTable_fst(dir, "mrna", libraries = c("SRR105", "SRR101")), x$m[, c(5, 1)])
  expect_identical(countTable_fst(dir, "mrna", libraries = 2:3, genes = "g2"), x$m[c(1, 3), 2:3])
  expect_identical(countTable_fst(dir, "mrna", libraries = "RFP_x2"), x$m[, 4, drop = FALSE])
  expect_error(countTable_fst(dir, "mrna", libraries = "RFP_r1"), "Ambiguous")  # label of 2 libraries
  se <- countTable_fst(dir, "mrna", type = "summarized")
  expect_identical(SummarizedExperiment::assay(se), x$m)
  expect_identical(se$Run, x$se$Run)
  long <- countTable_fst(dir, "mrna", genes = "g1", libraries = "SRR103", type = "long")
  expect_identical(long$count, unname(x$m[c(2, 7), 3]))
  expect_identical(long$library, rep("SRR103", 2))
  dt <- countTable_fst(dir, "mrna", type = "data.table")
  expect_s3_class(dt, "data.table"); expect_equal(dim(dt), dim(x$m))
})

test_that("reader handles transcripts, unknown ids and whole-number doubles", {
  x <- ct_toy(double = TRUE)
  dir <- tempfile("ctfst")
  man <- countTable_fst_write(x$m, dir, "leaders")
  expect_identical(man$type, "integer")
  expect_identical(man$source_type, "double")
  m_int <- x$m   # whole-number doubles: stored as integer, returned as double
  expect_identical(countTable_fst(dir, "leaders"), m_int)
  expect_identical(countTable_fst(dir, "leaders", layout = "gene"), m_int)
  expect_identical(countTable_fst(dir, "leaders", transcripts = c("tx7", "tx1")), m_int[c(7, 1), ])
  expect_identical(countTable_fst(dir, "leaders", transcripts = 2L), m_int[2, , drop = FALSE])
  expect_warning(r <- countTable_fst(dir, "leaders", transcripts = c("tx1", "nope")), "not in the table")
  expect_identical(r, m_int[1, , drop = FALSE])
  expect_warning(r <- countTable_fst(dir, "leaders", genes = "nope"), "not in the table")
  expect_equal(dim(r), c(0L, 5L))
  # non-whole doubles stay double
  y <- x$m + 0.5
  countTable_fst_write(y, dir, "trailers")
  expect_identical(countTable_fst(dir, "trailers"), y)
  expect_identical(countTable_fst(dir, "trailers", transcripts = "tx3", layout = "gene"), y[3, , drop = FALSE])
})

test_that("rewrites replace the region atomically and the index cache follows", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$m, dir, "cds")
  expect_identical(countTable_fst(dir, "cds", transcripts = "tx1"), x$m[1, , drop = FALSE])
  m2 <- x$m[1:3, ] * 2L
  Sys.sleep(0.05)
  countTable_fst_write(m2, dir, "cds")
  expect_identical(countTable_fst(dir, "cds"), m2)
  expect_identical(list.files(dir, all.files = TRUE, no.. = TRUE), "cds")
  expect_error(countTable_fst(dir, "mrna"), "No fst count table")
})

test_that("countTable_fst_regions converts a folder of qs tables; QC folder resolves", {
  x <- ct_toy()
  qc <- tempfile("QC_STATS"); dir.create(qc)
  save_RDSQS(x$se, file.path(qc, "countTable_cds.qs"))
  save_RDSQS(x$se[1:4, ], file.path(qc, "countTable_mrna.qs"))
  out <- countTable_fst_regions(qc, gene_ids = data.frame(tx_name = rownames(x$m), gene_id = x$genes))
  expect_named(out, c("mrna", "cds"))
  expect_identical(countTable_fst(qc, "cds"), x$m)
  expect_identical(countTable_fst(countTable_fst_dir(qc), "mrna"), x$m[1:4, ])
  expect_identical(countTable_fst(qc, "cds", genes = "g1"), x$m[c(2, 7), ])
  expect_identical(countTable_fst_index(qc, "cds", "manifest")$source$path, normalizePath(file.path(qc, "countTable_cds.qs")))
})

test_that("countTable_fst_append adds libraries in place (fst fork)", {
  skip_if_not(all(c("append_rows_fst", "append_columns_fst") %in% getNamespaceExports("fst")))
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se[, 1:3], dir, "mrna", gene_ids = x$genes, chunk_size = 2L)
  new <- x$se[7:1, 4:5]   # rows in another order: matched by name
  countTable_fst_append(dir, "mrna", new)
  expect_identical(countTable_fst(dir, "mrna"), x$m)
  expect_identical(countTable_fst(dir, "mrna", layout = "gene"), x$m)
  expect_identical(countTable_fst(dir, "mrna", genes = "g3", libraries = "SRR105"), x$m[4:6, 5, drop = FALSE])
  expect_identical(countTable_fst_index(dir, "mrna", "libraries")$Run, x$se$Run)
  expect_equal(countTable_fst_index(dir, "mrna", "manifest")$n_libraries, 5L)
  expect_error(countTable_fst_append(dir, "mrna", x$m[1:3, 1:2]), "exactly the table's transcripts")
})

test_that("many-gene queries (split index) equal few-gene queries", {
  set.seed(9)
  m <- matrix(rpois(120 * 4, 2), 120, 4, dimnames = list(paste0("tx", 1:120), paste0("L", 1:4)))
  storage.mode(m) <- "integer"
  g <- paste0("g", rep(1:60, each = 2))
  dir <- tempfile("ctfst")
  countTable_fst_write(m, dir, "cds", gene_ids = g, chunk_size = 16L)
  q <- paste0("g", c(60:1))
  big <- countTable_fst(dir, "cds", genes = q)
  small <- do.call(rbind, lapply(q, function(x) countTable_fst(dir, "cds", genes = x)))
  expect_identical(big, small)
  expect_identical(big, m[order(-as.integer(sub("g", "", g)), seq_along(g)), ])
  expect_identical(countTable_fst(dir, "cds", genes = q, layout = "library"), big)
})


# --- review fixes 2026-12-27 (FIX_BRIEF): identity of a library, empty selections, atomic
# appends, stale tables, NA counts, gene mapping conflicts, integer boundaries ---

ct_labeled <- function(labels, runs) {
  m <- matrix(c(11L, 12L, 13L, 21L, 22L, 23L, 31L, 32L, 33L), 3L, 3L,
              dimnames = list(paste0("tx", 1:3), labels))
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = m),
          colData = S4Vectors::DataFrame(Run = runs, libtype = rep("RFP", 3L)))
  list(m = m, se = se)
}

test_that("libraries are keyed by Run; ambiguous identifiers and repeated Runs are refused", {
  # labels B/A/C over Runs A/B/C: "A" is library 1 by Run and library 2 by label
  x <- ct_labeled(c("B", "A", "C"), c("A", "B", "C"))
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se, dir, "cds")
  expect_identical(countTable_fst_index(dir, "cds", "libraries")$fst_name, c("A", "B", "C"))
  expect_error(countTable_fst(dir, "cds", libraries = "A"), "Ambiguous")
  expect_error(countTable_fst(dir, "cds", libraries = c("A", "B")), "Ambiguous")
  # unambiguous identifiers and positions still work
  expect_identical(countTable_fst(dir, "cds", libraries = "C"), x$m[, 3, drop = FALSE])
  expect_identical(countTable_fst(dir, "cds", libraries = 1L), x$m[, 1, drop = FALSE])
  expect_identical(countTable_fst(dir, "cds", libraries = c(TRUE, FALSE, TRUE)), x$m[, c(1, 3)])
  expect_error(countTable_fst(dir, "cds", libraries = "SRR999"), "not found")
  expect_error(countTable_fst(dir, "cds", libraries = c(TRUE, FALSE)), "one value per library")
  expect_error(countTable_fst(dir, "cds", libraries = 4L), "out of range")

  # a repeated Run is not a key: the write warns and the Run cannot be read by name
  y <- ct_labeled(c("L1", "L2", "L3"), c("A", "A", "C"))
  dir2 <- tempfile("ctfst")
  expect_warning(countTable_fst_write(y$se, dir2, "cds"), "not a unique library key")
  expect_error(countTable_fst(dir2, "cds", libraries = "A"), "Ambiguous")
  expect_identical(countTable_fst(dir2, "cds", libraries = "L2"), y$m[, 2, drop = FALSE])
  expect_identical(countTable_fst(dir2, "cds", libraries = 2L), y$m[, 2, drop = FALSE])
  expect_warning(r <- countTable_fst(dir2, "cds", transcripts = c("tx2", "nope")), "not in the table")
  expect_identical(r, y$m[2, , drop = FALSE])
})

test_that("empty selections give empty results, like an empty gene selection", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se, dir, "cds", gene_ids = x$genes, chunk_size = 3L)
  for (sel in list(character(0), integer(0), rep(FALSE, 5L))) {
    r <- countTable_fst(dir, "cds", libraries = sel)
    expect_equal(dim(r), c(7L, 0L))
    expect_identical(typeof(r), "integer")
    expect_equal(dim(countTable_fst(dir, "cds", libraries = sel, layout = "gene")), c(7L, 0L))
    expect_equal(dim(countTable_fst(dir, "cds", libraries = sel, genes = "g1")), c(2L, 0L))
  }
  expect_equal(dim(countTable_fst(dir, "cds", transcripts = character(0))), c(0L, 5L))
  expect_equal(dim(countTable_fst(dir, "cds", transcripts = integer(0), libraries = integer(0))), c(0L, 0L))
  expect_equal(nrow(countTable_fst(dir, "cds", libraries = character(0), type = "long")), 0L)
  se0 <- countTable_fst(dir, "cds", libraries = character(0), type = "summarized")
  expect_equal(dim(SummarizedExperiment::assay(se0)), c(7L, 0L))
  # a data.table without columns has no rows (the one exception to the empty-result convention)
  expect_equal(dim(countTable_fst(dir, "cds", libraries = character(0), type = "data.table")), c(0L, 0L))
})

test_that("appends are atomic, refuse libraries the table has, and a torn file is an error", {
  skip_if_not(all(c("append_rows_fst", "append_columns_fst") %in% getNamespaceExports("fst")))
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se[, 1:3], dir, "mrna", gene_ids = x$genes, chunk_size = 2L)
  countTable_fst_append(dir, "mrna", x$se[, 4:5])
  expect_identical(countTable_fst(dir, "mrna"), x$m)
  expect_true(isTRUE(countTable_fst_index(dir, "mrna", "manifest")$requires_fst_fork))
  # the same libraries again: refused, and the table is untouched
  expect_error(countTable_fst_append(dir, "mrna", x$se[, 4:5]), "already has")
  expect_error(countTable_fst_append(dir, "mrna", x$se[, 5, drop = FALSE]), "already has")
  expect_identical(countTable_fst(dir, "mrna"), x$m)
  expect_equal(countTable_fst_index(dir, "mrna", "manifest")$n_libraries, 5L)
  expect_identical(list.files(dir, all.files = TRUE, no.. = TRUE), "mrna")
  # the same library twice within one append
  dup <- x$se[, c(1, 1)]
  dir2 <- tempfile("ctfst")
  countTable_fst_write(x$se[, 2:5], dir2, "mrna", gene_ids = x$genes, chunk_size = 2L)
  expect_error(countTable_fst_append(dir2, "mrna", dup), "repeat|already has")
  expect_identical(countTable_fst(dir2, "mrna"), x$m[, 2:5])
  # an interrupted append leaves a torn file: an error on read, not a wrong answer
  p <- list.files(file.path(dir, "mrna", "by_gene"), full.names = TRUE)[1]
  con <- file(p, "r+b"); truncate(con, file.size(p) - 20); close(con)
  expect_error(countTable_fst(dir, "mrna", genes = "g1"), "incomplete or changed")
  # the library layout was not touched, so what it returns is still the table's own data;
  # the next time the index is read (a new session) the whole table is refused
  expect_identical(countTable_fst(dir, "mrna", layout = "library"), x$m)
  extra <- x$m[, 1, drop = FALSE]; colnames(extra) <- "RFP_new"
  expect_error(countTable_fst_append(dir, "mrna", extra), "incomplete or changed")
  Sys.setFileTime(file.path(dir, "mrna", "manifest.rds"), Sys.time() + 1)
  expect_error(countTable_fst(dir, "mrna", layout = "library"), "incomplete or changed")
  expect_error(countTable_fst_index(dir, "mrna", "libraries"), "incomplete or changed")
})

test_that("a stale or mismatched fst count table is an error, not a wrong answer", {
  x <- ct_toy()
  qc <- tempfile("QC_STATS"); dir.create(qc)
  save_RDSQS(x$se, file.path(qc, "countTable_cds.qs"))
  countTable_fst_regions(qc, regions = "cds")
  expect_identical(countTable_fst(qc, "cds"), x$m)
  # the source count table is rebuilt, the fst rebuild fails: the old files must not be read
  Sys.sleep(0.05)
  se2 <- x$se; SummarizedExperiment::assay(se2)[1, 1] <- 999L
  save_RDSQS(se2, file.path(qc, "countTable_cds.qs"))
  expect_error(countTable_fst(qc, "cds"), "stale")
  expect_error(countTable_fst(qc, "cds", genes = "g1"), "stale")
  expect_warning(r <- countTable_fst(qc, "cds", allow_stale = TRUE), "stale")
  expect_identical(r, x$m)
  # a rebuild makes it current again
  countTable_fst_regions(qc, regions = "cds")
  expect_identical(countTable_fst(qc, "cds")[1, 1], 999L)
  # the manifest region must match the directory it sits in
  mf <- file.path(qc, "countTable_fst", "cds", "manifest.rds")
  man <- readRDS(mf); man$region <- "mrna"; saveRDS(man, mf)
  expect_error(countTable_fst(qc, "cds"), "region")
})

test_that("NA counts stay missing and the manifest total is honest", {
  m <- matrix(c(1L, NA, 3L, 4L, 5L, 6L), 3L, 2L, dimnames = list(paste0("tx", 1:3), c("a", "b")))
  dir <- tempfile("ctfst")
  man <- countTable_fst_write(m, dir, "cds")
  expect_equal(man$total, sum(m, na.rm = TRUE))
  expect_equal(man$n_missing, 1L)
  r <- countTable_fst(dir, "cds")
  expect_identical(r, m)
  expect_true(is.na(r[2, 1]))
  expect_identical(countTable_fst(dir, "cds", layout = "gene"), m)
  # whole-number doubles with NA: stored as integer, read back as double NA
  md <- m + 0
  dir2 <- tempfile("ctfst")
  man2 <- countTable_fst_write(md, dir2, "cds")
  expect_identical(man2$storage, "integer (from double)")
  expect_identical(countTable_fst(dir2, "cds"), md)
  expect_equal(man2$n_missing, 1L)
  # NaN would not round trip as integer, so such a table stays double
  mn <- md; mn[1, 1] <- NaN
  dir3 <- tempfile("ctfst")
  man3 <- countTable_fst_write(mn, dir3, "cds")
  expect_identical(man3$type, "double")
  expect_identical(countTable_fst(dir3, "cds"), mn)
})

test_that("conflicting gene -> transcript mappings are refused", {
  x <- ct_toy()
  ok <- data.frame(tx_name = rownames(x$m), gene_id = x$genes, stringsAsFactors = FALSE)
  bad <- rbind(ok, data.frame(tx_name = "tx1", gene_id = "gX", stringsAsFactors = FALSE))
  dir <- tempfile("ctfst")
  expect_error(countTable_fst_write(x$m, dir, "cds", gene_ids = bad), "more than one gene")
  expect_error(countTable_fst_write(x$m, dir, "cds",
                                    gene_ids = stats::setNames(c(x$genes, "gX"), c(rownames(x$m), "tx1"))),
               "more than one gene")
  # the same mapping twice is not a conflict
  dir2 <- tempfile("ctfst")
  countTable_fst_write(x$m, dir2, "cds", gene_ids = rbind(ok, ok[1, ]))
  expect_identical(countTable_fst(dir2, "cds", genes = "g1"), x$m[c(2, 7), ])
  # matching by name needs row names
  mm <- x$m; dimnames(mm) <- list(NULL, colnames(x$m))
  expect_error(countTable_fst_write(mm, tempfile("ctfst"), "cds", gene_ids = ok), "no row names")
})

test_that("integer boundary values round trip exactly", {
  mb <- matrix(c(0L, .Machine$integer.max, 1L, 2L), 2L, 2L,
               dimnames = list(c("tx1", "tx2"), c("a", "b")))
  dir <- tempfile("ctfst")
  man <- countTable_fst_write(mb, dir, "cds")
  expect_identical(countTable_fst(dir, "cds"), mb)
  expect_identical(countTable_fst(dir, "cds", layout = "gene"), mb)
  expect_equal(man$total, sum(as.numeric(mb)))
  # doubles outside the integer range stay double
  md <- matrix(c(2^31, 2^40, 0, 1), 2L, 2L, dimnames = dimnames(mb))
  dir2 <- tempfile("ctfst")
  man2 <- countTable_fst_write(md, dir2, "cds")
  expect_identical(man2$type, "double")
  expect_identical(countTable_fst(dir2, "cds"), md)
  expect_identical(countTable_fst(dir2, "cds", transcripts = "tx2"), md[2, , drop = FALSE])
})
