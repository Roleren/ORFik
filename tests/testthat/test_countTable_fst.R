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
  expect_error(countTable_fst(dir, "mrna", libraries = "RFP_r1"), "not found")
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
