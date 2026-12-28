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
  # nothing left behind at the top level but the region entry, the generation store and the
  # (empty) lock file, which is never removed (see .ctfst_lock)
  expect_identical(sort(list.files(dir, all.files = TRUE, no.. = TRUE)),
                   c(".cds.wlock", ".ctfst_gen", "cds"))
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

test_that("countTable_fst_append() is disabled and names the rebuild instead", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se[, 1:3], dir, "mrna", gene_ids = x$genes, chunk_size = 2L)
  new <- x$se[7:1, 4:5]   # rows in another order: a rebuild matches them by name
  expect_error(countTable_fst_append(dir, "mrna", new), "disabled")
  expect_error(countTable_fst_append(dir, "mrna", new), "countTable_fst_write")
  # nothing was touched: adding libraries means rewriting the region from the count table
  expect_identical(countTable_fst(dir, "mrna"), x$m[, 1:3])
  expect_equal(countTable_fst_index(dir, "mrna", "manifest")$n_libraries, 3L)
  countTable_fst_write(x$se[c(7:1), ], dir, "mrna", gene_ids = x$genes[7:1], chunk_size = 2L)
  expect_identical(countTable_fst(dir, "mrna"), x$m[7:1, ])
  expect_identical(countTable_fst(dir, "mrna", layout = "gene"), x$m[7:1, ])
  expect_identical(countTable_fst(dir, "mrna", genes = "g3", libraries = "SRR105"),
                   x$m[6:4, 5, drop = FALSE])
  expect_identical(countTable_fst_index(dir, "mrna", "libraries")$Run, x$se$Run)
  expect_equal(countTable_fst_index(dir, "mrna", "manifest")$n_libraries, 5L)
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

test_that("a truncated file is an error on read, not a wrong answer", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes, chunk_size = 2L)
  expect_identical(countTable_fst(dir, "mrna"), x$m)
  expect_identical(sort(list.files(dir, all.files = TRUE, no.. = TRUE)),
                   c(".ctfst_gen", ".mrna.wlock", "mrna"))
  # a write that was killed leaves a torn file: an error on read, not a wrong answer
  p <- list.files(file.path(dir, "mrna", "by_gene"), full.names = TRUE)[1]
  con <- file(p, "r+b"); truncate(con, file.size(p) - 20); close(con)
  expect_error(countTable_fst(dir, "mrna", genes = "g1"), "incomplete or changed")
  # every read of the region is refused while one of its files does not match the manifest, from
  # a warm index as well as a cold one (a warm read makes the same checks as a cold read)
  expect_error(countTable_fst(dir, "mrna", layout = "library"), "incomplete or changed")
  expect_error(countTable_fst_index(dir, "mrna", "libraries"), "incomplete or changed")
  ORFik:::.ctfst_cache_drop(dir, "mrna")
  expect_error(countTable_fst(dir, "mrna", layout = "library"), "incomplete or changed")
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


# --- round 2: the three findings of the re-review ------------------------------------------------

test_that("the library key of an append must be complete and unique on both sides", {
  # countTable_fst_append() is disabled (see its documentation). The key check an append has to
  # pass before it may write anything is kept and tested here directly: any future append stands
  # or falls with it, and the read path resolves identifiers by the same normalised keys.
  K <- ORFik:::.ctfst_append_key
  libs <- data.table::data.table(colname = c("RFP_r1", "RFP_r2", "RFP_r3"),
                                 fst_name = c("SRR101", "SRR102", "SRR103"),
                                 Run = c("SRR101", "SRR102", "SRR103"))
  # a new library without a Run next to one with a Run: no key covers every library (the mixed
  # case that slipped past the check), and the Run of the one that has it is already in the table
  mixed <- data.table::data.table(colname = c("a", "b"), Run = c("SRR101", NA))
  expect_error(K(libs, mixed), "complete unique key")
  expect_error(K(libs, mixed), "row\\(s\\) 2")
  # an empty Run is as bad as NA
  expect_error(K(libs, data.table::data.table(colname = c("a", "b"), Run = c("SRR900", ""))),
               "no usable Run \\(row\\(s\\) 2\\)")
  # a Run repeated inside one append
  expect_error(K(libs, data.table::data.table(colname = c("a", "b"), Run = c("SRR999", "SRR999"))),
               "repeat Run 'SRR999' \\(row\\(s\\) 1, 2\\)")
  # a library the table already has: the new row and the library it hits are named
  expect_error(K(libs, data.table::data.table(colname = "a", Run = "SRR103")),
               "already has 1 of these libraries \\(Run SRR103: new row 1 = library 3\\)")
  # a table whose own Run column is not a key cannot be appended to at all
  bad <- data.table::copy(libs); bad[, Run := c("SRR1", NA, "SRR1")]
  expect_error(K(bad, data.table::data.table(colname = "a", Run = "SRR9")),
               "libraries of the table have no usable Run")
  # a complete, unique key on both sides passes
  k <- K(libs, data.table::data.table(colname = "a", Run = "SRR104"))
  expect_identical(k$what, "Run"); expect_true(k$use_run)
  expect_identical(k$key_new, "SRR104")
  # no Run column on either side: the column label is the key
  nolibs <- data.table::data.table(colname = c("c1", "c2"), fst_name = c("c1", "c2"))
  expect_identical(K(nolibs, data.table::data.table(colname = "c3"))$what, "column name")
  expect_error(K(nolibs, data.table::data.table(colname = "c2")), "already has")
})

test_that("generations are published with one rename and an interrupted swap is recovered", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes)
  region <- file.path(dir, "mrna")
  gen1 <- Sys.readlink(region)
  expect_true(nzchar(gen1) && startsWith(gen1, file.path(".ctfst_gen", "mrna")))
  expect_identical(countTable_fst(dir, "mrna"), x$m)
  # a second write publishes a new generation and keeps the previous one whole, for readers that
  # resolved it before the swap
  Sys.sleep(0.05)
  countTable_fst_write(x$se[, 1:3], dir, "mrna", gene_ids = x$genes)
  gen2 <- Sys.readlink(region)
  expect_false(identical(gen1, gen2))
  expect_identical(countTable_fst(dir, "mrna"), x$m[, 1:3])
  store <- file.path(dir, ".ctfst_gen", "mrna")
  expect_equal(length(list.files(store)), 2L)
  expect_equal(readRDS(file.path(dir, gen1, "manifest.rds"))$n_libraries, 5L)
  # keep_generations = 1: the old generation goes as soon as the new one is published
  Sys.sleep(0.05)
  countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes, keep_generations = 1L)
  expect_equal(length(list.files(store)), 1L)
  expect_identical(countTable_fst(dir, "mrna"), x$m)

  as_plain <- function(from_dir, gen) {
    # a region directory as tables written before generations have it (and as a tree copied with a
    # tool that follows symlinks): a plain directory, not a link
    p <- tempfile("ctfst"); dir.create(p)
    file.copy(file.path(from_dir, gen), p, recursive = TRUE)
    file.rename(file.path(p, basename(gen)), file.path(p, "mrna"))
    p
  }
  plain <- as_plain(dir, Sys.readlink(region))
  expect_identical(Sys.readlink(file.path(plain, "mrna")), "")
  expect_identical(countTable_fst(plain, "mrna"), x$m)
  # the next write turns it into a generation
  countTable_fst_write(x$se[, 1:2], plain, "mrna", gene_ids = x$genes)
  expect_true(nzchar(Sys.readlink(file.path(plain, "mrna"))))
  expect_identical(countTable_fst(plain, "mrna"), x$m[, 1:2])

  # death between the two renames of that one upgrade: no region directory, a marker left behind.
  # A reader completes the swap, because the new generation was validated before it started.
  crash_at <- function(step) {
    old <- options(ORFik.ctfst_hook = function(s) if (identical(s, step)) stop("killed at ", s))
    on.exit(options(old))
    force(step)
  }
  p2 <- as_plain(dir, Sys.readlink(region))
  old <- options(ORFik.ctfst_hook = function(s) if (identical(s, "moved")) stop("killed at ", s))
  expect_error(countTable_fst_write(x$se[, 1:2], p2, "mrna", gene_ids = x$genes), "killed at moved")
  options(old)
  expect_false(file.exists(file.path(p2, "mrna")))
  expect_true(file.exists(file.path(p2, ".mrna.swap.rds")))
  # a reader reads the pending generation where it lies and changes NOTHING (recovery renames the
  # region entry, and a reader's rename can roll a newer published generation back)
  expect_message(expect_identical(countTable_fst(p2, "mrna"), x$m[, 1:2]),
                 "interrupted swap was not finished")
  expect_true(file.exists(file.path(p2, ".mrna.swap.rds")))
  expect_false(file.exists(file.path(p2, "mrna")))
  expect_true(countTable_fst_recover(p2, "mrna"))
  expect_false(file.exists(file.path(p2, ".mrna.swap.rds")))
  expect_true(nzchar(Sys.readlink(file.path(p2, "mrna"))))
  expect_identical(countTable_fst(p2, "mrna"), x$m[, 1:2])
  expect_false(countTable_fst_recover(p2, "mrna"))   # nothing left to do

  # the same death, but the new generation is not whole: the reader rolls the swap back
  p3 <- as_plain(dir, Sys.readlink(region))
  old <- options(ORFik.ctfst_hook = function(s) if (identical(s, "moved")) stop("killed at ", s))
  expect_error(countTable_fst_write(x$se[, 1:2], p3, "mrna", gene_ids = x$genes), "killed at moved")
  options(old)
  unlink(file.path(p3, readRDS(file.path(p3, ".mrna.swap.rds"))$generation, "manifest.rds"))
  expect_message(expect_identical(countTable_fst(p3, "mrna"), x$m), "interrupted swap")
  expect_true(file.exists(file.path(p3, ".mrna.swap.rds")))
  expect_true(countTable_fst_recover(p3, "mrna"))
  expect_false(file.exists(file.path(p3, ".mrna.swap.rds")))
  expect_identical(countTable_fst(p3, "mrna"), x$m)

  # a death before the marker is written leaves the old table in place, untouched
  p4 <- as_plain(dir, Sys.readlink(region))
  old <- options(ORFik.ctfst_hook = function(s) if (identical(s, "built")) stop("killed at ", s))
  expect_error(countTable_fst_write(x$se[, 1:2], p4, "mrna", gene_ids = x$genes), "killed at built")
  options(old)
  expect_identical(countTable_fst(p4, "mrna"), x$m)
  # and so does a death just before the one rename that publishes a generation
  old <- options(ORFik.ctfst_hook = function(s) if (identical(s, "link")) stop("killed at ", s))
  expect_error(countTable_fst_write(x$se[, 1:3], dir, "mrna", gene_ids = x$genes), "killed at link")
  options(old)
  expect_identical(countTable_fst(dir, "mrna"), x$m)
})

test_that("a file replaced by another of the same size is an error, not counts of other libraries", {
  x <- ct_toy()
  dir <- tempfile("ctfst"); dir2 <- tempfile("ctfst")
  countTable_fst_write(x$m, dir, "cds", gene_ids = x$genes, compress = 0)
  countTable_fst_write(x$m[, 5:1], dir2, "cds", gene_ids = x$genes, compress = 0)
  man <- countTable_fst_index(dir, "cds", "manifest")
  expect_true(all(c("file", "size", "md5", "fp", "xx", "xxfp") %in% names(man$files)))
  expect_false(anyNA(man$files$md5)); expect_false(anyNA(man$files$fp))
  expect_false(anyNA(man$files$xx)); expect_false(anyNA(man$files$xxfp))
  rel <- file.path("by_gene", "part00001.fst")
  src <- file.path(dir2, Sys.readlink(file.path(dir2, "cds")), rel)
  dst <- file.path(dir, Sys.readlink(file.path(dir, "cds")), rel)
  expect_identical(file.size(src), file.size(dst))
  expect_true(file.copy(src, dst, overwrite = TRUE, copy.date = TRUE))
  expect_error(countTable_fst(dir, "cds", layout = "gene"), "holds other data")
  expect_error(countTable_fst(dir, "cds", layout = "gene", integrity = "full"), "holds other data")
  # every level sees it now: the head/tail digest of every file that is opened is checked
  # whatever the level, so integrity = "size" is an error here too (it used to return the
  # counts of the other table)
  expect_error(countTable_fst(dir, "cds", layout = "gene", integrity = "size"), "holds other data")
  expect_error(countTable_fst_verify(dir, "cds"), "do not match its manifest")
  res <- countTable_fst_verify(dir, "cds", error = FALSE)
  expect_false(res$content_ok[res$file == rel])
  expect_true(all(res$content_ok[res$file != rel]))
  expect_true(all(res$size_ok))
  # a healthy table passes at every level
  expect_true(all(countTable_fst_verify(dir2, "cds")$content_ok))
  expect_true(all(countTable_fst_verify(dir2, "cds", integrity = "fingerprint")$content_ok))
  expect_identical(countTable_fst(dir2, "cds", integrity = "full"), x$m[, 5:1])
  # a manifest that does not describe every file is refused, at every level: there is no
  # "written before digests existed" table to read on sizes alone any more
  gen <- file.path(dir2, Sys.readlink(file.path(dir2, "cds")))
  mf <- readRDS(file.path(gen, "manifest.rds"))
  mf$files$md5 <- NULL; mf$files$fp <- NULL
  saveRDS(mf, file.path(gen, "manifest.rds"))
  ORFik:::.ctfst_cache_drop(dir2, "cds")
  expect_error(countTable_fst(dir2, "cds"), "records no md5")
  expect_error(countTable_fst(dir2, "cds", integrity = "size"), "records no md5")
  expect_error(countTable_fst_verify(dir2, "cds"), "records no md5")
})

test_that("the writer lock is one flock(2) on a file, with nothing stale to take over", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$m, dir, "mrna")
  lock <- file.path(dir, ".mrna.wlock")
  expect_true(file.exists(lock)); expect_false(dir.exists(lock))
  # a live owner blocks and is named, and no age makes it stale (the kernel owns that question)
  held <- ORFik:::.ctfst_lock(dir, "mrna", op = "append")
  expect_identical(held$mode, "flock")
  expect_error(ORFik:::.ctfst_lock(dir, "mrna", timeout = 1), "Another process is writing")
  Sys.setFileTime(lock, Sys.time() - 7200)
  expect_error(ORFik:::.ctfst_lock(dir, "mrna", timeout = 1), "Another process is writing")
  expect_true(ORFik:::.ctfst_unlock(held))
  # the lock file stays behind and is not a lock: the next writer just takes it
  expect_true(file.exists(lock))
  again <- ORFik:::.ctfst_lock(dir, "mrna")
  expect_identical(again$mode, "flock")
  expect_true(ORFik:::.ctfst_unlock(again))
  countTable_fst_write(x$m[, 1:2], dir, "mrna")
  expect_identical(countTable_fst(dir, "mrna"), x$m[, 1:2])
})

# --- round 3: append certifies nothing it has not verified, recovery and locking --------------

# The package source, so a child process can load exactly this code (not the installed ORFik)
ct_pkg_dir <- function() {
  for (p in c(file.path(getwd(), "..", ".."), getwd(), file.path(getwd(), ".."))) {
    d <- file.path(p, "DESCRIPTION")
    if (file.exists(d) && any(grepl("^Package:\\s*ORFik\\s*$", readLines(d, warn = FALSE))))
      return(normalizePath(p))
  }
  NULL
}

ct_run_child <- function(lines, args = character()) {
  f <- tempfile(fileext = ".R"); writeLines(lines, f)
  out <- tempfile(fileext = ".log")
  system2("Rscript", c(shQuote(f), args), stdout = out, stderr = out, wait = FALSE)
  list(out = out, script = f)
}

ct_wait_file <- function(path, timeout = 90) {
  t0 <- Sys.time()
  while (!file.exists(path)) {
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > timeout) return(FALSE)
    Sys.sleep(0.1)
  }
  TRUE
}

ct_plain_copy <- function(region_dir) {
  p <- tempfile("ctfst"); dir.create(p)
  stopifnot(system2("cp", c("-RL", shQuote(region_dir), shQuote(p))) == 0L)
  p
}

test_that("a table that fails verification is refused by every write path", {
  x <- ct_toy()
  dir <- tempfile("ctfst"); dir2 <- tempfile("ctfst")
  countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes, compress = 0)
  countTable_fst_write(x$se[, 5:1], dir2, "mrna", gene_ids = x$genes, compress = 0)
  rel <- file.path("by_gene", "part00001.fst")
  src <- file.path(dir2, Sys.readlink(file.path(dir2, "mrna")), rel)
  dst <- file.path(dir, Sys.readlink(file.path(dir, "mrna")), rel)
  expect_identical(file.size(src), file.size(dst))
  expect_true(file.copy(src, dst, overwrite = TRUE, copy.date = TRUE))
  expect_error(countTable_fst_verify(dir, "mrna"), "do not match its manifest")
  new_lib <- x$se[, 1, drop = FALSE]
  SummarizedExperiment::colData(new_lib)$Run <- "SRR999"
  # an append used to succeed here and its new manifest then certified the swapped file. There is
  # no append any more: the only way to change a table is to write the whole region.
  expect_error(countTable_fst_append(dir, "mrna", new_lib), "disabled")
  expect_error(countTable_fst_append(dir, "mrna", new_lib, verify = "none"), "disabled")
  expect_error(countTable_fst_append(dir, "mrna", new_lib, verify = "size"), "disabled")
  expect_equal(countTable_fst_index(dir, "mrna", "manifest")$n_libraries, 5L)
  expect_error(countTable_fst_verify(dir, "mrna"), "do not match its manifest")
  # a rewrite of the region replaces the corrupt generation, and it verifies clean afterwards
  countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes, compress = 0)
  expect_true(all(countTable_fst_verify(dir, "mrna")$content_ok))
  expect_identical(countTable_fst(dir, "mrna", integrity = "full"), x$m)
  # a manifest without digests is not read at all (it used to be read on sizes alone, and a
  # swapped libraries.fst then returned another library's counts at integrity = "full")
  gen <- file.path(dir2, Sys.readlink(file.path(dir2, "mrna")))
  mf <- readRDS(file.path(gen, "manifest.rds")); mf$files$md5 <- NULL; mf$files$fp <- NULL
  saveRDS(mf, file.path(gen, "manifest.rds"))
  ORFik:::.ctfst_cache_drop(dir2, "mrna")
  expect_error(countTable_fst_verify(dir2, "mrna"), "records no md5")
  expect_error(countTable_fst_verify(dir2, "mrna", integrity = "partial"), "records no md5")
  expect_error(countTable_fst(dir2, "mrna"), "records no md5")
  expect_error(countTable_fst(dir2, "mrna", integrity = "size"), "records no md5")
  expect_error(countTable_fst_index(dir2, "mrna", "libraries"), "records no md5")
})

test_that("integrity = 'full' covers the index files, and 'partial' says what it left out", {
  n <- 20000L
  mm <- matrix(rep(seq_len(n), each = 4L), 4L, n,
               dimnames = list(sprintf("tx%02d", 1:4), sprintf("R%06d", seq_len(n))))
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = mm),
          colData = S4Vectors::DataFrame(Run = colnames(mm)))
  a <- tempfile("ctfst"); b <- tempfile("ctfst")
  countTable_fst_write(se, a, "mrna", compress = 0, validate = FALSE)
  countTable_fst_write(se, b, "mrna", compress = 0, validate = FALSE)
  ga <- file.path(a, Sys.readlink(file.path(a, "mrna")), "libraries.fst")
  # the fst names of two libraries swapped: the same strings, so the same file size, and the
  # difference lies well past the first 256 KiB
  swapped <- tempfile(fileext = ".fst")
  la <- fst::read_fst(ga, as.data.table = TRUE)
  f2 <- la$fst_name; f2[15000:15001] <- f2[15001:15000]
  la[, fst_name := f2]; fst::write_fst(la, swapped, compress = 0)
  expect_identical(file.size(ga), file.size(swapped))
  expect_gt(file.size(ga), sum(ORFik:::.CTFST_FP))
  # the partial level literally cannot tell them apart
  expect_identical(ORFik:::.ctfst_fingerprint(ga), ORFik:::.ctfst_fingerprint(swapped))
  expect_false(identical(unname(tools::md5sum(ga)), unname(tools::md5sum(swapped))))
  expect_true(file.copy(swapped, ga, overwrite = TRUE, copy.date = TRUE))
  # "size" sees it too: the index files are hashed WHOLE on every open, at every level (this
  # read used to return the counts of library 15001)
  expect_error(countTable_fst(a, "mrna", libraries = 15000L, integrity = "size"), "holds other data")
  # "full" catches it, also when a weaker read already cached the index
  expect_error(countTable_fst(a, "mrna", libraries = 15000L, integrity = "full"), "holds other data")
  expect_error(countTable_fst(a, "mrna", libraries = 15000L, integrity = "full"), "holds other data")
  # the index files are hashed whole when the index is parsed, so a verification of a table
  # whose libraries.fst was replaced stops there, naming that file
  expect_error(countTable_fst_verify(a, "mrna"), "holds other data")
  # and the report says how much each level hashed
  vp <- countTable_fst_verify(b, "mrna", integrity = "partial", error = FALSE)
  vf <- countTable_fst_verify(b, "mrna", integrity = "full", error = FALSE)
  expect_true(all(vp$checked_bytes <= vp$size))
  expect_true(any(vp$checked_bytes < vp$size))
  expect_equal(vf$checked_bytes, vf$size)
  expect_equal(countTable_fst_verify(b, "mrna", integrity = "size", error = FALSE)$checked_bytes,
               rep(0, nrow(vf)))
})

test_that("a reader never recovers, and a recovery cannot roll back a published write", {
  pkg <- ct_pkg_dir()
  skip_if(is.null(pkg), "package source not found")
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$m, dir, "mrna", gene_ids = x$genes)
  p <- ct_plain_copy(file.path(dir, "mrna"))
  old <- options(ORFik.ctfst_hook = function(s) if (identical(s, "moved")) stop("killed at ", s))
  expect_error(countTable_fst_write(x$m[, 1:2], p, "mrna", gene_ids = x$genes), "killed at moved")
  options(old)
  expect_false(file.exists(file.path(p, "mrna")))
  ready <- tempfile()
  # a child pauses inside its recovery, holding the writer lock, while THIS process publishes
  child <- ct_run_child(c(
    "a <- commandArgs(TRUE)",
    "suppressMessages(devtools::load_all(a[1], quiet = TRUE))",
    "data.table::setDTthreads(2)",
    "options(ORFik.ctfst_hook = function(s) if (identical(s, 'recover_before_rename')) {",
    "  cat(Sys.getpid(), file = a[3]); Sys.sleep(as.numeric(a[4])) })",
    "cat('recovered:', ORFik::countTable_fst_recover(a[2], 'mrna'), '\n')"),
    c(shQuote(pkg), shQuote(p), shQuote(ready), "8"))
  expect_true(ct_wait_file(ready, 120))
  t0 <- Sys.time()
  countTable_fst_write(x$m[, 1:3], p, "mrna", gene_ids = x$genes)
  waited <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  expect_gt(waited, 1)                       # it waited for the recovery's lock
  expect_identical(countTable_fst(p, "mrna"), x$m[, 1:3])   # the published write stands
  expect_false(file.exists(file.path(p, ".mrna.swap.rds")))
  Sys.sleep(1)
  expect_identical(countTable_fst(p, "mrna"), x$m[, 1:3])   # and the recovery did not undo it
  expect_true(any(grepl("recovered:", readLines(child$out, warn = FALSE))))
})

test_that("the writer lock is a real OS lock: one holder, released when the owner is killed", {
  pkg <- ct_pkg_dir()
  skip_if(is.null(pkg), "package source not found")
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$m, dir, "mrna")
  lock <- file.path(dir, ".mrna.wlock")
  ready <- tempfile()
  child <- ct_run_child(c(
    "a <- commandArgs(TRUE)",
    "suppressMessages(devtools::load_all(a[1], quiet = TRUE))",
    "l <- ORFik:::.ctfst_lock(a[2], 'mrna', op = 'hold')",
    "cat(Sys.getpid(), file = a[3])",
    "Sys.sleep(as.numeric(a[4])); ORFik:::.ctfst_unlock(l)"),
    c(shQuote(pkg), shQuote(dir), shQuote(ready), "120"))
  expect_true(ct_wait_file(ready, 120))
  pid <- as.integer(readLines(ready, warn = FALSE)[1])
  # however old the lock looks, a LIVE owner is never displaced (an hour-long write used to be)
  Sys.setFileTime(lock, Sys.time() - 7200)
  expect_error(ORFik:::.ctfst_lock(dir, "mrna", timeout = 1), "Another process is writing")
  expect_error(ORFik:::.ctfst_lock(dir, "mrna", timeout = 1), "Another process is writing")
  # kill the holder: the kernel releases the lock, so the next writer gets it at once
  tools::pskill(pid, tools::SIGKILL)
  Sys.sleep(1)
  l <- ORFik:::.ctfst_lock(dir, "mrna", timeout = 30)
  expect_identical(l$mode, "flock")
  expect_true(ORFik:::.ctfst_unlock(l))
  countTable_fst_write(x$m[, 1:2], dir, "mrna")
  expect_identical(countTable_fst(dir, "mrna"), x$m[, 1:2])
})

test_that("library keys are normalised, and a label that shadows a Run is refused", {
  # the checks of the (disabled) append, tested directly; see the key test above
  K <- ORFik:::.ctfst_append_key; S <- ORFik:::.ctfst_check_shadowing
  libs <- data.table::data.table(colname = c("lib_X", "lib_Y", "lib_Z"),
                                 fst_name = c("X", "Y", "Z"), Run = c("X", "Y", "Z"))
  one <- function(run, label = paste0("lib_", run))
    data.table::data.table(colname = label, fst_name = label, Run = run)
  # a space, a padded key and the words that stand for a missing value are not new libraries
  for (r in c(" ", "   ", "NA", "na", "NULL", "n/a", "\u00a0"))
    expect_error(K(libs, one(r)), "no usable Run", label = r)
  # the same key written with padding, in another case, with a trailing dot or in another Unicode
  # form is the library the table already has, never a new one
  expect_error(K(libs, one("X ")), "already has 1 of these libraries")
  expect_error(K(libs, one(" X")), "already has 1 of these libraries")
  expect_error(K(libs, one("X\u00a0")), "already has 1 of these libraries")
  for (r in c("x", "X.", "X..", "\uff38"))
    expect_error(K(libs, one(r)), "only in case, spacing, trailing dots or Unicode form", label = r)
  acc <- data.table::copy(libs); acc[, Run := c("caf\u00e9", "Y", "Z")]
  expect_error(K(acc, one("cafe\u0301")), "only in case, spacing, trailing dots or Unicode form")
  expect_error(K(acc, one("CAF\u00c9")), "only in case, spacing, trailing dots or Unicode form")
  # two new libraries whose keys differ only in such a way are refused as well
  expect_error(K(libs, data.table::data.table(colname = c("a", "b"), Run = c("W", "w"))),
               "only in case, spacing, trailing dots or Unicode form")
  # a column label that is another library's Run would shadow it, in any case or form
  expect_error(S(libs, one("Q", label = "X")), "name two libraries")
  expect_error(S(libs, one("Q", label = "x")), "name two libraries")
  expect_error(S(libs, one("Q", label = "X.")), "name two libraries")
  # and a new library's Run that is an existing column label shadows that one
  expect_error(S(libs, one("lib_Y")), "name two libraries")
  expect_error(S(libs, one("LIB_Y")), "name two libraries")
  # an honest new library passes both
  expect_silent(K(libs, one("W")))
  expect_true(S(libs, one("W")))
  # the same strings are refused as identifiers of a read
  x <- ct_toy(n_lib = 3L)
  dir <- tempfile("ctfst")
  se <- x$se
  SummarizedExperiment::colData(se)$Run <- c("X", "Y", "Z")
  countTable_fst_write(se, dir, "mrna", gene_ids = x$genes)
  expect_identical(countTable_fst(dir, "mrna", libraries = "X"), x$m[, 1, drop = FALSE])
  expect_error(countTable_fst(dir, "mrna", libraries = "X "), "cannot name a library")
  expect_error(countTable_fst(dir, "mrna", libraries = "X\u00a0"), "cannot name a library")
  expect_error(countTable_fst(dir, "mrna", libraries = "NA"), "cannot name a library")
  expect_error(countTable_fst(dir, "mrna", libraries = "x"), "not found")
})

test_that("orphan build directories are pruned and a region entry stays in its own store", {
  x <- ct_toy()
  dir <- tempfile("ctfst"); dir2 <- tempfile("ctfst")
  countTable_fst_write(x$m, dir, "mrna", gene_ids = x$genes)
  store <- file.path(dir, ".ctfst_gen", "mrna")
  orphan <- file.path(store, ".build-20200101000000.000-1")
  dir.create(orphan); writeLines("x", file.path(orphan, "junk"))
  Sys.setFileTime(orphan, Sys.time() - 2 * 86400)
  # hidden directories were invisible to the pruning, so they accumulated for ever
  expect_true(dir.exists(orphan))
  countTable_fst_write(x$m[, 1:2], dir, "mrna", gene_ids = x$genes)
  expect_false(dir.exists(orphan))
  expect_identical(countTable_fst(dir, "mrna"), x$m[, 1:2])
  # a region entry that points into another table's generation store is an error, not that table
  countTable_fst_write(x$m * 100L, dir2, "mrna", gene_ids = x$genes)
  g2 <- Sys.readlink(file.path(dir2, "mrna"))
  unlink(file.path(dir, "mrna"))
  expect_true(file.symlink(file.path("..", basename(dir2), g2), file.path(dir, "mrna")))
  expect_error(countTable_fst(dir, "mrna"), "not in its own generation store")
  # a generation directory put back under another name is an error too
  renamed <- file.path(dir2, ".ctfst_gen", "mrna", "20991231235959.000-1")
  expect_true(file.rename(file.path(dir2, g2), renamed))
  unlink(file.path(dir2, "mrna"))
  expect_true(file.symlink(file.path(".ctfst_gen", "mrna", basename(renamed)),
                           file.path(dir2, "mrna")))
  expect_error(countTable_fst(dir2, "mrna"), "not the generation its manifest names")
})


# --- round 4: a cached index can never outlive its bytes, an incomplete digest set is an error,
# and a region entry that leaves its own store is refused everywhere ----------------------------

test_that("a repaired file is read again, and a failed verification leaves no parse behind", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes, compress = 0)
  f <- file.path(dir, "mrna", "libraries.fst")
  backup <- tempfile(fileext = ".fst")
  expect_true(file.copy(f, backup))
  libs <- fst::read_fst(f, as.data.table = TRUE)
  swapped <- data.table::copy(libs); swapped[, fst_name := rev(libs$fst_name)]
  fst::write_fst(swapped, f, compress = 0)
  expect_identical(file.size(f), file.size(backup))
  # The verification rejects it, and must not leave the parse of the swapped file in the index
  # cache: that parse used to answer every later read in the session, so after the file was
  # restored library SRR101 still returned library SRR105's counts and a verification said 0 bad.
  expect_error(countTable_fst_verify(dir, "mrna"), "holds other data")
  expect_true(file.copy(backup, f, overwrite = TRUE))
  expect_true(all(countTable_fst_verify(dir, "mrna")$content_ok))
  expect_identical(countTable_fst_index(dir, "mrna", "libraries")$fst_name, x$se$Run)
  expect_identical(countTable_fst(dir, "mrna", integrity = "full"), x$m)
  expect_identical(countTable_fst(dir, "mrna", libraries = "SRR101", integrity = "full"),
                   x$m[, 1, drop = FALSE])
  expect_identical(countTable_fst(dir, "mrna", libraries = "SRR101", layout = "gene"),
                   x$m[, 1, drop = FALSE])
  # the same through a read instead of a verification: no level answers from the swapped file,
  # and the read after the repair is right again even when the restored file has the same size
  # and mtime as the swapped one (the cache is keyed on the CONTENT of the index files)
  fst::write_fst(swapped, f, compress = 0)
  tm <- as.POSIXct(1700000000, origin = "1970-01-01")
  Sys.setFileTime(f, tm)
  expect_error(countTable_fst(dir, "mrna", libraries = 1L, integrity = "size"), "holds other data")
  expect_true(file.copy(backup, f, overwrite = TRUE))
  Sys.setFileTime(f, tm)   # same size AND the very same mtime as the swapped file
  expect_identical(countTable_fst(dir, "mrna", libraries = 1L, integrity = "size"),
                   x$m[, 1, drop = FALSE])
  # and a cached index is never served for index files that changed: at "full" it is an error
  fst::write_fst(swapped, f, compress = 0)
  expect_error(countTable_fst(dir, "mrna", libraries = 1L, integrity = "full"), "holds other data")
  expect_error(countTable_fst(dir, "mrna", libraries = 1L, integrity = "partial"), "holds other data")
})

test_that("a manifest with digests for only some files is a hard error everywhere", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes, chunk_size = 3L, compress = 0)
  gen <- file.path(dir, Sys.readlink(file.path(dir, "mrna")))
  rel <- file.path("by_gene", "part00001.fst")
  p <- file.path(gen, rel)
  z <- fst::read_fst(p, as.data.table = TRUE)
  fst::write_fst(z[rev(seq_len(nrow(z)))], p, compress = 0)   # same size, other content
  mf <- readRDS(file.path(gen, "manifest.rds"))
  mf$files$md5[mf$files$file == rel] <- NA_character_
  saveRDS(mf, file.path(gen, "manifest.rds"))
  # "full" used to credit the unhashed file, report 100% of the bytes hashed and 0 bad, and an
  # append over it then certified the reversed counts
  calls <- list(function() countTable_fst(dir, "mrna"),
                function() countTable_fst(dir, "mrna", layout = "gene"),
                function() countTable_fst(dir, "mrna", integrity = "size"),
                function() countTable_fst(dir, "mrna", integrity = "full"),
                function() countTable_fst_index(dir, "mrna", "libraries"),
                function() countTable_fst_verify(dir, "mrna"),
                function() countTable_fst_verify(dir, "mrna", error = FALSE),
                function() countTable_fst_verify(dir, "mrna", integrity = "size", error = FALSE))
  for (f in calls) expect_error(f(), "records no md5 for 1 of its")
  # a missing fingerprint is refused the same way
  dir2 <- tempfile("ctfst")
  countTable_fst_write(x$se, dir2, "mrna", gene_ids = x$genes, compress = 0)
  gen2 <- file.path(dir2, Sys.readlink(file.path(dir2, "mrna")))
  mf2 <- readRDS(file.path(gen2, "manifest.rds"))
  mf2$files$fp[1] <- NA_character_
  saveRDS(mf2, file.path(gen2, "manifest.rds"))
  expect_error(countTable_fst(dir2, "mrna"), "records no fp for 1 of its")
  expect_error(countTable_fst_verify(dir2, "mrna"), "records no fp for 1 of its")
})

test_that("a region entry that leaves its own generation store is an error in every path", {
  x <- ct_toy()
  dir <- tempfile("ctfst"); dir.create(dir)
  src <- tempfile("ctfst")
  countTable_fst_write(x$m * 100L, src, "mrna", gene_ids = x$genes)
  # a generation copied out of its store, with the region entry of another table pointing at it:
  # it was read as that table and returned these counts (101 instead of 1)
  outside <- tempfile("ctfst_outside"); dir.create(outside)
  expect_equal(system2("cp", c("-RL", shQuote(file.path(src, "mrna")),
                               shQuote(file.path(outside, "copy")))), 0L)
  expect_true(file.symlink(file.path(outside, "copy"), file.path(dir, "mrna")))
  for (f in list(function() countTable_fst(dir, "mrna"),
                 function() countTable_fst(dir, "mrna", integrity = "size"),
                 function() countTable_fst(dir, "mrna", integrity = "full"),
                 function() countTable_fst(dir, "mrna", layout = "gene"),
                 function() countTable_fst_index(dir, "mrna", "libraries"),
                 function() countTable_fst_verify(dir, "mrna")))
    expect_error(f(), "not in its own generation store")
  # a relative link to the same place is no different
  unlink(file.path(dir, "mrna"))
  expect_true(file.symlink(file.path("..", basename(outside), "copy"), file.path(dir, "mrna")))
  expect_error(countTable_fst(dir, "mrna"), "not in its own generation store")
  # a swap marker that names a generation outside the region's own store is ignored, never
  # renamed into the region entry (that would publish another table's data as this one)
  live <- tempfile("ctfst")
  countTable_fst_write(x$m, live, "mrna", gene_ids = x$genes)
  marker <- file.path(live, ".mrna.swap.rds")
  saveRDS(list(format = "ORFik countTable_fst swap", region = "mrna",
               generation = file.path("..", basename(outside), "copy"),
               legacy = NULL, link = TRUE, pid = Sys.getpid()), marker)
  unlink(file.path(live, "mrna"))
  expect_error(countTable_fst(live, "mrna"), "interrupted swap")
  expect_warning(expect_false(countTable_fst_recover(live, "mrna")), "outside")
  expect_true(file.exists(marker))
  expect_false(file.exists(file.path(live, "mrna")))
  # a plain region directory is the table itself (a table written before generations existed, or
  # a tree copied with a tool that follows symlinks) and is still read and verified
  plain <- ct_plain_copy(file.path(src, "mrna"))
  expect_identical(countTable_fst(plain, "mrna"), x$m * 100L)
  expect_identical(countTable_fst(plain, "mrna", integrity = "full"), x$m * 100L)
  expect_true(all(countTable_fst_verify(plain, "mrna")$content_ok))
  expect_identical(Sys.readlink(file.path(plain, "mrna")), "")
})

test_that("the index cache is keyed on the content of the index files, not on their metadata", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes, compress = 0)
  f <- file.path(dir, "mrna", "libraries.fst")
  backup <- tempfile(fileext = ".fst"); expect_true(file.copy(f, backup))
  libs <- fst::read_fst(f, as.data.table = TRUE)
  swapped <- data.table::copy(libs); swapped[, fst_name := rev(libs$fst_name)]
  tm <- as.POSIXct(1700000000, origin = "1970-01-01")
  fst::write_fst(swapped, f, compress = 0); Sys.setFileTime(f, tm)
  expect_identical(file.size(f), file.size(backup))
  expect_error(countTable_fst(dir, "mrna", integrity = "size"), "holds other data")
  expect_error(countTable_fst(dir, "mrna", integrity = "full"), "holds other data")
  # restored with the SAME size and the SAME mtime: a cache keyed on those could not tell the
  # two apart and kept answering from the swapped parse (library SRR101 returned SRR105's
  # counts, at integrity = "full", for the rest of the session)
  expect_true(file.copy(backup, f, overwrite = TRUE)); Sys.setFileTime(f, tm)
  expect_identical(countTable_fst(dir, "mrna", integrity = "full"), x$m)
  expect_identical(countTable_fst(dir, "mrna", layout = "gene"), x$m)
  expect_identical(countTable_fst_index(dir, "mrna", "libraries")$fst_name, x$se$Run)
  # the same for transcripts.fst
  ft <- file.path(dir, "mrna", "transcripts.fst")
  bt <- tempfile(fileext = ".fst"); expect_true(file.copy(ft, bt))
  tx <- fst::read_fst(ft, as.data.table = TRUE)
  st <- data.table::copy(tx); st[, fst_name := rev(tx$fst_name)]
  fst::write_fst(st, ft, compress = 0); Sys.setFileTime(ft, tm)
  expect_identical(file.size(ft), file.size(bt))
  expect_error(countTable_fst(dir, "mrna", genes = "g1", integrity = "size"), "holds other data")
  expect_true(file.copy(bt, ft, overwrite = TRUE)); Sys.setFileTime(ft, tm)
  expect_identical(countTable_fst(dir, "mrna", genes = "g1", layout = "gene"), x$m[c(2, 7), ])
  # one cache entry for this region, however many parses it took
  keys <- ls(ORFik:::.ctfst_cache)
  expect_equal(sum(startsWith(keys, paste(normalizePath(dir), "mrna", "", sep = "\x1f"))), 1L)
})

test_that("the manifest names exactly the files that are there, in both directions", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes, compress = 0)
  gen <- file.path(dir, Sys.readlink(file.path(dir, "mrna")))
  mf <- file.path(gen, "manifest.rds"); man <- readRDS(mf)
  # a row removed from the files table: the file it described was then read unchecked at every
  # level (a swapped libraries.fst returned another library's counts) and
  # countTable_fst_verify(integrity = "full") reported the other 3 files as "verified, 0 bad"
  man2 <- man; man2$files <- man2$files[man2$files$file != "libraries.fst", , drop = FALSE]
  saveRDS(man2, mf); ORFik:::.ctfst_cache_drop(dir, "mrna")
  for (lvl in c("size", "partial", "full"))
    expect_error(countTable_fst(dir, "mrna", integrity = lvl), "not the set of files")
  expect_error(countTable_fst_verify(dir, "mrna"), "not the set of files")
  expect_error(countTable_fst_index(dir, "mrna", "libraries"), "not the set of files")
  # a file the manifest does not name is an error too, and from a warm index as well (it used to
  # be a warning, which is what let the removed row pass as "verified")
  saveRDS(man, mf); ORFik:::.ctfst_cache_drop(dir, "mrna")
  expect_identical(countTable_fst(dir, "mrna"), x$m)
  writeLines("not ours", file.path(gen, "stray.fst"))
  expect_error(countTable_fst(dir, "mrna"), "not the set of files")
  expect_error(countTable_fst_verify(dir, "mrna"), "not the set of files")
  unlink(file.path(gen, "stray.fst"))
  expect_identical(countTable_fst(dir, "mrna"), x$m)
})

test_that("a foreign generation in the store is refused whatever it is named", {
  x <- ct_toy()
  src <- tempfile("ctfst"); countTable_fst_write(x$m * 100L, src, "mrna", gene_ids = x$genes)
  dir <- tempfile("ctfst"); countTable_fst_write(x$m, dir, "mrna", gene_ids = x$genes)
  store <- file.path(dir, ".ctfst_gen", "mrna")
  # "legacy-" used to be an exception, so a foreign generation under that name returned the other
  # table's counts (101 instead of 1) and countTable_fst_verify() passed on it, 4 files, 0 bad
  for (nm in c("wrong", "legacy-wrong", "legacy-20261228010101.000-1")) {
    target <- file.path(store, nm)
    expect_equal(system2("cp", c("-RL", shQuote(file.path(src, "mrna")), shQuote(target))), 0L)
    unlink(file.path(dir, "mrna"))
    expect_true(file.symlink(file.path(".ctfst_gen", "mrna", nm), file.path(dir, "mrna")))
    ORFik:::.ctfst_cache_drop(dir, "mrna")
    expect_error(countTable_fst(dir, "mrna"), "not the generation its manifest names")
    expect_error(countTable_fst_verify(dir, "mrna"), "not the generation its manifest names")
    unlink(target, recursive = TRUE)
  }
})

test_that("a source replaced in place is stale, not fresh", {
  x <- ct_toy()
  qs <- tempfile(fileext = ".rds")
  saveRDS(x$m, qs, compress = FALSE)
  dir <- tempfile("ctfst")
  man <- countTable_fst_write(qs, dir, "mrna", gene_ids = x$genes)
  expect_identical(man$source$measured, "read by the writer")
  expect_false(is.na(man$source$xxfp))
  expect_identical(countTable_fst(dir, "mrna"), x$m)
  # replaced in place, with the size and mtime put back: a check of size and mtime alone called
  # the table fresh and served the counts of the table that is no longer there
  info <- file.info(qs, extra_cols = FALSE)
  saveRDS(x$m * 100L, qs, compress = FALSE)
  expect_equal(file.size(qs), as.numeric(info$size))
  Sys.setFileTime(qs, info$mtime)
  ORFik:::.ctfst_cache_drop(dir, "mrna")
  expect_error(countTable_fst(dir, "mrna"), "is stale")
  expect_warning(expect_identical(countTable_fst(dir, "mrna", allow_stale = TRUE), x$m), "is stale")
  # a table written from a table in memory says that its source record is only a record
  dir2 <- tempfile("ctfst")
  man2 <- countTable_fst_write(x$m, dir2, "mrna", gene_ids = x$genes, source = qs)
  expect_identical(man2$source$measured, "recorded only")
})

test_that("a table of an older format version is rebuilt, not read on fewer checks", {
  x <- ct_toy()
  dir <- tempfile("ctfst")
  countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes)
  expect_equal(countTable_fst_version(), 2L)
  gen <- file.path(dir, Sys.readlink(file.path(dir, "mrna")))
  mf <- file.path(gen, "manifest.rds"); man <- readRDS(mf)
  expect_equal(man$version, 2L)
  man$version <- 1L; saveRDS(man, mf)
  ORFik:::.ctfst_cache_drop(dir, "mrna")
  expect_error(countTable_fst(dir, "mrna"), "format version 1")
  expect_error(countTable_fst_index(dir, "mrna", "manifest"), "format version 1")
  expect_error(countTable_fst_verify(dir, "mrna"), "format version 1")
})


test_that("a byte changed in the middle of a file is an error at every level", {
  # fst does not notice such a change: 25 of 25 single-byte flips in the middle of an fst file
  # (compress 50 and 0) were read back without an error and gave different values, and a
  # head/tail digest cannot see them either (logs/round5_fstbits.log of the review)
  n_tx <- 600L; n_lib <- 600L   # 1.4 MB uncompressed: the middle lies outside the head/tail blocks
  m <- matrix(seq_len(n_tx * n_lib), n_tx, n_lib,
              dimnames = list(sprintf("tx%04d", seq_len(n_tx)), sprintf("R%04d", seq_len(n_lib))))
  dir <- tempfile("ctfst")
  countTable_fst_write(m, dir, "mrna", gene_ids = rownames(m), compress = 0)
  gen <- normalizePath(file.path(dir, Sys.readlink(file.path(dir, "mrna"))))
  bl <- file.path(gen, "by_library.fst")
  expect_gt(file.size(bl), sum(ORFik:::.CTFST_FP))
  backup <- tempfile(fileext = ".fst"); expect_true(file.copy(bl, backup))
  b <- readBin(bl, "raw", n = file.size(bl)); at <- as.integer(file.size(bl) / 2)
  b[at] <- as.raw(bitwXor(as.integer(b[at]), 1L)); writeBin(b, bl)
  expect_identical(file.size(bl), file.size(backup))
  # the first and last blocks are untouched: a head/tail digest says the file is fine
  expect_identical(ORFik:::.ctfst_xx_fp(bl), ORFik:::.ctfst_xx_fp(backup))
  ORFik:::.ctfst_cache_drop(dir, "mrna")
  for (lvl in c("size", "partial", "full"))
    expect_error(countTable_fst(dir, "mrna", layout = "library", integrity = lvl),
                 "holds other data")
  v <- countTable_fst_verify(dir, "mrna", integrity = "size", error = FALSE)
  expect_false(v$xx_ok[v$file == "by_library.fst"])
  expect_true(all(v$xx_ok[v$file != "by_library.fst"]))
  expect_error(countTable_fst_verify(dir, "mrna", integrity = "size"), "do not match its manifest")
  expect_true(file.copy(backup, bl, overwrite = TRUE))
  ORFik:::.ctfst_cache_drop(dir, "mrna")
  expect_equal(unname(countTable_fst(dir, "mrna", layout = "library")), unname(m))
  expect_true(all(countTable_fst_verify(dir, "mrna")$xx_ok))
})


test_that("a read parses the private snapshot it hashed, not the path it came from", {
  # Review 6: a timing hook paused a read after its digest checks and another process atomically
  # replaced libraries.fst before the parse - the read hashed one set of bytes and parsed another
  # (library A returned C's 7, by_library.fst 101), and the cache then served that parse under
  # the hash of the restored file. Hashing and parsing are now one immutable copy.
  x <- ct_toy()
  dir <- tempfile("ctfst"); countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes)
  other <- tempfile("ctfst"); countTable_fst_write(x$m * 100L, other, "mrna", gene_ids = x$genes)
  gen <- normalizePath(file.path(dir, Sys.readlink(file.path(dir, "mrna"))))
  gen2 <- normalizePath(file.path(other, Sys.readlink(file.path(other, "mrna"))))
  idx <- ORFik:::.ctfst_index(gen, "mrna", dir, "full")
  p <- ORFik:::.ctfst_file(gen, idx, "by_library.fst", "full")
  # what the caller parses is a copy outside the table, and it is the copy that was hashed
  expect_false(startsWith(normalizePath(p), gen))
  expect_true(file.exists(p))
  expect_identical(ORFik:::.ctfst_xx(p), idx$files$xx[idx$files$file == "by_library.fst"])
  # the table file is replaced atomically, after the checks and before the parse
  inc <- file.path(gen, "incoming")
  expect_true(file.copy(file.path(gen2, "by_library.fst"), inc))
  expect_true(file.rename(inc, file.path(gen, "by_library.fst")))
  expect_equal(unname(unlist(fst::read_fst(p)[1, ])), unname(x$m[1, ]))   # not 100 * x$m
  ORFik:::.ctfst_snap_release(p)
  expect_false(dir.exists(attr(p, "snapshot_dir")))
  # and the replaced file itself is an error, at every level, until it is put back
  ORFik:::.ctfst_cache_drop(dir, "mrna")
  for (lvl in c("size", "partial", "full"))
    expect_error(countTable_fst(dir, "mrna", layout = "library", integrity = lvl),
                 "holds other data|incomplete or changed")
})

test_that("the snapshots a read makes are private, read only and removed again", {
  x <- ct_toy()
  dir <- tempfile("ctfst"); countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes)
  gen <- normalizePath(file.path(dir, Sys.readlink(file.path(dir, "mrna"))))
  sd <- tempfile("snapdir")
  old <- options(ORFik.ctfst_snapshot_dir = sd)
  on.exit(options(old), add = TRUE)
  expect_identical(countTable_fst(dir, "mrna", layout = "library", integrity = "full"), x$m)
  expect_identical(countTable_fst(dir, "mrna", genes = "g1"), x$m[c(2, 7), ])
  expect_true(dir.exists(sd))
  # every copy is removed as soon as its file has been parsed
  expect_equal(length(list.files(sd, recursive = TRUE, all.files = TRUE, no.. = TRUE)), 0L)
  # while it is in use, nothing can be written over it: the directory is not writable
  idx <- ORFik:::.ctfst_index(gen, "mrna", dir, "size")
  p <- ORFik:::.ctfst_file(gen, idx, "by_library.fst", "size")
  expect_true(startsWith(normalizePath(p), normalizePath(sd)))
  if (.Platform$OS.type == "unix") {   # Windows has no directory write bit to take away
    expect_false(file.access(dirname(p), 2L) == 0L)
    expect_false(file.access(p, 2L) == 0L)
  }
  ORFik:::.ctfst_snap_release(p)
  expect_false(dir.exists(attr(p, "snapshot_dir")))
  # and the opt-out parses the file where it lies (documented: only without a concurrent build)
  old2 <- options(ORFik.ctfst_snapshot = FALSE)
  on.exit(options(old2), add = TRUE)
  p2 <- ORFik:::.ctfst_file(gen, idx, "by_library.fst", "size")
  expect_identical(normalizePath(p2), normalizePath(file.path(gen, "by_library.fst")))
  expect_null(attr(p2, "snapshot_dir"))
  expect_identical(countTable_fst(dir, "mrna", layout = "library"), x$m)
})

test_that("a file the manifest names twice is an error on read, not only in verify", {
  x <- ct_toy()
  dir <- tempfile("ctfst"); countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes)
  gen <- file.path(dir, Sys.readlink(file.path(dir, "mrna")))
  mf <- file.path(gen, "manifest.rds"); man <- readRDS(mf)
  # a second row for the same file whose digest matches nothing: a read compared only the first
  # row that matched and returned counts (101) while countTable_fst_verify(full) failed on it
  dup <- man$files[man$files$file == "by_library.fst", , drop = FALSE]; dup$xx <- "wrong"
  man2 <- man; man2$files <- rbind(man$files, dup); saveRDS(man2, mf)
  ORFik:::.ctfst_cache_drop(dir, "mrna")
  for (lvl in c("size", "partial", "full"))
    expect_error(countTable_fst(dir, "mrna", integrity = lvl), "more than once")
  expect_error(countTable_fst_verify(dir, "mrna"), "more than once")
  expect_error(countTable_fst_index(dir, "mrna", "libraries"), "more than once")
  # an exact duplicate row is refused too: countTable_fst_write() writes one row per file
  man3 <- man; man3$files <- rbind(man$files, man$files[1, , drop = FALSE]); saveRDS(man3, mf)
  ORFik:::.ctfst_cache_drop(dir, "mrna")
  expect_error(countTable_fst(dir, "mrna"), "more than once")
  saveRDS(man, mf); ORFik:::.ctfst_cache_drop(dir, "mrna")
  expect_identical(countTable_fst(dir, "mrna"), x$m)
})

test_that("the index cache is isolated by snapshot mode (an entry made without them is never served)", {
  x <- ct_toy()
  dir <- tempfile("ctfst"); countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes)
  ORFik:::.ctfst_cache_drop(dir, "mrna")
  keys <- function() grep(basename(dir), ls(ORFik:::.ctfst_cache), value = TRUE, fixed = TRUE)
  old <- options(ORFik.ctfst_snapshot = FALSE)
  on.exit(options(old), add = TRUE)
  expect_identical(countTable_fst(dir, "mrna", layout = "library", integrity = "full"), x$m)
  expect_length(keys(), 1L)
  expect_true(grepl("\x1fnosnapshot\x1f", keys(), fixed = TRUE))
  # imitate what the race did: the entry holds the parse of other bytes than the ones on disk now
  val <- get(keys(), envir = ORFik:::.ctfst_cache)
  val$libs <- val$libs[rev(seq_len(nrow(val$libs))), ]
  expect_false(identical(countTable_fst(dir, "mrna", layout = "library", integrity = "full"), x$m))
  # with snapshots on it is a MISS, whatever the hashes of the files say: the poisoned entry
  # (review 7: library 7 for library 1, at integrity "full", after the bytes had been restored)
  # was parsed where the files lie and can never answer a read that parses from its own copy
  options(ORFik.ctfst_snapshot = TRUE)
  expect_identical(countTable_fst(dir, "mrna", layout = "library", integrity = "full"), x$m)
  expect_length(keys(), 1L)
  expect_true(grepl("\x1fsnapshot\x1f", keys(), fixed = TRUE))
  expect_identical(ORFik:::.ctfst_index(normalizePath(file.path(dir, Sys.readlink(file.path(dir, "mrna")))),
                                        "mrna", dir, "full")$snapshots, "snapshot")
  # and the other way round: the snapshot entry does not answer a read with snapshots off either
  options(ORFik.ctfst_snapshot = FALSE)
  expect_identical(countTable_fst(dir, "mrna", layout = "library", integrity = "full"), x$m)
  expect_true(grepl("\x1fnosnapshot\x1f", keys(), fixed = TRUE))
})

test_that("the snapshot sweep takes only this user's finished copies, never a live or foreign one", {
  skip_on_os("windows")
  sd <- tempfile("snapdir"); dir.create(sd, mode = "0700")
  old <- options(ORFik.ctfst_snapshot_dir = sd, ORFik.ctfst_snapshot = TRUE)
  on.exit(options(old), add = TRUE)
  src <- tempfile(); writeLines("x", src)
  live <- ORFik:::.ctfst_snapshot(src)
  unrelated <- file.path(sd, "snapnotes"); file.create(unrelated)      # not a snapshot at all
  mine <- file.path(sd, paste0("ORFik_ctfst_snap_", Sys.getpid(), "_deadbeef")); dir.create(mine)
  alive <- file.path(sd, "ORFik_ctfst_snap_1_deadbeef"); dir.create(alive)   # pid 1 is running
  dead_pid <- 4194300L
  skip_if(dir.exists(file.path("/proc", dead_pid)), "pid 4194300 exists here")
  dead <- file.path(sd, paste0("ORFik_ctfst_snap_", dead_pid, "_deadbeef")); dir.create(dead)
  Sys.setFileTime(c(dirname(live), unrelated, mine, alive, dead), Sys.time() - 400)
  expect_equal(ORFik:::.ctfst_snap_sweep(sd), 2L)      # mine (not held) and the dead pid's
  expect_true(file.exists(live))        # this read is holding it, 400 s old or not
  expect_true(file.exists(unrelated))   # a file whose name merely starts with "snap"
  expect_true(dir.exists(alive))        # another reader that is still running
  expect_false(dir.exists(mine))
  expect_false(dir.exists(dead))
  # a young copy of this process is never swept either
  young <- file.path(sd, paste0("ORFik_ctfst_snap_", Sys.getpid(), "_cafe1234")); dir.create(young)
  expect_equal(ORFik:::.ctfst_snap_sweep(sd), 0L)
  expect_true(dir.exists(young))
  ORFik:::.ctfst_snap_release(live)
  expect_false(dir.exists(attr(live, "snapshot_dir")))
  # a read that fails part way leaves nothing behind (its copies are registered as they are made)
  x <- ct_toy()
  dir <- tempfile("ctfst"); countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes)
  gen <- file.path(dir, Sys.readlink(file.path(dir, "mrna")))
  file.rename(file.path(gen, "libraries.fst"), file.path(gen, "libraries.hidden"))
  unlink(list.files(sd, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE)
  expect_error(countTable_fst(dir, "mrna", layout = "library"))
  expect_equal(length(list.files(sd, all.files = TRUE, no.. = TRUE)), 0L)
  file.rename(file.path(gen, "libraries.hidden"), file.path(gen, "libraries.fst"))
  # the same when the copying itself fails half way through (simulated exhaustion left
  # manifest.rds behind: the cleanup was registered only after all three copies had been made)
  ns <- asNamespace("ORFik"); real <- ORFik:::.ctfst_snapshot; calls <- 0L
  fake <- function(path, rel = basename(path), near = NULL) {
    calls <<- calls + 1L
    if (calls == 3L) stop("no space left on device (simulated)")
    real(path, rel, near)
  }
  locked <- bindingIsLocked(".ctfst_snapshot", ns)
  if (locked) unlockBinding(".ctfst_snapshot", ns)
  on.exit({
    assign(".ctfst_snapshot", real, envir = ns)
    if (locked) lockBinding(".ctfst_snapshot", ns)
  }, add = TRUE)
  assign(".ctfst_snapshot", fake, envir = ns)
  ORFik:::.ctfst_cache_drop(dir, "mrna")
  expect_error(countTable_fst(dir, "mrna", layout = "library"), "no space left on device")
  expect_equal(calls, 3L)
  expect_equal(length(list.files(sd, all.files = TRUE, no.. = TRUE)), 0L)   # not manifest.rds
})

test_that("a snapshot directory must be private, with a parent nobody else may rename in", {
  skip_on_os("windows")
  parent <- tempfile("snapparent"); dir.create(parent)
  sd <- file.path(parent, "snaps")
  old <- options(ORFik.ctfst_snapshot_dir = sd, ORFik.ctfst_snapshot = TRUE)
  on.exit(options(old), add = TRUE)
  src <- tempfile(); writeLines("x", src)
  Sys.chmod(parent, "0777", use_umask = FALSE)
  expect_error(ORFik:::.ctfst_snapshot(src), "world-writable without the sticky bit")
  Sys.chmod(parent, "1777", use_umask = FALSE)     # sticky: only the owner may rename there
  p <- ORFik:::.ctfst_snapshot(src)
  expect_true(startsWith(normalizePath(p), normalizePath(sd)))
  # the copy and its directory really have the modes the read relies on
  expect_true(ORFik:::.ctfst_mode_is(p, 256L))                     # 0400
  expect_true(ORFik:::.ctfst_mode_is(dirname(p), 320L))            # 0500
  ORFik:::.ctfst_snap_release(p)
  Sys.chmod(parent, "0700", use_umask = FALSE)
  expect_true(startsWith(normalizePath(ORFik:::.ctfst_snap_root()), normalizePath(sd)))
  expect_true(ORFik:::.ctfst_mode_is(sd, 448L))                    # 0700, made by the read itself
  # a directory this read did not make is checked, not chmodded: a mode anyone else can use, or
  # one its owner cannot write into, is an error saying what to set
  Sys.chmod(sd, "0777", use_umask = FALSE)
  expect_error(ORFik:::.ctfst_snap_root(), "cannot be used")
  expect_false(ORFik:::.ctfst_mode_is(sd, 448L))                   # untouched by the refusal
  Sys.chmod(sd, "0770", use_umask = FALSE)      # a group that may write there may substitute it
  expect_error(ORFik:::.ctfst_snap_root(), "cannot be used")
  Sys.chmod(sd, "0500", use_umask = FALSE)      # and the owner has to be able to write
  expect_error(ORFik:::.ctfst_snap_root(), "cannot be used")
  Sys.chmod(sd, "0755", use_umask = FALSE)      # readable by others is not an integrity problem
  expect_true(startsWith(normalizePath(ORFik:::.ctfst_snap_root()), normalizePath(sd)))
  Sys.chmod(sd, "0700", use_umask = FALSE)
  expect_true(startsWith(normalizePath(ORFik:::.ctfst_snap_root()), normalizePath(sd)))
  # and a mode that cannot be set at all is an error naming what to do, not a snapshot
  expect_error(ORFik:::.ctfst_snap_force_mode(src, "0400", 448L, "a test file"),
               "Could not set the permissions")
})

test_that("snapshots default to the table's own drive and never to /tmp or tempdir()", {
  x <- ct_toy()
  store <- tempfile("ctfst_store"); dir.create(store)
  dir <- file.path(store, "countTable_fst")
  countTable_fst_write(x$se, dir, "mrna", gene_ids = x$genes)
  old <- options(ORFik.ctfst_snapshot_dir = NULL, ORFik.ctfst_snapshot = TRUE)
  on.exit(options(old), add = TRUE)
  beside <- file.path(store, paste0(".ORFik_ctfst_snapshots_", Sys.info()[["user"]]))
  expect_identical(ORFik:::.ctfst_snap_default_dir(dir), beside)
  expect_identical(countTable_fst(dir, "mrna", layout = "library"), x$m)
  expect_true(dir.exists(beside))                    # beside the table, on its own drive
  expect_equal(length(list.files(beside, all.files = TRUE, no.. = TRUE)), 0L)
  expect_false(dir.exists(file.path(tempdir(), "ctfst_snapshots")))   # the old default is gone
  # a directory that cannot be used is an error naming it, never a fall back to /tmp
  options(ORFik.ctfst_snapshot_dir = file.path(tempfile("no_such_parent"), "snaps"))
  expect_error(countTable_fst(dir, "mrna", layout = "library"), "does not exist")
  ORFik:::.ctfst_cache_drop(dir, "mrna")
  # the environment variable is the other way to set it
  options(ORFik.ctfst_snapshot_dir = NULL)
  sd <- tempfile("snapenv"); dir.create(sd, mode = "0700")
  withr::with_envvar(c(ORFIK_CTFST_SNAPSHOT_DIR = sd), {
    expect_identical(normalizePath(ORFik:::.ctfst_snap_root(dir)), normalizePath(sd))
    expect_identical(countTable_fst(dir, "mrna", layout = "library"), x$m)
  })
})

test_that("a copy whose lock is held is never swept, whatever pid its name carries", {
  skip_on_os("windows")
  sd <- tempfile("snaplock"); dir.create(sd, mode = "0700")
  old <- options(ORFik.ctfst_snapshot_dir = sd, ORFik.ctfst_snapshot = TRUE)
  on.exit(options(old), add = TRUE)
  src <- tempfile(); writeLines("x", src)
  p <- ORFik:::.ctfst_snapshot(src)
  d <- attr(p, "snapshot_dir")
  fd <- ORFik:::.ctfst_snap_live[[d]]
  expect_true(file.exists(file.path(d, ORFik:::.CTFST_SNAP_LOCK)))
  expect_true(!is.na(fd) && fd >= 0L)                 # a real flock(2), not the fallback
  expect_identical(ORFik:::.ctfst_snap_claim(d)$state, "busy")
  # review 8: two readers of the same user in SEPARATE PID NAMESPACES both had pid 1, and the
  # second deleted the first's live 305 s copy. Here the collision is forced - the copy is
  # renamed to this process's own pid and dropped from the registry, which is exactly what the
  # other process's sweep saw - and the lock is what has to keep it. probe8/ns.R does it for
  # real with two R processes under 'unshare -rpf'.
  d2 <- file.path(sd, paste0("ORFik_ctfst_snap_", Sys.getpid(), "_cafebabe"))
  expect_true(file.rename(d, d2))
  rm(list = d, envir = ORFik:::.ctfst_snap_live)
  Sys.setFileTime(d2, Sys.time() - 400)
  expect_equal(ORFik:::.ctfst_snap_sweep(sd), 0L)
  expect_true(dir.exists(d2))
  # and a copy nobody holds any more is collectable AT ONCE: the kernel released the lock when
  # its owner died, so no age and no pid has to be guessed at
  expect_equal(ORFik:::ctfst_flock_release(as.integer(fd)), 0L)
  claim <- ORFik:::.ctfst_snap_claim(d2)                  # and release it again: a claim that
  expect_identical(claim$state, "held")                   # is not released holds the copy itself
  expect_equal(ORFik:::ctfst_flock_release(as.integer(claim$fd)), 0L)
  Sys.setFileTime(d2, Sys.time())
  expect_equal(ORFik:::.ctfst_snap_sweep(sd), 1L)
  expect_false(dir.exists(d2))
  expect_equal(length(list.files(sd, all.files = TRUE, no.. = TRUE)), 0L)
})

test_that("a snapshot directory is registered, swept and filled under its RESOLVED path", {
  skip_on_os("windows")
  base <- tempfile("snaprel"); dir.create(base)
  owd <- setwd(base)
  old <- options(ORFik.ctfst_snapshot_dir = "rel", ORFik.ctfst_snapshot = TRUE)
  on.exit({ setwd(owd); options(old) }, add = TRUE)
  dir.create("rel", mode = "0700")
  src <- file.path(base, "src"); writeLines("x", src)
  p <- ORFik:::.ctfst_snapshot(src)
  # a relative path registered as live never matched the absolute one the sweep saw, and a read
  # deleted its own live copy (review 8)
  expect_true(startsWith(attr(p, "snapshot_dir"), "/"))
  expect_true(all(startsWith(ls(ORFik:::.ctfst_snap_live), "/")))
  Sys.setFileTime(attr(p, "snapshot_dir"), Sys.time() - 400)
  expect_equal(ORFik:::.ctfst_snap_sweep(normalizePath("rel")), 0L)
  expect_true(file.exists(p))
  ORFik:::.ctfst_snap_release(p)
  expect_equal(length(list.files("rel", all.files = TRUE, no.. = TRUE)), 0L)
})

test_that("every directory above the snapshot directory must be one nobody else may rename in", {
  skip_on_os("windows")
  gp <- tempfile("snapgp")
  sd <- file.path(gp, "p", "snaps"); dir.create(sd, recursive = TRUE)
  old <- options(ORFik.ctfst_snapshot_dir = sd, ORFik.ctfst_snapshot = TRUE)
  on.exit({ suppressWarnings(Sys.chmod(gp, "0700", use_umask = FALSE)); options(old) }, add = TRUE)
  src <- tempfile(); writeLines("x", src)
  Sys.chmod(sd, "0700", use_umask = FALSE)
  Sys.chmod(file.path(gp, "p"), "0755", use_umask = FALSE)
  # a 0777 GRANDPARENT passed round 7's check, which looked at the immediate parent only
  Sys.chmod(gp, "0777", use_umask = FALSE)
  expect_error(ORFik:::.ctfst_snapshot(src), "world-writable without the sticky bit")
  expect_error(ORFik:::.ctfst_snapshot(src), gp, fixed = TRUE)
  Sys.chmod(gp, "1777", use_umask = FALSE)      # sticky: only the owner may rename there
  ORFik:::.ctfst_snap_release(ORFik:::.ctfst_snapshot(src))
  Sys.chmod(gp, "2775", use_umask = FALSE)      # group-writable, but a group of one: private
  ORFik:::.ctfst_snap_release(ORFik:::.ctfst_snapshot(src))
  expect_true(ORFik:::.ctfst_user() %in% ORFik:::.ctfst_group_writers(file.info(gp)$grname))
  expect_null(ORFik:::.ctfst_group_writers("no such group exists anywhere"))
  # and the RESOLVED path is what is checked, never the path as given: a symlink into an
  # untrusted tree is refused, and so is a relative one
  real <- file.path(gp, "p", "real"); dir.create(real, mode = "0700")
  Sys.chmod(gp, "0777", use_umask = FALSE)
  lnk <- tempfile("snaplink"); invisible(file.symlink(real, lnk))
  options(ORFik.ctfst_snapshot_dir = lnk)
  expect_error(ORFik:::.ctfst_snapshot(src), "world-writable without the sticky bit")
  Sys.chmod(gp, "0700", use_umask = FALSE)
  expect_identical(ORFik:::.ctfst_resolve(lnk), normalizePath(real))
  expect_identical(ORFik:::.ctfst_ancestors("/a/b/c"), c("/a/b", "/a", "/"))
})

test_that("the missing-parent and permission refusals say how much room the drive has", {
  skip_on_os("windows")
  skip_if(is.na(ORFik:::.ctfst_free_gb(tempdir())), "df cannot report free space here")
  src <- tempfile(); writeLines("x", src)
  old <- options(ORFik.ctfst_snapshot = TRUE,
                 ORFik.ctfst_snapshot_dir = file.path(tempfile("no_parent"), "snaps"))
  on.exit(options(old), add = TRUE)
  expect_error(ORFik:::.ctfst_snapshot(src), "does not exist")
  expect_error(ORFik:::.ctfst_snapshot(src), "GB free")
  sd <- tempfile("snapperm"); dir.create(sd, mode = "0700")
  Sys.chmod(sd, "0777", use_umask = FALSE)
  options(ORFik.ctfst_snapshot_dir = sd)
  expect_error(ORFik:::.ctfst_snap_root(), "GB free")
  Sys.chmod(sd, "0700", use_umask = FALSE)
  expect_error(ORFik:::.ctfst_snap_force_mode(src, "0400", 448L, "a test file"), "GB free")
})
