context("Optimized txdb region files")
library(ORFik)

make_optimized_ref <- function() {
  dir <- tempfile("optimized_txdb_")
  dir.create(dir)
  src <- system.file("extdata/references/danio_rerio", package = "ORFik")
  gtf <- file.path(dir, "annotations.gtf")
  file.copy(file.path(src, "annotations.gtf"), gtf)
  suppressMessages(suppressWarnings(
    makeTxdbFromGenome(gtf, NULL, "Danio rerio", optimize = TRUE,
                       return = FALSE, gene_symbols = FALSE)))
  list(dir = dir, gtf = gtf, db = paste0(gtf, ".db"),
       opt_dir = file.path(dir, "ORFik_optimized"))
}

test_that("makeTxdbFromGenome(optimize = TRUE) writes files the loader finds", {
  ref <- make_optimized_ref()
  on.exit(unlink(ref$dir, recursive = TRUE))
  files <- list.files(ref$opt_dir)
  expect_true(length(files) > 0)
  # Writer must not name files after the .db path
  expect_false(any(grepl("\\.gtf\\.db_", files)))
  prefix <- ORFik:::optimized_txdb_path(ref$db, stop.error = FALSE)
  expect_true(file.exists(paste0(prefix, "_cds.qs")))
  expect_true(file.exists(paste0(prefix, "_txLengths.fst")))
  # Same prefix whether the txdb is given as path or as loaded object
  expect_equal(ORFik:::optimized_txdb_path(loadTxdb(ref$db), stop.error = FALSE),
               prefix)
  # loadRegion uses the optimized file: make it distinguishable
  cds <- loadRegion(ref$db, "cds")
  ORFik:::save_RDSQS(cds[1], paste0(prefix, "_cds.qs"))
  expect_length(loadRegion(ref$db, "cds"), 1)
  expect_length(loadRegion(ref$db, "cds", skip.optimized = TRUE), length(cds))
})

test_that("loader accepts legacy '<gtf>.db_<time>' and old '<gtf sans ext>_<time>' names", {
  ref <- make_optimized_ref()
  on.exit(unlink(ref$dir, recursive = TRUE))
  prefix <- ORFik:::optimized_txdb_path(ref$db, stop.error = FALSE)
  time <- sub(".*\\.gtf_", "", basename(prefix))
  files <- list.files(ref$opt_dir, full.names = TRUE)
  canonical <- paste0("annotations.gtf_", time)

  for (legacy in c(paste0("annotations.gtf.db_", time),
                   paste0("annotations_", time))) {
    new_names <- file.path(ref$opt_dir,
                           sub(canonical, legacy, basename(files), fixed = TRUE))
    file.rename(files, new_names)
    expect_equal(basename(ORFik:::optimized_txdb_path(ref$db, stop.error = FALSE)),
                 legacy)
    ORFik:::save_RDSQS(GRangesList(), file.path(ref$opt_dir, paste0(legacy, "_cds.qs")))
    expect_length(loadRegion(ref$db, "cds"), 0)
    files <- new_names
    canonical <- legacy
  }
})

test_that("optimizeTranscriptRegions rebuilds from txdb, ignoring a stale cache", {
  ref <- make_optimized_ref()
  on.exit(unlink(ref$dir, recursive = TRUE))
  prefix <- ORFik:::optimized_txdb_path(ref$db, stop.error = FALSE)
  full <- loadRegion(ref$db, "cds", skip.optimized = TRUE)
  expect_true(length(full) > 1)
  # Make cache stale (missing transcripts)
  ORFik:::save_RDSQS(full[1], paste0(prefix, "_cds.qs"))
  expect_length(loadRegion(ref$db, "cds"), 1)
  suppressMessages(ORFik:::optimizeTranscriptRegions(ref$db, base_path = prefix,
                                                     regions = "cds"))
  expect_length(loadRegion(ref$db, "cds"), length(full))
})

test_that("out_of_bounds_tx finds transcripts outside sequence bounds", {
  gr <- GenomicRanges::GRanges(c("a", "a", "a"), IRanges::IRanges(c(1, 90, -5), c(50, 120, 10)),
                               "+", seqinfo = GenomeInfoDb::Seqinfo("a", 100))
  grl <- GenomicRanges::split(gr, c("t1", "t2", "t3"))
  expect_equal(sort(ORFik:::out_of_bounds_tx(grl)), c("t2", "t3"))
  expect_length(ORFik:::out_of_bounds_tx(grl["t1"]), 0)
})

test_that("optimized regions and txLengths.fst drop the same out-of-bounds transcripts", {
  dir <- tempfile("optimized_oob_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  fa <- file.path(dir, "genome.fasta")
  set.seed(42)
  Biostrings::writeXStringSet(Biostrings::DNAStringSet(
    c(c1 = paste(sample(c("A", "C", "G", "T"), 1000, TRUE), collapse = ""))), fa)
  Rsamtools::indexFa(fa)
  row <- function(type, s, e, tx) {
    paste("c1", "test", type, s, e, ".", "+", if (type == "CDS") "0" else ".",
          paste0('gene_id "g_', tx, '"; transcript_id "', tx, '"; gene_biotype "protein_coding";'),
          sep = "\t")
  }
  gtf <- file.path(dir, "annotations.gtf")
  # tx_ok in bounds; tx_end runs past the end of c1 (origin wrap written as end > seqlength)
  writeLines(c(row("transcript", 101, 400, "tx_ok"), row("exon", 101, 400, "tx_ok"),
               row("CDS", 101, 400, "tx_ok"),
               row("transcript", 901, 1050, "tx_end"), row("exon", 901, 1050, "tx_end"),
               row("CDS", 901, 1050, "tx_end")), gtf)
  suppressMessages(suppressWarnings(
    makeTxdbFromGenome(gtf, fa, "Escherichia coli", optimize = TRUE,
                       return = FALSE, gene_symbols = FALSE)))
  db <- paste0(gtf, ".db")
  expect_setequal(names(loadRegion(db, "tx", skip.optimized = TRUE)), c("tx_ok", "tx_end"))
  for (region in c("tx", "mrna", "cds")) {
    expect_equal(names(loadRegion(db, region)), "tx_ok")
  }
  expect_equal(optimizedTranscriptLengths(db)$tx_name, "tx_ok")
  expect_equal(filterTranscripts(db, 0, 1, 0), "tx_ok")
  # A stale (unfiltered) txLengths.fst is filtered when the regions are rebuilt
  prefix <- ORFik:::optimized_txdb_path(db, stop.error = FALSE)
  fst_file <- paste0(prefix, "_txLengths.fst")
  full <- data.table::setDT(GenomicFeatures::transcriptLengths(loadTxdb(db), with.cds_len = TRUE,
                                                               with.utr5_len = TRUE, with.utr3_len = TRUE))
  fst::write_fst(full, fst_file)
  expect_setequal(optimizedTranscriptLengths(db)$tx_name, c("tx_ok", "tx_end"))
  suppressWarnings(suppressMessages(ORFik:::optimizeTranscriptRegions(db, base_path = prefix)))
  expect_equal(optimizedTranscriptLengths(db)$tx_name, "tx_ok")
})

test_that("loadRegion reads every optimized region cache, also ncRNA (saved as _ncRNA.qs)", {
  ref <- make_optimized_ref()
  on.exit(unlink(ref$dir, recursive = TRUE))
  prefix <- ORFik:::optimized_txdb_path(ref$db, stop.error = FALSE)
  # Every region written by optimizeTranscriptRegions() must be found by loadRegion():
  # a marker cache (1 transcript) is returned instead of the full GenomicFeatures load
  for (region in c("tx", "mrna", "leaders", "cds", "trailers", "ncRNA")) {
    marker <- loadRegion(ref$db, "tx", skip.optimized = TRUE)[1]
    names(marker) <- paste0("marker_", region)
    ORFik:::save_RDSQS(marker, paste0(prefix, "_", region, ".qs"))
    expect_equal(names(loadRegion(ref$db, region)), paste0("marker_", region), info = region)
  }
  # Both spellings of the alias hit the cache; a lower-case file (older writers) still works
  expect_equal(names(loadRegion(ref$db, "ncrna")), "marker_ncRNA")
  file.rename(paste0(prefix, "_ncRNA.qs"), paste0(prefix, "_ncrna.qs"))
  expect_equal(names(loadRegion(ref$db, "ncRNA")), "marker_ncRNA")
})

test_that("an out-of-bounds non-coding transcript is left out of loadRegion(ncRNA)", {
  dir <- tempfile("optimized_oob_nc_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  fa <- file.path(dir, "genome.fasta")
  set.seed(7)
  Biostrings::writeXStringSet(Biostrings::DNAStringSet(
    c(c1 = paste(sample(c("A", "C", "G", "T"), 1000, TRUE), collapse = ""))), fa)
  Rsamtools::indexFa(fa)
  row <- function(type, s, e, tx, biotype) {
    paste("c1", "test", type, s, e, ".", "+", if (type == "CDS") "0" else ".",
          paste0('gene_id "g_', tx, '"; transcript_id "', tx, '"; gene_biotype "', biotype, '";'), sep = "\t")
  }
  gtf <- file.path(dir, "annotations.gtf")
  # nc_end: non-coding (pseudogene) transcript past the end of c1, like an origin-wrapping pseudogene
  writeLines(c(row("transcript", 101, 400, "tx_ok", "protein_coding"), row("exon", 101, 400, "tx_ok", "protein_coding"),
               row("CDS", 101, 400, "tx_ok", "protein_coding"),
               row("transcript", 501, 600, "nc_ok", "ncRNA"), row("exon", 501, 600, "nc_ok", "ncRNA"),
               row("transcript", 901, 1050, "nc_end", "pseudogene"), row("exon", 901, 1050, "nc_end", "pseudogene")), gtf)
  suppressMessages(suppressWarnings(
    makeTxdbFromGenome(gtf, fa, "Escherichia coli", optimize = TRUE,
                       return = FALSE, gene_symbols = FALSE)))
  db <- paste0(gtf, ".db")
  expect_setequal(names(suppressWarnings(loadRegion(db, "ncRNA", skip.optimized = TRUE))), c("nc_ok", "nc_end"))
  expect_equal(names(loadRegion(db, "ncRNA")), "nc_ok")
  expect_equal(names(loadRegion(db, "ncrna")), "nc_ok")
  expect_setequal(names(loadRegion(db, "tx")), c("tx_ok", "nc_ok"))
})
