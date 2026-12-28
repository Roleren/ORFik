context("Annotation repair before TxDb creation")
library(ORFik)

gff_lines <- function(...) c("##gff-version 3", paste(..., sep = "\t"))
row3 <- function(seq, type, s, e, strand, attr, phase = ".")
  paste(seq, "test", type, s, e, ".", strand, phase, attr, sep = "\t")
write_tmp <- function(x, ext) { f <- tempfile(fileext = ext); writeLines(x, f); f }
coding <- function(txdb) GenomicFeatures::cdsBy(txdb, "tx", use.names = TRUE)
quiet_txdb <- function(f, ...) suppressWarnings(suppressMessages(loadTxdb(f, ...)))

test_that("CDS parented by the gene of a single mRNA, with a +1 frameshift gap, is kept", {
  x <- c("##gff-version 3",
    row3("c1", "gene", 100, 400, "+", "ID=gene-A;Name=A"),
    row3("c1", "mRNA", 100, 400, "+", "ID=rna-A;Parent=gene-A"),
    row3("c1", "exon", 100, 400, "+", "ID=exon-A;Parent=rna-A"),
    row3("c1", "CDS", 110, 199, "+", "ID=cds-A;Parent=gene-A", 0),
    row3("c1", "CDS", 201, 290, "+", "ID=cds-A;Parent=gene-A", 0),
    row3("c1", "gene", 600, 900, "+", "ID=gene-B;Name=B"),
    row3("c1", "mRNA", 600, 900, "+", "ID=rna-B;Parent=gene-B"),
    row3("c1", "exon", 600, 900, "+", "ID=exon-B;Parent=rna-B"),
    row3("c1", "CDS", 610, 789, "+", "ID=cds-B;Parent=rna-B", 0))
  f <- write_tmp(x, ".gff3")
  old <- coding(quiet_txdb(f, repair_annotation = FALSE))
  expect_false("rna-A" %in% names(old))
  cds <- coding(quiet_txdb(f))
  expect_true(all(c("rna-A", "rna-B") %in% names(cds)))
  expect_equal(sum(width(cds[["rna-A"]])), 180L)          # both segments, gap nt skipped
  expect_equal(length(cds[["rna-A"]]), 2L)
  expect_equal(sum(width(cds[["rna-B"]])), 180L)          # untouched gene identical
})

test_that("ENA layout: CDS and a copy of the exons on the gene, exons on the mRNA, +1 gaps", {
  x <- c("##gff-version 3",
    row3("c1", "gene", 61, 1000, "-", "ID=gene-E;Name=E"),
    row3("c1", "CDS", 800, 990, "-", "ID=cds-E;Parent=gene-E", 0),
    row3("c1", "CDS", 704, 760, "-", "ID=cds-E;Parent=gene-E", 0),
    row3("c1", "CDS", 61, 702, "-", "ID=cds-E;Parent=gene-E", 0),
    row3("c1", "mRNA", 61, 1000, "-", "ID=rna-E;Parent=gene-E"),
    row3("c1", "exon", 800, 1000, "-", "ID=exon-E-1;Parent=rna-E"),
    row3("c1", "exon", 61, 760, "-", "ID=exon-E-2;Parent=rna-E"),
    row3("c1", "exon", 61, 760, "-", "ID=id-E-1;Parent=gene-E"),
    row3("c1", "exon", 800, 1000, "-", "ID=id-E-2;Parent=gene-E"))
  f <- write_tmp(x, ".gff3")
  old <- coding(quiet_txdb(f, repair_annotation = FALSE))
  expect_equal(length(old), 0L)
  txdb <- quiet_txdb(f)
  cds <- coding(txdb)
  expect_equal(names(cds), "rna-E")
  expect_equal(sum(width(cds[["rna-E"]])), 191L + 57L + 642L)
  expect_false("gene-E" %in% GenomicFeatures::transcripts(txdb)$tx_name)  # no gene-level pseudo-transcript
})

test_that("bacterial frameshift gene (CDS on gene, segments overlap by 1 nt) is kept", {
  x <- c("##gff-version 3",
    row3("c1", "gene", 100, 400, "+", "ID=gene-T;Name=T"),
    row3("c1", "CDS", 100, 250, "+", "ID=cds-T;Parent=gene-T", 0),
    row3("c1", "CDS", 250, 400, "+", "ID=cds-T;Parent=gene-T", 2),
    row3("c1", "gene", 600, 899, "-", "ID=gene-U;Name=U"),
    row3("c1", "CDS", 600, 899, "-", "ID=cds-U;Parent=gene-U", 0))
  f <- write_tmp(x, ".gff3")
  old <- coding(quiet_txdb(f, repair_annotation = FALSE))
  expect_equal(length(old), 1L)
  cds <- coding(quiet_txdb(f))
  expect_equal(length(cds), 2L)
  expect_setequal(unname(sum(width(cds))), c(301L, 300L)) # union of the two overlapping segments
})

test_that("NCBI GTF CDS-only transcripts with -1 (overlap) and +1 (1 nt gap) frameshifts are kept", {
  x <- c(
    'c1\tRefSeq\tgene\t100\t1195\t.\t+\t.\tgene_id "G1"; transcript_id "";',
    'c1\tRefSeq\tCDS\t100\t512\t.\t+\t0\tgene_id "G1"; transcript_id "t1";',
    'c1\tRefSeq\tCDS\t511\t1192\t.\t+\t1\tgene_id "G1"; transcript_id "t1";',
    'c1\tRefSeq\tstop_codon\t1193\t1195\t.\t+\t0\tgene_id "G1"; transcript_id "t1";',
    'c1\tRefSeq\tgene\t2000\t2302\t.\t+\t.\tgene_id "G2"; transcript_id "";',
    'c1\tRefSeq\tCDS\t2000\t2299\t.\t+\t0\tgene_id "G2"; transcript_id "t2";',
    'c1\tRefSeq\tstop_codon\t2300\t2302\t.\t+\t0\tgene_id "G2"; transcript_id "t2";',
    'c1\tRefSeq\tgene\t3000\t3305\t.\t-\t.\tgene_id "G3"; transcript_id "";',
    'c1\tRefSeq\tCDS\t3003\t3150\t.\t-\t0\tgene_id "G3"; transcript_id "t3";',
    'c1\tRefSeq\tCDS\t3152\t3305\t.\t-\t0\tgene_id "G3"; transcript_id "t3";',
    'c1\tRefSeq\tstop_codon\t3000\t3002\t.\t-\t0\tgene_id "G3"; transcript_id "t3";')
  f <- write_tmp(x, ".gtf")
  # without repair: transcript dropped or the whole build fails ("CDS parts cannot be mapped")
  old <- tryCatch(names(coding(quiet_txdb(f, repair_annotation = FALSE))), error = function(e) character())
  expect_false(any(c("G1", "G3", "t1", "t3") %in% old))
  txdb <- quiet_txdb(f)
  cds <- coding(txdb)
  expect_equal(length(cds), 3L)
  # txdbmaker adds the GTF stop codon to the CDS
  expect_setequal(unname(sum(width(cds))), c(1096L, 303L, 305L))
  expect_equal(unname(lengths(cds))[which(sum(width(cds)) == 305L)], 2L)   # gap nt skipped
})

test_that("bacterial +1 frameshift gene (CDS on gene, 1 nt gap) stays kept", {
  x <- c("##gff-version 3",
    row3("c1", "gene", 100, 401, "+", "ID=gene-T;Name=T"),
    row3("c1", "CDS", 100, 249, "+", "ID=cds-T;Parent=gene-T", 0),
    row3("c1", "CDS", 251, 401, "+", "ID=cds-T;Parent=gene-T", 0))
  f <- write_tmp(x, ".gff3")
  # already kept without repair (txdbmaker makes one exon per CDS row): repair must not break it
  old <- coding(quiet_txdb(f, repair_annotation = FALSE))
  cds <- coding(quiet_txdb(f))
  expect_equal(length(cds), 1L)
  expect_equal(sum(width(cds[[1]])), 301L)
  expect_equal(as.data.frame(old), as.data.frame(cds))
})

test_that("duplicated exon rows of one transcript are dropped, transcript kept", {
  x <- c("##gff-version 3",
    row3("c1", "gene", 100, 1000, "-", "ID=g1"),
    row3("c1", "mRNA", 100, 1000, "-", "ID=g1.1;Parent=g1"),
    row3("c1", "exon", 700, 1000, "-", "ID=g1.1.exon.1;Parent=g1.1"),
    row3("c1", "CDS", 700, 900, "-", "ID=g1.1.CDS.0;Parent=g1.1"),
    row3("c1", "exon", 100, 300, "-", "ID=g1.1.three_prime_UTR.0;Parent=g1.1"),
    row3("c1", "exon", 100, 300, "-", "ID=g1.1.exon.0;Parent=g1.1"))
  f <- write_tmp(x, ".gff3")
  old <- coding(quiet_txdb(f, repair_annotation = FALSE))
  expect_equal(length(old), 0L)
  txdb <- quiet_txdb(f)
  expect_equal(names(coding(txdb)), "g1.1")
  expect_equal(length(GenomicFeatures::exonsBy(txdb, "tx", use.names = TRUE)[["g1.1"]]), 2L)
})

test_that("trans-spliced transcript (parts on two strands) becomes one transcript per part", {
  x <- c(
    'c1\tRefSeq\texon\t5000\t5113\t.\t-\t.\tgene_id "rps12"; transcript_id "rps12";',
    'c1\tRefSeq\texon\t100\t331\t.\t+\t.\tgene_id "rps12"; transcript_id "rps12";',
    'c1\tRefSeq\texon\t900\t925\t.\t+\t.\tgene_id "rps12"; transcript_id "rps12";',
    'c1\tRefSeq\tCDS\t5000\t5113\t.\t-\t0\tgene_id "rps12"; transcript_id "rps12";',
    'c1\tRefSeq\tCDS\t100\t331\t.\t+\t0\tgene_id "rps12"; transcript_id "rps12";',
    'c1\tRefSeq\tCDS\t900\t925\t.\t+\t2\tgene_id "rps12"; transcript_id "rps12";')
  f <- write_tmp(x, ".gtf")
  old <- coding(quiet_txdb(f, repair_annotation = FALSE))
  expect_equal(length(old), 0L)
  cds <- coding(quiet_txdb(f))
  expect_setequal(names(cds), c("rps12_ts1", "rps12_ts2"))
  expect_equal(sum(width(unlist(cds))), 114L + 232L + 26L)
})

test_that("abutting exons are left alone; abutting CDS in one exon are joined", {
  x <- c(
    'c1\tt\texon\t100\t199\t.\t+\t.\tgene_id "A"; transcript_id "a";',
    'c1\tt\texon\t200\t400\t.\t+\t.\tgene_id "A"; transcript_id "a";',
    'c1\tt\tCDS\t150\t199\t.\t+\t0\tgene_id "A"; transcript_id "a";',
    'c1\tt\tCDS\t200\t300\t.\t+\t1\tgene_id "A"; transcript_id "a";',
    'c1\tt\texon\t1000\t1400\t.\t+\t.\tgene_id "B"; transcript_id "b";',
    'c1\tt\tCDS\t1050\t1199\t.\t+\t0\tgene_id "B"; transcript_id "b";',
    'c1\tt\tCDS\t1200\t1300\t.\t+\t0\tgene_id "B"; transcript_id "b";')
  f <- write_tmp(x, ".gtf")
  gr <- rtracklayer::import(f)
  rep <- ORFik:::annotation_repair_ranges(gr)
  expect_equal(unname(rep$summary["frameshift_merged"]), 1L)   # only b
  expect_equal(sum(rep$gr$type == "exon" & rep$gr$transcript_id == "a"), 2L)
  cds <- coding(quiet_txdb(f))
  expect_equal(sum(width(cds[["a"]])), 151L)
  expect_equal(sum(width(cds[["b"]])), 251L)
  expect_equal(length(cds[["b"]]), 1L)
})

test_that("NCBI GTF trans-spliced transcript (strand '?' transcript row, stop codon) is split", {
  x <- c(
    'c1\tRefSeq\tgene\t100\t5113\t.\t+\t.\tgene_id "rps12"; transcript_id "";',
    'c1\tRefSeq\ttranscript\t100\t5113\t.\t?\t.\tgene_id "rps12"; transcript_id "u1";',
    'c1\tRefSeq\texon\t5000\t5113\t.\t-\t.\tgene_id "rps12"; transcript_id "u1";',
    'c1\tRefSeq\texon\t100\t334\t.\t+\t.\tgene_id "rps12"; transcript_id "u1";',
    'c1\tRefSeq\tCDS\t5000\t5113\t.\t-\t0\tgene_id "rps12"; transcript_id "u1";',
    'c1\tRefSeq\tCDS\t100\t331\t.\t+\t0\tgene_id "rps12"; transcript_id "u1";',
    'c1\tRefSeq\tstop_codon\t332\t334\t.\t+\t0\tgene_id "rps12"; transcript_id "u1";',
    'c1\tRefSeq\tgene\t6000\t6302\t.\t+\t.\tgene_id "g2"; transcript_id "";',
    'c1\tRefSeq\tCDS\t6000\t6299\t.\t+\t0\tgene_id "g2"; transcript_id "u2";',
    'c1\tRefSeq\tstop_codon\t6300\t6302\t.\t+\t0\tgene_id "g2"; transcript_id "u2";')
  x <- c(x, # malus-style organelle gene: one part without strand, dropped; the rest is kept
    'c1\tRefSeq\texon\t8000\t8100\t.\t.\t.\tgene_id "m3"; transcript_id "m3";',
    'c1\tRefSeq\tCDS\t8000\t8100\t.\t.\t0\tgene_id "m3"; transcript_id "m3";',
    'c1\tRefSeq\texon\t9000\t9200\t.\t+\t.\tgene_id "m3"; transcript_id "m3";',
    'c1\tRefSeq\tCDS\t9000\t9200\t.\t+\t0\tgene_id "m3"; transcript_id "m3";')
  f <- write_tmp(x, ".gtf")
  cds <- coding(quiet_txdb(f))
  expect_true("m3" %in% names(cds))
  expect_equal(sum(width(cds[["m3"]])), 201L)
  expect_true(all(c("u1_ts1", "u1_ts2") %in% names(cds)))
  expect_equal(sum(width(unlist(cds[c("u1_ts1", "u1_ts2")]))), 114L + 235L)
})

test_that("GFF3 trans-spliced mRNA becomes one transcript per part", {
  x <- c("##gff-version 3",
    row3("c1", "gene", 100, 5113, "+", "ID=gene-rps12;Name=rps12"),
    row3("c1", "mRNA", 100, 5113, "+", "ID=rna-rps12;Parent=gene-rps12"),
    row3("c1", "exon", 5000, 5113, "-", "ID=e1;Parent=rna-rps12"),
    row3("c1", "exon", 100, 331, "+", "ID=e2;Parent=rna-rps12"),
    row3("c1", "CDS", 5000, 5113, "-", "ID=cds-rps12;Parent=rna-rps12", 0),
    row3("c1", "CDS", 100, 331, "+", "ID=cds-rps12;Parent=rna-rps12", 0))
  f <- write_tmp(x, ".gff3")
  cds <- coding(quiet_txdb(f))
  expect_setequal(names(cds), c("rna-rps12_ts1", "rna-rps12_ts2"))
  expect_equal(sum(width(unlist(cds))), 114L + 232L)
})

test_that("annotations without such rows are left untouched", {
  gtf <- system.file("extdata/references/danio_rerio", "annotations.gtf", package = "ORFik")
  skip_if(gtf == "")
  gr <- rtracklayer::import(gtf)
  rep <- ORFik:::annotation_repair_ranges(gr)
  expect_true(all(rep$summary == 0L))
  expect_identical(rep$gr, gr)
  a <- quiet_txdb(gtf, repair_annotation = FALSE)
  b <- quiet_txdb(gtf)
  expect_identical(as.list(a)[c("transcripts", "splicings", "genes")],
                   as.list(b)[c("transcripts", "splicings", "genes")])
})
