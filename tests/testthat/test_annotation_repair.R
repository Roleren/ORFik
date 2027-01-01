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

test_that("bacterial frameshift gene (CDS on gene, segments overlap by 1 nt) is kept in frame", {
  x <- c("##gff-version 3",
    row3("c1", "gene", 100, 400, "+", "ID=gene-T;Name=T"),
    row3("c1", "CDS", 100, 250, "+", "ID=cds-T;Parent=gene-T", 0),
    row3("c1", "CDS", 250, 398, "+", "ID=cds-T;Parent=gene-T", 2),
    row3("c1", "gene", 600, 899, "-", "ID=gene-U;Name=U"),
    row3("c1", "CDS", 600, 899, "-", "ID=cds-U;Parent=gene-U", 0))
  f <- write_tmp(x, ".gff3")
  old <- coding(quiet_txdb(f, repair_annotation = FALSE))
  expect_equal(length(old), 1L)
  cds <- coding(quiet_txdb(f))
  expect_equal(length(cds), 2L)
  # 100-249 and 252-398: one codon at the slippage site (250, 250, 251) left out, 2 nt mini-intron
  fs <- cds[lengths(cds) == 2L][[1]]
  expect_equal(start(fs), c(100L, 252L))
  expect_equal(end(fs), c(249L, 398L))
  expect_setequal(unname(sum(width(cds))), c(297L, 300L))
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
  # t1: 100-510 + 512-1195 (1 nt mini-intron instead of a merged range that leaves the frame)
  expect_setequal(unname(sum(width(cds))), c(1095L, 303L, 305L))
  expect_equal(unname(lengths(cds))[which(sum(width(cds)) == 305L)], 2L)   # gap nt skipped
  expect_setequal(names(cds), c("G1", "G2", "G3"))  # named like the CDS-only genes without a frameshift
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
    'c1\tRefSeq\texon\t100\t333\t.\t+\t.\tgene_id "rps12"; transcript_id "u1";',
    'c1\tRefSeq\tCDS\t5000\t5113\t.\t-\t0\tgene_id "rps12"; transcript_id "u1";',
    'c1\tRefSeq\tCDS\t100\t330\t.\t+\t0\tgene_id "rps12"; transcript_id "u1";',
    'c1\tRefSeq\tstop_codon\t331\t333\t.\t+\t0\tgene_id "rps12"; transcript_id "u1";',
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
  expect_equal(sum(width(unlist(cds[c("u1_ts1", "u1_ts2")]))), 114L + 234L)
})

test_that("GFF3 trans-spliced mRNA becomes one transcript per part", {
  x <- c("##gff-version 3",
    row3("c1", "gene", 100, 5113, "+", "ID=gene-rps12;Name=rps12"),
    row3("c1", "mRNA", 100, 5113, "+", "ID=rna-rps12;Parent=gene-rps12"),
    row3("c1", "exon", 5000, 5113, "-", "ID=e1;Parent=rna-rps12"),
    row3("c1", "exon", 100, 330, "+", "ID=e2;Parent=rna-rps12"),
    row3("c1", "CDS", 5000, 5113, "-", "ID=cds-rps12;Parent=rna-rps12", 0),
    row3("c1", "CDS", 100, 330, "+", "ID=cds-rps12;Parent=rna-rps12", 0))
  f <- write_tmp(x, ".gff3")
  cds <- coding(quiet_txdb(f))
  expect_setequal(names(cds), c("rna-rps12_ts1", "rna-rps12_ts2"))
  expect_equal(sum(width(unlist(cds))), 114L + 231L)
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

# Reading frame checks on a simulated genome: j is the decoded ORF (sense codons, one stop at the end)
sim_orf <- function(n, same = integer()) {
  sense <- setdiff(names(Biostrings::GENETIC_CODE), c("TAA", "TAG", "TGA"))
  repeat {
    j <- strsplit(paste0("ATG", paste(sample(sense, n - 2L, TRUE), collapse = ""), "TAA"), "")[[1]]
    for (k in same) j[k + 1L] <- j[k]          # the base read twice at a -1 site
    aa <- as.character(Biostrings::translate(Biostrings::DNAString(paste(j, collapse = ""))))
    if (regexpr("*", aa, fixed = TRUE) == n) return(j)
  }
}
rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
cds_seq <- function(cds, genome) {
  vapply(cds, function(x) paste(vapply(seq_along(x), function(k) {
    s <- substr(genome, start(x)[k], end(x)[k])
    if (as.character(strand(x))[k] == "-") rc(s) else s
  }, ""), collapse = ""), "")
}
expect_in_frame <- function(seqs) {
  for (s in seqs) {
    expect_equal(nchar(s) %% 3L, 0L)
    aa <- as.character(Biostrings::translate(Biostrings::DNAString(s), no.init.codon = TRUE))
    expect_false(grepl("*", substr(aa, 1, nchar(aa) - 1L), fixed = TRUE))
  }
}
codons <- function(x) substring(x, seq(1, nchar(x) - 2, 3), seq(3, nchar(x), 3))

test_that("-1 frameshift: CDS in frame for every slippage phase, strand and file layout", {
  set.seed(1)
  for (E in 90:92) for (strand in c("+", "-")) for (layout in c("gff_gene", "gff_exon", "gtf")) {
    j <- sim_orf(80, same = E)
    g <- paste0(strrep("C", 50), paste(j[-(E + 1L)], collapse = ""), strrep("C", 50))
    L <- nchar(g)
    s <- c(51L, 50L + E); e <- c(50L + E, L - 50L)
    phase <- c(0L, (3L - E %% 3L) %% 3L)
    if (strand == "-") { g <- rc(g); tmp <- L + 1L - e; e <- L + 1L - s; s <- tmp }
    if (layout == "gtf") {                     # NCBI GTF: CDS without the stop codon, no exon rows
      if (strand == "+") { st <- e[2] - 2L; e[2] <- e[2] - 3L } else { st <- s[2]; s[2] <- s[2] + 3L }
      at <- 'gene_id "G"; transcript_id "t";'
      x <- c(row3("c1", "CDS", s, e, strand, at, phase), row3("c1", "stop_codon", st, st + 2L, strand, at, 0))
    } else {
      par <- if (layout == "gff_gene") "gene-T" else "rna-T"
      x <- c("##gff-version 3", row3("c1", "gene", min(s), max(e), strand, "ID=gene-T;Name=T"),
             if (layout == "gff_exon") c(
               row3("c1", "mRNA", min(s), max(e), strand, "ID=rna-T;Parent=gene-T"),
               row3("c1", "exon", s, e, strand, paste0("ID=ex", 1:2, ";Parent=rna-T"))),
             row3("c1", "CDS", s, e, strand, paste0("ID=cds-T;Parent=", par), phase))
    }
    txdb <- quiet_txdb(write_tmp(x, if (layout == "gtf") ".gtf" else ".gff3"))
    cds <- coding(txdb)
    expect_equal(length(cds), 1L)              # one transcript, so the gene is counted once
    expect_equal(sum(width(reduce(cds[[1]]))), sum(width(cds[[1]])))
    sq <- cds_seq(cds, g)
    expect_in_frame(sq)
    # every codon of the ORF except one or two at the slippage site
    all_codons <- codons(paste(j, collapse = "")); got <- codons(sq)
    lost <- length(all_codons) - length(got)
    expect_true(lost %in% 1:2)
    first <- which(c(got, "") != all_codons[seq_len(length(got) + 1L)])[1] - 1L
    expect_gte(first, E %/% 3L - 1L)
    expect_equal(got[(E %/% 3L + 1L):length(got)], tail(all_codons, length(got) - E %/% 3L))
    # exons cover the same bases (the CDS is contiguous in the transcript)
    expect_equal(sum(width(GenomicFeatures::exonsBy(txdb, "tx")[[1]])), unname(nchar(sq)))
  }
})

test_that("+1 frameshift: every codon kept, in frame", {
  set.seed(2)
  for (E in 90:92) {
    j <- sim_orf(80)
    g <- paste0(strrep("C", 50), paste(j[1:E], collapse = ""), "T", paste(j[-(1:E)], collapse = ""))
    x <- c("##gff-version 3", row3("c1", "gene", 51, nchar(g), "+", "ID=gene-T;Name=T"),
           row3("c1", "mRNA", 51, nchar(g), "+", "ID=rna-T;Parent=gene-T"),
           row3("c1", "exon", 51, nchar(g), "+", "ID=ex1;Parent=rna-T"),
           row3("c1", "CDS", c(51, 52 + E), c(50 + E, nchar(g)), "+", "ID=cds-T;Parent=rna-T",
                c(0, (3 - E %% 3) %% 3)))
    sq <- cds_seq(coding(quiet_txdb(write_tmp(x, ".gff3"))), g)
    expect_in_frame(sq)
    expect_equal(unname(sq), paste(j, collapse = ""))
  }
})

test_that("trans-spliced parts: transcript order, own reading frame, shared gene id", {
  # nad5 layout: exons 1-2 (+) downstream of exons 4-5 (+), exon 3 on the other strand
  set.seed(3)
  j <- paste(sim_orf(120), collapse = "")
  ex <- substring(j, c(1, 101, 201, 224, 300), c(100, 200, 223, 299, 360))
  pad <- strrep("C", 40)
  g <- paste0(pad, ex[4], pad, ex[5], pad, ex[1], pad, ex[2], pad, rc(ex[3]), pad)
  s <- c(regexpr(ex[1], g), regexpr(ex[2], g), regexpr(rc(ex[3]), g), regexpr(ex[4], g), regexpr(ex[5], g))
  e <- s + nchar(ex) - 1L
  str <- c("+", "+", "-", "+", "+")
  phase <- (3L - c(0L, cumsum(nchar(ex))[-5]) %% 3L) %% 3L
  gtf <- 'gene_id "nad5"; transcript_id "n";'
  ce <- e; ce[5] <- ce[5] - 3L
  x <- c(row3("c1", "transcript", 1, nchar(g), "?", gtf), row3("c1", "exon", s, e, str, gtf),
         row3("c1", "CDS", s, ce, str, gtf, phase), row3("c1", "stop_codon", e[5] - 2L, e[5], "+", gtf, 0))
  txdb <- quiet_txdb(write_tmp(x, ".gtf"))
  cds <- coding(txdb)[paste0("n_ts", 1:3)]
  sq <- cds_seq(cds, g)
  expect_in_frame(sq)
  expect_equal(unname(sq), substring(j, c(1, 202, 226), c(198, 222, 360)))
  tx <- GenomicFeatures::transcripts(txdb, columns = c("tx_name", "gene_id"))
  expect_equal(unique(as.character(tx$gene_id)), "nad5")
  # same gene as GFF3 with the CDS on the gene row: the parts stay with that gene
  x <- c("##gff-version 3", row3("c1", "gene", 1, nchar(g), "+", "ID=gene-nad5;Name=nad5"),
         row3("c1", "CDS", s, e, str, "ID=cds-n;Parent=gene-nad5", phase))
  txdb <- quiet_txdb(write_tmp(x, ".gff3"))
  cds <- coding(txdb)
  expect_equal(length(cds), 3L)
  expect_in_frame(cds_seq(cds, g))
  tx <- GenomicFeatures::transcripts(txdb, columns = c("tx_name", "gene_id"))
  expect_equal(length(unique(as.character(tx$gene_id))), 1L)
})

test_that("trans-spliced minus parts in a file sorted by coordinate stay together", {
  k <- ORFik:::trans_splice_parts(rep("exon", 3), c("c -", "c -", "c +"), c("-", "-", "+"),
                                  c(100L, 300L, 500L), c(200L, 400L, 600L))
  expect_equal(k, c(1L, 1L, 2L))
  k <- ORFik:::trans_splice_parts(rep("exon", 3), c("c -", "c -", "c +"), c("-", "-", "+"),
                                  c(300L, 100L, 500L), c(400L, 200L, 600L))
  expect_equal(k, c(1L, 1L, 2L))
})

test_that("cds_in_frame: frame break across an intron, short segments, missing phase", {
  f <- ORFik:::cds_in_frame
  r <- f(1:2, c(1L, 101L), c(10L, 120L), c(0L, 1L))      # 10 nt + phase 1: one base cut on each side
  expect_equal(r$b[1], 9L); expect_equal(r$a[2], 102L)
  expect_equal(sum(r$b - r$a + 1L) %% 3L, 0L)
  r <- f(1:2, c(1L, 101L), c(1L, 130L), c(2L, 1L))       # no complete codon in the first segment
  expect_equal(r$i, 2L); expect_equal(r$a, 102L); expect_equal((r$b - r$a + 1L) %% 3L, 0L)
  r <- f(1:2, c(1L, 101L), c(10L, 120L), c(NA, NA))      # no phase: continuous ORF
  expect_equal(r$a, c(1L, 101L)); expect_equal(r$b, c(10L, 120L))
  r <- f(1:2, c(1L, 1L), c(30L, 60L), c(0L, 1L))         # nested, other frame: the longest
  expect_equal(r$i, 2L); expect_equal((r$b - r$a + 1L) %% 3L, 0L)
})
