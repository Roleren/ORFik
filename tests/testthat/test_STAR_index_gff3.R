context("STAR index annotated junctions from GFF3")
library(ORFik)

# Toy genome with 4 annotated introns (3 on chr1 +, 1 on chr2 -), as GTF and as GFF3. The GFF3 has exons shared by
# two transcripts (Parent=t1,t2), which STAR's own --sjdbGTFtagExonParentTranscript Parent would treat as one
# transcript (2 junctions instead of 4).
star_gff3_toy <- function(dir) {
  set.seed(1)
  chr <- function() paste(sample(c("A", "C", "G", "T"), 8000, TRUE), collapse = "")
  c1 <- chr(); c2 <- chr()
  for (s in c(1101, 1401)) { substr(c1, s, s + 1) <- "GT"; substr(c1, s + 198, s + 199) <- "AG" }
  substr(c2, 2101, 2102) <- "CT"; substr(c2, 2499, 2500) <- "AC"
  fasta <- file.path(dir, "toy.fa")
  writeLines(c(">chr1", c1, ">chr2", c2), fasta)
  ex <- function(c, s, e, st, g, t) sprintf('%s\tt\texon\t%d\t%d\t.\t%s\t.\tgene_id "%s"; transcript_id "%s";',
                                           c, s, e, st, g, t)
  gtf <- file.path(dir, "toy.gtf")
  writeLines(c(ex("chr1", 1001, 1100, "+", "g1", "t1"), ex("chr1", 1301, 1400, "+", "g1", "t1"),
               ex("chr1", 1601, 1700, "+", "g1", "t1"), ex("chr1", 1001, 1100, "+", "g1", "t2"),
               ex("chr1", 1601, 1700, "+", "g1", "t2"), ex("chr2", 2001, 2100, "-", "g2", "t3"),
               ex("chr2", 2501, 2600, "-", "g2", "t3"), ex("chr2", 5001, 5300, "+", "g3", "t4")), gtf)
  gff3 <- file.path(dir, "toy.gff3")
  writeLines(c("##gff-version 3",
               "chr1\tt\tgene\t1001\t1700\t.\t+\t.\tID=gene:g1",
               "chr1\tt\tmRNA\t1001\t1700\t.\t+\t.\tID=transcript:t1;Parent=gene:g1",
               "chr1\tt\tmRNA\t1001\t1700\t.\t+\t.\tID=transcript:t2;Parent=gene:g1",
               "chr1\tt\texon\t1001\t1100\t.\t+\t.\tID=e1;Parent=transcript:t1,transcript:t2",
               "chr1\tt\texon\t1301\t1400\t.\t+\t.\tParent=transcript:t1",
               "chr1\tt\texon\t1601\t1700\t.\t+\t.\tParent=transcript:t1,transcript:t2",
               "chr1\tt\tCDS\t1050\t1100\t.\t+\t0\tParent=transcript:t1",
               "chr2\tt\tgene\t2001\t2600\t.\t-\t.\tID=gene:g2",
               "chr2\tt\tmRNA\t2001\t2600\t.\t-\t.\tID=transcript:t3;Parent=gene:g2",
               "chr2\tt\texon\t2001\t2100\t.\t-\t.\tParent=transcript:t3",
               "chr2\tt\texon\t2501\t2600\t.\t-\t.\tParent=transcript:t3",
               "chr2\tt\tncRNA\t5001\t5300\t.\t+\t.\tID=transcript:t4;Parent=gene:g3",
               "chr2\tt\texon\t5001\t5300\t.\t+\t.\tParent=transcript:t4",
               "##FASTA", ">junk", "ACGT"), gff3)
  list(fasta = fasta, gtf = gtf, gff3 = gff3)
}

run_index_script <- function(star, fasta, annotation, out) {
  script <- system.file("STAR_Aligner", "STAR_MAKE_INDEX.sh", package = "ORFik")
  system2("bash", c(script, "-o", out, "-S", star, "-m", "1", "-R", "2000000000", "-a", "1", "-T", "-",
                    "-f", fasta, "-g", annotation), stdout = FALSE, stderr = FALSE)
}

test_that("STAR_MAKE_INDEX.sh gives STAR GFF3 exons as GTF (one row per parent) and GTF exons unchanged", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  fake <- file.path(dir, "STAR")
  writeLines(c("#!/usr/bin/env bash", "prev=''",
               "for a in \"$@\"; do [ \"$prev\" = '--genomeDir' ] && d=$a; prev=$a; done",
               "mkdir -p \"$d\"; touch \"$d/Genome\" \"$d/SA\" \"$d/SAindex\" \"$d/genomeParameters.txt\""), fake)
  Sys.chmod(fake, "755")
  toy <- star_gff3_toy(dir)
  expect_identical(run_index_script(fake, toy$fasta, toy$gtf, file.path(dir, "gtf")), 0L)
  expect_identical(readLines(file.path(dir, "gtf", "genomeDir", "exons_for_star.gtf")), readLines(toy$gtf))

  gz <- gzfile(paste0(toy$gff3, ".gz"), "w"); writeLines(readLines(toy$gff3), gz); close(gz)
  for (annotation in c(toy$gff3, paste0(toy$gff3, ".gz"))) {
    out <- file.path(dir, paste0("index_", basename(annotation)))
    expect_identical(run_index_script(fake, toy$fasta, annotation, out), 0L)
    exons <- read.table(file.path(out, "genomeDir", "exons_for_star.gtf"), sep = "\t", quote = "")
    expect_identical(nrow(exons), 8L)
    expect_true(all(grepl('^gene_id "gene:g[123]"; transcript_id "transcript:t[1-4]";$', exons$V9)))
    expect_identical(sum(grepl('transcript_id "transcript:t2"', exons$V9)), 2L)
    expect_false(any(grepl("Parent=", exons$V9)))
  }
})

test_that("real STAR indexes the same annotated junctions from GFF3 as from GTF", {
  skip_on_os("windows")
  star <- Sys.which("STAR")
  if (!nzchar(star)) star <- path.expand("~/bin/STAR-2.7.4a/bin/Linux_x86_64/STAR")
  skip_if(!file.exists(star), "STAR is not available")
  dir <- withr::local_tempdir()
  toy <- star_gff3_toy(dir)
  sjdb <- lapply(c(gtf = toy$gtf, gff3 = toy$gff3), function(annotation) {
    out <- file.path(dir, paste0("index_", basename(annotation)))
    expect_identical(run_index_script(star, toy$fasta, annotation, out), 0L)
    readLines(file.path(out, "genomeDir", "sjdbList.out.tab"))
  })
  expect_length(sjdb$gtf, 4)
  expect_identical(sjdb$gff3, sjdb$gtf)
})
