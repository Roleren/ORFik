context("codon dwell model")
library(ORFik)

gm <- sim_genome(n_genes = 260, n_codons = 180, seed = 11)
off_m <- -3:1
set.seed(12)
beta_m <- lapply(off_m, function(k) { b <- rnorm(61, 0, 0.3); b - mean(b) })
reads_m <- sim_reads(gm, off_m, beta_m, mean_per_codon = 6, seed = 13)
design_m <- codon_dwell_design(gm$cds, gm$fa, offsets = off_m, trim_start = 20, trim_end = 10)
win_m <- list(EPA = -2:0, w3_1 = -3:1)
fit_m <- function(..., reads = reads_m, design = design_m) {
  args <- utils::modifyList(list(min_reads_gene = 50, min_genes = 20, verbose = FALSE, windows = win_m),
                            list(...))
  do.call(codon_dwell_model, c(list(reads = reads, design = design), args))
}

test_that("codon_dwell_model with ridge 0 equals codon_dwell per window", {
  res <- fit_m(ridge = 0, heldout = TRUE)
  s <- attr(res, "summary")
  expect_equal(s$window, c("EPA", "w3_1"))
  expect_true(all(s$status == "ok")); expect_true(all(s$quality == "ok"))
  ref_w <- codon_dwell(reads = reads_m, design = design_m, min_reads_gene = 50, heldout = TRUE,
                       verbose = FALSE, register_gate = "off")
  r_w <- res[window == "w3_1"]
  expect_equal(r_w$beta, ref_w$beta, tolerance = 1e-10)
  expect_equal(r_w$se, ref_w$se, tolerance = 1e-8)
  expect_equal(s[window == "w3_1"]$heldout_deviance_explained,
               attr(ref_w, "summary")$heldout_deviance_explained, tolerance = 1e-8)
  # EPA window = a separate fit on the same rows (a design built for -2:0 with the same trimming)
  d_epa <- codon_dwell_design(gm$cds, gm$fa, offsets = -2:0, trim_start = 20, trim_end = 10)
  ref_e <- codon_dwell(reads = reads_m, design = d_epa, min_reads_gene = 50, verbose = FALSE)
  expect_equal(res[window == "EPA"]$beta, ref_e$beta, tolerance = 1e-10)
  expect_equal(res[window == "EPA"]$se, ref_e$se, tolerance = 1e-8)
  # EPA fit is not the E/P/A slice of the wide window
  expect_gt(max(abs(res[window == "EPA"]$beta - res[window == "w3_1" & offset %in% -2:0]$beta)), 1e-4)
  # reference-contrast SEs: NA only for the reference codon
  expect_true(all(is.na(res[codon == sense[1]]$se_ref)))
  expect_false(anyNA(res[codon != sense[1]]$se_ref))
})

test_that("default ridge and line search barely move the estimates; threads do not change them", {
  r0 <- fit_m(ridge = 0, heldout = FALSE)
  r1 <- fit_m(heldout = FALSE)
  expect_lt(max(abs(r0$beta - r1$beta)), 1e-4)
  expect_gt(attr(r1, "summary")$lambda[1], 0)
  r2 <- fit_m(heldout = FALSE, threads = 2L)
  expect_equal(r1$beta, r2$beta, tolerance = 1e-10)
  # truth recovered
  truth <- unlist(beta_m)
  expect_gt(cor(r1[window == "w3_1"]$beta, truth), 0.95)
})

test_that("fused counting, fst files and transcript tables give the same counts and fits", {
  ref <- ORFik:::codon_dwell_counts(reads_m, design_m)
  inp <- ORFik:::codon_dwell_psite_input(reads_m)
  expect_identical(ORFik:::codon_dwell_input_counts(inp, design_m)$counts$y, ref$y)
  expect_identical(ORFik:::codon_dwell_input_counts(inp, design_m)$counts$gene_total, ref$gene_total)
  # reads outside CDSs, other frames and unstranded reads: fused path = map + count
  set.seed(7)
  r3 <- GRanges("chrS", IRanges(sample(max(end(unlist(gm$cds))) + 100, 20000, TRUE), width = 1),
                sample(c("+", "-", "*"), 20000, TRUE), score = rpois(20000, 3) + 1L)
  expect_identical(ORFik:::codon_dwell_input_counts(ORFik:::codon_dwell_psite_input(r3), design_m)$counts,
                   ORFik:::codon_dwell_counts(r3, design_m))
  # ofst-like fst file (seqnames, start, width, strand, size, score)
  f <- tempfile(fileext = ".ofst")
  dt <- data.table(seqnames = factor(as.character(seqnames(reads_m))), start = start(reads_m),
                   width = width(reads_m), strand = factor(as.character(strand(reads_m)), levels = c("+", "-", "*")),
                   size = 30L, score = as.integer(reads_m$score))
  fst::write_fst(dt, f)
  expect_identical(ORFik:::codon_dwell_input_counts(ORFik:::codon_dwell_psite_input(f), design_m)$counts$y, ref$y)
  # transcript table (P-sites in CDS coordinates)
  tx <- pmapToTranscriptF(reads_m, design_m$cds[as.integer(findOverlaps(reads_m, design_m$cds, select = "first"))])
  ttab <- data.table(tx = names(design_m$cds)[as.integer(findOverlaps(reads_m, design_m$cds, select = "first"))],
                     pos = start(tx), score = reads_m$score)
  expect_equal(ORFik:::codon_dwell_input_counts(ORFik:::codon_dwell_psite_input(ttab), design_m)$counts$y, ref$y)
  r_gr <- fit_m(heldout = FALSE)
  r_f <- fit_m(heldout = FALSE, reads = f)
  r_t <- fit_m(heldout = FALSE, reads = ttab)
  expect_equal(r_f$beta, r_gr$beta, tolerance = 1e-12)
  expect_equal(r_t$beta, r_gr$beta, tolerance = 1e-12)
  expect_equal(unique(r_f$library), sub("\\.ofst$", "", basename(f)))
})

test_that("gene subset (pre-subset transcript table) equals a design of those CDSs", {
  sub_tx <- names(design_m$cds)[seq(1, length(design_m$cds), by = 2)]
  r_sub <- fit_m(ridge = 0, heldout = FALSE, genes = data.frame(tx_name = sub_tx))
  d_sub <- codon_dwell_design(gm$cds[sub_tx], gm$fa, offsets = off_m, trim_start = 20, trim_end = 10)
  ref <- codon_dwell(reads = reads_m, design = d_sub, min_reads_gene = 50, verbose = FALSE)
  expect_equal(r_sub[window == "w3_1"]$beta, ref$beta, tolerance = 1e-10)
  expect_equal(attr(r_sub, "summary")$n_genes[1], attr(ref, "summary")$n_genes)
  expect_error(fit_m(genes = c("nope1", "nope2")), "none of the genes")
})

test_that("amino acid layer and amino acid fit", {
  res <- fit_m(heldout = FALSE, aa = "fit")
  # layer: inverse-variance weighted mean per amino acid, syn_dev = beta - aa_beta
  x <- res[window == "w3_1" & offset == 0 & aa == "L"]
  expect_equal(x$aa_beta[1], sum(x$beta / x$se^2) / sum(1 / x$se^2))
  expect_equal(x$syn_dev, x$beta - x$aa_beta)
  expect_equal(x$n_codons[1], 6L)
  expect_true(all(res[window == "w3_1" & aa == "M"]$syn_dev == 0))
  # amino acid fit: one row per amino acid and offset, codon NA, sum-to-zero
  a <- res[window == "w3_1_aa"]
  expect_equal(nrow(a), 20L * 5L) # 20 amino acids x 5 offsets (stop codons are not features)
  expect_true(all(is.na(a$codon)))
  expect_equal(a[offset == 0, sum(beta)], 0, tolerance = 1e-8)
  # amino acid level truth: betas shared by synonymous codons are recovered
  aa_s <- unname(GENETIC_CODE[sense])
  set.seed(21)
  b_aa <- lapply(off_m, function(k) { v <- setNames(rnorm(20, 0, 0.4), unique(aa_s)); b <- v[aa_s]; b - mean(b) })
  rd <- sim_reads(gm, off_m, b_aa, mean_per_codon = 6, seed = 22)
  ra <- fit_m(reads = rd, heldout = FALSE, aa = "fit")[window == "w3_1_aa"]
  truth <- vapply(seq_len(nrow(ra)), function(i) b_aa[[match(ra$offset[i], off_m)]][match(ra$aa[i], aa_s)], 1)
  truth <- ave(truth, ra$offset, FUN = function(v) v - mean(v))
  expect_gt(cor(ra$beta, truth), 0.97)
})

test_that("pooled fit equals the fit of summed counts", {
  r2 <- reads_m; r2$score <- r2$score * 2L
  p <- codon_dwell_model(reads = list(a = reads_m, b = reads_m), design = design_m, windows = win_m,
                         pool = TRUE, ridge = 0, heldout = FALSE, min_reads_gene = 100, min_genes = 20,
                         verbose = FALSE)
  d <- codon_dwell_model(reads = r2, design = design_m, windows = win_m, ridge = 0, heldout = FALSE,
                         min_reads_gene = 100, min_genes = 20, verbose = FALSE)
  expect_equal(unique(p$library), "pooled")
  expect_equal(p$beta, d$beta, tolerance = 1e-10)
  expect_equal(attr(p, "summary")$n_genes, attr(d, "summary")$n_genes)
})

test_that("too few genes gives a status, NA betas and quality failed", {
  res <- fit_m(heldout = FALSE, min_genes = 10000)
  s <- attr(res, "summary")
  expect_true(all(grepl("^only .* genes", s$status)))
  expect_true(all(s$quality == "failed"))
  expect_true(all(is.na(res$beta)))
})

test_that("cache: reused while inputs and parameters are unchanged, refit otherwise", {
  cdir <- tempfile("cdm_cache_")
  f <- tempfile(fileext = ".ofst")
  dt <- data.table(seqnames = factor(as.character(seqnames(reads_m))), start = start(reads_m),
                   width = 1L, strand = factor(as.character(strand(reads_m)), levels = c("+", "-", "*")),
                   score = as.integer(reads_m$score))
  fst::write_fst(dt, f)
  r1 <- fit_m(reads = c(libA = f), heldout = FALSE, cache_dir = cdir)
  expect_false(attr(r1, "summary")$cached[1])
  expect_true(file.exists(file.path(cdir, "libA.rds")))
  r2 <- fit_m(reads = c(libA = f), heldout = FALSE, cache_dir = cdir)
  expect_true(all(attr(r2, "summary")$cached))
  expect_equal(r2$beta, r1$beta)
  # another parameter -> refit
  r3 <- fit_m(reads = c(libA = f), heldout = FALSE, cache_dir = cdir, min_reads_gene = 60)
  expect_false(attr(r3, "summary")$cached[1])
  # input file rewritten (new mtime / size) -> refit
  fst::write_fst(dt[seq_len(nrow(dt) - 10)], f)
  Sys.setFileTime(f, Sys.time() + 5)
  r4 <- fit_m(reads = c(libA = f), heldout = FALSE, cache_dir = cdir, min_reads_gene = 60)
  expect_false(attr(r4, "summary")$cached[1])
  expect_true(attr(fit_m(reads = c(libA = f), heldout = FALSE, cache_dir = cdir,
                         min_reads_gene = 60), "summary")$cached[1])
  # content hash: a rewrite that keeps size and mtime is detected only with cache_hash = TRUE
  rh <- fit_m(reads = c(libA = f), heldout = FALSE, cache_dir = cdir, min_reads_gene = 60, cache_hash = TRUE)
  expect_false(attr(rh, "summary")$cached[1])
  mt <- file.mtime(f); dt2 <- copy(dt[seq_len(nrow(dt) - 10)]); dt2$score[1:5] <- dt2$score[1:5] + 1L
  fst::write_fst(dt2, f); Sys.setFileTime(f, mt)
  expect_false(attr(fit_m(reads = c(libA = f), heldout = FALSE, cache_dir = cdir, min_reads_gene = 60,
                          cache_hash = TRUE), "summary")$cached[1])
  expect_false(ORFik:::codon_dwell_file_key(f, hash = TRUE)$hash == "")
  # in-memory reads are not cached
  r5 <- fit_m(heldout = FALSE, cache_dir = cdir)
  expect_false(attr(r5, "summary")$cached[1])
  # design cache keyed on CDSs, fasta and parameters
  d1 <- codon_dwell_design_cached(gm$cds, gm$fa, offsets = off_m, cache_dir = cdir, verbose = FALSE)
  d2 <- codon_dwell_design_cached(gm$cds, gm$fa, offsets = off_m, cache_dir = cdir, verbose = FALSE)
  expect_identical(d1$codes, d2$codes)
  expect_equal(length(list.files(cdir, "^codon_dwell_design_")), 1L)
  codon_dwell_design_cached(gm$cds, gm$fa, offsets = -2:0, cache_dir = cdir, verbose = FALSE)
  expect_equal(length(list.files(cdir, "^codon_dwell_design_")), 2L)
  expect_identical(codon_dwell_design_signature(d1), codon_dwell_design_signature(design_m))
})

test_that("codon_dwell_model works on the ORFik template experiment", {
  df <- ORFik.template.experiment()
  df <- df[df$libtype == "RFP", ][1:2, ]
  res <- codon_dwell_model(df, windows = list(EPA = -2:0, w3_2 = -3:2), trim_start = 5, trim_end = 5,
                           min_cds_codons = 30, min_reads_gene = 10, min_genes = 5, mapper = "all",
                           register_gate = "off", verbose = FALSE)
  s <- attr(res, "summary")
  expect_equal(nrow(s), 4L)
  expect_true(all(s$status == "ok"))
  expect_equal(sort(unique(res$library)), sort(bamVarName(df)))
  expect_error(codon_dwell_windows("w99"), "Unknown window")
  expect_equal(codon_dwell_windows()$w10_5, -10:5)
})
