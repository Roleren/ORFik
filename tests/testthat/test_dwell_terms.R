context("unified dwell model (dwell_terms)")
library(ORFik)
library(data.table)

gu <- sim_genome(n_genes = 400, n_codons = 220, seed = 21, extra = FALSE)
off_u <- -3:1
aa_lv_u <- sort(unique(GENETIC_CODE[sense]))
aa_of_u <- match(GENETIC_CODE[sense], aa_lv_u)
# planted effects centred like the model (weights = codon frequency, uniform codon sampling here), so "outside the
# ORF = average codon" holds and state effects are comparable
centre_aa <- function(a) a - sum(a * tabulate(aa_of_u, 20)) / 61
centre_syn <- function(s) s - ave(s, aa_of_u)
set.seed(22)
aa_u <- lapply(off_u, function(k) centre_aa(rnorm(20, 0, 0.4)))
syn_u <- lapply(off_u, function(k) centre_syn(rnorm(61, 0, 0.15)))
pure <- function(M) { w <- outer(tabulate(aa_of_u, 20), tabulate(aa_of_u, 20)); r <- rowSums(M * w) / rowSums(w)
  M2 <- M - r; c2 <- colSums(M2 * w) / colSums(w); sweep(M2, 2, c2) }
M_ep <- matrix(0, 20, 20); iP <- match("P", aa_lv_u); iG <- match("G", aa_lv_u)
M_ep[iP, iP] <- 0.8; M_ep[iG, iG] <- -0.6
M_ep <- pure(M_ep)
states_u <- c("#:ATG" = 1.2, "#+1:ATG" = 0.4, "&-1:TAA" = 0.2, "&-1:TAG" = 0.2, "&-1:TGA" = 0.2,
              "&:TAA" = 1.0, "&:TAG" = 1.4, "&:TGA" = 0.7, "&+1:TAA" = -1, "&+1:TAG" = -1, "&+1:TGA" = -1)
ramp_u <- seq(0.6, 0.05, length.out = 10)
reads_u <- sim_udm_reads(gu, off_u, aa_u, syn_u, list(list(o = c(-2, -1), M = M_ep)), states_u, ramp_u,
                         mean_per_codon = 10, seed = 23)
design_u <- codon_dwell_design(gu$cds, gu$fa, offsets = off_u, trim_start = 20, trim_end = 10)
pairs_u <- list(c(-2L, -1L), c(-1L, 0L))
fit_u <- function(...) {
  args <- list(reads = list(sim = reads_u), design = design_u, windows = list(w3_1 = -3:1),
               pairs = pairs_u, min_reads_gene = 50, min_genes = 20, verbose = FALSE, register_gate = "off")
  a2 <- list(...); args[names(a2)] <- a2
  do.call(dwell_terms_model, args)
}

test_that("term kernel with codon columns equals the codon kernel", {
  d <- design_u
  dx <- ORFik:::udm_extend_design(d)
  tm <- ORFik:::udm_terms(dx, off_u, "codon")
  cnt <- ORFik:::codon_dwell_counts(reads_u, d)
  sel <- ORFik:::codon_dwell_rows(d, rep(TRUE, nrow(d$codes)))
  set.seed(1); b <- rnorm(tm$P, 0, 0.2)
  e1 <- ORFik:::codon_dwell_eval(d, sel, cnt$y, b, hessian = TRUE, scores = TRUE)
  e2 <- ORFik:::udm_eval(dx, tm, sel, cnt$y, b, hessian = TRUE, scores = TRUE, threads = 2L)
  for (k in c("gradient", "hessian_raw", "xp", "score", "deviance", "null_deviance"))
    expect_equal(e2[[k]], e1[[k]], tolerance = 1e-10, info = k)
  # an amplitude column with value 1 on every level equals the sum of the one-hot parameters at equal values
  sp <- tm; sp$spec$amp[1] <- TRUE; sp$spec$ampval[[1]] <- c(0, rep(1, 60))
  b2 <- b; b2[1:60] <- 0.3
  b3 <- b2; b3[1] <- 0.3
  e3 <- ORFik:::udm_eval(dx, tm, sel, cnt$y, b2, hessian = FALSE)
  e4 <- ORFik:::udm_eval(dx, sp, sel, cnt$y, b3, hessian = FALSE)
  expect_equal(e3$deviance, e4$deviance, tolerance = 1e-10)
})

test_that("main terms are an exact reparameterisation of codon_dwell_model (aa + syn = beta + const per offset)", {
  ref <- codon_dwell_model(reads = list(sim = reads_u), design = design_u, windows = list(w3_1 = -3:1),
                           min_reads_gene = 50, min_genes = 20, verbose = FALSE, ridge = 0, register_gate = "off")
  res <- fit_u(classes = "main", ridge = 0)
  ct <- dwell_terms_to_codon_table(res, window = "w3_1")
  m <- merge(ct, ref[, .(offset, codon, b_ref = beta)], by = c("offset", "codon"))
  expect_equal(nrow(m), 5 * 61)
  # converter re-centres unweighted: identical to the old betas
  expect_equal(m$beta, m$b_ref, tolerance = 1e-8)
  # raw aa + syn differ from the old betas by one constant per offset (frequency-weighted centring)
  raw <- merge(res[term_class == "syn", .(offsets, codon = level1, s = estimate)],
               res[term_class == "aa", .(offsets, aa = level1, a = estimate)][
                 , .(offsets, aa, a)], by = "offsets", allow.cartesian = TRUE)[GENETIC_CODE[codon] == aa]
  raw[, offset := as.integer(offsets)]
  raw <- merge(raw, ref[, .(offset, codon, b_ref = beta)], by = c("offset", "codon"))
  d <- raw[, .(spread = diff(range(a + s - b_ref))), by = offset]
  expect_lt(max(d$spread), 1e-8)
  expect_equal(attr(res, "summary")$heldout_deviance_explained, attr(ref, "summary")$heldout_deviance_explained,
               tolerance = 1e-8)
  # weighted sum-to-zero: aa over amino acids, syn within each amino acid
  a <- res[term_class == "aa"]
  expect_lt(max(abs(a[, sum(weight * estimate), by = offsets]$V1)), 1e-10)
  s <- res[term_class == "syn"][, aa := GENETIC_CODE[level1]]
  expect_lt(max(abs(s[, sum(weight * estimate), by = .(offsets, aa)]$V1)), 1e-10)
})

test_that("simulation recovers planted aa, syn, pair, state and ramp effects", {
  res <- fit_u(pool = TRUE, pair_lambda = 0.1)
  s <- attr(res, "summary")
  expect_true(all(s$status == "ok"))
  a <- res[term_class == "aa"]
  tru <- unlist(lapply(seq_along(off_u), function(k) aa_u[[k]]))[
    (match(as.integer(a$offsets), off_u) - 1) * 20 + match(a$level1, aa_lv_u)]
  expect_gt(cor(a$estimate, tru), 0.97)
  expect_lt(max(abs(a$estimate - tru)), 0.15)
  sy <- res[term_class == "syn"]
  trs <- unlist(syn_u)[(match(as.integer(sy$offsets), off_u) - 1) * 61 + match(sy$level1, sense)]
  expect_gt(cor(sy$estimate, trs), 0.9)
  pp <- res[term == "E-P:P-P"]; gg <- res[term == "E-P:G-G"]
  expect_lt(abs(pp$estimate - M_ep[iP, iP]), 0.12)
  expect_lt(abs(gg$estimate - M_ep[iG, iG]), 0.15)
  expect_lt(max(abs(res[term_class == "pair" & site == "P-A"]$estimate)), 0.25)
  # pure interaction: weighted sums over each amino acid ~ 0
  pr <- res[term_class == "pair" & site == "E-P"]
  expect_lt(max(abs(pr[, sum(n_obs * estimate), by = level1]$V1 / pr[, sum(n_obs), by = level1]$V1)), 1e-8)
  st <- res[term_class == "state"]
  ts <- states_u[st$term]
  expect_true(all(abs(st$estimate - ts) < pmax(4 * st$se, 0.08)))
  rp <- res[term_class == "ramp" & term %in% paste0("ramp:", 3:12)]
  expect_lt(max(abs(rp$estimate - ramp_u[as.integer(sub("ramp:", "", rp$term)) - 2])), 0.08)
  expect_true(all(c("support", "stratum", "scope", "model_version") %in% colnames(res)))
})

test_that("library fits: amplitudes on consensus shapes, composition, converters", {
  cons <- fit_u(pool = TRUE, pair_lambda = 0.1, scope = "consensus:sim")
  # library with the Pro-Pro cell doubled
  M2 <- M_ep; M2[iP, iP] <- 2 * M_ep[iP, iP]
  r2 <- sim_udm_reads(gu, off_u, aa_u, syn_u, list(list(o = c(-2, -1), M = M2)), states_u, ramp_u,
                      mean_per_codon = 10, seed = 24)
  lib <- fit_u(reads = list(l1 = reads_u, l2 = r2), consensus = cons)
  am <- lib[term_class == "amplitude"]
  expect_setequal(unique(am$term), c("pair_block:E-P", "pair_block:P-A", "cell:E-P:P-P", "motif:PPP@-3", "motif:PPP@-2"))
  expect_lt(abs(am[library == "l1" & term == "cell:E-P:P-P"]$amplitude - 1), 0.15)
  # doubling the raw cell doubles its pure part up to its margins (absorbed by the main effects) and shrinkage
  expect_lt(abs(am[library == "l2" & term == "cell:E-P:P-P"]$amplitude /
                  am[library == "l1" & term == "cell:E-P:P-P"]$amplitude - 2), 0.35)
  expect_lt(abs(am[library == "l1" & term == "pair_block:E-P"]$amplitude - 1), 0.3)
  expect_false(any(lib$term_class %in% c("pair", "motif")))
  # composition: eta per position from the table correlates with the planted log rate
  seqs <- setNames(gu$seqs[1:50], names(gu$cds)[1:50])
  e <- dwell_terms_eta(cons, seqs, window = "w3_1")
  expect_equal(nrow(e), sum(nchar(seqs) / 3))
  expect_setequal(unique(e$orf), names(seqs))
  expect_equal(e$eta, e$dw_main + e$dw_pair + e$dw_motif + e$dw_state)
  el <- dwell_terms_eta(lib[library == "l2"], seqs, consensus = cons, window = "w3_1")
  # library l2 composition has the doubled PP cell
  expect_gt(max(el$dw_pair), max(e$dw_pair) * 1.5)
  # converters
  ct <- dwell_terms_to_codon_table(cons, window = "w3_1")
  expect_lt(max(abs(ct[, sum(beta), by = offset]$V1)), 1e-8)
  tok <- dwell_terms_to_token_table(cons, window = "w3_1")
  expect_true(all(c("###", "%%%", "&&&", "TAA") %in% tok$seqs))
  cs <- dwell_terms_to_coveragesim_dwell(cons, window = "w3_1")
  expect_equal(nrow(cs), 5 * 61)
  sp <- dwell_terms_spread(lib, data.frame(library = c("l1", "l2"), study = c("s1", "s1")))
  expect_true(all(c("sd_study", "sd_library", "amp_sd_library") %in% colnames(sp)))
  # initiation-inhibitor stratum: states only, on the consensus elongation prediction
  ii <- fit_u(reads = list(l1 = reads_u), elongation = FALSE, elong_terms = cons, classes = "states",
              stratum = "init_inhib")
  expect_setequal(unique(ii$term_class), "state")
  expect_true(all(ii$stratum == "init_inhib"))
  expect_lt(abs(ii[term == "#:ATG"]$estimate - 1.2), 0.1)
})

test_that("class shares: Shapley and sequential, aa first", {
  res <- fit_u(pool = TRUE, pair_lambda = 0.1, shares = TRUE, classes = c("main", "pairs"))
  sh <- attr(res, "shares")
  expect_equal(sh$term_class, c("aa", "syn", "pair"))
  expect_equal(sum(sh$shapley), sh$value_full[1], tolerance = 1e-10)
  expect_equal(sum(sh$sequential), sh$value_full[1], tolerance = 1e-10)
  expect_gt(sh[term_class == "pair"]$shapley, 0)
})

test_that("state design: #-1 with transcripts, start-stop ORFs", {
  # transcripts = CDS extended by 6 nt upstream (single exon genes on + strand only for simplicity)
  plus1 <- which(lengths(gu$cds) == 1 & as.character(unlist(unique(strand(gu$cds)))) == "+")[1:5]
  cds <- gu$cds[plus1]
  tx <- GRangesList(lapply(cds, function(x) { start(x) <- start(x) - 6; x }))
  sd <- dwell_state_design(cds, gu$fa, tx = tx)
  expect_true(all(sd$lead == 1L))
  expect_true(any(grepl("^#-1:", sd$levels$start)))
  # txdb-like CDS with inner metadata (exon_rank), only some ORFs with a transcript: still works
  u <- unlist(cds, use.names = FALSE); mcols(u)$exon_rank <- 2L; cds_m <- relist(u, cds)
  sdm <- dwell_state_design(cds_m, gu$fa, tx = tx[1:3])
  expect_equal(sum(sdm$lead), 3L)
  # a start-stop ORF (ATG TAA) gets the #& state
  orf <- GRangesList(s1 = GRanges("chrS", IRanges(start(cds[[1]])[1], width = 6), "+"))
  seq1 <- as.character(Biostrings::getSeq(Rsamtools::FaFile(gu$fa), orf[[1]]))
  if (substr(seq1, 4, 6) %in% stops) {
    sd2 <- dwell_state_design(orf, gu$fa)
    expect_true(any(startsWith(sd2$levels$start, "#&:")))
  }
})

test_that("speed: main-only dwell_terms_model is at most ~2x codon_dwell_model", {
  skip_on_cran()
  t1 <- system.time(codon_dwell_model(reads = list(sim = reads_u), design = design_u, windows = list(w3_1 = -3:1),
                                      min_reads_gene = 50, min_genes = 20, verbose = FALSE, register_gate = "off"))[3]
  t2 <- system.time(fit_u(classes = "main"))[3]
  expect_lt(t2, 2.5 * t1 + 1)
})

test_that("dwell_terms_counts: summed count objects give the pooled fit", {
  sd <- dwell_state_design(design_u$cds, gu$fa)
  half <- seq_along(reads_u) %% 2 == 0
  c1 <- dwell_terms_counts(list(a = reads_u[half]), design_u, sd)
  c2 <- dwell_terms_counts(list(b = reads_u[!half]), design_u, sd)
  r1 <- fit_u(reads = list(a = reads_u[half], b = reads_u[!half]), pool = TRUE, pair_lambda = 0.1, state_design = sd)
  r2 <- fit_u(reads = list(pooled = c1 + c2), pool = TRUE, pair_lambda = 0.1, state_design = sd)
  expect_equal(r2$estimate, r1$estimate, tolerance = 1e-10)
  expect_equal(r2$term, r1$term)
  # count objects need no shifting tables even with end_bias (the end bias was applied when counting)
  r3 <- fit_u(reads = list(pooled = c1 + c2), pool = TRUE, pair_lambda = 0.1, state_design = sd, end_bias = TRUE)
  expect_true(all(grepl("end_bias = 0", attr(r3, "summary")$status)))
})

test_that("lean model: named pair cells as single terms, library amplitudes on them", {
  lean <- fit_u(pool = TRUE, classes = c("main", "motifs", "states"), cells = c("E-P:P-P", "E-P:G-G"),
                scope = "consensus:sim")
  pc <- lean[term_class == "pair"]
  expect_setequal(pc$term, c("E-P:P-P", "E-P:G-G"))
  expect_lt(abs(pc[term == "E-P:P-P"]$estimate - M_ep[iP, iP]), 0.15)
  expect_lt(abs(pc[term == "E-P:G-G"]$estimate - M_ep[iG, iG]), 0.15)
  lib <- fit_u(reads = list(l1 = reads_u), consensus = lean, classes = c("main", "motifs", "states"))
  am <- lib[term_class == "amplitude"]
  expect_true(all(c("cell:E-P:P-P", "cell:E-P:G-G") %in% am$term))
  expect_false(any(startsWith(am$term, "pair_block:")))
  expect_lt(abs(am[term == "cell:E-P:P-P"]$amplitude - 1), 0.2)
  e <- dwell_terms_eta(lib, setNames(gu$seqs[1:20], names(gu$cds)[1:20]), consensus = lean, window = "w3_1")
  expect_true(any(e$dw_pair != 0))
})
