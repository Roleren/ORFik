# Shared by test_codon_dwell.R and test_codon_dwell_model.R
library(ORFik)
# Simulated genome: random CDSs on one chromosome (both strands, some with two exons), P-site counts drawn from
# E[y_gi] = mu_g * exp(sum_k beta_k[codon at offset k]) with known betas.
sense <- names(GENETIC_CODE)[GENETIC_CODE != "*"]
stops <- names(GENETIC_CODE)[GENETIC_CODE == "*"]

sim_genome <- function(n_genes = 300, n_codons = 200, seed = 1, extra = TRUE) {
  set.seed(seed)
  cds_seqs <- vapply(seq_len(n_genes), function(i)
    paste0("ATG", paste(sample(sense, n_codons - 2, TRUE), collapse = ""),
           sample(stops, 1)), character(1))
  if (extra) { # edge cases, all must be dropped by codon_dwell_design
    cds_seqs <- c(cds_seqs,
                  short = paste0("ATG", paste(sample(sense, 20, TRUE), collapse = ""), "TAA"),
                  not_mod3 = paste0("ATG", paste(sample(sense, 150, TRUE), collapse = ""), "TAAG"),
                  has_N = paste0("ATG", paste(sample(sense, 100, TRUE), collapse = ""), "NNN",
                                 paste(sample(sense, 100, TRUE), collapse = ""), "TAA"),
                  internal_stop = paste0("ATG", paste(sample(sense, 100, TRUE), collapse = ""), "TGA",
                                         paste(sample(sense, 100, TRUE), collapse = ""), "TAA"))
  }
  nms <- c(paste0("gene", seq_len(n_genes)), names(cds_seqs)[-seq_len(n_genes)])
  if (extra) nms[(n_genes + 1):length(nms)] <- c("short", "not_mod3", "has_N", "internal_stop")
  minus <- seq_along(cds_seqs) %% 2 == 0
  two_exons <- seq_along(cds_seqs) %% 3 == 0
  spacer <- 50; intron <- 40
  chr <- character(); pos <- 1; grl <- list()
  for (i in seq_along(cds_seqs)) {
    s <- cds_seqs[i]
    if (minus[i]) s <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(s)))
    L <- nchar(s)
    chr <- c(chr, paste(sample(c("A", "C", "G", "T"), spacer, TRUE), collapse = ""))
    start <- pos + spacer
    if (two_exons[i]) {
      cut <- 3 * 17 + 1
      chr <- c(chr, substr(s, 1, cut), paste(sample(c("A", "C", "G", "T"), intron, TRUE), collapse = ""),
               substr(s, cut + 1, L))
      ex <- IRanges(c(start, start + cut + intron), c(start + cut - 1, start + intron + L - 1))
      pos <- start + intron + L
    } else {
      chr <- c(chr, s)
      ex <- IRanges(start, width = L)
      pos <- start + L
    }
    st <- if (minus[i]) "-" else "+"
    gr <- GRanges("chrS", ex, st)
    if (minus[i]) gr <- rev(gr)
    grl[[nms[i]]] <- gr
  }
  genome <- Biostrings::DNAStringSet(c(chrS = paste0(paste(chr, collapse = ""),
                                                     paste(rep("A", spacer), collapse = ""))))
  fa <- tempfile(fileext = ".fasta")
  Biostrings::writeXStringSet(genome, fa)
  Rsamtools::indexFa(fa)
  list(cds = GRangesList(grl), fa = fa, seqs = cds_seqs, n_genes = n_genes)
}

# Draw P-site counts with known betas; returns GRanges with score (one range per codon with reads, frame 0)
sim_reads <- function(g, offsets, beta, mean_per_codon = 8, seed = 2, trim = c(20, 10)) {
  set.seed(seed)
  out <- list()
  for (i in seq_len(g$n_genes)) {
    s <- g$seqs[i]; n <- nchar(s) / 3
    cod <- substring(s, seq(1, 3 * n - 2, 3), seq(3, 3 * n, 3))
    p <- (trim[1] + 1):(n - trim[2]) # P-site codons simulated (as in the model)
    eta <- numeric(length(p))
    for (k in seq_along(offsets)) eta <- eta + beta[[k]][match(cod[p + 1 + offsets[k]], sense)]
    mu_g <- mean_per_codon * exp(rnorm(1, 0, 0.7))
    y <- rpois(length(p), mu_g * exp(eta) / mean(exp(eta)))
    keep <- y > 0
    out[[i]] <- data.table(gene = i, tx = 3 * (p[keep] - 1) + 1, y = y[keep])
  }
  dt <- rbindlist(out)
  gr <- pmapFromTranscriptF(IRanges(dt$tx, width = 1), g$cds[dt$gene], removeEmpty = TRUE)
  gr <- unlist(gr, use.names = FALSE)
  stopifnot(length(gr) == nrow(dt))
  mcols(gr) <- NULL
  gr$score <- dt$y
  sort(gr)
}

