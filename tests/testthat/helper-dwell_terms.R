# Simulation helper for the unified dwell model (test_dwell_terms.R); uses helper-codon_dwell.R (sense, sim_genome)
# Planted: aa main + syn per offset, pair cells (pure), PPP motif, states (#, #+1, &-1, &, &+1) and a ramp.
sim_udm_reads <- function(g, offsets, aa_eff, syn_eff, pair_eff = list(), states = c(), ramp = c(),
                          mean_per_codon = 8, seed = 2) {
  set.seed(seed)
  aa_lv <- sort(unique(GENETIC_CODE[sense]))
  out <- list()
  for (i in seq_len(g$n_genes)) {
    s <- g$seqs[i]; n <- nchar(s) / 3
    cod <- substring(s, seq(1, 3 * n - 2, 3), seq(3, 3 * n, 3))
    p <- 1:n                         # P-site codons (all, incl. stop in P)
    eta <- numeric(n)
    ci <- function(k) { t <- p + 1 + k; ok <- t >= 1 & t <= n - 1; v <- rep(NA_integer_, n); v[ok] <- match(cod[t[ok]], sense); v }
    for (k in seq_along(offsets)) {
      c0 <- ci(offsets[k]); ok <- !is.na(c0)
      a0 <- match(GENETIC_CODE[sense][c0[ok]], aa_lv)
      eta[ok] <- eta[ok] + aa_eff[[k]][a0] + syn_eff[[k]][c0[ok]]
    }
    for (pe in pair_eff) {
      c1 <- ci(pe$o[1]); c2 <- ci(pe$o[2]); ok <- !is.na(c1) & !is.na(c2)
      a1 <- match(GENETIC_CODE[sense][c1[ok]], aa_lv); a2 <- match(GENETIC_CODE[sense][c2[ok]], aa_lv)
      eta[ok] <- eta[ok] + pe$M[cbind(a1, a2)]
    }
    st <- cod[n]
    lab <- rep(NA_character_, n)
    if (length(states)) {
      add <- function(pos, key) if (!is.na(states[key])) eta[pos] <<- eta[pos] + states[key]
      add(1, "#:ATG"); add(2, "#+1:ATG"); add(n - 2, paste0("&-1:", st)); add(n - 1, paste0("&:", st))
      add(n, paste0("&+1:", st))
    }
    if (length(ramp)) { r <- 3:(2 + length(ramp)); eta[r] <- eta[r] + ramp }
    mu_g <- mean_per_codon * exp(rnorm(1, 0, 0.5))
    y <- rpois(n, mu_g * exp(eta) / mean(exp(eta)))
    keep <- y > 0
    out[[i]] <- data.table(gene = i, tx = 3 * (p[keep] - 1) + 1, y = y[keep])
  }
  dt <- rbindlist(out)
  gr <- unlist(pmapFromTranscriptF(IRanges(dt$tx, width = 1), g$cds[dt$gene], removeEmpty = TRUE), use.names = FALSE)
  mcols(gr) <- NULL; gr$score <- dt$y
  sort(gr)
}
