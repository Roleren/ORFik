# Ribosome-state terms of the unified dwell model (start / stop states, ramps) and the reference composition of
# dwell_terms into a log rate per codon position (dwell_terms_eta), plus converters to the older table shapes.

#' State design of the unified dwell model
#'
#' Per ORF (coding sequence including its stop codon), the ribosome positions
#' around initiation and termination that get state terms, in P-site codon
#' coordinates (codon 1 = start codon, n = stop codon):
#' \itemize{
#' \item \code{#-1:<start>} P site at codon 0 (start codon in the A site;
#' only when \code{tx} is given, so the leader codon can be counted),
#' \item \code{#:<start>} P site at the start codon (initiating ribosome),
#' \item \code{#+1:<start>} P site at codon 2,
#' \item \code{&-1:<stop>} P site at codon n - 2, \code{&:<stop>} at n - 1
#' (stop codon in the A site, terminating ribosome), \code{&+1:<stop>} at n
#' (stop in the P site),
#' \item \code{#&:<start>-<stop>} for ORFs with one sense codon (start-stop,
#' replaces \code{#:} and \code{&:} at that ribosome),
#' \item \code{ramp:<k>} P-site codons 3..ramp_len (initiation ramp; 0 =
#' plateau) and \code{stop_ramp:-<k>} the stop_ramp_len codons before
#' \code{&-1}.
#' }
#' All other positions of an ORF are interior positions: in the fit they are
#' lumped into one row per ORF carrying the elongation prediction, so state
#' effects are estimated beyond the elongation model (multiplicative units).
#' Start codons outside \code{start_classes} are pooled as \code{*}.
#' @param orfs GRangesList of ORFs / CDSs including the stop codon, named.
#' @inheritParams codon_dwell_design
#' @param tx NULL or a GRangesList of transcripts (names = transcript names
#' of the ORFs, see \code{\link{txNames}}): extends each ORF by one codon
#' upstream for the \code{#-1} state.
#' @param ramp_len integer, default 30. Last P-site codon of the initiation
#' ramp (0 = no ramp terms).
#' @param stop_ramp_len integer, default 20. Codons of the approach-to-stop
#' ramp before \code{&-1} (0 = none).
#' @param start_classes character, start codons with their own state terms.
#' @return a list of class "dwell_state_design"
#' @family codon
#' @export
dwell_state_design <- function(orfs, faFile, tx = NULL, ramp_len = 30L, stop_ramp_len = 20L,
                               start_classes = c("ATG", "CTG", "GTG", "TTG", "ACG"), code = GENETIC_CODE) {
  stopifnot(is(orfs, "GRangesList"), !is.null(names(orfs)))
  orfs <- orfs[lengths(orfs) > 0]
  orfs <- orfs[widthPerGroup(orfs, FALSE) %% 3L == 0L & widthPerGroup(orfs, FALSE) >= 6L]
  orfs <- sortPerGroup(orfs)
  sense <- names(code)[code != "*"]; stops <- names(code)[code == "*"]
  lead <- integer(length(orfs))
  # inner metadata columns (e.g. exon_rank of a txdb CDS) are dropped: the extended ranges have none, and a mix of
  # NA / non-NA exon_rank breaks the sequence extraction
  u <- unlist(orfs, use.names = FALSE); mcols(u) <- NULL
  orfs <- relist(u, orfs)
  ext <- orfs
  if (!is.null(tx)) {
    tn <- txNames(orfs)
    has <- tn %in% names(tx)
    if (any(has)) {
      txo <- pmapToTranscriptF(orfs[has], tx[tn[has]])
      st <- unlist(start(txo)); en <- unlist(end(txo))
      ok <- st > 3L
      nr <- IRanges(ifelse(ok, st - 3L, st), en)
      e2 <- pmapFromTranscriptF(split(nr, seq_along(nr)), tx[tn[has]], removeEmpty = TRUE)
      if (length(e2) == sum(has)) {
        names(e2) <- names(orfs)[has]
        e2 <- sortPerGroup(e2)
        u2 <- unlist(e2, use.names = FALSE); mcols(u2) <- NULL; e2 <- relist(u2, e2)
        ext[has] <- e2
        lead[which(has)[ok]] <- 1L
      }
    }
  }
  seqs <- as.character(txSeqsFromFa(ext, faFile, is.sorted = TRUE))
  ncod_ext <- nchar(seqs) %/% 3L
  n <- ncod_ext - lead
  cods <- substring(rep(seqs, ncod_ext), 3L * (sequence(ncod_ext) - 1L) + 1L, 3L * sequence(ncod_ext))
  orf_of <- rep.int(seq_along(ext), ncod_ext)
  cnum <- sequence(ncod_ext) - rep.int(lead, ncod_ext)       # ORF codon number (0 = leader codon)
  # keep ORFs: ACGT only, last codon a stop, no internal stop
  bad <- unique(orf_of[!(cods %in% c(sense, stops))])
  last_stop <- cods[cumsum(ncod_ext)] %in% stops
  internal <- unique(orf_of[cods %in% stops & cnum >= 1L & cnum < n[orf_of]])
  keep <- !(seq_along(ext) %in% c(bad, internal)) & last_stop
  if (!any(keep)) stop("No ORFs with a stop codon left")
  kc <- keep[orf_of]
  cods <- cods[kc]; orf_of <- match(orf_of[kc], which(keep)); cnum <- cnum[kc]
  ext <- ext[keep]; orfs <- orfs[keep]; lead <- lead[keep]; n <- n[keep]; ncod_ext <- ncod_ext[keep]
  sidx <- match(cods, sense); sidx[is.na(sidx)] <- 0L          # 1..S sense, 0 = stop / leader
  sidx[cnum < 1L] <- 0L
  start_cod <- cods[cnum == 1L]; stop_cod <- cods[cnum == rep.int(n, ncod_ext)]
  scls <- ifelse(start_cod %in% start_classes, start_cod, "*")
  L1 <- n == 2L                                                # one sense codon
  # state levels per row
  nn <- n[orf_of]
  st_lab <- rep(NA_character_, length(cnum)); sp_lab <- st_lab
  sc <- scls[orf_of]; tc <- stop_cod[orf_of]
  st_lab[cnum == 0L] <- paste0("#-1:", sc[cnum == 0L])
  i1 <- cnum == 1L & !L1[orf_of]; st_lab[i1] <- paste0("#:", sc[i1])
  i2 <- cnum == 2L & !L1[orf_of]; st_lab[i2] <- paste0("#+1:", sc[i2])
  i11 <- cnum == 1L & L1[orf_of]; st_lab[i11] <- paste0("#&:", sc[i11], "-", tc[i11])
  j <- cnum == nn - 2L & !L1[orf_of] & cnum >= 1L; sp_lab[j] <- paste0("&-1:", tc[j])
  j <- cnum == nn - 1L & !L1[orf_of]; sp_lab[j] <- paste0("&:", tc[j])
  j <- cnum == nn; sp_lab[j] <- paste0("&+1:", tc[j])
  rp <- ifelse(cnum >= 3L & cnum <= ramp_len, cnum - 2L, 0L)
  dist <- nn - 2L - cnum
  srp <- ifelse(dist >= 1L & dist <= stop_ramp_len & cnum >= 1L, dist, 0L)
  st_lv <- sort(unique(st_lab[!is.na(st_lab)])); sp_lv <- sort(unique(sp_lab[!is.na(sp_lab)]))
  if (length(st_lv) > 254 || length(sp_lv) > 254 || ramp_len > 256 || stop_ramp_len > 255) stop("too many state levels")
  codes <- cbind(as.raw(match(st_lab, st_lv) %|na|% 0L), as.raw(match(sp_lab, sp_lv) %|na|% 0L), as.raw(rp),
                 as.raw(srp))
  structure(list(orfs = orfs, ext = ext, index = codon_dwell_index(ext), lead = lead, n = n, ncod_ext = ncod_ext,
                 row_start = c(0, cumsum(as.numeric(ncod_ext))[-length(ncod_ext)]),
                 orf = orf_of, cnum = cnum, sidx = sidx, codes = codes,
                 levels = list(start = st_lv, stop = sp_lv,
                               ramp = if (ramp_len >= 3) paste0("ramp:", 3:ramp_len) else character(),
                               stop_ramp = if (stop_ramp_len >= 1) paste0("stop_ramp:-", seq_len(stop_ramp_len))
                               else character()),
                 sense = sense, aa = unname(code[sense]), ramp_len = ramp_len, stop_ramp_len = stop_ramp_len,
                 faFile = as.character(BiocGenerics::path(findFa(faFile)))),
            class = "dwell_state_design")
}

#' @export
print.dwell_state_design <- function(x, ...) {
  cat("dwell_state_design: ", length(x$orfs), " ORFs, ", length(x$cnum), " codon positions, ",
      length(x$levels$start), " start / ", length(x$levels$stop), " stop state levels\n", sep = "")
  invisible(x)
}

# P-site counts per state-design row (all codons, trim 0). inp: codon_dwell_psite_input(); w: per-read weights.
udm_state_counts <- function(sd, inp, w = inp$w) {
  nr <- length(sd$cnum)
  if (inp$n == 0) return(list(y = numeric(nr), gene_total = numeric(length(sd$orfs))))
  if (inp$type == "tx") {
    g <- match(inp$tx, names(sd$orfs))
    ok <- which(!is.na(g) & !is.na(inp$pos))
    t <- inp$pos[ok] + 3L * sd$lead[g[ok]]
    k <- t >= 1L & t <= 3L * sd$ncod_ext[g[ok]]
    ok <- ok[k]; t <- t[k]
    return(codon_dwell_counts_cpp(g[ok], t, as.numeric(w[ok]), as.numeric(w[ok]), as.integer(sd$ncod_ext),
                                  sd$row_start, 0L, 0L, nr))
  }
  ix <- sd$index
  codon_dwell_map_count_cpp(inp$chr, inp$strand, inp$start, inp$end, match(inp$levels, ix$seqlevels),
                            ix$key_start, ix$key_end, as.integer(ix$layer_end), ix$start, ix$end, ix$minus,
                            ix$gene, ix$tx0, as.numeric(w), as.integer(sd$ncod_ext), sd$row_start, 0L, 0L, nr)
}

# ---- reference composition ---------------------------------------------------------------------------------------
# Lookup tables of one scope / window of dwell_terms (+ consensus shapes x amplitudes for library rows).
udm_tables <- function(terms, consensus = NULL, window = "w10_5", sense, aa) {
  tw <- terms[terms$window %in% c(window, "state"), ]
  cw <- if (!is.null(consensus)) consensus[consensus$window %in% c(window, "state"), ]
  pick <- function(cl) {
    x <- tw[tw$term_class %in% cl, ]
    if (nrow(x) == 0 && !is.null(cw)) x <- cw[cw$term_class %in% cl, ]
    x
  }
  aa_lv <- sort(unique(aa)); A <- length(aa_lv)
  main <- list()
  ma <- pick("aa"); ms <- pick("syn")
  for (o in unique(c(ma$offsets, ms$offsets))) {
    v <- numeric(length(sense))
    a <- ma[ma$offsets == o, ]; s <- ms[ms$offsets == o, ]
    v <- v + (a$estimate[match(aa, a$level1)] %|na|% 0) + (s$estimate[match(sense, s$level1)] %|na|% 0)
    main[[o]] <- v
  }
  amp <- tw[tw$term_class == "amplitude", ]
  # pairs / motifs: the scope's own cells if it has them, else consensus shapes (x library amplitudes, default 1)
  pr <- tw[tw$term_class == "pair", ]
  if (nrow(pr) == 0 && !is.null(cw)) pr <- cw[cw$term_class == "pair", ]
  pairs <- list()
  for (lab in unique(pr$site)) {
    x <- pr[pr$site == lab, ]
    M <- matrix(0, A, A)
    M[cbind(match(x$level1, aa_lv), match(x$level2, aa_lv))] <- x$estimate
    ab <- amp$amplitude[amp$term == paste0("pair_block:", lab)]
    cells <- amp[startsWith(amp$term, paste0("cell:", lab, ":")), ]
    M2 <- M * (if (length(ab)) ab[1] else 1)
    for (k in seq_len(nrow(cells))) {
      aa2 <- strsplit(sub(".*:", "", cells$term[k]), "-")[[1]]
      i <- match(aa2[1], aa_lv); j <- match(aa2[2], aa_lv)
      M2[i, j] <- M[i, j] * cells$amplitude[k]
    }
    M <- M2
    pairs[[length(pairs) + 1L]] <- list(offsets = as.integer(strsplit(x$offsets[1], ",")[[1]]), M = M)
  }
  mo <- tw[tw$term_class == "motif", ]
  if (nrow(mo) == 0 && !is.null(cw)) mo <- cw[cw$term_class == "motif", ]
  motifs <- list()
  fam <- sub(":.*", "", mo$term)
  for (k in seq_len(nrow(mo))) {
    a <- amp$amplitude[amp$term == paste0("motif:", fam[k])]
    # relative to the family's reference level (centred estimates: sum over all levels of weight * estimate = 0)
    f <- fam == fam[k]; w_ref <- 1 - sum(mo$weight[f])
    ref <- if (is.finite(w_ref) && w_ref > 0) -sum(mo$weight[f] * mo$estimate[f]) / w_ref else 0
    motifs[[k]] <- list(term = mo$term[k], offsets = as.integer(strsplit(mo$offsets[k], ",")[[1]]),
                        value = (mo$estimate[k] - ref) * (if (length(a)) a[1] else 1))
  }
  st <- pick(c("state", "ramp"))
  list(main = main, pairs = pairs, motifs = motifs, states = setNames(st$estimate, st$term), aa_levels = aa_lv)
}

# Elongation contributions (aa + syn, pair, motif) per row: sidx = sense index per codon (0 = not a sense codon of the
# ORF), orf / cnum per codon (P-site codon numbers), n = codons per ORF incl. stop. Rows = all codons given.
udm_eta_rows <- function(tabs, sidx, orf, cnum, n, aa, sense) {
  aai <- match(aa, tabs$aa_levels)
  isP <- aa == "P"; isKR <- aa %in% c("K", "R"); isDE <- aa %in% c("D", "E")
  # motifs: PPP = all three offsets Pro; tunnel families = one value per count (levels from the term labels)
  mo <- list()
  fam <- vapply(tabs$motifs, function(m) sub(":.*", "", m$term), "")
  for (f in unique(fam)) {
    ms <- tabs$motifs[fam == f]
    if (startsWith(f, "PPP@")) {
      mo[[length(mo) + 1L]] <- list(type = 0L, offsets = ms[[1]]$offsets, set = isP, values = sum(vapply(ms, `[[`, 0, "value")))
    } else {
      v <- numeric(9)
      for (m in ms) {
        lv <- sub(".*:", "", m$term)
        if (lv == "4+") v[5:9] <- v[5:9] + m$value else v[as.integer(lv) + 1L] <- v[as.integer(lv) + 1L] + m$value
      }
      mo[[length(mo) + 1L]] <- list(type = 1L, offsets = ms[[1]]$offsets, set = if (startsWith(f, "tunnel_KR")) isKR else isDE,
                                    values = v)
    }
  }
  dwell_eta_rows_cpp(as.integer(sidx), as.integer(orf), as.integer(cnum), as.integer(n),
                     as.integer(names(tabs$main)), unname(tabs$main),
                     vapply(tabs$pairs, function(p) p$offsets[1], 0L), vapply(tabs$pairs, function(p) p$offsets[2], 0L),
                     lapply(tabs$pairs, function(p) as.vector(p$M)), as.integer(aai), length(tabs$aa_levels), mo)
}

#' Reference composition of dwell_terms: log rate per codon position
#'
#' The one implementation of how dwell_terms rows combine into a log dwell
#' (rate) per ribosome position, for simulation (coverageSim), explanation and
#' display: per P-site codon p of each ORF,
#' eta = sum over offsets of (aa + syn) at codon p + 1 + o
#' + pair cells (consensus shape x library amplitude)
#' + motifs (consensus x amplitude) + state + ramp terms.
#' Offsets outside the ORF's sense codons contribute 0 (the average codon, by
#' centring); the stop codon enters only through state terms; tech_* rows
#' are never used. Library rows of a class replace the consensus rows of that
#' class (never mixed); pairs and motifs of a library are the consensus shape
#' times the library amplitude (1 when absent).
#' @param terms dwell_terms rows of one scope (consensus or library).
#' @param seqs character / DNAStringSet of ORF sequences including the stop
#' codon (named), or a dwell_state_design.
#' @param consensus NULL or consensus dwell_terms rows (needed for library
#' rows with amplitudes, and as fallback per class).
#' @param window character, default "w10_5".
#' @param index "P" (default) or "A": the codon index of the returned position
#' (P-site codon p, or A-site codon p + 1).
#' @param code genetic code, default GENETIC_CODE.
#' @return data.table: orf, codon (index as chosen), eta and per class dw_main,
#' dw_pair, dw_motif, dw_state (state + ramp).
#' @family codon
#' @export
dwell_terms_eta <- function(terms, seqs, consensus = NULL, window = "w10_5", index = c("P", "A"),
                            code = GENETIC_CODE) {
  index <- match.arg(index)
  sense <- names(code)[code != "*"]; aa <- unname(code[sense])
  if (is(seqs, "dwell_state_design")) {
    sd <- seqs
  } else {
    nm <- names(seqs)
    seqs <- as.character(seqs)
    names(seqs) <- nm
    if (is.null(names(seqs))) names(seqs) <- paste0("orf", seq_along(seqs))
    nc <- nchar(seqs) %/% 3L
    cods <- substring(rep(seqs, nc), 3L * (sequence(nc) - 1L) + 1L, 3L * sequence(nc))
    orf <- rep.int(seq_along(seqs), nc); cnum <- sequence(nc)
    sidx <- match(cods, sense) %|na|% 0L
    sd <- list(orfs = setNames(seq_along(seqs), names(seqs)), orf = orf, cnum = cnum, sidx = sidx, n = nc,
               codes = NULL, levels = NULL)
  }
  tabs <- udm_tables(terms, consensus, window, sense, aa)
  e <- udm_eta_rows(tabs, sd$sidx, sd$orf, sd$cnum, sd$n, aa, sense)
  dst <- numeric(length(sd$cnum))
  if (length(tabs$states)) {
    if (is.null(sd$codes)) {
      # state labels from codon numbers (no leader codon in plain sequences)
      cods <- sense[pmax(sd$sidx, 1L)]
      n <- sd$n[sd$orf]; c1 <- sd$cnum
      seqv <- as.character(seqs)
      startc <- substr(seqv, 1, 3)[sd$orf]
      stopc <- substr(seqv, 3L * sd$n - 2L, 3L * sd$n)[sd$orf]
      sc <- ifelse(paste0("#:", startc) %in% names(tabs$states), startc, "*")
      lab <- function(x) { v <- tabs$states[x]; v[is.na(v)] <- 0; v }
      L1 <- n == 2L
      dst <- dst + ifelse(c1 == 1L & !L1, lab(paste0("#:", sc)), 0) + ifelse(c1 == 2L & !L1, lab(paste0("#+1:", sc)), 0) +
        ifelse(c1 == 1L & L1, lab(paste0("#&:", sc, "-", stopc)), 0) +
        ifelse(c1 == n - 2L & !L1 & c1 >= 1L, lab(paste0("&-1:", stopc)), 0) +
        ifelse(c1 == n - 1L & !L1, lab(paste0("&:", stopc)), 0) + ifelse(c1 == n, lab(paste0("&+1:", stopc)), 0) +
        ifelse(c1 >= 3L, lab(paste0("ramp:", c1)), 0)
      dist <- n - 2L - c1
      dst <- dst + ifelse(dist >= 1L & c1 >= 1L, lab(paste0("stop_ramp:-", dist)), 0)
    } else {
      lv <- c(list(sd$levels$start), list(sd$levels$stop), list(sd$levels$ramp), list(sd$levels$stop_ramp))
      for (k in 1:4) {
        cv <- as.integer(sd$codes[, k]); ok <- cv > 0
        v <- tabs$states[lv[[k]][cv[ok]]]; v[is.na(v)] <- 0
        dst[ok] <- dst[ok] + v
      }
    }
  }
  data.table(orf = names(sd$orfs)[sd$orf], codon = sd$cnum + (index == "A"),
             eta = e$main + e$pair + e$motif + dst, dw_main = e$main, dw_pair = e$pair, dw_motif = e$motif,
             dw_state = dst)
}

# ---- state fit ------------------------------------------------------------------------------------------------------
# y: counts per state-design row; elong: dwell_terms rows giving the elongation prediction (aa/syn/pair/motif or
# library amplitudes with consensus); keep_orf: logical per ORF. Interior rows are lumped per ORF.
udm_state_fit <- function(sd, y, elong, consensus, window, keep_orf, ramp = TRUE, ridge = 1e-6, threads = 1L) {
  sense <- sd$sense; aa <- sd$aa
  tabs <- udm_tables(elong, consensus, window, sense, aa)
  tabs$states <- numeric()
  e <- udm_eta_rows(tabs, sd$sidx, sd$orf, sd$cnum, sd$n, aa, sense)
  eta <- e$main + e$pair + e$motif
  codes <- sd$codes
  if (!ramp) codes[, 3:4] <- as.raw(0)
  feat <- (as.integer(codes[, 1]) + as.integer(codes[, 2]) + as.integer(codes[, 3]) + as.integer(codes[, 4])) > 0
  sel_row <- keep_orf[sd$orf]
  fr <- which(feat & sel_row)
  ir <- which(!feat & sel_row)
  lump_off <- tapply(exp(eta[ir]), factor(sd$orf[ir], levels = seq_along(sd$orfs)), sum)
  lump_y <- tapply(y[ir], factor(sd$orf[ir], levels = seq_along(sd$orfs)), sum)
  lo <- which(!is.na(lump_off) & keep_orf)
  orf_r <- c(sd$orf[fr], lo); ord <- order(orf_r)
  cm <- rbind(codes[fr, , drop = FALSE], matrix(as.raw(0), length(lo), 4L))[ord, , drop = FALSE]
  yy <- c(y[fr], lump_y[lo])[ord]
  off <- c(eta[fr], log(lump_off[lo]))[ord]
  g <- orf_r[ord]
  br <- if (length(g) > 1) which(g[-1L] != g[-length(g)]) else integer()
  sel <- list(rows = seq_along(g) - 1L, starts = as.integer(c(0L, br, length(g))))
  nl <- c(length(sd$levels$start), length(sd$levels$stop), length(sd$levels$ramp), length(sd$levels$stop_ramp))
  ncode <- max(nl) + 1L
  ps <- c(0L, cumsum(nl))[1:4]
  spec <- list(a = 0:3, b = rep(-1L, 4), L = as.integer(nl), pstart = as.integer(ps), amp = rep(FALSE, 4),
               lut = lapply(nl, function(L) c(0:L, rep(0L, ncode - L - 1L))), ampval = rep(list(numeric()), 4))
  P <- sum(nl)
  keepc <- nl > 0
  spec <- lapply(spec, function(x) x[keepc])
  lc <- dwell_terms_level_counts_cpp(cm, sel$rows, yy, spec, ncode, P)
  act <- logical(P)
  for (k in seq_along(spec$a)) { n <- lc$n[[k]][-1]; act[spec$pstart[k] + which(n > 0)] <- TRUE }
  active <- which(act)
  evalf <- function(b, h, sc) dwell_terms_eval_cpp(cm, sel$rows, yy, sel$starts, b, spec, ncode, off, h, sc, threads)
  fit <- udm_fisher(evalf, P, active, numeric(P), ridge)
  labs <- unlist(sd$levels[c("start", "stop", "ramp", "stop_ramp")])
  ncnt <- unlist(lapply(lc$n, function(x) x[-1]))
  se <- rep(NA_real_, P); se[active] <- sqrt(pmax(diag(fit$vcov), 0))
  est <- fit$beta; est[!act] <- NA
  cls <- ifelse(startsWith(labs, "ramp:") | startsWith(labs, "stop_ramp:"), "ramp", "state")
  out <- data.table(term_class = cls, term = labs,
                    offsets = ifelse(grepl("^[#&]+[+-][0-9]+:", labs), sub("^[#&]+([+-][0-9]+):.*$", "\\1", labs),
                                     "0"), site = "",
                    level1 = sub("^[^:]*:", "", labs), level2 = NA_character_, n_obs = ncnt, weight = NA_real_,
                    penalised = FALSE, estimate = est, se = se, shrink = NA_real_,
                    amplitude = NA_real_, amplitude_se = NA_real_)
  out[cls == "ramp", offsets := sub("^[a-z_]+:", "", term)]
  list(terms = out[!is.na(estimate)], fit = fit, n_rows = length(g), n_orfs = length(lo))
}
