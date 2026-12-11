# Unified dwell model (dwell_terms): one hierarchical model of log ribosome dwell time per codon position with
#   amino acid main effects + codon-within-amino-acid (synonymous) deviations per offset,
#   pairwise amino acid interactions for site pairs near the peptidyl-transferase centre (pure interactions),
#   named higher-order peptide terms (PPP, tunnel charge),
#   ribosome-state terms at start / stop (#:XXX, &:XXX, +-1, #&: for start-stop ORFs) with initiation / stop ramps,
#   technical terms (footprint end bias, read level, as count weights before the fit),
# all in one long output table (dwell_terms). Estimator: the profiled-gene quasi-Poisson GLM of codon_dwell() /
# codon_dwell_model() (gene rates profiled out exactly, gene-clustered sandwich SEs), generalised to term columns
# (src/codon_dwell.cpp, dwell_terms_eval_cpp). Consensus fits (pooled libraries) estimate pair cells; library fits
# estimate main effects + one amplitude per pair block / named cell / motif on the consensus shapes, + states.
utils::globalVariables(c("term_class", "term", "estimate", "level1", "level2", "n_obs", "stratum", "support",
                         "amplitude", "amplitude_se", "scope", "shrink", "sd_study", "sd_library", "study",
                         "amp_sd_study", "amp_sd_library", "codon_beta", "eta", "pos", "orf", "tx", "y_lump",
                         "estimate_raw", "mean_est", "sd_est", "mse", "n_lib", "atlas_consensus", "est", "lev", "s_study",
                         "a_study", "s_lib", "a_lib", "est_aa", "est_syn", "se_aa", "se_syn", "i.study_sd",
                         "i.library_sd", "penalised", "offsets", "m", "v", "n", "Run", "alpha", "lb", "variable"))

DWELL_TERMS_VERSION <- "udm-1.0.0"

# ---- labels -------------------------------------------------------------------------------------------------------
udm_site <- function(o) {
  s <- c("-2" = "E", "-1" = "P", "0" = "A")[as.character(o)]
  ifelse(is.na(s), ifelse(o > 0, paste0("+", o), as.character(o)), s)
}
udm_pair_label <- function(o1, o2) paste0(udm_site(o1), "-", udm_site(o2))

#' Default site pairs of the unified dwell model
#'
#' All pairs of codon offsets (relative to the A site) inside a range that are at most \code{max_dist} apart; the
#' default gives the 9 pairs in -3..+2 of the proposal: (-3,-2) (-2,-1) (-1,0) (0,1) (1,2) (-3,-1) (-2,0) (-1,1)
#' (0,2).
#' @param range integer, offsets
#' @param max_dist integer, maximum distance between the two offsets
#' @return a list of integer pairs
#' @family codon
#' @export
#' @examples
#' dwell_pairs()
dwell_pairs <- function(range = -3:2, max_dist = 2L) {
  out <- list()
  for (d in seq_len(max_dist)) for (o in range) if ((o + d) %in% range) out[[length(out) + 1L]] <- c(o, o + d)
  out
}

# ---- design extension: amino acid maps and motif code columns -------------------------------------------------------
# Adds to a codon_dwell_design: aa levels (20 amino acids, alphabetical), aa index per sense code, and motif code
# columns appended to codes (window views keep pointing at the codon columns through design$cols).
udm_extend_design <- function(design) {
  if (isTRUE(design$udm)) return(design)
  S <- length(design$sense)
  aa_lv <- sort(unique(design$aa))
  aai <- match(design$aa, aa_lv)
  K <- length(design$offsets)
  base_cols <- if (is.null(design$cols)) seq_len(K) - 1L else design$cols
  col_of <- function(o) base_cols[match(o, design$offsets)]
  P_ <- match("P", aa_lv); isP <- c(design$aa == "P")
  isKR <- design$aa %in% c("K", "R"); isDE <- design$aa %in% c("D", "E")
  motifs <- list(); aux <- list()
  codev <- function(o) as.integer(design$codes[, col_of(o) + 1L]) + 1L
  for (st in c(-3L, -2L)) {
    of <- st + 0:2
    if (all(of %in% design$offsets)) {
      v <- isP[codev(of[1])] & isP[codev(of[2])] & isP[codev(of[3])]
      aux[[length(aux) + 1L]] <- as.raw(v)
      motifs[[length(motifs) + 1L]] <- list(name = paste0("PPP@", st), offsets = of, L = 1L,
                                            lut_vals = c(0L, 1L), labels = paste0("PPP@", st))
    }
  }
  tun <- -10:-3
  if (all(tun %in% design$offsets)) {
    for (cl in c("KR", "DE")) {
      set <- if (cl == "KR") isKR else isDE
      cnt <- integer(nrow(design$codes))
      for (o in tun) cnt <- cnt + set[codev(o)]
      aux[[length(aux) + 1L]] <- as.raw(pmin(cnt, 8L))
      # counts 0 and 1 = reference (a linear count is in the span of the amino acid main effects)
      motifs[[length(motifs) + 1L]] <- list(name = paste0("tunnel_", cl), offsets = tun, L = 3L,
                                            lut_vals = c(0L, 0L, 1L, 2L, 3L, 3L, 3L, 3L, 3L),
                                            labels = paste0("tunnel_", cl, ":", c("2", "3", "4+")))
    }
  }
  if (length(aux)) {
    ncol0 <- ncol(design$codes)
    design$codes <- cbind(design$codes, do.call(cbind, aux))
    for (i in seq_along(motifs)) motifs[[i]]$col <- ncol0 + i - 1L
  }
  design$cols <- base_cols
  design$code_max <- max(vapply(seq_len(ncol(design$codes)), function(k) max(as.integer(design$codes[, k])), 0L))
  design$aa_levels <- aa_lv; design$aai <- aai; design$motifs <- motifs
  design$udm <- TRUE
  design
}

# ---- term columns of one fit ---------------------------------------------------------------------------------------
# dx: extended design (udm_extend_design); wo: window offsets; main: "codon" (aa + syn), "aa" (amino acid only) or
# "none"; pairs: list of offset pairs; motifs: motif names to fit as free terms; amp: NULL or list(pairs = list of
# list(o1, o2, values = 401 level values (0 first)), cells = same with label, motifs = list(name, values)).
# cells: named pair cells fitted as single indicator terms ("E-P:P-P": Pro at E and Pro at P), the lean-model form of
# the PP family (conditional on the main effects: "PP beyond Pro at E plus Pro at P").
udm_parse_cell <- function(x, aa_levels) {
  parts <- strsplit(x, ":")[[1]]
  st <- regmatches(parts[1], regexpr("^([EPA]|[+-]?[0-9]+)", parts[1]))
  rest <- substring(parts[1], nchar(st) + 2L)
  so <- function(z) if (z %in% c("E", "P", "A")) c(E = -2L, P = -1L, A = 0L)[[z]] else as.integer(z)
  aa2 <- strsplit(parts[2], "-")[[1]]
  if (length(aa2) != 2 || !all(aa2 %in% aa_levels)) stop("bad cell label: ", x)
  list(label = x, offsets = c(so(st), so(rest)), aa = aa2)
}

udm_terms <- function(dx, wo, main = "codon", pairs = list(), motifs = character(), amp = NULL, cells = character()) {
  S <- length(dx$sense); A <- length(dx$aa_levels)
  col_of <- function(o) dx$cols[match(o, dx$offsets)]
  tl <- list(); p <- 0L
  add <- function(class, label, offsets, a, b, L, lut, is_amp = FALSE, ampval = numeric(), extra = list()) {
    tl[[length(tl) + 1L]] <<- c(list(class = class, label = label, offsets = offsets, a = as.integer(a),
                                     b = as.integer(b), L = as.integer(L), pstart = p, amp = is_amp,
                                     lut = as.integer(lut), ampval = as.numeric(ampval)), extra)
    p <<- p + if (is_amp) 1L else as.integer(L)
  }
  if (main != "none") for (o in wo) {
    if (main == "codon") add("codon", udm_site(o), o, col_of(o), -1L, S - 1L, 0:(S - 1L))
    else {
      ref <- dx$aai[1]
      ord <- c(ref, setdiff(seq_len(A), ref))
      add("aa_main", udm_site(o), o, col_of(o), -1L, A - 1L, match(dx$aai, ord) - 1L, extra = list(aa_order = ord))
    }
  }
  pair_lut <- as.vector(t(outer(dx$aai, dx$aai, function(x, y) (x - 1L) * A + y))) # [c1 * S + c2] (row-major)
  for (pr in pairs) {
    if (!all(pr %in% wo)) next
    add("pair", udm_pair_label(pr[1], pr[2]), pr, col_of(pr[1]), col_of(pr[2]), A * A, pair_lut)
  }
  for (cl in cells) {
    x <- udm_parse_cell(cl, dx$aa_levels)
    if (!all(x$offsets %in% wo)) next
    hit <- outer(dx$aa == x$aa[1], dx$aa == x$aa[2], `&`)
    add("cell", x$label, x$offsets, col_of(x$offsets[1]), col_of(x$offsets[2]), 1L, as.integer(t(hit)),
        extra = list(labels = x$label, aa = x$aa))
  }
  for (m in dx$motifs) {
    if (!(m$name %in% motifs) || !all(m$offsets %in% wo)) next
    add("motif", m$name, m$offsets, m$col, -1L, m$L, m$lut_vals[seq_len(S)] %|na|% 0L, extra = list(labels = m$labels))
  }
  if (!is.null(amp)) {
    for (x in amp$pairs) {
      if (!all(c(x$o1, x$o2) %in% wo)) next
      add("amplitude", paste0("pair_block:", udm_pair_label(x$o1, x$o2)), c(x$o1, x$o2), col_of(x$o1), col_of(x$o2),
          A * A, pair_lut, TRUE, x$values)
    }
    for (x in amp$cells) {
      if (!all(c(x$o1, x$o2) %in% wo)) next
      add("amplitude", paste0("cell:", x$label), c(x$o1, x$o2), col_of(x$o1), col_of(x$o2), A * A, pair_lut, TRUE,
          x$values)
    }
    for (x in amp$motifs) {
      m <- dx$motifs[[match(x$name, vapply(dx$motifs, `[[`, "", "name"))]]
      if (is.null(m) || !all(m$offsets %in% wo)) next
      add("amplitude", paste0("motif:", m$name), m$offsets, m$col, -1L, m$L, m$lut_vals[seq_len(S)] %|na|% 0L,
          TRUE, x$values)
    }
  }
  spec <- list(a = vapply(tl, `[[`, 0L, "a"), b = vapply(tl, `[[`, 0L, "b"), L = vapply(tl, `[[`, 0L, "L"),
               pstart = vapply(tl, `[[`, 0L, "pstart"), amp = vapply(tl, `[[`, FALSE, "amp"),
               lut = lapply(tl, `[[`, "lut"),
               ampval = lapply(tl, function(x) if (x$amp) x$ampval else numeric()))
  list(terms = tl, spec = spec, P = p, ncode = S)
}

`%|na|%` <- function(x, y) { x[is.na(x)] <- y; x }

udm_eval <- function(dx, tm, sel, y, beta, offset = numeric(), hessian = TRUE, scores = FALSE, threads = 1L) {
  if (is.null(dx$code_max) || dx$code_max >= tm$ncode) stop("design codes not validated or >= number of codes")
  dwell_terms_eval_cpp(dx$codes, sel$rows, as.double(y), sel$starts, as.double(beta), tm$spec, tm$ncode,
                       as.double(offset), hessian, scores, as.integer(threads))
}

# Fisher scoring with a per-parameter ridge (as codon_dwell_fisher, which it reproduces for one-hot codon terms with
# a scalar penalty). evalf(beta, hessian, scores) -> kernel list. pen_rel: relative penalty per active parameter;
# lambda_j = pen_rel_j * mean diagonal of the first profiled information of the parameter's group (pen_group).
udm_fisher <- function(evalf, P, active, beta = NULL, pen_rel = 0, pen_group = rep(1L, length(active)),
                       lambda = NULL, se = TRUE, iters = 50L, tol = 1e-8, chord = 0.02, max_step = 3,
                       line_search = TRUE) {
  if (is.null(beta)) beta <- numeric(P)
  pen_rel <- rep_len(pen_rel, length(active))
  lam <- lambda
  pen <- function(b) if (is.null(lam)) 0 else sum(lam * b[active]^2)
  prof_h <- function(e) {
    H <- e$hessian_raw[active, active, drop = FALSE] - tcrossprod(e$xp)[active, active, drop = FALSE]
    diag(H) <- diag(H) + 1e-8
    H
  }
  chol_at <- function(e) {
    H <- prof_h(e)
    if (is.null(lam)) {
      d <- diag(H)
      md <- vapply(split(d, pen_group), mean, 0)[as.character(pen_group)]
      lam <<- pen_rel * md
    }
    diag(H) <- diag(H) + lam
    codon_dwell_chol(H)
  }
  step <- Inf; prev <- Inf; it <- 0L; Rc <- NULL
  e <- evalf(beta, TRUE, FALSE)
  for (it in seq_len(iters)) {
    if (is.null(Rc)) Rc <- chol_at(e)
    g <- e$gradient[active] - lam * beta[active]
    step <- backsolve(Rc, forwardsolve(t(Rc), g))
    if (max(abs(step)) > max_step) step <- step * (max_step / max(abs(step)))
    if (max(abs(step)) < tol) { beta[active] <- beta[active] + step; break }
    reset <- max(abs(step)) >= chord
    prev <- max(abs(step))
    cand <- beta; cand[active] <- cand[active] + step
    e_new <- evalf(cand, reset, FALSE)
    if (line_search) {
      obj <- e$deviance + pen(beta); h <- 0L
      while ((!is.finite(e_new$deviance) || e_new$deviance + pen(cand) > obj + 1e-10 * abs(obj)) && h < 10L) {
        step <- step / 2; h <- h + 1L
        cand <- beta; cand[active] <- cand[active] + step
        e_new <- evalf(cand, reset, FALSE)
      }
    }
    beta <- cand; e <- e_new
    if (reset) Rc <- NULL
  }
  out <- list(beta = beta, iterations = it, converged = max(abs(step)) < tol, lambda = lam)
  e <- evalf(beta, se, se)
  out$deviance <- e$deviance; out$null_deviance <- e$null_deviance
  out$deviance_explained <- 1 - e$deviance / e$null_deviance
  if (se) {
    H <- prof_h(e)
    out$info_diag <- diag(H)
    diag(H) <- diag(H) + lam
    Hi <- chol2inv(codon_dwell_chol(H))
    out$vcov <- Hi %*% tcrossprod(e$score)[active, active, drop = FALSE] %*% Hi
  }
  out
}

# Level support per term column over the selected rows
udm_level_counts <- function(dx, tm, sel, y) {
  dwell_terms_level_counts_cpp(dx$codes, sel$rows, as.double(y), tm$spec, tm$ncode, tm$P)
}

# Active parameters and start values. Codon main terms: as codon_dwell_features (observed codons, anchor = reference
# codon if observed, ratio start values), so a codon-only fit is the codon_dwell fit. Other one-hot terms: levels with
# positions (pair cells and motifs are penalised, so unread levels stay finite). Amplitude terms: start 1.
udm_active <- function(dx, tm, select, y_all, lc, threads = 1L) {
  P <- tm$P; act <- logical(P); start <- numeric(P)
  feat <- NULL
  if (any(vapply(tm$terms, function(t) t$class == "codon", TRUE))) {
    feat <- codon_dwell_features(codon_dwell_view(dx, unlist(lapply(Filter(function(t) t$class == "codon", tm$terms),
                                                                     `[[`, "offsets"))), select, y_all, threads)
  }
  kc <- 0L
  for (j in seq_along(tm$terms)) {
    t <- tm$terms[[j]]
    if (t$class == "codon") {
      kc <- kc + 1L
      S1 <- t$L
      fa <- feat$active[feat$active > (kc - 1L) * S1 & feat$active <= kc * S1] - (kc - 1L) * S1
      act[t$pstart + fa] <- TRUE
      start[t$pstart + seq_len(S1)] <- feat$start[(kc - 1L) * S1 + seq_len(S1)]
    } else if (t$amp) {
      act[t$pstart + 1L] <- sum(lc$n[[j]][-1]) > 0
      start[t$pstart + 1L] <- 1
    } else {
      n <- lc$n[[j]][-1]; yy <- lc$y[[j]][-1]
      ok <- if (t$class == "aa_main") n > 0 & yy > 0 else n > 0
      act[t$pstart + which(ok)] <- TRUE
    }
  }
  list(active = which(act), start = start, feat = feat)
}

udm_pen <- function(tm, active, ridge, pair_lambda, motif_lambda, amp_lambda = ridge) {
  cls <- rep(NA_character_, tm$P)
  for (t in tm$terms) cls[t$pstart + seq_len(if (t$amp) 1L else t$L)] <- t$class
  ca <- cls[active]
  rel <- ifelse(ca %in% c("codon", "aa_main"), ridge, ifelse(ca == "pair", pair_lambda,
                ifelse(ca %in% c("motif", "cell"), motif_lambda, amp_lambda)))
  grp <- match(ifelse(ca == "aa_main", "codon", ifelse(ca == "cell", "motif", ca)), c("codon", "pair", "motif", "amplitude"))
  # codon_dwell_model: one lambda from the mean information diagonal over ALL active parameters (main-only fits);
  # with several classes each class gets its own mean
  list(rel = rel, group = grp, class = ca)
}

# ---- one fit -------------------------------------------------------------------------------------------------------
udm_fit <- function(dx, tm, counts_y, keep_gene, ridge, pair_lambda, motif_lambda, threads = 1L, heldout = FALSE,
                    se = TRUE, offset_all = NULL) {
  select <- keep_gene[dx$gene]
  sel <- codon_dwell_rows(dx, select)
  y <- counts_y[select]
  lc <- udm_level_counts(dx, tm, sel, y)
  ac <- udm_active(dx, tm, select, counts_y, lc, threads)
  if (length(ac$active) == 0) stop("No features observed")
  pn <- udm_pen(tm, ac$active, ridge, pair_lambda, motif_lambda)
  off <- if (is.null(offset_all)) numeric() else offset_all[select]
  evalf <- function(s) function(b, h, sc) udm_eval(dx, tm, s$sel, s$y, b, s$off, h, sc, threads)
  fit <- udm_fisher(evalf(list(sel = sel, y = y, off = off)), tm$P, ac$active, ac$start, pn$rel, pn$group, se = se)
  fit$active <- ac$active; fit$level_counts <- lc; fit$pen <- pn; fit$n_positions <- length(y)
  fit$heldout_deviance_explained <- NA_real_; fit$heldout_converged <- NA
  if (heldout) {
    ho <- udm_heldout(dx, tm, counts_y, keep_gene, fit, threads, offset_all)
    fit$heldout_deviance_explained <- ho$value; fit$heldout_converged <- ho$converged
  }
  fit
}

udm_split <- function(keep_gene) {
  kept <- which(keep_gene)
  even <- logical(length(keep_gene)); even[kept[seq_along(kept) %% 2L == 0L]] <- TRUE
  even
}

# Train on even genes (warm start from fit, lambdas scaled by the count share), deviance explained on odd genes.
udm_heldout <- function(dx, tm, counts_y, keep_gene, fit, threads, offset_all = NULL) {
  even <- udm_split(keep_gene)
  tr <- keep_gene[dx$gene] & even[dx$gene]; te <- keep_gene[dx$gene] & !even[dx$gene]
  if (!any(tr) || !any(te)) return(list(value = NA_real_, converged = NA))
  str <- codon_dwell_rows(dx, tr); ste <- codon_dwell_rows(dx, te)
  otr <- if (is.null(offset_all)) numeric() else offset_all[tr]
  ote <- if (is.null(offset_all)) numeric() else offset_all[te]
  share <- sum(counts_y[tr]) / sum(counts_y[keep_gene[dx$gene]])
  ftr <- udm_fisher(function(b, h, sc) udm_eval(dx, tm, str, counts_y[tr], b, otr, h, sc, threads),
                    tm$P, fit$active, fit$beta, lambda = fit$lambda * share, se = FALSE, tol = 1e-6)
  e <- udm_eval(dx, tm, ste, counts_y[te], ftr$beta, ote, hessian = FALSE, threads = threads)
  list(value = 1 - e$deviance / e$null_deviance, converged = ftr$converged)
}

# ---- centred hierarchical terms ------------------------------------------------------------------------------------
# Linear map from the fitted parameters to the reported terms: pair cells -> pure interactions (weighted two-way
# projection, weights = joint amino acid pair frequency in the fitted rows; margins move into the main effects of
# their offsets), codon main effects -> amino acid main (frequency weighted mean of its codons, weighted sum-to-zero
# over amino acids) + synonymous deviation (weighted sum-to-zero within amino acid), motif levels centred
# (weighted, reference levels = 0). The linear predictor of every fitted row is unchanged (up to a constant per
# gene). Returns the term table with estimate and se (T V T').
udm_terms_table <- function(dx, tm, fit) {
  P <- tm$P; S <- length(dx$sense); A <- length(dx$aa_levels)
  lc <- fit$level_counts
  rows <- list(); meta <- list()
  addrows <- function(M, m) { rows[[length(rows) + 1L]] <<- M; meta[[length(meta) + 1L]] <<- m }
  # main effect rows per offset (codon level 0..S-1 as rows), before centring
  main_idx <- which(vapply(tm$terms, function(t) t$class == "codon", TRUE))
  Bm <- list()
  for (j in main_idx) {
    t <- tm$terms[[j]]
    M <- matrix(0, S, P)
    M[cbind(2:S, t$pstart + seq_len(S - 1L))] <- 1
    Bm[[as.character(t$offsets)]] <- M
  }
  # pairs: pure interaction + margins into the main effects
  for (j in which(vapply(tm$terms, function(t) t$class == "pair", TRUE))) {
    t <- tm$terms[[j]]
    W <- lc$n[[j]][-1]                                     # 400 cells, (a1 - 1) * A + a2
    a1 <- rep(seq_len(A), each = A); a2 <- rep(seq_len(A), times = A)
    D <- cbind(outer(a1, seq_len(A), `==`) * 1, outer(a2, seq_len(A), `==`) * 1)
    DW <- t(D * W)
    Mproj <- MASS::ginv(DW %*% D) %*% DW                    # 2A x 400: margins f (1..A), g (A+1..2A)
    R <- diag(A * A) - D %*% Mproj
    G <- matrix(0, A * A, P); G[, t$pstart + seq_len(A * A)] <- diag(A * A)
    pure <- R %*% G
    keep <- W > 0
    addrows(pure[keep, , drop = FALSE],
            data.table(term_class = "pair", term = paste0(t$label, ":", dx$aa_levels[a1], "-", dx$aa_levels[a2])[keep],
                       offsets = paste(t$offsets, collapse = ","), site = t$label,
                       level1 = dx$aa_levels[a1][keep], level2 = dx$aa_levels[a2][keep], n_obs = W[keep],
                       weight = (W / sum(W))[keep], penalised = TRUE))
    fG <- Mproj[seq_len(A), , drop = FALSE] %*% G[, , drop = FALSE]
    gG <- Mproj[A + seq_len(A), , drop = FALSE] %*% G[, , drop = FALSE]
    o1 <- as.character(t$offsets[1]); o2 <- as.character(t$offsets[2])
    if (!is.null(Bm[[o1]])) Bm[[o1]] <- Bm[[o1]] + fG[dx$aai, , drop = FALSE]
    if (!is.null(Bm[[o2]])) Bm[[o2]] <- Bm[[o2]] + gG[dx$aai, , drop = FALSE]
  }
  # main: aa + syn per offset
  for (j in main_idx) {
    t <- tm$terms[[j]]; o <- t$offsets; B <- Bm[[as.character(o)]]
    w <- lc$n[[j]]                                         # positions per codon (levels 0..S-1)
    Wa <- as.vector(tapply(w, factor(dx$aai, seq_len(A)), sum)); Wa[is.na(Wa)] <- 0
    Ma <- matrix(0, A, S)                                  # aa mean of codon effects (weighted)
    Ma[cbind(dx$aai, seq_len(S))] <- ifelse(Wa[dx$aai] > 0, w / Wa[dx$aai], 0)
    alpha <- Ma %*% B
    ctr <- colSums(alpha * Wa) / sum(Wa)
    alpha_c <- sweep(alpha, 2, ctr)
    delta <- B - alpha[dx$aai, , drop = FALSE]
    site <- udm_site(o)
    okA <- Wa > 0; okS <- w > 0
    addrows(alpha_c[okA, , drop = FALSE],
            data.table(term_class = "aa", term = paste0(site, ":", dx$aa_levels)[okA], offsets = as.character(o),
                       site = site, level1 = dx$aa_levels[okA], level2 = NA_character_, n_obs = Wa[okA],
                       weight = (Wa / sum(Wa))[okA], penalised = FALSE))
    addrows(delta[okS, , drop = FALSE],
            data.table(term_class = "syn", term = paste0(site, ":", dx$sense)[okS], offsets = as.character(o),
                       site = site, level1 = dx$sense[okS], level2 = NA_character_, n_obs = w[okS],
                       weight = (w / Wa[dx$aai])[okS], penalised = FALSE))
  }
  # motifs
  for (j in which(vapply(tm$terms, function(t) t$class == "motif", TRUE))) {
    t <- tm$terms[[j]]
    w <- lc$n[[j]]
    M <- matrix(0, t$L + 1L, P); M[cbind(1L + seq_len(t$L), t$pstart + seq_len(t$L))] <- 1
    M <- sweep(M, 2, colSums(M * w) / sum(w))
    ok <- w[-1] > 0
    addrows(M[-1, , drop = FALSE][ok, , drop = FALSE],
            data.table(term_class = "motif", term = t$labels[ok], offsets = paste(t$offsets, collapse = ","),
                       site = "", level1 = t$labels[ok], level2 = NA_character_, n_obs = w[-1][ok],
                       weight = (w[-1] / sum(w))[ok], penalised = TRUE))
  }
  # named cells (lean form): centred indicator, reported in class pair
  for (j in which(vapply(tm$terms, function(t) t$class == "cell", TRUE))) {
    t <- tm$terms[[j]]
    w <- lc$n[[j]]
    M <- matrix(0, 2L, P); M[2, t$pstart + 1L] <- 1
    M <- sweep(M, 2, colSums(M * w) / sum(w))
    if (w[2] > 0)
      addrows(M[2, , drop = FALSE],
              data.table(term_class = "pair", term = t$label, offsets = paste(t$offsets, collapse = ","),
                         site = sub(":.*", "", t$label), level1 = t$aa[1], level2 = t$aa[2], n_obs = w[2],
                         weight = w[2] / sum(w), penalised = TRUE))
  }
  # amplitudes (library fits on consensus shapes): the parameter itself
  for (j in which(vapply(tm$terms, function(t) t$amp, TRUE))) {
    t <- tm$terms[[j]]
    M <- matrix(0, 1, P); M[1, t$pstart + 1L] <- 1
    addrows(M, data.table(term_class = "amplitude", term = t$label, offsets = paste(t$offsets, collapse = ","),
                          site = if (length(t$offsets) == 2) udm_pair_label(t$offsets[1], t$offsets[2]) else "",
                          level1 = NA_character_, level2 = NA_character_,
                          n_obs = sum(lc$n[[j]][-1]), weight = NA_real_, penalised = FALSE))
  }
  Tm <- do.call(rbind, rows)
  out <- rbindlist(meta)
  est <- as.vector(Tm %*% fit$beta)
  se <- rep(NA_real_, length(est))
  if (!is.null(fit$vcov)) {
    Ta <- Tm[, fit$active, drop = FALSE]
    se <- sqrt(pmax(rowSums((Ta %*% fit$vcov) * Ta), 0))
  }
  # shrinkage share of penalised rows: lambda / (information + lambda), information-weighted over the row's parameters
  shrink <- rep(NA_real_, length(est))
  if (!is.null(fit$info_diag)) {
    sh <- numeric(P); sh[fit$active] <- fit$lambda / (fit$info_diag + fit$lambda)
    pr <- which(out$penalised)
    if (length(pr)) {
      Ta <- abs(Tm[pr, , drop = FALSE])
      shrink[pr] <- as.vector(Ta %*% sh) / pmax(rowSums(Ta), 1e-300)
    }
  }
  out[, `:=`(estimate = est, se = se, shrink = shrink)]
  amp <- out$term_class == "amplitude"
  out[amp, `:=`(amplitude = estimate, amplitude_se = se)]
  if (!"amplitude" %in% colnames(out)) out[, `:=`(amplitude = NA_real_, amplitude_se = NA_real_)]
  out[]
}

# ---- consensus shapes for library amplitude terms ------------------------------------------------------------------
# From consensus dwell_terms rows (one scope / window): pair block values (401 levels, 0 first) with named cells
# removed, named cell values, motif level values.
udm_amp_from_consensus <- function(cons, dx, window, named_cells = "E-P:P-P") {
  A <- length(dx$aa_levels)
  cons <- cons[cons$window == window, ]
  out <- list(pairs = list(), cells = list(), motifs = list())
  pr <- cons[cons$term_class == "pair", ]
  for (lab in unique(pr$site)) {
    x <- pr[pr$site == lab, ]
    of <- as.integer(strsplit(x$offsets[1], ",")[[1]])
    if (nrow(x) < A * A / 2) {
      # named-cell (lean) consensus: one amplitude per cell, value relative to the rest of the block
      for (k in seq_len(nrow(x))) {
        ci <- (match(x$level1[k], dx$aa_levels) - 1L) * A + match(x$level2[k], dx$aa_levels)
        w_ref <- 1 - x$weight[k]
        cv <- numeric(A * A + 1L); cv[1L + ci] <- x$estimate[k] + x$weight[k] * x$estimate[k] / w_ref
        if (cv[1L + ci] != 0) out$cells[[length(out$cells) + 1L]] <- list(o1 = of[1], o2 = of[2], label = x$term[k], values = cv)
      }
      next
    }
    v <- numeric(A * A + 1L)
    idx <- (match(x$level1, dx$aa_levels) - 1L) * A + match(x$level2, dx$aa_levels)
    v[1L + idx] <- x$estimate
    for (nc in named_cells) {
      parts <- strsplit(nc, ":")[[1]]
      if (parts[1] != lab) next
      aa2 <- strsplit(parts[2], "-")[[1]]
      ci <- (match(aa2[1], dx$aa_levels) - 1L) * A + match(aa2[2], dx$aa_levels)
      cv <- numeric(A * A + 1L); cv[1L + ci] <- v[1L + ci]; v[1L + ci] <- 0
      if (any(cv != 0)) out$cells[[length(out$cells) + 1L]] <- list(o1 = of[1], o2 = of[2], label = nc, values = cv)
    }
    if (any(v != 0)) out$pairs[[length(out$pairs) + 1L]] <- list(o1 = of[1], o2 = of[2], values = v)
  }
  mo <- cons[cons$term_class == "motif", ]
  for (m in dx$motifs) {
    x <- mo[mo$term %in% m$labels, ]
    if (!nrow(x)) next
    v <- numeric(m$L + 1L); v[1L + match(x$term, m$labels)] <- x$estimate
    # reference level (counts 0/1 or absent) after weighted centring: sum over all levels of weight * estimate = 0
    w_ref <- 1 - sum(x$weight)
    if (w_ref > 0) v[1] <- -sum(x$weight * x$estimate) / w_ref
    out$motifs[[length(out$motifs) + 1L]] <- list(name = m$name, values = v)
  }
  out
}

# ---- class shares (O3): sequential and precedence-constrained Shapley of held-out deviance ---------------------------
udm_class_shares <- function(dx, wo, counts_y, keep_gene, pairs, motifs, ridge, pair_lambda, motif_lambda,
                             threads = 1L, cells = character()) {
  cls <- c("syn", if (length(pairs)) "pair", if (length(motifs) || length(cells)) "motif")
  val <- function(set) {
    tm <- udm_terms(dx, wo, main = if ("syn" %in% set) "codon" else "aa",
                    pairs = if ("pair" %in% set) pairs else list(),
                    motifs = if ("motif" %in% set) motifs else character(),
                    cells = if ("motif" %in% set) cells else character())
    f <- udm_fit(dx, tm, counts_y, keep_gene, ridge, pair_lambda, motif_lambda, threads, heldout = TRUE, se = FALSE)
    f$heldout_deviance_explained
  }
  subsets <- unlist(lapply(0:length(cls), function(k) combn(cls, k, simplify = FALSE)), recursive = FALSE)
  v <- vapply(subsets, function(s) val(s), 0)
  key <- vapply(subsets, function(s) paste(sort(s), collapse = "+"), "")
  V <- function(s) v[match(paste(sort(s), collapse = "+"), key)]
  perms <- if (length(cls) > 1) {
    pm <- function(x) if (length(x) <= 1) list(x) else do.call(c, lapply(seq_along(x), function(i)
      lapply(pm(x[-i]), function(r) c(x[i], r))))
    pm(cls)
  } else list(cls)
  sh <- setNames(numeric(length(cls)), cls)
  for (o in perms) for (i in seq_along(o)) sh[o[i]] <- sh[o[i]] + V(o[seq_len(i)]) - V(o[seq_len(i - 1L)])
  sh <- sh / length(perms)
  seqv <- numeric(length(cls)); names(seqv) <- cls
  for (i in seq_along(cls)) seqv[i] <- V(cls[seq_len(i)]) - V(cls[seq_len(i - 1L)])
  full <- V(cls)
  # aa (always first, precedence): value of the aa-only fit (null = 0 deviance explained)
  data.table(term_class = c("aa", cls), shapley = c(V(character()), sh), sequential = c(V(character()), seqv),
             value_full = full, shapley_fraction = c(V(character()), sh) / full)
}
