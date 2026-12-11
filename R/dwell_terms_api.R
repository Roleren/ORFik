# Entry point of the unified dwell model (dwell_terms_model), aggregation (spread), storage and converters.

#' Unified dwell model: codon, amino acid, pair, motif and ribosome-state terms
#'
#' One hierarchical model of log ribosome dwell time per codon position,
#' fitted with the profiled-gene quasi-Poisson GLM of
#' \code{\link{codon_dwell_model}} (gene rates profiled out exactly,
#' gene-clustered sandwich SEs), output as one long table
#' (\code{dwell_terms}, see Value). Terms (\code{classes}):
#' \itemize{
#' \item "main": per offset, amino acid main effects (\code{aa}) and
#' codon-within-amino-acid deviations (\code{syn}); this is an exact
#' reparameterisation of the codon fit of \code{codon_dwell_model} (same
#' linear predictor). Centring is frequency weighted (weights = positions per
#' codon / amino acid in the fitted rows), so \code{aa + syn} equals the
#' codon_dwell_model beta (unweighted sum-to-zero over codons) only up to a
#' constant per offset; differences between codons, libraries or groups at
#' one offset are identical.
#' \item "pairs": pairwise amino acid interactions for site pairs
#' (\code{pairs}, default \code{\link{dwell_pairs}()}, 9 pairs in -3..+2),
#' estimated as one-hot cells with a ridge penalty (\code{pair_lambda},
#' relative to the mean information of the cells; several values = chosen by
#' held-out deviance) and reported as pure interactions (weighted sums over
#' each amino acid = 0; margins move into the main effects).
#' Consensus / pooled fits only: in library fits (\code{consensus} given) each
#' pair block and each named cell (\code{named_cells}, default the Pro-Pro
#' cell \code{"E-P:P-P"}, excluded from its block) gets one amplitude on the
#' consensus shape.
#' \item "motifs": named higher-order peptide terms: \code{PPP@-3},
#' \code{PPP@-2} (Pro at three consecutive offsets), tunnel charge
#' \code{tunnel_KR:2/3/4+}, \code{tunnel_DE:...} (counts in -10..-3; 0 and 1 =
#' reference); free (penalised) terms in consensus fits, amplitudes in
#' library fits.
#' \item "states": ribosome states at start and stop and the ramps (see
#' \code{\link{dwell_state_design}}), fitted on all codons of each CDS
#' (including the trimmed ones) with the elongation prediction of the same fit
#' as a fixed offset: log effects beyond elongation (multiplicative).
#' }
#' Technical terms: \code{end_bias} reweights reads (footprint end bias, read
#' level, identified by read length and end nucleotides) before counting; its
#' coefficients are reported as \code{tech_endbias} rows and never enter the
#' composition.
#'
#' Strata (O6): libraries with initiation inhibitors (harringtonine,
#' lactimidomycin) must not enter elongation or ramp fits: call with
#' \code{stratum = "init_inhib"}, \code{elongation = FALSE},
#' \code{elong_terms = <consensus elong rows>}: only state terms are fitted,
#' on top of the given elongation prediction (ramp off by default then).
#' @inheritParams codon_dwell_model
#' @param classes character, any of "main", "pairs", "motifs", "states".
#' @param pairs list of offset pairs (see \code{\link{dwell_pairs}}).
#' @param motifs character, motif families to fit ("PPP@-3", "PPP@-2",
#' "tunnel_KR", "tunnel_DE").
#' @param consensus NULL (consensus / free fit) or consensus dwell_terms rows
#' (library fits: pairs and motifs as amplitudes on these shapes).
#' @param named_cells character, pair cells with their own amplitude.
#' @param cells character, named pair cells fitted as single indicator terms
#' (the lean model's PP family, e.g. c("E-P:P-P", "E-P:P-G", "E-P:P-D",
#' "P-A:P-P")), reported as class pair; in library fits they get amplitudes
#' (cell:<label>). Use instead of pairs when the full pair blocks are not used.
#' @param state_design NULL (built from the design CDSs, with tx if given) or
#' a \code{\link{dwell_state_design}}.
#' @param tx NULL or transcripts, for the \code{#-1} state (leader codon).
#' @param state_window character, the window whose elongation terms are the
#' offset of the state fit (default the widest).
#' @param elongation logical, default TRUE. FALSE: no elongation fit (use
#' elong_terms as the elongation prediction of the state fit).
#' @param elong_terms NULL or dwell_terms rows giving the elongation
#' prediction for elongation = FALSE.
#' @param ramp logical, fit the ramp terms (default: TRUE when elongation is
#' fitted).
#' @param scope NULL (default "library:<name>", or "consensus:pooled" when
#' pool) or a label "consensus:<id>", "study:<id>", "group:<id>",
#' "library:<id>".
#' @param stratum character, default "elong" ("init_inhib" for initiation
#' inhibitor libraries).
#' @param pair_lambda numeric, relative ridge of pair cells (default
#' c(0.01, 0.1, 1): chosen by held-out deviance).
#' @param motif_lambda numeric, relative ridge of motif terms, default 0.01.
#' @param shares logical, default FALSE. Class shares of held-out deviance
#' (precedence-constrained Shapley and sequential, aa first) per window
#' (2^k refits; for consensus fits).
#' @param min_obs integer, default 50: rows with fewer positions get support
#' "low_support".
#' @return data.table \code{dwell_terms}: scope, library, stratum, window,
#' term_class, term, offsets, site, level1, level2, estimate (natural log),
#' se, amplitude, amplitude_se, n_obs, weight, shrink (penalty share of the
#' information, penalised rows), support ("ok", "low_support", "shrunk"),
#' model_version, design_signature. Attributes "summary" (per library and
#' window), "shares" (with shares = TRUE), "end_bias".
#' @family codon
#' @export
#' @examples
#' df <- ORFik.template.experiment()
#' df <- df[df$libtype == "RFP", ][1:2, ]
#' res <- dwell_terms_model(df, windows = list(w3_2 = -3:2), pool = TRUE,
#'                          trim_start = 5, trim_end = 5, min_cds_codons = 30,
#'                          min_reads_gene = 10, min_genes = 5, mapper = "all",
#'                          register_gate = "off", pair_lambda = 1)
#' res[, .N, by = term_class]
dwell_terms_model <- function(df = NULL, reads = NULL, design = NULL, cds = NULL, faFile = NULL,
                              windows = c("EPA", "w10_5"), classes = c("main", "pairs", "motifs", "states"),
                              pairs = dwell_pairs(), motifs = c("PPP@-3", "PPP@-2", "tunnel_KR", "tunnel_DE"),
                              consensus = NULL, named_cells = "E-P:P-P", cells = character(),
                              state_design = NULL, tx = NULL, state_window = NULL,
                              elongation = TRUE, elong_terms = NULL, ramp = elongation,
                              pool = FALSE, scope = NULL, stratum = "elong",
                              mapper = c("unique", "all"), type = "pshifted",
                              end_bias = FALSE, shifts = NULL,
                              min_reads_gene = 100, min_genes = 200L, heldout = TRUE,
                              ridge = 1e-6, pair_lambda = c(0.01, 0.1, 1), motif_lambda = 0.01,
                              shares = FALSE, min_obs = 50L,
                              trim_start = 20L, trim_end = 10L, min_cds_codons = 100L,
                              longestPerGene = TRUE, code = GENETIC_CODE,
                              cache_dir = NULL, cache_hash = FALSE, threads = 1L, verbose = TRUE,
                              register_gate = c("exclude", "warn", "off"), register_flags = NULL) {
  mapper <- match.arg(mapper); register_gate <- match.arg(register_gate)
  classes <- match.arg(classes, c("main", "pairs", "motifs", "states"), several.ok = TRUE)
  end_bias <- if (is.logical(end_bias)) END_BIAS_NT * end_bias else as.integer(end_bias)
  if (!is.null(scope) && !grepl("^(consensus|study|group|library):", scope))
    stop("scope must start with consensus:, study:, group: or library:")
  if (!elongation && is.null(elong_terms)) stop("elongation = FALSE needs elong_terms (consensus elongation rows)")
  if (!elongation && !"states" %in% classes) stop("elongation = FALSE fits states only: include 'states' in classes")
  windows <- codon_dwell_norm_windows(windows)
  if (is.null(state_window)) state_window <- names(windows)[which.max(lengths(windows))]
  libmode <- !is.null(consensus)
  if (!pool && !libmode && any(c("pairs", "motifs") %in% classes)) {
    if (verbose) message("Pair cells and motifs are estimated in pooled / consensus fits only; ",
                         "library fits use amplitudes on a consensus (give consensus =): dropping them")
    classes <- setdiff(classes, c("pairs", "motifs"))
  }
  all_offsets <- sort(unique(unlist(windows, use.names = FALSE)))
  # ---- design (as codon_dwell_model)
  if (is.null(design)) {
    if (is.null(cds)) {
      if (is.null(df)) stop("Give df, or cds and faFile, or design")
      cds <- loadRegion(df, "cds", filterTranscripts(df, 0, 1, 0, longestPerGene = longestPerGene))
    }
    if (is.null(faFile)) {
      if (is.null(df)) stop("Give faFile when df is NULL")
      faFile <- findFa(df)
    }
    design <- if (!is.null(cache_dir)) {
      codon_dwell_design_cached(cds, faFile, offsets = all_offsets, trim_start = trim_start, trim_end = trim_end,
                                min_cds_codons = min_cds_codons, code = code, cache_dir = cache_dir, verbose = verbose)
    } else codon_dwell_design(cds, faFile, offsets = all_offsets, trim_start = trim_start, trim_end = trim_end,
                              min_cds_codons = min_cds_codons, code = code)
  }
  codon_dwell_check_design(design)
  if (length(setdiff(all_offsets, design$offsets))) stop("design lacks window offsets")
  design <- codon_dwell_prepare(design, need_nt = end_bias > 0)
  sig <- codon_dwell_design_signature(design)
  dx <- udm_extend_design(design)
  if ("states" %in% classes && is.null(state_design)) {
    if (is.null(tx) && !is.null(df)) tx <- tryCatch(loadRegion(df, "mrna"), error = function(e) NULL)
    state_design <- dwell_state_design(design$cds, design$faFile, tx = tx, code = code)
  }
  # ---- libraries (as codon_dwell_model)
  if (is.null(reads)) {
    if (is.null(df)) stop("Give reads or df")
    libs <- bamVarName(df)
    paths <- filepath(df, type)
    if (mapper == "unique") {
      u <- !grepl("unique_mappers", paths)
      paths[u] <- file.path(dirname(dirname(paths[u])), "unique_mappers", basename(dirname(paths[u])), basename(paths[u]))
    }
    reads <- setNames(as.list(paths), libs)
  } else if (is.character(reads)) {
    reads <- as.list(reads)
  } else if (!is.list(reads) || is.data.frame(reads) || is(reads, "GRangesList")) {
    reads <- if (is(reads, "GRangesList")) as.list(reads) else list(reads)
  }
  if (is.null(names(reads))) names(reads) <- if (all(vapply(reads, is.character, logical(1))))
    sub("_pshifted$", "", sub("\\.[^.]*$", "", basename(unlist(reads)))) else paste0("library", seq_along(reads))
  all_counts <- all(vapply(reads, inherits, logical(1), "dwell_counts"))
  if (end_bias > 0 && is.null(shifts) && !all_counts) {
    if (is.null(df)) stop("end_bias needs shifts (P-site offsets per read length) or df")
    sh <- shifts_load(df)
    stem <- function(x) sub("_pshifted$", "", sub("\\.[^.]*$", "", basename(x)))
    hit <- match(stem(filepath(df, type)), stem(names(sh)))
    if (anyNA(hit)) stop("No shifting table for libraries: ", paste(names(reads)[is.na(hit)], collapse = ", "))
    shifts <- setNames(sh[hit], names(reads))
  }
  if (register_gate != "off" && (!is.null(df) || !is.null(register_flags))) {
    runs <- names(reads)
    if (!is.null(df) && !is.null(df$Run) && !anyNA(df$Run) && all(nzchar(df$Run))) runs <- as.character(df$Run)
    keep <- codon_register_gate(names(reads), runs, df, register_flags, mapper, register_gate, verbose)
    reads <- reads[keep]
  }
  if (length(reads) == 0) stop("No libraries left to fit")
  params <- list(model_version = DWELL_TERMS_VERSION, design = sig, windows = windows, classes = classes,
                 pairs = pairs, motifs = motifs, named_cells = named_cells, cells = cells,
                 consensus = if (libmode) digest::digest(as.data.frame(consensus), algo = "xxhash64"),
                 elong_terms = if (!is.null(elong_terms)) digest::digest(as.data.frame(elong_terms), algo = "xxhash64"),
                 state = if (!is.null(state_design)) digest::digest(list(names(state_design$orfs), state_design$n,
                                                                         state_design$lead, state_design$levels),
                                                                    algo = "xxhash64"),
                 elongation = elongation, ramp = ramp, scope = scope, stratum = stratum, state_window = state_window,
                 min_reads_gene = min_reads_gene, min_genes = min_genes, heldout = heldout, ridge = ridge,
                 pair_lambda = pair_lambda, motif_lambda = motif_lambda, shares = shares, min_obs = min_obs,
                 end_bias = end_bias, pool = pool)
  key_for <- function(nm, x) {
    if (!all(vapply(x, is.character, logical(1)))) return(NULL)
    sh <- if (end_bias > 0) digest::digest(lapply(names(x), function(n) codon_dwell_shift_for(shifts, n, x[[n]])),
                                          algo = "xxhash64")
    c(params, list(library = nm, inputs = lapply(x, codon_dwell_file_key, hash = cache_hash), shifts = sh))
  }
  cache_file <- function(nm) file.path(cache_dir, paste0(gsub("[^A-Za-z0-9._-]", "_", nm), ".udm.rds"))
  units <- if (pool) list(pooled = reads) else lapply(setNames(names(reads), names(reads)),
                                                      function(n) setNames(reads[n], n))
  if (verbose) message("-- Unified dwell model: ", length(design$cds), " CDSs, windows ",
                       paste(names(windows), collapse = ", "), ", classes ", paste(classes, collapse = ", "), "; ",
                       length(reads), " libraries", if (pool) " (pooled)", if (libmode) " (library amplitudes)")
  res <- lapply(names(units), function(nm) {
    x <- units[[nm]]
    key <- if (!is.null(cache_dir)) key_for(nm, x)
    if (!is.null(key)) {
      hit <- codon_dwell_cache_read(cache_file(nm), key)
      if (!is.null(hit)) {
        hit$summary[, cached := TRUE]
        if (verbose) message("- ", nm, ": cached")
        return(hit)
      }
    }
    sc <- if (!is.null(scope)) scope else if (pool) "consensus:pooled" else paste0("library:", nm)
    r <- tryCatch(udm_one(x, dx, state_design, nm, sc, stratum, windows, classes, pairs, motifs, consensus,
                          named_cells, cells, elongation, elong_terms, ramp, state_window, min_reads_gene, min_genes,
                          heldout, ridge, pair_lambda, motif_lambda, shares, min_obs, end_bias, shifts, threads,
                          verbose, sig, key),
                  error = function(e) e)
    if (inherits(r, "error")) {
      if (verbose) message("- ", nm, ": ", conditionMessage(r))
      return(list(terms = NULL, summary = data.table(library = nm, window = names(windows),
                                                     status = conditionMessage(r), quality = "failed",
                                                     model_version = DWELL_TERMS_VERSION, design_signature = sig,
                                                     cached = FALSE)))
    }
    if (!is.null(key)) codon_dwell_cache_write(cache_file(nm), r)
    if (verbose) message("- ", nm, ": ", paste0(r$summary$window, " ", r$summary$quality, collapse = ", "), ", ",
                         r$summary$total_seconds[1], " s")
    r
  })
  out <- rbindlist(lapply(res, `[[`, "terms"), fill = TRUE)
  attr(out, "summary") <- rbindlist(lapply(res, `[[`, "summary"), fill = TRUE)
  sh <- rbindlist(lapply(res, `[[`, "shares"), fill = TRUE)
  if (nrow(sh)) attr(out, "shares") <- sh
  eb <- rbindlist(lapply(res, `[[`, "end_bias"), fill = TRUE)
  if (nrow(eb)) attr(out, "end_bias") <- eb
  out[]
}

udm_support <- function(tt, min_obs) {
  tt[, support := ifelse(!is.finite(estimate) | !is.finite(se) | n_obs < min_obs | se > 1, "low_support",
                         ifelse(!is.na(shrink) & shrink > 0.5, "shrunk", "ok"))]
  tt
}

udm_one <- function(inputs, dx, sd, library, scope, stratum, windows, classes, pairs, motifs, consensus, named_cells,
                    cells, elongation, elong_terms, ramp, state_window, min_reads_gene, min_genes, heldout, ridge,
                    pair_lambda, motif_lambda, shares, min_obs, end_bias, shifts, threads, verbose, sig, key) {
  t0 <- Sys.time()
  cc <- udm_counts(inputs, dx, sd, end_bias, shifts, threads)
  counts <- cc$counts; sy <- cc$state; eb_all <- cc$end_bias
  keep_gene <- counts$gene_total >= min_reads_gene
  base <- function(w) data.table(scope = scope, library = library, stratum = stratum, window = w)
  terms_l <- list(); summ_l <- list(); shares_l <- list()
  elong_rows <- NULL
  if (elongation && "main" %in% classes) for (w in names(windows)) {
    t1 <- Sys.time()
    wo <- windows[[w]]
    sm <- data.table(library = library, window = w, status = "ok", quality = NA_character_,
                     n_genes = sum(keep_gene), n_positions = 0L, cds_psites = counts$cds_psites,
                     iterations = NA_integer_, converged = NA, deviance_explained = NA_real_,
                     heldout_deviance_explained = NA_real_, pair_lambda = NA_real_)
    fitw <- tryCatch({
      if (sum(keep_gene) < min_genes) stop("only ", sum(keep_gene), " genes with >= ", min_reads_gene, " CDS P-sites")
      pr <- if ("pairs" %in% classes && !libmode_of(consensus)) pairs else list()
      mo <- if ("motifs" %in% classes && !libmode_of(consensus)) motifs else character()
      amp <- if (libmode_of(consensus) && any(c("pairs", "motifs") %in% classes)) {
        a <- udm_amp_from_consensus(consensus, dx, w, named_cells)
        if (!"pairs" %in% classes) a$pairs <- list()
        if (!any(c("pairs", "motifs") %in% classes)) a$cells <- list()
        if (!"motifs" %in% classes) a$motifs <- list()
        a
      }
      ce <- if ("motifs" %in% classes && !libmode_of(consensus)) cells else character()
      mk <- function() udm_terms(dx, wo, "codon", pr, mo, amp, cells = ce)
      tm <- mk()
      has_pair <- any(vapply(tm$terms, function(t) t$class == "pair", TRUE))
      lam <- pair_lambda[1]
      if (has_pair && length(pair_lambda) > 1) {
        hv <- vapply(pair_lambda, function(l) udm_fit(dx, tm, counts$y, keep_gene, ridge, l, motif_lambda, threads,
                                                      heldout = TRUE, se = FALSE)$heldout_deviance_explained, 0)
        lam <- pair_lambda[which.max(hv)]
        if (verbose) message("  ", w, ": pair_lambda held-out ", paste(signif(hv, 5), collapse = " / "), " -> ", lam)
      }
      f <- udm_fit(dx, tm, counts$y, keep_gene, ridge, lam, motif_lambda, threads, heldout = heldout)
      f$tm <- tm; f$lam <- if (has_pair) lam else NA_real_
      f
    }, error = function(e) e)
    if (inherits(fitw, "error")) {
      sm[, `:=`(status = conditionMessage(fitw), quality = "failed")]
    } else {
      tt <- udm_terms_table(dx, fitw$tm, fitw)
      terms_l[[length(terms_l) + 1L]] <- cbind(base(w), tt)
      if (w == state_window) elong_rows <- cbind(base(w), tt)
      mab <- suppressWarnings(max(abs(tt[term_class %in% c("aa", "syn")]$estimate), na.rm = TRUE))
      sm[, `:=`(n_positions = fitw$n_positions, iterations = fitw$iterations, converged = fitw$converged,
                deviance_explained = fitw$deviance_explained,
                heldout_deviance_explained = fitw$heldout_deviance_explained, pair_lambda = fitw$lam,
                quality = if (isTRUE(fitw$converged) && is.finite(mab) && mab <= 5) "ok" else "fit")]
      if (shares) {
        s <- udm_class_shares(dx, wo, counts$y, keep_gene,
                              if ("pairs" %in% classes && !libmode_of(consensus)) pairs else list(),
                              if ("motifs" %in% classes && !libmode_of(consensus)) motifs else character(),
                              ridge, if (is.na(fitw$lam)) pair_lambda[1] else fitw$lam, motif_lambda, threads,
                              cells = if ("motifs" %in% classes && !libmode_of(consensus)) cells else character())
        shares_l[[length(shares_l) + 1L]] <- cbind(base(w), s)
      }
    }
    sm[, seconds := round(as.numeric(difftime(Sys.time(), t1, units = "secs")), 2)]
    summ_l[[length(summ_l) + 1L]] <- sm
  }
  if ("states" %in% classes && !is.null(sd)) {
    t1 <- Sys.time()
    el <- if (elongation) elong_rows else elong_terms
    sm <- data.table(library = library, window = "state", status = "ok", quality = NA_character_,
                     n_genes = NA_integer_, n_positions = 0L, cds_psites = sum(sy$gene_total))
    st <- tryCatch({
      if (is.null(el)) stop("no elongation terms for the state fit (window ", state_window, " failed?)")
      keep_orf <- sy$gene_total >= min_reads_gene
      if (sum(keep_orf) < min_genes) stop("only ", sum(keep_orf), " ORFs with >= ", min_reads_gene, " P-sites")
      udm_state_fit(sd, sy$y, el, consensus, state_window, keep_orf, ramp = ramp, ridge = ridge, threads = threads)
    }, error = function(e) e)
    if (inherits(st, "error")) {
      sm[, `:=`(status = conditionMessage(st), quality = "failed")]
    } else {
      terms_l[[length(terms_l) + 1L]] <- cbind(base("state"), st$terms)
      sm[, `:=`(n_genes = st$n_orfs, n_positions = st$n_rows, iterations = st$fit$iterations,
                converged = st$fit$converged, deviance_explained = st$fit$deviance_explained,
                quality = if (isTRUE(st$fit$converged)) "ok" else "fit")]
    }
    sm[, seconds := round(as.numeric(difftime(Sys.time(), t1, units = "secs")), 2)]
    summ_l[[length(summ_l) + 1L]] <- sm
  }
  if (length(eb_all)) {
    eb <- rbindlist(eb_all)
    if (nrow(eb)) terms_l[[length(terms_l) + 1L]] <- udm_endbias_rows(eb, base("tech"))
  }
  tt <- rbindlist(terms_l, fill = TRUE)
  if (nrow(tt)) {
    tt <- udm_support(tt, min_obs)
    tt[, `:=`(model_version = DWELL_TERMS_VERSION, design_signature = sig)]
    tt[, penalised := NULL]
  }
  summ <- rbindlist(summ_l, fill = TRUE)
  summ[, `:=`(scope = scope, stratum = stratum, model_version = DWELL_TERMS_VERSION, design_signature = sig,
              cached = FALSE, total_seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2))]
  list(key = key, terms = tt, summary = summ, shares = rbindlist(shares_l, fill = TRUE),
       end_bias = if (length(eb_all)) rbindlist(eb_all))
}

# Counts of one unit (library, or a pooled list): elongation design rows, state design rows, end-bias coefficients.
# An input may also be a precomputed dwell_counts object (dwell_terms_counts()), which is summed as is.
udm_counts <- function(inputs, dx, sd, end_bias, shifts, threads) {
  counts <- NULL; sy <- NULL; eb_all <- list()
  addc <- function(cnt, s1) {
    if (is.null(counts)) counts <<- cnt else {
      counts$y <<- counts$y + cnt$y; counts$gene_total <<- counts$gene_total + cnt$gene_total
      counts$cds_psites <<- counts$cds_psites + cnt$cds_psites
    }
    if (!is.null(s1)) sy <<- if (is.null(sy)) s1 else list(y = sy$y + s1$y, gene_total = sy$gene_total + s1$gene_total)
  }
  for (i in seq_along(inputs)) {
    x <- inputs[[i]]
    if (is.function(x)) x <- x()
    if (inherits(x, "dwell_counts")) {
      if (x$design_signature != codon_dwell_design_signature(dx)) stop("dwell_counts made with another design")
      if (!is.null(sd) && is.null(x$state)) stop("dwell_counts without state counts (states requested)")
      if (x$end_bias != end_bias) stop("dwell_counts made with end_bias = ", x$end_bias)
      addc(x$counts, if (!is.null(sd)) x$state)
      if (length(x$end_bias_coef)) eb_all[[length(eb_all) + 1L]] <- x$end_bias_coef
      next
    }
    path <- if (is.character(x)) x else NULL
    inp <- codon_dwell_psite_input(x, need_size = end_bias > 0)
    rm(x)
    cnt <- codon_dwell_input_counts(inp, dx, need_map = end_bias > 0)
    wr <- inp$w
    if (end_bias > 0) {
      if (is.null(inp$size)) stop("end_bias needs read lengths: a 'size' column (pshifted ofst)")
      eb <- codon_dwell_end_bias(cnt$map, dx, inp$size, codon_dwell_shift_for(shifts, names(inputs)[i], path),
                                 end_nt = end_bias, threads = threads)
      cnt$counts$y <- codon_dwell_counts(design = dx, map = cnt$map, w = eb$w)$y
      wr[cnt$map$idx] <- eb$w
      eb_all[[length(eb_all) + 1L]] <- cbind(library = names(inputs)[i], eb$coef)
    }
    s1 <- if (!is.null(sd)) udm_state_counts(sd, inp, wr)
    rm(inp)
    addc(cnt$counts, s1)
  }
  list(counts = counts, state = sy, end_bias = eb_all)
}

#' Counts for the unified dwell model (for pooled fits from parallel workers)
#'
#' P-site counts of one or more libraries (summed) on the rows of a codon
#' dwell design and of a state design, after the optional read-level end-bias
#' reweighting, as an object that \code{\link{dwell_terms_model}} accepts as
#' \code{reads} (list elements). Sums of these objects (\code{+}) are pooled
#' counts, so a consensus over many libraries can be counted in parallel
#' processes and fitted once.
#' @inheritParams dwell_terms_model
#' @param reads named list of P-site inputs (paths, GRanges, tables).
#' @param design a codon_dwell_design.
#' @return an object of class "dwell_counts"
#' @family codon
#' @export
dwell_terms_counts <- function(reads, design, state_design = NULL, end_bias = FALSE, shifts = NULL, threads = 1L) {
  end_bias <- if (is.logical(end_bias)) END_BIAS_NT * end_bias else as.integer(end_bias)
  design <- codon_dwell_prepare(design, need_nt = end_bias > 0)
  dx <- udm_extend_design(design)
  if (!is.list(reads)) reads <- as.list(reads)
  cc <- udm_counts(reads, dx, state_design, end_bias, shifts, threads)
  structure(list(counts = cc$counts, state = cc$state, end_bias_coef = rbindlist(cc$end_bias, fill = TRUE),
                 end_bias = end_bias, libraries = names(reads), design_signature = codon_dwell_design_signature(dx)),
            class = "dwell_counts")
}

#' @export
"+.dwell_counts" <- function(e1, e2) {
  stopifnot(e1$design_signature == e2$design_signature, e1$end_bias == e2$end_bias)
  e1$counts$y <- e1$counts$y + e2$counts$y; e1$counts$gene_total <- e1$counts$gene_total + e2$counts$gene_total
  e1$counts$cds_psites <- e1$counts$cds_psites + e2$counts$cds_psites
  if (!is.null(e1$state) && !is.null(e2$state))
    e1$state <- list(y = e1$state$y + e2$state$y, gene_total = e1$state$gene_total + e2$state$gene_total)
  else e1$state <- NULL
  e1$end_bias_coef <- rbind(e1$end_bias_coef, e2$end_bias_coef, fill = TRUE)
  e1$libraries <- c(e1$libraries, e2$libraries)
  e1
}

libmode_of <- function(consensus) !is.null(consensus)

# End-bias coefficients -> tech_endbias rows (identified by read length and end nucleotide; never composed).
udm_endbias_rows <- function(eb, base) {
  eb <- as.data.table(eb)
  cn <- colnames(eb)
  lab_cols <- setdiff(cn, c("library", "beta", "se"))
  term <- do.call(paste, c(lapply(lab_cols, function(c) eb[[c]]), sep = ":"))
  out <- data.table(term_class = "tech_endbias", term = term, offsets = NA_character_, site = "",
                    level1 = NA_character_, level2 = NA_character_, n_obs = NA_real_, weight = NA_real_,
                    penalised = FALSE, estimate = eb$beta, se = if ("se" %in% cn) eb$se else NA_real_,
                    shrink = NA_real_, amplitude = NA_real_, amplitude_se = NA_real_)
  cbind(base[rep(1L, nrow(out))], out)
}

#' Between-study and between-library spread of dwell_terms
#'
#' Method-of-moments variance components of library-level dwell_terms rows per
#' term: \code{sd_library} = SD between libraries of one study beyond their
#' sampling error, \code{sd_study} = SD between study means beyond the
#' within-study part (for amplitude rows: \code{amp_sd_*}). Used by
#' simulations to draw study / library deviations around a consensus.
#' @param lib_terms dwell_terms rows of many libraries (scope "library:...").
#' @param study named character (names = library) or data.frame with columns
#' library and study.
#' @return data.table: window, term_class, term, n_lib, n_study, mean_est,
#' sd_study, sd_library (amplitude rows: values in amp_sd_study,
#' amp_sd_library).
#' @family codon
#' @export
dwell_terms_spread <- function(lib_terms, study) {
  if (is.data.frame(study)) study <- setNames(as.character(study$study), study$library)
  x <- as.data.table(lib_terms)[!is.na(estimate) & term_class != "tech_endbias"]
  x[, study := study[library]]
  x <- x[!is.na(study)]
  x[, est := ifelse(term_class == "amplitude", amplitude, estimate)]
  x[, mse := se^2]
  within <- x[, .(m = mean(est), v = if (.N > 1) stats::var(est) else NA_real_, n = .N, mse = mean(mse, na.rm = TRUE)),
              by = .(window, term_class, term, study)]
  out <- within[, {
    vl <- pmax(mean(v - mse, na.rm = TRUE), 0)
    vs <- if (.N > 1) pmax(stats::var(m) - mean(vl / n + mse / n, na.rm = TRUE), 0) else NA_real_
    .(n_lib = sum(n), n_study = .N, mean_est = mean(m), sd_study = sqrt(vs), sd_library = sqrt(vl))
  }, by = .(window, term_class, term)]
  out[, `:=`(amp_sd_study = ifelse(term_class == "amplitude", sd_study, NA_real_),
             amp_sd_library = ifelse(term_class == "amplitude", sd_library, NA_real_))]
  out[term_class == "amplitude", `:=`(sd_study = NA_real_, sd_library = NA_real_)]
  out[]
}

#' Write a dwell_terms consensus to the references folder
#'
#' Stores \code{dwell_terms.fst}, \code{dwell_terms_summary.fst}, the class
#' shares and a README with the header fields under
#' \code{<root>/<organism>/dwell_model/<version>/}. The \code{current}
#' symlink is never changed here (repointed after validation).
#' @param terms dwell_terms table (attributes summary / shares are written too).
#' @param organism character, e.g. "homo_sapiens".
#' @param version character, e.g. "v1_20261211".
#' @param root references root, default "~/livemount/Bio_data/references".
#' @param header named list of extra header fields (annotation, ORFik commit, ...).
#' @return the output directory, invisibly
#' @family codon
#' @export
dwell_terms_write <- function(terms, organism, version, root = "~/livemount/Bio_data/references",
                              header = list()) {
  dir <- file.path(path.expand(root), organism, "dwell_model", version)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  fst::write_fst(as.data.frame(terms), file.path(dir, "dwell_terms.fst"))
  if (!is.null(attr(terms, "summary"))) fst::write_fst(as.data.frame(attr(terms, "summary")),
                                                        file.path(dir, "dwell_terms_summary.fst"))
  if (!is.null(attr(terms, "shares"))) data.table::fwrite(attr(terms, "shares"), file.path(dir, "class_shares.csv"))
  h <- c(list(organism = organism, version = version, model_version = DWELL_TERMS_VERSION,
              ORFik = as.character(utils::packageVersion("ORFik")), written = format(Sys.time(), tz = "UTC"),
              units = "natural log; state/ramp = log effect beyond the elongation prediction (multiplicative)",
              coordinates = "offsets = codons from the A site (E -2, P -1, A 0); states anchored on the P-site codon",
              centring = "aa/syn/pair/motif weighted sum-to-zero (frequency in fitted rows)"), header)
  writeLines(paste0(names(h), ": ", unlist(h)), file.path(dir, "README"))
  invisible(dir)
}

#' Converters from dwell_terms to older table shapes
#'
#' Transition shims (stamp model_version):
#' \code{dwell_terms_to_codon_table}: per library / scope, window, offset and
#' codon, beta = aa + syn re-centred unweighted (sum-to-zero over the codons
#' present, the codon_dwell_model / atlas convention) and se (of aa + syn,
#' approximate: sqrt(se_aa^2 + se_syn^2)).
#' \code{dwell_terms_to_coveragesim_dwell}: the codon_dwell_human.csv shape
#' (offset, codon, atlas_consensus, study_sd, library_sd).
#' \code{dwell_terms_to_token_table}: the legacy single-site token table
#' (seqs, alpha, variable) incl. ###, %%%, &&& and stop rows; loses context,
#' pairs and ramps.
#' @param dt dwell_terms rows (one scope, or several: grouped by scope/library).
#' @param window character, default "w10_5".
#' @param spread NULL or \code{\link{dwell_terms_spread}} output.
#' @param site "a-site" or "p-site" (token table).
#' @return data.table
#' @family codon
#' @export
dwell_terms_to_codon_table <- function(dt, window = "w10_5") {
  w <- window
  x <- as.data.table(dt)[get("window") == w & term_class %in% c("aa", "syn")]
  aa_t <- x[term_class == "aa", .(scope, library, window, offsets, aa = level1, est_aa = estimate, se_aa = se)]
  syn <- x[term_class == "syn", .(scope, library, window, offsets, codon = level1, est_syn = estimate, se_syn = se,
                                  model_version)]
  syn[, aa := unname(GENETIC_CODE[codon])]
  m <- merge(syn, aa_t, by = c("scope", "library", "window", "offsets", "aa"))
  m[, beta := est_aa + est_syn]
  m[, beta := beta - mean(beta), by = .(scope, library, window, offsets)]
  m[, se := sqrt(se_aa^2 + se_syn^2)]
  m[, offset := as.integer(offsets)]
  m[order(scope, library, window, offset, codon), .(scope, Run = library, window, offset, codon, aa, beta, se,
                                                    model_version)]
}

#' @rdname dwell_terms_to_codon_table
#' @export
dwell_terms_to_coveragesim_dwell <- function(dt, spread = NULL, window = "w10_5") {
  ct <- dwell_terms_to_codon_table(dt, window)
  out <- ct[, .(atlas_consensus = mean(beta)), by = .(offset, codon)]
  out[, `:=`(study_sd = NA_real_, library_sd = NA_real_, h1_beta = NA_real_)]
  if (!is.null(spread)) {
    sp <- as.data.table(spread)[get("window") == window & term_class %in% c("aa", "syn")]
    sp[, `:=`(offset = as.integer(sub("^([EPA])$", "", sub(":.*", "", term))))]
    site <- sub(":.*", "", sp$term)
    sp[, offset := as.integer(ifelse(site == "E", -2L, ifelse(site == "P", -1L, ifelse(site == "A", 0L,
                                                                                         suppressWarnings(as.integer(site))))))]
    sp[, lev := sub("^[^:]*:", "", term)]
    syn <- sp[term_class == "syn", .(offset, codon = lev, s_study = sd_study, s_lib = sd_library)]
    aa_s <- sp[term_class == "aa", .(offset, aa = lev, a_study = sd_study, a_lib = sd_library)]
    syn[, aa := unname(GENETIC_CODE[codon])]
    s <- merge(syn, aa_s, by = c("offset", "aa"), all.x = TRUE)
    s[, `:=`(study_sd = sqrt(s_study^2 + a_study^2), library_sd = sqrt(s_lib^2 + a_lib^2))]
    out[s, `:=`(study_sd = i.study_sd, library_sd = i.library_sd), on = c("offset", "codon")]
  }
  out[, model_version := DWELL_TERMS_VERSION]
  out[order(offset, codon)]
}

#' @rdname dwell_terms_to_codon_table
#' @export
dwell_terms_to_token_table <- function(dt, site = c("a-site", "p-site"), window = "w10_5") {
  site <- match.arg(site)
  o <- if (site == "a-site") 0L else -1L
  ct <- dwell_terms_to_codon_table(dt, window)[offset == o, .(beta = mean(beta)), by = codon]
  st <- as.data.table(dt)[term_class == "state", .(est = mean(estimate)), by = term]
  g <- function(t) { v <- st$est[st$term == t]; if (length(v)) v else NA_real_ }
  stops <- c("TAA", "TAG", "TGA")
  # A-site table: ### = start codon in A (#-1), %%% = start in P (#), &&& = last sense codon (&-1 in A terms);
  # stop rows = terminating ribosome (&). P-site table: ### = #, %%% = #+1, &&& = &, stop rows = &+1.
  if (site == "a-site") {
    tok <- c("###" = g("#-1:ATG"), "%%%" = g("#:ATG"), "&&&" = mean(sapply(paste0("&-1:", stops), g), na.rm = TRUE))
    stp <- sapply(paste0("&:", stops), g)
  } else {
    tok <- c("###" = g("#:ATG"), "%%%" = g("#+1:ATG"), "&&&" = mean(sapply(paste0("&:", stops), g), na.rm = TRUE))
    stp <- sapply(paste0("&+1:", stops), g)
  }
  out <- data.table(seqs = c(ct$codon, names(tok), stops), lb = c(ct$beta, tok, stp))
  out[, alpha := exp(lb - stats::median(ct$beta))]
  out[, `:=`(variable = "udm_v1", model_version = DWELL_TERMS_VERSION, lb = NULL)]
  out[]
}
