# Merged codon dwell model (codon_dwell_model): one count pass per library, several windows, optional end bias,
# amino acid layer / amino acid fit, gene subsets, pooled fits and a per-library result cache keyed on the input files
# and parameters. The estimator is the one of codon_dwell() (profiled-gene quasi-Poisson GLM, src/codon_dwell.cpp).
utils::globalVariables(c("window", "aa_beta", "syn_dev", "se_ref", "n_codons", "wt", "quality",
                         "max_abs_beta", "n_genes", "heldout_converged"))

# Bump when the estimates or the output of codon_dwell_model change (invalidates caches).
CODON_DWELL_MODEL_VERSION <- "1.0.0"

#' Codon dwell model windows
#'
#' The named offset windows of \code{\link{codon_dwell_model}}: "EPA" (offsets
#' -2..0: E, P and A site) and "w10_5" (-10..+5 codons from the A site), the
#' two windows of the codon dwell atlas.
#' @param which character, preset names, default both.
#' @return a named list of integer offsets
#' @family codon
#' @export
#' @examples
#' codon_dwell_windows()
codon_dwell_windows <- function(which = c("EPA", "w10_5")) {
  presets <- list(EPA = -2:0, w10_5 = -10:5)
  bad <- setdiff(which, names(presets))
  if (length(bad)) stop("Unknown window preset(s): ", paste(bad, collapse = ", "),
                        " (presets: ", paste(names(presets), collapse = ", "), ")")
  presets[which]
}

codon_dwell_norm_windows <- function(windows) {
  if (is.character(windows)) return(codon_dwell_windows(windows))
  if (is.numeric(windows)) windows <- list(windows)
  stopifnot(is.list(windows), length(windows) > 0)
  if (is.null(names(windows))) names(windows) <- rep("", length(windows))
  nm <- names(windows)
  windows <- lapply(windows, function(w) {
    w <- as.integer(w); stopifnot(length(w) > 0, !anyNA(w), !anyDuplicated(w)); sort(w) })
  for (i in which(!nzchar(nm))) nm[i] <- paste0("w", -min(windows[[i]]), "_", max(windows[[i]]))
  if (anyDuplicated(nm)) stop("window names must be unique")
  setNames(windows, nm)
}

#' Signature of a codon dwell design
#'
#' A short hash of everything in a design that changes the estimates (CDS
#' names and lengths, codes, offsets, trimming, codon table), used as the
#' design part of the \code{\link{codon_dwell_model}} cache key.
#' @param design a codon_dwell_design
#' @return character, the hash
#' @family codon
#' @export
codon_dwell_design_signature <- function(design) {
  stopifnot(is(design, "codon_dwell_design"))
  if (!is.null(design$signature)) return(design$signature)
  digest::digest(list(names(design$cds), as.integer(design$ncodons), design$offsets,
                      design$trim_start, design$trim_end, design$sense, design$aa,
                      digest::digest(design$codes, algo = "xxhash64")), algo = "xxhash64")
}

codon_dwell_file_key <- function(path, hash = FALSE) {
  path <- normalizePath(path, mustWork = TRUE)
  fi <- file.info(path)
  key <- list(path = path, size = as.numeric(fi$size), mtime = as.numeric(fi$mtime))
  if (hash) key$hash <- digest::digest(file = path, algo = "xxhash64")
  key
}

codon_dwell_cache_read <- function(file, key) {
  if (!file.exists(file)) return(NULL)
  x <- tryCatch(readRDS(file), error = function(e) NULL)
  if (is.null(x) || !identical(x$key, key)) return(NULL)
  x
}

codon_dwell_cache_write <- function(file, x) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = ".tmp_", tmpdir = dirname(file), fileext = ".rds")
  saveRDS(x, tmp)
  if (!file.rename(tmp, file)) { unlink(tmp); warning("could not write cache file ", file) }
  invisible(file)
}

#' Codon dwell design with a file cache
#'
#' \code{\link{codon_dwell_design}}, stored in cache_dir under a key of the
#' CDS ranges, the fasta file (path, size, modification time) and the design
#' parameters: built once, read back while none of them changes.
#' @inheritParams codon_dwell_design
#' @param cache_dir directory for the cached designs (created if needed).
#' @param verbose logical, default TRUE.
#' @return a codon_dwell_design (with element signature)
#' @family codon
#' @export
codon_dwell_design_cached <- function(cds, faFile, offsets = -10:5, trim_start = 20L,
                                      trim_end = 10L, min_cds_codons = 100L,
                                      code = GENETIC_CODE, cache_dir, verbose = TRUE) {
  fa <- as.character(BiocGenerics::path(findFa(faFile)))
  key <- list(version = CODON_DWELL_MODEL_VERSION, cds = digest::digest(cds, algo = "xxhash64"),
              fasta = codon_dwell_file_key(fa), offsets = as.integer(offsets),
              trim = as.integer(c(trim_start, trim_end)), min_cds_codons = as.integer(min_cds_codons),
              code = code)
  file <- file.path(cache_dir, paste0("codon_dwell_design_", digest::digest(key, algo = "xxhash64"), ".rds"))
  hit <- codon_dwell_cache_read(file, key)
  if (!is.null(hit)) {
    if (verbose) message("Codon dwell design from cache: ", file)
    return(hit$design)
  }
  design <- codon_dwell_design(cds, faFile, offsets = offsets, trim_start = trim_start,
                               trim_end = trim_end, min_cds_codons = min_cds_codons, code = code)
  design$signature <- codon_dwell_design_signature(design)
  codon_dwell_cache_write(file, list(key = key, design = design))
  if (verbose) message("Codon dwell design cached: ", file)
  design
}

# P-site input of one library as plain vectors. reads: path (ofst / fst read with fst directly, other formats with
# fimport), a GRanges-like object, or a data.frame. A data.frame (or fst file) with columns tx and pos is a transcript
# table: P-sites already in CDS coordinates (tx = CDS name of the design, pos = 1-based nt position in the CDS);
# otherwise genomic columns seqnames, start (and width or end), strand. Weights from "score", read lengths from "size".
codon_dwell_psite_input <- function(reads, need_size = TRUE) {
  if (is.character(reads)) {
    stopifnot(length(reads) == 1)
    if (grepl("\\.(ofst|fst)$", reads)) {
      cols <- fst::metadata_fst(reads)$columnNames
      want <- intersect(cols, c("tx", "pos", "seqnames", "start", "end", "width", "strand", "score",
                                if (need_size) "size"))
      reads <- fst::read_fst(reads, columns = want, as.data.table = TRUE)
    } else reads <- fimport(reads)
  }
  if (is.data.frame(reads)) {
    n <- nrow(reads)
    w <- if (is.null(reads$score)) rep(1, n) else as.numeric(reads$score)
    if (all(c("tx", "pos") %in% colnames(reads)))
      return(list(type = "tx", tx = as.character(reads$tx), pos = as.integer(reads$pos), w = w,
                  size = reads$size, n = n))
    if (!all(c("seqnames", "start", "strand") %in% colnames(reads)))
      stop("reads table needs columns tx + pos (transcript table) or seqnames, start, strand (genomic)")
    sn <- reads$seqnames; if (!is.factor(sn)) sn <- factor(sn)
    st <- reads$strand; if (!is.factor(st)) st <- factor(st, levels = c("+", "-", "*"))
    start <- as.integer(reads$start)
    end <- if (!is.null(reads$end)) as.integer(reads$end) else if (!is.null(reads$width))
      start + as.integer(reads$width) - 1L else start
    return(list(type = "genome", chr = as.integer(sn), levels = levels(sn),
                strand = match(levels(st), c("+", "-", "*"))[as.integer(st)],
                start = start, end = end, w = w, size = reads$size, n = n))
  }
  w <- mcols(reads)$score
  size <- mcols(reads)$size
  if (!is(reads, "GRanges")) reads <- granges(reads)
  if (is.null(w)) w <- rep(1, length(reads))
  list(type = "genome", chr = as.integer(seqnames(reads)), levels = seqlevels(reads),
       strand = as.integer(strand(reads)), start = start(reads), end = end(reads),
       w = as.numeric(w), size = size, n = length(reads))
}

# Counts per design row (and the map when needed, for end bias) from codon_dwell_psite_input().
codon_dwell_input_counts <- function(inp, design, need_map = FALSE) {
  G <- length(design$cds); nr <- nrow(design$codes)
  if (inp$type == "tx") {
    g <- match(inp$tx, names(design$cds))
    ok <- which(!is.na(g) & !is.na(inp$pos) & inp$pos >= 1L)
    ok <- ok[inp$pos[ok] <= 3L * design$ncodons[g[ok]]]
    map <- list(gene = g[ok], tx = inp$pos[ok], w = inp$w[ok], idx = ok)
    return(list(counts = codon_dwell_counts(design = design, map = map),
                map = if (need_map) map))
  }
  ix <- design$index
  if (inp$n == 0) {
    map <- list(gene = integer(), tx = integer(), w = numeric(), idx = integer())
    return(list(counts = list(y = numeric(nr), gene_total = numeric(G), cds_psites = 0),
                map = if (need_map) map))
  }
  lv <- match(inp$levels, ix$seqlevels)
  if (need_map) {
    m <- codon_dwell_map_cpp(inp$chr, inp$strand, inp$start, inp$end, lv,
                             ix$key_start, ix$key_end, as.integer(ix$layer_end), ix$start, ix$end,
                             ix$minus, ix$gene, ix$tx0)
    map <- list(gene = m$gene, tx = m$tx, w = inp$w[m$idx], idx = m$idx)
    return(list(counts = codon_dwell_counts(design = design, map = map), map = map))
  }
  cc <- codon_dwell_map_count_cpp(inp$chr, inp$strand, inp$start, inp$end, lv,
                                  ix$key_start, ix$key_end, as.integer(ix$layer_end), ix$start, ix$end,
                                  ix$minus, ix$gene, ix$tx0, as.numeric(inp$w),
                                  as.integer(design$ncodons), as.numeric(design$row_start),
                                  design$trim_start, design$trim_end, nr)
  list(counts = list(y = cc$y, gene_total = cc$gene_total, cds_psites = sum(cc$gene_total)))
}

# Amino acid view of a design: codes recoded to amino acids (reference = amino acid of the first sense codon), only the
# columns of the given offsets.
codon_dwell_aa_design <- function(design, offsets) {
  v <- codon_dwell_view(design, offsets)
  lev <- unique(design$aa)
  map <- as.raw(match(design$aa, lev) - 1L)
  codes <- matrix(as.raw(0), nrow(design$codes), length(v$cols))
  for (k in seq_along(v$cols)) codes[, k] <- map[as.integer(design$codes[, v$cols[k] + 1L]) + 1L]
  colnames(codes) <- v$offsets
  v$codes <- codes; v$cols <- NULL
  v$sense <- lev; v$aa <- lev
  v
}

# Amino acid layer of codon betas: per library, window and offset, aa_beta = inverse-variance (se) weighted mean of the
# betas of the amino acid's codons (equal weights when SEs are missing), syn_dev = beta - aa_beta.
codon_dwell_aa_layer <- function(coef) {
  coef[, wt := 1 / se^2]
  coef[!is.finite(wt) | is.na(beta), wt := NA_real_]
  coef[!is.na(codon) & !is.na(beta),
       `:=`(aa_beta = if (all(is.na(wt))) mean(beta) else sum((wt * beta)[!is.na(wt)]) / sum(wt, na.rm = TRUE),
            n_codons = .N),
       by = .(library, window, offset, aa)]
  coef[, syn_dev := beta - aa_beta]
  coef[, wt := NULL]
  coef[]
}

# One library (or a pooled set): counts -> optional end bias -> one fit per window (+ aa fits) -> long table.
codon_dwell_model_one <- function(inputs, design, library, windows, keep_mask, min_reads_gene, min_genes,
                                  heldout, ridge, max_abs_beta, end_bias, shifts, aa, threads, verbose,
                                  sig, cache_key) {
  t0 <- Sys.time()
  S <- length(design$sense)
  counts <- NULL; eb_all <- list(); eb_info <- NULL
  for (i in seq_along(inputs)) {
    x <- inputs[[i]]
    if (is.function(x)) x <- x()
    path <- if (is.character(x)) x else NULL
    inp <- codon_dwell_psite_input(x, need_size = end_bias > 0)
    rm(x)
    cnt <- codon_dwell_input_counts(inp, design, need_map = end_bias > 0)
    if (end_bias > 0) {
      eb <- tryCatch({
        if (is.null(inp$size)) stop("end_bias needs read lengths: a 'size' column (pshifted ofst)")
        codon_dwell_end_bias(cnt$map, design, inp$size,
                             codon_dwell_shift_for(shifts, names(inputs)[i], path),
                             end_nt = end_bias, threads = threads)
      }, error = function(e) e)
      if (inherits(eb, "error")) stop("end bias: ", conditionMessage(eb))
      cnt$counts$y_raw <- cnt$counts$y
      cnt$counts$y <- codon_dwell_counts(design = design, map = cnt$map, w = eb$w)$y
      eb_all[[length(eb_all) + 1L]] <- cbind(library = names(inputs)[i], eb$coef)
      eb_info <- rbind(eb_info, data.frame(categories = nrow(eb$categories), fraction = eb$modelled_fraction))
    }
    rm(inp)
    cnt <- cnt$counts
    if (is.null(counts)) counts <- cnt else {
      counts$y <- counts$y + cnt$y; counts$gene_total <- counts$gene_total + cnt$gene_total
      counts$cds_psites <- counts$cds_psites + cnt$cds_psites
    }
  }
  keep_gene <- counts$gene_total >= min_reads_gene & keep_mask
  fits <- c(lapply(names(windows), function(w) list(window = w, offsets = windows[[w]], aa = FALSE)),
            if (aa == "fit") lapply(names(windows), function(w)
              list(window = paste0(w, "_aa"), offsets = windows[[w]], aa = TRUE)))
  coef_l <- summ_l <- vector("list", length(fits))
  for (j in seq_along(fits)) {
    f <- fits[[j]]
    t1 <- Sys.time()
    d <- if (f$aa) codon_dwell_aa_design(design, f$offsets) else codon_dwell_view(design, f$offsets)
    Sj <- length(d$sense); K <- length(d$offsets)
    cf <- data.table(library = library, window = f$window, offset = rep(d$offsets, each = Sj), site = "",
                     codon = if (f$aa) NA_character_ else rep(d$sense, K), aa = rep(d$aa, K),
                     beta = NA_real_, se = NA_real_, se_ref = NA_real_)
    cf[offset == 0L, site := "A"]; cf[offset == -1L, site := "P"]; cf[offset == -2L, site := "E"]
    sm <- data.table(library = library, window = f$window, status = "ok", quality = NA_character_,
                     n_genes = sum(keep_gene), n_positions = 0L, cds_psites = counts$cds_psites,
                     psites_used = sum(counts$y[keep_gene[design$gene]]),
                     iterations = NA_integer_, converged = NA, max_abs_beta = NA_real_,
                     deviance_explained = NA_real_, heldout_deviance_explained = NA_real_,
                     heldout_converged = NA, lambda = NA_real_)
    fit <- tryCatch({
      if (sum(keep_gene) < min_genes)
        stop("only ", sum(keep_gene), " genes with >= ", min_reads_gene, " CDS P-sites (min_genes = ", min_genes, ")")
      codon_dwell_glm(d, counts, keep_gene, heldout = heldout, threads = threads, ridge = ridge,
                      line_search = TRUE, fast_heldout = TRUE)
    }, error = function(e) e)
    if (inherits(fit, "error")) {
      sm[, `:=`(status = conditionMessage(fit), quality = "failed")]
    } else {
      cf[, `:=`(beta = fit$beta, se = fit$se, se_ref = fit$se_ref)]
      mab <- suppressWarnings(max(abs(fit$beta), na.rm = TRUE))
      q <- if (isTRUE(fit$summary$converged) && is.finite(mab) && mab <= max_abs_beta) "ok" else "fit"
      sm[, `:=`(n_positions = fit$n_positions, iterations = fit$summary$iterations,
                converged = fit$summary$converged, max_abs_beta = mab,
                deviance_explained = fit$summary$deviance_explained,
                heldout_deviance_explained = fit$summary$heldout_deviance_explained,
                heldout_converged = fit$summary$heldout_converged, lambda = fit$lambda,
                quality = q)]
    }
    sm[, seconds := round(as.numeric(difftime(Sys.time(), t1, units = "secs")), 2)]
    coef_l[[j]] <- cf; summ_l[[j]] <- sm
  }
  coef <- rbindlist(coef_l)
  if (aa != "none") codon_dwell_aa_layer(coef)
  summ <- rbindlist(summ_l)
  summ[, `:=`(end_bias = end_bias, end_bias_categories = if (is.null(eb_info)) NA_integer_ else sum(eb_info$categories),
              end_bias_fraction = if (is.null(eb_info)) NA_real_ else mean(eb_info$fraction),
              model_version = CODON_DWELL_MODEL_VERSION, design_signature = sig, cached = FALSE,
              total_seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2))]
  list(key = cache_key, coef = coef, summary = summ,
       end_bias = if (length(eb_all)) rbindlist(eb_all) else NULL)
}

#' Codon dwell model: all windows, switchable features, cached per library
#'
#' The merged codon dwell model: the estimator of \code{\link{codon_dwell}}
#' (profiled-gene quasi-Poisson GLM with one-hot codons at offsets around the
#' A site, gene effects profiled out, gene-clustered sandwich SEs, betas
#' sum-to-zero per offset) run once per library for several offset windows from
#' one pass over the P-sites, with switchable features and a result cache, so
#' it can be called once per library / collection by a pipeline.
#'
#' Each window is a separate fit on the same codon positions (rows of the
#' design, trimmed by the design's trim_start / trim_end) and the same genes:
#' the E/P/A fit ("EPA") is not a slice of the -10..+5 fit ("w10_5"), since a
#' narrow window absorbs the effects of neighbouring codons. The design must
#' contain every window offset (by default it is built for the union of the
#' windows, so trimming must fit the widest window).
#'
#' Features and switches:
#' \itemize{
#' \item windows: named offset sets (\code{\link{codon_dwell_windows}}).
#' \item genes: a pre-subset gene / transcript table (character vector of CDS
#' names, or a data.frame with one of the columns tx_name, transcript, tx or
#' name, e.g. primary isoforms): only these CDSs are fitted. P-sites are
#' still mapped over all design CDSs (a P-site in two overlapping CDSs counts
#' for both).
#' \item reads can be a transcript table (columns tx = CDS name, pos =
#' 1-based nucleotide position of the P-site in the CDS, score, optional size),
#' e.g. P-sites already in transcript coordinates, as data.frame or fst file.
#' \item mapper: with df, "unique" (default) uses the unique-mapper P-site
#' files (aligned/unique_mappers/pshifted), "all" the all-mapper files.
#' \item end_bias: footprint end bias stage of \code{\link{codon_dwell}}
#' (read level, end_nt nucleotides per end + cut-site flank; off by default).
#' \item aa: "layer" (default) adds aa_beta (inverse-variance weighted mean of the
#' codon betas of each amino acid, per offset) and syn_dev (beta - aa_beta,
#' the synonymous deviation): an exact reparameterisation, no extra fit;
#' "fit" = the layer plus a fit of each window with synonymous codons merged
#' (amino acid one-hot, windows named "<window>_aa"); "none".
#' \item pool: fit the summed counts of all libraries once (e.g. per study;
#' valid since the model is Poisson in the counts).
#' \item ridge: penalty 0.5 * lambda * ||beta||^2 on the reference contrasts with
#' lambda = ridge * mean diagonal of the information matrix (default 1e-6),
#' plus a step-halving line search, so codons with almost no information
#' cannot diverge; ridge = 0 gives the plain quasi-Poisson estimate of
#' codon_dwell().
#' }
#'
#' Quality: a fit is "ok" when it converged and max |beta| <= max_abs_beta,
#' else "fit" (kept, flagged); libraries with fewer than min_genes genes with
#' at least min_reads_gene CDS P-sites get status = the reason, quality
#' "failed" and NA betas.
#'
#' Cache: with cache_dir, the result of each library is stored in
#' \code{<cache_dir>/<library>.rds} with a key of the input file (path,
#' size, modification time), the design signature
#' (\code{\link{codon_dwell_design_signature}}), the model version and all
#' parameters that change the result (windows, genes, thresholds, end bias and
#' shifts, aa, ridge, heldout, pool), optionally a content hash of the file
#' (cache_hash). A library is refitted only when its key
#' changes (e.g. a re-P-shift rewrites the file). In-memory reads are not
#' cached. When design is NULL the design is cached in the same directory
#' (\code{\link{codon_dwell_design_cached}}).
#' @inheritParams codon_dwell
#' @param reads NULL (load from df), or P-sites of one library (path, GRanges,
#' GAlignments, data.frame / transcript table) or a named list of them.
#' @param windows character (presets of \code{\link{codon_dwell_windows}}) or a
#' named list of integer offset vectors, default c("EPA", "w10_5").
#' @param genes NULL (all design CDSs) or the pre-subset transcripts to fit:
#' character CDS names or a data.frame with a column tx_name, transcript, tx or
#' name.
#' @param mapper "unique" (default) or "all", the P-site files used with df.
#' @param min_genes integer, default 200. Minimum number of genes passing
#' min_reads_gene for a fit.
#' @param heldout logical, default TRUE. Also fit on even genes and report the
#' deviance explained on odd genes (rank among the used genes).
#' @param ridge numeric, default 1e-6, relative ridge penalty (see details).
#' @param max_abs_beta numeric, default 5. Fits with a larger max |beta| get
#' quality "fit".
#' @param aa "layer" (default), "fit" or "none", see details.
#' @param pool logical, default FALSE. Fit the summed counts of all libraries
#' once (library name "pooled").
#' @param cache_dir NULL (no cache) or a directory for the per-library results
#' (and the design when design is NULL).
#' @param cache_hash logical, default FALSE. Also key the cache on a content
#' hash (xxhash64) of each input file, for files rewritten with their old
#' modification time and size kept (costs one read of the file per call).
#' @param threads integer, default 1. OpenMP threads of the fit (run libraries
#' in parallel processes for throughput).
#' @return a data.table with one row per library, window, offset and codon:
#' library, window, offset, site, codon (NA for amino acid fits), aa, beta (log
#' relative dwell, sum-to-zero per offset), se (of the sum-to-zero beta), se_ref
#' (SE of the contrast to the first sense codon of the offset, the convention
#' of the atlas coef files; NA for that codon), and with aa = "layer" aa_beta,
#' n_codons and syn_dev. Attribute "summary": one row per library and window
#' with status, quality, n_genes, n_positions, cds_psites, psites_used,
#' iterations, converged, max_abs_beta, deviance_explained,
#' heldout_deviance_explained, heldout_converged, lambda, seconds, end_bias
#' columns, model_version, design_signature, cached and total_seconds.
#' Attribute "end_bias": the end bias coefficients (when end_bias is on).
#' Attribute "design": the design dimensions and signature.
#' @family codon
#' @export
#' @examples
#' df <- ORFik.template.experiment()
#' df <- df[df$libtype == "RFP", ][1:2, ]
#' # Tiny example genome: short trimming, low gene filters
#' res <- codon_dwell_model(df, windows = list(EPA = -2:0, w3_2 = -3:2),
#'                          trim_start = 5, trim_end = 5, min_cds_codons = 30,
#'                          min_reads_gene = 10, min_genes = 5, mapper = "all",
#'                          register_gate = "off")
#' attr(res, "summary")
#' res[window == "EPA" & site == "A"][order(-beta)][1:5]
#' \dontrun{
#' # Per library with a cache (refits only libraries whose P-site file changed)
#' res <- codon_dwell_model(df, cache_dir = "~/codon_dwell_cache")
#' }
codon_dwell_model <- function(df = NULL, reads = NULL, design = NULL, cds = NULL, faFile = NULL,
                              windows = c("EPA", "w10_5"), genes = NULL,
                              mapper = c("unique", "all"), type = "pshifted",
                              end_bias = FALSE, shifts = NULL, aa = c("layer", "fit", "none"),
                              pool = FALSE, min_reads_gene = 100, min_genes = 200L,
                              heldout = TRUE, ridge = 1e-6, max_abs_beta = 5,
                              trim_start = 20L, trim_end = 10L, min_cds_codons = 100L,
                              longestPerGene = TRUE, code = GENETIC_CODE,
                              cache_dir = NULL, cache_hash = FALSE, threads = 1L, verbose = TRUE,
                              register_gate = c("exclude", "warn", "off"),
                              register_flags = NULL) {
  mapper <- match.arg(mapper); aa <- match.arg(aa); register_gate <- match.arg(register_gate)
  stopifnot(min_reads_gene >= 1, min_genes >= 1, ridge >= 0, length(end_bias) == 1, !is.na(end_bias))
  end_bias <- if (is.logical(end_bias)) END_BIAS_NT * end_bias else as.integer(end_bias)
  if (end_bias < 0 || end_bias > 6) stop("end_bias must be TRUE/FALSE or 0..6 nucleotides per end")
  windows <- codon_dwell_norm_windows(windows)
  all_offsets <- sort(unique(unlist(windows, use.names = FALSE)))
  # ---- design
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
                                min_cds_codons = min_cds_codons, code = code, cache_dir = cache_dir,
                                verbose = verbose)
    } else codon_dwell_design(cds, faFile, offsets = all_offsets, trim_start = trim_start,
                              trim_end = trim_end, min_cds_codons = min_cds_codons, code = code)
  }
  codon_dwell_check_design(design)
  missing_off <- setdiff(all_offsets, design$offsets)
  if (length(missing_off)) stop("design lacks window offsets ", paste(missing_off, collapse = ", "),
                                " (build it with offsets covering all windows)")
  design <- codon_dwell_prepare(design, need_nt = end_bias > 0)
  sig <- codon_dwell_design_signature(design)
  # ---- gene subset (pre-subset transcript table)
  keep_mask <- rep(TRUE, length(design$cds))
  if (!is.null(genes)) {
    if (is.data.frame(genes)) {
      col <- intersect(c("tx_name", "transcript", "tx", "name"), colnames(genes))
      if (!length(col)) stop("genes table needs a column tx_name, transcript, tx or name")
      genes <- genes[[col[1]]]
    }
    genes <- unique(as.character(genes))
    keep_mask <- names(design$cds) %in% genes
    if (!any(keep_mask)) stop("none of the genes are CDSs of the design")
    if (verbose) message("Gene subset: ", sum(keep_mask), " of ", length(genes), " given CDSs are in the design")
  }
  # ---- libraries
  paths <- NULL
  if (is.null(reads)) {
    if (is.null(df)) stop("Give reads or df")
    libs <- bamVarName(df)
    paths <- filepath(df, type)
    if (mapper == "unique") {
      u <- !grepl("unique_mappers", paths)
      paths[u] <- file.path(dirname(dirname(paths[u])), "unique_mappers", basename(dirname(paths[u])),
                            basename(paths[u]))
    }
    reads <- setNames(as.list(paths), libs)
  } else if (is.character(reads)) {
    reads <- as.list(reads)
  } else if (!is.list(reads) || is.data.frame(reads) || is(reads, "GRangesList")) {
    reads <- if (is(reads, "GRangesList")) as.list(reads) else list(reads)
  }
  if (is.null(names(reads))) names(reads) <- if (all(vapply(reads, is.character, logical(1))))
    sub("_pshifted$", "", sub("\\.[^.]*$", "", basename(unlist(reads)))) else paste0("library", seq_along(reads))
  if (end_bias > 0 && is.null(shifts)) {
    if (is.null(df)) stop("end_bias needs shifts (P-site offsets per read length) or df")
    sh <- shifts_load(df)
    stem <- function(x) sub("_pshifted$", "", sub("\\.[^.]*$", "", basename(x)))
    hit <- match(stem(filepath(df, type)), stem(names(sh)))
    if (anyNA(hit)) stop("No shifting table (shifts_load(df)) for libraries: ",
                         paste(names(reads)[is.na(hit)], collapse = ", "))
    shifts <- setNames(sh[hit], names(reads))
  }
  if (register_gate != "off" && (!is.null(df) || !is.null(register_flags))) {
    runs <- names(reads)
    if (!is.null(df) && !is.null(df$Run) && !anyNA(df$Run) && all(nzchar(df$Run))) runs <- as.character(df$Run)
    keep <- codon_register_gate(names(reads), runs, df, register_flags, mapper, register_gate, verbose)
    reads <- reads[keep]
  }
  if (length(reads) == 0) stop("No libraries left to fit")
  # ---- cache keys
  params <- list(model_version = CODON_DWELL_MODEL_VERSION, design = sig, windows = windows,
                 genes = if (is.null(genes)) NULL else digest::digest(sort(genes), algo = "xxhash64"),
                 min_reads_gene = min_reads_gene, min_genes = min_genes, heldout = heldout,
                 ridge = ridge, max_abs_beta = max_abs_beta, end_bias = end_bias, aa = aa, pool = pool)
  key_for <- function(nm, x) {
    if (!all(vapply(x, is.character, logical(1)))) return(NULL)
    sh <- if (end_bias > 0) digest::digest(lapply(names(x), function(n) codon_dwell_shift_for(shifts, n, x[[n]])),
                                          algo = "xxhash64")
    c(params, list(library = nm, inputs = lapply(x, codon_dwell_file_key, hash = cache_hash), shifts = sh))
  }
  cache_file <- function(nm) file.path(cache_dir, paste0(gsub("[^A-Za-z0-9._-]", "_", nm), ".rds"))
  units <- if (pool) list(pooled = reads) else lapply(setNames(names(reads), names(reads)),
                                                      function(n) setNames(reads[n], n))
  if (verbose) message("-- Codon dwell model: ", length(design$cds), " CDSs, ", nrow(design$codes),
                       " positions, windows ", paste(names(windows), collapse = ", "), "; ",
                       length(reads), " libraries", if (pool) " (pooled)")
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
    r <- tryCatch(codon_dwell_model_one(x, design, nm, windows, keep_mask, min_reads_gene, min_genes,
                                        heldout, ridge, max_abs_beta, end_bias, shifts, aa, threads,
                                        verbose, sig, key),
                  error = function(e) e)
    if (inherits(r, "error")) {
      if (verbose) message("- ", nm, ": ", conditionMessage(r))
      return(list(coef = NULL, summary = data.table(library = nm, window = names(windows),
                                                    status = conditionMessage(r), quality = "failed",
                                                    model_version = CODON_DWELL_MODEL_VERSION,
                                                    design_signature = sig, cached = FALSE)))
    }
    if (!is.null(key)) codon_dwell_cache_write(cache_file(nm), r)
    if (verbose) message("- ", nm, ": ", r$summary$n_genes[1], " genes, ",
                         paste0(r$summary$window, " ", r$summary$quality, collapse = ", "), ", ",
                         r$summary$total_seconds[1], " s")
    r
  })
  coef <- rbindlist(lapply(res, `[[`, "coef"), fill = TRUE)
  attr(coef, "summary") <- rbindlist(lapply(res, `[[`, "summary"), fill = TRUE)
  eb <- rbindlist(lapply(res, `[[`, "end_bias"), fill = TRUE)
  if (nrow(eb)) attr(coef, "end_bias") <- eb
  attr(coef, "design") <- list(n_cds = length(design$cds), n_positions = nrow(design$codes),
                               offsets = design$offsets, trim_start = design$trim_start,
                               trim_end = design$trim_end, signature = sig)
  coef[]
}
