#' Repair annotation rows that makeTxDbFromGRanges would silently drop
#'
#' txdbmaker drops a whole transcript (only a message at build time) when its exons overlap, abut or
#' lie on two strands, or when its CDS rows cannot be placed in its exons. This happens for valid,
#' common annotation patterns, and the genes then vanish from every CDS product:
#' \itemize{
#'  \item CDS rows parented by the gene while exons hang on the gene's single mRNA (ENA/EMBL GFF3,
#'   e.g. Euplotes: 35\% of coding genes). Fix: re-parent the CDS rows to that mRNA.
#'  \item Programmed ribosomal frameshifts (-1 slippage: CDS segments that overlap; +1: CDS segments
#'   separated by 1-2 nt inside one exon), mostly IS-element transposases in bacteria and archaea and
#'   +1 frameshift genes of ciliates. Fix: overlapping or abutting CDS (and exon) segments are merged
#'   into one; for a 1-2 nt gap the exon is split so the skipped nucleotides become a mini-intron
#'   (the CDS keeps its reading frame in transcript coordinates).
#'  \item The same exon row written twice for one transcript (AUGUSTUS GFF3 that repeat 3'UTR exons).
#'   Fix: drop exact duplicate exon rows.
#'  \item Trans-spliced genes (organelle rps12, nad1/2/5: exons on two strands or sequences). Fix: one
#'   transcript per cis part, named <transcript>_ts<k>.
#' }
#' Annotations without such rows are returned unchanged (same object).
#' @param gr GRanges, imported GTF/GFF3 (columns type, and Parent/ID or transcript_id)
#' @param max_frameshift_gap integer, default 2. Largest gap (nt) between two CDS segments of one
#' transcript inside one exon that is read as a +1/+2 frameshift.
#' @return list: gr (repaired GRanges) and summary (named integer: transcripts changed per repair)
#' @keywords internal
#' @noRd
annotation_repair_ranges <- function(gr, max_frameshift_gap = 2L) {
  gr0 <- gr
  mc <- S4Vectors::mcols(gr)
  summary <- c(cds_reparented = 0L, duplicate_exons = 0L, trans_spliced = 0L,
               frameshift_merged = 0L, frameshift_split = 0L)
  if (!("type" %in% colnames(mc))) return(list(gr = gr, summary = summary))
  is_gff3 <- all(c("Parent", "ID") %in% colnames(mc)) && any(lengths(mc$Parent) > 0L)
  is_gtf <- !is_gff3 && "transcript_id" %in% colnames(mc)
  if (!is_gff3 && !is_gtf) return(list(gr = gr, summary = summary))
  type <- as.character(mc$type)
  is_ex <- type == "exon"
  is_cds <- type == "CDS"
  group_of <- function(mc) {
    if (is_gff3) {
      np <- lengths(mc$Parent)
      g <- rep(NA_character_, nrow(mc))
      g[np == 1L] <- as.character(unlist(mc$Parent[np == 1L], use.names = FALSE))
    } else {
      g <- as.character(mc$transcript_id)
      g[!is.na(g) & g == ""] <- NA_character_
    }
    g
  }
  g <- group_of(mc)
  changed <- FALSE
  # 1. GFF3: CDS on a gene whose single transcript child carries the exons (ENA/EMBL: the gene may also
  #    repeat the exons; those gene-level exon rows are dropped with the move)
  gene_exon_drop <- logical(length(gr))
  if (is_gff3) {
    tx_ids <- unique(g[is_ex & !is.na(g)])
    id <- as.character(mc$ID)
    child <- !is.na(id) & id %in% tx_ids & !is.na(g)
    cds_par <- is_cds & !is.na(g) & g %in% g[child]
    if (any(cds_par)) {
      kids <- data.table::data.table(gene = g[child], tx = id[child])
      kids <- kids[, .(tx = tx[1L], n = .N), by = gene][n == 1L]
      hit <- cds_par & g %in% kids$gene
      # only when every CDS row of the gene lies inside the span of that transcript's exons
      if (any(hit)) {
        sp <- data.table::data.table(tx = g[is_ex], s = BiocGenerics::start(gr)[is_ex],
                                     e = BiocGenerics::end(gr)[is_ex])[, .(s = min(s), e = max(e)), by = tx]
        hd <- data.table::data.table(i = which(hit), gene = g[hit], s = BiocGenerics::start(gr)[hit],
                                     e = BiocGenerics::end(gr)[hit])
        hd[, tx := kids$tx[match(gene, kids$gene)]]
        hd[, inside := s >= sp$s[match(tx, sp$tx)] & e <= sp$e[match(tx, sp$tx)]]
        bad_gene <- unique(hd[inside == FALSE | is.na(inside), gene])
        hit <- hit & !(g %in% bad_gene)
      }
      if (any(hit)) {
        new_par <- kids$tx[match(g[hit], kids$gene)]
        summary["cds_reparented"] <- length(unique(new_par))
        moved_genes <- unique(g[hit])
        gene_exon_drop <- is_ex & !is.na(g) & g %in% moved_genes
        mc$Parent[hit] <- IRanges::CharacterList(as.list(new_par))
        g[hit] <- new_par
        changed <- TRUE
      }
    }
  }
  # 2. exact duplicate exon rows of one transcript
  key <- paste(as.character(GenomicRanges::seqnames(gr)), BiocGenerics::start(gr),
               BiocGenerics::end(gr), as.character(BiocGenerics::strand(gr)), g)
  dup <- is_ex & !is.na(g) & duplicated(data.table::data.table(key, is_ex)) 
  keep <- !dup & !gene_exon_drop
  if (any(dup)) {
    summary["duplicate_exons"] <- length(unique(g[dup]))
    changed <- TRUE
  }
  S4Vectors::mcols(gr) <- mc
  gr <- gr[keep]; g <- g[keep]; type <- type[keep]
  mc <- S4Vectors::mcols(gr)
  is_ex <- type == "exon"; is_cds <- type == "CDS"
  # 2b. parts without a strand (".") of a transcript that also has stranded parts cannot be placed:
  #     drop those rows (txdbmaker dropped the whole transcript before)
  part_rows <- (is_ex | is_cds | type == "stop_codon") & !is.na(g)
  st <- as.character(BiocGenerics::strand(gr))
  unstr <- part_rows & st == "*"
  if (any(unstr)) {
    has_str <- unique(g[part_rows & st != "*"])
    rm_rows <- which(unstr & g %in% has_str)
    if (length(rm_rows)) {
      gr <- gr[-rm_rows]; g <- g[-rm_rows]; type <- type[-rm_rows]
      mc <- S4Vectors::mcols(gr); is_ex <- type == "exon"; is_cds <- type == "CDS"
      changed <- TRUE
    }
  }
  # 3. trans-splicing: one transcript per (sequence, strand) part
  part_rows <- (is_ex | is_cds | type == "stop_codon") & !is.na(g)
  dt <- data.table::data.table(i = which(part_rows), g = g[part_rows],
                               loc = paste(as.character(GenomicRanges::seqnames(gr))[part_rows],
                                           as.character(BiocGenerics::strand(gr))[part_rows]))
  dt[, nloc := data.table::uniqueN(loc), by = g]
  ts <- dt[nloc > 1L]
  if (nrow(ts) > 0L) {
    ts[, k := match(loc, unique(loc)), by = g]
    ts[, new := paste0(g, "_ts", k)]
    summary["trans_spliced"] <- data.table::uniqueN(ts$g)
    if (is_gff3) {
      id <- as.character(mc$ID)
      parts <- unique(ts[, .(g, new)])
      tx_row <- match(parts$g, id)
      add <- !is.na(tx_row)
      if (any(add)) {
        newtx <- gr[tx_row[add]]
        span <- range(GenomicRanges::split(gr[ts$i], ts$new))[parts$new[add]]
        span <- unlist(span, use.names = FALSE)
        newtx <- GenomicRanges::GRanges(GenomicRanges::seqnames(span), IRanges::ranges(span),
                                        BiocGenerics::strand(span), S4Vectors::mcols(newtx))
        S4Vectors::mcols(newtx)$ID <- parts$new[add]
        if ("Name" %in% colnames(S4Vectors::mcols(newtx)))
          S4Vectors::mcols(newtx)$Name <- parts$new[add]
        mc$Parent[ts$i] <- IRanges::CharacterList(as.list(ts$new))
        S4Vectors::mcols(gr) <- mc
        drop_tx <- tx_row[add]
        gr <- c(gr[-unique(drop_tx)], newtx)
        g <- c(g[-unique(drop_tx)], rep(NA_character_, length(newtx)))
        # rows of removed transcripts moved: recompute indices below from g
        g <- group_of(S4Vectors::mcols(gr))
      } else {
        mc$Parent[ts$i] <- IRanges::CharacterList(as.list(ts$new))
        S4Vectors::mcols(gr) <- mc
        g[ts$i] <- ts$new
      }
    } else {
      mc$transcript_id[ts$i] <- ts$new
      S4Vectors::mcols(gr) <- mc
      # the original transcript row (NCBI: strand "?") has no parts left: txdbmaker makes the parts from exons
      left <- setdiff(which(!is.na(g) & g %in% ts$g), ts$i)
      g[ts$i] <- ts$new
      if (length(left)) { gr <- gr[-left]; g <- g[-left] }
    }
    changed <- TRUE
    mc <- S4Vectors::mcols(gr); type <- as.character(mc$type)
    is_ex <- type == "exon"; is_cds <- type == "CDS"
  }
  # 4. frameshifts: merge overlapping CDS segments of one transcript (-1 slippage), and abutting ones
  #    that sit in one exon (or in a GTF transcript without exon rows); merge overlapping exons.
  #    Abutting exons are left alone (txdbmaker accepts them).
  exon_table <- function() {
    sel <- type == "exon" & !is.na(g)
    data.table::data.table(g = g[sel], s = BiocGenerics::start(gr)[sel], e = BiocGenerics::end(gr)[sel])
  }
  merge_runs <- function(sel, join_abutting) {
    d <- data.table::data.table(i = which(sel), g = g[sel], s = BiocGenerics::start(gr)[sel],
                                e = BiocGenerics::end(gr)[sel])
    if (nrow(d) == 0L) return(NULL)
    data.table::setorder(d, g, s, e)
    d[, pe := c(NA_integer_, cummax(e)[-.N]), by = g]
    d[, brk := is.na(pe) | s > pe + 1L]
    abut <- which(!d$brk & d$s == d$pe + 1L)
    if (length(abut)) d$brk[abut] <- !join_abutting(d[abut, .(g, pe, s)])
    d[, run := cumsum(brk), by = g]
    d[, nrun := .N, by = .(g, run)]
    d[nrun > 1L]
  }
  cds_abutting <- function(ab) {
    ex <- exon_table()
    ab[, id := .I]
    same_exon <- ex[ab, on = .(g, s <= pe, e >= s), nomatch = NULL, .(id = i.id)]
    (ab$id %in% same_exon$id) | (is_gtf & !(ab$g %in% ex$g))
  }
  drop <- integer()
  for (sel_type in c("CDS", "exon")) {
    sel <- type == sel_type & !is.na(g)
    m <- merge_runs(sel, if (sel_type == "CDS") cds_abutting else function(ab) rep(FALSE, nrow(ab)))
    if (!is.null(m) && nrow(m) > 0L) {
      if (sel_type == "CDS") summary["frameshift_merged"] <- data.table::uniqueN(m$g)
      agg <- m[, .(keep = i[1L], s = min(s), e = max(e), rm = list(i[-1L])), by = .(g, run)]
      BiocGenerics::start(gr)[agg$keep] <- 1L # avoid negative width while resizing
      BiocGenerics::end(gr)[agg$keep] <- agg$e
      BiocGenerics::start(gr)[agg$keep] <- agg$s
      drop <- c(drop, unlist(agg$rm))
      changed <- TRUE
    }
  }
  if (length(drop)) {
    gr <- gr[-drop]; g <- g[-drop]; type <- type[-drop]
  }
  # 5. +1/+2 frameshift: 1-2 nt between consecutive CDS segments inside one exon -> split the exon
  sel <- type == "CDS" & !is.na(g)
  d <- data.table::data.table(g = g[sel], s = BiocGenerics::start(gr)[sel], e = BiocGenerics::end(gr)[sel])
  data.table::setorder(d, g, s)
  d[, gs := e + 1L]
  d[, ge := c(s[-1L] - 1L, NA_integer_), by = g]
  gaps <- d[!is.na(ge) & (ge - gs + 1L) >= 1L & (ge - gs + 1L) <= max_frameshift_gap]
  if (nrow(gaps) > 0L) {
    ex <- data.table::data.table(i = which(type == "exon" & !is.na(g)))
    ex[, g := g[i]][, s := BiocGenerics::start(gr)[i]][, e := BiocGenerics::end(gr)[i]]
    hits <- ex[gaps, on = .(g, s <= gs, e >= ge), nomatch = NULL,
               .(i = x.i, xs = x.s, xe = x.e, gs = i.gs, ge = i.ge, g = x.g)]
    # CDS-only transcripts (no exon rows): txdbmaker makes one exon over the whole transcript, which
    # then holds two CDS ("only the first CDS was kept") -> give them explicit exons:
    # CDS + stop codon rows, abutting parts joined, the 1-2 nt gap left out
    # (GTF only: for GFF3 CDS-only parents txdbmaker already makes one exon per CDS row)
    no_ex <- if (is_gtf) setdiff(unique(gaps$g), ex$g) else character()
    if (length(no_ex) > 0L) {
      sel <- (type %in% c("CDS", "stop_codon")) & !is.na(g) & g %in% no_ex
      parts <- GenomicRanges::reduce(GenomicRanges::split(gr[sel], g[sel]), min.gapwidth = 1L)
      first <- which(sel & type == "CDS")
      first <- first[match(names(parts), g[first])]
      newex <- unlist(parts, use.names = FALSE)
      tmpl <- gr[rep(first, lengths(parts))]
      newex <- GenomicRanges::GRanges(GenomicRanges::seqnames(newex), IRanges::ranges(newex),
                                      BiocGenerics::strand(newex), S4Vectors::mcols(tmpl))
      ty <- S4Vectors::mcols(gr)$type
      S4Vectors::mcols(newex)$type <- if (is.factor(ty)) factor(rep("exon", length(newex)), levels = union(levels(ty), "exon")) else "exon"
      if ("phase" %in% colnames(S4Vectors::mcols(newex))) S4Vectors::mcols(newex)$phase <- NA_integer_
      if ("ID" %in% colnames(S4Vectors::mcols(newex)))
        S4Vectors::mcols(newex)$ID <- paste0(rep(names(parts), lengths(parts)), "_exon", sequence(lengths(parts)))
      summary["frameshift_split"] <- length(no_ex)
      gr <- c(gr, newex)
      changed <- TRUE
    }
    if (nrow(hits) > 0L) {
      summary["frameshift_split"] <- summary["frameshift_split"] + data.table::uniqueN(hits$g)
      data.table::setorder(hits, i, gs)
      pieces <- hits[, {
        st <- c(xs[1L], ge + 1L); en <- c(gs - 1L, xe[1L])
        .(s = st, e = en)
      }, by = i]
      pieces <- pieces[e >= s]
      newex <- gr[pieces$i]
      BiocGenerics::start(newex) <- 1L
      BiocGenerics::end(newex) <- pieces$e
      BiocGenerics::start(newex) <- pieces$s
      if ("ID" %in% colnames(S4Vectors::mcols(newex))) {
        nid <- as.character(S4Vectors::mcols(newex)$ID)
        has <- !is.na(nid)
        nid[has] <- paste0(nid[has], "_fs", data.table::rowid(pieces$i)[has])
        S4Vectors::mcols(newex)$ID <- nid
      }
      gr <- c(gr[-unique(hits$i)], newex)
      changed <- TRUE
    }
  }
  if (!changed) gr <- gr0
  list(gr = gr, summary = summary)
}

#' makeTxDbFromGFF with annotation_repair_ranges() between import and TxDb creation
#'
#' Same import and metadata as txdbmaker::makeTxDbFromGFF; falls back to it when the txdbmaker
#' internals are unavailable or repair = FALSE.
#' @return list: txdb (TxDb) and gr (the imported, repaired GRanges; NULL on the fallback path)
#' @keywords internal
#' @noRd
makeTxDbFromGFF_repaired <- function(path, organism = NA, chrominfo = NULL, repair = TRUE) {
  fallback <- function() list(txdb = makeTxDbFromGFF_compat(path, organism = organism, chrominfo = chrominfo),
                              gr = NULL)
  if (!isTRUE(repair) || !requireNamespace("txdbmaker", quietly = TRUE)) return(fallback())
  ns <- asNamespace("txdbmaker")
  needed <- c(".detect_file_format", "GFF3_COLNAMES", "GTF_COLNAMES", "GFF_FEATURE_TYPES",
              ".tidy_seqinfo", ".prepareGFFMetadata")
  if (!all(vapply(needed, exists, logical(1), envir = ns, inherits = FALSE))) return(fallback())
  format <- get(".detect_file_format", envir = ns)(path)
  if (!(format %in% c("gff3", "gff", "gtf"))) return(fallback())
  colnames <- switch(format, gff3 = get("GFF3_COLNAMES", envir = ns), gtf = get("GTF_COLNAMES", envir = ns),
                     union(get("GFF3_COLNAMES", envir = ns), get("GTF_COLNAMES", envir = ns)))
  message("Import genomic features from the file as a GRanges object ... ", appendLF = FALSE)
  gr <- rtracklayer::import(path, format = format, colnames = colnames,
                            feature.type = get("GFF_FEATURE_TYPES", envir = ns))
  gr <- get(".tidy_seqinfo", envir = ns)(gr, NULL, chrominfo)
  message("OK")
  rep <- annotation_repair_ranges(gr)
  if (any(rep$summary > 0L)) {
    message("- Annotation repair (transcripts txdbmaker would drop): ",
            paste(names(rep$summary), rep$summary, sep = " = ", collapse = ", "))
  }
  metadata <- get(".prepareGFFMetadata", envir = ns)(path, NA, organism, NA, NA, NULL)
  message("Make the TxDb object ... ", appendLF = FALSE)
  txdb <- txdbmaker::makeTxDbFromGRanges(rep$gr, metadata = metadata)
  message("OK")
  list(txdb = txdb, gr = rep$gr, summary = rep$summary)
}
