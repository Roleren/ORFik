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
#'   +1 frameshift genes of ciliates. Fix: both become a 1-2 nt mini-intron between the segments. For
#'   +1 the skipped nucleotides are the mini-intron. For -1 no single range can hold both frames, so
#'   each segment is trimmed to whole codons of its own frame (phase column) until they no longer
#'   overlap: 1-2 codons at the slippage site are left out, every other codon is counted once and the
#'   gene stays one transcript with its own name. Segments in the same frame are merged.
#'  \item The same exon row written twice for one transcript (AUGUSTUS GFF3 that repeat 3'UTR exons).
#'   Fix: drop exact duplicate exon rows.
#'  \item Trans-spliced genes (organelle rps12, nad1/2/5: exons on two strands or sequences). Fix: one
#'   transcript per cis part, named <transcript>_ts<k> in transcript order. Exons on one strand that
#'   are not consecutive in the transcript (nad5: exons 1-2 and 4-5) are separate parts. The CDS of a
#'   part is trimmed to whole codons of the gene's reading frame (phase column).
#' }
#' Annotations without such rows are returned unchanged (same object).
#' @param gr GRanges, imported GTF/GFF3 (columns type, and Parent/ID or transcript_id)
#' @param max_frameshift_gap integer, default 2. Largest gap (nt) between two CDS segments of one
#' transcript inside one exon that is read as a +1/+2 frameshift.
#' @return list: gr (repaired GRanges) and summary (named integer: transcripts changed per repair;
#' frame_trimmed counts transcripts whose CDS was trimmed to whole codons)
#' @keywords internal
#' @noRd
annotation_repair_ranges <- function(gr, max_frameshift_gap = 2L) {
  gr0 <- gr
  mc <- S4Vectors::mcols(gr)
  summary <- c(cds_reparented = 0L, duplicate_exons = 0L, trans_spliced = 0L,
               frameshift_merged = 0L, frameshift_split = 0L, frame_trimmed = 0L)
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
  # 3. trans-splicing: one transcript per run of exons that is collinear with the genome. Parts without
  #    a strand (".") cannot be placed: dropped (txdbmaker dropped the whole transcript before)
  part_rows <- (is_ex | is_cds | type == "stop_codon") & !is.na(g)
  dt <- data.table::data.table(i = which(part_rows), g = g[part_rows],
                               loc = paste(as.character(GenomicRanges::seqnames(gr))[part_rows],
                                           as.character(BiocGenerics::strand(gr))[part_rows]))
  dt[, nloc := data.table::uniqueN(loc), by = g]
  ts <- dt[nloc > 1L]
  frame_tx <- character() # transcripts whose CDS must be trimmed to whole codons (step 4)
  if (nrow(ts) > 0L) {
    ts[, str := as.character(BiocGenerics::strand(gr))[i]]
    ts[, s := BiocGenerics::start(gr)[i]][, e := BiocGenerics::end(gr)[i]][, ty := type[i]]
    if (!("phase" %in% colnames(mc))) mc$phase <- NA_integer_
    cds_i <- ts[ty == "CDS"]
    cds_i[, p := cds_fill_phase(e - s + 1L, as.integer(mc$phase[i])), by = g]
    mc$phase[cds_i$i] <- cds_i$p
    S4Vectors::mcols(gr) <- mc
    ts[, k := trans_splice_parts(ty, loc, str, s, e), by = g]
    unplaced <- ts[str == "*", i]
    ts <- ts[str != "*"]
    ts[, nk := data.table::uniqueN(k), by = g]
    ts[, k := match(k, sort(unique(k))), by = g]
    # a single placed part keeps the transcript name
    ts[, new := ifelse(nk > 1L, paste0(g, "_ts", k), g)]
    frame_tx <- unique(ts$new)
    if (length(unplaced)) {
      shift_i <- cumsum(!(seq_along(gr) %in% unplaced))
      gr <- gr[-unplaced]; g <- g[-unplaced]; type <- type[-unplaced]
      ts[, i := shift_i[i]]
      mc <- S4Vectors::mcols(gr)
      changed <- TRUE
    }
    ts <- ts[nk > 1L]
    is_ex <- type == "exon"; is_cds <- type == "CDS"
  }
  if (nrow(ts) > 0L) {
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
        # parts parented by the gene itself: keep the gene row, the parts become its transcripts
        of_gene <- type[tx_row[add]] %in% c("gene", "pseudogene")
        if (any(of_gene)) {
          ty <- S4Vectors::mcols(gr)$type
          if (is.factor(ty)) {
            lev <- union(levels(ty), "mRNA")
            S4Vectors::mcols(gr)$type <- factor(as.character(ty), levels = lev)
            S4Vectors::mcols(newtx)$type <- factor(as.character(S4Vectors::mcols(newtx)$type), levels = lev)
          }
          S4Vectors::mcols(newtx)$type[of_gene] <- "mRNA"
          S4Vectors::mcols(newtx)$Parent[of_gene] <- IRanges::CharacterList(as.list(parts$g[add][of_gene]))
        }
        drop_tx <- unique(tx_row[add][!of_gene])
        gr <- c(if (length(drop_tx)) gr[-drop_tx] else gr, newtx)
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
  # 4. frameshifts and reading frame. Transcripts with overlapping CDS segments (-1 slippage) and
  #    trans-spliced parts: cds_in_frame() gives CDS rows in one reading frame. Then merge abutting CDS
  #    that sit in one exon (or in a GTF transcript without exon rows), and overlapping exons (a -1
  #    junction is cut out of the merged exon again in step 5).
  #    Abutting exons are left alone (txdbmaker accepts them).
  sel <- type == "CDS" & !is.na(g)
  d <- data.table::data.table(i = which(sel), g = g[sel], s = BiocGenerics::start(gr)[sel],
                              e = BiocGenerics::end(gr)[sel])
  data.table::setorder(d, g, s, e)
  d[, pe := c(NA_integer_, cummax(e)[-.N]), by = g]
  overlap_tx <- unique(d[!is.na(pe) & s <= pe, g])
  frame_tx <- union(frame_tx, overlap_tx)
  edges <- NULL
  d <- d[g %in% frame_tx]
  if (nrow(d) > 0L) {
    if (!("phase" %in% colnames(mc))) {
      mc$phase <- NA_integer_
      S4Vectors::mcols(gr) <- mc
    }
    d[, minus := as.character(BiocGenerics::strand(gr))[i] == "-"]
    d[, p := as.integer(mc$phase[i])]
    d[, a := ifelse(minus, -e, s)][, b := ifelse(minus, -s, e)]   # transcript direction
    data.table::setorder(d, g, a, b)
    fixed <- d[, cds_in_frame(i, a, b, p), by = g]
    fixed[, minus := d$minus[match(i, d$i)]]
    fixed[, s := ifelse(minus, -b, a)][, e := ifelse(minus, -a, b)]
    old <- d[match(fixed$i, i)]
    edited <- fixed[s != old$s | e != old$e]
    gone <- setdiff(d$i, fixed$i)
    if (nrow(edited) > 0L || length(gone) > 0L) {
      touched <- unique(c(edited$g, d[i %in% gone, g]))
      summary["frame_trimmed"] <- data.table::uniqueN(touched)
      # exon ends at a frame break across an intron follow the CDS, so the CDS stays contiguous in the transcript
      edges <- fixed[(cut5) | (cut3)]
      IRanges::ranges(gr)[edited$i] <- IRanges::IRanges(edited$s, edited$e)
      S4Vectors::mcols(gr)$phase[edited$i] <- edited$p
      # a stop codon row that no longer continues the CDS cannot be placed
      end_cut <- fixed[, .(cut = end_trim[.N] > 0L), by = g][cut == TRUE, g]
      gone <- c(gone, which(type == "stop_codon" & g %in% end_cut))
      if (length(gone)) { gr <- gr[-gone]; g <- g[-gone]; type <- type[-gone] }
      mc <- S4Vectors::mcols(gr)
      changed <- TRUE
    }
  }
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
  if (!is.null(edges) && nrow(edges) > 0L) {
    ex_i <- which(type == "exon" & g %in% edges$g)
    lo <- edges[, .(g, old = ifelse(minus, -old_b, old_a), new = s, do = ifelse(minus, cut3, cut5))][do == TRUE]
    hi <- edges[, .(g, old = ifelse(minus, -old_a, old_b), new = e, do = ifelse(minus, cut5, cut3))][do == TRUE]
    m <- lo$new[match(paste(g[ex_i], BiocGenerics::start(gr)[ex_i]), paste(lo$g, lo$old))]
    BiocGenerics::start(gr)[ex_i[!is.na(m)]] <- m[!is.na(m)]
    m <- hi$new[match(paste(g[ex_i], BiocGenerics::end(gr)[ex_i]), paste(hi$g, hi$old))]
    BiocGenerics::end(gr)[ex_i[!is.na(m)]] <- m[!is.na(m)]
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
      # txdbmaker names a CDS-only transcript after its gene; exon rows would switch it to the
      # transcript_id ("unassigned_transcript_12"): keep the gene name when it is unambiguous
      gid <- as.character(S4Vectors::mcols(gr)$gene_id)
      used <- unique(g)
      with_row <- unique(g[type %in% c("transcript", "mRNA")])
      no_ex_gene <- setdiff(no_ex, with_row)
      tx_gene <- unique(data.table::data.table(g, gid)[!is.na(g) & !is.na(gid)])
      tx_gene <- tx_gene[gid %in% gid[g %in% no_ex_gene]]
      tx_gene[, n_tx := .N, by = gid][, n_gene := .N, by = g]
      tx_gene <- tx_gene[g %in% no_ex_gene & n_tx == 1L & n_gene == 1L & !(gid %in% used)]
      if (nrow(tx_gene) > 0L) {
        rows <- which(g %in% tx_gene$g)
        g[rows] <- tx_gene$gid[match(g[rows], tx_gene$g)]
        S4Vectors::mcols(gr)$transcript_id[rows] <- g[rows]
        no_ex <- c(setdiff(no_ex, tx_gene$g), tx_gene$gid)
      }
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

#' Phase of CDS segments in transcript order; missing values follow from the lengths before them
#' @noRd
cds_fill_phase <- function(width, phase) {
  for (j in which(is.na(phase)))
    phase[j] <- if (j == 1L) 0L else as.integer((phase[j - 1L] - width[j - 1L]) %% 3L)
  phase
}

#' Part number of each exon/CDS/stop_codon row of one trans-spliced transcript
#'
#' Rows are in file order, which is transcript order in RefSeq/Ensembl files. A new part starts when the
#' sequence or strand changes or when the next exon lies upstream of the previous one. In a file sorted by
#' coordinate the order says nothing: one part per sequence and strand.
#' @noRd
trans_splice_parts <- function(type, loc, strand, start, end) {
  base <- which(type == if (any(type == "exon")) "exon" else "CDS")
  if (length(base) == 0L) return(match(loc, unique(loc)))
  a <- ifelse(strand == "-", -end, start)
  prev <- base[-length(base)]; nxt <- base[-1L]
  same <- loc[prev] == loc[nxt]
  minus <- same & strand[nxt] == "-"
  by_coordinate <- any(minus) && all(start[nxt][minus] > start[prev][minus])
  k <- integer(length(type))
  k[base] <- if (by_coordinate) match(loc[base], unique(loc[base])) else
    cumsum(c(TRUE, !same | a[nxt] < a[prev]))
  for (j in setdiff(seq_along(type), base)) { # CDS and stop codon rows follow their exon
    near <- base[loc[base] == loc[j]]
    if (length(near) == 0L) {
      k[j] <- max(k) + 1L
    } else {
      dist <- pmax(start[near] - end[j], start[j] - end[near], 0L)
      k[j] <- k[near[which.min(dist)]]
    }
  }
  k
}

#' CDS segments of one transcript, trimmed so that all of them are in one reading frame
#'
#' @param i row id, @param a,b start and end in transcript direction (negated coordinates on the minus strand),
#' sorted by a, @param p phase (GFF definition: bases to skip to the first complete codon)
#' @return list (i, a, b, p, end_trim: bases cut from the end of the last segment, cut5/cut3: end moved at a frame break across
#' an intron, old_a, old_b). The total length is a multiple of 3, segments do not overlap.
#' @noRd
cds_in_frame <- function(i, a, b, p) {
  p <- cds_fill_phase(b - a + 1L, p)
  n <- length(i)
  keep <- 1L
  for (j in seq_len(n)[-1L]) { # overlapping segments
    c0 <- keep[length(keep)]
    if (a[j] > b[c0]) { keep <- c(keep, j); next }
    if ((a[j] + p[j] - a[c0] - p[c0]) %% 3L == 0L) { # same frame: union
      b[c0] <- max(b[c0], b[j])
    } else if (a[j] == a[c0] || b[j] <= b[c0]) {     # nested (not a slippage site): longest one
      if (b[j] > b[c0]) keep[length(keep)] <- j
    } else {                                         # slippage: both to whole codons, no overlap
      a[j] <- a[j] + p[j]; p[j] <- 0L
      b[c0] <- a[j] - 1L - (a[j] - a[c0] - p[c0]) %% 3L
      keep <- c(keep, j)
    }
  }
  i <- i[keep]; a <- a[keep]; b <- b[keep]; p <- p[keep]
  old_a <- a; old_b <- b
  n <- length(i)
  while (n > 1L && b[1L] - a[1L] + 1L <= p[1L]) { # first segment holds no complete codon
    i <- i[-1L]; a <- a[-1L]; b <- b[-1L]; p <- p[-1L]; old_a <- old_a[-1L]; old_b <- old_b[-1L]
    n <- n - 1L
  }
  cut5 <- cut3 <- logical(n)
  trim_end <- function(j, r) { # may use up a short segment and continue in the one before
    while (r > 0L && j >= 1L) {
      r0 <- min(r, max(b[j] - a[j] + 1L, 0L))
      b[j] <<- b[j] - r0
      r <- r - r0
      j <- j - 1L
    }
  }
  a[1L] <- a[1L] + p[1L]; p[1L] <- 0L
  len <- b[1L] - a[1L] + 1L
  for (j in seq_len(n)[-1L]) {
    if ((len + p[j]) %% 3L != 0L) { # frame break: whole codons on both sides
      r <- len %% 3L
      trim_end(j - 1L, r)
      len <- len - r
      a[j] <- a[j] + p[j]
      cut3[j - 1L] <- r > 0L; cut5[j] <- p[j] > 0L
      p[j] <- 0L
    }
    len <- len + b[j] - a[j] + 1L
  }
  end_trim <- len %% 3L
  trim_end(n, end_trim)
  ok <- b >= a
  list(i = i[ok], a = a[ok], b = b[ok], p = p[ok], end_trim = rep(as.integer(end_trim), sum(ok)),
       cut5 = cut5[ok], cut3 = cut3[ok], old_a = old_a[ok], old_b = old_b[ok])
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
