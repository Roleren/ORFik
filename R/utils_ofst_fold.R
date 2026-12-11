# Fold rescue (filter_method = "fold") for over-cap OFST merges.
# Rows sharing a strand-aware 5' end (seqnames, strand, 5' coordinate) form one
# fold key. The highest scoring row of each key is its "top" row. Rare rows
# (lowest score first) are folded into the top row of their key: their score
# (and per-library scores) is added to it, so no read is lost and the 5' end of
# every read is unchanged, only the CIGAR (and on the minus strand the leftmost
# start) becomes that of the dominant row. Only when folding every non-top row
# still exceeds the target are whole (folded) rows removed, lowest score first.
# Soft-clip removal (remove_softclips = TRUE) runs earlier, when inputs are read.

.ofst_filter_methods <- c("position", "fold")

.ofst_check_filter_method <- function(filter_method) {
  if (!is.character(filter_method) || length(filter_method) != 1L || is.na(filter_method) ||
      !(filter_method %in% .ofst_filter_methods))
    .ofst_abort("filter_method must be one of: ", paste(.ofst_filter_methods, collapse = ", "), ".")
  invisible(filter_method)
}

# Strand-aware 5' coordinate of each row: start on '+' / '*' strand, alignment
# end on '-' strand (from an 'end' column, else start + reference width of the
# CIGAR - 1; splice gaps count, soft clips do not). Tables without strand use
# start; minus-strand rows without cigar/end (site tables) use start.
.ofst_five_prime <- function(dt) {
  five <- dt$start
  if (!("strand" %in% names(dt))) return(five)
  strand <- dt$strand
  minus <- if (is.factor(strand)) which(as.integer(strand) %in% which(levels(strand) == "-")) else
    which(strand == "-")
  if (!length(minus)) return(five)
  if ("end" %in% names(dt)) {
    five[minus] <- dt$end[minus]
  } else if ("cigar" %in% names(dt)) {
    cigar <- dt$cigar[minus]
    if (is.factor(cigar)) {   # widths of the levels only (pools: millions of rows per level)
      used <- which(tabulate(as.integer(cigar), nbins = nlevels(cigar)) > 0L)
      width <- integer(nlevels(cigar))
      width[used] <- as.integer(cigarWidthAlongReferenceSpace_compat(levels(cigar)[used]))
      five[minus] <- five[minus] + width[as.integer(cigar)] - 1L
    } else {
      values <- unique(cigar)
      width <- cigarWidthAlongReferenceSpace_compat(values)
      five[minus] <- five[minus] + as.integer(width[match(cigar, values)]) - 1L
    }
  }
  five
}

# Hash of (chromosome name, coordinate) in [0, 2^32): chromosome names are digested once per level
# (independent of factor coding), then a C++ splitmix64 finalizer per row (ofst_hash.cpp). Used for the fold
# (five_prime) partition; ~100x faster than the per-row string digest of .ofst_position_id + .ofst_hash.
.ofst_site_hash <- function(seqnames, site, depth = NULL, bins = NULL) {
  if (is.factor(seqnames)) { names <- levels(seqnames); code <- as.integer(seqnames) } else {
    seqnames <- as.character(seqnames); names <- unique(seqnames); code <- match(seqnames, names) }
  if (!length(code)) return(if (is.null(depth)) numeric() else integer())
  chr <- .ofst_hash(enc2utf8(names), 0L, "partition-chr:")
  if (!is.null(depth)) return(ofst_site_bucket_cpp(code, chr, as.integer(site), as.integer(depth), as.double(bins)))
  ofst_site_hash_cpp(code, chr, as.integer(site))
}

# Pooled rows of one leaf, ordered by fold key with the top row first.
# Columns: keys, score, .top (top row of its key), .gscore (key total score).
.ofst_fold_rows <- function(dt, keys, source_col) {
  # no copy: callers pass a leaf table they do not reuse (columns are added and rows reordered by reference)
  pooled <- if (length(source_col)) .ofst_reduce_scores(dt, keys) else dt
  if (!is.double(pooled$score)) data.table::set(pooled, j = "score", value = as.double(pooled$score))
  if (!nrow(pooled)) {
    pooled[, `:=`(.top = logical(), .gscore = numeric())]
    return(pooled)
  }
  # Group contiguity: order by (seqnames, strand, 5' end) codes; within a key, the top row is the highest
  # score, ties by the other key columns in C-locale order (factor tie columns as character), so the
  # choice is independent of factor levels, input order and partitioning.
  data.table::set(pooled, j = ".five", value = .ofst_five_prime(pooled))
  group_cols <- c("seqnames", if ("strand" %in% names(pooled)) "strand", ".five")
  tie_cols <- setdiff(keys, c("seqnames", "strand"))
  tie_names <- tie_cols
  for (i in seq_along(tie_cols)) {
    x <- pooled[[tie_cols[i]]]
    if (is.factor(x) && identical(levels(x), sort(levels(x), method = "radix"))) {
      tie_names[i] <- paste0(".tie", i)   # C-locale sorted levels: codes order like the strings
      data.table::set(pooled, j = tie_names[i], value = as.integer(x))
    } else if (!is.numeric(x) && !is.character(x)) {
      tie_names[i] <- paste0(".tie", i)
      data.table::set(pooled, j = tie_names[i], value = as.character(x))
    }
  }
  data.table::setorderv(pooled, c(group_cols, "score", tie_names),
                        order = c(rep(1L, length(group_cols)), -1L, rep(1L, length(tie_names))))
  n <- nrow(pooled)
  top <- rep(FALSE, n); top[1L] <- TRUE
  if (n > 1L) for (col in group_cols) {
    x <- pooled[[col]]
    if (is.factor(x)) x <- as.integer(x)   # factor != compares strings
    top[-1L] <- top[-1L] | (x[-1L] != x[-n])
  }
  data.table::set(pooled, j = ".top", value = top)
  group <- cumsum(top)
  sums <- data.table::data.table(g = group, s = pooled$score)[, .(s = sum(s)), by = g]$s   # groups in order
  data.table::set(pooled, j = ".gscore", value = sums[group])
  for (col in unique(c(".five", setdiff(tie_names, tie_cols)))) data.table::set(pooled, j = col, value = NULL)
  pooled
}

.ofst_fold_finish_partition <- function(dt, keys, source_col, scratch, data_path = NULL) {
  rows <- .ofst_fold_rows(dt, keys, source_col)
  if (any(!is.finite(rows$.gscore)))
    .ofst_abort("pooled fold-key scores overflowed; finite non-negative scores are required for filtering.")
  hist_fold <- rows[.top == FALSE, .(weight = as.double(.N)), by = .(value = score)]
  hist_group <- rows[.top == TRUE, .(weight = as.double(.N)), by = .(value = .gscore)]
  list(data = if (is.null(data_path)) .ofst_spill(dt, scratch, "data-") else data_path,
       rows_path = .ofst_spill(rows, scratch, "fold-rows-"),
       histogram = .ofst_spill(hist_fold, scratch, "fold-scores-"),
       group_histogram = .ofst_spill(hist_group, scratch, "fold-groups-"),
       rows = as.double(nrow(rows)), keys_n = as.double(sum(rows$.top)),
       positions_n = as.double(sum(rows$.top)), score = sum(rows$score))
}

.ofst_row_id <- function(rows, keys) {
  do.call(paste, c(lapply(keys, function(k) as.character(rows[[k]])), sep = "\r"))
}

.ofst_row_priority <- function(id, seed) {
  .ofst_hash(id, seed, "row-a:") * 2^21 + .ofst_hash(id, seed, "row-b:") %% 2^21
}

# Rows of one leaf eligible for a selection: non-top rows (fold, value = row score)
# or top rows (fallback removal, value = key total score after folding all).
.ofst_fold_candidates <- function(rows, stage) {
  if (stage == "fold") list(index = which(!rows$.top), value = rows$score[!rows$.top]) else
    list(index = which(rows$.top), value = rows$.gscore[rows$.top])
}

# Exactly `needed` rows, lowest value first; equal values ordered by a seeded
# 53-bit hash of the full row key, collisions by the row key string.
.ofst_fold_select <- function(leaves, histogram_field, stage, needed, keys, seed, max_score, scratch, chunk_rows) {
  histograms <- vapply(leaves, `[[`, "", histogram_field)
  cut <- .ofst_weighted_cutoff(histograms, needed, max_score)
  missing <- needed - cut$below
  ties <- priorities <- character()
  for (leaf in leaves) {
    rows <- .ofst_read_part(leaf$rows_path)
    cand <- .ofst_fold_candidates(rows, stage)
    tied <- cand$index[cand$value == cut$value]
    if (!length(tied)) next
    p <- data.table::data.table(id = .ofst_row_id(rows[tied], keys))
    p[, priority := .ofst_row_priority(id, seed)]
    ties <- c(ties, .ofst_spill(p, scratch, "fold-ties-"))
    priorities <- c(priorities, .ofst_spill(p[, .(weight = as.double(.N)), by = .(value = priority)],
                                            scratch, "fold-priorities-"))
  }
  priority_cut <- .ofst_priority_cutoff(priorities, missing, scratch, chunk_rows)
  boundary <- character()
  for (path in ties) {
    p <- .ofst_read_part(path)
    boundary <- c(boundary, p$id[p$priority == priority_cut$value])
    unlink(path)
  }
  boundary <- sort(boundary, method = "radix")
  last <- missing - priority_cut$below
  if (last < 1 || last > length(boundary)) .ofst_abort("internal fold selection did not cover the required row reduction.")
  list(stage = stage, value = cut$value, priority = priority_cut$value,
       boundary_ids = boundary[seq_len(last)], seed = seed, count = needed)
}

.ofst_fold_mask <- function(rows, keys, selection) {
  mask <- logical(nrow(rows))
  if (is.null(selection)) return(mask)
  cand <- .ofst_fold_candidates(rows, selection$stage)
  if (identical(selection$value, Inf)) { mask[cand$index] <- TRUE; return(mask) }   # fold everything
  mask[cand$index[cand$value < selection$value]] <- TRUE
  tied <- cand$index[cand$value == selection$value]
  if (length(tied)) {
    id <- .ofst_row_id(rows[tied], keys)
    priority <- .ofst_row_priority(id, selection$seed)
    selected <- priority < selection$priority
    boundary <- priority == selection$priority
    if (any(boundary)) selected[boundary] <- id[boundary] %in% selection$boundary_ids
    mask[tied[selected]] <- TRUE
  }
  mask
}

.ofst_merge_fold_at <- function(file_paths, lib_names, row_counts, keys,
                                keep_all_scores, controls, scratch) {
  message("OFST rescue (fold): ", .ofst_number(sum(row_counts)), " input rows may exceed the final target of ",
          .ofst_number(controls$filter_target_rows), ". Checking the distinct merged rows before folding anything.")
  requested_chunk_rows <- controls$filter_chunk_rows
  if (isTRUE(controls$filter_auto_memory))
    controls$filter_chunk_rows <- .ofst_batch_budget(file_paths, row_counts, requested_chunk_rows)
  message("OFST rescue (fold): scratch directory ", scratch, "; block budget ", .ofst_number(controls$filter_chunk_rows), " rows.")
  source_col <- ".ofst_source"
  while (source_col %in% c(keys, lib_names, "score")) source_col <- paste0("_", source_col)
  if (!keep_all_scores) source_col <- NULL
  staged <- .ofst_stage_inputs(file_paths, row_counts, keys, source_col, controls$filter_chunk_rows, scratch,
                                remove_softclips = isTRUE(controls$remove_softclips), method = "fold")
  leaves <- staged$leaves
  before <- sum(vapply(leaves, `[[`, 0, "rows"))
  keys_before <- sum(vapply(leaves, `[[`, 0, "keys_n"))
  score_before <- sum(vapply(leaves, `[[`, 0, "score"))
  if (!is.finite(score_before)) .ofst_abort("the aggregate input score overflowed numeric precision.")
  target <- controls$filter_target_rows
  message("OFST rescue (fold): distinct merged rows = ", .ofst_number(before), "; 5' end keys (seqnames, strand, 5' end) = ",
          .ofst_number(keys_before), ".")
  fold_sel <- remove_sel <- NULL
  if (before > target) {
    if (!controls$allow_filtering)
      .ofst_abort(.ofst_number(before), " distinct merged rows exceed filter_target_rows=",
                  .ofst_number(target), ", but allow_filtering=FALSE. Enable filtering or retain partitioned output.")
    foldable <- before - keys_before
    if (before - target <= foldable) {
      fold_sel <- .ofst_fold_select(leaves, "histogram", "fold", before - target, keys,
                                    controls$filter_seed, Inf, scratch, controls$filter_chunk_rows)
      message("OFST filtering (fold): folding ", .ofst_number(before - target), " rows into the top row of their 5' end key; cutoff row score ",
              fold_sel$value, ".")
    } else {
      fold_sel <- list(stage = "fold", value = Inf, count = foldable)
      remove_sel <- .ofst_fold_select(leaves, "group_histogram", "remove", keys_before - target, keys,
                                      controls$filter_seed, controls$max_filter_score, scratch, controls$filter_chunk_rows)
      message("OFST filtering (fold): 5' end keys exceed the target; folding all ", .ofst_number(foldable),
              " non-top rows, then removing ", .ofst_number(keys_before - target),
              " folded rows (lowest score first, cutoff ", remove_sel$value, ").")
    }
  } else message("OFST rescue (fold): duplicates collapsed below the target; no folding is needed.")
  if (!is.null(fold_sel) && !keep_all_scores && isTRUE(controls$filter_input_summary))
    message("OFST removal summary (fold): per-input counts are not computed for pooled fold output; they are NA.")
  outputs <- chromosome_stats <- input_stats <- list()
  .ofst_progress_phase("fold", length(leaves), before)
  for (i in seq_along(leaves)) {
    rows <- .ofst_read_part(leaves[[i]]$rows_path)
    folded <- .ofst_fold_mask(rows, keys, fold_sel)
    removed_top <- .ofst_fold_mask(rows, keys, remove_sel)
    top_index <- which(rows$.top)
    group <- cumsum(rows$.top)
    target_row <- top_index[group]                  # each row's top row
    removed <- removed_top[target_row]              # rows whose key is removed (fallback)
    if (!is.null(fold_sel)) {
      chromosome_stats[[i]] <- rows[, .(rows_before = as.double(.N), five_prime_keys = sum(as.double(.top)),
        rows_folded = sum(as.double(folded[.I] & !removed[.I])),
        rows_removed_fallback = sum(as.double(removed[.I])),
        score_before = sum(score), score_moved = sum(score[folded[.I] & !removed[.I]]),
        score_removed = sum(score[removed[.I]])), by = .(seqnames = as.character(seqnames))]
    }
    # Map every pooled row to its output key: folded rows take their top row's key.
    map <- rows[, keys, with = FALSE]
    new_index <- ifelse(folded, target_row, seq_len(nrow(rows)))
    data.table::set(map, j = ".new", value = new_index)
    data.table::set(map, j = ".drop", value = removed)
    dt <- if (length(source_col)) .ofst_read_part(leaves[[i]]$data) else rows[, c(keys, "score"), with = FALSE]
    if (!is.null(fold_sel)) {
      if (keep_all_scores)
        by_input <- dt[, .(rows_before = as.double(.N), score_before = sum(score)), by = c(source_col)]
      m <- if (length(source_col)) map[dt, on = keys, .(.new, .drop)] else map
      new_keys <- rows[m$.new, keys, with = FALSE]
      dt <- cbind(new_keys, dt[, setdiff(names(dt), keys), with = FALSE])[!m$.drop]
      dt <- .ofst_reduce_scores(dt, c(keys, source_col))
      if (keep_all_scores) {
        after_input <- dt[, .(rows_after = as.double(.N), score_after = sum(score)), by = c(source_col)]
        stats <- merge(by_input, after_input, by = source_col, all.x = TRUE, sort = FALSE)
        for (col in c("rows_after", "score_after")) data.table::set(stats, which(is.na(stats[[col]])), col, 0)
        input_stats[[i]] <- stats
      }
    }
    outputs[[i]] <- if (keep_all_scores) .ofst_leaf_output(dt, source_col, keys, lib_names, TRUE) else dt
    dt <- rows <- map <- NULL
    unlink(c(leaves[[i]]$data, leaves[[i]]$rows_path, leaves[[i]]$histogram, leaves[[i]]$group_histogram))
    .ofst_progress_unit(i, rows = leaves[[i]]$rows)
  }
  message("OFST rescue (fold): assembling retained alignment rows; the final returned table must still fit in RAM.")
  result <- if (length(outputs)) data.table::rbindlist(outputs, use.names = TRUE, fill = TRUE) else staged$template
  outputs <- NULL
  if (keep_all_scores) {
    for (col in setdiff(lib_names, names(result))) result[, (col) := NA_integer_]
    data.table::setcolorder(result, c(keys, unique(lib_names), "score"))
    .downcast_cols_if_safe(result, lib_names)
  }
  .downcast_score_if_safe(result)
  if (nrow(result) > target)
    .ofst_abort("internal fold error: retained rows still exceed the target; no result returned.")
  if (!is.null(fold_sel)) {
    by_chromosome <- data.table::rbindlist(chromosome_stats)
    by_chromosome <- by_chromosome[, lapply(.SD, sum), by = seqnames]
    by_chromosome[, `:=`(rows_after = rows_before - rows_folded - rows_removed_fallback,
                         score_after = score_before - score_removed)]
    data.table::setorderv(by_chromosome, "seqnames")
    if (keep_all_scores) {
      by_input <- data.table::rbindlist(input_stats)
      by_input <- by_input[, lapply(.SD, sum), by = c(source_col)]
      data.table::setnames(by_input, source_col, "input_index")
      by_input <- merge(data.table::data.table(input_index = seq_along(file_paths)), by_input,
                        by = "input_index", all.x = TRUE, sort = TRUE)
      for (col in setdiff(names(by_input), "input_index")) data.table::set(by_input, which(is.na(by_input[[col]])), col, 0)
    } else {
      by_input <- data.table::data.table(input_index = seq_along(file_paths),
        rows_before = NA_real_, score_before = NA_real_, rows_after = NA_real_, score_after = NA_real_)
    }
    by_input[, `:=`(file = file_paths[input_index], library = lib_names[input_index],
                    raw_input_rows = row_counts[input_index], rows_removed = rows_before - rows_after,
                    score_removed = score_before - score_after)]
    rows_folded <- sum(by_chromosome$rows_folded)
    rows_removed_fallback <- sum(by_chromosome$rows_removed_fallback)
    score_removed <- sum(by_chromosome$score_removed)
    summary <- structure(list(schema_version = 2L, applied = TRUE, method = "fold_into_top_row_by_five_prime_end",
                              filter_method = "fold", merge_strategy = "bounded_batch_first", batches = staged$batches,
                              input_summary_computed = keep_all_scores, input_kind = "files", alignment_keys = keys,
                              grouping = c("seqnames", "strand", "five_prime_end"), ignores_strand_and_cigar = FALSE,
                              fallback = if (is.null(remove_sel)) "none" else "lowest_row_score_after_full_fold",
                              seed = controls$filter_seed, tie_method = "seeded_digest_53bit_row_priority",
                              target_rows = target, target_undershoot_rows = target - nrow(result),
                              filter_chunk_rows = controls$filter_chunk_rows,
                              requested_chunk_rows = requested_chunk_rows,
                              filter_auto_memory = isTRUE(controls$filter_auto_memory),
                              remove_softclips = isTRUE(controls$remove_softclips),
                              scratch_parent = dirname(scratch),
                              scratch_fallback_used = !identical(dirname(scratch), normalizePath(controls$filter_tmpdir, mustWork = FALSE)),
                              max_filter_score = controls$max_filter_score,
                              input_rows = sum(row_counts), rows_before = before,
                              rows_after = as.double(nrow(result)), rows_removed = before - nrow(result),
                              rows_folded = rows_folded, rows_removed_fallback = rows_removed_fallback,
                              five_prime_keys_before = keys_before,
                              five_prime_keys_removed = if (is.null(remove_sel)) 0 else remove_sel$count,
                              positions_before = keys_before,
                              positions_removed = if (is.null(remove_sel)) 0 else remove_sel$count,
                              positions_after = keys_before - if (is.null(remove_sel)) 0 else remove_sel$count,
                              score_before = score_before, score_after = sum(as.double(result$score)),
                              score_moved = sum(by_chromosome$score_moved), score_removed = score_removed,
                              cutoff_score = fold_sel$value,
                              fallback_cutoff_score = if (is.null(remove_sel)) NA_real_ else remove_sel$value,
                              cutoff_priority = if (is.null(remove_sel)) fold_sel$priority else remove_sel$priority,
                              by_chromosome = by_chromosome, by_input = by_input),
                         class = c("ofst_removal_summary", "list"))
    data.table::setattr(result, "removal_summary", summary)
    message("OFST filtering (fold): folded ", .ofst_number(rows_folded), " rows (score ",
            .ofst_number(summary$score_moved), " moved to the top row of their 5' end key); fallback removed ",
            .ofst_number(rows_removed_fallback), " rows / score ", .ofst_number(score_removed), "; retained ",
            .ofst_number(summary$rows_after), " rows. Summary attached as attr(result, 'removal_summary').")
  }
  result
}
