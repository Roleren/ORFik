# Per-chromosome fold engine (filter_method = "fold", fold_engine = "units").
# Same decisions as the bounded-batch fold (.ofst_merge_fold_at): same fold keys, top rows, global cutoff, seeded
# ties and fallback, hence the same output. Built for very large pooled merges (human RNA master: 27.9e9 input rows):
#  A. exchange: each input is read once, in large chunks; soft clips are stripped on unique CIGAR strings; rows are
#     routed to units = chromosome x (hash of the 5' end) and written as small fst slices (factor CIGAR with only the
#     levels used, so later reads have no large level vectors).
#  B. unit pass 1 (parallel): group-sum, fold groups (.ofst_fold_rows), spill rows and histograms.
#  C. global cutoff from the histograms (.ofst_fold_select).
#  D. apply pass (parallel): fold mask, map to the top row, regroup, spill the unit output.
#  E. assemble per chromosome in seqnames order, sorted like the batch path.
# Forked workers keep fst single-threaded (re-enabling OpenMP in a forked child deadlocked before).

.ofst_fold_engine <- function() {
  e <- getOption("ORFik.ofst_fold_engine", "batch")
  if (!is.character(e) || length(e) != 1L || !(e %in% c("batch", "units")))
    .ofst_abort("option ORFik.ofst_fold_engine must be 'batch' or 'units'.")
  e
}

# progress: NULL, or list(phase, rows = rows per element, chr = function(element, result)) for the
# merge progress log (one parent-side line per finished element; see utils_ofst_progress.R).
.ofst_fold_units_lapply <- function(x, fun, workers, progress = NULL) {
  workers <- max(1L, min(as.integer(workers), length(x)))
  log <- !is.null(progress) && .ofst_progress_active()
  if (log) {
    .ofst_progress_phase(progress$phase, length(x), sum(progress$rows))
    on_done <- function(i, r) .ofst_progress_unit(i, progress$chr(x[[i]], r), progress$rows[i])
  }
  if (workers <= 1L || .Platform$OS.type != "unix")
    return(if (log) .ofst_progress_lapply(x, fun, 1L, on_done) else lapply(x, fun))
  worker <- function(i) {
    data.table::setDTthreads(1L); fst::threads_fst(1L)
    tryCatch(fun(i), error = function(e) structure(list(message = conditionMessage(e)), class = "ofst_unit_error"))
  }
  res <- if (log) .ofst_progress_lapply(x, worker, workers, on_done) else
    parallel::mclapply(x, worker, mc.cores = workers, mc.preschedule = FALSE)
  bad <- vapply(res, function(r) inherits(r, "ofst_unit_error") || inherits(r, "try-error") || is.null(r), NA)
  if (any(bad)) {
    r <- res[[which(bad)[1L]]]
    .ofst_abort("fold unit worker failed: ", if (inherits(r, "ofst_unit_error")) r$message else as.character(r))
  }
  res
}

# Strip soft clips of a CIGAR vector by working on its unique strings only.
.ofst_strip_unique <- function(cigar, strip) {
  if (is.factor(cigar)) { values <- levels(cigar); code <- as.integer(cigar) } else {
    cigar <- as.character(cigar); values <- unique(cigar); code <- data.table::chmatch(cigar, values) }
  if (strip) {   # stripped strings can collide ("3S10M" -> "10M"): unique again, remap the codes
    stripped <- .ofst_strip_strings(values)
    u <- unique(stripped)
    code <- data.table::chmatch(stripped, u)[code]
    values <- u
  }
  list(values = values, code = code)
}

.ofst_strip_strings <- function(values) {
  if (anyNA(values) || any(!nzchar(values)))
    .ofst_abort("remove_softclips requires non-missing, non-empty cigar values.")
  changed <- grepl("S", values, fixed = TRUE)
  if (!any(changed)) return(values)
  clipped <- values[changed]
  ops <- gsub("[0-9]+", "", clipped)
  if (any(!grepl("^([0-9]+[MIDNSHP=X])+$", clipped)) || any(!grepl("^H?S?[MIDNP=X]*S?H?$", ops)))
    .ofst_abort("remove_softclips: invalid CIGAR or internal soft clip.")
  cleaned <- gsub("[0-9]+S", "", clipped)
  if (any(cleaned == ""))
    .ofst_abort("remove_softclips: a CIGAR contains only soft clips; stripping would leave an empty CIGAR.")
  values[changed] <- cleaned
  values
}

.ofst_free_bytes <- function(dir) {
  out <- tryCatch(suppressWarnings(system2("df", c("-B1", "--output=avail", shQuote(dir)), stdout = TRUE, stderr = FALSE)),
                  error = function(e) character())
  v <- suppressWarnings(as.numeric(trimws(out[length(out)])))
  if (!length(v) || is.na(v)) Inf else v
}

# Slice directory for the next write: the primary scratch unless it is below the free-space floor
# (shared SSDs: other jobs use them as TMPDIR), then the fallback directory.
.ofst_fold_units_slice_dir <- function(dirs, floor_bytes) {
  if (length(dirs) > 1L && .ofst_free_bytes(dirs[1L]) < floor_bytes) dirs[2L] else dirs[1L]
}

.ofst_fold_units_plan <- function(file_paths, unit_rows) {
  blocks <- lapply(seq_along(file_paths), function(i) {
    b <- .ofst_chr_blocks(file_paths[i])
    if (is.null(b)) {   # unsorted input: count rows per chromosome
      s <- fst::read_fst(file_paths[i], "seqnames")[[1L]]
      tb <- table(as.character(s))
      b <- data.table::data.table(chr = names(tb), from = NA_real_, to = as.double(tb) - 1)
      b[, from := 0]
    }
    b[, rows := to - from + 1]
    b[, .(chr, rows)]
  })
  rows <- data.table::rbindlist(blocks)[, .(rows = sum(rows)), by = chr]
  rows[, bins := pmax(1L, as.integer(ceiling(rows / unit_rows)))]
  data.table::setorderv(rows, "chr")
  rows[, first_unit := cumsum(c(0L, head(bins, -1L))) + 1L]
  rows
}

.ofst_fold_units_exchange <- function(i, path, keys, plan, dirs, chunk_rows, strip, floor_bytes) {
  n <- as.double(fst::metadata_fst(path)$nrOfRows)
  if (!n) return(data.table::data.table(file = i, rows = 0, slices = 0L))
  cols <- c(keys, "score")
  meta <- fst::metadata_fst(path)$columnNames
  slices <- 0L; from <- 1; width_cache <- NULL
  while (from <= n) {
    to <- min(n, from + chunk_rows - 1)
    x <- .ofst_read_part(path, from = from, to = to, columns = intersect(c(cols, "width"), meta))
    if ("width" %in% names(x) && !("width" %in% keys)) x <- .ofst_drop_unit_columns(x, "width", path)
    for (col in c("seqnames", "strand")) {
      v <- .ofst_factor(x[[col]], col)
      if (!identical(v, x[[col]])) data.table::set(x, j = col, value = v)
    }
    if (anyNA(x$seqnames) || anyNA(x$start)) .ofst_abort("input '", path, "' contains missing chromosome/start keys.")
    sc <- x$score
    if (any(!is.finite(sc) & !is.na(sc)) || any(sc < 0, na.rm = TRUE))
      .ofst_abort("input '", path, "' has negative or infinite scores.")
    data.table::set(x, j = "score", value = as.double(sc)); x[is.na(score), score := 0]
    cg <- .ofst_strip_unique(x$cigar, strip)
    data.table::set(x, j = "cigar", value = structure(cg$code, levels = cg$values, class = "factor"))
    # 5' end (strand aware) on the stripped strings; reference width ignores S anyway
    five <- .ofst_five_prime(x)
    row_plan <- data.table::chmatch(as.character(levels(x$seqnames)), plan$chr)[as.integer(x$seqnames)]
    p <- plan[row_plan]   # (index computed outside [ ]: inside, 'chr' would be plan's own column)
    if (anyNA(p$bins)) .ofst_abort("internal: chromosome missing from the unit plan.")
    unit <- p$first_unit
    multi <- which(p$bins > 1L)
    if (length(multi)) {
      h <- .ofst_site_hash(x$seqnames[multi], five[multi])
      unit[multi] <- p$first_unit[multi] + as.integer(h %% p$bins[multi])
    }
    out_dir <- .ofst_fold_units_slice_dir(dirs, floor_bytes)
    for (u in unique(unit)) {
      idx <- which(unit == u)
      y <- x[idx]
      cgu <- y$cigar
      used <- sort(unique(as.integer(cgu)))
      data.table::set(y, j = "cigar", value = structure(match(as.integer(cgu), used),
                                                       levels = levels(cgu)[used], class = "factor"))
      slices <- slices + 1L
      fst::write_fst(y, file.path(out_dir, sprintf("u%05d_f%05d_c%04d.fst", u, i, slices)), compress = 50)
    }
    x <- NULL
    from <- to + 1
  }
  data.table::data.table(file = i, rows = n, slices = slices)
}

.ofst_fold_units_pass1 <- function(u, keys, scratch, dirs) {
  files <- unlist(lapply(dirs, list.files, pattern = sprintf("^u%05d_f", u), full.names = TRUE))
  if (!length(files)) return(NULL)
  d <- data.table::rbindlist(lapply(files, function(f) fst::read_fst(f, as.data.table = TRUE)), use.names = TRUE)
  unlink(files)
  # C-locale sorted CIGAR levels: codes order like the strings (ties, sorting), then group-sum on integer keys
  lv <- levels(d$cigar); slv <- sort(lv, method = "radix")
  data.table::set(d, j = "cigar", value = structure(match(lv, slv)[as.integer(d$cigar)], levels = slv, class = "factor"))
  d <- d[, .(score = sum(score)), by = keys]
  rows <- .ofst_fold_rows(d, keys, NULL); d <- NULL
  if (any(!is.finite(rows$.gscore)))
    .ofst_abort("pooled fold-key scores overflowed; finite non-negative scores are required for filtering.")
  leaf <- list(unit = u,
               rows_path = .ofst_spill(rows, scratch, "fold-rows-"),
               histogram = .ofst_spill(rows[.top == FALSE, .(weight = as.double(.N)), by = .(value = score)], scratch, "fold-scores-"),
               group_histogram = .ofst_spill(rows[.top == TRUE, .(weight = as.double(.N)), by = .(value = .gscore)], scratch, "fold-groups-"),
               rows = as.double(nrow(rows)), keys_n = as.double(sum(rows$.top)), score = sum(rows$score))
  leaf
}

.ofst_fold_units_apply <- function(leaf, keys, fold_sel, remove_sel, scratch) {
  rows <- .ofst_read_part(leaf$rows_path)
  folded <- .ofst_fold_mask(rows, keys, fold_sel)
  removed_top <- .ofst_fold_mask(rows, keys, remove_sel)
  top_index <- which(rows$.top)
  target_row <- top_index[cumsum(rows$.top)]
  removed <- removed_top[target_row]
  stats <- if (!is.null(fold_sel)) rows[, .(rows_before = as.double(.N), five_prime_keys = sum(as.double(.top)),
      rows_folded = sum(as.double(folded[.I] & !removed[.I])), rows_removed_fallback = sum(as.double(removed[.I])),
      score_before = sum(score), score_moved = sum(score[folded[.I] & !removed[.I]]),
      score_removed = sum(score[removed[.I]])), by = .(seqnames = as.character(seqnames))] else NULL
  new_index <- ifelse(folded, target_row, seq_len(nrow(rows)))
  out <- rows[new_index, keys, with = FALSE]
  data.table::set(out, j = "score", value = rows$score)
  out <- out[!removed][, .(score = sum(score)), by = keys]
  rows <- NULL
  unlink(c(leaf$rows_path, leaf$histogram, leaf$group_histogram))
  list(path = .ofst_spill(out, scratch, "fold-out-"), chr = as.character(out$seqnames[1L]), stats = stats,
       rows = as.double(nrow(out)))
}

.ofst_merge_fold_units <- function(file_paths, lib_names, row_counts, keys, controls, scratch) {
  if (!all(c("seqnames", "start", "strand", "cigar") %in% keys) || length(setdiff(keys, c("seqnames", "start", "strand", "cigar"))))
    .ofst_abort("fold_engine = 'units' needs exactly the columns seqnames, start, strand, cigar (+ score).")
  workers <- .ofst_merge_workers()
  unit_rows <- getOption("ORFik.ofst_fold_unit_rows", 3e8)
  chunk_rows <- getOption("ORFik.ofst_fold_exchange_rows", 2e8)
  apply_workers <- getOption("ORFik.ofst_fold_unit_workers", max(1L, min(4L, workers)))
  strip <- isTRUE(controls$remove_softclips)
  floor_bytes <- getOption("ORFik.ofst_fold_min_free_gb", 50) * 1e9
  t0 <- Sys.time()
  plan <- .ofst_fold_units_plan(file_paths, unit_rows)
  # Scratch: unit slices need ~9 bytes per input row (chr22 RNA: 5.2 GB per 607.7e6 rows). Require 1.25x free in the
  # primary scratch (filter_tmpdir, e.g. an SSD), else use filter_fallback_dir; re-checked before every chunk write.
  need <- sum(plan$rows) * getOption("ORFik.ofst_fold_bytes_per_row", 9)
  dirs <- scratch
  fallback <- controls$filter_fallback_dir
  if (!is.null(fallback) && dir.exists(fallback) &&
      !identical(normalizePath(fallback), normalizePath(dirname(scratch)))) {
    fb <- file.path(fallback, paste0("orfik-fold-units-", basename(scratch)))
    dir.create(fb, showWarnings = FALSE)
    on.exit(unlink(fb, recursive = TRUE), add = TRUE)
    free_primary <- .ofst_free_bytes(scratch)
    if (free_primary < 1.25 * need + floor_bytes) {
      message("OFST fold units: primary scratch '", scratch, "' has ", round(free_primary / 1e9), " GB free < 1.25 x ",
              round(need / 1e9), " GB estimate + floor; unit slices go to fallback '", fb, "'.")
      dirs <- fb
    } else dirs <- c(scratch, fb)
  }
  message("OFST fold units: scratch for unit slices: ", paste(dirs, collapse = " (fallback: "), if (length(dirs) > 1) ")",
          "; estimate ", round(need / 1e9), " GB; free-space floor ", round(floor_bytes / 1e9), " GB.")
  message("OFST fold units: ", length(file_paths), " inputs, ", .ofst_number(sum(plan$rows)), " rows, ",
          sum(plan$bins), " units (", nrow(plan), " chromosomes); exchange with ", workers, " workers.")
  ex <- data.table::rbindlist(.ofst_fold_units_lapply(seq_along(file_paths), function(i)
    .ofst_fold_units_exchange(i, file_paths[i], keys, plan, dirs, chunk_rows, strip, floor_bytes), workers,
    progress = list(phase = "fold_exchange", rows = as.double(row_counts), chr = function(i, r) basename(file_paths[i]))))
  message("OFST fold units: exchange done (", ex[, sum(slices)], " slices) in ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min; unit pass with ", apply_workers, " workers.")
  units <- seq_len(sum(plan$bins))
  unit_plan <- plan[rep(seq_len(nrow(plan)), plan$bins), .(chr, rows = rows / bins)]
  leaves <- .ofst_fold_units_lapply(units, function(u) .ofst_fold_units_pass1(u, keys, scratch, dirs), apply_workers,
    progress = list(phase = "fold_units", rows = unit_plan$rows, chr = function(u, r) unit_plan$chr[u]))
  leaves <- leaves[!vapply(leaves, is.null, NA)]
  before <- sum(vapply(leaves, `[[`, 0, "rows"))
  keys_before <- sum(vapply(leaves, `[[`, 0, "keys_n"))
  score_before <- sum(vapply(leaves, `[[`, 0, "score"))
  target <- controls$filter_target_rows
  message("OFST fold units: distinct merged rows = ", .ofst_number(before), "; 5' end keys = ", .ofst_number(keys_before), ".")
  fold_sel <- remove_sel <- NULL
  if (before > target) {
    if (!controls$allow_filtering)
      .ofst_abort(.ofst_number(before), " distinct merged rows exceed filter_target_rows=",
                  .ofst_number(target), ", but allow_filtering=FALSE. Enable filtering or retain partitioned output.")
    foldable <- before - keys_before
    if (before - target <= foldable) {
      fold_sel <- .ofst_fold_select(leaves, "histogram", "fold", before - target, keys,
                                    controls$filter_seed, Inf, scratch, controls$filter_chunk_rows)
    } else {
      fold_sel <- list(stage = "fold", value = Inf, count = foldable)
      remove_sel <- .ofst_fold_select(leaves, "group_histogram", "remove", keys_before - target, keys,
                                      controls$filter_seed, controls$max_filter_score, scratch, controls$filter_chunk_rows)
    }
    message("OFST filtering (fold units): fold cutoff ", fold_sel$value,
            if (!is.null(remove_sel)) paste0("; fallback removes ", .ofst_number(remove_sel$count), " rows (cutoff ", remove_sel$value, ")"), ".")
  }
  outs <- .ofst_fold_units_lapply(leaves, function(leaf) .ofst_fold_units_apply(leaf, keys, fold_sel, remove_sel, scratch), apply_workers,
    progress = list(phase = "fold_apply", rows = vapply(leaves, `[[`, 0, "rows"),
                    chr = function(leaf, r) if (is.list(r) && is.character(r$chr)) r$chr else character()))
  message("OFST fold units: assembling ", .ofst_number(sum(vapply(outs, `[[`, 0, "rows"))), " rows.")
  chrs <- sort(unique(vapply(outs, `[[`, "", "chr")))
  parts <- lapply(chrs, function(ch) {
    p <- data.table::rbindlist(lapply(Filter(function(o) identical(o$chr, ch), outs), function(o) {
      x <- .ofst_read_part(o$path); unlink(o$path); x }), use.names = TRUE)
    data.table::set(p, j = "cigar", value = as.character(p$cigar))
    p
  })
  result <- data.table::rbindlist(parts, use.names = TRUE); parts <- NULL
  if (nrow(result) > target) .ofst_abort("internal fold units error: retained rows still exceed the target; no result returned.")
  .downcast_score_if_safe(result)
  if (!is.null(fold_sel)) {
    by_chromosome <- data.table::rbindlist(lapply(outs, `[[`, "stats"))[, lapply(.SD, sum), by = seqnames]
    by_chromosome[, `:=`(rows_after = rows_before - rows_folded - rows_removed_fallback, score_after = score_before - score_removed)]
    data.table::setorderv(by_chromosome, "seqnames")
    by_input <- data.table::data.table(input_index = seq_along(file_paths), rows_before = NA_real_, score_before = NA_real_,
                                       rows_after = NA_real_, score_after = NA_real_)
    by_input[, `:=`(file = file_paths[input_index], library = lib_names[input_index],
                    raw_input_rows = row_counts[input_index], rows_removed = rows_before - rows_after,
                    score_removed = score_before - score_after)]
    rows_folded <- sum(by_chromosome$rows_folded); rows_removed_fallback <- sum(by_chromosome$rows_removed_fallback)
    score_removed <- sum(by_chromosome$score_removed)
    removed_keys <- if (is.null(remove_sel)) 0 else remove_sel$count
    summary <- structure(list(schema_version = 2L, applied = TRUE, method = "fold_into_top_row_by_five_prime_end",
                              filter_method = "fold", merge_strategy = "fold_units", batches = sum(ex$slices),
                              input_summary_computed = FALSE, input_kind = "files", alignment_keys = keys,
                              grouping = c("seqnames", "strand", "five_prime_end"), ignores_strand_and_cigar = FALSE,
                              fallback = if (is.null(remove_sel)) "none" else "lowest_row_score_after_full_fold",
                              seed = controls$filter_seed, tie_method = "seeded_digest_53bit_row_priority",
                              target_rows = target, target_undershoot_rows = target - nrow(result),
                              filter_chunk_rows = controls$filter_chunk_rows, requested_chunk_rows = controls$filter_chunk_rows,
                              filter_auto_memory = isTRUE(controls$filter_auto_memory),
                              remove_softclips = strip, scratch_parent = dirname(scratch),
                              scratch_fallback_used = !identical(dirname(scratch), normalizePath(controls$filter_tmpdir, mustWork = FALSE)),
                              max_filter_score = controls$max_filter_score,
                              input_rows = sum(row_counts), rows_before = before,
                              rows_after = as.double(nrow(result)), rows_removed = before - nrow(result),
                              rows_folded = rows_folded, rows_removed_fallback = rows_removed_fallback,
                              five_prime_keys_before = keys_before, five_prime_keys_removed = removed_keys,
                              positions_before = keys_before, positions_removed = removed_keys,
                              positions_after = keys_before - removed_keys,
                              score_before = score_before, score_after = sum(as.double(result$score)),
                              score_moved = sum(by_chromosome$score_moved), score_removed = score_removed,
                              cutoff_score = fold_sel$value,
                              fallback_cutoff_score = if (is.null(remove_sel)) NA_real_ else remove_sel$value,
                              cutoff_priority = if (is.null(remove_sel)) fold_sel$priority else remove_sel$priority,
                              units = sum(plan$bins), unit_rows = unit_rows, exchange_rows = chunk_rows,
                              unit_scratch = dirs,
                              by_chromosome = by_chromosome, by_input = by_input),
                         class = c("ofst_removal_summary", "list"))
    data.table::setattr(result, "removal_summary", summary)
    message("OFST filtering (fold units): folded ", .ofst_number(rows_folded), " rows (score ",
            .ofst_number(summary$score_moved), " moved); fallback removed ", .ofst_number(rows_removed_fallback),
            " rows / score ", .ofst_number(score_removed), "; retained ", .ofst_number(summary$rows_after), " rows in ",
            round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min.")
  }
  result
}
