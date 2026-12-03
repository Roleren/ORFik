# Canonicalize only in-memory merge inputs, never the source OFST files.
.ofst_remove_softclips <- function(dt) {
  for (col in intersect(c("cigar", "cigar1", "cigar2"), names(dt))) {
    values <- unique(as.character(dt[[col]]))
    if (anyNA(values) || any(!nzchar(values)))
      .ofst_abort("remove_softclips requires non-missing, non-empty ", col, " values.")
    changed <- grepl("S", values, fixed = TRUE)
    if (!any(changed)) next
    clipped <- values[changed]
    ops <- gsub("[0-9]+", "", clipped)
    if (any(!grepl("^([0-9]+[MIDNSHP=X])+$", clipped)) ||
        any(!grepl("^H?S?[MIDNP=X]*S?H?$", ops)))
      .ofst_abort("remove_softclips: invalid CIGAR or internal soft clip in ", col, ".")
    cleaned <- values
    cleaned[changed] <- gsub("[0-9]+S", "", clipped)
    if (any(cleaned == ""))
      .ofst_abort("remove_softclips: a CIGAR contains only soft clips in ", col,
                  "; stripping would leave an empty CIGAR. Remove unmapped/clip-only records separately.")
    index <- match(as.character(dt[[col]]), values)
    data.table::set(dt, j = col, value = cleaned[index])
    query_col <- switch(col, cigar = "qwidth", cigar1 = "qwidth1", cigar2 = "qwidth2")
    if (query_col %in% names(dt))
      data.table::set(dt, j = query_col,
        value = cigarWidthAlongQuerySpace_compat(cleaned)[index])
  }
  dt
}

# Alignment key columns of an OFST table: never summed. Every other numeric column is a score column
# (the total "score" and, in merged files written with keep_all_scores = TRUE, one column per library).
.ofst_softclip_key_columns <- c("seqnames", "strand", "cigar", "cigar1", "cigar2", "start", "end", "width",
                                "size", "start1", "start2", "end1", "end2", "qwidth", "qwidth1", "qwidth2")

.ofst_has_softclips <- function(dt) {
  any(vapply(intersect(c("cigar", "cigar1", "cigar2"), names(dt)), function(col) {
    x <- dt[[col]]
    any(grepl("S", if (is.factor(x)) levels(x)[unique(as.integer(x))] else unique(as.character(x)), fixed = TRUE))
  }, logical(1)))
}

.ofst_score_columns <- function(dt, score_columns = NULL) {
  if (is.null(score_columns)) {
    numeric <- names(dt)[vapply(dt, is.numeric, logical(1))]
    score_columns <- setdiff(numeric, .ofst_softclip_key_columns)
  }
  if (!is.character(score_columns) || anyNA(score_columns) || !length(score_columns) ||
      anyDuplicated(score_columns))
    .ofst_abort("score_columns must be unique, non-missing column names.")
  bad <- setdiff(score_columns, names(dt))
  if (length(bad)) .ofst_abort("score_columns not in the OFST table: ", paste(bad, collapse = ", "))
  if (any(score_columns %in% .ofst_softclip_key_columns))
    .ofst_abort("score_columns must not contain alignment key columns.")
  if (!all(vapply(dt[, score_columns, with = FALSE], is.numeric, logical(1))))
    .ofst_abort("score_columns must be numeric.")
  score_columns
}

# Strip soft clips and group-sum every score column over rows that became identical. Keeps the column names,
# order and types (factor or character CIGAR; integer score columns stay integer when the sums fit, else double).
# A single "cigar" column (the common case) is stripped on its unique strings and grouped by integer codes.
.ofst_strip_collapse <- function(dt, score_columns = NULL, sort = TRUE) {
  score_columns <- .ofst_score_columns(dt, score_columns)
  cols <- names(dt)
  cigar_cols <- intersect(c("cigar", "cigar1", "cigar2"), cols)
  was_factor <- vapply(dt[, cigar_cols, with = FALSE], is.factor, logical(1))
  int_cols <- score_columns[vapply(dt[, score_columns, with = FALSE], is.integer, logical(1))]
  keys <- setdiff(cols, score_columns)
  factor_keys <- setdiff(keys[vapply(dt[, keys, with = FALSE], is.factor, logical(1))], cigar_cols)
  levels0 <- lapply(stats::setNames(factor_keys, factor_keys), function(col) levels(dt[[col]]))
  fast <- identical(cigar_cols, "cigar") && !any(c("qwidth", "qwidth1", "qwidth2") %in% cols)
  if (!.ofst_has_softclips(dt)) return(dt)   # nothing to strip: unchanged
  if (fast) {
    cg <- .ofst_strip_unique(dt$cigar, TRUE)
    data.table::set(dt, j = "cigar", value = cg$code)
  } else {
    dt <- .ofst_remove_softclips(dt)   # also recomputes qwidth columns
  }
  for (col in score_columns) if (is.integer(dt[[col]])) data.table::set(dt, j = col, value = as.double(dt[[col]]))
  dt <- dt[, lapply(.SD, sum), by = keys, .SDcols = score_columns]
  if (fast) {
    data.table::set(dt, j = "cigar", value = if (was_factor[["cigar"]])
      structure(dt$cigar, levels = cg$values, class = "factor") else cg$values[dt$cigar])
  } else {
    for (col in cigar_cols[was_factor]) data.table::set(dt, j = col, value = factor(dt[[col]]))
  }
  for (col in int_cols) if (.is_safe_int32(dt[[col]])) data.table::set(dt, j = col, value = as.integer(round(dt[[col]])))
  for (col in cigar_cols[was_factor]) {   # drop CIGAR levels no row uses any more
    used <- sort(unique(as.integer(dt[[col]])))
    if (length(used) != nlevels(dt[[col]]))
      data.table::set(dt, j = col, value = structure(match(as.integer(dt[[col]]), used),
                                                    levels = levels(dt[[col]])[used], class = "factor"))
  }
  if (sort) {
    .ofst_sort(dt, keys)   # sorts factor keys by label (relevels them); restore the input's levels after
    for (col in names(levels0)) data.table::set(dt, j = col, value = .ofst_relevel(dt[[col]], levels0[[col]]))
  }
  data.table::setcolorder(dt, cols)
  dt
}

#' Remove soft clips from an OFST file, keeping every score column
#'
#' Strips the soft clip (S) operations from the CIGAR column(s), then sums all
#' score columns over rows that became identical (same chromosome, start,
#' strand, CIGAR and other key columns). Reference coordinates, splices and
#' indels are unchanged, so coverage and counts are the same; only the
#' query width (and the row count) can shrink. Unlike
#' \code{ofst_merge(remove_softclips = TRUE)} on several files, this keeps the
#' per-library score columns of a merged file (written with
#' \code{keep_all_scores = TRUE}) as they are, next to the total "score".
#' Column names, order and types are kept (a factor CIGAR stays a factor).
#' The output is written to a temporary file next to \code{out} and then
#' renamed, so \code{out = path} replaces the input atomically. A file
#' without soft clips is not rewritten.
#' @param path character, an OFST file
#' @param out character, output path (default: replace \code{path})
#' @param score_columns character or NULL. Columns to sum. NULL: every numeric
#'  column that is not an alignment key (seqnames, start, end, width, size,
#'  strand, cigar, qwidth and their paired-end variants).
#' @param sort logical, sort the rows like \code{ofst_merge} (default TRUE)
#' @param keep_mtime logical, give \code{out} the modification time of
#'  \code{path} (default FALSE), e.g. when the content is equivalent for
#'  downstream caches
#' @return invisible list: rows_before, rows_after, changed (FALSE when the
#'  file had no soft clips and was left as is), score_columns
#' @export
#' @examples
#' f <- tempfile(fileext = ".ofst")
#' fst::write_fst(data.frame(seqnames = factor("1"), start = 10L,
#'   strand = factor("+", levels = c("+", "-", "*")),
#'   cigar = c("2S20M", "20M", "20M1S"), lib1 = c(1L, 2L, 0L),
#'   lib2 = c(0L, 1L, 4L), score = c(1L, 3L, 4L)), f)
#' ofst_remove_softclips_file(f)
#' fst::read_fst(f)
ofst_remove_softclips_file <- function(path, out = path, score_columns = NULL, sort = TRUE,
                                       keep_mtime = FALSE) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !file.exists(path) || dir.exists(path))
    .ofst_abort("path must be one existing OFST file.")
  if (!is.character(out) || length(out) != 1L || is.na(out) || !nzchar(out))
    .ofst_abort("out must be one file path.")
  for (arg in c("sort", "keep_mtime")) {
    v <- get(arg)
    if (!is.logical(v) || length(v) != 1L || is.na(v)) .ofst_abort(arg, " must be TRUE or FALSE.")
  }
  dt <- fst::read_fst(path, as.data.table = TRUE)
  .validate_ofst_table(dt)
  score_columns <- .ofst_score_columns(dt, score_columns)
  info <- list(rows_before = as.double(nrow(dt)), rows_after = as.double(nrow(dt)),
               changed = FALSE, score_columns = score_columns)
  same_file <- identical(normalizePath(out, mustWork = FALSE), normalizePath(path))
  if (!.ofst_has_softclips(dt)) {
    if (!same_file) { if (!file.copy(path, out, overwrite = TRUE, copy.date = keep_mtime)) .ofst_abort("cannot copy to '", out, "'.")
      .ofst_index_write(out, dt) }
    return(invisible(info))
  }
  res <- .ofst_strip_collapse(dt, score_columns, sort = sort)
  info$rows_after <- as.double(nrow(res))
  dt <- NULL
  mtime <- file.info(path)$mtime
  tmp <- file.path(dirname(out), paste0(".", basename(out), ".softclip_tmp_", Sys.getpid()))
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  fst::write_fst(res, tmp)
  if (keep_mtime) Sys.setFileTime(tmp, mtime)
  unlink(.ofst_index_path(out))   # an old index must not outlive the old file
  if (!file.rename(tmp, out)) .ofst_abort("cannot replace '", out, "'; it was not changed.")
  .ofst_index_write(out, res)
  info$changed <- TRUE
  invisible(info)
}
