# Per-output provenance for lossless pooled merges. A directory-wide inventory
# cannot attest which input versions and merge settings produced a given base.
.ofst_merge_inputs_path <- function(path) {
  file.path(dirname(path), paste0(".", basename(path), ".merge_inputs.rds"))
}

.ofst_merge_file_snapshot <- function(paths, what = "merge files", n = NULL) {
  if (!is.character(paths) || !is.null(dim(paths)) || anyNA(paths) || any(!nzchar(paths)) ||
      (!is.null(n) && length(paths) != n))
    .ofst_abort(what, " must contain ", if (is.null(n)) "non-empty paths." else "one non-empty path.")
  paths <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  info <- file.info(paths)
  if (anyNA(info[c("size", "mtime", "ctime", "isdir")]) || any(info$isdir))
    .ofst_abort("cannot stat all merge files.")
  data.frame(path = paths, size = info$size, mtime = as.numeric(info$mtime),
             ctime = as.numeric(info$ctime))
}

.ofst_merge_base_inputs <- function(base_snapshot, settings) {
  sidecar <- .ofst_merge_inputs_path(base_snapshot$path)
  if (!file.exists(sidecar)) return(NULL)
  manifest <- tryCatch(readRDS(sidecar), error = function(e) NULL)
  if (!is.list(manifest) || !identical(manifest$version, 1L) ||
      !identical(manifest$output, base_snapshot) ||
      !is.data.frame(manifest$inputs))
    return(NULL)
  if (!identical(manifest$settings, settings))
    .ofst_abort("merge parameters do not match the base (keepCigar, sort or remove_softclips).")
  manifest$inputs
}

.ofst_merge_check_subtract <- function(inputs, base_snapshot, removed, base_inputs) {
  if (any(removed$path %in% c(inputs$path, base_snapshot$path)))
    .ofst_abort("subtract paths must be distinct from the added inputs and the base; use immutable inputs.")
  if (anyDuplicated(removed$path))
    .ofst_abort("subtract paths must be unique.")
  if (is.null(base_inputs))
    .ofst_abort("subtraction requires verified lossless base provenance; rebuild the base with mergeLibs or use the OFST store.")
  indices <- match(removed$path, base_inputs$path)
  if (anyNA(indices))
    .ofst_abort("subtract input is not recorded in the base: ", removed$path[which(is.na(indices))[1L]])
  if (any(removed$path %in% base_inputs$path[duplicated(base_inputs$path)]))
    .ofst_abort("subtract input occurs more than once in the base; rebuild from the retained inputs.")
  same <- removed$size == base_inputs$size[indices] &
    removed$mtime == base_inputs$mtime[indices] & removed$ctime == base_inputs$ctime[indices]
  if (!all(same))
    .ofst_abort("subtract input has changed since the base merge: ", removed$path[which(!same)[1L]],
                "; rebuild from the retained inputs or use the OFST store.")
  indices
}

.ofst_merge_check_snapshot <- function(before, paths = before$path) {
  if (!identical(.ofst_merge_file_snapshot(paths), before))
    .ofst_abort("merge files changed during the merge; retry with stable inputs.")
}
