# Count tables as fst files: one gene (all libraries) in milliseconds, whole tables still fast.
#
# A count table (rows = transcripts, columns = libraries, as written by countTable_regions() or
# the collection builder of massiveNGSpipe) is stored twice, per region, in a directory. The
# region directory is a symlink to the current generation under <dir>/.ctfst_gen/<region>/, and a
# write or an append publishes a new generation with one rename of that symlink, so a reader
# always finds a whole table (see the generations section below):
#
#   <dir>/<region>/manifest.rds      list(format, version, region, dims, storage, layouts,
#                                    files = per file size/md5/fingerprint, ...)
#   <dir>/<region>/transcripts.fst   one row per transcript, in the table's row order:
#                                    tx_name, gene_id, chunk, fst_name
#   <dir>/<region>/libraries.fst     one row per library, in the table's column order:
#                                    colname, fst_name + every atomic colData column
#   <dir>/<region>/by_gene/part<k>.fst    "gene" layout: rows = libraries, columns = transcripts,
#                                    at most chunk_size transcripts per file (the isoforms of a gene
#                                    stay in one file). A gene read opens one small file and reads
#                                    its columns only.
#   <dir>/<region>/by_library.fst    "library" layout: rows = transcripts, columns = libraries.
#                                    Library subsets read their columns; whole-table reads read all.
#
# Only fst::write_fst() / fst::read_fst() with a single row range are used, so upstream fst reads
# the files. The fst fork (append_rows_fst / append_columns_fst) adds libraries in place,
# see countTable_fst_append().

countTable_fst_version <- function() 1L

.ctfst_cache <- new.env(parent = emptyenv())

#' Default directory of fst count tables
#'
#' @param df an ORFik \code{\link{experiment}} or a directory holding countTable_<region>.qs
#' files (a QC_STATS folder)
#' @return character, \code{<QC folder>/countTable_fst}
#' @family countTable
#' @export
#' @examples
#' countTable_fst_dir(tempdir())
countTable_fst_dir <- function(df) {
  if (is(df, "experiment")) df <- QCfolder(df)
  stopifnot(is.character(df), length(df) == 1L)
  file.path(df, "countTable_fst")
}

.ctfst_fork_available <- function()
  all(c("append_rows_fst", "append_columns_fst") %in% getNamespaceExports("fst"))

# Unique fst column names: the labels themselves when usable, else a positional name
.ctfst_names <- function(x, prefix) {
  x <- as.character(x)
  ok <- length(x) > 0 && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
  if (ok) x else sprintf(paste0(prefix, "%0", max(1L, nchar(length(x))), "d"), seq_along(x))
}

# Atomic columns of a colData-like table (S4 / list columns become character)
.ctfst_atomic_table <- function(cd) {
  cd <- as.data.frame(cd, optional = TRUE)
  out <- lapply(cd, function(v) {
    if (is.factor(v) || (is.atomic(v) && is.null(dim(v)))) return(v)
    as.character(v)
  })
  data.table::as.data.table(out)
}

# tx_name -> gene_id mapping: exact duplicates are dropped, conflicting ones are an error
# (taking the first match would silently store a transcript under the wrong gene)
.ctfst_gene_map <- function(tx_name, gene_id) {
  map <- data.table::data.table(tx_name = as.character(tx_name), gene_id = as.character(gene_id))
  map <- map[!is.na(tx_name)]
  map <- unique(map, by = c("tx_name", "gene_id"))
  dup <- unique(map$tx_name[duplicated(map$tx_name)])
  if (length(dup)) {
    shown <- utils::head(dup, 3L)
    stop("gene_ids maps ", length(dup), " transcript(s) to more than one gene: ",
         paste(vapply(shown, function(t) paste0(t, " -> ",
               paste(map$gene_id[map$tx_name == t], collapse = " / ")), character(1)), collapse = "; "),
         ". Give one gene id per transcript.")
  }
  map
}

.ctfst_as_matrix <- function(x) {
  if (is.character(x) && length(x) == 1L) x <- read_RDSQS(x)
  cd <- NULL
  if (is(x, "SummarizedExperiment")) {
    cd <- SummarizedExperiment::colData(x)
    x <- SummarizedExperiment::assay(x)
  } else if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) || !(is.integer(x) || is.double(x)))
    stop("x must be a SummarizedExperiment, a numeric matrix, a data.frame of counts or a path to one")
  if (is.double(x) && !any(is.nan(x)) &&
      all(is.na(x) | (x == round(x) & abs(x) <= .Machine$integer.max))) {
    # whole numbers: integer storage halves the files and reads; values are unchanged.
    # NA_real_ becomes NA_integer_ and is read back as NA_real_ (NaN would not round trip, so
    # a table with NaN stays double)
    storage <- "integer (from double)"
  } else storage <- typeof(x)
  list(m = x, cd = cd, storage = storage)
}

# --- generations: a reader finds either the old or the new table, never nothing -----------------
#
#   <dir>/<region>                     the entry readers resolve: a relative symlink to a
#                                      generation, or a plain directory (a table written before
#                                      this version, or a tree copied with a tool that follows
#                                      symlinks: still read, and upgraded by the next write)
#   <dir>/.ctfst_gen/<region>/<stamp>  the generations; .build-* is a generation being written
#   <dir>/.<region>.swap.rds           marker of a swap over a plain directory
#   <dir>/.<region>.lock/              writer lock (see .ctfst_lock)
#
# A write or an append builds a new generation in the generation store and publishes it with ONE
# rename(2) of <dir>/<region>, the entry every reader resolves, so a process death at any point
# leaves either the old or the new generation in place. The first publish over a plain directory
# cannot be a single rename (rename(2) does not replace a directory), so it writes a marker first
# and .ctfst_recover_swap() finishes or rolls it back when a reader opens the table.

.CTFST_GEN <- ".ctfst_gen"

.ctfst_stamp <- function()
  paste0(format(Sys.time(), "%Y%m%d%H%M%OS3", tz = "UTC"), "-", Sys.getpid())

# Test hook: options(ORFik.ctfst_hook = function(step) ...) is called at every step of a publish,
# so a test can pause there and have the process killed. Nothing uses it in normal operation.
.ctfst_hook <- function(step) {
  f <- getOption("ORFik.ctfst_hook")
  if (is.function(f)) f(step)
  invisible(step)
}

.ctfst_gen_store <- function(out_dir, region) file.path(out_dir, .CTFST_GEN, region)

.ctfst_swap_marker <- function(out_dir, region) file.path(out_dir, paste0(".", region, ".swap.rds"))

# A directory to build the next generation in (inside the generation store, where no reader looks)
.ctfst_build_dir <- function(out_dir, region) {
  store <- .ctfst_gen_store(out_dir, region)
  dir.create(store, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(store)) stop("Cannot create the generation store ", store)
  build <- tempfile(".build-", tmpdir = store)
  if (!dir.create(build)) stop("Cannot create ", build)
  build
}

# Keep the current and the previous generation: a reader that resolved the previous one is still
# reading it, and it is what a roll back needs. Older generations go, and so do build directories
# older than a day (what a killed writer leaves behind).
.ctfst_prune_gens <- function(out_dir, region, current = NULL, keep = 2L) {
  store <- .ctfst_gen_store(out_dir, region)
  if (!dir.exists(store)) return(invisible(FALSE))
  all_dirs <- list.files(store, full.names = TRUE)
  builds <- all_dirs[startsWith(basename(all_dirs), ".build-")]
  gens <- setdiff(all_dirs, builds)
  if (length(builds)) {
    old <- builds[!is.na(file.mtime(builds)) & file.mtime(builds) < Sys.time() - 86400]
    if (length(old)) unlink(old, recursive = TRUE)
  }
  # a generation link a killed writer never got to rename in (the fresh one is renamed at once)
  links <- list.files(out_dir, pattern = paste0("^\\.", region, "\\.link-"), all.files = TRUE,
                      full.names = TRUE)
  links <- links[!is.na(file.mtime(links)) & file.mtime(links) < Sys.time() - 3600]
  if (length(links)) unlink(links)
  if (length(gens) > max(1L, keep)) {
    keep_names <- unique(c(current, basename(gens)[order(file.mtime(gens), basename(gens),
                                                         decreasing = TRUE)][seq_len(max(1L, keep))]))
    unlink(gens[!basename(gens) %in% keep_names], recursive = TRUE)
  }
  invisible(TRUE)
}

# Publish a finished generation as the region (see the layout above). Returns the region path.
.ctfst_publish <- function(build, out_dir, region, keep = 2L) {
  store <- .ctfst_gen_store(out_dir, region)
  gen <- file.path(store, .ctfst_stamp())
  .ctfst_hook("built")
  if (!file.rename(build, gen)) stop("Cannot move the new generation to ", gen)
  rel <- file.path(.CTFST_GEN, region, basename(gen))
  final <- file.path(out_dir, region)
  link <- file.path(out_dir, paste0(".", region, ".link-", basename(gen)))
  unlink(link)
  .ctfst_hook("generation")
  have_link <- suppressWarnings(file.symlink(rel, link))
  target <- Sys.readlink(final)   # "" = plain directory, NA = nothing there
  if (have_link && (is.na(target) || nzchar(target))) {
    # steady state: one rename replaces the symlink readers resolve
    .ctfst_hook("link")
    if (!file.rename(link, final)) { unlink(link); stop("Cannot publish ", final) }
    .ctfst_hook("published")
    unlink(.ctfst_swap_marker(out_dir, region))   # a marker of an earlier swap is done with
  } else {
    # a plain directory is there (or this file system has no symlinks): recoverable swap
    legacy <- file.path(store, paste0("legacy-", basename(gen)))
    marker <- .ctfst_swap_marker(out_dir, region)
    tmp_marker <- paste0(marker, ".tmp-", Sys.getpid())
    saveRDS(list(format = "ORFik countTable_fst swap", region = region, generation = rel,
                 legacy = legacy, link = have_link, pid = Sys.getpid(),
                 at = format(Sys.time(), "%Y-%m-%d %H:%M:%OS3 UTC", tz = "UTC")), tmp_marker)
    if (!file.rename(tmp_marker, marker)) { unlink(c(tmp_marker, link)); stop("Cannot write ", marker) }
    .ctfst_hook("marker")
    if (file.exists(final) && !file.rename(final, legacy)) {
      unlink(c(marker, link)); stop("Cannot move away ", final)
    }
    .ctfst_hook("moved")
    ok <- if (have_link) file.rename(link, final) else file.rename(file.path(out_dir, rel), final)
    if (!ok) {
      if (dir.exists(legacy)) file.rename(legacy, final)
      unlink(c(marker, link)); stop("Cannot publish ", final)
    }
    .ctfst_hook("published")
    unlink(marker)
  }
  .ctfst_prune_gens(out_dir, region, current = basename(gen), keep = keep)
  invisible(final)
}

# Finish or roll back a swap over a plain directory that died between its two renames: the new
# generation was read back and validated before the swap started, so a reader ends up with it, or,
# if it is not whole, with the old directory back. Called when a region directory is missing.
.ctfst_recover_swap <- function(out_dir, region) {
  marker <- .ctfst_swap_marker(out_dir, region)
  if (!file.exists(marker)) return(FALSE)
  m <- tryCatch(readRDS(marker), error = function(e) NULL)
  final <- file.path(out_dir, region)
  if (is.null(m) || !identical(m$format, "ORFik countTable_fst swap") ||
      !identical(as.character(m$region), region)) {
    warning("Ignoring an unreadable fst count table swap marker ", marker, call. = FALSE)
    return(FALSE)
  }
  if (file.exists(final)) { unlink(marker); return(FALSE) }   # the swap got there after all
  gen <- file.path(out_dir, m$generation)
  done <- FALSE
  if (file.exists(file.path(gen, "manifest.rds"))) {
    if (isTRUE(m$link)) {
      link <- tempfile(paste0(".", region, ".link-"), tmpdir = out_dir)
      if (suppressWarnings(file.symlink(m$generation, link))) {
        done <- file.rename(link, final)
        if (!done) unlink(link)
      }
    } else done <- file.rename(gen, final)
    if (done) message("- fst count table ", final, ": completed an interrupted swap (generation ",
                      basename(gen), ")")
  }
  if (!done && dir.exists(m$legacy)) {
    done <- file.rename(m$legacy, final)
    if (done) message("- fst count table ", final, ": rolled back an interrupted swap")
  }
  if (!done)
    stop("The fst count table ", final, " is in the middle of an interrupted swap, and neither the",
         " new generation (", gen, ") nor the directory it replaced (", m$legacy, ") can be put in",
         " place. Restore one of them by hand, or rebuild with countTable_fst_write().")
  unlink(marker)
  TRUE
}

# Writer lock of one region: a directory (dir.create() is atomic) holding the owner's pid and host.
# Crash-safe: a lock whose owner is gone (same host, no /proc/<pid>) or older than stale seconds
# is taken over, so a killed writer never blocks appends forever. Readers take no lock.
.ctfst_lock <- function(out_dir, region, op = "write", timeout = 600, stale = 3600) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(out_dir, paste0(".", region, ".lock"))
  me <- list(pid = Sys.getpid(), host = Sys.info()[["nodename"]], op = op,
             at = format(Sys.time(), "%Y-%m-%d %H:%M:%OS3 UTC", tz = "UTC"))
  t0 <- Sys.time(); said <- FALSE
  repeat {
    if (dir.create(lock, showWarnings = FALSE)) {
      saveRDS(me, file.path(lock, "owner.rds"))
      return(structure(list(path = lock, owner = me), class = "ctfst_lock"))
    }
    info <- tryCatch(readRDS(file.path(lock, "owner.rds")), error = function(e) NULL)
    age <- as.numeric(difftime(Sys.time(), file.mtime(lock), units = "secs"))
    same_host <- !is.null(info) && identical(as.character(info$host), as.character(me$host))
    gone <- same_host && dir.exists("/proc") && !dir.exists(file.path("/proc", info$pid))
    # no owner file yet and more than a minute old: the writer died while taking the lock
    if (gone || (is.null(info) && isTRUE(age > 60)) || isTRUE(age > stale)) {
      dead <- paste0(lock, ".stale-", .ctfst_stamp())
      if (file.rename(lock, dead)) {
        unlink(dead, recursive = TRUE)
        warning("Took over a stale fst count table lock ", lock, " (owner pid ",
                if (is.null(info)) "unknown" else info$pid, ", ", round(age), " s old)", call. = FALSE)
      }
      next
    }
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > timeout)
      stop("Another process is writing the fst count table region ", file.path(out_dir, region),
           " (lock ", lock, ", owner pid ", if (is.null(info)) "unknown" else info$pid,
           " on ", if (is.null(info)) "?" else info$host, ", ", round(age), " s old); waited ",
           timeout, " s")
    if (!said) {
      message("- waiting for the fst count table lock ", lock,
              if (!is.null(info)) paste0(" (pid ", info$pid, ", ", info$op, ")"))
      said <- TRUE
    }
    Sys.sleep(0.2)
  }
}

.ctfst_unlock <- function(lock) {
  if (is.null(lock) || !inherits(lock, "ctfst_lock")) return(invisible(FALSE))
  info <- tryCatch(readRDS(file.path(lock$path, "owner.rds")), error = function(e) NULL)
  # taken over by someone else: not ours to remove
  if (!is.null(info) && !identical(info$pid, lock$owner$pid)) return(invisible(FALSE))
  unlink(lock$path, recursive = TRUE)
  invisible(TRUE)
}

.ctfst_chunks <- function(gene_ids, chunk_size) {
  # consecutive runs of the same gene id stay in one chunk; a new chunk starts when the next gene
  # would make the chunk exceed chunk_size (a gene with more isoforms than chunk_size gets its own)
  n <- length(gene_ids)
  if (!n) return(integer())
  starts <- c(TRUE, gene_ids[-1L] != gene_ids[-n])
  run_id <- cumsum(starts)
  run_len <- tabulate(run_id)
  chunk_of_run <- integer(length(run_len))
  k <- 1L; filled <- 0L
  for (r in seq_along(run_len)) {
    if (filled > 0L && filled + run_len[r] > chunk_size) { k <- k + 1L; filled <- 0L }
    chunk_of_run[r] <- k
    filled <- filled + run_len[r]
  }
  chunk_of_run[run_id]
}

#' Write a count table as fst files for fast per-gene and per-library reads
#'
#' Stores one region of a count table (rows = transcripts, columns = libraries) in two fst
#' layouts under \code{file.path(out_dir, region)}: "gene" (libraries x transcripts, split into
#' files of at most \code{chunk_size} transcripts, isoforms of a gene in one file) for reads of a
#' few genes, and "library" (transcripts x libraries) for library subsets and whole tables.
#' Counts, row names, column names and the atomic colData columns are kept exactly; read them
#' back with \code{\link{countTable_fst}}.
#'
#' Each write (and each \code{\link{countTable_fst_append}}) builds a new generation under
#' \code{<out_dir>/.ctfst_gen/<region>/} and publishes it with a single \code{rename()} of
#' \code{<out_dir>/<region>}, the symlink every reader resolves, so a reader finds either the old
#' or the new table and never a missing one, whenever the writer dies. The generation before the
#' current one is kept (\code{keep_generations}) for readers that are still reading it, which
#' costs its disk space until the next write. A region directory written before this version (or
#' a tree copied with a tool that follows symlinks) is a plain directory: it is read as it is, and
#' the next write turns it into a generation, with a marker that a reader completes or rolls back
#' if that one swap is interrupted. One writer works on a region at a time (a lock directory whose
#' owner pid is checked, so a killed writer does not block the next one).
#'
#' Whole-number double tables are stored as integer (half the size; values unchanged) and
#' read back as double. Other doubles are stored as double. A missing count (\code{NA}) stays
#' \code{NA} on the round trip: it means "not counted", not 0, so it is left out of the
#' manifest total and counted in \code{n_missing} instead.
#'
#' The fst column names of the libraries are the Runs when they are a complete unique key
#' (column labels such as "RFP_r1" repeat in collections, and a label can even be another
#' library's Run), else unique column labels, else positional names; \code{\link{countTable_fst}}
#' resolves text identifiers by Run first and refuses ambiguous ones. A table whose Run column
#' is not a unique key is written with a warning, and those libraries can only be read by
#' position. The manifest records the size of every file and the size and mtime of the source
#' count table, and \code{\link{countTable_fst}} checks them on every read, so a truncated file
#' or an old table left by a failed rebuild is an error instead of a wrong answer.
#' @param x a SummarizedExperiment (as saved by \code{\link{countTable_regions}}), a numeric
#' matrix (rows = transcripts) or a path to a .qs / .rds file holding one
#' @param out_dir directory of the fst count tables, default
#' \code{countTable_fst_dir(<folder of x>)} when x is a path
#' @param region character(1), region name ("mrna", "cds", "leaders", "trailers" or custom)
#' @param gene_ids character or NULL: gene id of every row of x (in row order), or a named vector
#' / data.frame(tx_name, gene_id) to match by row name. Rows sharing a gene id are stored
#' together and can be read by gene. NULL: every transcript is its own gene.
#' @param chunk_size integer, maximum transcripts per file of the gene layout (default 2048)
#' @param compress integer 0-100, fst compression (default 50)
#' @param layouts which layouts to write, default both: c("gene", "library")
#' @param validate logical, default TRUE: read every written file back and compare it with the
#' values written, exactly (error on any difference)
#' @param source character or NULL, path recorded in the manifest (size and mtime)
#' @param keep_generations integer, default 2: how many generations of the region to keep (the
#' current one and, by default, the one before it, which readers that started before the swap are
#' still reading). 1 removes the old generation as soon as the new one is published.
#' @param threads integer, fst and data.table threads during the write (default 4; restored
#' afterwards; NULL keeps the current setting)
#' @return invisibly the manifest (list)
#' @family countTable
#' @export
#' @examples
#' m <- matrix(c(0L, 5L, 3L, 1L, 0L, 2L), nrow = 3,
#'             dimnames = list(c("tx1", "tx2", "tx3"), c("libA", "libB")))
#' dir <- file.path(tempdir(), "ct_fst")
#' countTable_fst_write(m, dir, "mrna", gene_ids = c("g1", "g1", "g2"))
#' countTable_fst(dir, "mrna", genes = "g1")
countTable_fst_write <- function(x, out_dir = NULL, region = "mrna", gene_ids = NULL,
                                 chunk_size = 2048L, compress = 50L, layouts = c("gene", "library"),
                                 validate = TRUE, source = if (is.character(x)) x else NULL, threads = 4L,
                                 keep_generations = 2L) {
  stopifnot(is.character(region), length(region) == 1L, nzchar(region), !grepl("[/\\\\]", region))
  layouts <- match.arg(layouts, c("gene", "library"), several.ok = TRUE)
  chunk_size <- as.integer(chunk_size); stopifnot(chunk_size >= 1L)
  if (is.null(out_dir)) {
    if (!is.character(x)) stop("out_dir is needed when x is not a path")
    out_dir <- countTable_fst_dir(dirname(x))
  }
  t0 <- proc.time()[["elapsed"]]
  if (!is.null(threads)) {
    # many short OpenMP regions (one per column): a few threads are faster than all cores on a busy host
    old_fst <- fst::threads_fst(); old_dt <- data.table::getDTthreads()
    fst::threads_fst(min(as.integer(threads), old_fst)); data.table::setDTthreads(min(as.integer(threads), old_dt))
    on.exit({ fst::threads_fst(old_fst); data.table::setDTthreads(old_dt) }, add = TRUE)
  }
  input <- .ctfst_as_matrix(x)
  m <- input$m
  source_type <- typeof(m)
  if (input$storage == "integer (from double)") storage.mode(m) <- "integer"
  n_tx <- nrow(m); n_lib <- ncol(m)
  tx_names <- rownames(m)
  if (is.null(tx_names)) tx_names <- rep(NA_character_, n_tx)
  if (!is.null(tx_names) && !anyNA(tx_names) && anyDuplicated(tx_names))
    stop("Row names (transcripts) of the count table are duplicated")
  colnames_m <- colnames(m)
  # no dimnames from here on: column slices of a matrix with row names copy the names every time
  dimnames(m) <- NULL
  # gene ids per row
  if (is.null(gene_ids)) {
    gid <- tx_names
  } else {
    by_name <- is.data.frame(gene_ids) || !is.null(names(gene_ids))
    if (by_name) {
      if (all(is.na(tx_names)))
        stop("gene_ids matched by transcript name, but the count table has no row names")
      map <- if (is.data.frame(gene_ids)) {
        stopifnot(all(c("tx_name", "gene_id") %in% names(gene_ids)))
        .ctfst_gene_map(gene_ids$tx_name, gene_ids$gene_id)
      } else .ctfst_gene_map(names(gene_ids), gene_ids)
      gid <- map$gene_id[match(tx_names, map$tx_name)]
    } else {
      if (length(gene_ids) != n_tx) stop("gene_ids must have one value per row of the count table")
      gid <- as.character(gene_ids)
    }
    unmapped <- is.na(gid) | !nzchar(gid)
    if (any(unmapped)) message("- ", sum(unmapped), " transcript(s) have no gene id in gene_ids",
                               " (each is used as its own gene)")
  }
  gid[is.na(gid) | !nzchar(gid)] <- tx_names[is.na(gid) | !nzchar(gid)]
  tx <- data.table::data.table(tx_name = tx_names, gene_id = gid,
                               fst_name = .ctfst_names(tx_names, "tx"))
  # chunks: genes in sorted order so all isoforms of a gene share a file; row order of the table kept
  ord <- order(tx$gene_id, seq_len(n_tx), method = "radix")
  chunk_vec <- integer(n_tx)
  chunk_vec[ord] <- .ctfst_chunks(tx$gene_id[ord], chunk_size)
  tx[, chunk := chunk_vec]
  libs <- data.table::data.table(colname = if (is.null(colnames_m)) rep(NA_character_, n_lib) else colnames_m)
  if (!is.null(input$cd) && ncol(input$cd)) {
    cdt <- .ctfst_atomic_table(input$cd)
    data.table::setnames(cdt, make.unique(c("colname", "fst_name", names(cdt)))[-(1:2)])
    libs <- cbind(libs, cdt)
  }
  # Run is the library key (column labels such as "RFP_r1" repeat and can even look like another
  # library's Run): the fst column names are the Runs when they are a complete unique key,
  # else unique column labels, else positional names
  run_col <- if ("Run" %in% names(libs)) as.character(libs$Run) else NULL
  run_ok <- !is.null(run_col) && length(run_col) && !anyNA(run_col) && all(nzchar(run_col)) &&
    !anyDuplicated(run_col)
  if (!is.null(run_col) && length(run_col) && !run_ok) {
    rep_runs <- unique(run_col[duplicated(run_col)])
    warning("Run is not a unique library key in this count table (",
            if (length(rep_runs)) paste0("repeated: ", paste(utils::head(rep_runs, 5), collapse = ", "))
            else "missing or empty values",
            "): those libraries can only be read by position", call. = FALSE)
  }
  lib_fst <- if (run_ok) run_col else
    if (!is.null(colnames_m) && !anyNA(colnames_m) && all(nzchar(colnames_m)) &&
        !anyDuplicated(colnames_m)) colnames_m else NULL
  lib_names <- if (is.null(lib_fst)) .ctfst_names(character(n_lib), "lib") else .ctfst_names(lib_fst, "lib")
  libs[, fst_name := lib_names]
  data.table::setcolorder(libs, c("colname", "fst_name"))

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  final <- file.path(out_dir, region)
  # one writer per region: a second write or append waits instead of racing this one
  lock <- .ctfst_lock(out_dir, region, op = "write")
  on.exit(.ctfst_unlock(lock), add = TRUE)
  tmp <- .ctfst_build_dir(out_dir, region)
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE), add = TRUE)
  fst::write_fst(tx, file.path(tmp, "transcripts.fst"), compress = compress)
  fst::write_fst(libs, file.path(tmp, "libraries.fst"), compress = compress)
  n_chunks <- if (n_tx) max(chunk_vec) else 0L
  if ("library" %in% layouts) {
    d <- data.table::as.data.table(m)
    data.table::setnames(d, libs$fst_name)
    fst::write_fst(d, file.path(tmp, "by_library.fst"), compress = compress)
    if (validate && !identical(as.list(fst::read_fst(file.path(tmp, "by_library.fst"))), as.list(d)))
      stop("Read-back of the library layout differs from the table")
    rm(d)
  }
  if ("gene" %in% layouts) {
    dir.create(file.path(tmp, "by_gene"))
    rows_by_chunk <- split(seq_len(n_tx), chunk_vec)
    for (k in names(rows_by_chunk)) {
      rows <- rows_by_chunk[[k]]
      d <- data.table::as.data.table(t(m[rows, , drop = FALSE]))
      data.table::setnames(d, tx$fst_name[rows])
      part <- file.path(tmp, "by_gene", .ctfst_part(as.integer(k)))
      fst::write_fst(d, part, compress = compress)
      if (validate && !identical(as.list(fst::read_fst(part)), as.list(d)))
        stop("Read-back of the gene layout differs from the table (", basename(part), ")")
    }
  }
  src <- if (!is.null(source) && file.exists(source)) {
    info <- file.info(source)
    list(path = normalizePath(source), size = as.numeric(info$size), mtime = as.numeric(info$mtime))
  }
  manifest <- list(format = "ORFik countTable_fst", version = countTable_fst_version(), region = region,
                   n_transcripts = n_tx, n_libraries = n_lib, storage = input$storage,
                   type = typeof(m), source_type = source_type, layouts = layouts, chunk_size = chunk_size, n_chunks = n_chunks,
                   compress = compress, has_gene_ids = !is.null(gene_ids), source = src,
                   # NA is a missing count, not a zero: it is kept as NA, left out of the total
                   # and counted here
                   total = sum(colSums(m, na.rm = TRUE)), n_missing = sum(is.na(m)),
                   run_key = run_ok, built_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"),
                   orfik_version = as.character(utils::packageVersion("ORFik")),
                   seconds_write = proc.time()[["elapsed"]] - t0)
  # validate: every file was read back right after writing and compared with what was written
  manifest$validated <- isTRUE(validate)
  # size, full md5 and head/tail fingerprint of every file: a truncated or half-written file (an
  # interrupted append, a killed copy) and a file replaced by another of the same size (another
  # table, another generation) are then errors on read instead of a wrong answer
  manifest$fp_blocks <- .CTFST_FP
  manifest$files <- .ctfst_file_digests(tmp)
  manifest$keep_generations <- as.integer(keep_generations)
  saveRDS(manifest, file.path(tmp, "manifest.rds"))
  .ctfst_publish(tmp, out_dir, region, keep = keep_generations)
  invisible(manifest)
}

.ctfst_part <- function(k) sprintf("part%05d.fst", k)

# How much of a file the fingerprint covers: the fst header (format, column names) and the first
# compressed blocks are at the start, the last column block at the end
.CTFST_FP <- c(head = 262144, tail = 65536)

# md5 of the start and the end of a file. A file that was replaced by another of the same size
# (another table, another generation of this one) differs in its header or its first data block,
# so this catches it for the price of reading a few hundred kB; a file that fits in the two
# blocks is hashed whole. What it cannot see: a same-size change strictly between the blocks.
.ctfst_fingerprint <- function(path, blocks = .CTFST_FP) {
  size <- file.size(path)
  if (is.na(size)) return(NA_character_)
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  n_head <- min(size, blocks[["head"]])
  b <- readBin(con, "raw", n = n_head)
  if (size > n_head) {
    from <- max(n_head, size - blocks[["tail"]])
    seek(con, where = from, origin = "start", rw = "read")
    b <- c(b, readBin(con, "raw", n = size - from))
  }
  digest::digest(b, algo = "md5", serialize = FALSE)
}

# Every file of a region directory (manifest excluded) with its size, full md5 and fingerprint
.ctfst_file_digests <- function(d, full = TRUE) {
  files <- sort(setdiff(list.files(d, recursive = TRUE), "manifest.rds"))
  paths <- file.path(d, files)
  data.frame(file = files, size = as.numeric(file.size(paths)),
             md5 = if (full && length(files)) unname(tools::md5sum(paths)) else rep(NA_character_, length(files)),
             fp = vapply(paths, .ctfst_fingerprint, character(1), USE.NAMES = FALSE),
             stringsAsFactors = FALSE)
}

# The files table of a manifest, with the columns older manifests do not have
.ctfst_files_table <- function(man) {
  files <- man[["files"]]
  if (is.null(files) || !nrow(files)) return(NULL)
  for (col in c("md5", "fp")) if (is.null(files[[col]])) files[[col]] <- NA_character_
  files
}

# One file of a region directory, checked against the manifest before it is read: its size
# always, and its content unless integrity = "size" ("fingerprint": md5 of the first and last
# blocks, the default; "full": md5 of the whole file)
.ctfst_file <- function(d, idx, rel, integrity = "fingerprint") {
  f <- file.path(d, rel)
  files <- idx$files
  i <- if (is.null(files)) NA_integer_ else match(rel, files$file)
  if (is.na(i)) return(f)
  size <- file.size(f)
  if (!isTRUE(size == files$size[i]))
    stop("The fst count table file ", f, " is incomplete or changed since it was written",
         " (", size, " bytes, manifest says ", files$size[i],
         "): rebuild the table with countTable_fst_write()")
  if (identical(integrity, "size")) return(f)
  want <- if (identical(integrity, "full")) files$md5[i] else files$fp[i]
  if (is.na(want)) return(f)   # written before these were recorded: size is all there is
  got <- if (identical(integrity, "full")) unname(tools::md5sum(f)) else
    .ctfst_fingerprint(f, idx$fp_blocks)
  if (!identical(got, want))
    stop("The fst count table file ", f, " holds other data than the file that was written",
         " (same size ", size, ", ", integrity, " ", got, " instead of ", want, "): a file of",
         " another table or another generation was put in its place. Rebuild the table with",
         " countTable_fst_write(), or restore the file.")
  f
}

# A region directory must match its manifest: region, dimensions, files (an old file left by a
# failed rebuild, a truncated file or a renamed directory is an error, never a wrong answer).
# integrity: "size" (default here, one stat per file), "fingerprint" or "full" also hash them.
.ctfst_check_dir <- function(d, region, man, tx, libs, integrity = "size") {
  if (!is.null(man[["region"]]) && !identical(as.character(man[["region"]]), as.character(region)))
    stop("The fst count table in ", d, " was written for region '", man$region,
         "': directory and manifest disagree, rebuild it with countTable_fst_write()")
  if (!identical(as.integer(man$n_transcripts), nrow(tx)) ||
      !identical(as.integer(man$n_libraries), nrow(libs)))
    stop("The fst count table in ", d, " does not match its manifest (manifest ",
         man$n_transcripts, " x ", man$n_libraries, ", index ", nrow(tx), " x ", nrow(libs),
         "): rebuild it with countTable_fst_write()")
  files <- .ctfst_files_table(man)
  if (!is.null(files)) {
    have <- file.size(file.path(d, files$file))
    bad <- is.na(have) | have != files$size
    if (any(bad))
      stop("The fst count table in ", d, " is incomplete or changed since it was written (",
           paste(utils::head(files$file[bad], 3L), collapse = ", "),
           "): rebuild it with countTable_fst_write()")
    if (!identical(integrity, "size")) {
      idx <- list(files = files, fp_blocks = if (is.null(man[["fp_blocks"]])) .CTFST_FP else man[["fp_blocks"]])
      for (rel in files$file) .ctfst_file(d, idx, rel, integrity)
    }
    extra <- setdiff(sort(setdiff(list.files(d, recursive = TRUE), "manifest.rds")), files$file)
    if (length(extra))
      warning("The fst count table in ", d, " has files that its manifest does not list (",
              paste(utils::head(extra, 3L), collapse = ", "), ")", call. = FALSE)
  }
  if (isTRUE(man[["requires_fst_fork"]]) && !.ctfst_fork_available())
    stop("Libraries were appended to the fst count table in ", d,
         ", which needs the fst fork (append_rows_fst / append_columns_fst) to be read")
  invisible(TRUE)
}

# Is the table older than the count table it was built from? (a rebuild that failed leaves the
# old files in place, and a caller would read them as current)
.ctfst_check_source <- function(d, man, allow_stale = FALSE) {
  # [["..."]]: man$source would partially match man$source_type
  src <- man[["source"]]
  if (is.null(src) || is.null(src$path) || !nzchar(src$path) || !file.exists(src$path))
    return(invisible(FALSE))
  info <- file.info(src$path)
  if (isTRUE(as.numeric(info$size) == as.numeric(src$size)) &&
      isTRUE(abs(as.numeric(info$mtime) - as.numeric(src$mtime)) < 1e-3)) return(invisible(FALSE))
  msg <- paste0("The fst count table in ", d, " is stale: its source ", src$path,
                " changed after the table was written (size ", src$size, " -> ", info$size,
                ", mtime ", format(as.POSIXct(src$mtime, origin = "1970-01-01", tz = "UTC"), tz = "UTC"),
                " -> ", format(info$mtime, tz = "UTC"),
                "). Rebuild it with countTable_fst_write() / countTable_fst_regions(),",
                " or read it anyway with allow_stale = TRUE.")
  if (isTRUE(allow_stale)) { warning(msg, call. = FALSE); return(invisible(TRUE)) }
  stop(msg)
}

#' Convert the count tables of a folder (QC_STATS) to fst
#'
#' Calls \code{\link{countTable_fst_write}} for every \code{countTable_<region>.qs} (or .rds)
#' of the folder.
#' @param df an ORFik \code{\link{experiment}} or a folder with countTable_<region>.qs files
#' @param regions regions to convert, default the four standard ones that exist
#' @param out_dir output directory, default \code{countTable_fst_dir(df)}
#' @param gene_ids see \code{\link{countTable_fst_write}}; default for an experiment: gene ids
#' of the transcripts from its optimized transcript lengths (\code{data.frame(tx_name, gene_id)}),
#' else NULL
#' @param ... further arguments to \code{\link{countTable_fst_write}}
#' @return invisibly a list of manifests, one per region
#' @family countTable
#' @export
#' @examples
#' df <- ORFik.template.experiment()
#' # countTable_regions(df) # make the qs tables first
#' # countTable_fst_regions(df)
countTable_fst_regions <- function(df, regions = c("mrna", "leaders", "cds", "trailers"),
                                   out_dir = countTable_fst_dir(df), gene_ids = NULL, ...) {
  folder <- if (is(df, "experiment")) QCfolder(df) else df
  if (is.null(gene_ids) && is(df, "experiment")) {
    gene_ids <- tryCatch(as.data.frame(optimizedTranscriptLengths(df, TRUE, TRUE))[, c("tx_name", "gene_id")],
                         error = function(e) NULL)
  }
  out <- list()
  for (region in regions) {
    f <- file.path(folder, paste0("countTable_", region, c(".qs", ".rds")))
    f <- f[file.exists(f)]
    if (!length(f)) { message("No count table for region ", region, " in ", folder); next }
    message("- fst count table: ", region)
    out[[region]] <- countTable_fst_write(f[1], out_dir, region, gene_ids = gene_ids, ...)
  }
  invisible(out)
}

.ctfst_region_dir <- function(path, region) {
  if (is(path, "experiment")) path <- countTable_fst_dir(path)
  stopifnot(is.character(path), length(path) == 1L)
  # the second root: a QC folder given instead of the fst directory
  for (root in c(path, file.path(path, "countTable_fst"))) {
    d <- file.path(root, region)
    if (file.exists(file.path(d, "manifest.rds"))) return(d)
    # a swap over a plain directory that died between its two renames: finish it or roll it back,
    # so the region is never missing for good (see .ctfst_publish)
    if (.ctfst_recover_swap(root, region) && file.exists(file.path(d, "manifest.rds"))) return(d)
  }
  stop("No fst count table for region '", region, "' in ", path, " (countTable_fst_write())")
}

# Index tables of a region directory, cached per generation + manifest mtime + size
.ctfst_index <- function(d) {
  region <- basename(d)
  root <- normalizePath(dirname(d), mustWork = FALSE)
  # the generation this region entry resolves to now: every file of one read then comes from the
  # same generation, so a swap during a read cannot mix two of them
  data_dir <- normalizePath(d, mustWork = TRUE)
  mf <- file.path(data_dir, "manifest.rds")
  info <- file.info(mf)
  key <- paste(root, region, data_dir, as.numeric(info$mtime), info$size, sep = "\x1f")
  hit <- .ctfst_cache[[key]]
  if (!is.null(hit)) return(hit)
  man <- readRDS(mf)
  if (!identical(man$format, "ORFik countTable_fst") || man$version > countTable_fst_version())
    stop("Unsupported fst count table format in ", d, " (version ", man$version, ")")
  val <- new.env(parent = emptyenv())
  val$dir <- data_dir; val$region <- region; val$manifest <- man
  # expected size, md5 and head/tail fingerprint of every file, checked again when the file is
  # opened (a file truncated or replaced during a session, by an interrupted append, a killed copy
  # or a same-size file of another table, must not be read as if it were the one that was written)
  val$files <- .ctfst_files_table(man)
  val$fp_blocks <- if (is.null(man[["fp_blocks"]])) .CTFST_FP else man[["fp_blocks"]]
  # the two index files are small: their content is verified whole, once per generation
  tx <- fst::read_fst(.ctfst_file(data_dir, val, "transcripts.fst"), as.data.table = TRUE)
  libs <- fst::read_fst(.ctfst_file(data_dir, val, "libraries.fst"), as.data.table = TRUE)
  .ctfst_check_dir(data_dir, region, man, tx, libs)
  val$tx <- tx; val$libs <- libs
  val$tx_pos <- stats::setNames(seq_len(nrow(tx)), tx$tx_name)
  val$gene_rows <- NULL  # split by gene on the first query of many genes (~0.2 s for 100k rows)
  # one entry per region: drop older keys of the same region (older generations included)
  prefix <- paste(root, region, "", sep = "\x1f")
  for (k in ls(.ctfst_cache)) if (startsWith(k, prefix)) rm(list = k, envir = .ctfst_cache)
  assign(key, val, envir = .ctfst_cache)
  val
}

# Library positions from positions, a logical mask or identifiers.
#
# Identifiers are resolved by Run first, then by fst column name, then by column label, and an
# identifier must name exactly one library: a repeated Run, a repeated label, or a string that is
# one library's Run and another library's label is an error naming them, never a guess (reading
# the wrong library silently is the worst failure this format can have).
.ctfst_lib_rows <- function(libraries, libs) {
  if (is.null(libraries)) return(NULL)
  n <- nrow(libs)
  if (is.logical(libraries)) {
    if (anyNA(libraries)) stop("A logical library selection must not contain NA")
    if (length(libraries) != n)
      stop("A logical library selection must have one value per library (", length(libraries),
           " given, the table has ", n, ")")
    return(base::which(libraries))
  }
  if (is.numeric(libraries)) {
    libraries <- as.integer(libraries)
    if (anyNA(libraries) || any(libraries < 1L | libraries > n)) stop("Library positions out of range")
    return(libraries)
  }
  ids <- as.character(libraries)
  # an empty selection is an empty result, like an empty gene selection (see countTable_fst)
  if (!length(ids)) return(integer())
  if (anyNA(ids) || !all(nzchar(ids))) stop("Library identifiers must not be NA or empty")
  keys <- intersect(c("Run", "fst_name", "colname"), names(libs))
  label <- c(Run = "Run", fst_name = "fst name", colname = "column label")
  cols <- lapply(keys, function(k) as.character(libs[[k]]))
  names(cols) <- keys
  # vectorised (a selection can be every library of a collection): the first library each key
  # matches, and how many libraries each key matches
  first <- lapply(cols, function(v) match(ids, v))
  times <- lapply(cols, function(v) tabulate(match(v, ids), length(ids)))
  rows <- Reduce(function(a, b) ifelse(is.na(a), b, a), first)
  # more than one library behind an identifier: one key matching twice, or two keys disagreeing
  amb <- Reduce(function(a, b) a | b, lapply(times, function(nk) nk > 1L)) |
    Reduce(function(a, b) a | b, lapply(first, function(f) !is.na(f) & !is.na(rows) & f != rows))
  not_found <- ids[is.na(rows)]
  if (any(amb)) {
    where <- vapply(utils::head(base::which(amb), 5L), function(i) {
      hit <- vapply(keys, function(k) {
        p <- base::which(cols[[k]] == ids[i])
        if (length(p)) paste0(label[[k]], " of library ", paste(p, collapse = "/")) else NA_character_
      }, character(1))
      paste0("'", ids[i], "' = ", paste(hit[!is.na(hit)], collapse = ", "))
    }, character(1))
    stop("Ambiguous library identifier(s), they name more than one library: ",
         paste(where, collapse = "; "), ". Select those libraries by position.")
  }
  if (length(not_found))
    stop("Libraries not found (by Run, fst name or column label): ",
         paste(utils::head(not_found, 5L), collapse = ", "))
  rows
}

.ctfst_tx_rows <- function(transcripts, genes, idx) {
  rows <- NULL
  if (!is.null(genes)) {
    genes <- as.character(genes)
    if (length(genes) > 50L) {
      if (is.null(idx$gene_rows)) idx$gene_rows <- split(seq_len(nrow(idx$tx)), idx$tx$gene_id)
      found <- genes %in% names(idx$gene_rows)
      rows <- as.integer(unlist(idx$gene_rows[genes[found]], use.names = FALSE))
    } else {
      # a few genes: one scan each is faster than splitting the whole index
      gid <- idx$tx$gene_id
      hits <- lapply(genes, function(g) base::which(gid == g))  # base: BiocGenerics::which is an S4 generic
      found <- lengths(hits) > 0L
      rows <- as.integer(unlist(hits, use.names = FALSE))
    }
    if (!all(found)) warning(sum(!found), " gene(s) not in the table: ",
                             paste(utils::head(genes[!found], 5), collapse = ", "), call. = FALSE)
  }
  if (!is.null(transcripts)) {
    if (is.numeric(transcripts)) {
      r <- as.integer(transcripts)
      if (anyNA(r) || any(r < 1L | r > nrow(idx$tx))) stop("Transcript positions out of range")
    } else {
      r <- unname(idx$tx_pos[as.character(transcripts)])
      if (anyNA(r)) warning(sum(is.na(r)), " transcript(s) not in the table: ",
                            paste(utils::head(as.character(transcripts)[is.na(r)], 5), collapse = ", "), call. = FALSE)
      r <- r[!is.na(r)]
    }
    rows <- c(rows, r)
  }
  rows
}

# transcripts x libraries matrix from the library layout
.ctfst_read_library <- function(idx, rows, lib_rows, integrity = "fingerprint") {
  d <- idx$dir; man <- idx$manifest; libs <- idx$libs; tx <- idx$tx
  cols <- if (is.null(lib_rows)) libs$fst_name else libs$fst_name[lib_rows]
  # an empty selection of libraries is an empty result (no columns), not an error
  if (!length(cols)) return(matrix(vector(man$type, 0L),
                                   if (is.null(rows)) nrow(tx) else length(rows), 0L))
  if (!is.null(rows) && length(rows)) {
    from <- min(rows); to <- max(rows)
    x <- fst::read_fst(.ctfst_file(d, idx, "by_library.fst", integrity), columns = cols, from = from, to = to)
    m <- matrix(unlist(x, use.names = FALSE), nrow = to - from + 1L, ncol = length(cols))
    if (!identical(rows, seq.int(from, to))) m <- m[rows - from + 1L, , drop = FALSE]
  } else if (!is.null(rows)) {
    m <- matrix(vector(man$type, 0L), 0L, length(cols))
  } else {
    x <- fst::read_fst(.ctfst_file(d, idx, "by_library.fst", integrity), columns = cols)
    m <- matrix(unlist(x, use.names = FALSE), nrow = nrow(x), ncol = length(cols))
  }
  dimnames(m) <- NULL
  m
}

# transcripts x libraries matrix from the gene layout
.ctfst_read_gene <- function(idx, rows, lib_rows, integrity = "fingerprint") {
  d <- idx$dir; man <- idx$manifest; libs <- idx$libs; tx <- idx$tx
  n_lib <- if (is.null(lib_rows)) nrow(libs) else length(lib_rows)
  # empty selections (no transcripts, no libraries) are empty results, not errors
  if (!length(rows) || !n_lib) return(matrix(vector(man$type, 0L), length(rows), n_lib))
  by_chunk <- split(seq_along(rows), tx$chunk[rows])
  pos <- vector("list", length(by_chunk))
  parts <- vector("list", length(by_chunk))
  for (i in seq_along(by_chunk)) {
    p <- by_chunk[[i]]
    cols <- unique(tx$fst_name[rows[p]])
    x <- fst::read_fst(.ctfst_file(d, idx, file.path("by_gene", .ctfst_part(as.integer(names(by_chunk)[i]))),
                                    integrity), columns = cols)
    if (!is.null(lib_rows)) x <- x[lib_rows, , drop = FALSE]
    parts[[i]] <- x[match(tx$fst_name[rows[p]], cols)]   # libraries x transcripts (data.frame columns)
    pos[[i]] <- p
  }
  # columns of all chunks in one list, put in query order, one matrix + one transpose
  cols <- unlist(lapply(parts, unclass), recursive = FALSE, use.names = FALSE)
  cols <- cols[order(unlist(pos, use.names = FALSE))]
  t(matrix(unlist(cols, use.names = FALSE), nrow = n_lib, ncol = length(rows)))
}

#' Read counts from fst count tables
#'
#' Reads a few genes / transcripts (all or some libraries) from the gene layout, and library
#' subsets or whole tables from the library layout of \code{\link{countTable_fst_write}}.
#' Values, row and column names equal the source count table exactly.
#'
#' Libraries given as text are resolved by Run first, then by fst column name, then by column
#' label. An identifier that names more than one library (a repeated Run, a repeated label, or a
#' string that is one library's Run and another library's label) is an error naming them: use
#' positions for those. An empty selection is an empty result, never an error: no transcripts
#' gives 0 rows, no libraries gives 0 columns (also for \code{character(0)}, \code{integer(0)}
#' and an all-FALSE mask; \code{type = "data.table"} of a selection without libraries has no
#' columns and therefore no rows). A missing count is \code{NA} and stays \code{NA}; it is not 0 and it
#' is not part of the manifest total. An unknown transcript or gene warns and is left out (as
#' before), while an unknown library identifier is an error, because a dropped library would
#' silently shift the columns the caller asked for. The table is checked against its manifest on every read
#' (region, dimensions, file sizes, the content of every file that is opened, see
#' \code{integrity}, and the mtime/size of the count table it was built from).
#' @param path the fst count table directory (\code{countTable_fst_dir()}), a QC folder holding
#' one, or an ORFik \code{\link{experiment}}
#' @param region character(1), default "mrna"
#' @param genes character or NULL, gene ids (all their transcripts, see gene_ids of the writer)
#' @param transcripts character (transcript names) or integer (row positions) or NULL
#' @param libraries NULL (all), integer positions, logical, or character (fst names, Runs or
#' unique column names)
#' @param type "matrix" (default, rows = transcripts, columns = libraries), "data.table" (like
#' \code{countTable(type = "count")}: one column per library, no row names), "long"
#' (data.table tx_name, gene_id, library, count: one row per transcript and library) or
#' "summarized" (SummarizedExperiment with the stored colData, no rowRanges)
#' @param layout "auto" (default): gene layout for up to \code{gene_layout_max} transcripts,
#' else library layout; or "gene" / "library"
#' @param gene_layout_max integer, default 2000
#' @param allow_stale logical, default FALSE: a table whose source count table changed after it
#' was written (a rebuild that failed left the old files in place) is an error; TRUE warns instead
#' @param integrity how much of every file that is opened is checked against the manifest:
#' "fingerprint" (default, md5 of the first and last blocks of the file: catches a file replaced
#' by one of the same size, e.g. a file of another table or another generation), "size" (the file
#' size only, cheapest) or "full" (md5 of the whole file). Set another default with
#' \code{options(ORFik.ctfst_integrity = ...)}; \code{\link{countTable_fst_verify}} checks every
#' file of a table at once.
#' @param threads integer or NULL, fst threads during the read (restored afterwards). NULL
#' (default): 4 for the gene layout (many small columns: few threads are faster), all fst
#' threads for the library layout (large columns: decompression scales)
#' @return see type. Rows in query order (genes: their transcripts in table order), all rows when
#' no genes / transcripts are given.
#' @family countTable
#' @export
#' @examples
#' m <- matrix(c(0L, 5L, 3L, 1L, 0L, 2L), nrow = 3,
#'             dimnames = list(c("tx1", "tx2", "tx3"), c("libA", "libB")))
#' dir <- file.path(tempdir(), "ct_fst_read")
#' countTable_fst_write(m, dir, "cds", gene_ids = c("g1", "g1", "g2"))
#' countTable_fst(dir, "cds", genes = "g2")
#' countTable_fst(dir, "cds", libraries = "libB", type = "long")
countTable_fst <- function(path, region = "mrna", genes = NULL, transcripts = NULL, libraries = NULL,
                           type = c("matrix", "data.table", "long", "summarized"),
                           layout = c("auto", "gene", "library"), gene_layout_max = 2000L,
                           threads = NULL, allow_stale = FALSE,
                           integrity = getOption("ORFik.ctfst_integrity", "fingerprint")) {
  type <- match.arg(type); layout <- match.arg(layout)
  integrity <- match.arg(integrity, c("fingerprint", "size", "full"))
  d <- .ctfst_region_dir(path, region)
  idx <- .ctfst_index(d)
  man <- idx$manifest
  .ctfst_check_source(d, man, allow_stale)
  rows <- .ctfst_tx_rows(transcripts, genes, idx)
  lib_rows <- .ctfst_lib_rows(libraries, idx$libs)
  if (layout == "auto") {
    layout <- if (!is.null(rows) && length(rows) <= gene_layout_max && "gene" %in% man$layouts) "gene" else
      if ("library" %in% man$layouts) "library" else "gene"
  }
  if (!layout %in% man$layouts) stop("Layout '", layout, "' was not written for ", d)
  if (is.null(threads)) threads <- if (layout == "gene") 4L else fst::threads_fst()
  old <- fst::threads_fst(); fst::threads_fst(min(as.integer(threads), old))
  on.exit(fst::threads_fst(old), add = TRUE)
  m <- if (layout == "gene") {
    .ctfst_read_gene(idx, if (is.null(rows)) seq_len(nrow(idx$tx)) else rows, lib_rows, integrity)
  } else .ctfst_read_library(idx, rows, lib_rows, integrity)
  # whole-number doubles are stored as integer: return the type of the source table (exact)
  if (identical(man$source_type, "double") && is.integer(m)) storage.mode(m) <- "double"
  r <- if (is.null(rows)) seq_len(nrow(idx$tx)) else rows
  lr <- if (is.null(lib_rows)) seq_len(nrow(idx$libs)) else lib_rows
  rn <- idx$tx$tx_name[r]; cn <- idx$libs$colname[lr]
  dimnames(m) <- list(if (anyNA(rn)) NULL else rn, if (anyNA(cn)) NULL else cn)
  if (type == "matrix") return(m)
  if (type == "data.table") return(data.table::as.data.table(m))
  if (type == "long") {
    return(data.table::data.table(tx_name = rep(idx$tx$tx_name[r], times = length(lr)),
                                  gene_id = rep(idx$tx$gene_id[r], times = length(lr)),
                                  library = rep(idx$libs$fst_name[lr], each = length(r)),
                                  count = as.vector(m)))
  }
  cd <- as.data.frame(idx$libs[lr, setdiff(names(idx$libs), c("colname", "fst_name")), with = FALSE])
  if (!ncol(cd)) cd <- S4Vectors::DataFrame(row.names = colnames(m)) else {
    cd <- S4Vectors::DataFrame(cd, check.names = FALSE)
    if (!is.null(colnames(m)) && !anyDuplicated(colnames(m))) rownames(cd) <- colnames(m)
  }
  SummarizedExperiment::SummarizedExperiment(assays = list(counts = m), colData = cd)
}

#' Index of an fst count table: transcripts, libraries, manifest
#' @inheritParams countTable_fst
#' @param what "transcripts" (tx_name, gene_id, chunk, fst_name), "libraries" (colname, fst_name,
#' colData columns) or "manifest"
#' @param allow_stale logical, default TRUE here (the index is what you inspect a stale table
#' with): FALSE errors when the source count table changed after the fst table was written
#' @return data.table or list (manifest)
#' @family countTable
#' @export
#' @examples
#' m <- matrix(1:6, nrow = 3, dimnames = list(paste0("tx", 1:3), c("a", "b")))
#' dir <- file.path(tempdir(), "ct_fst_index")
#' countTable_fst_write(m, dir, "mrna")
#' countTable_fst_index(dir, "mrna", "libraries")
countTable_fst_index <- function(path, region = "mrna", what = c("transcripts", "libraries", "manifest"),
                                 allow_stale = TRUE) {
  what <- match.arg(what)
  d <- .ctfst_region_dir(path, region)
  idx <- .ctfst_index(d)
  .ctfst_check_source(d, idx$manifest, allow_stale)
  switch(what, transcripts = data.table::copy(idx$tx), libraries = data.table::copy(idx$libs),
         manifest = idx$manifest)
}

# The key an append identifies libraries by: Run when either side has a Run column, else the
# column label. It must be a complete unique key on BOTH sides, else the append is refused naming
# the offending rows: when some libraries have a Run and others do not, no key is total, so a
# library that the table already has can slip past the duplicate check (and a repeated Run makes
# those libraries unreadable by Run afterwards).
.ctfst_append_key <- function(libs, new) {
  use_run <- "Run" %in% names(libs) || "Run" %in% names(new)
  what <- if (use_run) "Run" else "column name"
  pull <- function(t) {
    v <- if (use_run) t[["Run"]] else t[["colname"]]
    if (is.null(v)) rep(NA_character_, nrow(t)) else as.character(v)
  }
  key_old <- pull(libs); key_new <- pull(new)
  faults <- function(k, side) {
    msgs <- character()
    miss <- base::which(is.na(k) | !nzchar(k))
    if (length(miss))
      msgs <- c(msgs, paste0(length(miss), " of the ", side, " have no ", what, " (row(s) ",
                             paste(utils::head(miss, 10L), collapse = ", "),
                             if (length(miss) > 10L) ", ...", ")"))
    reps <- unique(k[duplicated(k) & !is.na(k) & nzchar(k)])
    if (length(reps))
      msgs <- c(msgs, vapply(utils::head(reps, 5L), function(v)
        paste0(side, " repeat ", what, " '", v, "' (row(s) ",
               paste(base::which(k == v), collapse = ", "), ")"), character(1)))
    msgs
  }
  bad <- c(faults(key_old, "libraries of the table"), faults(key_new, "new libraries"))
  if (length(bad))
    stop("The ", what, " column is not a complete unique key over the table and the new libraries,",
         " so an append cannot tell whether a library is already in the table: ",
         paste(bad, collapse = "; "), ". Give every library a ", what,
         " and rebuild the table with countTable_fst_write() if its own ", what,
         " column is incomplete.")
  clash <- base::which(key_new %in% key_old)
  if (length(clash)) {
    shown <- utils::head(clash, 5L)
    stop("The fst count table already has ", length(clash), " of these libraries (",
         paste(vapply(shown, function(i) paste0(what, " ", key_new[i], ": new row ", i,
                      " = library ", match(key_new[i], key_old)), character(1)), collapse = ", "),
         if (length(clash) > 5L) ", ..." else "",
         "): appending them again would duplicate columns. Rebuild with countTable_fst_write()",
         " to replace libraries.")
  }
  list(what = what, use_run = use_run, key_new = key_new, key_old = key_old)
}

#' Add libraries to an fst count table
#'
#' Appends columns to the library layout and rows to every file of the gene layout, so a new
#' study does not rewrite the table from the counts. Needs the fst fork
#' (\code{fst::append_rows_fst}, \code{fst::append_columns_fst}); appended files are read by
#' that fork only, and the manifest records that.
#'
#' The append is atomic: the region directory is copied to a new generation, the new libraries are
#' appended there, read back and compared with the input, and the generation is then published
#' with a single rename (see \code{\link{countTable_fst_write}}). An interrupted or failed append
#' leaves the old generation in place, unchanged and readable (fst writes the header after the
#' data, so appending in place can leave a torn file). One writer works on a region at a time
#' (a lock directory whose owner is checked, so a killed writer does not block the next one).
#'
#' Libraries that the table already has are refused: appending the same library twice would
#' duplicate a column. The identifier is the Run when either side has a Run column, else the
#' column label, and it must be a complete unique key over the table and the new libraries
#' together - an append where only some libraries have a Run is refused naming the rows, because
#' no key would then cover every library.
#' @inheritParams countTable_fst_write
#' @param path fst count table directory (as for \code{\link{countTable_fst}})
#' @param x SummarizedExperiment / matrix / path of the new libraries (rows = the table's
#' transcripts, any order)
#' @param validate logical, default TRUE: read the appended libraries back from both layouts and
#' compare them with the values given, before the new generation is published
#' @return invisibly the updated manifest
#' @family countTable
#' @export
#' @examples
#' if (all(c("append_rows_fst", "append_columns_fst") %in% getNamespaceExports("fst"))) {
#'   m <- matrix(1:6, nrow = 3, dimnames = list(paste0("tx", 1:3), c("a", "b")))
#'   dir <- file.path(tempdir(), "ct_fst_append")
#'   countTable_fst_write(m, dir, "mrna")
#'   countTable_fst_append(dir, "mrna", matrix(7:9, 3, dimnames = list(paste0("tx", 1:3), "c")))
#'   countTable_fst(dir, "mrna")
#' }
countTable_fst_append <- function(path, region = "mrna", x, compress = NULL, validate = TRUE,
                                  keep_generations = 2L) {
  if (!.ctfst_fork_available())
    stop("countTable_fst_append() needs the fst fork with append_rows_fst() and append_columns_fst()")
  d <- .ctfst_region_dir(path, region)
  out_dir <- dirname(d); region <- basename(d)
  # one writer per region: two appends at once would both build on the old table and the second
  # publish would drop the first one's libraries
  lock <- .ctfst_lock(out_dir, region, op = "append")
  on.exit(.ctfst_unlock(lock), add = TRUE)
  d <- .ctfst_region_dir(out_dir, region)   # another writer may have published while we waited
  idx <- .ctfst_index(d)
  man <- idx$manifest
  .ctfst_check_dir(idx$dir, idx$region, man, idx$tx, idx$libs)
  .ctfst_check_source(idx$dir, man, allow_stale = FALSE)
  if (is.null(compress)) compress <- man$compress
  input <- .ctfst_as_matrix(x)
  m <- input$m
  if (is.null(rownames(m)) || anyNA(idx$tx$tx_name)) stop("Appending needs transcript names in both tables")
  pos <- match(idx$tx$tx_name, rownames(m))
  if (anyNA(pos) || nrow(m) != nrow(idx$tx)) stop("The new libraries must have exactly the table's transcripts")
  m <- m[pos, , drop = FALSE]
  if (identical(man$type, "integer")) {
    if (is.double(m) && !all(is.na(m) | (m == round(m) & abs(m) <= .Machine$integer.max)))
      stop("The table stores integers; the new libraries are not whole numbers")
    storage.mode(m) <- "integer"
  } else storage.mode(m) <- "double"
  new <- data.table::data.table(colname = if (is.null(colnames(m))) rep(NA_character_, ncol(m)) else colnames(m))
  if (!is.null(input$cd) && ncol(input$cd)) new <- cbind(new, .ctfst_atomic_table(input$cd))
  # the same library must never be appended twice (that would duplicate a column), and the key
  # must be complete on both sides or the check is not total
  key <- .ctfst_append_key(idx$libs, new)
  # fst column names: the key, else the column label, else positional, never an existing name
  cand <- NULL
  for (try_name in list(key$key_new, as.character(new$colname))) {
    if (!is.null(try_name) && !anyNA(try_name) && all(nzchar(try_name)) &&
        !anyDuplicated(c(as.character(idx$libs$fst_name), try_name))) { cand <- try_name; break }
  }
  if (is.null(cand)) {
    width <- max(5L, nchar(nrow(idx$libs) + ncol(m)))
    cand <- sprintf(paste0("lib%0", width, "d"), nrow(idx$libs) + seq_len(ncol(m)))
    if (any(cand %in% idx$libs$fst_name)) stop("Cannot make unique fst names for the new libraries")
  }
  new[, fst_name := cand]
  libs <- data.table::rbindlist(list(idx$libs, new), use.names = TRUE, fill = TRUE)
  mm <- m; dimnames(mm) <- NULL
  new_rows <- nrow(idx$libs) + seq_len(ncol(m))
  # a new generation, published with one rename at the end: an interrupted append leaves the old
  # generation untouched and readable
  tmp <- .ctfst_build_dir(out_dir, region)
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE), add = TRUE)
  if (!all(file.copy(list.files(idx$dir, full.names = TRUE), tmp, recursive = TRUE, copy.date = TRUE)))
    stop("Cannot copy ", idx$dir, " for an atomic append")
  if ("library" %in% man$layouts) {
    d_new <- data.table::as.data.table(mm); data.table::setnames(d_new, new$fst_name)
    fst::append_columns_fst(d_new, file.path(tmp, "by_library.fst"), compress = compress)
  }
  if ("gene" %in% man$layouts) {
    for (k in sort(unique(idx$tx$chunk))) {
      rows <- base::which(idx$tx$chunk == k)
      d_new <- data.table::as.data.table(t(mm[rows, , drop = FALSE]))
      data.table::setnames(d_new, idx$tx$fst_name[rows])
      fst::append_rows_fst(d_new, file.path(tmp, "by_gene", .ctfst_part(k)))
    }
  }
  if (isTRUE(validate)) {
    if ("library" %in% man$layouts) {
      got <- fst::read_fst(file.path(tmp, "by_library.fst"), columns = new$fst_name)
      got <- matrix(unlist(got, use.names = FALSE), nrow(idx$tx), ncol(m))
      if (!identical(got, mm)) stop("Read-back of the appended libraries differs (library layout)")
    }
    if ("gene" %in% man$layouts) {
      for (k in sort(unique(idx$tx$chunk))) {
        rows <- base::which(idx$tx$chunk == k)
        got <- fst::read_fst(file.path(tmp, "by_gene", .ctfst_part(k)),
                             from = min(new_rows), to = max(new_rows))
        got <- matrix(unlist(got, use.names = FALSE), length(new_rows), length(rows))
        if (!identical(got, t(mm[rows, , drop = FALSE])))
          stop("Read-back of the appended libraries differs (gene layout, ", .ctfst_part(k), ")")
      }
    }
  }
  fst::write_fst(libs, file.path(tmp, "libraries.fst"), compress = man$compress)
  man$n_libraries <- nrow(libs)
  man$total <- man$total + sum(colSums(mm, na.rm = TRUE))
  man$n_missing <- sum(c(man[["n_missing"]], sum(is.na(mm))), na.rm = TRUE)
  man$appended <- c(man$appended, list(list(n = ncol(m), at = format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"))))
  man$run_key <- "Run" %in% names(libs) && !anyNA(libs$Run) &&
    all(nzchar(as.character(libs$Run))) && !anyDuplicated(libs$Run)
  man$requires_fst_fork <- TRUE
  man$validated <- isTRUE(validate) && isTRUE(man$validated)
  man$source <- NULL
  man$fp_blocks <- .CTFST_FP
  man$files <- .ctfst_file_digests(tmp)
  man$keep_generations <- as.integer(keep_generations)
  saveRDS(man, file.path(tmp, "manifest.rds"))
  .ctfst_publish(tmp, out_dir, region, keep = keep_generations)
  invisible(man)
}

#' Verify an fst count table against its manifest
#'
#' Checks every file of a region directory against the size, md5 and fingerprint the manifest
#' recorded when the table was written, plus the manifest itself (region, dimensions, extra files,
#' and the size and mtime of the count table it was built from). \code{integrity = "full"} hashes
#' every file whole, which is what to run before a table is published or copied;
#' \code{\link{countTable_fst}} verifies the files it opens with the cheaper "fingerprint" (md5 of
#' the first and last blocks of the file).
#' @inheritParams countTable_fst
#' @param integrity "full" (default, md5 of every whole file), "fingerprint" or "size"
#' @param error logical, default TRUE: a file that does not match is an error; FALSE returns the
#' table of results instead
#' @return invisibly a data.table with one row per file (file, size, size_ok, content_ok)
#' @family countTable
#' @export
#' @examples
#' m <- matrix(1:6, nrow = 3, dimnames = list(paste0("tx", 1:3), c("a", "b")))
#' dir <- file.path(tempdir(), "ct_fst_verify")
#' countTable_fst_write(m, dir, "mrna")
#' countTable_fst_verify(dir, "mrna")
countTable_fst_verify <- function(path, region = "mrna",
                                  integrity = c("full", "fingerprint", "size"),
                                  allow_stale = TRUE, error = TRUE) {
  integrity <- match.arg(integrity)
  d <- .ctfst_region_dir(path, region)
  idx <- .ctfst_index(d)
  man <- idx$manifest
  .ctfst_check_dir(idx$dir, idx$region, man, idx$tx, idx$libs)
  .ctfst_check_source(idx$dir, man, allow_stale = allow_stale)
  files <- idx$files
  if (is.null(files) || (!identical(integrity, "size") &&
                         all(is.na(files$md5)) && all(is.na(files$fp))))
    stop("The fst count table in ", d, " was written before file digests were recorded:",
         " rebuild it with countTable_fst_write() to verify its content")
  res <- data.table::data.table(file = files$file, size = as.numeric(files$size),
                                size_ok = NA, content_ok = NA)
  for (i in seq_len(nrow(res))) {
    f <- file.path(idx$dir, res$file[i])
    res$size_ok[i] <- isTRUE(file.size(f) == res$size[i])
    res$content_ok[i] <- if (!isTRUE(res$size_ok[i])) FALSE else
      if (identical(integrity, "size")) NA else {
        want <- if (identical(integrity, "full")) files$md5[i] else files$fp[i]
        if (is.na(want)) NA else identical(
          if (identical(integrity, "full")) unname(tools::md5sum(f)) else
            .ctfst_fingerprint(f, idx$fp_blocks), want)
      }
  }
  bad <- res[!(size_ok %in% TRUE) | (content_ok %in% FALSE)]
  if (nrow(bad) && isTRUE(error))
    stop(nrow(bad), " file(s) of the fst count table in ", d, " do not match its manifest (",
         paste(utils::head(bad$file, 5L), collapse = ", "),
         "): rebuild the table with countTable_fst_write(), or restore them")
  message("- fst count table ", d, ": ", nrow(res), " file(s) verified (", integrity, "), ",
          nrow(bad), " bad")
  invisible(res[])
}
