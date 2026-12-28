# Count tables as fst files: one gene (all libraries) in milliseconds, whole tables still fast.
#
# A count table (rows = transcripts, columns = libraries, as written by countTable_regions() or
# the collection builder of massiveNGSpipe) is stored twice, per region, in a directory. The
# region directory is a symlink to the current generation under <dir>/.ctfst_gen/<region>/, and a
# write publishes a new generation with one rename of that symlink, so a reader
# always finds a whole table (see the generations section below):
#
#   <dir>/<region>/manifest.rds      list(format, version, region, dims, storage, layouts,
#                                    files = per file size + four digests, ...). The manifest is
#                                    the complete list of what the region is: a read refuses a
#                                    directory that holds one file more or less than it names.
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
# the files. A table is always written whole (countTable_fst_write) and published with one
# rename: countTable_fst_append() is disabled, see its documentation for why.
#
# What a read trusts, and what it does not: nothing about a file is taken from its metadata. Every
# file a read opens is hashed WHOLE (xxhash64, 2.1 GB/s) and compared with what the writer
# recorded, at every integrity level (the levels only add md5s, see .CTFST_LEVELS); the hash of the
# three files the mapping comes from (manifest.rds, transcripts.fst, libraries.fst) is also the key
# of the in-memory index cache - not a size, an mtime or a path - so a cached parse can only ever
# be served for the bytes it was parsed from. Four reviews of the metadata-keyed version each found
# another way for a read to answer from a file that had been replaced by one of the same size and
# mtime; a content key has no such way.

countTable_fst_version <- function() 2L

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
#   <dir>/.<region>.wlock              writer lock: an flock(2) on this file (see .ctfst_lock)
#
# A write builds a new generation in the generation store and publishes it with ONE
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

# A directory to build the next generation in (inside the generation store, where no reader looks).
# It is named .build-<stamp> and the publish renames it to <stamp>, so the name of the generation
# is known before the manifest is written: the manifest records it, and a reader can check that the
# directory it opened is the generation its own manifest names.
.ctfst_build_dir <- function(out_dir, region) {
  store <- .ctfst_gen_store(out_dir, region)
  dir.create(store, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(store)) stop("Cannot create the generation store ", store)
  for (i in seq_len(50L)) {
    stamp <- .ctfst_stamp()
    build <- file.path(store, paste0(".build-", stamp))
    if (!file.exists(build) && !file.exists(file.path(store, stamp)) &&
        dir.create(build, showWarnings = FALSE)) return(build)
    Sys.sleep(0.002)
  }
  stop("Cannot create a build directory in ", store)
}

# The generation a build directory becomes when it is published
.ctfst_gen_of_build <- function(build)
  file.path(dirname(build), sub("^\\.build-", "", basename(build)))

# Keep the current and the previous generation: a reader that resolved the previous one is still
# reading it, and it is what a roll back needs. Older generations go, and so do build and legacy
# directories older than a day (what a killed writer leaves behind) unless an unfinished swap still
# refers to them. list.files(all.files = TRUE): build directories are hidden (.build-*), so without
# it they were never seen here and orphans accumulated for ever.
.ctfst_prune_gens <- function(out_dir, region, current = NULL, keep = 2L, max_age = 86400) {
  store <- .ctfst_gen_store(out_dir, region)
  if (!dir.exists(store)) return(invisible(FALSE))
  all_paths <- list.files(store, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  all_dirs <- all_paths[dir.exists(all_paths)]
  if (!length(all_dirs)) return(invisible(TRUE))
  nms <- basename(all_dirs)
  is_build <- startsWith(nms, ".build-"); is_legacy <- startsWith(nms, "legacy-")
  # whatever an unfinished swap still needs must stay, whatever its age
  marker <- .ctfst_swap_marker(out_dir, region)
  m <- if (!file.exists(marker)) NULL else
    suppressWarnings(tryCatch(readRDS(marker), error = function(e) NULL))
  needed <- if (is.null(m)) character() else
    basename(c(as.character(m$generation), as.character(m$legacy)))
  stale <- all_dirs[(is_build | is_legacy) & !nms %in% needed &
                      !is.na(file.mtime(all_dirs)) & file.mtime(all_dirs) < Sys.time() - max_age]
  if (length(stale)) unlink(stale, recursive = TRUE)
  # a generation link a killed writer never got to rename in (the fresh one is renamed at once)
  links <- list.files(out_dir, pattern = paste0("^\\.", region, "\\.link-"), all.files = TRUE,
                      full.names = TRUE)
  links <- links[!is.na(file.mtime(links)) & file.mtime(links) < Sys.time() - 3600]
  if (length(links)) unlink(links)
  gens <- all_dirs[!is_build & !is_legacy]
  if (length(gens) > max(1L, keep)) {
    newest <- basename(gens)[order(file.mtime(gens), basename(gens),
                                   decreasing = TRUE)][seq_len(max(1L, keep))]
    keep_names <- unique(c(current, newest, needed))
    unlink(gens[!basename(gens) %in% keep_names], recursive = TRUE)
  }
  invisible(TRUE)
}

# Publish a finished generation as the region (see the layout above). Returns the region path.
# The caller holds the region's writer lock.
.ctfst_publish <- function(build, out_dir, region, keep = 2L) {
  gen <- .ctfst_gen_of_build(build)
  store <- dirname(gen)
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

# Finish or roll back a swap over a plain directory that died between its two renames.
#
# This renames the region entry, so it MUST be serialised against publication: a recovery that is
# not under the region's writer lock can put the generation of the marker back over a newer one
# that a writer published in the meantime, and that write is then silently lost. Readers therefore
# never call it (they read the pending data where it lies, see .ctfst_pending_dir); a writer calls
# it under the lock it already holds, and countTable_fst_recover() takes the lock itself. The
# marker is read AGAIN after the lock is taken, and the region entry is checked again right before
# the rename, so a recovery that waited behind a writer does nothing instead of undoing it.
.ctfst_recover_swap <- function(out_dir, region, lock = NULL) {
  marker <- .ctfst_swap_marker(out_dir, region)
  if (!file.exists(marker)) return(FALSE)
  if (!.ctfst_has_lock(lock)) {
    lock <- .ctfst_lock(out_dir, region, op = "recover")
    on.exit(.ctfst_unlock(lock), add = TRUE)
  }
  if (!file.exists(marker)) return(FALSE)   # published while we waited for the lock
  m <- tryCatch(readRDS(marker), error = function(e) NULL)
  final <- file.path(out_dir, region)
  if (is.null(m) || !identical(m$format, "ORFik countTable_fst swap") ||
      !identical(as.character(m$region), region) ||
      !.ctfst_marker_paths_ok(out_dir, region, m)) {
    warning("Ignoring an unreadable fst count table swap marker ", marker,
            " (or one naming a path outside ", .ctfst_gen_store(out_dir, region), ")", call. = FALSE)
    return(FALSE)
  }
  if (file.exists(final)) { unlink(marker); return(FALSE) }   # the swap got there after all
  gen <- file.path(out_dir, m$generation)
  done <- FALSE
  .ctfst_hook("recover_before_rename")
  if (file.exists(final)) { unlink(marker); return(FALSE) }   # checked again under the lock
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
  # the region entry now resolves somewhere else than any index this process has cached
  .ctfst_cache_drop(out_dir, region)
  TRUE
}

# A swap marker names the generation to put in place and the directory that was moved aside. Both
# must lie in this region's own generation store: the marker decides what a recovery renames into
# the region entry, so a marker naming a path outside the store (a hand-written one, a copy of
# another table's marker) would otherwise publish foreign data as this table.
.ctfst_marker_paths_ok <- function(out_dir, region, m) {
  store <- normalizePath(.ctfst_gen_store(out_dir, region), mustWork = FALSE)
  # the marker holds the generation relative to out_dir and the replaced directory as the writer
  # wrote it (relative when out_dir was relative): dirname() is normalised, so both forms work
  inside <- function(p, from = NULL) {
    p <- as.character(p)
    length(p) == 1L && !is.na(p) && nzchar(p) &&
      identical(normalizePath(dirname(if (is.null(from)) p else file.path(from, p)),
                              mustWork = FALSE), store)
  }
  inside(m$generation, out_dir) && (is.null(m$legacy) || inside(m$legacy))
}

# What an unfinished swap left on disk, for a READER: the new generation when it is whole, else the
# directory it replaced. Nothing is renamed here - a reader must never publish or roll back.
.ctfst_pending_dir <- function(out_dir, region) {
  marker <- .ctfst_swap_marker(out_dir, region)
  if (!file.exists(marker)) return(NULL)
  m <- tryCatch(readRDS(marker), error = function(e) NULL)
  if (is.null(m) || !identical(m$format, "ORFik countTable_fst swap") ||
      !identical(as.character(m$region), region) ||
      !.ctfst_marker_paths_ok(out_dir, region, m)) return(NULL)
  gen <- file.path(out_dir, m$generation)
  if (file.exists(file.path(gen, "manifest.rds"))) return(list(dir = gen, what = "generation"))
  if (file.exists(file.path(as.character(m$legacy), "manifest.rds")))
    return(list(dir = as.character(m$legacy), what = "replaced directory"))
  NULL
}

# Writer lock of one region: a real OS lock, flock(2) on <dir>/.<region>.wlock, held for the whole
# critical section (see src/ctfst_flock.cpp).
#
# Exactly one process holds an flock on a file, and the kernel releases it when that process dies
# or is killed, so there is nothing stale to guess about: no pid inspection, no age limit, no
# takeover, and no way for two writers to think they own the region. The lock file itself is never
# removed (unlinking it would let another process hold a lock on the unlinked inode while a third
# creates a new file of the same name), it only carries a line of text naming the current owner for
# the "waiting for" message. Readers take no lock.
#
# If the file system cannot lock (no flock support: ENOLCK / EOPNOTSUPP / ENOSYS / EINVAL, or
# Windows), the fallback is an atomic lock directory WITHOUT takeover: a writer that died leaves it
# behind and the next one errors naming the directory to remove by hand. That is slower to recover
# from, but it can never give two writers the same region. Which mode was used is in lock$mode.

.ctfst_flock_unsupported <- c(37L, 95L, 38L, 22L, 9L, -1L)   # ENOLCK EOPNOTSUPP ENOSYS EINVAL EBADF win
.ctfst_flock_cannot_open <- c(1L, 2L, 13L, 21L, 30L)         # EPERM ENOENT EACCES EISDIR EROFS

.ctfst_lock_owner_line <- function(op)
  paste0("pid ", Sys.getpid(), " on ", Sys.info()[["nodename"]], ", ", op, ", since ",
         format(Sys.time(), "%Y-%m-%d %H:%M:%OS3 UTC", tz = "UTC"))

# The lock directory fallback (no flock on this file system): atomic, but a dead writer's lock has
# to be removed by hand - never taken over, because no check of "is the owner gone" can be made
# race free from user space (a pid is reused, and it means nothing in another container).
.ctfst_lock_mkdir <- function(lock, op, timeout, t0) {
  said <- FALSE
  repeat {
    if (dir.create(lock, showWarnings = FALSE)) {
      writeLines(.ctfst_lock_owner_line(op), file.path(lock, "owner.txt"))
      return(structure(list(path = lock, fd = NA_integer_, mode = "mkdir",
                            owner = .ctfst_lock_owner_line(op)), class = "ctfst_lock"))
    }
    info <- tryCatch(readLines(file.path(lock, "owner.txt"), warn = FALSE)[1], error = function(e) NA_character_)
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > timeout)
      stop("Another process holds the fst count table writer lock ", lock, " (", 
           if (is.na(info)) "no owner line" else info, "); waited ", timeout, " s. This file system",
           " has no flock(2), so a lock left by a writer that died is NOT taken over: if no writer",
           " is running, remove ", lock, " by hand.")
    if (!said) {
      message("- waiting for the fst count table lock ", lock, if (!is.na(info)) paste0(" (", info, ")"))
      said <- TRUE
    }
    Sys.sleep(0.2)
  }
}

.ctfst_lock <- function(out_dir, region, op = "write", timeout = 600) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(out_dir, paste0(".", region, ".wlock"))
  t0 <- Sys.time(); said <- FALSE
  acquire <- tryCatch(ctfst_flock_acquire, error = function(e) NULL)
  if (is.null(acquire)) return(.ctfst_lock_mkdir(lock, op, timeout, t0))
  repeat {
    got <- acquire(lock)
    if (got$fd >= 0) {
      # we hold it: the owner line is only read for the message of whoever waits
      try(writeLines(.ctfst_lock_owner_line(op), lock), silent = TRUE)
      return(structure(list(path = lock, fd = as.integer(got$fd), mode = "flock",
                            owner = .ctfst_lock_owner_line(op)), class = "ctfst_lock"))
    }
    if (as.integer(got$errno) %in% .ctfst_flock_unsupported) {
      warning("No flock(2) on ", lock, " (", got$message, "): falling back to a lock directory",
              call. = FALSE)
      return(.ctfst_lock_mkdir(paste0(lock, ".d"), op, timeout, t0))
    }
    if (as.integer(got$errno) %in% .ctfst_flock_cannot_open)
      stop("Cannot open the fst count table writer lock ", lock, " (", got$message, "): a writer",
           " needs to create it, so the directory must be writable (a read-only mount can be read",
           " but not written to), and ", lock, " must not be a directory")
    info <- tryCatch(readLines(lock, warn = FALSE)[1], error = function(e) NA_character_)
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > timeout)
      stop("Another process is writing the fst count table region ", file.path(out_dir, region),
           " (lock ", lock, ", ", if (is.na(info)) "no owner line" else info, "); waited ",
           timeout, " s")
    if (!said) {
      message("- waiting for the fst count table lock ", lock,
              if (!is.na(info)) paste0(" (", info, ")"))
      said <- TRUE
    }
    Sys.sleep(0.2)
  }
}

.ctfst_unlock <- function(lock) {
  if (is.null(lock) || !inherits(lock, "ctfst_lock")) return(invisible(FALSE))
  if (identical(lock$mode, "flock")) {
    if (is.na(lock$fd) || lock$fd < 0L) return(invisible(FALSE))
    ok <- tryCatch(ctfst_flock_release(as.integer(lock$fd)) == 0L, error = function(e) FALSE)
    return(invisible(ok))
  }
  # the fallback directory: only the process that created it removes it
  info <- tryCatch(readLines(file.path(lock$path, "owner.txt"), warn = FALSE)[1], error = function(e) NA_character_)
  if (!is.na(info) && !identical(info, lock$owner)) return(invisible(FALSE))
  unlink(lock$path, recursive = TRUE)
  invisible(TRUE)
}

# A lock we hold (for functions that may be called with or without one)
.ctfst_has_lock <- function(lock) inherits(lock, "ctfst_lock")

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
#' Each write builds a new generation under
#' \code{<out_dir>/.ctfst_gen/<region>/} and publishes it with a single \code{rename()} of
#' \code{<out_dir>/<region>}, the symlink every reader resolves, so a reader finds either the old
#' or the new table and never a missing one, whenever the writer dies. The generation before the
#' current one is kept (\code{keep_generations}) for readers that are still reading it, which
#' costs its disk space until the next write. A region directory written before this version (or
#' a tree copied with a tool that follows symlinks) is a plain directory: it is read as it is, and
#' the next write turns it into a generation, with a marker that a reader completes or rolls back
#' if that one swap is interrupted (\code{\link{countTable_fst_recover}} finishes it; a reader
#' never does). One writer works on a region at a time: an exclusive \code{flock(2)} on
#' \code{<out_dir>/.<region>.wlock}, which the kernel releases when the writer dies, so there is
#' no stale lock to take over and two writers can never hold the same region.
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
#' @param chunk_size integer, maximum transcripts per file of the gene layout (default 2048).
#' It also sets what a gene read has to hash: every read checks the whole of every file it opens
#' (see \code{integrity} of \code{\link{countTable_fst}}), so a smaller chunk is a cheaper read.
#' Measured on the human cds collection (111k transcripts, 6827 libraries): 2048 gives 58 files,
#' a 19 MB chunk and one gene in 17.9 ms warm; 512 gives 223 files, a 4.5 MB chunk and one gene
#' in 11.6 ms, with the same counts and a slightly smaller table (970 vs 1017 MB) for 11 s more
#' write time (logs of the 2026-12-28 review).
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
  # the source as it is BEFORE it is read: a source replaced while the writer reads it (or
  # between the read and the stat) is an error, instead of a manifest that records the
  # replacement's metadata while the table holds the counts of what was there before
  src_before <- .ctfst_source_info(source)
  input <- .ctfst_as_matrix(x)
  if (!identical(src_before, .ctfst_source_info(source)))
    stop("The count table ", source[1L], " changed while it was being read, so what was read is",
         " not what that file holds now: nothing was written. Rebuild when the source is final",
         " (countTable_fst_write()).")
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
  # keys are compared normalised: " ", "X " and the literal "NA" are not identifiers (see
  # .ctfst_norm_key), so they do not make Run a usable key either
  run_norm <- if (is.null(run_col)) NULL else .ctfst_norm_key(run_col)
  run_ok <- !is.null(run_norm) && length(run_norm) && !anyNA(run_norm) && !anyDuplicated(run_norm)
  if (!is.null(run_col) && length(run_col) && !run_ok) {
    rep_runs <- unique(run_norm[duplicated(run_norm) & !is.na(run_norm)])
    warning("Run is not a unique library key in this count table (",
            if (length(rep_runs)) paste0("repeated: ", paste(utils::head(rep_runs, 5), collapse = ", "))
            else "missing, empty or placeholder values",
            "): those libraries can only be read by position", call. = FALSE)
  } else if (run_ok && !identical(run_norm, run_col)) {
    changed <- unique(run_col[run_norm != run_col])
    warning("Run values with leading or trailing spaces ('",
            paste(utils::head(changed, 3), collapse = "', '"),
            "'): they are stored as given but matched trimmed", call. = FALSE)
  }
  lib_fst <- if (run_ok) run_norm else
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
  # an earlier swap that was interrupted is finished (or rolled back) first, under this lock:
  # publishing over its marker would leave the directory it moved aside orphaned
  if (file.exists(.ctfst_swap_marker(out_dir, region)))
    try(.ctfst_recover_swap(out_dir, region, lock = lock), silent = TRUE)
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
  # measured = what the manifest's source record is worth: "read by the writer" when this call
  # read the counts from that file itself (the size, mtime and head/tail digest are then the file
  # the counts came from, checked before and after the read), "recorded only" when the caller
  # passed a table in memory and named a file alongside it - ORFik cannot know the table came
  # from those bytes, and countTable_fst() can then only answer "that file changed since".
  src <- src_before
  if (!is.null(src) && !(is.character(x) && length(x) == 1L &&
                         identical(normalizePath(x), src$path)))
    src$measured <- "recorded only"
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
  # the generation this build becomes when it is published: a reader checks that the directory it
  # opened is this one (see .ctfst_check_identity)
  manifest$generation <- basename(.ctfst_gen_of_build(tmp))
  manifest$integrity_checked <- list(level = "write read-back", at = manifest$built_at,
                                     n_files = nrow(manifest$files))
  saveRDS(manifest, file.path(tmp, "manifest.rds"))
  .ctfst_publish(tmp, out_dir, region, keep = keep_generations)
  # this process may have read the region before: its cached index is the old generation's
  .ctfst_cache_drop(out_dir, region)
  invisible(manifest)
}

.ctfst_part <- function(k) sprintf("part%05d.fst", k)

# How much of a file the "partial" level covers: the fst header (format, column names) and the
# first compressed blocks are at the start, the last column block at the end
.CTFST_FP <- c(head = 262144, tail = 65536)

# What EVERY read checks, at every level, before it opens a file: the file's size and the
# xxhash64 of the WHOLE file against what the writer recorded (2.1 GB/s: 9 ms for a 19 MB human
# gene chunk, 0.3 ms for an index file). The hash of the three files the mapping comes from
# (manifest.rds, transcripts.fst, libraries.fst) is also the key of the index cache. The levels
# only choose which md5 is compared on top of that:
#   "size"    no md5 (the name is historical: the content is still hashed whole)
#   "partial" + md5 of the first 256 KiB and the last 64 KiB of every file opened (the default,
#             the old name "fingerprint" still works)
#   "full"    + md5 of every whole file that is opened, the two index files included. md5 is a
#             cryptographic hash, which xxhash64 is not: use "full" (or
#             countTable_fst_verify(integrity = "full")) before a table is published or copied.
.CTFST_LEVELS <- c("size", "partial", "full")

.ctfst_level <- function(x) {
  x <- as.character(x)[1L]
  if (identical(x, "fingerprint")) x <- "partial"
  if (is.na(x) || !x %in% .CTFST_LEVELS)
    stop("integrity must be one of ", paste(c(.CTFST_LEVELS, "fingerprint"), collapse = ", "),
         ", not '", x, "'")
  x
}

.ctfst_level_rank <- function(x) match(.ctfst_level(x), .CTFST_LEVELS)

# Bytes of a file that the "partial" level hashes
.ctfst_fp_covered <- function(size, blocks = .CTFST_FP)
  pmin(as.numeric(size), as.numeric(blocks[["head"]]) + as.numeric(blocks[["tail"]]))

# The first and the last blocks of a file, as raw bytes: the fst header and the first data block
# (where a file of another table or another generation differs) and the tail. Hashing them is
# what the "partial" integrity level adds on top of the whole-file xxhash64 every read makes, and
# it is how the source count table is checked (hashing a 0.7 GB qs file whole on every read would
# cost a third of a second). What a head/tail digest CANNOT see: a change strictly between the
# blocks - 98.3% of a 19 MB gene chunk lies there, which is why the content check of a file that
# is opened is the whole of it.
.ctfst_head_tail <- function(path, blocks = .CTFST_FP) {
  size <- file.size(path)
  if (is.na(size)) return(NULL)
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  n_head <- min(size, blocks[["head"]])
  b <- readBin(con, "raw", n = n_head)
  if (size > n_head) {
    from <- max(n_head, size - blocks[["tail"]])
    seek(con, where = from, origin = "start", rw = "read")
    b <- c(b, readBin(con, "raw", n = size - from))
  }
  b
}

.ctfst_fingerprint <- function(path, blocks = .CTFST_FP) {
  b <- .ctfst_head_tail(path, blocks)
  if (is.null(b)) return(NA_character_)
  digest::digest(b, algo = "md5", serialize = FALSE)
}

# xxhash64 of the same head/tail blocks: what the source count table is measured with, before and
# after the writer reads it and on every read that asks whether it is still the file the table was
# built from. Reading 320 kB costs about a millisecond.
.ctfst_xx_fp <- function(path, blocks = .CTFST_FP) {
  b <- .ctfst_head_tail(path, blocks)
  if (is.null(b)) return(NA_character_)
  digest::digest(b, algo = "xxhash64", serialize = FALSE)
}

# xxhash64 of a WHOLE file. Used for the three small files a read takes its mapping from
# (manifest.rds, transcripts.fst, libraries.fst: 5 MB and ~2 ms for a 6827-library human table),
# and it is what the index cache is keyed on.
#
# xxhash64 is not a cryptographic hash. Its job here is to tell bytes apart - an accidental
# collision between two fst files is about 1 in 2^64 - while integrity = "full" still compares
# the md5 the writer recorded. Someone who can craft a collision can also rewrite the manifest.
.ctfst_xx <- function(path) {
  if (is.na(file.size(path))) return(NA_character_)
  digest::digest(file = path, algo = "xxhash64")
}

# Every file of a region directory, manifest excluded, hidden files included (a file the manifest
# does not name is an error, so it has to be seen here)
.ctfst_files_on_disk <- function(d)
  sort(setdiff(list.files(d, recursive = TRUE, all.files = TRUE, no.. = TRUE), "manifest.rds"))

# Every file of a region directory with its size and the four digests a read checks it against:
# md5 and xxhash64 of the whole file, md5 ("fp") and xxhash64 ("xxfp") of its head/tail blocks
.ctfst_file_digests <- function(d) {
  files <- .ctfst_files_on_disk(d)
  paths <- file.path(d, files)
  data.frame(file = files, size = as.numeric(file.size(paths)),
             md5 = if (length(files)) unname(tools::md5sum(paths)) else character(),
             fp = vapply(paths, .ctfst_fingerprint, character(1), USE.NAMES = FALSE),
             xx = vapply(paths, .ctfst_xx, character(1), USE.NAMES = FALSE),
             xxfp = vapply(paths, .ctfst_xx_fp, character(1), USE.NAMES = FALSE),
             stringsAsFactors = FALSE)
}

# The files table of a manifest
.ctfst_files_table <- function(man) {
  files <- man[["files"]]
  if (is.null(files) || !nrow(files)) return(NULL)
  for (col in c("md5", "fp", "xx", "xxfp")) if (is.null(files[[col]])) files[[col]] <- NA_character_
  files
}

# One message for "this file is not the file that was written"
.ctfst_other_data_msg <- function(f, size, what, got, want)
  paste0("The fst count table file ", f, " holds other data than the file that was written",
         " (same size ", size, ", ", what, " ", got, " instead of ", want, "): a file of another",
         " table or another generation was put in its place. Rebuild the table with",
         " countTable_fst_write(), or restore the file.")

# A manifest describes every file, completely, or it is refused.
#
# countTable_fst_write() records a size and four digests for every file it wrote, so a missing
# value cannot be what the writer wrote - and exactly those files would then pass every integrity
# level unchecked (one md5 set to NA made a "full" verification report 100% of the bytes hashed
# and 0 bad over a reversed gene chunk; with ALL md5s missing, which used to be allowed as "a
# table written before digests existed", a "full" read of a swapped libraries.fst returned another
# library's counts). There is no legitimate missing digest: a table of an older format version is
# refused by .ctfst_index() and rebuilt, not read on fewer checks.
.ctfst_check_digests <- function(d, man) {
  files <- .ctfst_files_table(man)
  if (is.null(files) || !nrow(files))
    stop("The manifest of the fst count table in ", d, " lists no files, so nothing in that",
         " directory can be checked against it: rebuild the table with countTable_fst_write()")
  # A path the manifest names twice is refused on READ, not only by countTable_fst_verify():
  # .ctfst_file() checks the first row that matches, so a second row for the same file (with
  # another digest, or no digest) described bytes that were never compared with anything - a
  # duplicate by_library.fst row carrying xx = "wrong" was read as counts while
  # countTable_fst_verify(integrity = "full") failed on the very same table.
  dup <- unique(files$file[duplicated(files$file)])
  if (length(dup))
    stop("The manifest of the fst count table in ", d, " names ", length(dup), " file(s) more",
         " than once (", paste(utils::head(dup, 3L), collapse = ", "), "), so they describe the",
         " same bytes twice and a read would compare only the first row:",
         " countTable_fst_write() writes one row per file. Rebuild the table with",
         " countTable_fst_write(), or restore the manifest.")
  for (col in c("size", "md5", "fp", "xx", "xxfp")) {
    na <- is.na(files[[col]])
    if (any(na))
      stop("The manifest of the fst count table in ", d, " records no ", col, " for ", sum(na),
           " of its ", nrow(files), " file(s) (",
           paste(utils::head(files$file[na], 3L), collapse = ", "),
           "): countTable_fst_write() records a size and four digests for every file it writes,",
           " and a file the manifest does not describe would pass every integrity level",
           " unchecked. Rebuild the table with countTable_fst_write(), or restore the manifest.")
  }
  invisible(TRUE)
}

# The manifest is authoritative in BOTH directions: the files in the directory must be exactly the
# files it names. A row removed from the files table used to make the file it described unchecked
# at every integrity level (a swapped libraries.fst then returned another library's counts, and
# countTable_fst_verify(integrity = "full") reported the remaining 3 files as "verified, 0 bad"
# with only a warning about the extra file), and a file the manifest does not name is either a
# leftover of a failed rebuild or something nobody wrote.
.ctfst_check_coverage <- function(d, man) {
  files <- .ctfst_files_table(man)
  if (is.null(files) || !nrow(files)) return(invisible(FALSE))   # .ctfst_check_digests() stops first
  have <- .ctfst_files_on_disk(d)
  want <- sort(files$file)
  missing <- setdiff(want, have)
  extra <- setdiff(have, want)
  if (length(missing) || length(extra))
    stop("The fst count table in ", d, " is not the set of files its manifest names (",
         if (length(missing)) paste0("the manifest names ", length(missing), " file(s) that are",
                                     " not there: ", paste(utils::head(missing, 3L), collapse = ", "))
         else "",
         if (length(missing) && length(extra)) "; " else "",
         if (length(extra)) paste0(length(extra), " file(s) the manifest does not name: ",
                                   paste(utils::head(extra, 3L), collapse = ", ")) else "",
         "): rebuild the table with countTable_fst_write(), or restore the directory.")
  invisible(TRUE)
}

# ---------------------------------------------------------------------------------------------
# ONE immutable snapshot per file a read parses
#
# Hashing a path and then re-opening it leaves a window. A review paused a read after its digest
# checks had passed, another process atomically replaced libraries.fst, and the read hashed one
# set of bytes and parsed another: library A returned library C's 7, and putting the original
# bytes back did not help, because the cache was keyed on the hash of the bytes that were gone
# while it held the parse of the bytes that had been swapped in. The same with a data file
# (by_library.fst) returned 101 instead of 1.
#
# fst cannot parse from memory and takes no connection, so the only way to hash and parse the
# same bytes is to take them out of reach first: every file a read PARSES (manifest.rds,
# transcripts.fst, libraries.fst and the data file it opens) is copied to a private temporary
# file, and the size, the xxhash64, the md5 and the parse are all of that copy. A replacement
# that lands while the copy runs makes the copy fail its digest, and one that lands afterwards
# cannot be parsed at all: the reader is no longer looking at the directory. Checks that parse
# nothing (countTable_fst_verify(), the per-file loop of .ctfst_check_dir()) read the files where
# they lie - there is no parse to bind them to.
#
# What it costs, warm, on the human cds collection of 6827 libraries (see FIX_REPORT6.md):
# 0.8 ms instead of 0.26 ms for the 0.5 MB library index, 6.9 instead of 2.1 ms for the 4.5 MB
# transcript index, 27 instead of 8.6 ms for an 18 MB gene chunk (chunk_size = 512: 4.5 MB
# chunks, about 7 ms), and about a second for a 1 GB whole-column read. The copy is where that
# time goes, so chunk_size is now also the knob for the cost of a correct read.
#
# WHERE the copies are made (since 1.29.51): beside the table, on the drive that already holds it,
# in <parent of the table root>/.ORFik_ctfst_snapshots_<user> - a read of
# processed_data/<collection>/QC_STATS/countTable_fst copies into
# processed_data/<collection>/QC_STATS/.ORFik_ctfst_snapshots_<user>. NOT tempdir(), and never
# /tmp: on the servers these tables are built for, / and /tmp are shared by the OS and by every
# user container, one library-layout read copies about a gigabyte (two readers measured 2.2 GB),
# and filling them breaks other people's work. massiveNGSpipe keeps its own scratch on the data
# drives for exactly that reason (group_tracks() stages beside its output, its runners export
# TMPDIR to a data drive), and this follows it: the copies land on the same filesystem as the
# bytes they copy, which is the one filesystem that is known to hold them.
# options(ORFik.ctfst_snapshot_dir = ) and the environment variable ORFIK_CTFST_SNAPSHOT_DIR
# override it. A directory that cannot be created, is not private, or has no room is an ERROR
# that names it and what to set - a read never falls back to /tmp.
#
# options(ORFik.ctfst_snapshot = FALSE): parse the files where they lie, as before. Only for a
# table that no build can touch while it is read - it is exactly the race above. The mode is part
# of the index cache key (.ctfst_index), so a parse made where the files lie can never answer a
# read that asks for a snapshot (it did once: the poisoned entry outlived the option).
.ctfst_snapshots_on <- function() isTRUE(getOption("ORFik.ctfst_snapshot", TRUE))

# "snapshot" / "nosnapshot", one component of the index cache key
.ctfst_snap_mode <- function() if (.ctfst_snapshots_on()) "snapshot" else "nosnapshot"

# <pid> and a random tail: a sweep can tell this reader's copies from everything else in the
# directory (a sweep that matched "^snap" once deleted an unrelated file called snapnotes). The
# pid is NOT what keeps a live copy safe - see .ctfst_snap_sweep() and .CTFST_SNAP_LOCK.
.CTFST_SNAP_PREFIX <- "ORFik_ctfst_snap"
.CTFST_SNAP_RE <- "^ORFik_ctfst_snap_[0-9]+_[A-Za-z0-9]+$"

# One lock file inside every copy directory, held with flock(2) (src/ctfst_flock.cpp) by the read
# that made the copy for as long as it is in use. A sweep removes a copy only when it can TAKE
# that lock, so a copy somebody is parsing is never removed however old it looks and whatever pid
# its name carries, and a copy whose owner is gone is collectable AT ONCE - the kernel drops an
# flock when the process holding it dies, which no pid rule can be made to do. Pids were that rule
# until review 8: two readers of the same user in SEPARATE PID NAMESPACES (ordinary here, where
# agents run in different containers over the same storage) both had pid 1, and the second deleted
# the first's live 305 s copy, because a copy whose name carries "my own" pid was taken for a
# leftover of this process. The lock file lives INSIDE the copy directory, so it disappears with
# it and the snapshot root stays clean.
.CTFST_SNAP_LOCK <- ".ctfst_inuse"

# The snapshot directories this process holds right now (name = RESOLVED path, value = the fd that
# holds its lock, or NA where flock(2) is unavailable): a sweep never takes one of these, and
# every one of them is removed by the read that made it (.ctfst_snap_release). The key is the
# resolved path because a relative one never matched what a sweep saw (review 8).
.ctfst_snap_live <- new.env(parent = emptyenv())

# Create the lock file of a copy directory and hold it. NA when this build or this file system
# cannot lock: the copy is still registered and still removed by its own read, and the sweep falls
# back to the pid and age rule for it.
.ctfst_snap_hold <- function(dir) {
  acquire <- tryCatch(ctfst_flock_acquire, error = function(e) NULL)
  if (is.null(acquire)) return(NA_integer_)
  lk <- file.path(dir, .CTFST_SNAP_LOCK)
  got <- tryCatch(acquire(lk), error = function(e) NULL)
  if (is.null(got) || as.integer(got$fd) < 0L) return(NA_integer_)
  suppressWarnings(Sys.chmod(lk, "0600", use_umask = FALSE))
  as.integer(got$fd)
}

# Try to take the lock of somebody else's copy directory, without waiting.
#   "held"   we hold it now: nobody is using this copy (its owner finished or died)
#   "busy"   somebody holds it: the copy is in use
#   "none"   no lock file at all (made by an older ORFik, or by a read that died in the moment
#            between creating the directory and locking it): the pid and age rule decides
#   "nolock" this build or this file system cannot lock: the same fallback
.ctfst_snap_claim <- function(dir) {
  lk <- file.path(dir, .CTFST_SNAP_LOCK)
  if (!file.exists(lk)) return(list(state = "none", fd = -1L))
  acquire <- tryCatch(ctfst_flock_acquire, error = function(e) NULL)
  if (is.null(acquire)) return(list(state = "nolock", fd = -1L))
  got <- tryCatch(acquire(lk), error = function(e) NULL)
  if (is.null(got)) return(list(state = "nolock", fd = -1L))
  if (as.integer(got$fd) >= 0L) return(list(state = "held", fd = as.integer(got$fd)))
  if (as.integer(got$errno) %in% .ctfst_flock_unsupported)
    return(list(state = "nolock", fd = -1L))
  # EWOULDBLOCK/EAGAIN (11 here, 35 on BSD) means another process holds it. Anything else - a lock
  # file this user cannot even open - is treated the same way: a copy that cannot be claimed is
  # never deleted.
  list(state = "busy", fd = -1L)
}

.ctfst_user <- function() {
  u <- tryCatch(unname(Sys.info()[["user"]]), error = function(e) NA_character_)
  if (length(u) != 1L || is.na(u) || !nzchar(u)) "unknown" else u
}

# Beside the table, on its own drive (see above). near is the table root (.ctfst_locate()$root).
.ctfst_snap_default_dir <- function(near) {
  if (is.null(near) || length(near) != 1L || is.na(near) || !nzchar(near))
    stop("A read of an fst count table needs a directory for the private copies it parses and",
         " could not derive one from the table's own path: set",
         " options(ORFik.ctfst_snapshot_dir = ) to a private directory on a data drive (never",
         " /tmp or tempdir() on a shared machine).")
  file.path(dirname(normalizePath(near, mustWork = FALSE)),
            paste0(".ORFik_ctfst_snapshots_", gsub("[^A-Za-z0-9._-]", "_", .ctfst_user())))
}

# Free GB on the drive holding dir (only used to explain a failed copy), NA when df cannot say
.ctfst_free_gb <- function(dir) {
  out <- suppressWarnings(tryCatch(system2("df", c("--output=avail", "-B1", shQuote(dir)),
                                           stdout = TRUE, stderr = FALSE),
                                   error = function(e) character()))
  v <- suppressWarnings(as.numeric(utils::tail(out, 1)))
  if (length(v) != 1L || is.na(v)) NA_real_ else v / 1024^3
}

# " (12.34 GB free on /x)" for an error message, "" when df cannot say. The nearest directory that
# exists is measured, so a message about a MISSING directory can still report the room on the
# drive it would live on: a read that cannot make its copy says how much room there is, and
# review 8 asked the missing-parent and permission refusals to say it too.
.ctfst_free_note <- function(dir) {
  d <- dir
  while (!dir.exists(d)) {
    up <- dirname(d)
    if (identical(up, d)) break
    d <- up
  }
  free <- .ctfst_free_gb(d)
  if (is.na(free)) "" else paste0(" (", round(free, 2), " GB free on ", d, ")")
}

# The resolved absolute path of something that need not exist yet: normalizePath() hands a path it
# cannot resolve BACK AS GIVEN (a relative one stays relative), and a relative path registered as
# a live copy never matched the absolute one a sweep saw - which is how a read deleted its own
# live copy (review 8). Everything below works on the resolved path and nothing on the path as
# given: a symlinked snapshot directory is checked, swept and filled where its bytes really are.
.ctfst_resolve <- function(p) {
  if (length(p) != 1L || is.na(p) || !nzchar(p)) return(p)
  p <- path.expand(p)
  if (file.exists(p)) return(normalizePath(p, mustWork = FALSE))
  up <- dirname(p)
  if (identical(up, p)) return(p)
  file.path(.ctfst_resolve(up), basename(p))
}

# The mode a snapshot directory or copy must really have: nothing for group or other, and exactly
# these bits for the owner. setgid (inherited from a setgid parent, as the collection directories
# of this server are) and the sticky bit are not compared - they do not grant anyone access.
.ctfst_mode_is <- function(path, owner_bits) {
  m <- file.info(path)$mode
  if (length(m) != 1L || is.na(m)) return(FALSE)
  m <- as.integer(m)
  bitwAnd(m, 63L) == 0L && bitwAnd(m, 448L) == owner_bits
}

# chmod, then CHECK that it took effect: a umask that takes the owner's own bits away (0777 does)
# leaves a directory nothing can be written into, and a filesystem that ignores permissions
# (some network and FUSE mounts) leaves the copy writable by anyone - which is the whole point of
# the copy. Both are refused here, with what to set.
.ctfst_snap_force_mode <- function(path, want, owner_bits, what) {
  if (.ctfst_mode_is(path, owner_bits)) return(invisible(TRUE))
  suppressWarnings(Sys.chmod(path, want, use_umask = FALSE))
  if (.ctfst_mode_is(path, owner_bits)) return(invisible(TRUE))
  stop("Could not set the permissions of ", what, " ", path, " to ", want, " (it is ",
       format(file.info(path)$mode), " and the owner is ", file.info(path)$uname, ")",
       .ctfst_free_note(dirname(path)), ": an fst",
       " count table read copies every file it parses there and must be able to make the copy",
       " read only in a directory nothing can be written into. A filesystem that ignores",
       " permissions (some network or FUSE mounts), or another user's directory, cannot do that:",
       " point options(ORFik.ctfst_snapshot_dir = ) (or ORFIK_CTFST_SNAPSHOT_DIR) at a private",
       " directory of yours on a local or RAID data drive.")
}

# Every directory above a path, up to "/". No device numbers and no mount table: the walk simply
# goes to the root, which is stricter than stopping at the mount point and needs nothing but stat.
.ctfst_ancestors <- function(path) {
  out <- character(0)
  cur <- path
  repeat {
    up <- dirname(cur)
    if (identical(up, cur)) break
    out <- c(out, up)
    cur <- up
  }
  out
}

# getent (which covers LDAP and NIS as well as the files) and /etc as the fallback, cached for the
# session: the groups of a machine do not change while an R session reads a table, and a read must
# not fork getent once per file it parses.
.ctfst_name_cache <- new.env(parent = emptyenv())

.ctfst_getent <- function(what, key = NULL) {
  args <- c(what, if (!is.null(key)) shQuote(key))
  suppressWarnings(tryCatch(system2("getent", args, stdout = TRUE, stderr = FALSE),
                            error = function(e) character(0)))
}

.ctfst_passwd_lines <- function() {
  hit <- .ctfst_name_cache[["/passwd"]]
  if (!is.null(hit)) return(hit)
  pw <- .ctfst_getent("passwd")
  if (!length(pw))
    pw <- suppressWarnings(tryCatch(readLines("/etc/passwd", warn = FALSE),
                                    error = function(e) character(0)))
  assign("/passwd", pw, envir = .ctfst_name_cache)
  pw
}

# The users who may write a directory THROUGH ITS GROUP: the members of that group, plus everyone
# whose primary group it is (they are not in the member list). NULL means "could not tell", and
# then the directory is not trusted. A group of one - the 02775 <user>:<user> data directories of
# this server - grants write to nobody but its owner, so it is private in the sense that matters.
.ctfst_group_writers <- function(grname) {
  if (length(grname) != 1L || is.na(grname) || !nzchar(grname)) return(NULL)
  hit <- .ctfst_name_cache[[paste0("g:", grname)]]
  if (!is.null(hit)) return(if (anyNA(hit)) NULL else hit)
  unknown <- function() {
    assign(paste0("g:", grname), NA_character_, envir = .ctfst_name_cache)
    NULL
  }
  line <- .ctfst_getent("group", grname)
  line <- line[startsWith(line, paste0(grname, ":"))]
  if (!length(line)) {
    etc <- suppressWarnings(tryCatch(readLines("/etc/group", warn = FALSE),
                                     error = function(e) character(0)))
    line <- etc[startsWith(etc, paste0(grname, ":"))]
  }
  if (!length(line)) return(unknown())
  f <- strsplit(line[1], ":", fixed = TRUE)[[1]]
  members <- if (length(f) >= 4L)
    setdiff(trimws(strsplit(f[4], ",", fixed = TRUE)[[1]]), "") else character(0)
  gid <- if (length(f) >= 3L) suppressWarnings(as.integer(f[3])) else NA_integer_
  if (!is.na(gid)) {
    pw <- .ctfst_passwd_lines()
    if (!length(pw)) return(unknown())
    pf <- strsplit(pw, ":", fixed = TRUE)
    primary <- vapply(pf, function(x)
      length(x) >= 4L && isTRUE(suppressWarnings(as.integer(x[4])) == gid), logical(1))
    members <- c(members, vapply(pf[primary], function(x) x[1], character(1)))
  }
  members <- unique(members)
  assign(paste0("g:", grname), members, envir = .ctfst_name_cache)
  members
}

# The snapshot directory must be private, and so must EVERY directory above it: a directory
# somebody else may rename in is a directory they can substitute between the hash and the parse
# (they cannot write into the 0500 copy directory, but they can swap a directory that holds it).
# Round 7 checked the immediate parent only, and a 0777 GRANDPARENT passed with a 0755 parent and
# a 0755 snapshot root (review 8). The walk starts at the RESOLVED path - symlinks followed, since
# what matters is where the copies really lie - and goes up to "/". A directory is untrusted when
#   * it belongs to somebody other than this user and not to root: its owner may rename in it
#     whatever its mode says (root can do anything anyway, and every machine's / is root's);
#   * it is world-writable without the sticky bit;
#   * it is group-writable without the sticky bit and that group grants write to somebody else.
# The sticky bit makes a writable directory safe (only the owner of an entry may rename it), which
# is why /tmp (1777) passes this check - it is refused as a snapshot directory for its own reason,
# that a read's copies do not belong on the OS's shared disk.
.ctfst_snap_check_ancestors <- function(root) {
  rp <- .ctfst_resolve(root)
  anc <- .ctfst_ancestors(rp)
  if (!length(anc)) return(invisible(rp))
  info <- file.info(anc)
  if (!isTRUE(info$isdir[1]))
    stop("The fst count table snapshot directory ", rp, " cannot be used: its parent ", anc[1],
         " does not exist", .ctfst_free_note(anc[1]), ". Create it, or point",
         " options(ORFik.ctfst_snapshot_dir = ) (or ORFIK_CTFST_SNAPSHOT_DIR) at a private",
         " directory on the drive that holds the table.")
  me <- .ctfst_user()
  advice <- function(p) paste0(" Point options(ORFik.ctfst_snapshot_dir = ) (or",
                               " ORFIK_CTFST_SNAPSHOT_DIR) at a private directory of yours on the",
                               " drive that holds the table, or make ", p, " private.")
  for (i in seq_along(anc)) {
    if (!isTRUE(info$isdir[i])) next
    m <- as.integer(info$mode[i])
    sticky <- bitwAnd(m, 512L) != 0L
    what <- if (i == 1L) "its parent " else "the directory "
    # an ancestor whose owner is somebody else can be renamed by that owner whatever its mode
    # says. root is trusted (it can do anything anyway), and so is an owner this namespace cannot
    # resolve: uid 65534 (nobody) is what every host uid outside the map looks like inside a user
    # namespace, and NFS with root squash does the same - refusing those would refuse every read
    # made inside a container's own user namespace.
    uid <- suppressWarnings(as.integer(info$uid[i]))
    if (!is.na(info$uname[i]) && !identical(info$uname[i], me) &&
        !is.na(uid) && !(uid %in% c(0L, 65534L)))
      stop("The fst count table snapshot directory ", rp, " cannot be used: ", what, anc[i],
           " above it belongs to ", info$uname[i], " and not to ", me, " or root, so its owner",
           " can rename the private copy a read has already hashed out of the way and put their",
           " own in its place", .ctfst_free_note(anc[i]), ".", advice(anc[i]))
    if (!sticky && bitwAnd(m, 2L) != 0L)
      stop("The fst count table snapshot directory ", rp, " cannot be used: ", what, anc[i],
           " above it is world-writable without the sticky bit (mode ", format(info$mode[i]),
           "), so another user may rename entries there and substitute the private copy a read",
           " has already hashed between the hash and the parse", .ctfst_free_note(anc[i]),
           ". Run 'chmod o-w ", anc[i], "' or 'chmod +t ", anc[i], "' (sticky, as /tmp is).",
           advice(anc[i]))
    if (!sticky && bitwAnd(m, 16L) != 0L) {
      w <- .ctfst_group_writers(info$grname[i])
      others <- if (is.null(w)) paste0("the group ", info$grname[i],
                                       " could not be resolved") else setdiff(w, me)
      if (length(others))
        stop("The fst count table snapshot directory ", rp, " cannot be used: ", what, anc[i],
             " above it is group-writable without the sticky bit (mode ", format(info$mode[i]),
             ", group ", info$grname[i], ") and that group grants write to somebody else (",
             paste(others, collapse = ", "), "), who may rename entries there and substitute the",
             " private copy a read has already hashed between the hash and the parse",
             .ctfst_free_note(anc[i]), ". Run 'chmod g-w ", anc[i], "' or 'chmod +t ", anc[i],
             "'.", advice(anc[i]))
    }
  }
  invisible(rp)
}

# The directory the copies of this table's reads are made in, as a RESOLVED absolute path (every
# caller works on that, never on the path as given). One that this read CREATES is made private
# (and the mode is verified); one that is already there is only checked, never chmodded - a reader
# does not change the permissions of a directory somebody else set up, it refuses it and says what
# to set. Every refusal reports the room on the drive, so one message explains both a directory
# that cannot be used and one that has no space left.
.ctfst_snap_root <- function(near = NULL) {
  d <- getOption("ORFik.ctfst_snapshot_dir", NULL)
  if (length(d) != 1L || !is.character(d) || is.na(d) || !nzchar(d)) {
    e <- Sys.getenv("ORFIK_CTFST_SNAPSHOT_DIR")
    d <- if (nzchar(e)) e else .ctfst_snap_default_dir(near)
  }
  d <- .ctfst_resolve(d)
  # the whole chain above it, before anything is created in it
  .ctfst_snap_check_ancestors(d)
  existed <- dir.exists(d)
  if (!existed) dir.create(d, recursive = FALSE, showWarnings = FALSE, mode = "0700")
  if (!dir.exists(d))
    stop("Could not create the snapshot directory ", d, " that fst count table reads copy the",
         " files they parse into (no permission, or no room)", .ctfst_free_note(dirname(d)),
         ". Create it yourself, or point options(ORFik.ctfst_snapshot_dir = ) (or",
         " ORFIK_CTFST_SNAPSHOT_DIR) at a private directory on a data drive - a read never falls",
         " back to /tmp, which on a shared machine is the OS's disk and not yours to fill.")
  if (existed) {
    info <- file.info(d)
    if (!identical(info$uname[1], .ctfst_user()))
      stop("The fst count table snapshot directory ", d, " belongs to ", info$uname[1],
           ", not to ", .ctfst_user(), ": a read must own the copies it hashes and parses",
           .ctfst_free_note(d), ". Point options(ORFik.ctfst_snapshot_dir = ) (or",
           " ORFIK_CTFST_SNAPSHOT_DIR) at a private",
           " directory of yours on the drive that holds the table.")
    m <- as.integer(info$mode)
    # what matters is who may WRITE there: a group or world writable directory lets somebody else
    # rename the 0500 copy directory out of the way and put their own in its place, between the
    # hash and the parse. Being readable by others is not an integrity problem (the table itself
    # is readable), and the owner must be able to write, so a read-only directory is refused too.
    if (bitwAnd(m, 18L) != 0L || bitwAnd(m, 448L) != 448L)
      stop("The fst count table snapshot directory ", d, " is ", format(info$mode),
           " and cannot be used: a read copies every file it parses there, so it must be writable",
           " by you (rwx) and by nobody else - anyone who may write there could substitute the",
           " copy a read has already hashed", .ctfst_free_note(d), ". Run 'chmod 0700 ", d,
           "' (or at least u+rwx,go-w),",
           " or point options(ORFik.ctfst_snapshot_dir = ) (or ORFIK_CTFST_SNAPSHOT_DIR) at a",
           " private directory on the drive that holds the table. (This read does not change the",
           " mode of a directory it did not make.)")
  } else {
    # a umask that takes the owner's own bits away (0777 does) leaves a directory that even its
    # owner cannot write into: dir.create() applies the umask, so set the mode and check it
    .ctfst_snap_force_mode(d, "0700", 448L, "the snapshot directory")
  }
  .ctfst_snap_sweep(d)
  d
}

# Is a pid of this host running? Unknown counts as running: a copy is never deleted on a guess.
.ctfst_pid_alive <- function(pid) {
  if (is.na(pid)) return(TRUE)
  if (dir.exists("/proc")) return(dir.exists(file.path("/proc", pid)))
  st <- suppressWarnings(tryCatch(system2("kill", c("-0", pid), stdout = FALSE, stderr = FALSE),
                                  error = function(e) NA_integer_))
  !identical(st, 1L)
}

# Who removes a snapshot directory, decided here and documented in countTable_fst():
#   * the read that made it, as soon as its file has been parsed, error or not
#     (.ctfst_snap_release() from on.exit); this is the only case in a normal session;
#   * any later read of the SAME USER, for a copy nobody holds the lock of any more - a reader
#     that was killed (a SIGKILL measured here left 51 MB of a half-made copy and 1.1 GB of a
#     file being parsed), or one that could not remove its own copy. The kernel released its
#     flock(2) when it died, so the copy is collectable at once and no age or pid is guessed at.
#     The default directory is per table and per user rather than per tempdir(), so the next read
#     of that table is such a reader - nothing has to go looking through a dead session's
#     tempdir() for it.
#   * for a directory with no lock file (an older ORFik's, or one whose maker died in the moment
#     between creating it and locking it), the old rule: this user's, older than max_age (300 s -
#     a whole 1 GB column file is read in about two), and either this pid's or a pid that is gone.
# Nobody else: a copy whose lock cannot be taken, or of another user, or with a name this reader
# does not write, is never touched (an earlier sweep deleted another reader's live copy aged 305 s
# and an unrelated file called snapnotes). The lock is what keeps a live copy safe - a pid is not
# unique across the containers of this server, and comparing it to Sys.getpid() deleted a live
# copy of a reader in another PID namespace (review 8).
.ctfst_snap_sweep <- function(root, max_age = 300) {
  root <- .ctfst_resolve(root)
  dirs <- list.files(root, pattern = .CTFST_SNAP_RE, full.names = TRUE)
  if (length(dirs)) {
    dirs <- vapply(dirs, .ctfst_resolve, character(1), USE.NAMES = FALSE)
    dirs <- dirs[vapply(dirs, function(p) is.null(.ctfst_snap_live[[p]]), logical(1))]
  }
  if (!length(dirs)) return(invisible(0L))
  info <- file.info(dirs)
  age <- as.numeric(difftime(Sys.time(), info$mtime, units = "secs"))
  pid <- suppressWarnings(as.integer(sub("^.*_([0-9]+)_[A-Za-z0-9]+$", "\\1", basename(dirs))))
  me <- .ctfst_user()
  gone <- 0L
  for (i in seq_along(dirs)) {
    if (!isTRUE(info$isdir[i])) next
    if (!identical(info$uname[i], me)) next
    claim <- .ctfst_snap_claim(dirs[i])
    if (identical(claim$state, "busy")) next                 # somebody is parsing that copy
    if (identical(claim$state, "held")) {                    # its owner is gone or finished
      .ctfst_snap_remove(dirs[i], fd = claim$fd)
      gone <- gone + 1L
      next
    }
    if (is.na(age[i]) || age[i] <= max_age) next             # no lock file: the old rule
    if (is.na(pid[i])) next
    if (pid[i] != Sys.getpid() && .ctfst_pid_alive(pid[i])) next
    .ctfst_snap_remove(dirs[i])
    gone <- gone + 1L
  }
  invisible(gone)
}

# A private copy of one file. The returned path carries the directory to remove afterwards in
# attr(, "snapshot_dir"), so .ctfst_snap_release() is the only cleanup a caller needs.
# near: the table's root directory, which says what drive the copy is made on (see above).
.ctfst_snapshot <- function(path, rel = basename(path), near = NULL) {
  if (!.ctfst_snapshots_on()) return(path)
  root <- .ctfst_snap_root(near)
  dir <- tempfile(paste0(.CTFST_SNAP_PREFIX, "_", Sys.getpid(), "_"), tmpdir = root)
  if (!dir.create(dir, recursive = FALSE, showWarnings = FALSE, mode = "0700"))
    stop("Could not create a private snapshot directory in ", root, " for the fst count table",
         " file ", path, " (no permission, or no room)", .ctfst_free_note(root), ": a read hashes",
         " and parses that copy, so it cannot read the file at all.")
  # registered before anything else can fail, under the RESOLVED path a sweep would see: a sweep
  # never takes a directory this process holds, and every way out of this function removes it
  # (here, or .ctfst_snap_release() in the caller)
  dir <- .ctfst_resolve(dir)
  assign(dir, NA_integer_, envir = .ctfst_snap_live)
  ok <- FALSE
  on.exit(if (!ok) .ctfst_snap_remove(dir), add = TRUE)
  # and held with a real lock for as long as the copy is in use: that, and not the pid in its
  # name, is what stops another reader's sweep from taking it (see .CTFST_SNAP_LOCK)
  assign(dir, .ctfst_snap_hold(dir), envir = .ctfst_snap_live)
  .ctfst_snap_force_mode(dir, "0700", 448L, "the private snapshot directory")
  dest <- file.path(dir, basename(rel))
  cp <- isTRUE(suppressWarnings(file.copy(path, dest, overwrite = FALSE,
                                          copy.mode = FALSE, copy.date = FALSE)))
  if (!cp || !file.exists(dest)) {
    free <- .ctfst_free_gb(root)
    need <- file.size(path)
    # a umask that takes the owner's own bits away makes the new file unwritable for its own
    # creator: say so rather than blame the disk
    um <- tryCatch(as.integer(Sys.umask(NA)), error = function(e) 0L)
    stop("The fst count table file ", path, " could not be copied to a private snapshot in ",
         root, " (missing, unreadable, or no room",
         if (bitwAnd(um, 448L) != 0L)
           paste0("; the umask of this session, ", format(as.octmode(um)), ", takes the owner's",
                  " own permissions away from new files - set Sys.umask(\"0077\")") else "",
         if (!is.na(need)) paste0("; it is ", round(need / 1024^2, 1), " MB") else "",
         if (!is.na(free)) paste0(" and ", round(free, 2), " GB are free there") else "",
         "): a read hashes and parses that copy, so it cannot read the file at all. Restore the",
         " file, free space, or point options(ORFik.ctfst_snapshot_dir = ) (or",
         " ORFIK_CTFST_SNAPSHOT_DIR) at a private directory with room on a data drive.")
  }
  # read only, in a directory nothing may be written into: the snapshot is immutable for the
  # time it is hashed and parsed. A rename over it needs write permission on the directory and
  # an open for writing needs it on the file, and the owner is checked for both - so "replace
  # the path the reader is about to parse" fails outright instead of being a race (the review's
  # probe replaces whatever path the reader hands back, which is this copy). Both chmods are
  # verified: a mode that did not take effect is an error, not a snapshot.
  .ctfst_snap_force_mode(dest, "0400", 256L, "the private snapshot")
  .ctfst_snap_force_mode(dir, "0500", 320L, "the private snapshot directory")
  ok <- TRUE
  attr(dest, "snapshot_dir") <- dir
  dest
}

# Remove one snapshot directory (0500 while the copy is in use: see above) and release its lock.
# fd: the lock a sweep took of a copy that is not this process's; otherwise the one registered for
# this process's own copy. The directory is unlinked first - the lock file inside it goes with it.
.ctfst_snap_remove <- function(dir, fd = NULL) {
  if (length(dir) != 1L || is.na(dir) || !nzchar(dir)) return(invisible(FALSE))
  dir <- .ctfst_resolve(dir)
  if (is.null(fd)) fd <- .ctfst_snap_live[[dir]]
  suppressWarnings(Sys.chmod(dir, "0700", use_umask = FALSE))
  unlink(dir, recursive = TRUE, force = TRUE)
  if (!is.null(fd) && !is.na(fd) && as.integer(fd) >= 0L)
    try(ctfst_flock_release(as.integer(fd)), silent = TRUE)
  if (!is.null(.ctfst_snap_live[[dir]])) rm(list = dir, envir = .ctfst_snap_live)
  invisible(TRUE)
}

.ctfst_snap_release <- function(x) {
  d <- attr(x, "snapshot_dir")
  if (!is.null(d) && length(d) && nzchar(d)) .ctfst_snap_remove(d)
  invisible(TRUE)
}

# Check one file and parse it from the snapshot the check was made on, then drop the copy
.ctfst_parse <- function(d, idx, rel, integrity, fun) {
  p <- .ctfst_file(d, idx, rel, integrity)
  on.exit(.ctfst_snap_release(p), add = TRUE)
  fun(p)
}

# One file of a region directory, checked against the manifest before it is read:
#   always      its size and the xxhash64 of the WHOLE file (2.1 GB/s here: 9 ms for a 19 MB
#               human gene chunk, 0.3 ms for a 0.5 MB index file)
#   "full"      + the md5 of the whole file (a cryptographic hash, for a table about to be
#               published or copied; countTable_fst_verify(integrity = "full") is the usual way)
# A file the manifest does not name is not read at all (see .ctfst_check_coverage).
#
# Why the whole file and not its first and last blocks: a single byte flipped in the MIDDLE of a
# data file changes the counts and nothing else notices. fst does not - 25 of 25 single-byte
# flips in the middle of an fst file (compressed and uncompressed) were read back without an
# error and gave different values (logs/round5_fstbits.log) - and a head/tail digest cannot see
# them either, so a read at the old default returned wrong counts for a file it had "checked".
# known_xx: the caller (.ctfst_index) has already hashed this file for the cache key.
# snapshot: TRUE (default) takes a private copy of the file and checks and returns THAT - the
#   path to parse, which the caller releases with .ctfst_snap_release(); a character path is a
#   snapshot the caller has already taken (.ctfst_index takes one snapshot of the three files the
#   mapping comes from); FALSE checks the file where it lies, for a caller that parses nothing.
.ctfst_file <- function(d, idx, rel, integrity = "partial", known_xx = NA_character_,
                        snapshot = TRUE) {
  integrity <- .ctfst_level(integrity)
  f <- file.path(d, rel)
  files <- idx$files
  i <- if (is.null(files)) NA_integer_ else match(rel, files$file)
  if (is.na(i))
    stop("The fst count table in ", d, " needs the file ", rel, ", which its manifest does not",
         " name: rebuild the table with countTable_fst_write()")
  # the snapshot FIRST, and every measurement below on the snapshot: the bytes that are hashed
  # are the bytes the caller parses, whatever happens to the file in the meantime
  own <- isTRUE(snapshot)
  near <- if (!is.null(idx[["root"]])) idx[["root"]] else d
  p <- if (own) .ctfst_snapshot(f, rel, near = near) else if (is.character(snapshot)) snapshot else f
  ok <- FALSE
  on.exit(if (own && !ok) .ctfst_snap_release(p), add = TRUE)
  size <- file.size(p)
  if (!isTRUE(size == files$size[i]))
    stop("The fst count table file ", f, " is incomplete or changed since it was written",
         " (", size, " bytes, manifest says ", files$size[i],
         "): rebuild the table with countTable_fst_write()")
  # known_xx is only ever the hash of the snapshot the caller passed in, never of a path
  got <- if (!is.na(known_xx) && is.character(snapshot) && !own) known_xx else .ctfst_xx(p)
  if (!identical(got, files$xx[i]))
    stop(.ctfst_other_data_msg(f, size, "xxhash64", got, files$xx[i]))
  if (identical(integrity, "full")) {
    got <- unname(tools::md5sum(p))
    if (!identical(got, files$md5[i]))
      stop(.ctfst_other_data_msg(f, size, "md5", got, files$md5[i]))
  }
  ok <- TRUE
  p
}

# A region directory must match its manifest: region, dimensions, files (an old file left by a
# failed rebuild, a truncated file or a renamed directory is an error, never a wrong answer).
# integrity: "size" (default here, one stat per file), "fingerprint" or "full" also hash them.
.ctfst_check_dir <- function(d, region, man, tx, libs, integrity = "size") {
  integrity <- .ctfst_level(integrity)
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
      # a check, not a parse: the files are hashed where they lie (no snapshot to bind)
      for (rel in files$file) .ctfst_file(d, idx, rel, integrity, snapshot = FALSE)
    }
    # exactly the files the manifest names, no more (an extra file used to be a warning)
    .ctfst_check_coverage(d, man)
  }
  if (isTRUE(man[["requires_fst_fork"]]) && !.ctfst_fork_available())
    stop("Libraries were appended to the fst count table in ", d,
         ", which needs the fst fork (append_rows_fst / append_columns_fst) to be read")
  invisible(TRUE)
}

# What the source count table was when the fst table was written: its size, its mtime and the
# xxhash64 of its first and last blocks. The digest is why a replaced source is DETECTED and not
# merely described: a source rewritten with the same size and mtime (or one replaced in the second
# between the writer reading it and stat'ing it) differs in its first blocks.
.ctfst_source_info <- function(source, measured = "read by the writer") {
  if (is.null(source) || !is.character(source) || !length(source) || is.na(source[1L]) ||
      !nzchar(source[1L]) || !file.exists(source[1L])) return(NULL)
  info <- file.info(source[1L], extra_cols = FALSE)
  list(path = normalizePath(source[1L]), size = as.numeric(info$size),
       mtime = as.numeric(info$mtime), xxfp = .ctfst_xx_fp(source[1L]), measured = measured)
}

# Is the table older than the count table it was built from? (a rebuild that failed leaves the
# old files in place, and a caller would read them as current). Size and mtime first, then the
# head/tail digest, which costs about a millisecond and catches a source replaced in place.
.ctfst_check_source <- function(d, man, allow_stale = FALSE) {
  # [["..."]]: man$source would partially match man$source_type
  src <- man[["source"]]
  if (is.null(src) || is.null(src$path) || !nzchar(src$path) || !file.exists(src$path))
    return(invisible(FALSE))
  info <- file.info(src$path, extra_cols = FALSE)
  how <- character()
  if (!isTRUE(as.numeric(info$size) == as.numeric(src$size)))
    how <- c(how, paste0("size ", src$size, " -> ", info$size))
  if (!isTRUE(abs(as.numeric(info$mtime) - as.numeric(src$mtime)) < 1e-3))
    how <- c(how, paste0("mtime ",
                         format(as.POSIXct(src$mtime, origin = "1970-01-01", tz = "UTC"), tz = "UTC"),
                         " -> ", format(info$mtime, tz = "UTC")))
  if (!length(how) && !is.null(src[["xxfp"]]) && !is.na(src[["xxfp"]])) {
    got <- .ctfst_xx_fp(src$path)
    if (!identical(got, src[["xxfp"]]))
      how <- c(how, paste0("same size and mtime, but its first and last blocks hash to ", got,
                           " instead of ", src[["xxfp"]]))
  }
  if (!length(how)) return(invisible(FALSE))
  msg <- paste0("The fst count table in ", d, " is stale: its source ", src$path,
                " changed after the table was written (", paste(how, collapse = ", "),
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

# Where the region of a table is, and what state it is in.
#
# pending = NA: the region entry is there (a symlink to a generation, or a plain directory).
# pending != NA: an interrupted swap has not been finished, and this is the pending data, read
# where it lies. recover = TRUE (writers only, with the region's writer lock) finishes the swap
# first; a reader never does, because that rename can roll a newer published generation back.
.ctfst_locate <- function(path, region, recover = FALSE, lock = NULL) {
  if (is(path, "experiment")) path <- countTable_fst_dir(path)
  stopifnot(is.character(path), length(path) == 1L)
  # the second root: a QC folder given instead of the fst directory
  for (root in c(path, file.path(path, "countTable_fst"))) {
    d <- file.path(root, region)
    if (file.exists(file.path(d, "manifest.rds")))
      return(list(dir = d, root = root, region = region, pending = NA_character_))
    if (file.exists(.ctfst_swap_marker(root, region))) {
      if (isTRUE(recover)) {
        .ctfst_recover_swap(root, region, lock = lock)
        if (file.exists(file.path(d, "manifest.rds")))
          return(list(dir = d, root = root, region = region, pending = NA_character_))
      }
      p <- .ctfst_pending_dir(root, region)
      if (!is.null(p)) {
        message("- fst count table ", d, ": an interrupted swap was not finished; reading the ",
                p$what, " (", basename(p$dir), ") where it lies, without changing anything.",
                " countTable_fst_recover() finishes the swap.")
        return(list(dir = p$dir, root = root, region = region, pending = p$what))
      }
      stop("The fst count table ", d, " is in the middle of an interrupted swap and neither the",
           " new generation nor the directory it replaced is whole: restore one of them by hand,",
           " or rebuild with countTable_fst_write().")
    }
  }
  stop("No fst count table for region '", region, "' in ", path, " (countTable_fst_write())")
}

.ctfst_region_dir <- function(path, region) .ctfst_locate(path, region)$dir

# The directory a region entry resolved to must be this table's own data. A region entry that is a
# SYMLINK must point at a generation in this table's own generation store, under the name the
# manifest there gives (a link to another table's store, to a generation restored under a
# different name, or to a plain foreign directory anywhere else, is otherwise read as if it were
# this table - a silent wrong answer: an external link to a copied generation returned another
# table's counts). A region entry that is a plain DIRECTORY is the table itself: that is how a
# table written before generations existed looks, and how a tree copied with a tool that follows
# symlinks (cp -L, rsync -L, a zip) arrives, so it is read as it lies.
#
# Decided on Sys.readlink() of the entry, not on the resolved path: normalizePath() of the entry
# follows the link too, so a link and the directory it points at cannot be told apart by it.
# When the entry is missing (an interrupted swap, whose pending data is read where it lies) the
# strict rule applies: that data must be in this table's own store, and the only directory there
# that may carry a name other than the one its manifest records is the one THIS region's own swap
# marker says was moved aside (pending = "replaced directory"). There is no exception by name: a
# generation of another table copied in under a "legacy-" name used to be read as this table and
# returned the other table's counts, and countTable_fst_verify() passed on it.
.ctfst_check_identity <- function(data_dir, root, region, man, pending = NA_character_) {
  gen <- man[["generation"]]
  if (is.null(gen) || !nzchar(as.character(gen)))
    stop("The fst count table in ", data_dir, " records no generation in its manifest: it was",
         " written by an older version of this format. Rebuild it with countTable_fst_write()",
         " (massiveNGSpipe: collection_count_fst()).")
  entry <- file.path(root, region)
  link <- suppressWarnings(tryCatch(Sys.readlink(entry), error = function(e) NA_character_))
  plain_dir <- (is.na(link) || !nzchar(link)) && dir.exists(entry)
  store <- normalizePath(.ctfst_gen_store(root, region), mustWork = FALSE)
  in_store <- identical(normalizePath(dirname(data_dir), mustWork = FALSE), store)
  # a plain region directory that is not itself inside the generation store: the table as it lies
  # (a tree copied with cp -L / rsync -L / a zip, which is how a copy of a published table arrives)
  if (plain_dir && !in_store &&
      identical(data_dir, normalizePath(entry, mustWork = FALSE))) return(invisible(FALSE))
  if (!in_store)
    stop("The fst count table region ", entry, " resolves to ", data_dir,
         ", which is not in its own generation store (", store, "): it points at another table.",
         " Rebuild it with countTable_fst_write(), or fix the link.")
  if (!identical(basename(data_dir), as.character(gen)) &&
      !identical(as.character(pending), "replaced directory"))
    stop("The fst count table directory ", data_dir, " is not the generation its manifest names (",
         gen, "): a generation of another table or another write was put in its place. Rebuild it",
         " with countTable_fst_write(), or restore the generation.")
  invisible(TRUE)
}

# The two files the index is parsed from, and the three files whose CONTENT keys the cache (the
# manifest is one of them: a changed manifest must not be read through a cached parse either).
.CTFST_INDEX_FILES <- c("transcripts.fst", "libraries.fst")
.CTFST_KEY_FILES <- c("manifest.rds", .CTFST_INDEX_FILES)

# Drop every cached index of a region (all its generations). Called when a region is published,
# recovered or verified. With a content key this is belt and braces - a changed file is a miss
# anyway - but it keeps the cache at one entry per region.
.ctfst_cache_drop <- function(root, region) {
  prefix <- paste(normalizePath(root, mustWork = FALSE), region, "", sep = "\x1f")
  for (k in ls(.ctfst_cache)) if (startsWith(k, prefix)) rm(list = k, envir = .ctfst_cache)
  invisible(TRUE)
}

# Index tables of a region directory (transcripts, libraries, manifest), cached per region.
#
# The cache is keyed on the CONTENT of the three files the mapping comes from: the xxhash64 of
# manifest.rds, transcripts.fst and libraries.fst, hashed on every call (5 MB and ~2 ms for a
# 6827-library human table). That is the correctness of this reader: a cache hit is, by
# construction, the parse of the bytes that are on disk now, so no size, mtime, inode or path is
# trusted, and a file restored, replaced or repaired is a MISS that parses again with every check.
# The metadata-keyed version served a parse of corrupt bytes after the file had been put back
# (library A returned library C's counts for the rest of the session, at integrity = "full").
#
# A miss parses the three files from ONE private snapshot (.ctfst_snapshot) and keys the entry on
# the hash of that snapshot, so the key cannot be the hash of one set of bytes while the entry
# holds the parse of another: a review paused a read between the checks and the parse, replaced
# libraries.fst atomically, and got library C's counts for library A - and kept getting them
# after the original bytes were put back, because the key was the hash of the restored file.
#
# region and root are given because the directory may be a pending generation
# (.ctfst_gen/<region>/<stamp>) and not the region entry itself; pending comes from
# .ctfst_locate() and says which of those it is.
.ctfst_index <- function(d, region = basename(d), root = dirname(d), integrity = "partial",
                         pending = NA_character_) {
  integrity <- .ctfst_level(integrity)
  root <- normalizePath(root, mustWork = FALSE)
  # the generation this region entry resolves to now: every file of one read then comes from the
  # same generation, so a swap during a read cannot mix two of them
  data_dir <- normalizePath(d, mustWork = TRUE)
  key_paths <- file.path(data_dir, .CTFST_KEY_FILES)
  xx <- vapply(key_paths, .ctfst_xx, character(1), USE.NAMES = FALSE)
  if (anyNA(xx))
    stop("The fst count table in ", data_dir, " has no ",
         paste(.CTFST_KEY_FILES[is.na(xx)], collapse = ", "),
         ": rebuild it with countTable_fst_write(), or - if a writer published a new generation",
         " while this one was being read and removed it (keep_generations) - read it again.")
  # The snapshot mode is part of the key: a parse made where the files lie must never answer a
  # read that asks for a snapshot. With snapshots off a review swapped libraries.fst after the
  # checks and got library 7; it put the original bytes back, turned snapshots ON, and still got
  # 7 at integrity = "full", because the poisoned entry was keyed on the hash of the restored
  # bytes and nothing said how it had been parsed. Read once: one read is all snapshot or none.
  snap_mode <- .ctfst_snap_mode()
  key <- paste(c(root, region, data_dir, snap_mode, xx), collapse = "\x1f")
  hit <- .ctfst_cache[[key]]
  # A hit is served only for the level it was parsed at: the hashes above were measured on the
  # files as they lie, so they are the right lookup (a hit is the parse of bytes with that hash)
  # but they are not a snapshot, and a stronger level must compare the md5 of bytes it parses.
  # A read that asks for more than the cached parse was checked with is therefore a miss.
  if (!is.null(hit) && .ctfst_level_rank(integrity) <= .ctfst_level_rank(hit$integrity)) {
    # A warm read checks what a cold read checks: the directory still has exactly the files the
    # manifest names, at the sizes it names (58 stats and one list.files, ~0.3 ms for a human
    # table). Without it a session that had read a region once answered from its cached index
    # while a sibling file of the same region was torn or gone.
    .ctfst_check_dir(data_dir, region, hit$manifest, hit$tx, hit$libs)
    return(hit)
  }
  .ctfst_cache_drop(root, region)
  # ONE immutable snapshot of the three files the mapping comes from, the manifest included.
  # Everything below - the hashes, the md5s of "full", readRDS(), read_fst() and the cache key -
  # is of these copies, so a file replaced between the check and the parse cannot be parsed at
  # all, and a cached parse can only ever be keyed on the hash of the bytes it was parsed from.
  # built one at a time with the cleanup already registered: a failure on the second or third
  # copy (a full disk) used to leak the ones before it
  snaps <- list()
  on.exit(lapply(snaps, .ctfst_snap_release), add = TRUE)
  for (i in seq_along(.CTFST_KEY_FILES))
    snaps[[.CTFST_KEY_FILES[i]]] <- .ctfst_snapshot(key_paths[i], .CTFST_KEY_FILES[i], near = root)
  xx <- vapply(snaps, .ctfst_xx, character(1), USE.NAMES = FALSE)
  if (anyNA(xx))
    stop("The fst count table in ", data_dir, " has no ",
         paste(.CTFST_KEY_FILES[is.na(xx)], collapse = ", "), ": rebuild it with",
         " countTable_fst_write(), or read it again.")
  key <- paste(c(root, region, data_dir, snap_mode, xx), collapse = "\x1f")
  man <- readRDS(snaps[["manifest.rds"]])
  if (!identical(man$format, "ORFik countTable_fst"))
    stop("Not an fst count table: ", file.path(data_dir, "manifest.rds"))
  if (!isTRUE(as.integer(man$version) == countTable_fst_version()))
    stop("The fst count table in ", d, " is format version ", man$version, "; this ORFik reads",
         " version ", countTable_fst_version(), " (an older table does not record everything a",
         " read checks). Rebuild it with countTable_fst_write() (massiveNGSpipe:",
         " collection_count_fst()).")
  .ctfst_check_identity(data_dir, root, region, man, pending)
  .ctfst_check_digests(data_dir, man)
  .ctfst_check_coverage(data_dir, man)
  val <- new.env(parent = emptyenv())
  val$dir <- data_dir; val$region <- region; val$root <- root; val$manifest <- man
  # expected size and digests of every file, checked again when the file is opened (a file
  # truncated or replaced during a session, by a killed copy or a same-size file of another
  # table, must not be read as if it were the one that was written)
  val$files <- .ctfst_files_table(man)
  val$fp_blocks <- if (is.null(man[["fp_blocks"]])) .CTFST_FP else man[["fp_blocks"]]
  val$integrity <- integrity
  val$snapshots <- snap_mode   # part of the key above: see .ctfst_snap_mode()
  # the two index files, against the manifest, on the snapshot that was hashed for the key: the
  # bytes this parse comes from are the bytes of the table the manifest describes - not merely
  # bytes of the right size, and not bytes that were there when they were hashed
  parsed <- vapply(.CTFST_INDEX_FILES, function(rel)
    .ctfst_file(data_dir, val, rel, integrity, xx[match(rel, .CTFST_KEY_FILES)],
                snapshot = snaps[[rel]]), character(1))
  tx <- fst::read_fst(parsed[["transcripts.fst"]], as.data.table = TRUE)
  libs <- fst::read_fst(parsed[["libraries.fst"]], as.data.table = TRUE)
  .ctfst_check_dir(data_dir, region, man, tx, libs)
  val$tx <- tx; val$libs <- libs
  val$tx_pos <- stats::setNames(seq_len(nrow(tx)), tx$tx_name)
  val$gene_rows <- NULL  # split by gene on the first query of many genes (~0.2 s for 100k rows)
  # one entry per region (.ctfst_cache_drop() above removed the older keys of this region)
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
  # an identifier is compared exactly, so one that is not a key in the first place (padded, or a
  # word standing for a missing value) must be refused instead of silently missing or matching
  norm <- .ctfst_norm_key(ids)
  off <- base::which(is.na(norm) | norm != ids)
  if (length(off))
    stop("Library identifier(s) that cannot name a library: '",
         paste(utils::head(ids[off], 5L), collapse = "', '"),
         "' (leading or trailing spaces, or a word that stands for a missing value). Give the Run",
         " exactly as the table has it, or select by position.")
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
    x <- .ctfst_parse(d, idx, "by_library.fst", integrity,
                      function(p) fst::read_fst(p, columns = cols, from = from, to = to))
    m <- matrix(unlist(x, use.names = FALSE), nrow = to - from + 1L, ncol = length(cols))
    if (!identical(rows, seq.int(from, to))) m <- m[rows - from + 1L, , drop = FALSE]
  } else if (!is.null(rows)) {
    m <- matrix(vector(man$type, 0L), 0L, length(cols))
  } else {
    x <- .ctfst_parse(d, idx, "by_library.fst", integrity,
                      function(p) fst::read_fst(p, columns = cols))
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
    x <- .ctfst_parse(d, idx, file.path("by_gene", .ctfst_part(as.integer(names(by_chunk)[i]))),
                      integrity, function(p) fst::read_fst(p, columns = cols))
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
#' @param integrity which md5 a read compares on top of the content check it always makes.
#' Whatever the level, a read copies every file it parses to a private temporary file and
#' compares the size and the xxhash64 of the WHOLE of that copy with what the writer recorded
#' (2.1 GB/s for the hash; the copy of an 18 MB human gene chunk costs about 19 ms more), so the
#' bytes that are checked are the bytes that are parsed - a file replaced between the check and
#' the parse cannot be parsed at all. The hash of manifest.rds, transcripts.fst and libraries.fst
#' is also the key of the index cache, so a cached parse can only ever be served for the bytes it
#' was parsed from. The levels add:
#' \itemize{
#'   \item "size": no md5 (the name is historical - the content is hashed whole at this level
#'     too); the cheapest read that is still content-checked
#'   \item "partial" (default, also under its old name "fingerprint"): the md5 of the first
#'     256 KiB and the last 64 KiB of every file opened
#'   \item "full": md5 of every whole file the read opens, index files included. md5 is a
#'     cryptographic hash, which xxhash64 is not (an accidental xxhash64 collision between two
#'     fst files is about 1 in 2^64; a crafted one is possible, by someone who could rewrite the
#'     manifest anyway).
#' }
#' Set another default with \code{options(ORFik.ctfst_integrity = ...)}.
#' \code{\link{countTable_fst_verify}} checks every file of a table at once, which is what to run
#' before a table is published or copied (it hashes the files where they lie: it parses nothing).
#'
#' The private copies are made beside the table, on the drive that already holds it:
#' \code{<parent of path>/.ORFik_ctfst_snapshots_<user>} (never \code{tempdir()} or \code{/tmp},
#' which on a shared machine is the OS's disk - a library-layout read copies about a gigabyte).
#' \code{options(ORFik.ctfst_snapshot_dir = )} or the environment variable
#' \code{ORFIK_CTFST_SNAPSHOT_DIR} put them somewhere else; that directory must be yours and
#' writable by nobody else, and so must EVERY directory above it, up to \code{/} (one that is
#' group- or world-writable without the sticky bit, or that belongs to another user, is refused:
#' whoever may rename there could substitute the copy between the hash and the parse - a
#' group-writable directory whose group grants write to nobody but its owner, as the 02775
#' \code{<user>:<user>} data directories of a server are, is private in that sense and passes).
#' The check follows symlinks and uses the resolved path. The directory must also have room for
#' the largest file a read opens (one gene chunk, or the whole column file of a library-layout
#' read). A directory that is missing, not private or full is an error naming it, what to set and
#' how much room the drive has; a read never falls back to \code{/tmp}.
#'
#' A copy is removed as soon as its file has been parsed, error or not. While it is in use the
#' read holds an \code{flock(2)} on a lock file inside it, and a later read of the same table by
#' the same user removes a copy only when it can TAKE that lock: a copy somebody is parsing is
#' never touched, and a copy left behind by a reader that was KILLED is collectable at once,
#' because the kernel releases an flock when the process holding it dies. (A pid cannot do that
#' job: on a machine where the same user runs in several containers, two readers in separate PID
#' namespaces both had pid 1 and one deleted the other's live copy.) A copy of another user, or
#' any other file in the directory, is never touched.
#'
#' \code{options(ORFik.ctfst_snapshot = FALSE)} parses the files where they lie, as before: it
#' saves the copy, and it is only safe for a table that no build can replace while it is being
#' read. The mode is part of the index cache key, so a parse made with snapshots off can never
#' answer a read made with them on (and the other way round).
#'
#' What a read can see while a build of the same region runs: readers take no lock and never
#' rename anything, and a publish is one \code{rename()} of the region entry, so a reader
#' resolves either the whole old or the whole new generation and every file of one read comes
#' from the directory it resolved at the start, each copied, checked against the manifest of THAT
#' directory and parsed from the copy. Two things a concurrent build can do to a read in progress: remove the generation
#' it resolved (only when more than \code{keep_generations} writes land during one read), and
#' leave the region entry missing for the moment of a first swap over a plain directory. Both
#' end as an error naming the file or the swap - never as counts mixed from two generations, and
#' never as another table's counts. \code{\link{countTable_fst_recover}} and the builder are
#' the only things that rename, and they hold the region's writer lock.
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
                           integrity = getOption("ORFik.ctfst_integrity", "partial")) {
  type <- match.arg(type); layout <- match.arg(layout)
  integrity <- .ctfst_level(integrity)
  loc <- .ctfst_locate(path, region)
  d <- loc$dir
  idx <- .ctfst_index(d, loc$region, loc$root, integrity, loc$pending)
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
  loc <- .ctfst_locate(path, region)
  idx <- .ctfst_index(loc$dir, loc$region, loc$root, pending = loc$pending)
  .ctfst_check_source(loc$dir, idx$manifest, allow_stale)
  switch(what, transcripts = data.table::copy(idx$tx), libraries = data.table::copy(idx$libs),
         manifest = idx$manifest)
}

# A library key as it is compared: trimmed, with the values that cannot be a key treated as
# missing. " ", "X " and "X" must not be three different libraries, and "NA" / "NaN" / "NULL" /
# "N/A" / "none" are what a missing value looks like after a spreadsheet or CSV round trip.
.CTFST_NOT_A_KEY <- c("na", "nan", "null", "n/a", "none")

.ctfst_norm_key <- function(x) {
  # [\\h\\v] (perl): every Unicode space, the no-break space included. trimws() leaves U+00A0
  # in place, and "X" followed by U+00A0 must not be a library of its own next to "X".
  v <- gsub("^[\\h\\v]+|[\\h\\v]+$", "", as.character(x), perl = TRUE)
  v[is.na(v) | !nzchar(v) | tolower(v) %in% .CTFST_NOT_A_KEY] <- NA_character_
  v
}

# The fold two keys are compared with when the question is "is this the same name written
# differently" - never to match an identifier, which stays exact. It removes the differences that
# are a typo far more often than two libraries: upper/lower case, the Unicode form of the same
# letter (U+00E9, or e followed by the combining accent U+0301), compatibility spellings (a
# no-break space, a full-width letter), spaces inside the key, and trailing dots (a spreadsheet
# writes "SRR1." for "SRR1"). Two libraries whose keys fold to the same string cannot be told
# apart by a human reading a table, by a case-insensitive file system or by a spreadsheet, so
# they are refused by name.
.ctfst_fold_key <- function(x) {
  v <- .ctfst_norm_key(x)
  v <- if (requireNamespace("stringi", quietly = TRUE))
    stringi::stri_trans_nfkc_casefold(v) else tolower(v)
  v <- gsub("[\\h\\v]+", "", v, perl = TRUE)
  v <- sub("[.]+$", "", v)
  v[!is.na(v) & !nzchar(v)] <- NA_character_
  v
}

# The key an append would identify libraries by: Run when either side has a Run column, else the
# column label. countTable_fst_append() is disabled, so nothing calls this in normal operation;
# it is kept (and tested) because it is the check any future append has to pass first.
# It must be a complete unique key on BOTH sides, else the append is refused naming
# the offending rows: when some libraries have a Run and others do not, no key is total, so a
# library that the table already has can slip past the duplicate check (and a repeated Run makes
# those libraries unreadable by Run afterwards). Keys are compared normalised (see
# .ctfst_norm_key), so a padded "X " or a literal "NA" is not a new library.
.ctfst_append_key <- function(libs, new) {
  use_run <- "Run" %in% names(libs) || "Run" %in% names(new)
  what <- if (use_run) "Run" else "column name"
  pull <- function(t) {
    v <- if (use_run) t[["Run"]] else t[["colname"]]
    if (is.null(v)) rep(NA_character_, nrow(t)) else as.character(v)
  }
  raw_old <- pull(libs); raw_new <- pull(new)
  key_old <- .ctfst_norm_key(raw_old); key_new <- .ctfst_norm_key(raw_new)
  faults <- function(k, raw, side) {
    msgs <- character()
    miss <- base::which(is.na(k))
    if (length(miss)) {
      shown <- unique(raw[miss][!is.na(raw[miss]) & nzchar(raw[miss])])
      msgs <- c(msgs, paste0(length(miss), " of the ", side, " have no usable ", what, " (row(s) ",
                             paste(utils::head(miss, 10L), collapse = ", "),
                             if (length(miss) > 10L) ", ..." else "", ")",
                             if (length(shown)) paste0(", and '",
                                paste(utils::head(shown, 3L), collapse = "', '"),
                                "' does not name a library") else ""))
    }
    reps <- unique(k[duplicated(k) & !is.na(k)])
    if (length(reps))
      msgs <- c(msgs, vapply(utils::head(reps, 5L), function(v)
        paste0(side, " repeat ", what, " '", v, "' (row(s) ",
               paste(base::which(k == v), collapse = ", "), ")"), character(1)))
    fold <- .ctfst_fold_key(k)
    near <- setdiff(unique(fold[duplicated(fold) & !is.na(fold)]), .ctfst_fold_key(reps))
    if (length(near))
      msgs <- c(msgs, vapply(utils::head(near, 5L), function(v)
        paste0(side, " have ", what, "s that differ only in case, spacing, trailing dots or",
               " Unicode form ('",
               paste(unique(k[!is.na(fold) & fold == v]), collapse = "', '"), "')"), character(1)))
    msgs
  }
  bad <- c(faults(key_old, raw_old, "libraries of the table"), faults(key_new, raw_new, "new libraries"))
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
  fold_new <- .ctfst_fold_key(key_new); fold_old <- .ctfst_fold_key(key_old)
  near_clash <- setdiff(base::which(!is.na(fold_new) & fold_new %in% fold_old[!is.na(fold_old)]), clash)
  if (length(near_clash)) {
    shown <- utils::head(near_clash, 5L)
    stop("The ", what, " of ", length(near_clash), " of these libraries differs from a library the",
         " table already has only in case, spacing, trailing dots or Unicode form (",
         paste(vapply(shown, function(i) paste0("new row ", i, " '", key_new[i], "' vs library ",
               match(fold_new[i], fold_old), " '",
               key_old[match(fold_new[i], fold_old)], "'"), character(1)),
               collapse = ", "),
         "): that is a typo far more often than two libraries, and both could no longer be told",
         " apart by a reader, a case-insensitive file system or a spreadsheet. Fix the ", what,
         ", or rebuild the table with countTable_fst_write().")
  }
  list(what = what, use_run = use_run, key_new = key_new, key_old = key_old)
}

# A value that is one library's Run or fst name must not become another library's column label:
# the label shadows the key, the identifier then names two libraries, and countTable_fst() has to
# refuse it - the library the operator actually meant is no longer readable by name.
.ctfst_check_shadowing <- function(libs, new) {
  # compared on the fold (see .ctfst_fold_key): a label that is another library's Run in another
  # case, spacing or Unicode form shadows it just as badly as an exact copy
  norm <- function(t, col) if (is.null(t[[col]])) character() else .ctfst_fold_key(t[[col]])
  old_run <- norm(libs, "Run"); old_fst <- norm(libs, "fst_name"); old_lab <- norm(libs, "colname")
  new_run <- norm(new, "Run"); new_fst <- norm(new, "fst_name"); new_lab <- norm(new, "colname")
  old_keys <- unique(c(old_run, old_fst)); old_keys <- old_keys[!is.na(old_keys)]
  bad <- character()
  i <- base::which(!is.na(new_lab) & new_lab %in% old_keys)
  if (length(i)) bad <- c(bad, vapply(utils::head(i, 5L), function(k) {
    who <- base::which(old_run %in% new_lab[k] | old_fst %in% new_lab[k])
    paste0("new library ", k, " is labelled '", new_lab[k], "', which is the Run / fst name of",
           " library ", paste(utils::head(who, 3L), collapse = "/"), " of the table")
  }, character(1)))
  nk <- unique(c(new_run, new_fst)); nk <- nk[!is.na(nk)]
  j <- base::which(nk %in% old_lab[!is.na(old_lab)])
  if (length(j)) bad <- c(bad, vapply(utils::head(j, 5L), function(k)
    paste0("'", nk[k], "' identifies a new library and is the column label of library ",
           paste(utils::head(base::which(old_lab %in% nk[k]), 3L), collapse = "/"),
           " of the table"), character(1)))
  if (length(bad))
    stop("Appending these libraries would make one identifier name two libraries: ",
         paste(bad, collapse = "; "),
         ". Change the column label(s) of the new libraries, or rebuild the whole table with",
         " countTable_fst_write().")
  invisible(TRUE)
}

#' Add libraries to an fst count table (disabled)
#'
#' \strong{Disabled.} An fst count table is a cache of a count table
#' (\code{countTable_<region>.qs}), and the way to add libraries to it is to rebuild the region
#' from the count table with \code{\link{countTable_fst_write}} (or
#' \code{collection_count_fst()} of massiveNGSpipe). Appending libraries in place was removed
#' after four reviews, because an append is the one operation that rewrites the files of a table
#' AND writes the manifest that certifies them: every round found another way for it to publish a
#' manifest certifying content that was never verified - an append onto a table that had just
#' failed verification, an append with a weaker \code{verify} level, an append whose verified copy
#' was replaced between the check and the write, an append over a manifest with one digest
#' missing, and an append that wrote an index it had parsed from corrupt bytes. Verifying the
#' copy before writing into it does not close that class: the copy stays writable while the
#' append works in it. A table is therefore only ever written whole, by one writer, and published
#' with one rename.
#'
#' Rebuilding is not expensive: a 2 GB human collection region takes about a minute, a yeast
#' region seconds, and readers keep the previous generation until the new one is whole.
#' @param path fst count table directory
#' @param region character(1), default "mrna"
#' @param x the new libraries (not used)
#' @param compress,validate,keep_generations,verify not used
#' @return never returns a value: it stops with an error
#' @family countTable
#' @export
countTable_fst_append <- function(path, region = "mrna", x, compress = NULL, validate = TRUE,
                                  keep_generations = 2L,
                                  verify = c("full", "partial", "size", "none")) {
  stop("countTable_fst_append() is disabled: appending libraries in place cannot be made safe,",
       " because the same operation rewrites the files of the table and writes the manifest that",
       " certifies them (an append onto a table whose files no longer match its manifest replaced",
       " the evidence of the corruption with a manifest certifying it). Rebuild the region from",
       " the count table instead: countTable_fst_write(count_table, '", path, "', '", region,
       "') (massiveNGSpipe: collection_count_fst()). A rebuild publishes a new generation with",
       " one rename, so readers keep the whole old table until the new one is there.")
}

#' Verify an fst count table against its manifest
#'
#' Checks every file of a region directory against the size, md5 and fingerprint the manifest
#' recorded when the table was written, plus the manifest itself (region, dimensions, extra files,
#' and the size and mtime of the count table it was built from). \code{integrity = "full"} hashes
#' every file whole, which is what to run before a table is published or copied;
#' \code{\link{countTable_fst}} verifies the files it opens with the cheaper "fingerprint" (md5 of
#' the first 256 KiB and the last 64 KiB of the file, which leaves the middle of a large file
#' unchecked).
#' @inheritParams countTable_fst
#' @param integrity which md5 is compared on top of the whole-file xxhash64 that every level
#' checks: "full" (default, md5 of every whole file), "partial" (md5 of the first 256 KiB and the
#' last 64 KiB of each file, "fingerprint" is the same thing) or "size" (no md5). Every level
#' hashes every byte of every file with xxhash64 and counts a file that does not match as bad;
#' \code{checked_bytes} and the message say how much of the data the md5 of this level covered.
#' @param error logical, default TRUE: a file that does not match is an error; FALSE returns the
#' table of results instead
#' @return invisibly a data.table with one row per file (file, size, size_ok, xx_ok, content_ok,
#' checked_bytes)
#' @family countTable
#' @export
#' @examples
#' m <- matrix(1:6, nrow = 3, dimnames = list(paste0("tx", 1:3), c("a", "b")))
#' dir <- file.path(tempdir(), "ct_fst_verify")
#' countTable_fst_write(m, dir, "mrna")
#' countTable_fst_verify(dir, "mrna")
countTable_fst_verify <- function(path, region = "mrna",
                                  integrity = c("full", "partial", "fingerprint", "size"),
                                  allow_stale = TRUE, error = TRUE) {
  integrity <- .ctfst_level(match.arg(integrity))
  loc <- .ctfst_locate(path, region)
  d <- loc$dir
  # Parse the index from the bytes that are verified here, and let the next read parse it again
  # from the bytes this call has just checked: an index cached before (by a verification that
  # FAILED, by a read of a file that was repaired afterwards) must never be served as if it were
  # the verified table.
  .ctfst_cache_drop(loc$root, loc$region)
  on.exit(.ctfst_cache_drop(loc$root, loc$region), add = TRUE)
  # the index itself is opened on size only: every file, the index files included, is then checked
  # at the requested level by the loop below, so error = FALSE can report instead of stopping
  idx <- .ctfst_index(d, loc$region, loc$root, "size", loc$pending)
  man <- idx$manifest
  .ctfst_check_dir(idx$dir, idx$region, man, idx$tx, idx$libs)
  .ctfst_check_source(idx$dir, man, allow_stale = allow_stale)
  files <- idx$files
  # the digest THIS level needs: without it there is nothing to verify against, and reporting
  # "verified" on a size check alone is exactly the fail-open this function must not have
  need <- switch(integrity, full = "md5", partial = "fp", NULL)
  if (is.null(files) || (!is.null(need) && all(is.na(files[[need]]))))
    stop("The fst count table in ", d, " has no ", if (is.null(need)) "file list" else
         paste0(need, " in its manifest"), ": it was written before file digests were recorded,",
         " so its content cannot be verified. Rebuild it with countTable_fst_write().")
  res <- data.table::data.table(file = files$file, size = as.numeric(files$size),
                                size_ok = NA, xx_ok = NA, content_ok = NA, checked_bytes = 0)
  for (i in seq_len(nrow(res))) {
    f <- file.path(idx$dir, res$file[i])
    res$size_ok[i] <- isTRUE(file.size(f) == res$size[i])
    # the whole file, xxhash64, at EVERY level: this is what a read checks before it opens a
    # file, so a verification must not report a file as checked on less than that
    res$xx_ok[i] <- if (!isTRUE(res$size_ok[i])) FALSE else
      identical(.ctfst_xx(f), files$xx[i])
    res$content_ok[i] <- if (!isTRUE(res$size_ok[i])) FALSE else
      if (identical(integrity, "size")) NA else {
        want <- if (identical(integrity, "full")) files$md5[i] else files$fp[i]
        if (is.na(want)) NA else identical(
          if (identical(integrity, "full")) unname(tools::md5sum(f)) else
            .ctfst_fingerprint(f, idx$fp_blocks), want)
      }
    # how much of the file this level really hashed, so "verified" is never more than it is: a
    # file whose digest the manifest does not have (content_ok NA) hashed NOTHING, and used to be
    # counted as fully hashed - one md5 set to NA reported "100% hashed, 0 bad" over a reversed
    # gene chunk
    res$checked_bytes[i] <- if (identical(integrity, "size") || !isTRUE(res$size_ok[i]) ||
                                is.na(res$content_ok[i])) 0 else
      if (identical(integrity, "full")) res$size[i] else .ctfst_fp_covered(res$size[i], idx$fp_blocks)
  }
  # Above "size", a file whose content could not be checked is NOT a verified file: an unchecked
  # file counts as bad, so a verification can never report a pass over something it did not read.
  bad <- if (identical(integrity, "size")) res[!(size_ok %in% TRUE) | !(xx_ok %in% TRUE)] else
    res[!(size_ok %in% TRUE) | !(xx_ok %in% TRUE) | !(content_ok %in% TRUE)]
  if (nrow(bad) && isTRUE(error))
    stop(nrow(bad), " file(s) of the fst count table in ", d, " do not match its manifest or could",
         " not be checked at all (", paste(utils::head(bad$file, 5L), collapse = ", "),
         "): rebuild the table with countTable_fst_write(), or restore them")
  pct <- if (sum(res$size) > 0) 100 * sum(res$checked_bytes) / sum(res$size) else 100
  n_unchecked <- sum(is.na(res$content_ok) & !identical(integrity, "size"))
  message("- fst count table ", d, ": ", nrow(res), " file(s) verified (every byte hashed with",
          " xxhash64; ", integrity, " md5 over ", signif(pct, 4), "% of ",
          signif(sum(res$size) / 2^20, 3), " MB), ", nrow(bad),
          " bad", if (n_unchecked) paste0(" (", n_unchecked, " with no digest in the manifest)"))
  invisible(res[])
}

#' Finish an interrupted swap of an fst count table
#'
#' The first publish over a region that is a plain directory (a table written before generations
#' existed, or a copy made with a tool that follows symlinks) cannot be a single
#' \code{rename()}, because \code{rename(2)} does not replace a directory: it moves the directory
#' aside and renames the new generation in, with a marker in between. If the writer dies between
#' those two renames, the region entry is missing and this function puts it back - it completes
#' the swap when the new generation is whole, else it rolls back to the directory that was moved
#' aside.
#'
#' Readers never do this: the rename has to be serialised against publication (a recovery that
#' ran while a writer published would put the old generation back over the new one, and that
#' write would be silently lost), and a reader may have the table mounted read only. A reader of
#' a table in this state reads the pending data where it lies, changes nothing, and says so.
#' This function takes the region's writer lock, re-reads the marker under it and checks the
#' region entry again right before the rename, so it can never undo a published write.
#' @inheritParams countTable_fst
#' @param timeout integer, seconds to wait for the writer lock (default 600)
#' @return invisibly TRUE when a swap was completed or rolled back, FALSE when there was nothing
#' to do
#' @family countTable
#' @export
#' @examples
#' m <- matrix(1:6, nrow = 3, dimnames = list(paste0("tx", 1:3), c("a", "b")))
#' dir <- file.path(tempdir(), "ct_fst_recover")
#' countTable_fst_write(m, dir, "mrna")
#' countTable_fst_recover(dir, "mrna")   # nothing to recover
countTable_fst_recover <- function(path, region = "mrna", timeout = 600) {
  if (is(path, "experiment")) path <- countTable_fst_dir(path)
  stopifnot(is.character(path), length(path) == 1L)
  for (root in c(path, file.path(path, "countTable_fst"))) {
    has_marker <- file.exists(.ctfst_swap_marker(root, region))
    if (!has_marker && !file.exists(file.path(root, region, "manifest.rds"))) next
    if (!has_marker) {
      message("- fst count table ", file.path(root, region), ": no interrupted swap to finish")
      return(invisible(FALSE))
    }
    lock <- .ctfst_lock(root, region, op = "recover", timeout = timeout)
    on.exit(.ctfst_unlock(lock), add = TRUE)
    return(invisible(.ctfst_recover_swap(root, region, lock = lock)))
  }
  stop("No fst count table for region '", region, "' in ", path)
}
