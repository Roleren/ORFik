# Count tables as fst files: one gene (all libraries) in milliseconds, whole tables still fast.
#
# A count table (rows = transcripts, columns = libraries, as written by countTable_regions() or
# the collection builder of massiveNGSpipe) is stored twice, per region, in a directory:
#
#   <dir>/<region>/manifest.rds      list(format, version, region, dims, storage, layouts, ...)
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

.ctfst_atomic_dir_swap <- function(tmp, final) {
  old <- NULL
  if (dir.exists(final)) {
    old <- paste0(final, ".old-", format(Sys.time(), "%Y%m%d%H%M%OS3"), "-", Sys.getpid())
    if (!file.rename(final, old)) stop("Cannot move away ", final)
  }
  if (!file.rename(tmp, final)) {
    if (!is.null(old)) file.rename(old, final)
    stop("Cannot publish ", final)
  }
  if (!is.null(old)) unlink(old, recursive = TRUE)
  invisible(final)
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
#' back with \code{\link{countTable_fst}}. The region directory is written to a temporary
#' directory and swapped in at the end, so readers never see a half-written table.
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
                                 validate = TRUE, source = if (is.character(x)) x else NULL, threads = 4L) {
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
  tmp <- tempfile(paste0(".", region, ".tmp-"), tmpdir = out_dir)
  dir.create(tmp)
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
  # file sizes: a truncated or half-written file (an interrupted append, a killed copy) is then
  # an error on read instead of a damaged-file message or a wrong answer
  manifest$files <- .ctfst_file_sizes(tmp)
  saveRDS(manifest, file.path(tmp, "manifest.rds"))
  .ctfst_atomic_dir_swap(tmp, final)
  invisible(manifest)
}

.ctfst_part <- function(k) sprintf("part%05d.fst", k)

# Every file of a region directory (manifest excluded) with its size, for the integrity check
.ctfst_file_sizes <- function(d) {
  files <- sort(setdiff(list.files(d, recursive = TRUE), "manifest.rds"))
  data.frame(file = files, size = as.numeric(file.size(file.path(d, files))),
             stringsAsFactors = FALSE)
}

# One file of a region directory, checked against the size the manifest recorded for it
.ctfst_file <- function(d, sizes, rel) {
  f <- file.path(d, rel)
  if (!is.null(sizes) && !is.na(sizes[rel]) && !isTRUE(file.size(f) == sizes[[rel]]))
    stop("The fst count table file ", f, " is incomplete or changed since it was written",
         " (", file.size(f), " bytes, manifest says ", sizes[[rel]],
         "): rebuild the table with countTable_fst_write()")
  f
}

# A region directory must match its manifest: region, dimensions, files (an old file left by a
# failed rebuild, a truncated file or a renamed directory is an error, never a wrong answer)
.ctfst_check_dir <- function(d, man, tx, libs) {
  if (!is.null(man[["region"]]) && !identical(as.character(man[["region"]]), basename(d)))
    stop("The fst count table in ", d, " was written for region '", man$region,
         "': directory and manifest disagree, rebuild it with countTable_fst_write()")
  if (!identical(as.integer(man$n_transcripts), nrow(tx)) ||
      !identical(as.integer(man$n_libraries), nrow(libs)))
    stop("The fst count table in ", d, " does not match its manifest (manifest ",
         man$n_transcripts, " x ", man$n_libraries, ", index ", nrow(tx), " x ", nrow(libs),
         "): rebuild it with countTable_fst_write()")
  files <- man[["files"]]
  if (!is.null(files) && nrow(files)) {
    have <- file.size(file.path(d, files$file))
    bad <- is.na(have) | have != files$size
    if (any(bad))
      stop("The fst count table in ", d, " is incomplete or changed since it was written (",
           paste(utils::head(files$file[bad], 3L), collapse = ", "),
           "): rebuild it with countTable_fst_write()")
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
  d <- file.path(path, region)
  if (!file.exists(file.path(d, "manifest.rds"))) {
    # a QC folder given instead of the fst directory
    alt <- file.path(path, "countTable_fst", region)
    if (file.exists(file.path(alt, "manifest.rds"))) d <- alt else
      stop("No fst count table for region '", region, "' in ", path, " (countTable_fst_write())")
  }
  d
}

# Index tables of a region directory, cached per manifest mtime + size
.ctfst_index <- function(d) {
  mf <- file.path(d, "manifest.rds")
  info <- file.info(mf)
  key <- paste(normalizePath(d), as.numeric(info$mtime), info$size)
  hit <- .ctfst_cache[[key]]
  if (!is.null(hit)) return(hit)
  man <- readRDS(mf)
  if (!identical(man$format, "ORFik countTable_fst") || man$version > countTable_fst_version())
    stop("Unsupported fst count table format in ", d, " (version ", man$version, ")")
  tx <- fst::read_fst(file.path(d, "transcripts.fst"), as.data.table = TRUE)
  libs <- fst::read_fst(file.path(d, "libraries.fst"), as.data.table = TRUE)
  .ctfst_check_dir(d, man, tx, libs)
  val <- new.env(parent = emptyenv())
  val$manifest <- man; val$tx <- tx; val$libs <- libs
  # expected size of every file, checked again when the file is opened (a file truncated or
  # replaced during a session, by an interrupted append or a killed copy, must not be read as
  # if it were whole; one extra stat per file read)
  val$sizes <- if (!is.null(man[["files"]]) && nrow(man[["files"]]))
    stats::setNames(as.numeric(man[["files"]]$size), man[["files"]]$file) else NULL
  val$tx_pos <- stats::setNames(seq_len(nrow(tx)), tx$tx_name)
  val$gene_rows <- NULL  # split by gene on the first query of many genes (~0.2 s for 100k rows)
  # one entry per directory: drop older keys of the same directory
  for (k in ls(.ctfst_cache)) if (startsWith(k, paste0(normalizePath(d), " "))) rm(list = k, envir = .ctfst_cache)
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
.ctfst_read_library <- function(d, man, rows, lib_rows, libs, tx, sizes = NULL) {
  cols <- if (is.null(lib_rows)) libs$fst_name else libs$fst_name[lib_rows]
  # an empty selection of libraries is an empty result (no columns), not an error
  if (!length(cols)) return(matrix(vector(man$type, 0L),
                                   if (is.null(rows)) nrow(tx) else length(rows), 0L))
  if (!is.null(rows) && length(rows)) {
    from <- min(rows); to <- max(rows)
    x <- fst::read_fst(.ctfst_file(d, sizes, "by_library.fst"), columns = cols, from = from, to = to)
    m <- matrix(unlist(x, use.names = FALSE), nrow = to - from + 1L, ncol = length(cols))
    if (!identical(rows, seq.int(from, to))) m <- m[rows - from + 1L, , drop = FALSE]
  } else if (!is.null(rows)) {
    m <- matrix(vector(man$type, 0L), 0L, length(cols))
  } else {
    x <- fst::read_fst(.ctfst_file(d, sizes, "by_library.fst"), columns = cols)
    m <- matrix(unlist(x, use.names = FALSE), nrow = nrow(x), ncol = length(cols))
  }
  dimnames(m) <- NULL
  m
}

# transcripts x libraries matrix from the gene layout
.ctfst_read_gene <- function(d, man, rows, lib_rows, libs, tx, sizes = NULL) {
  n_lib <- if (is.null(lib_rows)) nrow(libs) else length(lib_rows)
  # empty selections (no transcripts, no libraries) are empty results, not errors
  if (!length(rows) || !n_lib) return(matrix(vector(man$type, 0L), length(rows), n_lib))
  by_chunk <- split(seq_along(rows), tx$chunk[rows])
  pos <- vector("list", length(by_chunk))
  parts <- vector("list", length(by_chunk))
  for (i in seq_along(by_chunk)) {
    p <- by_chunk[[i]]
    cols <- unique(tx$fst_name[rows[p]])
    x <- fst::read_fst(.ctfst_file(d, sizes, file.path("by_gene", .ctfst_part(as.integer(names(by_chunk)[i])))),
                       columns = cols)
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
#' (region, dimensions, file sizes, and the mtime/size of the count table it was built from).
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
                           threads = NULL, allow_stale = FALSE) {
  type <- match.arg(type); layout <- match.arg(layout)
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
    .ctfst_read_gene(d, man, if (is.null(rows)) seq_len(nrow(idx$tx)) else rows, lib_rows, idx$libs, idx$tx,
                     idx$sizes)
  } else .ctfst_read_library(d, man, rows, lib_rows, idx$libs, idx$tx, idx$sizes)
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

#' Add libraries to an fst count table
#'
#' Appends columns to the library layout and rows to every file of the gene layout, so a new
#' study does not rewrite the table from the counts. Needs the fst fork
#' (\code{fst::append_rows_fst}, \code{fst::append_columns_fst}); appended files are read by
#' that fork only, and the manifest records that.
#'
#' The append is atomic: the region directory is copied to a temporary directory, the new
#' libraries are appended there, read back and compared with the input, and only then is the
#' directory swapped in. An interrupted or failed append therefore leaves the old table in place,
#' unchanged and readable (fst writes the header after the data, so appending in place can leave
#' a torn file). Libraries that the table already has are refused: appending the same library
#' twice would duplicate a column.
#' @inheritParams countTable_fst_write
#' @param path fst count table directory (as for \code{\link{countTable_fst}})
#' @param x SummarizedExperiment / matrix / path of the new libraries (rows = the table's
#' transcripts, any order)
#' @param validate logical, default TRUE: read the appended libraries back from both layouts and
#' compare them with the values given, before the new table is swapped in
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
countTable_fst_append <- function(path, region = "mrna", x, compress = NULL, validate = TRUE) {
  if (!.ctfst_fork_available())
    stop("countTable_fst_append() needs the fst fork with append_rows_fst() and append_columns_fst()")
  d <- .ctfst_region_dir(path, region)
  idx <- .ctfst_index(d)
  man <- idx$manifest
  .ctfst_check_dir(d, man, idx$tx, idx$libs)
  .ctfst_check_source(d, man, allow_stale = FALSE)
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
  # the same library must never be appended twice (that would duplicate a column): compare Runs
  # when both tables have them, else column labels
  new_run <- if ("Run" %in% names(new)) as.character(new$Run) else NULL
  old_run <- if ("Run" %in% names(idx$libs)) as.character(idx$libs$Run) else NULL
  run_key <- !is.null(new_run) && !is.null(old_run) && !anyNA(new_run) && all(nzchar(new_run))
  key_new <- if (run_key) new_run else as.character(new$colname)
  key_old <- if (run_key) old_run else as.character(idx$libs$colname)
  what <- if (run_key) "Run" else "column name"
  if (anyNA(key_new) || !all(nzchar(key_new)))
    stop("The new libraries need a Run column or column names to be identified")
  clash <- intersect(key_new, key_old)
  if (length(clash))
    stop("The fst count table already has ", length(clash), " of these libraries (", what, " ",
         paste(utils::head(clash, 5L), collapse = ", "),
         "): appending them again would duplicate columns. Rebuild with countTable_fst_write()",
         " to replace libraries.")
  if (anyDuplicated(key_new))
    stop("The new libraries repeat ", what, " ",
         paste(utils::head(unique(key_new[duplicated(key_new)]), 5L), collapse = ", "))
  # fst column names: Run, else the column label, else positional, never an existing name
  cand <- NULL
  for (try_name in list(new_run, as.character(new$colname))) {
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
  # a new generation in a temporary directory, swapped in at the end: an interrupted append
  # leaves the old table untouched
  tmp <- tempfile(paste0(".", region, ".tmp-"), tmpdir = dirname(d))
  dir.create(tmp)
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE), add = TRUE)
  if (!all(file.copy(list.files(d, full.names = TRUE), tmp, recursive = TRUE, copy.date = TRUE)))
    stop("Cannot copy ", d, " for an atomic append")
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
  man$files <- .ctfst_file_sizes(tmp)
  saveRDS(man, file.path(tmp, "manifest.rds"))
  .ctfst_atomic_dir_swap(tmp, d)
  invisible(man)
}
