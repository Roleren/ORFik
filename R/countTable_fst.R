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

.ctfst_as_matrix <- function(x) {
  if (is.character(x) && length(x) == 1L) x <- read_RDSQS(x)
  cd <- NULL
  if (is(x, "SummarizedExperiment")) {
    cd <- SummarizedExperiment::colData(x)
    x <- SummarizedExperiment::assay(x)
  } else if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) || !(is.integer(x) || is.double(x)))
    stop("x must be a SummarizedExperiment, a numeric matrix, a data.frame of counts or a path to one")
  if (is.double(x) && !anyNA(x) && all(x == round(x)) && all(abs(x) <= .Machine$integer.max)) {
    # whole numbers: integer storage halves the files and reads; values are unchanged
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
#' read back as double. Other doubles are stored as double.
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
  } else if (is.data.frame(gene_ids)) {
    stopifnot(all(c("tx_name", "gene_id") %in% names(gene_ids)))
    gid <- as.character(gene_ids$gene_id)[match(tx_names, as.character(gene_ids$tx_name))]
  } else if (!is.null(names(gene_ids))) {
    gid <- as.character(gene_ids)[match(tx_names, names(gene_ids))]
  } else {
    if (length(gene_ids) != n_tx) stop("gene_ids must have one value per row of the count table")
    gid <- as.character(gene_ids)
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
  run_col <- if ("Run" %in% names(libs)) libs$Run else NULL
  lib_fst <- if (!is.null(colnames_m) && !anyNA(colnames_m) && all(nzchar(colnames_m)) &&
                 !anyDuplicated(colnames_m)) colnames_m else if (!is.null(run_col)) run_col else NULL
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
                   total = sum(colSums(m)), built_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"),
                   orfik_version = as.character(utils::packageVersion("ORFik")),
                   seconds_write = proc.time()[["elapsed"]] - t0)
  # validate: every file was read back right after writing and compared with what was written
  manifest$validated <- isTRUE(validate)
  saveRDS(manifest, file.path(tmp, "manifest.rds"))
  .ctfst_atomic_dir_swap(tmp, final)
  invisible(manifest)
}

.ctfst_part <- function(k) sprintf("part%05d.fst", k)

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
  val <- new.env(parent = emptyenv())
  val$manifest <- man; val$tx <- tx; val$libs <- libs
  val$tx_pos <- stats::setNames(seq_len(nrow(tx)), tx$tx_name)
  val$gene_rows <- NULL  # split by gene on the first query of many genes (~0.2 s for 100k rows)
  # one entry per directory: drop older keys of the same directory
  for (k in ls(.ctfst_cache)) if (startsWith(k, paste0(normalizePath(d), " "))) rm(list = k, envir = .ctfst_cache)
  assign(key, val, envir = .ctfst_cache)
  val
}

# Library positions from positions, fst names, column names or Runs
.ctfst_lib_rows <- function(libraries, libs) {
  if (is.null(libraries)) return(NULL)
  if (is.logical(libraries)) libraries <- which(libraries)
  if (is.numeric(libraries)) {
    libraries <- as.integer(libraries)
    if (anyNA(libraries) || any(libraries < 1L | libraries > nrow(libs))) stop("Library positions out of range")
    return(libraries)
  }
  libraries <- as.character(libraries)
  for (col in intersect(c("fst_name", "Run", "colname"), names(libs))) {
    hit <- match(libraries, libs[[col]])
    # a column label must name one library (collection labels such as "RFP_r1" repeat)
    if (!anyNA(hit) && (col != "colname" || all(tabulate(match(libs$colname, libraries), length(libraries)) == 1L)))
      return(hit)
  }
  stop("Libraries not found (by fst name, Run or unique column name): ",
       paste(utils::head(libraries[is.na(match(libraries, libs$fst_name))], 5), collapse = ", "))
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
.ctfst_read_library <- function(d, man, rows, lib_rows, libs, tx) {
  cols <- if (is.null(lib_rows)) libs$fst_name else libs$fst_name[lib_rows]
  if (!is.null(rows) && length(rows)) {
    from <- min(rows); to <- max(rows)
    x <- fst::read_fst(file.path(d, "by_library.fst"), columns = cols, from = from, to = to)
    m <- matrix(unlist(x, use.names = FALSE), nrow = to - from + 1L, ncol = length(cols))
    if (!identical(rows, seq.int(from, to))) m <- m[rows - from + 1L, , drop = FALSE]
  } else if (!is.null(rows)) {
    m <- matrix(vector(man$type, 0L), 0L, length(cols))
  } else {
    x <- fst::read_fst(file.path(d, "by_library.fst"), columns = cols)
    m <- matrix(unlist(x, use.names = FALSE), nrow = nrow(x), ncol = length(cols))
  }
  dimnames(m) <- NULL
  m
}

# transcripts x libraries matrix from the gene layout
.ctfst_read_gene <- function(d, man, rows, lib_rows, libs, tx) {
  n_lib <- if (is.null(lib_rows)) nrow(libs) else length(lib_rows)
  if (!length(rows)) return(matrix(vector(man$type, 0L), 0L, n_lib))
  by_chunk <- split(seq_along(rows), tx$chunk[rows])
  pos <- vector("list", length(by_chunk))
  parts <- vector("list", length(by_chunk))
  for (i in seq_along(by_chunk)) {
    p <- by_chunk[[i]]
    cols <- unique(tx$fst_name[rows[p]])
    x <- fst::read_fst(file.path(d, "by_gene", .ctfst_part(as.integer(names(by_chunk)[i]))), columns = cols)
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
                           threads = NULL) {
  type <- match.arg(type); layout <- match.arg(layout)
  d <- .ctfst_region_dir(path, region)
  idx <- .ctfst_index(d)
  man <- idx$manifest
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
    .ctfst_read_gene(d, man, if (is.null(rows)) seq_len(nrow(idx$tx)) else rows, lib_rows, idx$libs, idx$tx)
  } else .ctfst_read_library(d, man, rows, lib_rows, idx$libs, idx$tx)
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
#' @return data.table or list (manifest)
#' @family countTable
#' @export
#' @examples
#' m <- matrix(1:6, nrow = 3, dimnames = list(paste0("tx", 1:3), c("a", "b")))
#' dir <- file.path(tempdir(), "ct_fst_index")
#' countTable_fst_write(m, dir, "mrna")
#' countTable_fst_index(dir, "mrna", "libraries")
countTable_fst_index <- function(path, region = "mrna", what = c("transcripts", "libraries", "manifest")) {
  what <- match.arg(what)
  idx <- .ctfst_index(.ctfst_region_dir(path, region))
  switch(what, transcripts = data.table::copy(idx$tx), libraries = data.table::copy(idx$libs),
         manifest = idx$manifest)
}

#' Add libraries to an fst count table in place
#'
#' Appends columns to the library layout and rows to every file of the gene layout, so a new
#' study does not rewrite the table. Needs the fst fork (\code{fst::append_rows_fst},
#' \code{fst::append_columns_fst}); appended files are read by that fork only. Rows of
#' \code{x} must be the table's transcripts (matched by name). Not crash-atomic: keep the source
#' tables, and rebuild with \code{\link{countTable_fst_write}} after a failure. Readers must be
#' excluded by the caller during the append.
#' @inheritParams countTable_fst_write
#' @param path fst count table directory (as for \code{\link{countTable_fst}})
#' @param x SummarizedExperiment / matrix / path of the new libraries (rows = the table's
#' transcripts, any order)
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
countTable_fst_append <- function(path, region = "mrna", x, compress = NULL) {
  if (!all(c("append_rows_fst", "append_columns_fst") %in% getNamespaceExports("fst")))
    stop("countTable_fst_append() needs the fst fork with append_rows_fst() and append_columns_fst()")
  d <- .ctfst_region_dir(path, region)
  idx <- .ctfst_index(d)
  man <- idx$manifest
  if (is.null(compress)) compress <- man$compress
  input <- .ctfst_as_matrix(x)
  m <- input$m
  if (is.null(rownames(m)) || anyNA(idx$tx$tx_name)) stop("Appending needs transcript names in both tables")
  pos <- match(idx$tx$tx_name, rownames(m))
  if (anyNA(pos) || nrow(m) != nrow(idx$tx)) stop("The new libraries must have exactly the table's transcripts")
  m <- m[pos, , drop = FALSE]
  if (identical(man$type, "integer")) {
    if (is.double(m) && !(all(m == round(m)) && all(abs(m) <= .Machine$integer.max)))
      stop("The table stores integers; the new libraries are not whole numbers")
    storage.mode(m) <- "integer"
  } else storage.mode(m) <- "double"
  new <- data.table::data.table(colname = if (is.null(colnames(m))) rep(NA_character_, ncol(m)) else colnames(m))
  if (!is.null(input$cd) && ncol(input$cd)) new <- cbind(new, .ctfst_atomic_table(input$cd))
  cand <- if (!anyNA(new$colname) && all(nzchar(new$colname))) new$colname else if ("Run" %in% names(new)) new$Run else NULL
  if (is.null(cand) || anyDuplicated(cand) || any(cand %in% idx$libs$fst_name)) {
    width <- max(5L, nchar(nrow(idx$libs) + ncol(m)))
    cand <- sprintf(paste0("lib%0", width, "d"), nrow(idx$libs) + seq_len(ncol(m)))
    if (any(cand %in% idx$libs$fst_name)) stop("Cannot make unique fst names for the new libraries")
  }
  new[, fst_name := cand]
  libs <- data.table::rbindlist(list(idx$libs, new), use.names = TRUE, fill = TRUE)
  if ("library" %in% man$layouts) {
    d_new <- data.table::as.data.table(m); data.table::setnames(d_new, new$fst_name)
    fst::append_columns_fst(d_new, file.path(d, "by_library.fst"), compress = compress)
  }
  if ("gene" %in% man$layouts) {
    for (k in sort(unique(idx$tx$chunk))) {
      rows <- which(idx$tx$chunk == k)
      d_new <- data.table::as.data.table(t(m[rows, , drop = FALSE]))
      data.table::setnames(d_new, idx$tx$fst_name[rows])
      fst::append_rows_fst(d_new, file.path(d, "by_gene", .ctfst_part(k)))
    }
  }
  fst::write_fst(libs, file.path(d, "libraries.fst.tmp"), compress = man$compress)
  file.rename(file.path(d, "libraries.fst.tmp"), file.path(d, "libraries.fst"))
  man$n_libraries <- nrow(libs)
  man$total <- man$total + sum(colSums(m))
  man$appended <- c(man$appended, list(list(n = ncol(m), at = format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"))))
  man$source <- NULL
  saveRDS(man, file.path(d, "manifest.rds.tmp"))
  file.rename(file.path(d, "manifest.rds.tmp"), file.path(d, "manifest.rds"))
  invisible(man)
}
