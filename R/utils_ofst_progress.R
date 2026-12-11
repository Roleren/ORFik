# STAR-like progress log for long OFST merges (Log.progress.tsv).
#
# mergeLibs() opens the log in its output directory (progress_file argument; NULL disables it) and
# the merge engines report one line per finished unit (chromosome unit, input file, leaf) and per
# output write. Lines are written by the parent process only: parallel units run through
# .ofst_progress_lapply(), which collects each forked worker's result as it returns, so lines never
# interleave. The state is a handful of scalars; nothing is copied or kept for logging, and when
# no log is open the engines run exactly as before (plain lapply / mclapply).

.ofst_progress_state <- new.env(parent = emptyenv())

.ofst_progress_columns <- c("time", "label", "phase", "unit", "n_units", "unit_id", "chromosomes",
                            "rows_done", "rows_total", "elapsed_s", "rate_rows_per_s", "eta_s")

# Open (or, with file = NULL, disable) the progress log. truncate = TRUE starts a fresh file with
# a header, otherwise lines are appended (the header is written if the file is new or empty).
# Returns a function that restores the previous state (for on.exit).
.ofst_progress_open <- function(file, label = "merge", verbose = TRUE, truncate = FALSE) {
  old <- mget(ls(.ofst_progress_state), envir = .ofst_progress_state)
  restore <- function() {
    rm(list = ls(.ofst_progress_state), envir = .ofst_progress_state)
    if (length(old)) list2env(old, envir = .ofst_progress_state)
    invisible(NULL)
  }
  rm(list = ls(.ofst_progress_state), envir = .ofst_progress_state)
  if (is.null(file)) return(restore)
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file))
    .ofst_abort("progress_file must be NULL or one non-empty file path.")
  ok <- tryCatch({
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    if (truncate || !file.exists(file) || file.size(file) == 0)
      cat(paste(.ofst_progress_columns, collapse = "\t"), "\n", file = file, sep = "")
    TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok) {
    warning("cannot write the merge progress log '", file, "'; progress logging is disabled.", call. = FALSE)
    return(restore)
  }
  assign("file", file, envir = .ofst_progress_state)
  assign("label", as.character(label), envir = .ofst_progress_state)
  assign("verbose", isTRUE(verbose), envir = .ofst_progress_state)
  if (verbose) message("OFST merge progress log: ", file)
  restore
}

.ofst_progress_active <- function() !is.null(.ofst_progress_state$file)

# Start a phase of n_units units covering rows_total rows (NA if unknown).
.ofst_progress_phase <- function(phase, n_units, rows_total = NA_real_) {
  if (!.ofst_progress_active()) return(invisible(NULL))
  e <- .ofst_progress_state
  e$phase <- phase; e$n_units <- as.integer(n_units); e$rows_total <- as.double(rows_total)
  e$rows_done <- 0; e$units_done <- 0L; e$t_phase <- Sys.time()
  invisible(NULL)
}

# One finished unit: rows = rows of this unit (input rows estimate or result rows).
.ofst_progress_unit <- function(unit_id = NA, chromosomes = character(), rows = NA_real_) {
  e <- .ofst_progress_state
  if (is.null(e$file) || is.null(e$phase)) return(invisible(NULL))
  e$units_done <- e$units_done + 1L
  e$rows_done <- e$rows_done + as.double(rows)
  elapsed <- as.numeric(difftime(Sys.time(), e$t_phase, units = "secs"))
  # ETA from rows when the total is known, else from units
  done_frac <- if (is.finite(e$rows_total) && e$rows_total > 0 && is.finite(e$rows_done)) {
    min(1, e$rows_done / e$rows_total)
  } else if (e$n_units > 0) e$units_done / e$n_units else NA_real_
  eta <- if (is.finite(done_frac) && done_frac > 0) elapsed * (1 - done_frac) / done_frac else NA_real_
  rate <- if (elapsed > 0 && is.finite(e$rows_done)) e$rows_done / elapsed else NA_real_
  chrs <- as.character(chromosomes)
  if (length(chrs) > 4L) chrs <- c(chrs[1:3], paste0("...(+", length(chrs) - 3L, ")"))
  fields <- c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), e$label, e$phase, e$units_done, e$n_units,
              as.character(unit_id), paste(chrs, collapse = ","),
              format(e$rows_done, scientific = FALSE), format(e$rows_total, scientific = FALSE),
              round(elapsed, 1), round(rate), round(eta, 1))
  fields <- gsub("[\t\n]", " ", fields)
  # one write per line; logging problems never stop a merge
  tryCatch(cat(paste(fields, collapse = "\t"), "\n", file = e$file, append = TRUE, sep = ""),
           error = function(err) NULL, warning = function(w) NULL)
  if (isTRUE(e$verbose))
    message("OFST progress: ", e$label, " ", e$phase, " ", e$units_done, "/", e$n_units,
            if (length(chrs)) paste0(" [", paste(chrs, collapse = ","), "]"),
            if (is.finite(e$rows_total)) paste0(", ", .ofst_number(e$rows_done), "/", .ofst_number(e$rows_total), " rows"),
            ", ", round(elapsed / 60, 1), " min, ETA ", if (is.finite(eta)) paste0(round(eta / 60, 1), " min") else "NA")
  invisible(NULL)
}

# lapply over x with up to `workers` forked workers that calls on_done(i, result) in the parent as
# each element finishes (mclapply(mc.preschedule = FALSE) semantics: results in x order, an
# uncaught error gives a try-error, a killed worker gives NULL).
.ofst_progress_lapply <- function(x, fun, workers, on_done) {
  n <- length(x)
  res <- vector("list", n)
  workers <- max(1L, min(as.integer(workers), n))
  if (workers <= 1L || .Platform$OS.type != "unix") {
    for (i in seq_len(n)) {
      r <- fun(x[[i]])
      if (!is.null(r)) res[[i]] <- r
      on_done(i, r)
      r <- NULL
    }
    return(res)
  }
  jobs <- list(); job_index <- integer(); next_i <- 1L
  on.exit(if (length(jobs)) {   # interrupted: stop and reap the remaining workers
    try(tools::pskill(vapply(jobs, `[[`, 0L, "pid"), tools::SIGKILL), silent = TRUE)
    try(suppressWarnings(parallel::mccollect(jobs, wait = TRUE)), silent = TRUE)
  }, add = TRUE)
  while (next_i <= n || length(jobs)) {
    while (length(jobs) < workers && next_i <= n) {
      i <- next_i
      job <- parallel::mcparallel(list(fun(x[[i]])), mc.set.seed = TRUE, silent = FALSE)
      jobs[[as.character(job$pid)]] <- job
      job_index[as.character(job$pid)] <- i
      next_i <- next_i + 1L
    }
    done <- parallel::mccollect(jobs, wait = FALSE, timeout = 1)
    if (is.null(done)) next
    for (k in seq_along(done)) {
      pid <- names(done)[k]
      i <- job_index[[pid]]
      r <- done[[k]]
      if (is.list(r) && !inherits(r, "try-error")) r <- r[[1L]]
      if (!is.null(r)) res[[i]] <- r
      jobs[[pid]] <- NULL
      job_index <- job_index[names(job_index) != pid]
      on_done(i, r)
    }
    done <- r <- NULL
  }
  res
}
