#' P-site register gate for codon-level analyses
#'
#' A P-site offset can put the P-sites in the right frame but on the wrong
#' codon (for example -11 instead of -14 for 29 nt reads): the frame-0 share is
#' then identical, but every codon-level estimate (codon dwell, A/P/E-site
#' analyses, start and stop codon positions) is moved by one codon. A per
#' library x read length register test (stop codon peak at the last sense
#' codon and start codon peak at P-site 0, against the +-3 nt alternatives in
#' the same frame class) gives a flag per library; this function reads those
#' flags and tells which libraries are safe for codon-level work.
#'
#' The flag table has one row per library (and mapper) with at least the
#' columns Run and codon_register_bad (logical), and optionally mapper
#' ("unique" or "all"), share_contradicted (share of the library's P-sites on
#' read lengths whose applied offset is contradicted) and share_ok. On this
#' server it is written per study as
#' \code{<QCfolder(df)>/codon_register_flags.csv} and per organism collection.
#' A csv may start with one comment line (starting with "#", e.g. a version).
#' Libraries missing from the table are reported as untested (kept, NA in the
#' returned "status").
#' @param x an ORFik \code{\link{experiment}}, a data.frame with a column
#' "Run" (or "library"), or a character vector of Run ids / library names.
#' @param flags NULL (default), a data.frame of flags or a path to a csv/fst
#' file of flags. Default: \code{getOption("ORFik.codon_register_flags")}, else
#' (for an experiment) \code{file.path(QCfolder(x), "codon_register_flags.csv")}.
#' @param mapper character, "unique" or "all": which mapper's flags to use
#' when the table has a mapper column. Default for an experiment: "unique" if
#' its pshifted files are under a "unique_mappers" folder, else "all"; for
#' other x: "unique".
#' @param threshold numeric or NULL (default). If given, recompute the flag as
#' share_contradicted >= threshold instead of using the stored
#' codon_register_bad.
#' @return a named logical vector, one per element of x (Run ids or library
#' names): TRUE = register ok or untested, FALSE = flagged. Attribute "status"
#' is a data.table with library, Run, mapper, tested, codon_register_bad and
#' share_contradicted.
#' @family codon
#' @export
#' @examples
#' flags <- data.frame(Run = c("SRR1", "SRR2"), mapper = "unique",
#'                     codon_register_bad = c(FALSE, TRUE),
#'                     share_contradicted = c(0.02, 0.45))
#' codon_register_ok(c("SRR1", "SRR2", "SRR3"), flags)
#' # Stricter cut on the stored shares
#' codon_register_ok(c("SRR1", "SRR2"), flags, threshold = 0.01)
codon_register_ok <- function(x, flags = NULL, mapper = NULL, threshold = NULL) {
  is_exp <- is(x, "experiment")
  if (is_exp) {
    runs <- if (!is.null(x$Run) && !anyNA(x$Run) && all(nzchar(x$Run))) as.character(x$Run) else NULL
    libs <- bamVarName(x)
    if (is.null(runs)) runs <- libs
    if (is.null(mapper)) {
      p <- tryCatch(filepath(x[1, ], "pshifted"), error = function(e) "")
      mapper <- if (any(grepl("unique_mappers", p))) "unique" else "all"
    }
  } else if (is.data.frame(x)) {
    col <- if ("Run" %in% names(x)) "Run" else if ("library" %in% names(x)) "library" else
      stop("x must have a column 'Run' or 'library'")
    runs <- libs <- as.character(x[[col]])
  } else if (is.character(x)) {
    runs <- libs <- x
  } else stop("x must be an ORFik experiment, a data.frame or a character vector")
  if (is.null(mapper)) mapper <- "unique"
  mp <- mapper
  flags <- codon_register_flags_load(flags, if (is_exp) x else NULL)
  status <- data.table(library = libs, Run = runs, mapper = mapper, tested = FALSE,
                       codon_register_bad = NA, share_contradicted = NA_real_)
  if (!is.null(flags)) {
    if (!"Run" %in% names(flags)) stop("flags must have a column 'Run'")
    if (!"codon_register_bad" %in% names(flags) && is.null(threshold))
      stop("flags must have a column 'codon_register_bad' (or give threshold and share_contradicted)")
    flags <- as.data.table(flags)
    if ("mapper" %in% names(flags)) flags <- flags[as.character(flags$mapper) == mp, ]
    if (!is.null(threshold)) {
      if (!"share_contradicted" %in% names(flags)) stop("threshold needs a column 'share_contradicted'")
      flags[, codon_register_bad := !is.na(share_contradicted) & share_contradicted >= threshold]
    }
    if (!"share_contradicted" %in% names(flags)) flags[, share_contradicted := NA_real_]
    hit <- match(status$Run, flags$Run)
    nohit <- is.na(hit)
    if (any(nohit)) hit[nohit] <- match(status$library[nohit], flags$Run)
    ok <- !is.na(hit)
    status[ok, `:=`(tested = TRUE, codon_register_bad = as.logical(flags$codon_register_bad[hit[ok]]),
                    share_contradicted = as.numeric(flags$share_contradicted[hit[ok]]))]
  }
  res <- !(status$tested & !is.na(status$codon_register_bad) & status$codon_register_bad)
  names(res) <- libs
  attr(res, "status") <- status
  res
}

codon_register_flags_load <- function(flags = NULL, df = NULL) {
  if (is.null(flags)) flags <- getOption("ORFik.codon_register_flags", NULL)
  if (is.null(flags) && !is.null(df)) {
    f <- tryCatch(file.path(QCfolder(df), "codon_register_flags.csv"), error = function(e) NA_character_)
    if (!is.na(f) && file.exists(f)) flags <- f
  }
  if (is.null(flags)) return(NULL)
  if (is.character(flags)) {
    if (!file.exists(flags)) stop("codon register flag file does not exist: ", flags)
    flags <- if (grepl("\\.fst$", flags)) fst::read_fst(flags, as.data.table = TRUE) else
      fread(flags, skip = if (startsWith(readLines(flags, n = 1L), "#")) 1L else 0L) # optional version line
  }
  if (!is.data.frame(flags)) stop("flags must be NULL, a data.frame or a path")
  as.data.table(flags)
}

# Apply the gate inside codon_dwell: returns the kept library names.
codon_register_gate <- function(libs, runs, df, flags, mapper, action, verbose) {
  if (action == "off") return(libs)
  fl <- tryCatch(codon_register_flags_load(flags, df), error = function(e) {
    warning("codon register flags could not be read: ", conditionMessage(e)); NULL })
  if (is.null(fl)) {
    if (verbose) message("Codon register gate: no flag table found (see ?codon_register_ok), libraries not checked")
    return(libs)
  }
  ok <- codon_register_ok(data.frame(library = runs), fl, mapper = mapper)
  st <- attr(ok, "status")
  bad <- libs[!ok]
  if (verbose) message("Codon register gate (", mapper, " mappers): ", sum(st$tested), "/", length(libs),
                       " libraries tested, ", length(bad), " flagged codon_register_bad")
  if (length(bad)) {
    sh <- st$share_contradicted[!ok]
    lst <- paste0(bad, ifelse(is.na(sh), "", paste0(" (", round(100 * sh), "% of P-sites on contradicted lengths)")),
                  collapse = ", ")
    if (action == "exclude") {
      warning("Excluded ", length(bad), " libraries with a contradicted P-site register: ", lst,
              ". Use register_gate = 'warn' to keep them.", call. = FALSE)
      libs <- libs[ok]
      if (!length(libs)) stop("All libraries were excluded by the codon register gate")
    } else warning("Libraries with a contradicted P-site register (kept): ", lst, call. = FALSE)
  }
  libs
}
