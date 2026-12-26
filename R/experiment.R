

#' Find all candidate library types filenames
#'
#' From the given \code{\link{experiment}}
#' @param filepaths path to all files
#' @param candidates a data.table with 2 columns,
#' Possible names to search for, see experiment_naming family for candidates.
#' @param slot character, default "auto". If auto, use auto guessing of slot,
#' else must be a character vector of length 1 or equal length as filepaths.
#' @return a candidate library types (character vector)
#' @keywords internal
findFromPath <- function(filepaths, candidates, slot = "auto") {
  if (all(slot != "auto", na.rm = TRUE)) { # If not auto guess
    if(length(slot) != 1 & length(slot) != length(filepaths)) {
      stop("When experiment slot is not auto, length must be 1 or length(files)!")
    } else return(slot)
  }
  dt <- candidates
  candidates <- unlist(dt$allNames)
  types <- c()
  for (path in filepaths) {
    hit <- names(unlist(sapply(candidates, grep, x = path)))
    if (length(hit) > 0) # Remove multiple hits from same group:
      hit <- unique(mainNames(hit, dt))
    hitRel <- names(unlist(sapply(candidates, grep, x = gsub(".*/", "", path))))
    if (length(hitRel) > 0) # Remove multiple hits from same group:
      hitRel <- unique(mainNames(hitRel, dt))

    # A unique hit in the file name wins: anchored patterns (e.g. "^RNA_")
    # only match the file name, and directory names (e.g. "x-Ribo-y")
    # must not make an unambiguous file name ambiguous.
    if (length(hitRel) == 1) {
      types <- c(types, hitRel)
      next
    }
    # Assign the one (if existing) with 1 match
    type <- if(length(hit) == 1 & length(hitRel) == 0) {
      hit
    } else if(length(hit) == 0 & length(hitRel) == 1) {
      hitRel
    }
    over <- hit[hit %in% hitRel] #overlaps
    # If exactly one overlap, set to that one
    type <- ifelse(length(over) == 1, over,
                   ifelse(is.null(type), "", type))
    types <- c(types, type)
  }

  return(types)
}


#' Which type of library type in \code{\link{experiment}}?
#' @param df an ORFik \code{\link{experiment}}
#' @param uniqueTypes logical, default TRUE. Only return unique lib types.
#' @return library types (character vector)
#' @family ORFik_experiment
#' @export
#' @examples
#' df <- ORFik.template.experiment()
#' libraryTypes(df)
#' libraryTypes(df, uniqueTypes = FALSE)
libraryTypes <- function(df, uniqueTypes = TRUE) {
  dfl <- df
  if(!is(dfl, "list")) dfl <- list(dfl)
  libtypes <- c()
  for (df in dfl) {
    if (is(df, "experiment")) {
      libtypes <- if (uniqueTypes) {
        c(libtypes, unique(df$libtype))
      } else c(libtypes, df$libtype)

    } else if (is(df, "character") | is(df, "factor")) {
      libtypes <- if (uniqueTypes) {
        c(libtypes, unique(gsub("_.*", x = df, replacement = "")))
      } else c(libtypes, gsub("_.*", x = df, replacement = ""))
    } else stop("library types must be data.frame or character vector!")
  }
  return(libtypes)
}

#' Validate ORFik \code{\link{experiment}}
#'
#' Check for valid existing, non-empty and all unique.
#' A good way to see if your experiment is valid.
#' @inheritParams outputLibs
#' @return invisible(NULL) (Stops if failed)
#' @family ORFik_experiment
#' @keywords internal
validateExperiments <- function(df, library.names = bamVarName(df), validate_libs = TRUE) {
  if (!is(df, "experiment")) {
    libraryTypes(df)
    stop("df must be experiment!")
  }
  problem <- experiment_table_problem(df@listData, library.names, validate_libs)
  if (!is.null(problem)) {
    if (!is.null(problem$name)) message("Error in experiment:", name(df))
    if (!is.null(problem$message)) message(problem$message)
    if (!is.null(problem$print)) print(problem$print)
    stop(problem$error)
  }
  return(invisible(NULL))
}

#' Files of the libraries in an experiment table
#' @param listData the library table of an experiment (list of columns)
#' @return character, filepath column and existing reverse file paths
#' @keywords internal
#' @noRd
experiment_table_files <- function(listData) {
  files <- listData$filepath
  if (!is.null(listData$reverse)) {
    reversePaths <- listData$reverse[!(listData$reverse %in% c("", "paired-end"))]
    files <- c(files, reversePaths)
  }
  return(files)
}

#' Find first problem of an experiment table
#'
#' The checks of \code{\link{validateExperiments}}, on the library table
#' only (no experiment object needed), without stopping.
#' @param listData the library table of an experiment (list of columns)
#' @inheritParams validateExperiments
#' @param size numeric, default \code{file.size(experiment_table_files(listData))},
#' sizes of the library files, if already known.
#' @return NULL if valid, else a list with element error (the stop message),
#' and optional elements: name (show experiment name), message and print.
#' @keywords internal
#' @noRd
experiment_table_problem <- function(listData, library.names, validate_libs = TRUE,
                                     size = file.size(files)) {
  rows <- length(listData$libtype)
  if (!all((c("stage", "libtype") %in% names(listData))))
    return(list(error = "stage and libtype must be colnames in df!"))
  if (rows == 0) {
    return(list(error = if (length(unique(listData$libtype)) == 0) {
      "df have no valid sequencing libraries!"
    } else "df must have at least 1 row!"))
  }
  if (!(is.character(library.names) && (length(library.names) == rows))) {
    return(list(error = paste("is.character(library.names) &&",
                              "(length(library.names) == nrow(df)) is not TRUE")))
  }
  names <- library.names
  if (length(names) != length(unique(names))) {
    return(list(message = paste0("Duplicated rows: ",
                                 paste(names[duplicated(names)], collapse = " ; ")),
                error = paste0("Experiment table has non-unique rows!",
                               " Update either replicate, stage, condition or fraction,",
                               " to get unique rows!")))
  }

  if (validate_libs) {
    if (length(listData$filepath) == 0) return(list(error = "df have no filepaths!"))
    files <- experiment_table_files(listData)
    emptyFiles <- size == 0
    if (any(is.na(emptyFiles))) {
      return(list(name = TRUE, error = paste("File does not exist:\n",
                                             files[is.na(emptyFiles)])))
    }
    if (any(emptyFiles)) {
      return(list(print = files[emptyFiles],
                  error = "Empty files in list, see above for which"))
    }
    if (length(files) != length(unique(files))) {
      return(list(message = paste0("Duplicated filepaths: ",
                                   paste(files[duplicated(files)], collapse = " ; ")),
                  error = "Duplicated filepaths in experiment!"))
    }
  }
  return(NULL)
}

#' Get library variable names from ORFik \code{\link{experiment}}
#'
#' What will each sample be called given the columns of the experiment?
#' A column is included if more than 1 unique element value exist in that column.
#' @param df an ORFik \code{\link{experiment}}
#' @param skip.replicate a logical (FALSE), don't include replicate
#' in variable name.
#' @param skip.condition a logical (FALSE), don't include condition
#' in variable name.
#' @param skip.stage a logical (FALSE), don't include stage
#' in variable name.
#' @param skip.fraction a logical (FALSE), don't include fraction
#' @param skip.experiment a logical (FALSE), don't include experiment
#' @param skip.libtype a logical (FALSE), don't include libtype
#' @param fraction_prepend_f a logical (TRUE), include "f" in front of
#' fraction, useful for knowing what fraction is.
#' @return variable names of libraries (character vector)
#' @export
#' @family ORFik_experiment
#' @examples
#' df <- ORFik.template.experiment()
#' bamVarName(df)
#'
#' ## without libtype
#' bamVarName(df, skip.libtype = TRUE)
#' ## Without experiment name
#' bamVarName(df, skip.experiment = TRUE)
bamVarName <- function(df,
                       skip.replicate  = length(unique(df$rep)) == 1,
                       skip.condition  = length(unique(df$condition)) == 1,
                       skip.stage      = length(unique(df$stage)) == 1,
                       skip.fraction   = length(unique(df$fraction)) == 1,
                       skip.experiment = !tryCatch(df@expInVarName, error = function(e) FALSE),
                       skip.libtype    = FALSE,
                       fraction_prepend_f = TRUE) {

  # Make input always a list of data.frames/experiments
  dfl <- if (!is(df, "list")) list(df) else df
  varName <- character()

  for (d in dfl) {
    n <- nrow(d)
    if (n == 0L) next

    # helper to coerce, remove NA/NULL/""
    clean <- function(x) {
      if (is.null(x)) return(rep("", n))
      y <- as.character(x)
      y[is.na(y)] <- ""
      y
    }

    # extract columns (treated as "" when skipped or missing)
    lib   <- if (skip.libtype) rep("", n) else clean(d$libtype)
    cond  <- if (skip.condition) rep("", n) else clean(d$condition)
    stage <- if (skip.stage)     rep("", n) else clean(d$stage)

    frac <- if (skip.fraction) rep("", n) else clean(d$fraction)
    if (fraction_prepend_f) {
      has_frac <- frac != ""
      frac[has_frac] <- paste0("f", frac[has_frac])
    }

    repv <- if (skip.replicate) rep("", n) else clean(d$rep)
    repv <- ifelse(repv == "", "", paste0("r", repv))

    # vectorized “smart paste”: add "_" only when both sides non-empty
    spaste <- function(x, y) ifelse(y == "", x, ifelse(x == "", y, paste0(x, "_", y)))

    current <- lib
    current <- spaste(current, cond)
    current <- spaste(current, stage)
    current <- spaste(current, frac)
    current <- spaste(current, repv)

    # experiment prefix (same as original: prefix if not skipped and slot exists)
    exp_name <- tryCatch(d@experiment, error = function(e) NULL)
    if (!is.null(exp_name) && !isTRUE(skip.experiment)) {
      current <- ifelse(current == "", exp_name, paste0(exp_name, "_", current))
    }

    # cleanup like original
    current <- gsub("__+", "_", current, perl = TRUE)
    current <- sub("_$", "", current, perl = TRUE)

    varName <- c(varName, current)
  }
  varName
}

#' Get filepaths to ORFik experiment
#'
#' If other type than "default" is given and that type is not found
#' (and 'fallback' is TRUE), it will return you ofst files, if they do not exist,
#' then default filepaths without warning. \cr
#'
#' For pshifted libraries, if "pshifted" is specified as type: if
#'  if multiple formats exist it will use a priority:
#'  ofst -> bigwig -> wig -> bed. For formats outside default, all files
#' must be stored in the directory of the first file:
#' \code{base_folder <- libFolder(df)}
#' @inheritParams outputLibs
#' @param basename logical, default (FALSE).
#' Get relative paths instead of full. Only use for inspection!
#' @param fallback logical, default: type %in% c("pshifted", "bed", "ofst", "bedoc", "bedo").
#'  If TRUE, will use type fallback, see above for info.
#' @param suffix_stem character, default "AUTO". Which is "" for all except
#' type = "pshifted". Then it is "_pshifted" appended to end of names before
#' format. Can be vector, then it searches suffixes in priority: so if you insert
#'  c("_pshifted", ""), it will look for suffix _pshifted, then the empty suffix.
#' @param base_folders character vector, default libFolder(df),
#' path to base folder to search for library variant directories.
#' If single path (length == 1), it will apply to all libraries in df.
#' If df is a collection, an experiment where libraries are put in different
#' folders and library variants like pshifted are put inside those respective
#' folders, set base_folders = libFolder(df, mode = "all")
#' @return a character vector of paths, or a list of character with 2 paths per,
#' if paired libraries exists
#' @importFrom BiocGenerics basename
#' @export
#' @family ORFik_experiment
#' @examples
#' df <- ORFik.template.experiment()
#' filepath(df, "default")
#' # Subset
#' filepath(df[9,], "default")
#' # Other format path
#' filepath(df[9,], "ofst")
#' ## If you have pshifted files, see shiftFootprintsByExperiment()
#' filepath(df[9,], "pshifted") # <- falls back to ofst
filepath <- function(df, type, basename = FALSE,
                     fallback = type %in% c("pshifted", "bed", "ofst", "bedoc", "bedo"),
                     suffix_stem = "AUTO",
                     base_folders = libFolder(df, unique_mappers = only_unique_mappers),
                     only_unique_mappers = uniqueMappers(df) & type != "default") {
  if (!is(df, "experiment")) stop("df must be ORFik experiment!")
  stopifnot(length(type) == 1)

  rel_folder <- c(cov = "cov_RLE/", covqs = "cov_RLE/",
                  covl = "cov_RLE_List/", covlqs = "cov_RLE_List/",
                  bigwig = "bigwig/",
                  pshifted = "pshifted/")
  if (length(base_folders) == 1) base_folders <- rep(base_folders, nrow(df))

  # Row index passed on: no per-library which() over all rows and no
  # per-library experiment row subset (df[i,] was ~1.5 ms per library)
  files <- df$filepath
  paths <- lapply(seq_along(files), function(i)
    filepath_internal(files[i], df, type, base_folders, suffix_stem, rel_folder,
                      basename, fallback, i = i))

  if (all(lengths(paths) == 1)) {
    paths <- unlist(paths)
  }
  return(paths)
}

filepath_internal <- function(x, df, type, base_folders, suffix_stem, rel_folder,
                              basename, fallback, i = which(df$filepath == x)) {
  # pshifted files are normally named <stem>_pshifted.<format>
  if (all(suffix_stem == "AUTO")) suffix_stem <-
      if (type == "pshifted") c("_pshifted", "") else c("", "_pshifted")
  base_folder <- base_folders[i]
  name_stem <- remove.file_ext(x, basename = TRUE)
  found_valid_file <- FALSE
  input <- NULL
  if (type == "pshifted") {
    out.dir.type <- file.path(base_folder, rel_folder["pshifted"])
    type_dir_exists <- dir.exists(out.dir.type)
    if (type_dir_exists) {
      formats <- paste0(".", c("ofst", "bigWig", "wig", "bed"))
      for (suf_stem in suffix_stem) {
        input_stem <- paste0(out.dir.type, name_stem, suf_stem)
        for (format in formats) {
          input <-  paste0(input_stem, format)
          found_valid_file <- file.exists(input)
          if (found_valid_file) break
        }
        if (found_valid_file) break
      }
    }
    # If not hit, fall back to default ofst files
    if (!found_valid_file) {
      if (fallback) {
        type <- "ofst"
      } else stop(filepath_errors(type))
    }} else if (all(suffix_stem == "AUTO")) suffix_stem <- ""


  ext <- c(bigwig = "bigwig", cov = "covqs", covl = "covqs",
           cov = "covrds", covl = "covrds")
  paired_files <- list(bigwig = c("_forward", "_reverse"))
  if (type %in% names(ext)) {
    for (t in ext[names(ext) == type]) {
      out.dir.type <- file.path(base_folder, rel_folder[type])
      suffix_sets <- if (t == "bigwig") list(c("_forward", "_reverse"), "") else list("")
      if (t == "bigwig") {
        record <- rna_strand_record(x)
        if (!is.null(record) && identical(record$read_strand, "unstranded")) suffix_sets <- rev(suffix_sets)
      }
      for (paired_file in suffix_sets) {
        for (suf_stem in suffix_stem) {
          file_ext <- ifelse(t == "bigwig", "bigWig", t)
          input <- paste0(out.dir.type, name_stem, suf_stem, paired_file, ".", file_ext)
          found_valid_file <- all(file.exists(input))
          if (found_valid_file) break
        }
        if (found_valid_file) break
      }
      if (found_valid_file) break
    }


    if (!found_valid_file) {
      if (fallback) {
        type <- "ofst"
      } else stop(filepath_errors(t))
    }
  }

  if (type %in% c("bed", "ofst", "bedoc", "bedo")) {
    out.dir <- paste0(base_folder, "/",type,"/")
    if (dir.exists(out.dir)) {
      input <- paste0(out.dir, remove.file_ext(x,basename = TRUE), ".", type)
      if (!file.exists(input)) type <- "default"
    } else type <- "default"
  }
  if (type == "default") {
    default_lib <- file.path(base_folder, basename(x))
    rev_input <- df$reverse[i]
    if (file.exists(default_lib)) {
      input <- default_lib
      if (!is.null(rev_input) && (rev_input != "")) {
        default_lib_rev <- file.path(base_folder, basename(rev_input))
        if (!file.exists(default_lib_rev)) {
          rev_input <- df$reverse[i]
        }
      }
    } else {
      input <- x
    }
    if (!is.null(rev_input)) { # If reverse exists
      if (rev_input != "")
        input <- c(x, rev_input)
    }
  }
  if (is.null(input)) stop("filepath type not valid!")
  if (basename) input <- basename(input)
  return(input)
}

filepath_errors <- function(format) {
  stopifnot(is(format, "character"))
  stem <- "File did not exist,"
  format <- sub("qs$|rds$", "", format)
  candidates <- c(cov = paste(stem, "did you create covRle yet?"),
                  covl = paste(stem, "did you create covRleList yet?"),
                  bigwig = paste(stem, "did you create bigwig yet?",
                    " (only supports naming _forward.bigWig etc for now)"),
                  pshifted = paste(stem, "did you create pshifted files yet?"))
  stopifnot(format %in% names(candidates))
  return(candidates[format])
}

#' Output NGS libraries to R as variables
#'
#' By default loads the original files of the experiment into
#' the global environment, named by the rows of the experiment
#' required to make all libraries have unique names.\cr
#' Uses multiple cores to load, defined by multicoreParam
#'
#' The functions checks if the total set of libraries have already been loaded:
#' i.e. Check if all names from 'library.names' exists as S4 objects in
#' environment of experiment.
#' @param df an ORFik \code{\link{experiment}}
#' @inheritParams fimport
#' @param type a character(default: "default"), load files in experiment
#' or some precomputed variant, like "ofst" or "pshifted".
#' These are made with ORFik:::convertLibs(),
#' shiftFootprintsByExperiment(), etc.
#' Can also be custom user made folders inside the experiments bam folder.
#' It acts in a recursive manner with priority: If you state "pshifted",
#' but it does not exist, it checks "ofst". If no .ofst files, it uses
#' "default", which always must exists.\cr Presets are (folder is relative
#' to default lib folder, some types fall back to other formats if folder does not exist):\cr
#' - "default": load the original files for experiment, usually bam.\cr
#' - "ofst": loads ofst files from the ofst folder, relative to lib folder (falls back to default)\cr
#' - "pshifted": loads ofst, wig or bigwig from pshifted folder (falls back to ofst, then default)\cr
#' - "cov": Load covRle objects from cov_RLE folder (fail if not found)\cr
#' - "covl": Load covRleList objects, from cov_RLE_List folder (fail if not found)\cr
#' - "bed": Load bed files, from bed folder (falls back to default)\cr
#' - Other formats must be loaded directly with fimport
#' @param paths character vector, the filpaths to use,
#' default \code{filepath(df, type, only_unique_mappers = only_unique_mappers)}.
#' Change type argument if not what is wanted.
#' If that is not enough, then you can also update this argument.
#' But be careful about using this directly.
#' @param naming a character (default: "minimum"). Name files as minimum
#' information needed to make all files unique. Set to "full" to get full
#' names. Set to "fullexp", to get full name with experiment name as prefix,
#' the last one guarantees uniqueness.
#' @param library.names character vector, names of libraries, default:
#' name_decider(df, naming)
#' @param output.mode character, default "envir". Output libraries to environment.
#' Alternative: "list", return as list. "envirlist", output to envir and return
#' as list. If output is list format, the list elements are named from:
#' \code{bamVarName(df.rfp)} (Full or minimum naming based on 'naming' argument)
#' @param envir environment to save to, default
#' \code{envExp(df)}, which defaults to .GlobalEnv, but can be set with
#' \code{envExp(df) <- new.env()} etc.
#' @param verbose logical, default TRUE, message about library output status.
#' @param force logical, default TRUE If TRUE, reload library files even if
#' matching named variables are found in environment used by experiment
#'  (see \code{\link{envExp}}) A simple way to make
#' sure correct libraries are always loaded. FALSE is faster if data
#' is loaded correctly already. With FALSE, a variable is only reused if its
#' "filepath", "exp" and "unique_mappers" attributes match the library to
#' load, so same-named libraries of another experiment or file are reloaded.
#' @param validate_libs logical, default TRUE. If FALSE, don't check that default
#' files exists (i.e. bam files), useful if you are using pshifted ofst etc
#' and don't have the bams anymore.
#' @param only_unique_mappers logical, default \code{uniqueMappers(df)}.
#' Load file of only unique format type, located in './unique_mappers' relative
#' to bam files / default files. See ?uniqueMappers for more information.
#' @param BPPARAM how many cores/threads to use? default: bpparam().
#' To see number of threads used, do \code{bpparam()$workers}.
#' You can also add a time remaining bar, for a more detailed pipeline.
#' @return NULL (libraries set by envir assignment), unless output.mode is
#' "list" or "envirlist": Then you get a list of the libraries. The library
#' objects will have 3 additional attributes, "exp", "filepath"
#' and "short_name".
#' @importFrom BiocParallel bplapply
#' @importFrom BiocParallel bpparam
#' @export
#' @examples
#' ## Load a template ORFik experiment
#' df <- ORFik.template.experiment()
#' ## Default library type load, usually bam files
#' outputLibs(df, type = "default")
#' RFP_WT_r1
#' attr(RFP_WT_r1, "filepath")
#' attr(RFP_WT_r1, "exp")
#' ## .ofst file load, if ofst files does not exists
#' ## it will load default
#' # outputLibs(df, type = "ofst")
#' ## .wig file load, if wiggle files does not exists
#' ## it will load default
#' # outputLibs(df, type = "wig")
#' ## Load as list
#' outputLibs(df, output.mode = "list")
#' ## Load libs to new environment (called ORFik in Global)
#' # outputLibs(df, envir = assign(name(df), new.env(parent = .GlobalEnv)))
#' ## Load to hidden environment given by experiment
#' # envExp(df) <- new.env()
#' # outputLibs(df)
#'
#' @family ORFik_experiment
outputLibs <- function(df, type = "default",
                       paths = filepath(df, type,
                             only_unique_mappers = only_unique_mappers),
                       param = NULL, strandMode = 0, naming = "minimum",
                       library.names = name_decider(df, naming),
                       output.mode = "envir", chrStyle = NULL,
                       envir = envExp(df), verbose = TRUE, force = TRUE,
                       validate_libs = TRUE,
                       only_unique_mappers = uniqueMappers(df),
                       BPPARAM = bpparam()) {
  stopifnot(output.mode %in% c("envir", "list", "envirlist"))
  stopifnot(is.character(type))
  stopifnot(length(library.names) == nrow(df) & is(library.names, "character"))
  stopifnot(is.logical(force) & is.logical(verbose) & is.logical(validate_libs))

  dfl <- df
  if(!is(dfl, "list")) dfl <- list(dfl)
  all_libs <- NULL
  for (df in dfl) {
    validateExperiments(df, library.names, validate_libs)
    loaded <- libs_are_loaded(library.names, envir, paths = paths,
                              exp = name(df),
                              only_unique_mappers = only_unique_mappers)
    varNames <- library.names
    import_is_needed <- !all(loaded) | force
    if (import_is_needed) {
      if (verbose) message(paste0("Outputting libraries from: ", name(df)))
      if (is(BPPARAM, "SerialParam")) {
        libs <- lapply(seq_along(paths),
                       function(i, paths, df, chrStyle, param, strandMode, varNames, verbose,
                                only_unique_mappers) {
                           if (verbose) message(paste(i, ": ", varNames[i]))
                           fimport(paths[i], chrStyle, param, strandMode,
                                   only_unique_mappers)
                         }, paths = paths, chrStyle = chrStyle, df = df,
                         param = param, strandMode = strandMode, varNames = varNames,
                         verbose = verbose, only_unique_mappers = only_unique_mappers)
      } else {
        libs <- bplapply(seq_along(paths),
                         function(i, paths, df, chrStyle, param, strandMode, varNames, verbose,
                                  only_unique_mappers) {
                           if (verbose) message(paste(i, ": ", varNames[i]))
                           fimport(paths[i], chrStyle, param, strandMode,
                                   only_unique_mappers)
                         }, paths = paths, chrStyle = chrStyle, df = df,
                         param = param, strandMode = strandMode, varNames = varNames,
                         verbose = verbose, only_unique_mappers = only_unique_mappers,
                         BPPARAM = BPPARAM)
      }

      # assign to environment
      if (output.mode %in% c("envir", "envirlist")) {
        for (i in 1:nrow(df)) { # For each stage
          attr(libs[[i]], "exp") <- name(df)
          attr(libs[[i]], "name_short") <- varNames[i]
          attr(libs[[i]], "unique_mappers") <- only_unique_mappers
          if (mode(libs[[i]]) == "S4") attr(libs[[i]], "filepath") <- paths[i]
          assign(varNames[i], libs[[i]], envir = envir)
        }
      }
      if (output.mode %in% c("list", "envirlist")) {
        names(libs) <- varNames
        all_libs <- c(all_libs, libs)
      }

    } else if (output.mode %in% c("list", "envirlist")) {
      libs <- lapply(varNames, function(x) get(x, envir = envir))
      names(libs) <- varNames
      all_libs <- c(all_libs, libs)
    }
  }
  if (!is.null(all_libs)) return(all_libs)
  return(invisible(NULL))
}

name_decider <- function(df, naming) {
  stopifnot(naming %in% c("minimum", "full", "fullexp"))
  varNames <-
    if (naming == "minimum") {
       bamVarName(df)
    } else if (naming == "full") {
      bamVarName(df, FALSE, FALSE, FALSE, FALSE)
    } else bamVarName(df, FALSE, FALSE, FALSE, FALSE, FALSE)

  return(varNames)
}

libs_are_loaded <- function(lib_names, envir, paths = NULL, exp = NULL,
                            only_unique_mappers = NULL) {
  # A variable with the right name is only reused if it was loaded from the
  # same file (and experiment / mapper type), else libraries of another
  # experiment with colliding names would silently be used.
  vapply(seq_along(lib_names), function(i) {
    lib <- lib_names[i]
    if (!exists(x = lib, envir = envir, inherits = FALSE, mode = "S4"))
      return(FALSE)
    if (is.null(paths)) return(TRUE)
    obj <- get(lib, envir = envir, inherits = FALSE)
    same_file <- identical(as.character(attr(obj, "filepath", exact = TRUE)),
                           as.character(paths[[i]]))
    same_exp <- is.null(exp) ||
      identical(attr(obj, "exp", exact = TRUE), exp)
    same_mappers <- is.null(only_unique_mappers) ||
      identical(attr(obj, "unique_mappers", exact = TRUE), only_unique_mappers)
    same_file && same_exp && same_mappers
  }, logical(1))
}

#' Converted format of NGS libraries
#'
#' Export as either .ofst, .wig, .bigWig,.bedo (legacy format) or .bedoc (legacy format) files:\cr
#' Export files as .ofst for fastest load speed into R.\cr
#' Export files as .wig / bigWig for use in IGV or other genome browsers.\cr
#' The input files are checked if they exist from: \code{envExp(df)}.\cr
#'
#' We advice you to not use this directly, as other function are more safe
#' for library type conversions. See family description below. This is
#' mostly used internally in ORFik. It is only advised to use if large bam files
#' are already loaded in R and conversions are wanted from those.
#'
#' See \code{\link{export.ofst}}, \code{\link{export.wiggle}},
#' \code{\link{export.bedo}} and \code{\link{export.bedoc}}
#' for information on file formats.\cr
#' If libraries of the experiment are
#' already loaded into environment (default: .globalEnv) is will export
#' using those files as templates. If they are not in environment the
#' .ofst files from the bam files are loaded (unless you are converting
#' to .ofst then the .bam files are loaded).
#' @inheritParams outputLibs
#' @param out.dir optional output directory, default: libFolder(df),
#' if it is NULL, it will just reassign R objects to simplified libraries.
#' Will then create a final folder specfied as: paste0(out.dir, "/", type, "/").
#' Here the files will be saved in format given by the type argument.
#' @param addScoreColumn logical, default TRUE, if FALSE will not add
#' replicate numbers as score column, see ORFik::convertToOneBasedRanges.
#' @param addSizeColumn logical, default TRUE, if FALSE will not add
#' size (width) as size column, see ORFik::convertToOneBasedRanges.
#' Does not apply for (GAlignment version of.ofst) or .bedoc. Since they
#' contain the original cigar.
#' @param must.overlap default (NULL), else a GRanges / GRangesList object, so
#' only reads that overlap (must.overlap) are kept. This is useful when you
#' only need the reads over transcript annotation or subset etc.
#' @param method character, default "None", the method to reduce ranges,
#' for more info see \code{\link{convertToOneBasedRanges}}
#' @param type character, output format, default "ofst".
#' Alternatives: "ofst", "bigWig", "wig","bedo" or "bedoc". Which format you want.
#' Will make a folder within out.dir with this name containing the files.
#' @param input.type character, input type "ofst". Remember this function
#' uses the loaded libraries if existing, so this argument is usually ignored.
#' Only used if files do not already exist.
#' @param libs list, output of outputLibs as list of
#'  GRanges/GAlignments/GAlignmentPairs objects. Set input.type and force arguments to define parameters.
#' @param reassign.when.saving logical, default FALSE. If TRUE, will reassign
#' library to converted form after saving. Ignored when out.dir = NULL.
#' @return invisible NULL (saves files to disc or R .GlobalEnv)
#' @export
#' @family lib_converters
#' @examples
#' df <- ORFik.template.experiment()
#' #convertLibs(df, out.dir = NULL)
#' # Keep only 5' ends of reads
#' #convertLibs(df, out.dir = NULL, method = "5prime")
convertLibs <- function(df,
                        out.dir = libFolder(df),
                        addScoreColumn = TRUE, addSizeColumn = TRUE,
                        must.overlap = NULL, method = "None",
                        type = "ofst", input.type = "ofst",
                        reassign.when.saving = FALSE,
                        envir = envExp(df),
                        force = TRUE,
                        library.names = bamVarName(df),
                        libs = outputLibs(df, type = input.type, chrStyle = must.overlap, library.names = library.names,
                                          output.mode = "list", force = force, BPPARAM = BPPARAM),
                        BPPARAM = bpparam()) {
  if (!(type %in% c("ofst", "bedo", "bedoc", "wig", "bigWig")))
    stop("type must be either ofst, bedo or bedoc")
  validateExperiments(df, library.names)
  stopifnot(length(libs) == nrow(df))
  if (!is.null(must.overlap) & !is.gr_or_grl(must.overlap))
    stop("must.overlap must be GRanges or GRangesList object!")
  if (!is.null(out.dir)) {
    out.dir <- paste0(out.dir, "/", type, "/")
    dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)
    if (!dir.exists(out.dir)) stop("could not create directory!")
    message(paste("Saving,", type, "files to:", out.dir))
  }


  message("--------------------------")
  message("Converting libraries to new format: ", type)
  lapply(seq_along(libs), function(i) {
    f <- library.names[i]
    message(f)
    if (type %in% c("bedo", "wig")) { # bedo, wig
      gr <- convertToOneBasedRanges(gr = libs[[i]],
                                    addScoreColumn = addScoreColumn,
                                    addSizeColumn = addSizeColumn,
                                    method = method)
    } else if (type %in% c("bedoc", "ofst")) {
      gr <- collapseDuplicatedReads(x = libs[[i]],
                                    addScoreColumn = addScoreColumn)
    }

    if (!is.null(must.overlap)) gr <- optimizeReads(must.overlap, gr)

    if (!is.null(out.dir)) {
      output <- paste0(out.dir,
                       remove.file_ext(df$filepath[i], basename = TRUE),
                       ".", type)
      if (type == "bedo") {
        export.bedo(gr, output)
      } else if (type == "ofst"){
        export.ofst(gr, file = output)
      } else if (type == "wig"){
        export.wiggle(gr, file = output)
      } else if (type == "bigWig"){
        export.bigWig(gr, file = output)
      } else # Must be bedoc, check done
        export.bedoc(gr, output)
      if (reassign.when.saving)
        assign(x = f, value = gr, envir = envir)
    } else {
      assign(x = f, value = gr, envir = envir)
    }
    return(invisible(NULL))
  })
  return(invisible(NULL))
}

# Keep for legacy purpose for now
#' @inherit convertLibs
#' @export
simpleLibs <- convertLibs

#' Merge and save libraries of experiment
#'
#' Aggregate count of reads (from the "score" column) by making a merged library.
#' Only allowed for .ofst files!
#' @inheritParams outputLibs
#' @inheritParams ofst_merge
#' @param out_dir Ouput directory, default \code{file.path(dirname(df$filepath[1]), "ofst_merged")},
#' saved as "all.ofst" in this folder if mode is "all". Use a folder called pshifted_merged, for
#' default Ribo-seq ofst files.
#' @param lib_names_full character vector, default: bamVarName(df, skip.libtype = FALSE).
#' Name to assign to single libraries inside merged file, only kept if mode != "all"
#' @param mode character, default "all". Merge all or "rep" for collapsing replicates only, or
#' "lib" for collapsing all per library type.
#' @param base character path or NULL (default). Only for \code{mode = "all"}
#' with \code{keep_all_scores = FALSE}: an existing merged file (e.g. the current
#' "all.ofst") the libraries are added to, instead of re-merging every library.
#' It may be the output file itself. See \code{\link{ofst_merge}}.
#' @param subtract character paths or NULL (default). Only with \code{base}
#' semantics as in \code{\link{ofst_merge}}: unchanged inputs removed from the
#' base before adding new libraries. Use the OFST store when a library was
#' overwritten in place.
#' @param progress_file character path or NULL. Default
#' \code{file.path(out_dir, "Log.progress.tsv")}: a STAR-like progress log,
#' started fresh by each call, with one line per finished merge unit of each
#' output (label = output name, e.g. "all") and one "write" line per saved
#' output; columns are described in \code{\link{ofst_merge}}. Follow it with
#' \code{tail -f}. NULL disables it.
#' @return Invisible NULL. Merged files contain the summed score and, if
#' requested, individual library scores. Each output also has a companion
#' \code{<output>.ofst.removal_summary.rds}, readable with \code{readRDS()}:
#' the removal summary described in \code{ofst_merge}, or NULL if no filtering
#' occurred. The sidecar is replaced even for an unfiltered overwrite, so an
#' earlier filtering report is not silently left behind. Lossless pooled
#' \code{mode = "all"} merges without soft-clip removal also record inputs in
#' \code{.<output>.ofst.merge_inputs.rds}. Subtraction requires this sidecar
#' to match the base. Rebuild legacy bases before subtracting; a pipeline
#' \code{merge_input_files.csv} does not describe the base's merge settings.
#' @details Filtering controls are passed unchanged to \code{ofst_merge} for
#' each merge group. The default permits lossy positional rescue only when
#' distinct merged rows exceed \code{filter_target_rows}. Set
#' \code{allow_filtering = FALSE} for strict lossless operation.
#' By default \code{filter_tmpdir = out_dir}: compacted batches are written
#' directly to a private output-folder cache, without first filling system tmp.
#' If an alternate primary directory is explicitly supplied, the default
#' \code{filter_fallback_dir = out_dir} enables one restart on the output disk
#' if that primary fails. Completed outputs are not removed.
#' Set \code{filter_fallback_dir = NULL} to disable
#' this retry. Owned, verifiably abandoned output-side caches are checked on
#' startup; their ownership records can also identify abandoned primary scratch.
#' See \code{ofst_merge} for interrupt/crash cleanup limitations.
#' @export
#' @examples
#' df2 <- ORFik.template.experiment()
#' df2 <- df2[df2$libtype == "RFP",]
#' # Merge all
#' mergeLibs(df2, tempdir(), mode = "all", type = "default")
#' # Read as GRanges with mcols
#' fimport(file.path(tempdir(), "all.ofst"))
#' # Only keep total score, Read as direct fst data.table
#' mergeLibs(df2, tempdir(), mode = "all", type = "default", keep_all_scores = FALSE)
#' fst::read_fst(file.path(tempdir(), "all.ofst"))
#' # Collapse replicates
#' mergeLibs(df2, tempdir(), mode = "rep", type = "default")
#' paths <- file.path(tempdir(), paste0("RFP_", c("Mutant", "WT"), ".ofst"))
#' lapply(paths, fimport)
#' # Collapse by lib types (same as "all" in this case)
#' #mergeLibs(df2, tempdir(), mode = "lib", type = "default")
mergeLibs <- function(df, out_dir = file.path(libFolder(df), "ofst_merged"), mode = "all",
                      type = "ofst", keep_all_scores = TRUE, paths = filepath(df, type),
                      lib_names_full = bamVarName(df, skip.libtype = FALSE),
                      max_splits = 20, allow_filtering = TRUE,
                      filter_target_rows = 2^31 - 2, filter_seed = 1L,
                      max_filter_score = Inf, filter_chunk_rows = 5e6,
                      filter_tmpdir = out_dir, filter_fallback_dir = out_dir,
                      filter_input_summary = FALSE, filter_auto_memory = FALSE,
                      remove_softclips = FALSE, base = NULL, subtract = NULL,
                      filter_method = "position",
                      progress_file = file.path(out_dir, "Log.progress.tsv")) {
  restore_rng <- .ofst_rng_restore()
  on.exit(restore_rng(), add = TRUE)
  if ((!is.null(base) || !is.null(subtract)) && (!identical(mode, "all") || !isFALSE(keep_all_scores)))
    .ofst_abort("mergeLibs: base/subtract need mode = 'all' and keep_all_scores = FALSE.")
  if (!is.logical(remove_softclips) || length(remove_softclips) != 1L ||
      !is.null(dim(remove_softclips)) || is.na(remove_softclips))
    .ofst_abort("remove_softclips must be TRUE or FALSE.")
  .ofst_check_filter_method(filter_method)
  if (!is.character(mode) || length(mode) != 1L || is.na(mode) || !mode %in% c("all", "rep", "lib"))
    .ofst_abort("mergeLibs mode must be 'all', 'rep', or 'lib'.")
  if (!nrow(df) || nrow(df) != length(paths))
    .ofst_abort("mergeLibs requires a non-empty experiment and one input path per experiment row.")
  if (!is.character(lib_names_full) || length(lib_names_full) != nrow(df) ||
      anyNA(lib_names_full) || any(!nzchar(lib_names_full)) || anyDuplicated(lib_names_full))
    .ofst_abort("lib_names_full must contain one unique, non-empty character name per experiment row.")
  .ofst_filter_controls(allow_filtering, filter_target_rows, filter_seed,
                        max_filter_score, filter_chunk_rows, filter_tmpdir, filter_fallback_dir, filter_input_summary,
                        filter_auto_memory)
  if (!is.character(out_dir) || length(out_dir) != 1L || is.na(out_dir) || !nzchar(out_dir))
    .ofst_abort("out_dir must be one non-empty directory path.")
  filepaths <- paths
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(out_dir) || file.access(out_dir, 2L) != 0L)
    .ofst_abort("mergeLibs output directory '", out_dir, "' could not be created or is not writable.")
  .ofst_cleanup_stale_caches(out_dir)
  restore_progress <- .ofst_progress_open(progress_file, label = "mergeLibs", truncate = TRUE)
  on.exit(restore_progress(), add = TRUE)

  if (mode == "rep") {
    lib_names <- bamVarName(df, skip.libtype = FALSE, skip.replicate = TRUE)
    libs <- lapply(unique(lib_names), function(x) which(x == lib_names))
    names(libs) <- unique(lib_names)
  } else if (mode == "lib") {
    lib_names <- bamVarName(df, TRUE, TRUE, TRUE, TRUE, TRUE)
    libs <- lapply(unique(lib_names), function(x) which(x == lib_names))
    names(libs) <- unique(lib_names)
  } else {
    libs <- list(all = seq(nrow(df)))
  }

  for (name in names(libs)) {
    specific_paths <- filepaths[libs[[name]]]
    specific_names <- lib_names_full[libs[[name]]]
    save_path <- file.path(out_dir, paste0(name, ".ofst"))
    if (.ofst_progress_active()) assign("label", name, envir = .ofst_progress_state)
    track_inputs <- mode == "all" && isFALSE(keep_all_scores) && !remove_softclips
    manifest <- NULL
    if (track_inputs) {
      added <- .ofst_merge_file_snapshot(specific_paths)
      settings <- list(keepCigar = TRUE, sort = TRUE, remove_softclips = FALSE)
      if (!is.null(base)) {
        base_snapshot <- .ofst_merge_file_snapshot(base, what = "base", n = 1L)
        base_inputs <- .ofst_merge_base_inputs(base_snapshot, settings)
      }
    }
    dt <- ofst_merge(specific_paths, specific_names, keep_all_scores,
                     max_splits = max_splits, allow_filtering = allow_filtering,
                     filter_target_rows = filter_target_rows, filter_seed = filter_seed,
                     max_filter_score = max_filter_score, filter_chunk_rows = filter_chunk_rows,
                     filter_tmpdir = filter_tmpdir, filter_fallback_dir = filter_fallback_dir,
                     filter_input_summary = filter_input_summary, filter_auto_memory = filter_auto_memory,
                     remove_softclips = remove_softclips, base = base, subtract = subtract,
                     filter_method = filter_method)
    if (track_inputs) {
      .ofst_merge_check_snapshot(added, specific_paths)
      if (!is.null(base)) .ofst_merge_check_snapshot(base_snapshot, base)
      if (is.null(attr(dt, "removal_summary", exact = TRUE)) &&
          (is.null(base) || !is.null(base_inputs))) {
        if (length(subtract)) {
          removed <- .ofst_merge_file_snapshot(subtract)
          indices <- .ofst_merge_check_subtract(added, base_snapshot, removed, base_inputs)
          base_inputs <- base_inputs[-indices, , drop = FALSE]
        }
        manifest <- list(version = 1L, settings = settings,
                         inputs = if (is.null(base)) added else rbind(base_inputs, added))
      }
    }
    .ofst_progress_phase("write", 1L, nrow(dt))
    .ofst_save_merge(dt, save_path, manifest)
    .ofst_progress_unit(basename(save_path), rows = nrow(dt))
    dt <- NULL
  }
  return(invisible(NULL))
}

#' Remove ORFik experiment libraries load in R
#'
#' Variable names defined by df, in envir defined
#' @inheritParams outputLibs
#' @return NULL (objects removed from envir specified)
#' @export
#' @examples
#' df <- ORFik.template.experiment()
#' # Output to .GlobalEnv with:
#' # outputLibs(df)
#' # Then remove them with:
#' # remove.experiments(df)
remove.experiments <- function(df, envir = envExp(df)) {
  rm(list =  bamVarName(df), envir = envir)
  message(paste0("Removed loaded libraries from experiment:",
                 name(df)))
  return(invisible(NULL))
}

#' List current experiment available
#'
#' Will only search .csv extension, also exclude any experiment
#' with the word template.\cr
#' Results per experiment file are cached in
#' "<dir>/.ORFik_cache/list_experiments.qs2", with the size and modification
#' time of the file. Only new or changed files are parsed again, so a
#' directory with thousands of experiments is listed in a few hundredths
#' of a second. If the directory can not be written to, the cache is
#' silently not used. To never use it:
#' \code{options(ORFik.list.experiments.cache = FALSE)}.\cr
#' If validate is TRUE, validation is done on every call (not cached),
#' since library files can be removed without the experiment changing.
#' @param dir directory for ORFik experiments: default:
#' ORFik::config()["exp"], which by default is:
#' "~/Bio_data/ORFik_experiments/"
#' @inheritParams read.experiment
#' @param pattern allowed patterns in experiment file name:
#' default ("*", all experiments)
#' @param libtypeExclusive search for experiments with exclusivly this
#' libtype, default (NULL, all)
#' @param BPPARAM not used anymore, kept for backward compatibility.
#' All experiments are parsed and validated together in a single thread.
#' @return a data.table, 1 row per experiment with columns:\cr
#'  - experiment (name),\cr
#'  - organism\cr
#'  - author \cr
#'  - libtypes\cr
#'  - number of samples
#' @importFrom BiocParallel bplapply
#' @importFrom BiocParallel bpparam
#' @export
#' @examples
#' ## Make your experiments
#' df <- ORFik.template.experiment(TRUE)
#' df2 <- df[1:6,] # Only first 2 libs
#' ## Save them
#' # save.experiment(df, "~/Bio_data/ORFik_experiments/exp1.csv")
#' # save.experiment(df2, "~/Bio_data/ORFik_experiments/exp1_subset.csv")
#' ## List all experiment you have:
#' ## Path above is default path, so no dir argument needed
#' #list.experiments()
#' #list.experiments(pattern = "subset")
#' ## For non default directory experiments
#' #list.experiments(dir = "MY/CUSTOM/PATH)
list.experiments <- function(dir =  ORFik::config()["exp"],
                             pattern = "*", libtypeExclusive = NULL,
                             validate = TRUE,
                             BPPARAM = if(!validate){ BiocParallel::SerialParam()} else
                               BiocParallel::bpparam()) {
  all_experiments <- list.files(path = dir, pattern = "\\.csv")

  experiments <- grep(all_experiments, pattern = pattern, value = TRUE)
  experiments <- experiments[grep(experiments, pattern = "template", value = FALSE, invert = TRUE)]
  if (length(experiments) == 0) {
    message(paste("Searching for experiments in dir:", dir))
    stop("No experiments found, have you made any ?")
  }
  # Same as pasteDir(dir, experiments), cleaning of dir done once
  experiments <- paste0(pasteDir(dir, ""), experiments)

  info <- list.experiments.info.cached(experiments, dir, all_experiments)
  if (validate) list.experiments.validate(experiments, dir)

  libtypes <- lapply(info, function(x) x$libtype)
  names(libtypes) <- rep("libtype", length(libtypes))
  samples <- unlist(lapply(info, function(x) x$runs))
  organism <- unlist(lapply(info, function(x) x$organism))
  author <- unlist(lapply(info, function(x) x$author))

  dt <- data.table(name = gsub("\\.csv", "", basename(experiments)), organism, author,libtypes, samples)
  dt <- dt[order(organism, name),]
  if (!is.null(libtypeExclusive)) {
    message(paste("subset on libtype:", libtypeExclusive))
    match <- lapply(dt$libtypes, function(i) any(libtypeExclusive %in% i))
    match <- unlist(match)

    dt <- dt[match,]
  }
  return(dt)
}

#' Summary info of a single experiment, for list.experiments
#'
#' Reads the full experiment (slow path). Used when validate is TRUE and
#' as fallback for experiment files the fast parser does not recognize.
#' @param x path to experiment csv
#' @inheritParams list.experiments
#' @return a list with libtype, runs, organism and author
#' @keywords internal
#' @noRd
list.experiments.info.single <- function(x, dir, validate) {
  if (validate) {
    e <- read.experiment(x, dir, validate)
    list(libtype = unique(e$libtype), runs = length(e$libtype),
         organism = e@organism, author = e@author)
  } else {
    e <- read.experiment.as.list(x, dir)
    e$libtype <- e$parse_list$listData$libtype
    list(libtype = unique(e$libtype), runs = length(e$libtype),
         organism = e$org, author = e$author)
  }
}

#' Validate many experiments (fast)
#'
#' Same checks as \code{read.experiment(validate = TRUE)}, but on the
#' library tables only (no experiment objects are made), and with the sizes of
#' all library files of all experiments found in a single call.
#' An experiment that does not pass is opened with
#' \code{read.experiment(validate = TRUE)}, which stops with the error.
#' @inheritParams list.experiments.info
#' @return invisible(NULL) (Stops if an experiment is not valid)
#' @keywords internal
#' @noRd
list.experiments.validate <- function(experiments, dir) {
  tables <- lapply(experiments, function(x) {
    tryCatch(fread(x, skip = 3, header = TRUE, sep = ",",
                   stringsAsFactors = FALSE),
             error = function(e) NULL, warning = function(w) NULL)
  })
  files <- lapply(tables, experiment_table_files)
  size <- file.size(as.character(unlist(files, use.names = FALSE)))
  size <- split(size, factor(rep.int(seq_along(files), lengths(files)),
                             seq_along(files)))
  one_value <- function(x) length(unique(x)) == 1
  for (i in seq_along(experiments)) {
    lib <- tables[[i]]
    valid <- !is.null(lib) && tryCatch({
      library.names <- bamVarName(list(lib), skip.replicate = one_value(lib$rep),
                                  skip.condition = one_value(lib$condition),
                                  skip.stage = one_value(lib$stage),
                                  skip.fraction = one_value(lib$fraction),
                                  skip.experiment = TRUE)
      is.null(experiment_table_problem(lib, library.names, size = size[[i]]))
    }, error = function(e) FALSE)
    if (!valid) read.experiment(experiments[i], dir, validate = TRUE)
  }
  return(invisible(NULL))
}

#' Summary info of many experiments, with cache
#'
#' The cache is the table "<dir>/.ORFik_cache/list_experiments.qs2":
#' one row per experiment file, with its size and modification time when it
#' was parsed. Files that are new or have changed are parsed again, removed
#' files are dropped, and the cache is rewritten if anything changed
#' (written to a temporary file and renamed, so readers never see a partial
#' file). If the cache can not be read or written (read only directory,
#' broken file), it is silently not used. Set
#' \code{options(ORFik.list.experiments.cache = FALSE)} to never use it.
#' @inheritParams list.experiments.info
#' @param all_experiments character, names of all experiment files in dir,
#' cached files not in this set are dropped from the cache.
#' @return a list with one element per experiment, each a list with
#' libtype, runs, organism and author
#' @keywords internal
#' @noRd
list.experiments.info.cached <- function(experiments, dir,
                                         all_experiments = basename(experiments)) {
  if (!isTRUE(getOption("ORFik.list.experiments.cache", TRUE)))
    return(list.experiments.info(experiments, dir))
  cache_file <- file.path(dir, ".ORFik_cache", "list_experiments.qs2")
  state <- file.info(experiments, extra_cols = FALSE)
  now <- data.table(file = basename(experiments), size = as.numeric(state$size),
                    mtime = as.numeric(state$mtime))
  cache <- list.experiments.cache.read(cache_file)
  hit <- match(now$file, cache$file)
  same <- !is.na(hit) & cache$size[hit] == now$size & cache$mtime[hit] == now$mtime
  same[is.na(same)] <- FALSE

  info <- vector("list", length(experiments))
  hit <- hit[same]
  info[same] <- lapply(seq_along(hit), function(i, libtype, runs, organism, author) {
    list(libtype = libtype[[i]], runs = runs[i], organism = organism[i],
         author = author[i])
  }, libtype = cache$libtypes[hit], runs = cache$samples[hit],
  organism = cache$organism[hit], author = cache$author[hit])
  if (any(!same)) info[!same] <- list.experiments.info(experiments[!same], dir)

  removed <- !(cache$file %in% all_experiments)
  if (any(!same) || any(removed)) {
    # Only plain entries are stored, and not files changed the last seconds
    # (a new change could then give the same modification time)
    store <- which(!same & !is.na(now$mtime) &
                     now$mtime < as.numeric(Sys.time()) - 2)
    store <- store[vapply(info[store], function(x) {
      is.character(x$libtype) && !anyNA(x$libtype) &&
        is.integer(x$runs) && length(x$runs) == 1L &&
        is.character(x$organism) && length(x$organism) == 1L && !is.na(x$organism) &&
        is.character(x$author) && length(x$author) == 1L && !is.na(x$author)
    }, logical(1))]
    new <- cbind(now[store,], data.table(
      organism = vapply(info[store], function(x) x$organism, character(1)),
      author = vapply(info[store], function(x) x$author, character(1)),
      libtypes = lapply(info[store], function(x) x$libtype),
      samples = vapply(info[store], function(x) x$runs, integer(1))))
    cache <- rbind(cache[!removed & !(file %in% now$file[!same]),], new)
    list.experiments.cache.write(cache, cache_file)
  }
  return(info)
}

list.experiments.cache.columns <- function() {
  list(file = character(), size = numeric(), mtime = numeric(),
       organism = character(), author = character(), libtypes = list(),
       samples = integer())
}

list.experiments.cache.read <- function(cache_file) {
  empty <- as.data.table(list.experiments.cache.columns())
  if (!file.exists(cache_file)) return(empty)
  cache <- tryCatch(suppressWarnings(qs2::qs_read(cache_file, nthreads = 1)), error = function(e) NULL)
  template <- list.experiments.cache.columns()
  valid <- is.data.frame(cache) && identical(names(cache), names(template)) &&
    identical(vapply(cache, typeof, ""), vapply(template, typeof, "")) &&
    !anyNA(cache[, c("file", "size", "mtime", "organism", "author", "samples")]) &&
    all(vapply(cache$libtypes, is.character, logical(1)))
  if (!valid) return(empty)
  return(as.data.table(cache))
}

list.experiments.cache.write <- function(cache, cache_file) {
  tmp <- tempfile(".tmp_list_experiments_", tmpdir = dirname(cache_file))
  on.exit(suppressWarnings(file.remove(tmp[file.exists(tmp)])))
  ok <- tryCatch(suppressWarnings({
    dir.create(dirname(cache_file), showWarnings = FALSE)
    qs2::qs_save(cache, tmp, nthreads = 1)
    file.rename(tmp, cache_file)
  }), error = function(e) FALSE)
  return(invisible(isTRUE(ok)))
}

#' Summary info of many experiments, without validation (fast)
#'
#' Reads every file once as plain text and parses all files together:
#' organism and author from header lines 2 and 3, libtypes from the first
#' column of the library table and number of samples from the line count.
#' Only files in the standard layout written by \code{\link{save.experiment}}
#' are parsed this way, any other file (libtype not first column, quoted
#' commas, escapes, blank lines, values that are not plain text etc.) is
#' read with the general reader, so the result is the same as reading
#' each experiment with \code{read.experiment(validate = FALSE)}.
#' @param experiments character, full paths to experiment csv files
#' @inheritParams list.experiments
#' @return a list with one element per experiment, each a list with
#' libtype, runs, organism and author
#' @keywords internal
#' @noRd
list.experiments.info <- function(experiments, dir) {
  comma <- as.raw(44L)
  n_commas <- integer(length(experiments))
  txt <- character(length(experiments))
  size <- file.size(experiments)
  for (i in seq_along(experiments)) {
    bytes <- readBin(experiments[i], "raw", size[i])
    n_commas[i] <- sum(bytes == comma)
    txt[i] <- tryCatch(rawToChar(bytes), error = function(e) NA_character_)
  }
  lines <- strsplit(txt, "\n", fixed = TRUE)
  n <- lengths(lines)
  ok <- !is.na(txt) & n >= 5L &
    !grepl("\r", txt, fixed = TRUE, useBytes = TRUE) &
    !grepl("\\", txt, fixed = TRUE, useBytes = TRUE)
  info <- vector("list", length(experiments))

  if (any(ok)) {
    n <- n[ok]
    lines <- unlist(lines[ok], use.names = FALSE)
    file <- rep.int(seq_along(n), n)
    line <- sequence(n)
    count <- function(x) nchar(x, "bytes") -
      nchar(gsub(",", "", x, fixed = TRUE, useBytes = TRUE), "bytes")
    # Not plain text: read.table / fread would convert the column type
    special <- function(x) {
      x != "" & (grepl("^\\s|\\s$", x) | !grepl("[A-Za-z]", x) |
        toupper(x) %in% c("NA", "NAN", "INF", "T", "F", "TRUE", "FALSE") |
        !is.na(suppressWarnings(as.complex(x))))
    }
    # Info lines 1-3 (one column per file): key in field 5, value in field 6
    head <- matrix(lines[line <= 3L], nrow = 3L)
    field <- "(?:\"[^\",]*\"|[^\",'#]*)"
    key_value <- paste0("^(?:", field, ",){4}(", field, "),(", field, ")(?:,",
                        field, ")*$")
    key <- gsub("\"", "", sub(key_value, "\\1", head, perl = TRUE), fixed = TRUE)
    value <- gsub("\"", "", sub(key_value, "\\2", head, perl = TRUE), fixed = TRUE)
    dim(key) <- dim(value) <- dim(head)
    head_commas <- matrix(count(head), nrow = 3L)
    bad <- !grepl(key_value, head, perl = TRUE) | special(key) | special(value) |
      head_commas != rep(head_commas[1L, ], each = 3L)
    valid <- colSums(matrix(bad, nrow = 3L)) == 0L &
      !(colSums(key != "") == 0L & colSums(value != "") > 0L)
    # Library table: libtype must be first column, with plain text values,
    # and all lines the same number of columns (as the info lines)
    header <- lines[line == 4L]
    header_columns <- count(gsub("\"[^\"]*\"", "", header))
    is_lib <- line > 4L
    libtype <- substr(lines[is_lib], 1L,
                      regexpr(",", lines[is_lib], fixed = TRUE) - 1L)
    libtype <- factor(libtype)
    plain <- grepl("^(\"?)[A-Za-z][A-Za-z0-9_.-]*\\1$", levels(libtype)) &
      !special(gsub("\"", "", levels(libtype), fixed = TRUE))
    lib_bad <- !plain[as.integer(libtype)]
    levels(libtype) <- gsub("\"", "", levels(libtype), fixed = TRUE)
    valid <- valid & grepl("^\"?libtype\"?,", header) &
      !(seq_along(n) %in% file[is_lib][lib_bad]) &
      head_commas[1L, ] == header_columns
    uneven <- (n_commas[ok] - colSums(head_commas)) != count(header) * (n - 3L)
    if (any(uneven & valid)) { # Commas inside quotes ? Count per line without
      check <- which(is_lib & file %in% which(uneven & valid))
      check <- check[count(lines[check]) != header_columns[file[check]]]
      columns <- count(gsub("\"[^\"]*\"", "", lines[check]))
      uneven[uneven] <- seq_along(n)[uneven] %in%
        file[check][columns != header_columns[file[check]]]
    }
    valid <- valid & !uneven

    organism <- ifelse(key[2L, ] == "organism", value[2L, ], "")
    author <- ifelse(key[3L, ] == "author", value[3L, ], "")
    libtypes <- lapply(split(libtype, factor(file[is_lib], seq_along(n))),
                       function(x) as.character(unique(x)))
    fast <- lapply(which(valid), function(i) {
      list(libtype = libtypes[[i]], runs = n[i] - 4L, organism = organism[i],
           author = author[i])
    })
    info[which(ok)[valid]] <- fast
    ok[ok] <- valid
  }
  # Non standard files: general reader
  info[!ok] <- lapply(experiments[!ok], list.experiments.info.single,
                      dir = dir, validate = FALSE)
  return(info)
}

#' An ORFik experiment to see how it looks
#'
#' Toy-data created to resemble Zebrafish genes:\cr
#' Number of genes: 150\cr
#' Ribo-seq: 1 library
#' @param as.temp logical, default FALSE, load as ORFik experiment.
#' If TRUE, loads as data.frame template of the experiment.
#' @return an ORFik \code{\link{experiment}}
#' @export
#' @family ORFik_experiment
#' @examples
#' ORFik.template.experiment.zf()
ORFik.template.experiment.zf <- function(as.temp = FALSE) {
  sample_dir <- system.file("extdata/Danio_rerio_sample", "", package = "ORFik")
  # 2. Pick an experiment name
  exper <- "ORFik"
  # 3. Pick .gff/.gtf location
  txdb <- system.file("extdata/references/danio_rerio",
                      "annotations.gtf", package = "ORFik")
  fa <- system.file("extdata/references/danio_rerio",
                    "genome_dummy.fasta", package = "ORFik")
  template <- create.experiment(dir = sample_dir, saveDir = NULL,
                                exper, txdb = txdb, fa = fa,
                                organism = "Danio rerio",
                                author = "Tjeldnes",
                                viewTemplate = FALSE)
  # read experiment
  if (as.temp) return(template)
  return(read.experiment(template))
}

#' An ORFik experiment to see how it looks
#'
#' Toy-data created to resemble human genes:\cr
#' Number of genes: 6\cr
#' Genome size: 1161nt x 6 chromosomes = 6966 nt\cr
#' Experimental design (2 replicates, Wild type vs Mutant)\cr
#' CAGE: 4 libraries\cr
#' PAS (poly-A): 4 libraries\cr
#' Ribo-seq: 4 libraries\cr
#' RNA-seq: 4 libraries\cr
#' @param as.temp logical, default FALSE, load as ORFik experiment.
#' If TRUE, loads as data.frame template of the experiment.
#' @return an ORFik \code{\link{experiment}}
#' @export
#' @family ORFik_experiment
#' @examples
#' ORFik.template.experiment()
ORFik.template.experiment <- function(as.temp = FALSE) {
  sample_dir <- system.file("extdata/Homo_sapiens_sample", "", package = "ORFik")
  # 2. Pick an experiment name
  exper <- "ORFik"
  # 3. Pick .gff/.gtf location
  txdb <- system.file("extdata/references/homo_sapiens",
                      "Homo_sapiens_dummy.gtf.db", package = "ORFik")
  fa <- system.file("extdata/references/homo_sapiens",
                    "Homo_sapiens_dummy.fasta", package = "ORFik")
  template <- create.experiment(dir = sample_dir, saveDir = NULL,
                                exper, txdb = txdb, fa = fa,
                                organism = "Homo sapiens",
                                author = "Tjeldnes",
                                viewTemplate = FALSE, types = "ofst")
  # read experiment
  if (as.temp) return(template)
  return(read.experiment(template))
}
