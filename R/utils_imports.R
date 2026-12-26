#' Load bed file as GRanges
#'
#' Wraps around \code{\link[rtracklayer:BEDFile-class]{import.bed}} and
#' tries to speed up loading with the
#' use of data.table. Supports gzip, gz, bgz and bed formats.
#' Also safer chromosome naming with the argument chrStyle
#' @param filePath The location of the bed file
#' @inheritParams matchSeqStyle
#' @importFrom data.table fread setDF
#' @importFrom tools file_ext
#' @importFrom rtracklayer import.bed
#' @return a \code{\link[GenomicRanges:GRanges-class]{GRanges}} object
#' @export
#' @family utils
#' @examples
#' # path to example CageSeq data from hg19 heart sample
#' cageData <- system.file("extdata", "cage-seq-heart.bed.bgz",
#'                         package = "ORFik")
#' fread.bed(cageData)
#'
fread.bed <- function(filePath, chrStyle = NULL) {

  if (.Platform$OS.type == "unix") {
    if (file.exists(filePath)) {
      if (any(file_ext(filePath) %in% c("gzip", "gz", "bgz"))) {
        bed <- bedToGR(setDF(
          fread(cmd = paste("gunzip -c", filePath), sep = "\t")))
      } else if (file_ext(filePath) == "bed"){
        bed <- bedToGR(setDF(fread(filePath, sep = "\t")))
      } else {
        bed <- import.bed(con =  filePath)
      }
    } else {stop("Filepath specified does not name existing file.")}
  } else {
    ## NB: Windows user will have slower loading
    bed <- import.bed(con =  filePath)
  }

  return(matchSeqStyle(bed, chrStyle))
}

#' Custom bam reader
#'
#' Read in Bam file from either single end or paired end.
#' Safer combined version of \code{\link[GenomicAlignments]{readGAlignments}} and
#' readGAlignmentPairs that takes care of some common errors.\cr
#' If QNAMES of the aligned reads are from collapsed fasta files
#' (if the names are formated from collapsing in either
#' (ORFik, ribotoolkit or fastx)), the
#' bam file will contain a meta column called "score" with the counts
#' of duplicates per read. Only works for single end reads, as perfect duplication
#' events for paired end is more rare and therefor not supported!.\cr
#'
#' In the future will use a faster .bam loader for big .bam files in R.
#' @param path a character / data.table with path to .bam file. There
#' are 3 input file possibilities.
#' \itemize{
#'  \item{single end : a character path (length 1)}
#'  \item{paired end (1 file) : Either a character path (length of 2),
#'  where path[2] is "paired-end", or a data.table with 2 columns,
#'  forward = path & reverse = "paired-end"}
#'  \item{paired end (2 files) : Either a character path (length of 2),
#'  where path[2] is path to R2, or a data.table with 2 columns,
#'  forward = path to R1 & reverse = path to R2. (This one is not used often)}
#' }

#' @inheritParams matchSeqStyle
#' @inheritParams GenomicAlignments::readGAlignments
#' @param strandMode numeric, default 0. Only used for paired end bam files.
#' One of (0: strand = *, 1: first read of pair is +, 2: first read of pair is -).
#' See ?strandMode. Note: Sets default to 0 instead of 1, as readGAlignmentPairs uses 1.
#' This is to guarantee hits, but will also make mismatches of overlapping
#' transcripts in opposite directions.
#' @param read_strand RNA single-end orientation: auto uses a validated sidecar,
#' alignment preserves physical strand, opposite reverses it, unstranded retains
#' physical strands for unstranded counting. Existing strandMode controls pairs.
#' @param only_unique_mappers, logical, default FALSE. Only load unique mappers.
#' For bam files it extracts NH flag, for other formats, it presumes the presence of
#' a directory './unique_mappers' relative to bam file directory.
#' @return a \code{\link[GenomicAlignments:GAlignments-class]{GAlignments}} or \code{\link[GenomicAlignments:GAlignmentPairs-class]{GAlignmentPairs}} object of bam file
#' @importFrom Rsamtools scanBam BamFile ScanBamParam
#' @export
#' @family utils
#' @examples
#' bam_file <- system.file("extdata/Danio_rerio_sample", "ribo-seq.bam", package = "ORFik")
#' readBam(bam_file, "UCSC")
readBam <- function(path, chrStyle = NULL, param = NULL, strandMode = 0,
                    only_unique_mappers = FALSE, read_strand = "auto") {
  source_path <- if (is.character(path)) path[1] else if (is(path, "data.table")) path$forward else NULL
  rna_record <- if (read_strand == "auto") rna_strand_record(source_path) else NULL
  selected_first <- !is.null(rna_record) && identical(rna_record$selected_mate, 1L)
  if (selected_first) {
    # Match massiveNGSpipe's single-mate representation for legacy paired BAMs.
    # Retain the physical BAM and select R1 on import, then normalize its strand.
    path <- source_path
    if (is.null(param)) param <- Rsamtools::ScanBamParam()
    old_flags <- Rsamtools::bamFlag(param)
    old_flags["isFirstMateRead"] <- TRUE
    Rsamtools::bamFlag(param) <- do.call(Rsamtools::scanBamFlag, as.list(old_flags))
  }
  if (only_unique_mappers && selected_first) {
    Rsamtools::bamTag(param) <- unique(c(Rsamtools::bamTag(param), "NH"))
  }
  if (!(length(path) %in% c(1,2))) stop("readBam must have 1 or 2 bam files!")
  if (is(path, "factor")) path <- as.character(path)
  # If data.table path
  if (is(path, "data.table")) {
    if (path$reverse == "paired-end") {
      message("ORFik reads this paired end bam as readGAlignmentPairs")
      message(paste("strandMode =", strandMode, ". Update it if is wrong!"))
      bam <- matchSeqStyle(readGAlignmentPairs(path$forward, param = param,
                                               strandMode = strandMode), chrStyle)
      if (length(bam) == 0)
        stop(paste("File", path$forward,
                   "was read as paired-end file, but had 0 paired reads!"))
    } else {
      message("ORFik reads these split paired end bams as readGAlignments combination")
      bam <- matchSeqStyle(c(readGAlignments(path$forward, param = param),
                             readGAlignments(path$reverse, param = param)), chrStyle)
    }
  } else if (is(path, "character") & length(path) == 2) {
    if (path[2] == "paired-end"){
      message("ORFik reads paired end bam in as readGAlignmentPairs")
      message(paste("strandMode =", strandMode, ". Update it if is wrong!"))
      bam <- matchSeqStyle(readGAlignmentPairs(path[1], param = param,
                                               strandMode = strandMode), chrStyle)
      if (length(bam) == 0)
        stop(paste("File", path[1],
                   "was read as paired-end file, but had 0 paired reads!"))
    } else {
      message("ORFik reads these split paired end bams as readGAlignments combination")
      bam <- matchSeqStyle(c(readGAlignments(path[1], param = param),
                             readGAlignments(path[2], param = param)), chrStyle)
    }
  } else {
    bam <- matchSeqStyle(readGAlignments(path, param = param), chrStyle)

    if (bamIsCollapsed(path)) {
      scores <- bamLoadCollapsedScores(path, param)
      if (ncol(mcols(bam)) > 0) {
        mcols(bam) <- cbind(DataFrame(score = scores), mcols(bam))
      } else mcols(bam) <- DataFrame(score = scores)
    }
  }

  if (only_unique_mappers && selected_first) {
    if (!"NH" %in% names(mcols(bam))) stop("Selected-mate unique import requires NH tags")
    bam <- bam[!is.na(mcols(bam)$NH) & mcols(bam)$NH == 1L]
  } else if (only_unique_mappers) {
    unique_mapper_status <- readBamIsUniqueMapper(path)
    if (length(bam) != length(unique_mapper_status[[1]]))
      stop("Not equal length to unique mapper status vector and bam file!")
    bam <- bam[unique_mapper_status[[1]] == TRUE]
  }
  orientation <- rna_strand_resolve(if (is.character(path) && length(path) == 1L) path else NULL, read_strand)
  if (is(bam, "GAlignments")) bam <- normalize_rna_strand(bam, orientation)
  else if (orientation != "alignment") stop("Use strandMode to interpret paired RNA alignments")
  return(bam)
}

bamIsCollapsed <- function(path, yieldSize = 2) {
  # Check if it is a collapsed reads format bam file
  # Get qnames with the data (check first 2 rows)
  headers <- unlist(scanBam(BamFile(path, yieldSize=yieldSize),
                            param = ScanBamParam(what = "qname")),
                    use.names = FALSE)
  # Check with and without extra ">" start sign
  return(all(seq_along(headers) %in%
               grep("(^(>|>seq)\\d+(-|_x)\\d+$)|(^(seq)\\d+(-|_x)\\d+$)",
                    headers)))
}

bamLoadCollapsedScores <- function(path, param) {
  if (is.null(param)) {
    param_header <- ScanBamParam(what = "qname")
  } else {
    param_header <- param
    bamTag(param_header) <- character(0) # Else tags can be loaded too
    bamWhat(param_header) <- "qname"
  }
  headers <- unlist(scanBam(path, param = param_header),
                    use.names = FALSE)
  format.header <- ifelse(all(seq_along(headers) %in%
                                grep("^>seq\\d+_x\\d+$|^seq\\d+_x\\d+$", headers)),
                          "ribotoolkit",
                          "fastx")
  scores <- if (format.header == "ribotoolkit") {
    as.integer(gsub(".*_x", "", headers))
  } else {
    as.integer(gsub(".*-", "", headers))
  }
  if (anyNA(scores)) {
    stop("Bam file was read as collapsed bam with score column in qname,
           but score format contains NA values, report on github if you need help.")
  }

  return(scores)
}

#' Read sequences from bam
#'
#' The 'seq' flag of the bam, with a specified number of rows
#' @param path path to bam file
#' @param yieldSize integer, default NA_integer_, number of reads to read in,
#' set to NA_integer_ to get full file.
#' @return a DNAStringSet of length yieldSize (all in file if NA was specified)
#' @export
#' @examples
#' df <- ORFik.template.experiment.zf()
#' bam_file_path <- filepath(df, "default")
#' readBamSeqs(bam_file_path, 1e2)
readBamSeqs <- function(path, yieldSize = NA_integer_) {
  param <- ScanBamParam(what = "seq")
  return(scanBam(BamFile(path, yieldSize = yieldSize), param = param)[[1]]$seq)
}

#' Read unique mapper status from bam
#'
#' The 'seq' flag of the bam, with a specified number of rows
#' @param bam_paths paths to bam files
#' @inheritParams readBamSeqs
#' @return a list of logical elements, 1 for each bam file, TRUE is unique
#' mapper.
#' @export
#' @examples
#' df <- ORFik.template.experiment.zf()
#' bam_file_path <- filepath(df, "default")
#' readBamIsUniqueMapper(bam_file_path, 1e2)
readBamIsUniqueMapper <- function(bam_paths, yieldSize = NA_integer_) {
  param <- ScanBamParam(tag = c("NH"))
  list <- lapply(bam_paths, function(bam) {
    scanBam(BamFile(bam, yieldSize = yieldSize), param=param)[1][[1]]$tag$NH == 1
  })
  names(list) <- basename(bam_paths)
  attr(list, "unique_mappers_summary") <- sapply(list, table)
  return(list)
}

#' Custom wig reader
#'
#' Given 2 wig files, first is forward second is reverse.
#' Merge them and return as GRanges object.
#' If they contain name reverse and forward, first and second order
#' does not matter, it will search for forward and reverse.
#'
#' @param path a character path to two .wig files, or a data.table
#' with 2 columns, (forward, filepath) and reverse, only 1 row.
#' @inheritParams matchSeqStyle
#' @importFrom rtracklayer import.wig
#' @return a \code{\link[GenomicRanges:GRanges-class]{GRanges}} object of the file/s
#' @family utils
#'
readWig <- function(path, chrStyle = NULL) {
  if (is(path, "character")) {
    if (length(path) != 2) stop("readWig must have 2 wig files,
                              one forward strand and one reverse!")

    forwardPath <- grep("forward|fwd", path)
    reversePath <- grep("reverse|rev", path)
    reversePath <- reversePath[!(reversePath %in% forwardPath)]
    if (length(forwardPath) == 1 & length(reversePath) == 1){
      forwardIndex <- forwardPath
      reverseIndex <- reversePath
    } else {
      forwardIndex <- 1
      reverseIndex <- 2
    }

    forward <- import.wig(path[forwardIndex])
    reverse <- import.wig(path[reverseIndex])
  } else if (is(path, "data.table")) {
    if (!is.null(path$forward)) {
      forward <- import.wig(path$forward)
    } else forward <- import.wig(path$filepath)
    reverse <- import.wig(path$reverse)
  }
  strand(forward) <- "+"
  strand(reverse) <- "-"
  return(matchSeqStyle(c(forward, reverse), chrStyle))
}

#' Custom bigWig reader
#'
#' Given 2 bigWig files (.bw, .bigWig), first is forward second is reverse.
#' Merge them and return as GRanges object.
#' If they contain name reverse and forward, first and second order
#' does not matter, it will search for forward and reverse.
#'
#' @param path a character path to two .bigWig files, or a data.table
#' with 2 columns, (forward, filepath) and reverse, only 1 row.
#' @inheritParams matchSeqStyle
#' @inheritParams rtracklayer::import.bw
#' @importFrom rtracklayer import.bw
#' @return a \code{\link[GenomicRanges:GRanges-class]{GRanges}} object of the file/s
#' @family utils
#'
readBigWig <- function(path, chrStyle = NULL, as = "GRanges") {
  if (is(path, "character")) {
    if (length(path) != 2) stop("readWig must have 2 wig files,
                              one forward strand and one reverse!")
    forwardIndex <- 1
    reverseIndex <- 2
    forwardPath <- grep("forward|fwd", path)
    reversePath <- grep("reverse|rev", path)
    if (length(forwardPath) == 1 & length(reversePath) == 1) {
      forwardIndex <- forwardPath
      reverseIndex <- reversePath
    }
    forward <- import.bw(path[forwardIndex], as = as)
    reverse <- import.bw(path[reverseIndex], as = as)
  } else if (is(path, "data.table")) {
    if (!is.null(path$forward)) {
      forward <- import.bw(path$forward, as = as)
    } else forward <- import.bw(path$filepath, as = as)
    reverse <- import.bw(path$reverse, as = as)
  }
  if (as == "GRanges") {
    strand(forward) <- "+"
    strand(reverse) <- "-"
    return(matchSeqStyle(suppressWarnings(c(forward, reverse)), chrStyle))
  } else if(as =="RleList") {
    return(matchSeqStyle(covRle(forward, reverse), chrStyle))
  } else { # NumericList
    return(list(forward, reverse))
  }
}

#' Import region from fastwig
#'
#' @param gr a GRanges object of exons
#' @param dir prefix to filepath for file strand and chromosome will be added
#' @param id id to column type, not used currently!
#' @param readlengths integer / character vector, default "all". Or a subset
#' of readlengths.
#' @return a data.table with columns specified by readlengths
#' @importFrom fst fst
#' @export
import.fstwig <- function(gr, dir, id = "", readlengths = "all") {

  if (length(unique(seqnames(gr))) > 1) stop("Ranges from multiple chromosomes given",
                                             ", fstwig only saves 1 at a time!")
  gr <- grDT(gr)
  strand <- ifelse(gr$strand[1] == "+", "forward", "reverse")
  if (id == "") {id <- NULL}
  file <- paste(dir, "_", as.character(gr[1]$seqnames), "_", strand, ".fstwig", sep = "")
  reads <- fst(file)
  cols <- colnames(reads)
  if (!all(readlengths == "all")) {
    colids <- as.character(readlengths)
    # TODO: add id support
    #colids <- paste(id, readlengths, sep = "_")
    cols <- colids[colids %in% cols]
    if (length(cols) == 0) stop("Select columns does not exist in fstwig file!")
  }
  cov <-  mapply(function(x,y) read_fst(file, from = x, to = y, columns = cols),
                 x = gr$start, y = gr$end, SIMPLIFY = FALSE)

  cov <- rbindlist(cov)
  if (length(cols) == 1) {
    colnames(cov) <- cols
  }
  return(cov)
}


#' Load GRanges object from .bedo
#'
#' .bedo is .bed ORFik, an optimized bed format for coverage reads with read lengths
#' .bedo is a text based format with columns (6 maximum):\cr
#' 1. chromosome\cr 2. start\cr 3. end\cr 4. strand\cr
#' 5. ref width (cigar # M's, match/mismatch total)\cr
#' 6. duplicates of that read\cr
#'
#' Positions are 1-based, not 0-based as .bed.
#' export with export.bedo
#' @param path a character, location on disc (full path)
#' @return GRanges object
#' @importFrom tools file_ext
#' @export
import.bedo <- function(path) {
  if (file_ext(path) != "bedo") stop("import.bedo can only load .bedo files!")
  dt <- fread(input = path)
  if (is.null(dt$end)) dt$end <- dt$start
  return(makeGRangesFromDataFrame(dt, keep.extra.columns = TRUE))
}

#' Load GAlignments object from .bedoc
#'
#' A much faster way to store, load and use bam files.\cr
#' .bedoc is .bed ORFik, an optimized bed format for coverage reads with
#' cigar and replicate number.\cr
#' .bedoc is a text based format with columns (5 maximum):\cr
#' 1. chromosome\cr 2. cigar: (cigar # M's, match/mismatch total)
#' \cr 3. start (left most position) \cr 4. strand (+, -, *)\cr
#' 5. score: duplicates of that read\cr
#'
#' Positions are 1-based, not 0-based as .bed.
#' export with export.bedo
#' @param path a character, location on disc (full path)
#' @return GAlignments object
#' @importFrom tools file_ext
#' @export
import.bedoc <- function(path) {
  if (file_ext(path) != "bedoc")
    stop("import.bedoc can only load .bedoc files!")
  return(getGAlignments(fread(input = path, stringsAsFactors = TRUE)))
}

#' Load GRanges / GAlignments object from .ofst
#'
#' A much faster way to store, load and use bam files.\cr
#' .ofst is ORFik fast serialized object,
#' an optimized format for coverage reads with
#' cigar and replicate number. It uses the fst format as back-end:
#' \code{\link[fst]{fst-package}}.\cr A .ofst ribo seq file can compress the
#' information in a bam file from 5GB down to a few MB. This new files has
#' super fast reading time, only a few seconds, instead of minutes. It also has
#' random index access possibility of the file. \cr
#' .ofst is represented as a data.frane format with minimum 4 columns:\cr
#' 1. chromosome\cr  2. start (left most position) \cr 3. strand (+, -, *)\cr
#' 4. width (not added if cigar exists, see below for more details)\cr
#' 5. cigar (not needed if width exists):
#'  (cigar # M's, match/mismatch total) \cr
#' 5. score: duplicates of that read\cr
#' 6. size: qwidth according to reference of read\cr\cr
#' If file is from \code{\link[GenomicAlignments:GAlignmentPairs-class]{GAlignmentPairs}},
#' it will contain a cigar1, cigar2 instead
#' of cigar and start1 and start2 instead of start
#'
#' If 'width' is not defined, it checks for column called 'end'. If
#' If neither width or end is defined, then all widths are presumed to be 1.
#' I.e. single nucleotide points. \cr
#' Other columns can be named whatever you want and added to meta columns.
#' Positions are 1-based, not 0-based as .bed.
#' Import with import.ofst
#' @param file a path to a .ofst file
#' @inheritParams readBam
#' @param seqinfo Seqinfo object, defaul NULL (created from ranges).
#' Add to avoid warnings later on differences in seqinfo.
#' @return a GAlignment, GAlignmentPairs or GRanges object,
#' dependent of if cigar/cigar1 is defined in .ofst file.
#' @importFrom fst read_fst
#' @export
#' @examples
#' ## GRanges
#' gr <- GRanges("1:1-3:-")
#' tmp <- file.path(tempdir(), "path.ofst")
#' # export.ofst(gr, file = tmp)
#' # import.ofst(tmp)
#' ## GAlignment
#' # Make input data.frame
#' df <- data.frame(seqnames = "1", cigar = "3M", start = 1L, strand = "+")
#' ga <- ORFik:::getGAlignments(df)
#' # export.ofst(ga, file = tmp)
#' # import.ofst(tmp)
import.ofst <- function(file, strandMode = 0, seqinfo = NULL) {
  df <- read_fst(file)
  if ("cigar" %in% colnames(df)) {
    getGAlignments(df, seqinfo = seqinfo)
  } else if ("cigar1" %in% colnames(df)) {
    getGAlignmentsPairs(df, strandMode = strandMode, seqinfo = seqinfo)
  } else getGRanges(df, seqinfo = seqinfo)
}

#' Load any type of sequencing reads
#'
#' Wraps around ORFik file format loaders and rtracklayer::import
#' and tries to speed up loading with the
#' use of data.table. Supports gzip, gz, bgz compression formats.
#' Also safer chromosome naming with the argument chrStyle
#'
#' NOTE: For wig/bigWig files you can send in 2 files, so that it automatically
#' merges forward and reverse stranded objects. You can also just send 1 wig/bigWig file,
#' it will then have "*" as strand.
#' @param path a character path to file (1 or 2 files),
#'  or data.table with 2 colums(forward&reverse)
#'  or a GRanges/Galignment/GAlignmentPairs object etc.
#'  If it is ranged object it will presume to be
#'  already loaded, so will return the object as it is,
#'  updating the seqlevelsStyle if given.
#' @inheritParams readBam
#' @importFrom tools file_ext
#' @importFrom tools file_path_sans_ext
#' @importFrom rtracklayer import
#' @return a \code{\link[GenomicAlignments:GAlignments-class]{GAlignments}}/\code{\link[GenomicRanges:GRanges-class]{GRanges}} object,
#'  depending on input.
#' @export
#' @family utils
#' @examples
#' bam_file <- system.file("extdata/Danio_rerio_sample", "ribo-seq.bam", package = "ORFik")
#' fimport(bam_file)
#' # Certain chromosome naming
#' fimport(bam_file, "NCBI")
#' # Paired end bam strandMode 1:
#' fimport(bam_file, strandMode = 1)
#' # (will have no effect in this case, since it is not paired end)
#'
fimport <- function(path, chrStyle = NULL, param = NULL, strandMode = 0,
                    only_unique_mappers = FALSE, read_strand = "auto") {
  if (is(path, "data.table")) {
    if (ncol(path) == 2 && identical(colnames(path), c("forward", "reverse"))) {
      path <- c(path$forward, path$reverse)
    } else stop("When path is data.table,",
                "it must have 2 columns (forward&reverse)")
  } else if (is(path, "list")) {
    if (!(all(lengths(path) %in% c(1,2))) | length(path) != 1) {
      stop("When path is list,",
           "it must have 1 or 2 elements (forward, reverse)")
    }
  }
  if (is(path, "list") | is(path, "data.table") | is(path, "character")) {
    path <- unlist(path)
    path <- path[path != ""]
    pairedEndBam <- FALSE
    if (length(path) == 2) {
      if (path[2] == "paired-end") {
        pairedEndBam <- TRUE
        path <- path[1]
      }
    }
  }

  if (is.character(path)) {
    if (all(file.exists(path))) {
      fext <- file_ext_without_compression(path)

      if (length(path) == 2) { # Multiple file paths
        if (all(fext %in% c("wig"))) {
          return(readWig(path, chrStyle))
        } else if (all(fext %in% c("bam"))) {
          return(readBam(path, chrStyle, param, strandMode, only_unique_mappers, read_strand))
        } else if (all(fext %in% c("bigWig", "bw"))) {
          return(readBigWig(path, chrStyle))
        } else stop("only bigWig (bw), wig and bam formats allowed for 2 files input!")
      } else if (length(path) == 1) { # Only 1 file path given
        if (fext == "bam") {
          if (pairedEndBam) path <- c(path, "paired-end")
          return(readBam(path, chrStyle, param, strandMode, only_unique_mappers, read_strand))
        } else if (fext == "bed" |
                   file_ext(file_path_sans_ext(path,
                                               compression = TRUE)) == "bed" |
                   file_ext(file_path_sans_ext(path, compression = FALSE))
                   == "bed") {
          return(fread.bed(path, chrStyle))
        } else if (fext == "bedo") {
          return(matchSeqStyle(import.bedo(path), chrStyle))
        } else if (fext == "bedoc") {
          return(matchSeqStyle(import.bedoc(path), chrStyle))
        } else if (fext == "ofst") {
          x <- matchSeqStyle(import.ofst(path, strandMode), chrStyle)
          record <- rna_strand_record(path)
          if (!is.null(record)) {
            if (!isTRUE(record$normalized)) stop("OFST RNA provenance is not normalized: ", path)
            attr(x, "rna_strand") <- record$read_strand
          }
          return(x)
        } else if (fext %in% c("covrds", "covqs")) {
          return(matchSeqStyle(read_RDSQS(path), chrStyle))
        } else return(matchSeqStyle(import(path), chrStyle))
      } else stop("fimport takes either 1 or 2 files!")
    } else stop(paste(path, "does not exist as File/Files!"))
  } else if (is.gr_or_grl(path) | is(path, "GAlignments") |
             is(path, "GAlignmentPairs")) {
    return(matchSeqStyle(path, chrStyle))
  } else {
    stop("path must be either a valid character",
         " filepath or ranged object.")
  }
}

#' Get file extension of files without compressions
#'
#' @param x character paths
#' @param compressions character vector, default: c("gzip", "gz", "bgz", "zip").
#' Expand if you have other formats
#' @return character vector of file extensions of paths excluding suffix vector defined in compression.
#' @export
#' @examples
#' file_ext_without_compression(c("abc.bam.gz", "def.bam.zip"))
file_ext_without_compression <- function(x, compressions = c("gzip", "gz", "bgz", "zip")) {
  fext <- file_ext(x)
  areCompressed <- fext %in% compressions
  fext[areCompressed] <- file_ext(file_path_sans_ext(x[areCompressed],
                                                     compression = FALSE))
  return(fext)
}

#' Convenience wrapper for Rsamtools FaFile
#'
#' Get fasta file object, to find sequences in file.\cr
#' Will load and import file if necessarry.
#' @param faFile \code{\link[Rsamtools:FaFile-class]{FaFile}}, BSgenome, fasta/index file path or an
#' ORFik \code{\link{experiment}}. This file is usually used to find the
#' transcript sequences from some GRangesList.
#' @importFrom Rsamtools FaFile
#' @importFrom methods is
#' @return a \code{\link[Rsamtools:FaFile-class]{FaFile}} or BSgenome
#' @family utils
#' @export
#' @examples
#' # Some fasta genome with existing fasta index in same folder
#' path <- system.file("extdata/references/danio_rerio", "genome_dummy.fasta", package = "ORFik")
#' findFa(path)
#'
findFa <- function(faFile) {
  if (is.list(faFile)) faFile <- faFile[[1]]
  if (is.character(faFile)) {
    if (file.exists(faFile)) {
      return(FaFile(faFile))
    } else {
      stop("faFile does not name a valid fasta/index file")
    }
  } else if (is(faFile, "FaFile") || is(faFile, "BSgenome")) {
    return(faFile)
  } else if (is(faFile, "experiment")) {
    return(FaFile(faFile@fafile))
  } else if (is(faFile, "DNAStringSet")) {
    return(faFile)
  }
  stop("faFile must be FaFile, BSgenome, valid filePath, or ORFik experiment")
}
