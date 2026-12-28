#' Shift footprints by selected offsets
#'
#' Function shifts footprints (GRanges) using specified offsets for every of
#' the specified lengths. Reads that do not conform to the specified lengths
#' are filtered out and rejected. Reads are resized to single base in 5' end
#' fashion, treated as p site.
#' This function takes account for junctions and soft clips in cigars of the
#' reads. Length of the footprint is saved in size' parameter of GRanges output.
#' Footprints are also sorted according to their genomic position,
#' ready to be saved as a ofst, covRle, bed or wig file.
#'
#' The two columns in the shift data.frame/data.table argument are:\cr
#' - fraction Numeric vector of lengths of footprints you select
#' for shifting.\cr
#' - offsets_start Numeric vector of shifts for corresponding
#' selected_lengths. eg. c(-10, -10) with selected_lengths of c(31, 32) means
#' length of 31 will be shifted left by 10. Footprints of length 32 will be
#' shifted right by 10.
#'
#' NOTE: It will remove softclips from valid width, the CIGAR 3S30M is qwidth
#' 33, but will remove 3S so final read width is 30 in ORFik.
#' @inheritParams detectRibosomeShifts
#' @param shifts a data.frame / data.table with minimum 2 columns,
#' fraction (selected read lengths) and offsets_start (relative position in nt).
#' Output from \code{\link{detectRibosomeShifts}}.\cr
#' Run \code{ORFik::shifts_load(df)[[1]]} for an example of input.
#' @param sort logical, default TRUE. If False will keep original order of
#' reads, and not sort output reads in increasing genomic location per
#' chromosome and strand.
#' @return A \code{\link[GenomicRanges:GRanges-class]{GRanges}} object of shifted footprints, sorted and
#' resized to 1bp of p-site,
#' with metacolumn "size" indicating footprint size before shifting and
#' resizing, sorted in increasing order.
#' @family pshifting
#' @references https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-018-4912-6
#' @export
#' @examples
#' ## Basic run
#' # Transcriptome annotation ->
#' gtf_file <- system.file("extdata/references/danio_rerio", "annotations.gtf", package = "ORFik")
#' # Ribo seq data ->
#' riboSeq_file <- system.file("extdata/Danio_rerio_sample", "ribo-seq.bam", package = "ORFik")
#' \dontrun{
#' footprints <- readBam(riboSeq_file)
#'
#' # detect the shifts automagically
#' shifts <- detectRibosomeShifts(footprints, gtf_file)
#' # shift the RiboSeq footprints
#' shiftedReads <- shiftFootprints(footprints, shifts)
#' }
shiftFootprints <- function(footprints, shifts, sort = TRUE) {
  if (!is(shifts, "data.frame")) stop("shifts must be data.frame/data.table")
  if (nrow(shifts) == 0) stop("No shifts found in data.frame")
  if (is.null(shifts$fraction) | is.null(shifts$offsets_start))
    stop("Either fraction (read lengths) or offsets_start (shifts by nt) column in shifts is not set!")
  if (any(shifts$offsets_start > 0))
    stop("Offset must be negative (-12, not 12, etc)!")

  selected_lengths <- shifts$fraction
  selected_shifts <- shifts$offsets_start

  if (is(footprints, "character")) footprints <- fimport(footprints)
  lengthsAll <- readWidths(footprints, along.reference = TRUE)
  validLengths <- lengthsAll %in% selected_lengths
  lengthsAll <- lengthsAll[validLengths]
  footprints <- footprints[validLengths]
  shiftsAll <- -selected_shifts[match(lengthsAll,
                          selected_lengths)] + 1

  shifted <- shift_psites(footprints, shiftsAll)
  shifted$size <- lengthsAll

  shifted <- sortSeqlevels(shifted)
  if (sort) {
    message("Sorting shifted footprints...")
    shifted <- sort(shifted)
  }
  return(shifted)
}

#' Detect ribosome shifts
#'
#' Utilizes periodicity measurement (Fourier transform), and change point
#' analysis to detect ribosomal footprint shifts for each of the ribosomal
#' read lengths. Returns subset of read lengths and their shifts for which
#' top covered transcripts follow periodicity measure. Each shift value
#' assumes 5' anchoring of the reads, so that output offsets values will
#' shift 5' anchored footprints to be on the p-site of the ribosome. The
#' E-site will be shift + 3 and A site will be shift - 3. So update to these,
#' if you rather want those.
#'
#' Check out vignette for the examples of plotting RiboSeq metaplots over start
#' and stop codons, so that you can verify visually whether this function
#' detects correct shifts.
#'
#' For how the Fourier transform works, see: \code{\link{isPeriodic}}\cr
#' For how the changepoint analysis works, see: \code{\link{changePointAnalysis}}\cr
#'
#' NOTE: It will remove softclips from valid width, the CIGAR 3S30M is qwidth
#' 33, but will remove 3S so final read width is 30 in ORFik. This is standard
#' for ribo-seq.
#'
#' @param footprints \code{\link[GenomicAlignments:GAlignments-class]{GAlignments}} object of RiboSeq reads -
#' footprints, can also be path to the .bam /.ofst file. If GAlignment object
#' has a meta column called "score", this will be used as replicate numbering
#' for that read. So be careful if you have custom files with score columns,
#' with another meaning.
#' @inheritParams loadTxdb
#' @param start (logical) Whether to include predictions based on the start
#' codons. Default TRUE.
#' @param stop (logical) Whether to include predictions based on the stop
#' codons. Default FASLE. Only use if there exists 3' UTRs for the annotation.
#' If peridicity around stop codon is stronger than at the start codon, use
#' stop instead of start region for p-shifting.
#' @param top_tx (integer), default 10. Specify which \% of the top TIS coverage
#' transcripts to use for estimation of the shifts. By default we take top 10%
#' top covered transcripts as they represent less noisy data-set. This is only
#' applicable when there are more than 1000 transcripts.
#' @inheritParams filterTranscripts
#' @param txNames a character vector of subset of CDS to use. Default:
#' txNames = filterTranscripts(txdb, minFiveUTR, minCDS, minThreeUTR)\cr
#' Example:
#' c("ENST1000005"), will use only that transcript (You should use at least 100!).
#' Remember that top_tx argument, will by default specify to use top 10 \%
#' of those CDSs. Set that to 100, to use all these specified transcripts.
#' @param firstN (integer) Represents how many bases of the transcripts
#' downstream of start codons to use for initial estimation of the
#' periodicity.
#' @param tx a GRangesList, if you do not have 5' UTRs in annotation, send
#' your own version. Example: extendLeaders(tx, 30)
#' Where 30 bases will be new "leaders". Since each original transcript was
#' either only CDS or non-coding (filtered out).
#' @param min_reads default (1000), how many reads must a read-length have in total
#' to be considered for periodicity.
#' @param min_reads_TIS default (50), how many reads must a read-length have in the
#' TIS region to be considered for periodicity.
#' @param accepted.lengths accepted read lengths, default 26:34, usually ribo-seq
#' is strongest between 27:32.
#' @inheritParams footprints.analysis
#' @param must.be.periodic logical TRUE, if FALSE will not filter on
#' periodic read lengths. (The Fourier transform filter will be skipped).
#' This is useful if you are not going to do periodicity analysis, that is:
#' for you more coverage depth (more read lengths)
#' is more important than only keeping the high quality periodic read lengths.
#' @inheritParams isPeriodic
#' @param check.shifts logical, default TRUE. Check every detected offset per read length
#' against the CDS frame of the 5' ends, the start codon (TIS) and stop codon (TTS) 5' end
#' peaks, and correct mis-shifted lengths (see \code{\link{shift_check}}): only lengths that are
#' flagged (implausible offset, wrong frame, TIS and TTS peaks agreeing on another offset,
#' or no supporting evidence) change; all other lengths keep the detected offset.
#' The decisions are attached as attribute "shift_check". Set FALSE for the
#' unchecked detection (as ORFik <= 1.29.18).
#' @param plausible.offsets integer(2), default \code{shift_plausible_offsets()}, the range of
#' offsets accepted by the check (see \code{\link{shift_plausible_offsets}}).
#' @param cds.frame logical, default TRUE. Take the frame class of each read length (which 5' ends
#' become frame 0) from the 5' ends in the CDS bodies (CDS positions 18 .. width - 30) and search the
#' start codon change point only in that class. FALSE: frame class from the 40 nt start codon window
#' (ORFik <= 1.29.22; that window is mostly 5' UTR and initiation peak and often disagrees with the CDS).
#' Lengths with too few CDS reads (< 200) or no dominant class use the start codon window.
#' @param frame.only logical, default FALSE. Passed to the check (see \code{\link{shift_check}}):
#' TRUE corrects only the frame (no codon choice from 5' end start / stop codon peaks), use it for
#' prokaryotes (\code{\link{shift_is_prokaryote}}).
#' @param refine.reference logical, default FALSE. After detection (and the check), refine every
#' read length against the 3 most abundant lengths by cross-correlating their P-sites in the CDS
#' bodies (\code{\link{shift_refine_by_reference}}): finds offsets outside the footprint geometry
#' range, e.g. 3'-anchored 20-22 nt fragments whose P-site is 3-5 nt from the 5' end. The decisions
#' are attached as attribute "shift_refine".
#' @param method \code{"legacy"} (default) or \code{"register"}. The latter requires
#' score-weighted CDS-body periodicity and agreeing single-nucleotide start and stop
#' peaks across multiple loci. It always uses both anchors and is intended for
#' libraries with a start-codon initiation peak and a last-sense-codon P-site peak
#' at termination. See Details.
#' @details Register detection respects the transcript selection, \code{tx},
#' \code{accepted.lengths} and \code{min_reads}. It uses all selected loci with
#' an in-frame CDS and at least 20 bases upstream of the start in the supplied
#' transcripts. The legacy peak, FFT, plotting and shift-check arguments do
#' not tune this method. Candidate offsets are -18 through -6, require at least
#' six remaining read bases, and match the dominant 5' phase between CDS
#' positions 18 (inclusive) and CDS width minus 30 (exclusive), zero-based.
#' A candidate at offset \eqn{o} predicts a TIS peak at \eqn{o} and uses the
#' stronger TTS peak at \eqn{o - 3} or \eqn{o - 2}, relative to the first base
#' of each codon. The downstream TTS position can support the same CDS phase.
#'
#' Register confidence is the minimum ratio to the reference thresholds and
#' must reach 0.65. Each length must also meet \code{min_reads} independently.
#' The CDS-body reference values are 200 reads, a dominant frame share of 0.55,
#' a 1.5-fold frame margin, and three supporting loci representing at least
#' half the loci with body reads. Each anchor is compared with five reads,
#' three loci, at most half the peak from one locus, 2.5 times the mean of its
#' two neighbors on either side, and 1.25 times the same-phase runner-up. The TIS
#' peak is also compared with 1.25 times the median at same-phase TIS positions
#' +15 to +30. Peak ratios use a denominator floor of one read. Both anchors
#' must have unique same-phase winners, identify the same offset and beat the
#' other phases. Evidence is scored per read length. No offset is returned for
#' undecidable lengths.
#' @return a data.table with lengths of footprints and their predicted
#' corresponding offsets. For \code{method = "register"}, the
#' \code{"shift_register"} attribute contains diagnostics for every observed
#' accepted read length, including confidence, anchor offsets and a reason
#' for each undecidable call.
#' @family pshifting
#' @references https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-018-4912-6
#' @importFrom IRanges quantile
#' @export
#' @examples
#' ## Basic run
#' # Transcriptome annotation ->
#' gtf_file <- system.file("extdata/references/danio_rerio", "annotations.gtf", package = "ORFik")
#' # Ribo seq data ->
#' riboSeq_file <- system.file("extdata/Danio_rerio_sample", "ribo-seq.bam", package = "ORFik")
#' \dontrun{
#' footprints <- readBam(riboSeq_file)
#' ## Using CDS start site as reference point:
#' detectRibosomeShifts(footprints, gtf_file)
#' ## Using CDS start site and stop site as 2 reference points:
#' #detectRibosomeShifts(footprints, gtf_file, stop = TRUE)
#' ## Debug and detailed information for accepted reads lengths and p-site:
#' detectRibosomeShifts(footprints, gtf_file, heatmap = TRUE, verbose = TRUE)
#' ## Debug why read length 31 was not accepted or wrong p-site:
#' #detectRibosomeShifts(footprints, gtf_file, must.be.periodic = FALSE,
#' #              accepted.lengths = 31, heatmap = TRUE, verbose = TRUE)
#'
#' ## Subset bam file
#' param = ScanBamParam(flag = scanBamFlag(
#'                        isDuplicate = FALSE,
#'                        isSecondaryAlignment = FALSE))
#' footprints <- readBam(riboSeq_file, param = param)
#' detectRibosomeShifts(footprints, gtf_file, stop = TRUE)
#'
#' ## Without 5' Annotation
#' library(GenomicFeatures)
#'
#' txdb <- loadTxdb(gtf_file)
#' tx <- exonsBy(txdb, by = "tx", use.names = TRUE)
#' tx <- extendLeaders(tx, 30)
#' ## Now run function, without 5' and 3' UTRs
#' detectRibosomeShifts(footprints, txdb, start = TRUE, minFiveUTR = NULL,
#'                      minCDS = 150L, minThreeUTR = NULL, firstN = 150L,
#'                      tx = tx)
#'
#' }
#'
detectRibosomeShifts <- function(footprints, txdb, start = TRUE, stop = FALSE,
  top_tx = 10L, minFiveUTR = 30L, minCDS = 150L,
  minThreeUTR = if (stop) {30} else NULL,
  txNames = filterTranscripts(txdb, minFiveUTR, minCDS, minThreeUTR),
  firstN = 150L, tx = NULL, min_reads = 1000, min_reads_TIS = 50, accepted.lengths = 26:34,
  heatmap = FALSE, must.be.periodic = TRUE, strict.fft = TRUE, verbose = FALSE,
  check.shifts = TRUE, plausible.offsets = shift_plausible_offsets(),
  cds.frame = TRUE, frame.only = FALSE, refine.reference = FALSE,
  method = c("legacy", "register")) {

  method <- match.arg(method)
  txdb <- loadTxdb(txdb)
  if (method == "register") {
    if (missing(txNames)) {
      txNames <- filterTranscripts(txdb, minFiveUTR, minCDS, minThreeUTR, stopOnEmpty = FALSE)
    }
    return(detect_shift_register(footprints, txdb, txNames, tx, min_reads, accepted.lengths, verbose))
  }
  cds <- loadRegion(txdb, part = "cds", names.keep = txNames)
  footprints <- fimport(footprints, cds)

  # reduce data-set to only matching seqlevels
  seqMatch <- validSeqlevels(cds, footprints)
  cds <- keepSeqlevels(cds, seqMatch, pruning.mode = "coarse")
  footprints <- keepSeqlevels(footprints, seqMatch, pruning.mode = "coarse")
  if (length(cds) == 0 | length(footprints) == 0) {
    stop("txdb and footprints did not have any matched seqnames")
  }
  txNames <- txNames[txNames %in% names(cds)]
  if (is.null(tx)) tx <- loadRegion(txdb, part = "tx")
  tx <- tx[txNames]

  # find periodic read lengths
  footprints <- convertToOneBasedRanges(footprints, addSizeColumn = TRUE,
                                        addScoreColumn = TRUE,
                                        along.reference = TRUE)
  # Filter if < 1000 counts read size or not in accepted.lengths
  lengths <- data.table(score = footprints$score, size = footprints$size)
  tab <- lengths[, .(counts = sum(score)), by = size]
  tab <- tab[(counts >= min_reads) & (size %in% accepted.lengths),]
  if (nrow(tab) == 0) stop("No valid read lengths found with",
                            " accepted.lengths and counts > min_reads")
  cds <- cds[countOverlapsW(cds, footprints, "score") > 0]
  if (verbose) {
    message("-------------------")
    message("Number of CDSs used for p-site detection: ", length(cds))
    message("-------------------")
    message("Distribution of read lengths with reads count > min_reads:")
    print(tab)
    message("-------------------")
  }
  top_tx <- percentage_to_ratio(top_tx, cds)
  if (must.be.periodic) {
    windows <- startRegion(cds, tx, TRUE, upstream = 0, downstream = firstN - 1)
    periodicity <- if (all(widthPerGroup(windows, FALSE) == firstN)) {
      # same table as windowPerReadLength() below, one mapping pass instead of one coverage pass per length
      shift_window_tn(windows, footprints, tab$size, firstN)
    } else windowPerReadLength(cds, tx, footprints,
                               pShifted = FALSE, upstream = 0,
                               downstream = firstN - 1,
                               zeroPosition = 0, scoring = "transcriptNormalized",
                               acceptedLengths = tab$size,
                               drop.zero.dt = TRUE, append.zeroes = TRUE)
    periodicity <- periodicity[, .(score = isPeriodic(score, unique(fraction), verbose, strict.fft)),
                               by = fraction]
    validLengths <- periodicity[score == TRUE,]$fraction
  } else validLengths <- accepted.lengths
  if (length(validLengths) == 0)
    stop(paste("Library contained no periodic or accepted read-lengths,",
         "check your library. Are you using the correct genome?",
         "Is this Ribo-seq?"))
  if (verbose) {
    message("Periodic read lengths:")
    print(validLengths)
  }

  # find shifts
  offset <- data.table() # filled by the start and / or stop codon analysis
  if (start) {
    rw <- windowPerReadLength(cds, tx, footprints, pShifted,
                              upstream = 30, downstream = 29,
                              acceptedLengths = validLengths,
                              scoring = NULL)
    rw[, sum.count := sum(count), by = genes]
    rw <- rw[sum.count >= quantile(sum.count, top_tx), ]
    rw <- coverageScorings(rw, scoring = "sum")
    rw[, frac.score := sum(score), by = fraction]
    tis_dt <- rw

    if (verbose) {
      message("-------------------")
      message("Coverage of TIS region per read length before filtering")
      print(rw[, .(TIS_region_counts = unique(frac.score)), by = fraction])
      message("-------------------")
      message("Change point analysis (start): ups (upstream window score), downs (downstream window score)")
    }
    rw <- rw[frac.score > min_reads_TIS, ]
    if (nrow(rw) == 0) {
        stop(paste("Library contained no periodic or accepted read-lengths,",
                   "reason: Not enough reads in TIS region.",
                   "check your library. Are you using the correct genome?",
                   "Is this Ribo-seq?"))
    }
    footprints.analysis(rw, heatmap)
    # Frame class per length from the 5' ends in the CDS bodies (also the check's frame evidence)
    frames <- if (cds.frame || check.shifts) shift_cds_frames(footprints, cds, unique(rw$fraction)) else NULL
    frame_class <- if (cds.frame) shift_frame_class(frames, unique(rw$fraction)) else NULL
    if (verbose && cds.frame) {
      message("CDS body frame class per read length (NA: start codon window used):")
      print(frame_class)
    }
    offset <- rw[, .(offsets_start = changePointAnalysis(score, info = unique(fraction),
                                                         verbose = verbose,
                                                         frame = if (is.null(frame_class)) NULL else
                                                           frame_class[as.character(unique(fraction))])),
                 by = fraction]
    validLengths <- offset$fraction
  }
  if (stop & !is.null(minThreeUTR)) {
    threeUTRs <- loadRegion(txdb, "trailers", names.keep = txNames)
    rw <- windowPerReadLength(threeUTRs, tx, footprints, FALSE,
                              upstream = 30, downstream = 29,
                              acceptedLengths = validLengths,
                              scoring = "sum")
    footprints.analysis(rw, heatmap, region = "start of 3' UTR")
    if (nrow(offset) == 0) {
      offset <- rw[, .(offsets_stop = changePointAnalysis(score, "stop",
                                                          info = unique(fraction),
                                                          verbose = verbose)),
                   by = fraction]
    } else {
      # match by read length: a length can lack 3' UTR coverage (NA), and the order of the two tables can differ
      stops <- rw[, .(offsets_stop = changePointAnalysis(score, "stop", info = unique(fraction),
                                                         verbose = verbose)), by = fraction]
      offset[, offsets_stop := stops$offsets_stop[match(fraction, stops$fraction)]]
    }
  }
  if (nrow(offset) == 0) message("No offsets found, run with verbose = TRUE, to see why.")
  if (check.shifts && start && nrow(offset) > 0) {
    offset <- shift_check_library(offset, tis_dt, tab, footprints, cds, tx,
                                  plausible.offsets, verbose, frames = frames, frame.only = frame.only)
  }
  if (refine.reference && start && nrow(offset) > 1) {
    chk <- attr(offset, "shift_check")
    ref <- shift_refine_by_reference(footprints, offset, cds)
    changed <- ref$log[decision == "changed"]
    if (nrow(changed) > 0)
      message("P-shift reference refinement changed read lengths: ",
              paste0(changed$fraction, ": ", changed$current, " -> ", changed$best, collapse = ", "))
    if (verbose) {
      message("P-shift reference refinement (per read length):")
      print(ref$log)
    }
    offset <- as.data.table(ref$shifts)
    if (!is.null(chk)) setattr(offset, "shift_check", chk)
    setattr(offset, "shift_refine", ref$log)
  }
  return(offset)
}

#' Shift footprints of each file in experiment
#'
#' A function that combines the steps of periodic read length detection,
#' p-site shift detection and p-shifting into 1 function.
#' For more details, see: \code{\link{detectRibosomeShifts}}\cr
#' Saves files to a specified location as .ofst and .wig,
#' The .ofst file will include a 'score' column with read count at that
#' position per read width (read width column is called 'size')  \cr
#' The .wig files, will be saved in pairs of +/- strand, and score column
#' will be replicates of reads starting at that position,
#' score = 5 means 5 reads.\cr
#' Remember that different species might have different default Ribosome
#' read lengths, for human, mouse etc, normally around 27:30.
#' @inheritParams detectRibosomeShifts
#' @param df an ORFik \code{\link{experiment}}
#' @param out.dir output directory for files,
#' default: pasteDir(libFolder(df), "/pshifted/"),
#' making a /pshifted folder inside default bam file location
#' @param output_format default c("ofst", "wig"), use export.ofst or
#' wiggle format (wig) using \code{\link{export.wiggle}} ? Default is both.\cr
#' Options are: c("ofst", "bigWig", "wig", "bed", "bedo")
#' For future coverage per nucleotide, we advice to do here ofst and bigWig
#' for other genome browsers,
#' then call \code{\link{convert_to_covRleList}} to get much faster R objects.\cr
#' The wig format version can be used in IGV, the score column is counts of that
#' read with that read length, the cigar reference width is lost,
#' ofst is much faster to save and load in R, and retain cigar reference width,
#' but can not be used in IGV. \cr Also for larger tracks, you can use "bigWig".
#' @param BPPARAM how many cores/threads to use? default: bpparam()
#' @param log logical, default (TRUE), output a log file with parameters used and
#' a .rds file with all shifts per library
#' (can be loaded with \code{\link{shifts_load}})
#' @param shift.list default NULL, or a list containing named data.frames / data.tables
#' with minimum 2 columns, fraction (selected read lengths) and
#' offsets_start (relative position in nt). 1 named data.frame / data.table per library.
#' Output from \code{\link{detectRibosomeShifts}}.\cr
#' Run \code{ORFik::shifts_load(df)} for an example of input. The names of the list must
#' be the file.paths of the Ribo-seq libraries. Use this to edit the shifts, if
#' you suspect some of them are wrong in an experiment.\cr Can be a subset of libraries,
#' i.e. all other libraries will use auto-detect.
#' @param plausible.offsets integer(2), default
#' \code{shift_plausible_offsets(organism(df))} (wider for bacteria / archaea).
#' @param mito logical, default \code{check.shifts}. Libraries whose fraction
#' (first "_" token) marks mitoribosome profiling ("mito", "mitochondrial", ...) get offsets from
#' the frame of 5' ends on mitochondrial CDSs (11..13 nt) instead of the nuclear start codon profile.
#' With check.shifts or mito, detection and shifting run as two passes: lengths of a library
#' without own evidence fall back to the sibling (study) consensus for that length, and all
#' decisions are written to out.dir/shift_check.csv.
#' @param refine.reference logical, default FALSE, see \code{\link{detectRibosomeShifts}}.
#' Only used for libraries whose offsets are detected (not in shift.list).
#' @param frame.only logical, default \code{shift_is_prokaryote(organism(df))}. Frame-only correction
#' in the check (no codon choice from 5' end start codon peaks, which do not identify the codon in
#' MNase prokaryote libraries), see \code{\link{shift_check}}.
#' @details With \code{method = "register"}, auto-detection is independent per
#' library and uses the cytosolic register criteria, without the mitochondrial
#' or sibling-consensus fallbacks. Explicit \code{shift.list} entries still
#' take precedence. Libraries with no accepted offsets are skipped. With
#' \code{log = TRUE}, the register diagnostics are saved as \code{"shift_register"}
#' attributes in \code{shifting_table.rds}, including for skipped libraries.
#' @return NULL (Objects are saved to out.dir/pshited/"name_pshifted.ofst",
#' wig, bedo or .bedo)
#' @importFrom rtracklayer export.bed
#' @importFrom utils packageVersion
#' @family pshifting
#' @references https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-018-4912-6
#' @export
#' @examples
#' df <- ORFik.template.experiment.zf()
#' df <- df[1,] #lets only p-shift first RFP sample
#' ## Output files as both .ofst and .wig(can be viewed in IGV/UCSC)
#' shiftFootprintsByExperiment(df)
#' # If you only need in R, do: (then you get no .wig files)
#' #shiftFootprintsByExperiment(df, output_format = "ofst")
#' ## With debug info:
#' #shiftFootprintsByExperiment(df, verbose = TRUE)
#' ## Re-shift, if you think some are wrong
#' ## Here as an example we update library 1, third read length to shift 12
#' shift.list <- shifts_load(df)
#' shift.list[[1]]$offsets_start[3] <- -12
#' #shiftFootprintsByExperiment(df, shift.list = shift.list)
#' ## For additional speedup in R for nucleotide coverage (coveragePerTiling etc)
#'
shiftFootprintsByExperiment <- function(df,
                                        out.dir = pasteDir(libFolder(df), "/pshifted/"),
                                        start = TRUE, stop = FALSE,
                                        top_tx = 10L, minFiveUTR = 30L,
                                        minCDS = 150L,
                                        minThreeUTR = if (stop) {30} else NULL,
                                        firstN = 150L,
                                        min_reads = 1000, min_reads_TIS = 50,
                                        accepted.lengths = 26:34,
                                        output_format = c("ofst", "wig"),
                                        BPPARAM = bpparam(), tx = NULL,
                                        shift.list = NULL,
                                        log = TRUE, heatmap = FALSE,
                                        must.be.periodic = TRUE, strict.fft = TRUE,
                                        verbose = FALSE, check.shifts = TRUE,
                                        plausible.offsets = shift_plausible_offsets(organism(df)),
                                        mito = check.shifts,
                                        frame.only = shift_is_prokaryote(organism(df)),
                                        refine.reference = FALSE,
                                        method = c("legacy", "register")) {
  method <- match.arg(method)
  path <- dir_trailing_slash(out.dir) # file names are paste0(path, <lib>), so "/" must end it
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  if (!dir.exists(path)) stop(paste("out.dir", out.dir, "does not exist!"))
  if (!any(c("bed", "bedo", "wig", "ofst", "bigWig") %in% output_format))
    stop("output_format allowed: ofst, covRleList, wig, bigWig, bed, bedo")
  rfpFiles <- filepath(df, "ofst") # If ofst file not present, uses bam file

  message(paste("Shifting reads in experiment:", name(df)))
  for (out.form in output_format)
    message(paste("Saving", out.form, "files to:", out.dir))

  if (!is.null(shift.list) && !all(names(shift.list) %in% rfpFiles))
    stop("shift.list contains files that are not in the experiment!")
  # Annotation is needed whenever at least one file has no predefined shifts (auto-detection);
  # a partial shift.list previously set it to NULL for all files, so the remaining files failed.
  if (!is.null(shift.list) && all(rfpFiles %in% names(shift.list))) {
    # Variable fillers
    txdb <- tx <- txNames <- NULL
  } else {
    txdb <- loadTxdb(df)
    if (method == "legacy" || is.null(tx)) tx <- loadRegion(txdb, part = "mrna")
    txNames <- filterTranscripts(txdb, minFiveUTR, minCDS, minThreeUTR,
                                 stopOnEmpty = method == "legacy")
  }


  if (method == "legacy" && (check.shifts || mito)) {
    shifts <- shift_experiment_checked(df, rfpFiles, path, start, stop, top_tx, minFiveUTR, minCDS,
                                       minThreeUTR, firstN, min_reads, min_reads_TIS, accepted.lengths,
                                       output_format, heatmap, tx, shift.list, must.be.periodic, txNames,
                                       strict.fft, verbose, check.shifts, plausible.offsets, mito,
                                       log, BPPARAM, frame.only = frame.only,
                                       refine.reference = refine.reference)
  } else {
    shifts <- bplapply(rfpFiles,
             FUN = function(file, path, df, start, stop,
                            top_tx, minFiveUTR, minCDS, minThreeUTR,
                            firstN, min_reads, min_reads_TIS,
                            accepted.lengths, output_format,
                            heatmap, tx, shift.list,
                            must.be.periodic, txNames, strict.fft,
                            verbose = verbose, refine.reference = FALSE,
                            method = "legacy"
                            ) {
      message(file)
      rfp <- fimport(file)
      shifts <- shift.list[file][[1]]
      no_predefined_shifts <- is.null(shifts)
      if (no_predefined_shifts) { # Without Pre defined shifts
        shifts <- detectRibosomeShifts(rfp, txdb = loadTxdb(df), start = start,
                                       stop = stop, top_tx = top_tx,
                                       minFiveUTR = minFiveUTR,
                                       minCDS = minCDS, minThreeUTR = minThreeUTR,
                                       txNames = txNames, firstN = firstN,
                                       min_reads = min_reads, min_reads_TIS = min_reads_TIS,
                                       accepted.lengths = accepted.lengths,
                                       heatmap = heatmap, tx = tx,
                                       must.be.periodic = must.be.periodic,
                                       strict.fft = strict.fft, verbose = verbose,
                                       check.shifts = FALSE, refine.reference = refine.reference,
                                       method = method)
      }

      if (method == "register" && nrow(shifts) == 0L) {
        message("No register offsets accepted for ", basename(file), "; skipping export.")
        return(shifts)
      }
      shifted <- shiftFootprints(rfp, shifts)
      name <- paste0(path, remove.file_ext(file, basename = TRUE))
      pshifts_export(shifted, name, df, output_format)
      return(shifts)
    }, path = path, df = df, start = start, stop = stop,
       top_tx = top_tx, minFiveUTR = minFiveUTR,
       minCDS = minCDS, minThreeUTR = minThreeUTR,
       firstN = firstN, min_reads = min_reads, min_reads_TIS = min_reads_TIS,
       accepted.lengths = accepted.lengths, output_format = output_format,
       heatmap = heatmap, must.be.periodic = must.be.periodic,
       strict.fft = strict.fft, verbose = verbose, tx = tx,
       shift.list = shift.list, txNames = txNames, refine.reference = refine.reference,
       method = method, BPPARAM = BPPARAM)
  }
  if (log) {
    fileConn<-file(paste0(path, "pshifting_arguments.txt"), "w")
    cat(paste("From ORFik version:", packageVersion("ORFik"), "\n"),
        file = fileConn)
    cat("All arguments not specificed below are default:\n", file = fileConn)
    cat(paste(as.character(sys.call()), "\n"), file = fileConn)
    close(fileConn)
    # Save shifts
    names(shifts) <- rfpFiles
    shifts_save(shifts, path)
  }
  if (verbose) {
    message("Shifting done, detected shifts per file:")
    print(shifts)
  }

  return(invisible(NULL))
}

#' Make template for shift table of experiment
#'
#' Must have ofst files already created!
#' @inheritParams shiftFootprintsByExperiment
#' @return a list with names of elements as file path to the ofst,
#' the data.table elements 2 columns fraction: read length and offset_start,
#' the shifts in negative coordinates.
#' @export
#' @examples
#' df <- ORFik:::ORFik.template.experiment()
#' template_shift_table(df)
template_shift_table <- function(df, accepted.lengths = 26:34) {
  filepaths <- filepath(df, "ofst")
  l <- lapply(filepaths, function(f) data.table(fraction = accepted.lengths, offsets_start = -12))
  names(l) <- filepaths
  return(l)
}

#' Plot shifted heatmaps per library
#'
#' Around CDS TISs, plot coverage.
#' A good validation for you p-shifting, to see shifts are corresponding
#' and close to the CDS TIS.
#' @inheritParams shiftFootprintsByExperiment
#' @inheritParams windowPerReadLength
#' @param output name to save file, full path. (Default NULL) No saving.
#' Sett to "auto" to save to QC_STATS folder of experiment named:
#' "pshifts_barplots.png" or "pshifts_heatmaps.png" depending on type argument.
#' Folder must exist!
#' @param scoring which scoring scheme to use for heatmap, default
#' "transcriptNormalized". Some alternatives: "sum", "zscore".
#' @param type character, default "bar". Plot as faceted bars,
#' gives more detailed information of read lengths,
#' but harder to see patterns over multiple read lengths.
#' Alternative: "heatmap", better overview of patterns over
#' multiple read lengths.
#' @param title Title for top of plot, default "Ribo-seq".
#' A more informative name could be "Ribo-seq zebrafish Chew et al. 2013"
#' @param addFracPlot logical, default TRUE, add positional sum plot on top
#' per heatmap.
#' @param plot.ext default ".pdf". Alternative ".png". Only added if output is
#' "auto".
#' @param dpi numeric, default: ifelse(nrow(df) < 22, 300, 200)
#' @param height_scaler numeric default: ifelse(type == "heatmap", 85, 95).
#' The total height of plot in unit "mm" is
#' \code{(length(res) -1) * height_scaler}. Increase if many readlengths are used.
#' @importFrom gridExtra grid.arrange
#' @importFrom gridExtra arrangeGrob
#' @return a ggplot2 grob object
#' @family pshifting
#' @export
#' @examples
#' df <- ORFik.template.experiment()
#' df <- df[df$libtype == "RFP",][1,] #lets only p-shift first RFP sample
#' #shiftFootprintsByExperiment(df, output_format = "ofst")
#' #grob <- shiftPlots(df, title = "Ribo-seq Human ORFik et al. 2020")
#' #plot(grob) #Only plot in RStudio for small amount of files!
shiftPlots <- function(df, output = NULL, title = "Ribo-seq",
                       scoring = "transcriptNormalized",
                       pShifted = TRUE,
                       upstream = if (pShifted) 5 else 20,
                       downstream = if (pShifted) 20 else 5,
                       type = "bar", addFracPlot = TRUE,
                       plot.ext = ".pdf",
                       dpi = ifelse(nrow(df) < 22, 300, 200),
                       height_scaler = ifelse(type == "heatmap", 85, 95),
                       BPPARAM = bpparam()) {
  stopifnot(plot.ext %in% c(".png", ".pdf", ".jpg"))
  if (!(type %in% c("bar", "heatmap")))
    stop("The 'type' argument must be bar or heatmap")
  txdb <- loadTxdb(df)
  txNames <- filterTranscripts(txdb, upstream, downstream + 1, 0)
  cds <-  loadRegion(txdb, part = "cds", names.keep = txNames)
  mrna <- loadRegion(txdb, part = "mrna", names.keep = txNames)
  stopifnot(length(cds) > 0)
  style <- seqinfo(df)
  lib_names <- bamVarName(df, skip.experiment = TRUE)
  plots <- lapply(seq(nrow(df)),
                    function(x, cds, mrna, style, paths, upstream,
                             downstream, type, lib_names) {
    miniTitle <- gsub("_", " ", lib_names[x])
    hitMap <- windowPerReadLength(cds, mrna,  fimport(paths[x], style),
                                  upstream = upstream, downstream = downstream)
    hitMap[, frame := position %% 3]

    if (type == "heatmap") {
      p <- coverageHeatMap(hitMap, scoring = scoring, addFracPlot = addFracPlot,
                      title = miniTitle)
    } else {
      p <- pSitePlot(hitMap, scoring = scoring,
                facet = TRUE, frameSum = TRUE, title = miniTitle)
    }
    attr(p, "data") <- hitMap
    p
  }, cds = cds, mrna = mrna, style = style,
     paths = filepath(df, "pshifted"), upstream = upstream,
     downstream = downstream, type = type, lib_names = lib_names)

  data <- rbindlist(lapply(plots, function(p) attr(p, "data")), idcol = TRUE)
  res <- do.call("arrangeGrob", c(plots, ncol=1, top = title))
  if (!is.null(output)) {
    if (output == "auto") {
      rel_path <- ifelse(type == "heatmap", "heatmaps","barplots")
      output <- file.path(QCfolder(df), paste0("pshifts_", rel_path))
    }
    output <- image_path_format_append(output, plot.ext)
    dir.create(dirname(output), showWarnings = FALSE, recursive = TRUE)
    ggsave(output, res,
           width = 225, height = (length(res) -1) * height_scaler,
           units = "mm", dpi = dpi, limitsize = FALSE)
    fst::write_fst(data, paste0(output, ".fst"))
    message("Saved pshift plots to location: ",
            output)
  }
  attr(res, "data") <- data

  return(res)
}
