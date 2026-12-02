#' Technical unit of each library of an experiment
#'
#' Several sequencing runs (e.g. SRA Runs) of ONE sequencing library are technical
#' replicates: their counts are multinomial splits of the same molecules. They must be
#' summed before differential expression, else they are counted as biological replicates
#' and the variance is underestimated (false positives).
#' The default unit is the column "Experiment" (SRA Experiment, SRX: one library) when the
#' experiment has it, else NULL (no collapsing).
#' @param df an \code{\link{experiment}}
#' @return character vector (one unit per library) or NULL
#' @family DifferentialExpression
#' @export
#' @examples
#' df <- ORFik.template.experiment()
#' DE_technical_unit(df) # NULL: the template has no Experiment column
DE_technical_unit <- function(df) {
  if ("Experiment" %in% colnames(df)) as.character(df$Experiment) else NULL
}

#' Sum technical runs of one library before differential expression
#'
#' Libraries (rows of the experiment, columns of the count table) with the same
#' \code{unit} are summed into one library. The experiment and the colData keep the
#' first row of every unit. Units that disagree in a design column are reported with
#' a message (the first value is kept). Libraries with unit NA or "" are left alone.
#' @param df an \code{\link{experiment}}, rows in the order of the count table columns
#' @param counts a SummarizedExperiment with one column per row of df (as from
#'  \code{countTable(df, type = "summarized")})
#' @param unit character, one value per library, or the name of a column of df,
#'  default \code{DE_technical_unit(df)}. NULL: return the input unchanged.
#' @return list(df = experiment, counts = SummarizedExperiment)
#' @family DifferentialExpression
#' @export
#' @examples
#' df <- ORFik.template.experiment()
#' df.rna <- df[df$libtype == "RNA",]
#' counts <- countTable(df.rna, "mrna", type = "summarized")
#' # Pretend the two replicates of each condition are two runs of one library:
#' unit <- paste(df.rna$condition, df.rna$stage)
#' x <- DE_collapse_technical(df.rna, counts, unit)
#' ncol(x$counts) # 4 libraries -> 2
DE_collapse_technical <- function(df, counts, unit = DE_technical_unit(df)) {
  if (is.null(unit)) return(list(df = df, counts = counts))
  if (length(unit) == 1 && unit %in% colnames(df)) unit <- as.character(df[[unit]])
  if (length(unit) != nrow(df)) stop("unit must have one value per library (row of df)")
  if (ncol(counts) != nrow(df)) stop("counts must have one column per library (row of df)")
  unit <- as.character(unit)
  lone <- is.na(unit) | unit == ""
  unit[lone] <- paste0("..lone", which(lone))
  if (!anyDuplicated(unit)) return(list(df = df, counts = counts))
  first <- !duplicated(unit)
  key <- factor(unit, levels = unique(unit))
  mat <- assay(counts)
  summed <- t(rowsum(t(mat), key, reorder = FALSE))
  colnames(summed) <- colnames(mat)[first]
  design_cols <- intersect(c("libtype", "stage", "rep", "condition", "fraction"), colnames(df))
  differ <- vapply(design_cols, function(j) {
    v <- as.character(df[[j]]); any(tapply(v, key, function(x) length(unique(x)) > 1))
  }, logical(1))
  if (any(differ)) message("DE_collapse_technical: runs of one unit differ in ",
                           paste(design_cols[differ], collapse = ", "), "; the first value is kept")
  message("DE_collapse_technical: ", nrow(df), " runs summed into ", sum(first), " libraries")
  se <- counts[, first]
  assay(se, withDimnames = FALSE) <- summed
  list(df = df[first, ], counts = se)
}
