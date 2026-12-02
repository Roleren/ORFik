DEG_input_validation <- function(df, counts, design, target.contrast, p.value,
                                 input_check_name = "") {
  message("----------------------")
  message("Input check: ", input_check_name)
  if (input_check_name == "") input_check_name <- "df"
  if (!is(df, "experiment"))
    stop(input_check_name, " must be an ORFik experiments!")
  if (!is(design, "character") | length(design) == 0) {
    stop("Design must be character of length > 0, don't use formula as input here")
  }
  if (!is(target.contrast, "character") | (length(target.contrast) != 1)){
    stop("target.contrast must be character of length 1, don't use formula as input here")
  }
  if (!(target.contrast %in% design))
    stop("target.contrast must be a column in the 'design' argument")
  if ("rep" %in% design) stop("Do not use rep in design, use batch.effect argument")
  if (length(unique(unlist(df[, target.contrast]))) == 1)
    stop("target.contrast column needs at least 2 unique values, to be able to compare anything!")
  if (nrow(df) < 4)
    stop("Experiment needs at least 4 rows, with minimum 2 per design group!")
  if (p.value > 1 | p.value <= 0)
    stop("p.value must be in interval (0,1]")
  if (!is(counts, "SummarizedExperiment")) stop("counts must be of type SummarizedExperiment")
  return(invisible(NULL))
}

DEG_design <- function(design, target.contrast, batch.effect) {
  be <- ifelse(batch.effect, "replicate + ", "")
  main.design <- as.formula(paste("~", be, paste(design, collapse = " + ")))
  message("----------------------")
  message("Full exp design: ", main.design)
  message("Target contrast: ", target.contrast)
  message("----------------------")
  return(main.design)
}

DEG_DESeq <- function(counts, main.design, message = "Creating DESeq model:",
                      fitType = c("parametric", "local", "mean", "glmGamPoi")) {
  message(message)
  message("----------------------")
  ddsMat <- DESeqDataSet(se = counts, design = main.design)
  if (nrow(counts) < 30) {
    message("Setting fitType to 'mean', too few genes (n=", nrow(counts), ")")
    fitType <- "mean"
  }
  ddsMat <- DESeq(ddsMat, fitType = fitType)
  message("----------------------")
  return(ddsMat)
}

#' Get DESeq2 model without running results
#'
#' This is the preparation step of DESeq2 analysis using ORFik::DEG.analysis.
#' It is exported so that you can do this step in standalone, usually you
#' want to use DEG.analysis directly.
#' @inheritParams DEG.analysis
#' @return a DESeqDataSet object with results stored as metadata columns.
#' @family DifferentialExpression
#' @export
#' @examples
#' ## Simple example (use ORFik template, then use only RNA-seq)
#' df <- ORFik.template.experiment()
#' df.rna <- df[df$libtype == "RNA",]
#' design(df.rna) # The full experimental design
#' target.contrast <- design(df.rna)[1] # Default target contrast
#' #ddsMat_rna <- DEG_model(df.rna, target.contrast)
DEG_model <- function(df,
                      target.contrast = design[1],
                      design = ORFik::design(df),
                      p.value = 0.05,
                      counts = countTable(df, "mrna", type = "summarized"),
                      batch.effect = TRUE,
                      fitType = c("parametric", "local", "mean", "glmGamPoi")) {
  # Input validation
  DEG_input_validation(df, counts, design, target.contrast, p.value)

  # Design
  main.design <- DEG_design(design, target.contrast, batch.effect)

  # DESeq2 model
  ddsMat_rna <- DEG_DESeq(counts, main.design, fitType = fitType)
}

#' Get DESeq2 model results from DESeqDataSet
#'
#'
#' @param ddsMat_rna a DESeqDataSet object with results stored as metadata columns.
#' @inheritParams DEG.analysis
#' @return a data.table or list
#' @export
#' @examples
#' ## Simple example (use ORFik template, then use only RNA-seq)
#' df <- ORFik.template.experiment()
#' df.rna <- df[df$libtype == "RNA",]
#' design(df.rna) # The full experimental design
#' target.contrast <- design(df.rna)[1] # Default target contrast
#' #ddsMat_rna <- DEG_model(df.rna, target.contrast)
#' #pairs <- combn.pairs(unlist(df[, target.contrast]))
#' #dt <- DEG_model_results(ddsMat_rna, target.contrast, pairs)
DEG_model_results <- function(ddsMat_rna, target.contrast, pairs,
                              p.value = 0.05, lfcShrinkType = DEG_lfcShrink_default(),
                              as.data.table = TRUE) {
  lfcShrinkType <- DEG_lfcShrink_check(lfcShrinkType, ddsMat_rna)
  # Do result analysis: per contrast selected
  res <- lapply(pairs, function(contrast_pair) {
    r <- DEG_model_results_contrast(ddsMat_rna, c(target.contrast, contrast_pair),
                                      lfcShrinkType, verbose = TRUE)
    print(DEG_model_results_regulation_status(r, p.value))
    return(r)
  })
  message("----------------------")
  if (as.data.table) {
    res <- DEG_model_results_as_dt(res, p.value)
  }
  return(res)
}

DEG_model_results_contrast <- function(ddsMat, contrast_vec,
                                       lfcShrinkType = DEG_lfcShrink_default(),
                                       verbose = TRUE,
                                       name = paste("Comparison:", contrast_vec[2], "vs", contrast_vec[3])) {
  stopifnot(length(contrast_vec) == 3 && is.character(contrast_vec))

  if (verbose) {
    message(name)
  }
  # Results
  res <- results(ddsMat, contrast = contrast_vec)
  if (!is.null(lfcShrinkType)) {
    args <- list(ddsMat, contrast = contrast_vec, res = res,
                 type = lfcShrinkType)
    if (lfcShrinkType %in% c("normal", "apeglm") &&
        DEG_lfcShrink_has_useReplaced()) {
      # DESeq2 >= 1.55.1: fit on the outlier-replaced counts (issue 136)
      args$useReplaced <- TRUE
    }
    suppressMessages(res <- do.call(lfcShrink, args))
  }
  attr(res, "name") <- name
  return(res)
}

DTEG_model_results_interaction <- function(ddsMat_te, contrast_vec,
                                           libtype_col = "libtype",
                                           numerator = "RFP",
                                           denominator = "RNA",
                                           verbose = TRUE,
                                           name = paste("Comparison:", contrast_vec[2], "vs", contrast_vec[3])) {
  stopifnot(length(contrast_vec) == 3 && is.character(contrast_vec))

  if (verbose) {
    message(name)
  }

  target <- contrast_vec[1]
  contrast_numerator <- contrast_vec[2]
  contrast_denominator <- contrast_vec[3]
  coldata <- as.data.frame(SummarizedExperiment::colData(ddsMat_te))

  if (!(libtype_col %in% colnames(coldata))) {
    stop("Could not find '", libtype_col, "' in TE model colData")
  }
  if (!(target %in% colnames(coldata))) {
    stop("Could not find '", target, "' in TE model colData")
  }

  get_model_row <- function(libtype, condition) {
    rows <- coldata[[libtype_col]] == libtype & coldata[[target]] == condition
    if (!any(rows)) {
      stop("Could not find samples with ", libtype_col, " = ", libtype,
           " and ", target, " = ", condition)
    }
    colMeans(stats::model.matrix(DESeq2::design(ddsMat_te), coldata[rows, , drop = FALSE]))
  }

  contrast <- (get_model_row(numerator, contrast_numerator) -
                 get_model_row(numerator, contrast_denominator)) -
    (get_model_row(denominator, contrast_numerator) -
       get_model_row(denominator, contrast_denominator))

  if (length(contrast) != length(DESeq2::resultsNames(ddsMat_te))) {
    stop("Could not align TE interaction contrast to DESeq2 result names")
  }
  names(contrast) <- DESeq2::resultsNames(ddsMat_te)

  res <- results(ddsMat_te, contrast = contrast)
  attr(res, "name") <- name
  return(res)
}

DEG_model_results_regulation_status <- function(res, p.value) {
  Regulation <- length(which(res$padj < p.value))
  Regulation <- c(Regulation, nrow(res) - Regulation)
  names(Regulation) <- c("Significant", "No change")
  return(Regulation)
}

DEG_model_results_as_dt <- function(res, p.value) {
  stopifnot(is.list(res) & is.numeric(p.value))
  rbindlist(lapply(res, function(r) {
    data.table(contrast = attr(r, "name"),
               Regulation = fifelse(na_safe(r$padj, "<=", p.value), "Significant", "No change"),
               id = rownames(r),
               meanCounts = r$baseMean,
               LFC = r$log2FoldChange,
               padj = r$padj
    )
  }))
}

#' Simple Fpkm ratio test DEG
#'
#' If you do not have a valid DESEQ2 experimental setup (contrast), you
#' can use this simplified test
#' @inheritParams DEG.analysis
#' @param design_ids character vector of contrast group ids, e.g.
#'  c("WT", "WT", "Mutant", "Mutant")
#' @return a data.table of fpkm ratios
#' @export
#' @examples
#' ## Simple example (use ORFik template, then use only RNA-seq)
#' df <- ORFik.template.experiment()
#' df <- df[df$libtype == "RNA",]
#' #dt <- DEG_model_simple(df)
DEG_model_simple <- function(df,
                             target.contrast = design[1],
                             design = ORFik::design(df),
                             p.value = 0.05,
                             counts = countTable(df, "mrna", type = "summarized"),
                             design_ids = as.character(df[, target.contrast]),
                             batch.effect = FALSE) {
  stopifnot(ncol(counts) == length(design_ids))
  stopifnot(length(unique(design_ids)) >= 2)
  # Design
  main.design <- DEG_design(design[1], target.contrast, batch.effect)

  ids <- rownames(counts)
  counts <- as.data.table(DESeq2::fpkm(DESeq2::DESeqDataSet(counts, ~ 1)))
  # Get LFC matrix
  counts_group <- lapply(unique(design_ids),
                         function(x) rowMeans(counts[,design_ids == x, with = FALSE]))
  setDT(counts_group)
  colnames(counts_group) <- unique(design_ids)
  dt <- data.table(LFC = log2((counts_group[,1][[1]] + 0.0001) / (counts_group[,2][[1]] + 0.0001)),
                   meanCounts = c(rowMeans(counts_group[, c(1,2), with = FALSE])))
  dt[, id := ids]
  dt[, contrast := paste(unique(design_ids)[1:2], collapse = "_vs_")]
  dt[]
  return(dt)
}

DTEG_input_validation <- function(df.rfp, df.rna, RFP_counts, RNA_counts,
                                  design, target.contrast, p.value) {
  message("----------------------")
  message("Input check:")
  DEG_input_validation(df.rfp, RFP_counts, design, target.contrast, p.value,
                       "df.rfp")
  DEG_input_validation(df.rna, RNA_counts, design, target.contrast, p.value,
                       "df.rna")

  if (nrow(RFP_counts) != nrow(RNA_counts))
    stop("Count tables must have equall number of rows!")
  message("----------------------")
  return(invisible(NULL))
}

DTEG_design <- function(design, target.contrast, batch.effect) {
  be <- ifelse(batch.effect, "replicate + ", "")
  te.design <- as.formula(paste0("~ libtype + ", be,
                                 paste(design, collapse = " + "),
                                 "+ libtype:", target.contrast))
  main.design <- as.formula(paste0("~ ", be, paste(design, collapse = " + ")))
  message("----------------------")
  message("Full exper. design: ", main.design)
  message("Interaction design: ", te.design)
  message("Target -- contrast: ", target.contrast)
  message("----------------------")
  return(list(main.design = main.design, te.design = te.design))
}

DTEG_model_results <- function(ddsMat_rna, ddsMat_ribo, ddsMat_te,
                               target.contrast, pairs, p.value = 0.05,
                               complex.categories, lfcShrinkType = DEG_lfcShrink_default()) {
  lfcShrinkType <- DEG_lfcShrink_check(lfcShrinkType, ddsMat_rna, ddsMat_ribo)
  # Do result analysis: per contrast selected
  dt_all_pairs <- data.table()
  for(pair in pairs) {
    contrast_pair <- c(target.contrast, pair[1], pair[2])
    dt <- DTEG_pair_results(ddsMat_te, ddsMat_ribo, ddsMat_rna, contrast_pair, lfcShrinkType, p.value)
    dt <- DTEG_add_regulation_categories(dt, complex.categories)

    dt_all_pairs <- rbindlist(list(dt_all_pairs, dt))
  }

  attr(dt_all_pairs, "p.value") <- p.value
  return(dt_all_pairs)
}

DTEG_pair_results <- function(ddsMat_te, ddsMat_ribo, ddsMat_rna, contrast_vec,
                              lfcShrinkType, p.value, return_type = "data.table") {
  get_libtype <- function(ddsMat, fallback) {
    coldata <- as.data.frame(SummarizedExperiment::colData(ddsMat))
    if (!("libtype" %in% colnames(coldata))) return(fallback)
    libtypes <- unique(as.character(coldata$libtype))
    if (length(libtypes) != 1) return(fallback)
    libtypes
  }

  res_te <- DTEG_model_results_interaction(ddsMat_te, contrast_vec,
                                           numerator = get_libtype(ddsMat_ribo, "RFP"),
                                           denominator = get_libtype(ddsMat_rna, "RNA"),
                                           verbose = TRUE)

  res_ribo <- DEG_model_results_contrast(ddsMat_ribo, contrast_vec,
                                        lfcShrinkType, verbose = FALSE)

  res_rna <- DEG_model_results_contrast(ddsMat_rna, contrast_vec,
                                        lfcShrinkType, verbose = FALSE)

  if (return_type != "data.table") {
    return(list(res_te, res_ribo, res_rna))
  }
  dt <- data.table(contrast = attr(res_te, "name"),
                   Regulation = rep("No change", nrow(res_te)),
                   id = rownames(ddsMat_rna),
                   rna.lfc = res_rna$log2FoldChange,
                   rfp.lfc = res_ribo$log2FoldChange,
                   te.lfc = res_te$log2FoldChange,
                   rna.padj = res_rna$padj,
                   rfp.padj = res_ribo$padj,
                   te.padj = res_te$padj,
                   rna.meanCounts = res_rna$baseMean,
                   rfp.meanCounts = res_ribo$baseMean
  )

  dt[, rna.sign := ifelse(na_safe(rna.padj, "<=", p.value), TRUE, FALSE)]
  dt[, rfp.sign := ifelse(na_safe(rfp.padj, "<=", p.value), TRUE, FALSE)]
  dt[, te.sign := ifelse(na_safe(te.padj, "<=", p.value), TRUE, FALSE)]
  dt[, all_models_sign := FALSE]
  dt[te.sign & rfp.sign & rna.sign, all_models_sign := TRUE]
  return(dt)
}

na_safe <- function(x, op, threshold) {
  op_func <- match.fun(op)  # Convert string to function

  if (op %in% c("<", "<=")) {
    # For "<" and "<=", NA should be FALSE (assume p.adj = 1)
    !is.na(x) & op_func(x, threshold)
  } else {
    # For ">", ">=", "==", NA should be TRUE (assume non-significance)
    is.na(x) | op_func(x, threshold)
  }
}

#' Append gene symbols to a data.table with tx ids
#'
#' Main use case is to add gene symbols to data.table outputs from ORFik
#' with tx ids only, like the DTEG.analysis etc.
#' @param dt a data.table, must have a id_col with transcript ids
#' @param symbols_dt the data.table with symbols, must have a column
#'  with tx, transcript or value in the name. And only 1 of those!
#' @param extend_id logical, if TRUE, paste together old id from dt,
#' with the symbol id like: tx_id(symbol_id)
#' @param id_col character, default "id". The name of the id column in dt.
#' @return a data.table
#' @export
#' @examples
#' library(data.table)
#' df <- ORFik.template.experiment()
#'
#' cds_names <- names(loadRegion(df, "cds"))
#' dt <- data.table(id = cds_names[-1], LFC = seq(5), p.value = 0.05)
#'
#' symbols_dt <- data.table(ensembl_tx_name = cds_names,
#'  ensembl_gene_id = txNamesToGeneNames(cds_names, df),
#'  external_gene_name = c("ATF4", "AAT1", "ML4", "AST2", "RPL4", "RPL12"))
#' append_gene_symbols(dt, symbols_dt)
#' append_gene_symbols(dt, symbols_dt, extend_id = FALSE)
append_gene_symbols <- function(dt, symbols_dt, extend_id = TRUE,
                                id_col = "id") {
  stopifnot(is(dt, "data.table"))
  stopifnot(!is.null(dt$id))

  dt_with_symbols <- copy(dt)
  if (length(symbols_dt) > 0 & nrow(symbols_dt) > 0) {
    tx_column <- grep("tx|transcript|value", colnames(symbols_dt), ignore.case = TRUE, value = TRUE)
    if (length(tx_column) != 1) {
      if (length(tx_column) == 0) {
        warning("Could not find any column of symbols table with tx, transcript or value in column name, please rename/add")
      } else{
        warning("Found multiple columns of symbols table with tx, transcript or value in column name, please rename/remove")
      }
    }

    dt_with_symbols <- data.table::merge.data.table(dt, symbols_dt, by.x = id_col, by.y = tx_column, sort = FALSE)
    if (extend_id) {
      dt_with_symbols[, id_original := id]
      if (!is.null(dt_with_symbols$external_gene_name)) {
        dt_with_symbols[, id := paste0(id, "(", external_gene_name, ")")]
      } else if (!is.null(dt_with_symbols$label)) {
        dt_with_symbols[, id := paste0(id, "(", sub("-.*", "", label), ")")]
      } else warning("Could not find any column of symbols table with external_gene_name or label in column name, please rename/add")
    }
  }
  dt_with_symbols[]
  return(dt_with_symbols)
}

#' Add regulation categories
#' @noRd
DTEG_add_regulation_categories <- function(dt, complex.categories) {
  # Forwarded are non significant in TE, diagonal line
  dt[!te.sign & rfp.sign & rna.sign, Regulation := "Forwarded"]
  # These two are the X and Y axis
  dt[te.sign & rfp.sign & !rna.sign, Regulation := "Translation"]
  dt[!te.sign & !rfp.sign & rna.sign, Regulation := "Expression"]
  ## These are the remaining groups

  dt[all_models_sign & na_safe(te.lfc * rna.lfc, ">", 0), Regulation := "Intensified"]
  dt[Regulation == "Intensified", Regulation := "mRNA abundance"] #  Rename
  # Also called inverse mRNA abundance
  dt[all_models_sign & na_safe(te.lfc * rna.lfc, "<", 0), Regulation := "Inverse"]
  # Stable protein output
  dt[te.sign & !rfp.sign & rna.sign, Regulation := "Buffering"]


  if (!complex.categories) {
    dt[Regulation == "Expression", Regulation := "Buffering"]
    dt[Regulation == "Inverse", Regulation := "Buffering"]
    dt[Regulation == "Forwarded", Regulation := "Buffering"]
  }
  dt[, all_models_sign := NULL]
  regulation_levels <-  c("No change", "Translation", "Buffering", "mRNA abundance",
                          if(complex.categories) c("Expression", "Forwarded","Inverse") else NULL)

  stopifnot(all(dt$Regulation %in% regulation_levels))
  dt[, Regulation :=
               factor(Regulation, levels = regulation_levels, ordered = TRUE)]
  print(table(dt$Regulation))

  return(dt)
}

#' Default LFC shrinkage type of the differential expression functions
#'
#' "ashr" if the ashr package is installed, else "normal" (see
#' \code{\link{DEG_lfcShrink_check}} for why).
#' @return character, "ashr" or "normal"
#' @keywords internal
DEG_lfcShrink_default <- function() {
  if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "normal"
}

#' DESeq2 versions with lfcShrink(useReplaced)
#'
#' DESeq2 >= 1.55.1 can fit lfcShrink(type = "normal" | "apeglm") on the
#' outlier-replaced counts (DESeq2 GitHub issue 136).
#' @param version package_version, the DESeq2 version to check.
#' @return logical
#' @keywords internal
DEG_lfcShrink_has_useReplaced <- function(version = utils::packageVersion("DESeq2")) {
  version >= "1.55.1"
}

#' Validate the LFC shrinkage type, warn for DESeq2 issue 136
#'
#' DESeq2 GitHub issue 136: when DESeq() replaced outlier counts (a design
#' group with >= 7 libraries, see minReplicatesForReplace), lfcShrink with
#' type "normal" or "apeglm" refits the fold changes on the ORIGINAL counts,
#' while the p-values come from the fit on the replaced counts. Significant
#' genes can then get a shrunken log2 fold change of the wrong sign.
#' type "ashr" (only uses the reported LFC and SE) and no shrinkage (NULL)
#' are not affected. All DESeq2 versions before 1.55.1 are affected, from
#' 1.55.1 ORFik uses lfcShrink(useReplaced = TRUE).
#' @param lfcShrinkType character or NULL
#' @param ... DESeqDataSet objects that will be shrunken
#' @param version package_version, the DESeq2 version.
#' @return the shrinkage type to use (character or NULL)
#' @keywords internal
DEG_lfcShrink_check <- function(lfcShrinkType, ...,
                                version = utils::packageVersion("DESeq2")) {
  if (is.null(lfcShrinkType)) return(NULL)
  stopifnot(is.character(lfcShrinkType) && length(lfcShrinkType) == 1)
  if (lfcShrinkType == "ashr" && !requireNamespace("ashr", quietly = TRUE)) {
    warning("lfcShrinkType = 'ashr' needs the ashr package, ",
            "install.packages('ashr'). Falling back to 'normal'.",
            call. = FALSE)
    lfcShrinkType <- "normal"
  }
  if (lfcShrinkType %in% c("normal", "apeglm") &&
      !DEG_lfcShrink_has_useReplaced(version)) {
    replaced <- vapply(list(...), function(dds)
      "replaceCounts" %in% SummarizedExperiment::assayNames(dds), logical(1))
    if (any(replaced)) {
      warning("DESeq2 ", as.character(version), " replaced outlier counts ",
              "(a design group has >= 7 libraries), and lfcShrink(type = '",
              lfcShrinkType, "') refits LFCs on the original counts: ",
              "significant genes can get a shrunken LFC of the wrong sign ",
              "(DESeq2 GitHub issue 136, fixed opt-in in DESeq2 1.55.1). ",
              "Use lfcShrinkType = 'ashr' or NULL.", call. = FALSE)
    }
  }
  return(lfcShrinkType)
}
