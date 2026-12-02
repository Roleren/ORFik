context("Differential analysis")
library(ORFik)

df <- ORFik.template.experiment()
df.rna <- df[df$libtype == "RNA",]
df.rfp <- df[df$libtype == "RFP",]

make_DTEG_interaction_fixture <- function(libtype_levels = c("RNA", "RFP"),
                                          condition_levels = c("WT", "Mutant"),
                                          add_zero_cases = FALSE) {
  set.seed(1)
  genes <- paste0("gene", seq_len(80))
  base_counts <- sample(80:600, length(genes), replace = TRUE)

  rna_condition_effect <- rep(1, length(genes))
  rfp_condition_effect <- rep(1, length(genes))
  rna_condition_effect[1:20] <- 4
  rfp_condition_effect[1:20] <- 4
  rna_condition_effect[21:40] <- 1
  rfp_condition_effect[21:40] <- 4
  rna_condition_effect[41:60] <- 4
  rfp_condition_effect[41:60] <- 1

  make_count_matrix <- function(condition_effect, libtype) {
    means <- cbind(base_counts, base_counts,
                   base_counts * condition_effect,
                   base_counts * condition_effect)
    matrix(rnbinom(length(means), mu = as.vector(means), size = 30),
           nrow = length(genes),
           dimnames = list(genes,
                           paste0(libtype, "_",
                                  c("WT_1", "WT_2", "Mutant_1", "Mutant_2"))))
  }

  rna_counts <- make_count_matrix(rna_condition_effect, "RNA")
  rfp_counts <- make_count_matrix(rfp_condition_effect * 2, "RFP")
  if (add_zero_cases) {
    rna_counts[61, c("RNA_WT_1", "RNA_WT_2")] <- 0
    rfp_counts[62, c("RFP_WT_1", "RFP_WT_2")] <- 0
    rna_counts[63, c("RNA_Mutant_1", "RNA_Mutant_2")] <- 0
    rfp_counts[64, c("RFP_Mutant_1", "RFP_Mutant_2")] <- 0
  }
  main_coldata <- S4Vectors::DataFrame(
    condition = factor(rep(c("WT", "Mutant"), each = 2),
                       levels = condition_levels),
    row.names = colnames(rna_counts)
  )

  dds_rna <- DESeq2::DESeq(DESeq2::DESeqDataSet(
    SummarizedExperiment::SummarizedExperiment(list(counts = rna_counts),
                                               colData = main_coldata),
    design = ~ condition), fitType = "mean", quiet = TRUE)

  row.names(main_coldata) <- colnames(rfp_counts)
  dds_rfp <- DESeq2::DESeq(DESeq2::DESeqDataSet(
    SummarizedExperiment::SummarizedExperiment(list(counts = rfp_counts),
                                               colData = main_coldata),
    design = ~ condition), fitType = "mean", quiet = TRUE)

  pooled_counts <- cbind(rna_counts, rfp_counts)
  pooled_coldata <- S4Vectors::DataFrame(
    libtype = factor(rep(c("RNA", "RFP"), each = 4),
                     levels = libtype_levels),
    condition = factor(rep(rep(c("WT", "Mutant"), each = 2), times = 2),
                       levels = condition_levels),
    row.names = colnames(pooled_counts)
  )
  dds_te <- DESeq2::DESeq(DESeq2::DESeqDataSet(
    SummarizedExperiment::SummarizedExperiment(list(counts = pooled_counts),
                                               colData = pooled_coldata),
    design = ~ libtype + condition + libtype:condition),
    fitType = "mean", quiet = TRUE)

  list(rna = dds_rna, rfp = dds_rfp, te = dds_te)
}

fixture <- make_DTEG_interaction_fixture()
interaction <- DESeq2::results(fixture$te,
                               name = "libtypeRFP.conditionMutant")
inverse_fixture <- make_DTEG_interaction_fixture(libtype_levels = c("RFP", "RNA"),
                                                 condition_levels = c("Mutant", "WT"),
                                                 add_zero_cases = TRUE)
inverse_interaction <- DESeq2::results(inverse_fixture$te,
                                       name = "libtypeRNA.conditionWT")

sink <- capture.output(dteg_forward <- ORFik:::DTEG_pair_results(
  fixture$te, fixture$rfp, fixture$rna,
  c("condition", "Mutant", "WT"), "normal", 0.05
))
sink <- capture.output(dteg_reverse <- ORFik:::DTEG_pair_results(
  fixture$te, fixture$rfp, fixture$rna,
  c("condition", "WT", "Mutant"), "normal", 0.05
))
sink <- capture.output(dteg_inverse_orientation <- ORFik:::DTEG_pair_results(
  inverse_fixture$te, inverse_fixture$rfp, inverse_fixture$rna,
  c("condition", "WT", "Mutant"), "normal", 0.05
))
sink <- capture.output(dteg_inverse_orientation_forward <- ORFik:::DTEG_pair_results(
  inverse_fixture$te, inverse_fixture$rfp, inverse_fixture$rna,
  c("condition", "Mutant", "WT"), "normal", 0.05
))


test_that("DEG analysis works", {
  sink <- capture.output(dt <- suppressWarnings(DEG.analysis(df.rna)))
  expect_is(dt, "data.table")
  expect_equal(nrow(dt), 6)
  expect_equal(unique(as.character(dt$Regulation)), "No change")
})

test_that("DTEG analysis works", {
  sink <- capture.output(dt <- suppressWarnings(DTEG.analysis(df.rfp, df.rna,
                                                              output.dir = NULL,
                                                              plot_to_console = FALSE)))
  expect_is(dt, "data.table")
  expect_equal(nrow(dt), 6)
  expect_equal(unique(as.character(dt$Regulation)), "No change")
})

test_that("DTEG TE result uses the libtype-condition interaction", {

  condition_main_effect <- DESeq2::results(fixture$te,
                                           contrast = c("condition", "Mutant", "WT"))

  expect_equal(dteg_forward$te.lfc, interaction$log2FoldChange, tolerance = 1e-8)
  expect_equal(dteg_forward$te.padj, interaction$padj, tolerance = 1e-8)
  expect_false(isTRUE(all.equal(dteg_forward$te.lfc,
                                condition_main_effect$log2FoldChange,
                                tolerance = 1e-8)))
})

test_that("DTEG TE interaction changes sign for reversed contrast", {
  expect_equal(dteg_reverse$te.lfc, -interaction$log2FoldChange, tolerance = 1e-8)
  expect_equal(dteg_reverse$te.padj, interaction$padj, tolerance = 1e-8)
})

test_that("DTEG TE result has expected direction for known TE changes", {
  expect_gt(median(dteg_forward$te.lfc[21:40]), 1)
  expect_lt(median(dteg_forward$te.lfc[41:60]), -1)
})

test_that("DTEG TE result keeps RFP/RNA sign when model encodes RNA/RFP", {
  expect_equal(dteg_inverse_orientation$te.lfc,
               -inverse_interaction$log2FoldChange,
               tolerance = 1e-8)
  expect_equal(dteg_inverse_orientation$te.padj,
               inverse_interaction$padj,
               tolerance = 1e-8)

  expect_equal(dteg_inverse_orientation_forward$te.lfc,
               inverse_interaction$log2FoldChange,
               tolerance = 1e-8)
  expect_equal(dteg_inverse_orientation_forward$te.padj,
               inverse_interaction$padj,
               tolerance = 1e-8)
})

test_that("DTEG TE result avoids ratio infinities for zero-count edge cases", {
  zero_case_rows <- 61:64

  expect_false(any(is.infinite(dteg_inverse_orientation$te.lfc[zero_case_rows])))
  expect_false(any(is.infinite(dteg_inverse_orientation$te.padj[zero_case_rows])))
})

test_that("te.table works", {
  dt <- suppressWarnings(te.table(df.rfp, df.rna))
  expect_is(dt, "data.table")
  expect_equal(nrow(dt), 24)
})

test_that("DE_collapse_technical sums runs of one library", {
  counts <- countTable(df.rna, "mrna", type = "summarized")
  unit <- paste(df.rna$condition, df.rna$stage)
  x <- DE_collapse_technical(df.rna, counts, unit)
  expect_equal(nrow(x$df), length(unique(unit)))
  expect_equal(ncol(x$counts), length(unique(unit)))
  first <- which(!duplicated(unit))[1]
  same <- which(unit == unit[first])
  expect_equal(unname(SummarizedExperiment::assay(x$counts)[, 1]),
               unname(rowSums(SummarizedExperiment::assay(counts)[, same])))
  expect_identical(DE_collapse_technical(df.rna, counts, NULL)$counts, counts)
  expect_null(DE_technical_unit(df.rna))
  # all units distinct: unchanged
  expect_identical(DE_collapse_technical(df.rna, counts, seq_len(nrow(df.rna)))$counts, counts)
  expect_error(DE_collapse_technical(df.rna, counts, "a"), "one value per library")
})

test_that("DEG.analysis gives the same result with technical runs summed as on the summed library", {
  counts <- countTable(df.rna, "mrna", type = "summarized")
  # duplicate every library as two runs (split the counts), unit = original library
  m <- SummarizedExperiment::assay(counts)
  set.seed(3)
  half <- matrix(rbinom(length(m), m, 0.5), nrow(m))
  runs <- cbind(half, m - half)
  colnames(runs) <- c(paste0(colnames(m), "_r1"), paste0(colnames(m), "_r2"))
  df2 <- df.rna[c(seq_len(nrow(df.rna)), seq_len(nrow(df.rna))), ]
  cd <- rbind(SummarizedExperiment::colData(counts), SummarizedExperiment::colData(counts))
  rownames(cd) <- colnames(runs)
  se2 <- SummarizedExperiment::SummarizedExperiment(list(counts = runs), colData = cd)
  unit <- rep(colnames(m), 2)
  a <- suppressMessages(DEG.analysis(df2, counts = se2, technical.unit = unit, lfcShrinkType = NULL, fitType = "mean"))
  b <- suppressMessages(DEG.analysis(df.rna, counts = counts, technical.unit = NULL, lfcShrinkType = NULL, fitType = "mean"))
  expect_equal(a$LFC, b$LFC)
  expect_equal(a$padj, b$padj)
})

# DESeq2 GitHub issue 136: lfcShrink(type = "normal" | "apeglm") refits on the
# original counts after DESeq() replaced outliers (groups with >= 7 libraries)
make_replaced_dds <- function() {
  set.seed(136)
  n <- 8
  genes <- paste0("gene", seq_len(300))
  mu <- sample(50:500, length(genes), replace = TRUE)
  counts <- matrix(rnbinom(length(genes) * 2 * n, mu = mu, size = 20),
                   nrow = length(genes),
                   dimnames = list(genes, paste0("s", seq_len(2 * n))))
  counts[1:20, 1] <- counts[1:20, 1] * 50L # planted single-library outliers
  coldata <- S4Vectors::DataFrame(
    condition = factor(rep(c("WT", "Mutant"), each = n), levels = c("WT", "Mutant")),
    row.names = colnames(counts))
  DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(counts, coldata, ~ condition),
                quiet = TRUE)
}
dds_replaced <- make_replaced_dds()

test_that("lfcShrink default is ashr when installed", {
  expected <- if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "normal"
  expect_equal(ORFik:::DEG_lfcShrink_default(), expected)
  expect_equal(formals(DEG.analysis)$lfcShrinkType,
               quote(DEG_lfcShrink_default()))
  expect_equal(formals(DTEG.analysis)$lfcShrinkType,
               quote(DEG_lfcShrink_default()))
})

test_that("DESeq2 issue 136 version check", {
  expect_false(ORFik:::DEG_lfcShrink_has_useReplaced(package_version("1.50.2")))
  expect_false(ORFik:::DEG_lfcShrink_has_useReplaced(package_version("1.55.0")))
  expect_true(ORFik:::DEG_lfcShrink_has_useReplaced(package_version("1.55.1")))
  expect_true(ORFik:::DEG_lfcShrink_has_useReplaced(package_version("1.56.0")))
})

test_that("issue 136 warning only for normal/apeglm with replaced counts on affected DESeq2", {
  expect_true("replaceCounts" %in% SummarizedExperiment::assayNames(dds_replaced))
  old <- package_version("1.50.2")
  expect_warning(ORFik:::DEG_lfcShrink_check("normal", dds_replaced, version = old),
                 "issue 136")
  expect_warning(ORFik:::DEG_lfcShrink_check("apeglm", dds_replaced, version = old),
                 "issue 136")
  # Not affected: no shrinkage, ashr, fixed DESeq2, no replaced counts
  expect_null(ORFik:::DEG_lfcShrink_check(NULL, dds_replaced, version = old))
  expect_no_warning(ORFik:::DEG_lfcShrink_check("normal", dds_replaced,
                                                version = package_version("1.55.1")))
  expect_no_warning(ORFik:::DEG_lfcShrink_check("normal", fixture$rna, version = old))
  if (requireNamespace("ashr", quietly = TRUE)) {
    expect_no_warning(res <- ORFik:::DEG_lfcShrink_check("ashr", dds_replaced, version = old))
    expect_equal(res, "ashr")
  } else {
    expect_warning(res <- ORFik:::DEG_lfcShrink_check("ashr", dds_replaced, version = old),
                   "needs the ashr package")
    expect_equal(res, "normal")
  }
})

test_that("DEG_model_results warns on installed affected DESeq2 with normal", {
  skip_if(ORFik:::DEG_lfcShrink_has_useReplaced())
  pairs <- list(c("Mutant", "WT"))
  expect_warning(capture.output(
    ORFik::DEG_model_results(dds_replaced, "condition", pairs,
                             lfcShrinkType = "normal")), "issue 136")
  sink <- capture.output(dt <- expect_no_warning(
    ORFik::DEG_model_results(dds_replaced, "condition", pairs,
                             lfcShrinkType = NULL)))
  unshrunk <- DESeq2::results(dds_replaced, contrast = c("condition", "Mutant", "WT"))
  expect_equal(dt$LFC, unshrunk$log2FoldChange, tolerance = 1e-8)
})

test_that("ashr shrinkage keeps the sign of significant genes with replaced counts", {
  skip_if_not_installed("ashr")
  cv <- c("condition", "Mutant", "WT")
  sink <- capture.output(res <- ORFik:::DEG_model_results_contrast(
    dds_replaced, cv, "ashr", verbose = FALSE))
  unshrunk <- DESeq2::results(dds_replaced, contrast = cv)
  sig <- which(unshrunk$padj < 0.05)
  expect_equal(sign(res$log2FoldChange[sig]), sign(unshrunk$log2FoldChange[sig]))
})

test_that("DTEG.analysis forwards lfcShrinkType", {
  sink <- capture.output(dt <- suppressWarnings(DTEG.analysis(
    df.rfp, df.rna, output.dir = NULL, plot_to_console = FALSE,
    lfcShrinkType = NULL)))
  sink <- capture.output(rna <- suppressWarnings(ORFik:::DEG_DESeq(
    countTable(df.rna, "mrna", type = "summarized"), ~ condition)))
  pair <- combn.pairs(unlist(df.rfp[, "condition"]))[[1]]
  unshrunk <- DESeq2::results(rna, contrast = c("condition", pair))
  expect_equal(dt$rna.lfc, unshrunk$log2FoldChange, tolerance = 1e-8)
})

test_that("DTEG.analysis default pairs come from target.contrast only", {
  pairs_default <- eval(formals(DTEG.analysis)$pairs,
                        list(df.rfp = df.rfp, target.contrast = "condition",
                             design = c("condition", "fraction")))
  expect_equal(pairs_default, combn.pairs(unlist(df.rfp[, "condition"])))
})
