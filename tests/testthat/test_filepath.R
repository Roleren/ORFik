context("filepath")
library(ORFik)

filepath_pshift_fixture <- function() {
  df <- ORFik.template.experiment()[9, ]
  base <- tempfile("fp_"); dir.create(file.path(base, "pshifted"), recursive = TRUE)
  stem <- ORFik:::remove.file_ext(df$filepath, basename = TRUE)
  list(df = df, base = base, stem = stem,
       plain = file.path(base, "pshifted", paste0(stem, ".ofst")),
       suffixed = file.path(base, "pshifted", paste0(stem, "_pshifted.ofst")))
}

test_that("filepath pshifted: a file without the _pshifted suffix is found", {
  f <- filepath_pshift_fixture()
  file.create(f$plain)
  expect_identical(unname(filepath(f$df, "pshifted", base_folders = f$base)), f$plain)
})

test_that("filepath pshifted: _pshifted suffix is preferred when both exist", {
  f <- filepath_pshift_fixture()
  file.create(f$plain); file.create(f$suffixed)
  expect_identical(unname(filepath(f$df, "pshifted", base_folders = f$base)), f$suffixed)
})

test_that("filepath pshifted: suffix_stem vector is a priority order", {
  f <- filepath_pshift_fixture()
  file.create(f$plain); file.create(f$suffixed)
  expect_identical(unname(filepath(f$df, "pshifted", base_folders = f$base,
                                   suffix_stem = c("", "_pshifted"))), f$plain)
  expect_identical(unname(filepath(f$df, "pshifted", base_folders = f$base,
                                   suffix_stem = c("_pshifted", ""))), f$suffixed)
})

test_that("filepath pshifted: a format of the first suffix wins over the second suffix", {
  f <- filepath_pshift_fixture()
  bw <- sub("\\.ofst$", ".bigWig", f$suffixed)
  file.create(bw); file.create(f$plain)
  expect_identical(unname(filepath(f$df, "pshifted", base_folders = f$base)), bw)
})

test_that("filepath: per-row paths match the per-file lookup (row index speedup)", {
  df <- ORFik.template.experiment()
  for (type in c("default", "ofst", "pshifted")) {
    old <- lapply(df$filepath, function(x)
      ORFik:::filepath_internal(x, df, type, rep(libFolder(df), nrow(df)), "AUTO",
        c(cov = "cov_RLE/", covqs = "cov_RLE/", covl = "cov_RLE_List/",
          covlqs = "cov_RLE_List/", bigwig = "bigwig/", pshifted = "pshifted/"),
        FALSE, type != "default"))
    expect_identical(filepath(df, type), unlist(old))
  }
  # With a reverse column (paired files): forward and reverse per row, in row order
  dfr <- df
  dfr@listData$reverse <- rev(df$filepath)
  paths <- filepath(dfr, "default")
  expect_identical(paths, lapply(seq_len(nrow(df)), function(i)
    c(df$filepath[i], rev(df$filepath)[i])))
})
