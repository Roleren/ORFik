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
