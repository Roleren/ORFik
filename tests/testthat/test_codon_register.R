context("codon register gate")
library(ORFik)

flags <- data.frame(Run = c("SRR1", "SRR2", "SRR1", "SRR2"), mapper = c("unique", "unique", "all", "all"),
                    codon_register_bad = c(FALSE, TRUE, TRUE, FALSE),
                    share_contradicted = c(0.02, 0.45, 0.30, 0.10))

test_that("codon_register_ok flags, keeps untested and picks the mapper", {
  ok <- codon_register_ok(c("SRR1", "SRR2", "SRR3"), flags)
  expect_equal(as.vector(ok), c(TRUE, FALSE, TRUE))
  expect_equal(names(ok), c("SRR1", "SRR2", "SRR3"))
  st <- attr(ok, "status")
  expect_equal(st$tested, c(TRUE, TRUE, FALSE))
  expect_true(is.na(st$codon_register_bad[3]))
  ok_all <- codon_register_ok(c("SRR1", "SRR2"), flags, mapper = "all")
  expect_equal(as.vector(ok_all), c(FALSE, TRUE))
  # data.frame input and a threshold on the stored shares
  ok_thr <- codon_register_ok(data.frame(Run = c("SRR1", "SRR2")), flags, threshold = 0.01)
  expect_equal(as.vector(ok_thr), c(FALSE, FALSE))
  # no flags: everything untested and kept
  ok_none <- codon_register_ok(c("SRR1", "SRR2"), NULL)
  expect_true(all(ok_none)); expect_false(any(attr(ok_none, "status")$tested))
})

test_that("codon_register_ok reads csv and fst flag files", {
  f <- tempfile(fileext = ".csv"); data.table::fwrite(flags, f)
  expect_equal(as.vector(codon_register_ok(c("SRR2", "SRR1"), f)), c(FALSE, TRUE))
  f3 <- tempfile(fileext = ".csv"); writeLines("# codon_register_flags v1", f3)
  data.table::fwrite(flags, f3, append = TRUE, col.names = TRUE)
  expect_equal(as.vector(codon_register_ok(c("SRR2", "SRR1"), f3)), c(FALSE, TRUE))
  f2 <- tempfile(fileext = ".fst"); fst::write_fst(flags, f2)
  expect_equal(as.vector(codon_register_ok(c("SRR2", "SRR1"), f2)), c(FALSE, TRUE))
  expect_error(codon_register_ok("SRR1", file.path(tempdir(), "no_such_flags.csv")))
  expect_error(codon_register_ok("SRR1", data.frame(x = 1)))
})

test_that("codon_register_ok works on an experiment (library names as fallback ids)", {
  df <- ORFik.template.experiment()
  df <- df[df$libtype == "RFP", ][1:2, ]
  libs <- bamVarName(df)
  fl <- data.frame(Run = libs, mapper = "all", codon_register_bad = c(TRUE, FALSE))
  ok <- codon_register_ok(df, fl, mapper = "all")
  expect_equal(names(ok), libs)
  expect_equal(as.vector(ok), c(FALSE, TRUE))
})

test_that("codon_dwell register gate excludes, warns or is off", {
  df <- ORFik.template.experiment()
  df <- df[df$libtype == "RFP", ][1:2, ]
  libs <- bamVarName(df)
  fl <- data.frame(Run = libs, codon_register_bad = c(TRUE, FALSE), share_contradicted = c(0.5, 0))
  args <- list(df = df, offsets = -2:0, trim_start = 5, trim_end = 5, min_cds_codons = 30,
               min_reads_gene = 10, method = "ratio", verbose = FALSE)
  expect_warning(res <- do.call(codon_dwell, c(args, list(register_flags = fl))), "Excluded 1 librar")
  expect_equal(unique(res$library), libs[2])
  expect_warning(res_w <- do.call(codon_dwell, c(args, list(register_flags = fl, register_gate = "warn"))),
                 "kept")
  expect_equal(sort(unique(res_w$library)), sort(libs))
  res_off <- do.call(codon_dwell, c(args, list(register_flags = fl, register_gate = "off")))
  expect_equal(sort(unique(res_off$library)), sort(libs))
  # No flag table found: unchanged behaviour
  res_none <- do.call(codon_dwell, args)
  expect_equal(sort(unique(res_none$library)), sort(libs))
  fl_all <- fl; fl_all$codon_register_bad <- TRUE
  expect_error(suppressWarnings(do.call(codon_dwell, c(args, list(register_flags = fl_all)))), "All libraries")
})
