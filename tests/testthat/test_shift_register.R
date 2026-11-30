context("P-shift study register (stop codon, draft)")
library(data.table)

reg_lib <- function(offset_true, len = 29L, cls = NULL, n_stop = 400, n_start = 200, noise = 20, detected = -12L,
                    f = NULL) {
  # synthetic evidence: 5' ends pile up at stop position offset - 3 and start position offset
  tis <- rep(noise, 60); tis[offset_true + 31L] <- n_start
  tts <- rep(noise, 33); tts[offset_true - 3L + 31L] <- n_stop
  if (is.null(f)) { f <- c(1000, 1000, 1000); f[(offset_true %% 3L) + 1L] <- 3000 }
  list(detected = data.table(fraction = len, offsets_start = detected),
       evidence = data.table(fraction = len, f0 = f[1], f1 = f[2], f2 = f[3], cds_reads = sum(f),
                             tis = list(tis), tts = list(tts)))
}

test_that("stop register picks the codon inside the frame class and applies it study-wide", {
  libs <- list(a = reg_lib(-14L), b = reg_lib(-14L), c = reg_lib(-14L, detected = -11L))
  r <- ORFik:::shift_study_register(libs)
  expect_equal(r$register, -14L)
  expect_equal(r$method, "stop_register_start_agrees")
  a <- ORFik:::shift_register_apply(libs, r)
  expect_true(all(vapply(a$shifts, function(x) x$offsets_start, integer(1)) == -14L))
  expect_equal(nrow(a$changes), 3L)
})

test_that("weak stop contrast and disagreeing anchors are held (current offsets kept)", {
  weak <- list(a = reg_lib(-14L, n_stop = 22), b = reg_lib(-14L, n_stop = 22))
  r <- ORFik:::shift_study_register(weak)
  expect_true(is.na(r$register)); expect_equal(r$method, "hold_weak_stop_contrast")
  expect_equal(nrow(ORFik:::shift_register_apply(weak, r)$changes), 0L)
  # stop says -14, start says -11 (same class): adjudication needed
  dis <- lapply(1:3, function(i) { x <- reg_lib(-14L); x$evidence$tis[[1]][] <- 20; x$evidence$tis[[1]][-11L + 31L] <- 400; x })
  names(dis) <- letters[1:3]
  r2 <- ORFik:::shift_study_register(dis)
  expect_true(is.na(r2$register)); expect_equal(r2$method, "hold_anchors_disagree")
  # not reproducible across libraries: one strong library favours -14 (pooled contrast and peak pass), two weak
  # libraries favour -11 -> only the support gate holds it
  mix <- list(a = reg_lib(-14L, n_stop = 4000), b = reg_lib(-11L, n_stop = 40), c = reg_lib(-11L, n_stop = 40))
  r3 <- ORFik:::shift_study_register(mix)
  expect_equal(r3$stop_best, -14L)
  expect_true(r3$stop_ratio >= 1.25)
  expect_equal(r3$lib_support, round(1 / 3, 3))
  expect_true(is.na(r3$register)); expect_equal(r3$method, "hold_stop_not_reproducible")
  # no periodic library: hold
  flat <- list(a = reg_lib(-14L, f = c(1000, 1000, 1000)))
  expect_equal(ORFik:::shift_study_register(flat)$method, "hold_no_periodic_library")
})

test_that("ties give no library support (review of 453c967)", {
  # identical class 1 frame evidence; stop bins at -14 / -11 of (4000, 20), (100, 100), (20, 40): only one library
  # uniquely favours -14 (the tied library must not be credited to the first candidate)
  tie_lib <- function(a, b) {
    x <- reg_lib(-14L); tts <- rep(0, 33); tts[-14L - 3L + 31L] <- a; tts[-11L - 3L + 31L] <- b
    x$evidence$tts <- list(tts); x
  }
  libs <- list(a = tie_lib(4000, 20), b = tie_lib(100, 100), c = tie_lib(20, 40))
  r <- ORFik:::shift_study_register(libs)
  expect_equal(r$stop_best, -14L)
  expect_equal(r$lib_support, round(1 / 3, 3))
  expect_true(is.na(r$register))
  # tied frame shares do not count for the class either
  tied <- list(a = reg_lib(-14L, f = c(1000, 3000, 3000)), b = reg_lib(-14L, f = c(1000, 3000, 3000)),
               c = reg_lib(-14L))
  expect_equal(ORFik:::shift_study_register(tied)$method, "hold_frame_not_supported")
})

test_that("flat start evidence is not reported as agreeing", {
  libs <- lapply(1:3, function(i) { x <- reg_lib(-14L); x$evidence$tis[[1]][] <- 20; x })
  names(libs) <- letters[1:3]
  r <- ORFik:::shift_study_register(libs)
  expect_equal(r$register, -14L)
  expect_equal(r$method, "stop_register")
  expect_true(is.na(r$start_best))
})

test_that("NA current offsets are replaced and recorded; empty inputs keep the schema", {
  libs <- list(a = reg_lib(-14L, detected = NA_integer_), b = reg_lib(-14L, detected = -14L),
               c = reg_lib(-14L, detected = -11L))
  r <- ORFik:::shift_study_register(libs)
  a <- ORFik:::shift_register_apply(libs, r)
  expect_equal(a$shifts$a$offsets_start, -14L)
  expect_equal(nrow(a$changes), 2L)
  expect_equal(sort(a$changes$library), c("a", "c"))
  expect_true(is.na(a$changes[library == "a"]$old))
  cols_reg <- c("fraction", "n_libs", "frame_class", "register", "method", "stop_best", "stop_ratio",
                "lib_support", "start_best", "start_ratio")
  cols_ch <- c("library", "fraction", "old", "new", "method")
  empty_libs <- list(a = list(detected = data.table(fraction = 29L, offsets_start = -12L),
                              evidence = data.table(fraction = integer(), f0 = numeric(), f1 = numeric(),
                                                    f2 = numeric(), cds_reads = numeric(), tis = list(),
                                                    tts = list())))
  er <- ORFik:::shift_study_register(empty_libs)
  expect_equal(nrow(er), 0L); expect_equal(colnames(er), cols_reg)
  ea <- ORFik:::shift_register_apply(empty_libs, er)
  expect_equal(nrow(ea$changes), 0L); expect_equal(colnames(ea$changes), cols_ch)
  expect_equal(ea$shifts$a$offsets_start, -12L)
  # nothing changes: zero-row changes with all columns
  same <- list(a = reg_lib(-14L, detected = -14L))
  ec <- ORFik:::shift_register_apply(same, ORFik:::shift_study_register(same))$changes
  expect_equal(nrow(ec), 0L); expect_equal(colnames(ec), cols_ch)
})

fixture <- function(name) {
  f <- testthat::test_path("fixtures", "pshift_check", name)
  testthat::skip_if_not(file.exists(f), paste("fixture", name, "missing"))
  readRDS(f)
}

test_that("PRJNA453915: 29 nt register is -14 from the stop codon (independent check 2026-11-30)", {
  x <- fixture("register_PRJNA453915.rds")
  r <- ORFik:::shift_study_register(x$libs)
  r29 <- r[fraction == 29]
  # the stop favours -14 over -11 in (nearly) all libraries; the start may disagree -> -14 or a hold, never -11
  expect_true(r29$frame_class == (-14L %% 3L))
  expect_equal(r29$stop_best, -14L)
  expect_true(is.na(r29$register) || r29$register == -14L)
  # the 29 nt hold is a weak-stop-contrast hold (stop ratio 1.216 < min.ratio 1.25), decided before the start check
  # (the start favours -11 at 29 nt in 11/13 libraries): held, not changed
  if (is.na(r29$register)) expect_match(r29$method, "^hold_")
  # lengths where stop and start agree get -14 (26, 30-33 nt); missing lengths fail
  agree <- c(26L, 30L, 31L, 32L, 33L)
  expect_true(all(agree %in% r$fraction))
  expect_equal(r[match(agree, fraction)]$register, rep(-14L, length(agree)))
  # no length gets an offset outside its frame class
  ok <- r[!is.na(register)]
  expect_true(all(ok$register %% 3L == ok$frame_class))
})

test_that("PRJNA421497: weak 30/31 nt evidence does not move -12 to -9", {
  x <- fixture("register_PRJNA421497.rds")
  r <- ORFik:::shift_study_register(x$libs)
  for (l in c(30L, 31L)) {
    rl <- r[fraction == l]
    if (nrow(rl)) expect_false(isTRUE(rl$register == -9L))
  }
})
