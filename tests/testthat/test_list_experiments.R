context("list.experiments")
library(ORFik)

# list.experiments as it was before the fast reader (ORFik 1.29.23),
# every experiment opened with the general reader
list_experiments_reference <- function(dir, pattern = "*",
                                       libtypeExclusive = NULL,
                                       validate = TRUE) {
  experiments <- list.files(path = dir, pattern = "\\.csv")
  experiments <- grep(experiments, pattern = pattern, value = TRUE)
  experiments <- experiments[grep(experiments, pattern = "template",
                                  value = FALSE, invert = TRUE)]
  experiments <- ORFik:::pasteDir(dir, experiments)
  if (length(experiments) == 0) stop("No experiments found, have you made any ?")
  info <- lapply(experiments, function(x) {
    if (validate) {
      e <- read.experiment(x, dir, validate)
      list(libtype = unique(e$libtype), runs = length(e$libtype),
           organism = e@organism, author = e@author)
    } else {
      e <- ORFik:::read.experiment.as.list(x, dir)
      e$libtype <- e$parse_list$listData$libtype
      list(libtype = unique(e$libtype), runs = length(e$libtype),
           organism = e$org, author = e$author)
    }
  })
  info <- unlist(info, recursive = FALSE)
  libtypes <- info[grep("libtype", names(info))]
  samples <- unlist(info[names(info) == "runs"])
  organism <- unlist(info[names(info) == "organism"])
  author <- unlist(info[names(info) == "author"])
  dt <- data.table::data.table(name = gsub("\\.csv", "", basename(experiments)),
                               organism, author, libtypes, samples)
  dt <- dt[order(organism, name),]
  if (!is.null(libtypeExclusive)) {
    match <- unlist(lapply(dt$libtypes, function(i) any(libtypeExclusive %in% i)))
    dt <- dt[match,]
  }
  return(dt)
}

exp_dir <- file.path(tempdir(), "list_experiments_test")
unlink(exp_dir, recursive = TRUE)
dir.create(exp_dir)
temp <- ORFik.template.experiment(as.temp = TRUE)
temp_zf <- ORFik.template.experiment.zf(as.temp = TRUE)
# Standard experiments (valid, all files exist)
save.experiment(temp, file.path(exp_dir, "human.csv"))
save.experiment(temp_zf, file.path(exp_dir, "zebrafish.csv"))
save.experiment(temp[c(1:4, 13:20),], file.path(exp_dir, "human_RFP_RNA.csv"))
save.experiment(temp, file.path(exp_dir, "my_template.csv")) # Ignored by name
no_org <- temp_zf; no_org[2, 5:6] <- ""; no_org[3, 6] <- "O'Connell"
save.experiment(no_org, file.path(exp_dir, "no_organism.csv"))

test_that("list.experiments gives the documented table", {
  dt <- list.experiments(exp_dir, validate = FALSE)
  expect_is(dt, "data.table")
  expect_equal(colnames(dt), c("name", "organism", "author", "libtypes", "samples"))
  expect_equal(dt$name, c("no_organism", "zebrafish", "human", "human_RFP_RNA"))
  expect_equal(dt$organism, c("", "Danio rerio", "Homo sapiens", "Homo sapiens"))
  expect_equal(dt$author, c("O'Connell", "Tjeldnes", "Tjeldnes", "Tjeldnes"))
  expect_equal(dt$samples, c(1L, 1L, 16L, 8L))
  expect_equal(dt[name == "human"]$libtypes[[1]], c("CAGE", "PAS", "RFP", "RNA"))
  expect_error(list.experiments(exp_dir, pattern = "not_existing",
                                validate = FALSE), "No experiments found")
})

test_that("list.experiments is identical to reading every experiment", {
  for (validate in c(FALSE, TRUE)) {
    expect_identical(list.experiments(exp_dir, validate = validate,
                                      BPPARAM = BiocParallel::SerialParam()),
                     list_experiments_reference(exp_dir, validate = validate))
  }
  expect_identical(list.experiments(exp_dir, pattern = "human", validate = FALSE),
                   list_experiments_reference(exp_dir, "human", validate = FALSE))
  for (libtype in list("RNA", "CAGE", c("PAS", "RFP"), "not_a_libtype")) {
    expect_identical(
      suppressMessages(list.experiments(exp_dir, libtypeExclusive = libtype,
                                        validate = FALSE)),
      list_experiments_reference(exp_dir, libtypeExclusive = libtype,
                                 validate = FALSE))
  }
})

test_that("list.experiments is identical for non standard experiment files", {
  odd_dir <- file.path(tempdir(), "list_experiments_test_odd")
  unlink(odd_dir, recursive = TRUE)
  dir.create(odd_dir)
  save.experiment(temp, file.path(odd_dir, "standard.csv"))
  lines <- readLines(file.path(odd_dir, "standard.csv"))
  write_exp <- function(x, name, sep = "\n") {
    con <- file(file.path(odd_dir, name), "wb")
    writeLines(x, con, sep = sep)
    close(con)
  }
  edit <- function(what, to, i = seq_along(lines), x = lines) {
    x[i] <- sub(what, to, x[i], fixed = TRUE)
    x
  }
  # Commas inside quotes: library table, organism and author
  write_exp(edit("\"WT\"", "\"WT, treated\""), "comma_condition.csv")
  write_exp(edit("\"Homo sapiens\"", "\"Homo sapiens, K562\""), "comma_organism.csv")
  write_exp(edit("\"Tjeldnes\"", "\"Tjeldnes, H\""), "comma_author.csv")
  # Values read.table / fread do not keep as plain text
  write_exp(edit("\"Tjeldnes\"", "\"2020\""), "numeric_author.csv")
  write_exp(edit("\"Tjeldnes\"", "\"NA\""), "NA_author.csv")
  write_exp(edit("\"Tjeldnes\"", "\"TRUE\""), "logical_author.csv")
  write_exp(edit("\"Tjeldnes\"", "\" Tjeldnes \""), "space_author.csv")
  write_exp(edit("\"Tjeldnes\"", "\"Tjeldnes #1\""), "hash_author.csv")
  write_exp(edit("\"Homo sapiens\"", "\"\""), "empty_organism.csv")
  write_exp(edit("\"organism\"", "\"species\""), "other_key.csv")
  write_exp(edit("\"RFP\"", "\"T\"", i = 5:length(lines),
                 x = lines[c(1:4, 13:16)]), "logical_libtype.csv")
  write_exp(edit("\"RFP\"", "\"80S\""), "number_start_libtype.csv")
  write_exp(edit("\"RFP\"", "\"RFP mono\""), "space_libtype.csv")
  # Not quoted, windows line endings, no final newline, single library
  write_exp(gsub("\"", "", lines, fixed = TRUE), "unquoted.csv")
  write_exp(lines, "windows.csv", sep = "\r\n")
  writeBin(charToRaw(paste(lines, collapse = "\n")),
           file.path(odd_dir, "no_final_newline.csv"))
  write_exp(lines[1:5], "single_library.csv")
  write_exp(c(lines, ""), "blank_last_line.csv")
  # libtype not the first column
  swapped <- lines
  swapped[-(1:3)] <- sub("^(\"[^\"]*\"),(\"[^\"]*\")", "\\2,\\1", lines[-(1:3)])
  write_exp(swapped, "libtype_second_column.csv")
  # Info lines with more columns than the library table
  write_exp(c(paste0(lines[1:3], ",\"\""), lines[-(1:3)]), "wide_info.csv")
  # Not an experiment extension, but name contains .csv
  write_exp(lines[c(1:4, 13:16)], "standard.csv.old")

  for (pattern in c("*", "author", "libtype", "csv")) {
    expect_identical(
      suppressWarnings(list.experiments(odd_dir, pattern, validate = FALSE)),
      suppressWarnings(list_experiments_reference(odd_dir, pattern,
                                                  validate = FALSE)),
      info = pattern)
  }
  for (libtype in c("RFP", "80S", "CAGE")) {
    expect_identical(
      suppressWarnings(suppressMessages(
        list.experiments(odd_dir, libtypeExclusive = libtype, validate = FALSE))),
      suppressWarnings(
        list_experiments_reference(odd_dir, libtypeExclusive = libtype,
                                   validate = FALSE)),
      info = libtype)
  }
  # Each file alone, to see which one differs
  for (f in list.files(odd_dir)) {
    expect_identical(
      suppressWarnings(list.experiments(odd_dir, paste0("^", f, "$"),
                                        validate = FALSE)),
      suppressWarnings(list_experiments_reference(odd_dir, paste0("^", f, "$"),
                                                  validate = FALSE)),
      info = f)
  }
})

test_that("list.experiments is identical (or fails too) on broken files", {
  broken_dir <- file.path(tempdir(), "list_experiments_test_broken")
  result <- function(expr) {
    suppressWarnings(tryCatch(expr, error = function(e) "error"))
  }
  drop_last <- function(x) sub(",[^,]*$", "", x)
  for (type in c("narrow_info", "short_info_line", "short_library_line",
                 "long_library_line", "no_libraries", "only_header", "empty")) {
    unlink(broken_dir, recursive = TRUE)
    dir.create(broken_dir)
    save.experiment(temp, file.path(broken_dir, "a.csv"))
    lines <- readLines(file.path(broken_dir, "a.csv"))
    lines <- switch(type,
                    narrow_info = c(drop_last(lines[1:3]), lines[-(1:3)]),
                    short_info_line = c(lines[1], drop_last(lines[2]),
                                        lines[-(1:2)]),
                    short_library_line = c(lines[1:7], drop_last(lines[8]),
                                           lines[-(1:8)]),
                    long_library_line = c(lines[1:7], paste0(lines[8], ",\"x\""),
                                          lines[-(1:8)]),
                    no_libraries = lines[1:3],
                    only_header = lines[1:4],
                    empty = character())
    writeLines(lines, file.path(broken_dir, "a.csv"))
    expect_identical(result(list.experiments(broken_dir, validate = FALSE)),
                     result(list_experiments_reference(broken_dir,
                                                       validate = FALSE)),
                     info = type)
  }
})

test_that("list.experiments sees added, changed and removed experiments", {
  change_dir <- file.path(tempdir(), "list_experiments_test_change")
  unlink(change_dir, recursive = TRUE)
  dir.create(change_dir)
  save.experiment(temp, file.path(change_dir, "a.csv"))
  expect_equal(list.experiments(change_dir, validate = FALSE)$samples, 16L)
  save.experiment(temp_zf, file.path(change_dir, "b.csv"))
  expect_equal(list.experiments(change_dir, validate = FALSE)$name, c("b", "a"))
  save.experiment(temp[1:12,], file.path(change_dir, "a.csv"))
  dt <- list.experiments(change_dir, validate = FALSE)
  expect_equal(dt$samples, c(1L, 8L))
  expect_equal(dt$libtypes[[2]], c("CAGE", "PAS"))
  file.remove(file.path(change_dir, "b.csv"))
  expect_equal(list.experiments(change_dir, validate = FALSE)$name, "a")
})

test_that("list.experiments validate = TRUE stops on missing files", {
  bad_dir <- file.path(tempdir(), "list_experiments_test_bad")
  unlink(bad_dir, recursive = TRUE)
  dir.create(bad_dir)
  bad <- temp
  bad[5, 6] <- "/path/that/does/not/exist.bam"
  save.experiment(bad, file.path(bad_dir, "bad.csv"))
  expect_error(suppressMessages(
    list.experiments(bad_dir, validate = TRUE,
                     BPPARAM = BiocParallel::SerialParam())))
  expect_equal(list.experiments(bad_dir, validate = FALSE)$samples, 16L)
})
