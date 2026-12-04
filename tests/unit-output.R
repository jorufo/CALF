# From the package root, after installing CALF: Rscript tests/unit-output.R
library(CALF)

# Fixed results make it possible to test presentation independently of model fitting.
# The comma and quotation mark in these names must survive CSV export.
markers <- c("protein, A", 'miR"B')
single <- list(selection = data.frame(Marker = markers, Weight = c(1, -1)),
               targetVec = "binary", optimize = "pval", auc = 0.75, finalBest = 0.125,
               times = 1L, proportion = 0.5, multiple = NULL, randomize = FALSE)
multiple <- single
multiple$times <- 2L
multiple$auc <- data.frame(AUC = c(0.75, 0.875))
multiple$finalBest <- c(0.125, 0.0625)
multiple$multiple <- data.frame(Marker = markers, Weight = c(1, -1), Frequency = c(2L, 1L))

printed <- function(x) paste(capture.output(print(x)), collapse = "\n")
contains <- function(text, fragment) grepl(fragment, text, fixed = TRUE)

check_print_methods <- function() {
  saved_options <- options(digits = 7, OutDec = ".")
  on.exit(options(saved_options))
  x <- structure(single, class = "calf")
  text <- printed(x)
  stopifnot(contains(text, markers[1]), contains(text, "AUC: 0.75"),
            contains(text, "Final p-value: 0.125"), contains(text, "Proportion of Data"))
  x$targetVec <- "nonbinary"
  x$finalBest <- 0.625
  stopifnot(contains(printed(x), "Final Correlation: 0.625"))

  for (cls in c("calf_randomize", "calf_subset", "calf_exact_binary_subset")) {
    x <- structure(single, class = cls)
    caption <- if (cls == "calf_randomize") "Randomized Output Across" else "Proportion"
    text <- printed(x)
    stopifnot(contains(text, caption), contains(text, markers[1]),
              contains(text, "Final p-value: 0.125"), contains(text, "AUC: 0.75"))
    x$optimize <- "auc"
    x$finalBest <- 0.75
    stopifnot(contains(printed(x), "AUC: 0.75"), !contains(printed(x), "p-value"))

    text <- printed(structure(multiple, class = cls))
    stopifnot(contains(text, "Replications"), contains(text, "Frequency"),
              contains(text, markers[1]), contains(text, "0.875"))
  }
  for (cls in c("calf_randomize", "calf_subset")) {
    x <- structure(multiple, class = cls)
    x$targetVec <- "nonbinary"
    x$finalBest <- c(0.625, 0.875)
    text <- printed(x)
    stopifnot(contains(text, "Final Correlations"), contains(text, "0.625 0.875"))
  }
}
check_print_methods()

# CALF writes separate CSV tables with blank lines in between. Read them back
# as tables and check the exact column counts and headers.
read_sections <- function(path) {
  lines <- readLines(path)
  blank <- !nzchar(trimws(lines))
  unname(split(lines[!blank], cumsum(blank)[!blank]))
}
read_section <- function(lines, header = TRUE) {
  read.csv(text = paste0(paste(lines, collapse = "\n"), "\n"), header = header,
           strip.white = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
}
check_selection <- function(lines) {
  selection <- read_section(lines)
  stopifnot(identical(names(selection), c("Marker", "Weight")),
            identical(selection$Marker, markers), all(selection$Weight == c(1, -1)))
}

check_writers <- function() {
  out <- tempfile("calf-writers-")
  dir.create(out)
  saved_options <- options(warn = 2L)
  on.exit({
    options(saved_options)
    unlink(out, recursive = TRUE)
  })
  path <- file.path(out, "results.csv")
  writeLines("previous contents", path)
  metrics <- list(pval = c(0.125, 0.0625), auc = c(0.75, 0.875), corr = c(0.625, 0.875))
  for (metric in names(metrics)) {
    x <- structure(single, class = "calf")
    x$targetVec <- if (metric == "corr") "nonbinary" else "binary"
    x$optimize <- metric
    x$finalBest <- metrics[[metric]][1]
    label <- if (metric == "auc") "AUC" else metric
    write.calf(x, path)
    sections <- read_sections(path)
    stopifnot(length(sections) == 2)
    check_selection(sections[[1]])
    score <- read_section(sections[[2]], header = FALSE)
    stopifnot(nrow(score) == 1, trimws(score[[1]]) == label, score[[2]] == x$finalBest)

    writers <- list(calf_randomize = write.calf_randomize, calf_subset = write.calf_subset)
    for (cls in names(writers)) {
      write_result <- writers[[cls]]
      repeated <- structure(multiple, class = cls)
      repeated$targetVec <- x$targetVec
      repeated$optimize <- metric
      repeated$finalBest <- metrics[[metric]]
      write_result(repeated, path)
      stopifnot(getOption("warn") == 2L)
      sections <- read_sections(path)
      stopifnot(length(sections) == 3)
      check_selection(sections[[1]])
      counts <- read_section(sections[[2]])
      scores <- read_section(sections[[3]])
      stopifnot(identical(names(counts), c("Marker", "Weight", "Frequency")),
                all(counts$Weight == c(1, -1)), identical(counts$Marker, markers), identical(counts$Frequency, c(2L, 1L)),
                identical(names(scores), label), identical(scores[[1]], repeated$finalBest))

      # A single replication still exports its metric, with no popularity table required.
      once <- structure(x, class = cls)
      write_result(once, path)
      sections <- read_sections(path)
      stopifnot(length(sections) == 2L)
      check_selection(sections[[1]])
      scores <- read_section(sections[[2]])
      stopifnot(identical(names(scores), label), identical(scores[[1]], once$finalBest))
    }
  }

  # A file error must also preserve the caller's warning settings.
  for (writer in list(write.calf_randomize, write.calf_subset)) {
    err <- tryCatch(writer(multiple, file.path(out, "missing", "results.csv")), error = identity)
    stopifnot(inherits(err, "error"), getOption("warn") == 2L)
  }
}
check_writers()
