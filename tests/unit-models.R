# From the package root, after installing CALF: Rscript tests/unit-models.R
library(CALF)

expect_error <- function(expr, pattern) {
  err <- tryCatch({
    force(expr)
    NULL
  }, error = identity)
  stopifnot(inherits(err, "error"), grepl(pattern, conditionMessage(err), ignore.case = TRUE))
}

# Input conversion preserves names, column order and values.
df <- data.frame(target = rep(0:1, each = 4), marker = 1:8)
for (input in list(df, as.matrix(df), data.table::as.data.table(df))) {
  converted <- CALF:::calf_numeric_data(input)
  stopifnot(identical(converted, df))
}
expect_error(CALF:::calf_numeric_data(df$marker), "matrix or data frame")
expect_error(CALF:::calf_numeric_data(df["target"]), "marker")
expect_error(CALF:::calf_numeric_data(transform(df, marker = factor(marker))), "numeric")
nested <- df
nested$marker <- I(cbind(df$marker, df$marker))
expect_error(CALF:::calf_numeric_data(nested), "numeric")
for (value in c(NA_real_, NaN, Inf, -Inf)) {
  invalid <- df
  invalid$marker[3] <- value
  expect_error(CALF:::calf_numeric_data(invalid), "finite")
}

# These limits also protect the repeated-fit wrappers against unbounded loops.
CALF:::validate_times(1L)
CALF:::validate_times(3)
for (bad in list(0, -1, 1.5, NA_real_, Inf, "1", numeric(), c(1, 2))) {
  expect_error(CALF:::validate_times(bad), "positive integer")
}
validate <- function(data = df, limit = 1, proportion = 0.5, times = 1,
                     type = "binary", metric = "auc", path = NULL) {
  CALF:::validate_cv_inputs(data, limit, proportion, times, type, metric, path)
}
validate()
validate(type = "nonbinary", metric = "corr", path = tempdir())
expect_error(validate(df[1:5, ]), "six rows")
expect_error(validate(limit = 2), "limit")
expect_error(validate(limit = 0.5), "limit")
expect_error(validate(times = 0), "positive integer")
expect_error(validate(proportion = 1), "proportion")
expect_error(validate(proportion = 0.75), "two controls and cases")
expect_error(validate(type = "nonbinary", metric = "corr", proportion = 0.75), "three rows")
expect_error(validate(type = "unknown"), "targetVector")
expect_error(validate(type = "nonbinary", metric = "pval"), "optimize")
expect_error(validate(metric = "corr"), "optimize")
expect_error(validate(transform(df, target = target + 1)), "0 and 1")
expect_error(validate(path = tempfile()), "directory")
expect_error(calf(df, 0, "binary"), "nMarkers")
expect_error(calf(df, 1, "binary", "corr"), "optimize")
expect_error(calf(df[-(1:3), ], 1, "binary"), "two cases and two controls")

# Two cases versus three controls give four wins and one tie in six pairs.
cases <- c(2, 4)
controls <- c(1, 2, 3)
auc <- CALF:::compute.auc
stopifnot(auc(cases, controls, directional = TRUE) == 0.75,
          auc(controls, cases, directional = TRUE) == 0.25,
          auc(controls, cases) == 0.75,
          auc(rep(2, 3), rep(2, 4), directional = TRUE) == 0.5)
# The 2.5 billion case/control pairs exceed the signed 32-bit integer range.
stopifnot(auc(rep(1, 50000), rep(0, 50000), directional = TRUE) == 1)

# Hand-compute a two-sided Welch p-value with unequal variances and group sizes.
cases <- c(2, 4, 8, 13)
controls <- c(0, 1, 1, 2, 3, 3)
v1 <- var(cases) / length(cases)
v0 <- var(controls) / length(controls)
t_stat <- (mean(cases) - mean(controls)) / sqrt(v1 + v0)
welch_df <- (v1 + v0)^2 / (v1^2 / (length(cases) - 1) + v0^2 / (length(controls) - 1))
expected_p <- 2 * pt(-abs(t_stat), df = welch_df)
binary <- data.frame(target = rep(0:1, c(length(controls), length(cases))),
                     marker = c(controls, cases))
score <- CALF:::calf_score
stopifnot(isTRUE(all.equal(score(binary$target, binary$marker, "binary", "pval"), -log(expected_p))),
          isTRUE(all.equal(calf(binary, 1, "binary", "pval")$finalBest, expected_p)),
          is.na(score(binary$target, rep(1, nrow(binary)), "binary", "pval")),
          isTRUE(all.equal(score(1:6, -(1:6), "nonbinary", "corr"), -1)))

# A tie at score 2 creates one diagonal ROC segment. Its area must equal the AUC.
tied <- data.frame(target = c(0, 0, 0, 1, 1), marker = c(1, 2, 3, 2, 4))
for (direction in c(1, -1)) {
  input <- transform(tied, marker = marker * direction)
  fit <- calf(input, 1, "binary", "auc")
  roc <- fit$rocPlot$data
  stopifnot(inherits(fit, "calf"), inherits(fit$rocPlot, "ggplot"),
            fit$selection$Marker == "marker", fit$selection$Weight == direction,
            fit$aucDirection == 1, fit$searchDirection == direction, fit$auc == 0.75,
            score(input$target, input$marker, "binary", "auc") == fit$auc,
            isTRUE(all.equal(roc$x, c(0, 0, 1/3, 2/3, 1))),
            isTRUE(all.equal(roc$y, c(0, 1/2, 1/2, 1, 1))))
}

# Orthogonal predictors give cor(y, u) = 1/sqrt(2) and cor(y, u-v) = 1.
u <- rep(c(-1, 1), 4)
v <- rep(c(-1, -1, 1, 1), 2)
design <- data.frame(y = u - v, decoy = u*v, u = u, v = v)
one <- calf(design, 1, "nonbinary")
two <- CALF:::calf_internal(design, 3, times = 1, targetVector = "nonbinary")
stopifnot(identical(one$selection$Marker, "u"), isTRUE(all.equal(one$finalBest, 1/sqrt(2))),
          identical(two$markerIndex, c(2L, 3L)), identical(two$selection$Marker, c("u", "v")),
          identical(two$selection$Weight, c(1, -1)), isTRUE(all.equal(two$finalBest, 1)),
          is.null(two$auc), is.null(two$rocPlot))

# Frequency tables distinguish opposite weights and retain a schema for empty fits.
selections <- list(data.frame(Marker = c("B", "C", "A"), Weight = c(1, -1, 1)),
                   data.frame(Marker = c("B", "C"), Weight = c(1, -1)),
                   data.frame(Marker = "C", Weight = 1))
counts <- CALF:::calf_marker_frequencies(selections)
empty <- CALF:::calf_marker_frequencies(list(selections[[1]][FALSE, ]))
stopifnot(identical(counts$Marker, c("B", "C", "A", "C")),
          identical(counts$Weight, c(1, -1, 1, 1)),
          identical(counts$Frequency, c(2L, 2L, 1L, 1L)), nrow(empty) == 0L,
          identical(names(empty), c("Marker", "Weight", "Frequency")))
