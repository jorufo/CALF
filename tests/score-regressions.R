library(CALF)

# The returned coefficients, ROC curve and directional AUC must agree when
# every control has a larger marker value than every case.
d <- data.frame(target = rep(0:1, each = 4), marker = c(5:8, 1:4))
for (metric in c("auc", "pval")) {
  fit <- calf(d, 1L, "binary", metric)
  scores <- drop(as.matrix(d[1L + fit$markerIndex]) %*% fit$selection$Weight)
  roc <- fit$rocPlot$data
  area <- sum(diff(roc$x) * (head(roc$y, -1) + tail(roc$y, -1)) / 2)
  stopifnot(identical(fit$selection$Weight, -1), fit$aucDirection == 1,
            max(scores[d$target == 0]) < min(scores[d$target == 1]),
            area == fit$auc, fit$auc == 1)
}

# Both signs in a multi-marker fit must flip together. Subtracting the shared
# variation makes the two groups separable even though marker x alone overlaps.
z <- rep(c(-4, -3, -1, 1, 3, 4), 2)
y <- rep(0:1, each = 6)
two_markers <- data.frame(y = y, x = 5 - 2*y + z,
                          z = z + rep(c(.1, -.1, .2, -.3, .1, -.1), 2))
for (metric in c("auc", "pval")) {
  fit <- calf(two_markers, 2, "binary", metric)
  scores <- -two_markers$x + two_markers$z
  stopifnot(identical(fit$selection$Marker, c("x", "z")),
            identical(fit$selection$Weight, c(-1, 1)), fit$auc == 1,
            fit$searchDirection == -1, min(scores[y == 1]) > max(scores[y == 0]))
}

# A second marker genuinely improves the two-sided probability even when both
# ordinary p-values round to zero. Use Welch's formula as an independent oracle.
welch_log_p <- function(y, score) {
  a <- score[y == 1]
  b <- score[y == 0]
  va <- var(a) / length(a)
  vb <- var(b) / length(b)
  stat <- (mean(a) - mean(b)) / sqrt(va + vb)
  df <- (va + vb)^2 / (va^2 / (length(a) - 1L) + vb^2 / (length(b) - 1L))
  log(2) + pt(-abs(stat), df, log.p = TRUE)
}
set.seed(7)
y <- rep(0:1, each = 600)
strong <- data.frame(y = y, a = 6*y + rnorm(length(y)), b = 6*y + rnorm(length(y)))
one <- calf(strong, 1, "binary", "pval")
two <- calf(strong, 2, "binary", "pval")
scores <- drop(as.matrix(strong[1 + two$markerIndex]) %*% two$selection$Weight)
stopifnot(one$finalBest == 0, two$finalBest == 0, nrow(two$selection) == 2L,
          is.finite(two$logPValue), two$logPValue < one$logPValue,
          isTRUE(all.equal(two$logPValue, welch_log_p(y, scores))))

# Both fits print p = 0, but this known permutation has a stronger marker.
# Its strictly smaller log p must count in the empirical permutation test.
set.seed(72)
permuted <- sample(y)
strong$b <- 12 * permuted + rep(seq(-1, 1, length.out = 60), 20)
set.seed(72)
permutation <- calf_randomize(strong, 1, "binary", times = 1, optimize = "pval")
stopifnot(permutation$observedMetric == 0, permutation$finalBest == 0,
          permutation$logPValue < permutation$observedLogPValue,
          permutation$empiricalPValue == 1)

# Ranking a t statistic alone gives the wrong winner when the df differ.
a <- as.numeric(scale(seq_len(4)))
b <- as.numeric(scale(seq_len(100)))
different_df <- data.frame(y = rep(0:1, c(4, 100)),
                           larger_t = c(a, 3 + 0.01*b),
                           smaller_p = c(0.001*a, 0.4 + b))
stopifnot(calf(different_df, 1, "binary", "pval")$selection$Marker == "smaller_p")

# An unsuccessful attempt to add the zero marker prints no selection message.
d$zero <- 0
for (metric in c("auc", "pval")) {
  output <- capture.output(fit <- calf(d, 2, "binary", metric, verbose = TRUE))
  stopifnot(nrow(fit$selection) == 1L, sum(startsWith(output, "Selected:")) == 1L)
}

# A permutation must preserve the caller's data, even for a data.table.
# Reconstruct signed replication counts from the independently shuffled labels.
d <- data.frame(y = rep(0:1, each = 8), x = seq_len(16))
dt <- data.table::as.data.table(d)
before <- data.table::copy(dt)
set.seed(91)
expected <- replicate(20, {
  dataset <- d
  dataset$y <- sample(d$y)
  sum(calf(dataset, 1, "binary", "auc")$selection$Weight)
})
set.seed(91)
randomized <- calf_randomize(dt, 1, "binary", times = 20, optimize = "auc")
counts <- randomized$multiple
stopifnot(identical(dt, before), setequal(counts$Weight, c(-1, 1)),
          all(counts$Marker == "x"),
          all(counts$Frequency == vapply(counts$Weight, function(w) sum(expected == w), integer(1))))
set.seed(179)
out <- capture.output(result <- perm_target_cv.calf(dt, 1, 0.5, 3, "binary", "auc"))
stopifnot(length(out) == 0L, identical(dt, before))

# CV accepts genuinely unnamed matrices for both targets and both wrappers.
for (run in list(cv.calf, perm_target_cv.calf)) {
  for (metric in c("pval", "auc", "corr")) {
    type <- if (metric == "corr") "nonbinary" else "binary"
    m <- cbind(d$y, d$x, d$x %% 5)
    if (type == "nonbinary") m[, 1] <- d$x + cos(d$x)
    set.seed(49)
    got <- run(unname(m), 2, .5, 2, type, metric)
    colnames(m) <- c("V1", "V2", "V3")
    set.seed(49)
    named <- run(m, 2, .5, 2, type, metric)
    stopifnot(identical(got, named), identical(tail(colnames(got), 2), c("V2", "V3")))
  }
}

# Correlation files and the matrix must describe the same held-out observations.
check_files <- function(run) {
  path <- tempfile()
  dir.create(path)
  on.exit(unlink(path, recursive = TRUE))
  d <- data.frame(y = sin(1:30) + (1:30)/10, x = 1:30)
  set.seed(41)
  cv <- run(d, 1, .5, 3, "nonbinary", "corr", outputPath = path)
  kept <- scan(file.path(path, "corrKeptList.txt"), quiet = TRUE)
  unkept <- scan(file.path(path, "corrUnkeptList.txt"), quiet = TRUE)
  stopifnot(isTRUE(all.equal(kept, attr(cv, "training")$corr)),
            isTRUE(all.equal(unkept, cv[, "corr"])),
            isTRUE(all.equal(unkept, attr(cv, "heldout")$corr)))
  split <- read.csv(file.path(path, "nonbinaryUnkept.csv"))
  stopifnot(isTRUE(all.equal(unkept[3], cor(split$x * cv[3, "x"], split$y))))
}
check_files(cv.calf)
check_files(perm_target_cv.calf)

# When only held-out scores are constant their Welch test is undefined.
set.seed(27)
ctrl <- sample(1:4, 2)
cases <- sample(5:8, 2)
x <- numeric(8)
x[ctrl] <- 1:2
x[cases] <- 4:5
set.seed(27)
cv <- cv.calf(data.frame(y = rep(0:1, each = 4), x = x), 1, .5, 1, "binary", "pval")
stopifnot(is.finite(attr(cv, "training")$pval), is.na(cv[1, "pval"]),
          cv[1, "AUC"] == 0.5)

# The returned group fractions must match the printed labels.
d <- data.frame(y = rep(0:1, c(8, 12)), x = 1:20)
fit <- calf_exact_binary_subset(d, 1, nCase = 3, nControl = 4, optimize = "auc")
label <- capture.output(print(fit))[1]
stopifnot(identical(fit$proportion, c(control = .5, case = .25)),
          grepl("controls = 0.5 and cases = 0.25", label, fixed = TRUE))
