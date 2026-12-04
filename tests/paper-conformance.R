library(CALF)

# Doubling every column must not change the model or its effective weights.
x <- rep(c(-1, -1, 1, 1), 2)
z <- rep(c(-1, 1, -1, 1), 2)
d <- data.frame(y = as.numeric(scale(2*x + z)), x = x, z = z, u = x*z)
original <- calf(d, 3, "nonbinary")
copies <- calf(transform(d, copy_x = x, copy_z = z, copy_u = u, inverse_x = -x),
               6, "nonbinary")
stopifnot(identical(original$selection, copies$selection),
          identical(original$finalBest, copies$finalBest),
          identical(original$selection$Marker, c("x", "z")))

# Break ties in predictor order at the first and subsequent steps.
first <- calf(data.frame(y = x, early = -x, late = x), 1, "nonbinary")
later <- calf(data.frame(y = d$y, x = x, early = -z, late = z), 2, "nonbinary")
stopifnot(identical(first$selection$Marker, "early"), first$selection$Weight == -1,
          identical(later$selection$Marker, c("x", "early")),
          identical(later$selection$Weight, c(1, -1)))

# Selection stops even at the first step when no marker improves on the baseline.
neutral <- data.frame(y = rep(0:1, each = 4), marker = x)
for (metric in c("auc", "pval", "corr")) {
  type <- if (metric == "corr") "nonbinary" else "binary"
  empty <- calf(neutral, 1, type, metric)
  stopifnot(nrow(empty$selection) == 0L, length(empty$markerIndex) == 0L,
            empty$finalBest == switch(metric, auc = 0.5, pval = 1, corr = 0))
}

# A single reversed pair is a genuine AUC difference even below 0.0001.
perfect <- seq_len(400)
near <- perfect
near[c(200, 201)] <- c(201, 200)
ranks <- data.frame(y = rep(0:1, each = 200), near = near, perfect = perfect)
aucFit <- calf(ranks, 1, "binary", "auc")
stopifnot(identical(aucFit$selection$Marker, "perfect"), aucFit$auc == 1,
          CALF:::compute.auc(near[201:400], near[1:200]) == 39999/40000)

# True cases lose every comparison in this holdout, in either training orientation.
d <- data.frame(y = rep(0:1, each = 6), x = c(1,0,1,1,0,0,1,0,1,1,0,0))
d$x <- d$x + seq_len(nrow(d)) / 100
for (direction in c(1, -1)) {
  input <- transform(d, x = direction*x)
  for (metric in c("auc", "pval")) {
    set.seed(27)
    result <- cv.calf(input, 1, 0.5, 1, "binary", metric)
    held <- attr(result, "heldout")
    stopifnot(attr(result, "training")$AUC == 1, result[1, "x"] == direction,
              result[1, "AUC"] == 0, held$direction == 1, held$AUC == 0)
  }
}

# A permutation run must equal ordinary CV applied to a freshly shuffled full
# response on every iteration, including the labels written for the held-out rows.
check_permutation <- function(data, type, metric) {
  referenceDir <- tempfile()
  trialDir <- tempfile()
  dir.create(referenceDir)
  dir.create(trialDir)
  on.exit(unlink(c(referenceDir, trialDir), recursive = TRUE))
  set.seed(82)
  expected <- vector("list", 3)
  for (i in seq_along(expected)) {
    permuted <- data
    permuted[[1]] <- sample(data[[1]])
    expected[[i]] <- cv.calf(permuted, 1, 0.5, 1, type, metric, referenceDir)
  }
  set.seed(82)
  actual <- perm_target_cv.calf(data, 1, 0.5, length(expected), type, metric, trialDir)
  for (i in seq_along(expected)) {
    stopifnot(identical(actual[i, ], expected[[i]][1, ]),
              identical(unname(unlist(attr(actual, "heldout")[i, ])),
                        unname(unlist(attr(expected[[i]], "heldout")[1, ]))))
  }
  for (file in paste0(type, c("Kept.csv", "Unkept.csv"))) {
    stopifnot(identical(readLines(file.path(trialDir, file)),
                        readLines(file.path(referenceDir, file))))
  }
  if (type == "binary") {
    held <- read.csv(file.path(trialDir, "binaryUnkept.csv"))
    stopifnot(all(table(held[[1]]) == 3))
  }
}
check_permutation(d, "binary", "pval")
check_permutation(d, "binary", "auc")
check_permutation(data.frame(y = seq_len(12), x = d$x), "nonbinary", "corr")

# Matrix inputs and predictor names equal to metadata names must retain their
# original column positions. The training AUC for this split is exactly 3/4.
set.seed(27)
ctrl <- sample(1:4, 2)
cases <- sample(5:8, 2)
m <- numeric(8)
m[ctrl] <- c(0, 2)
m[cases] <- c(1, 3)
m[setdiff(1:4, ctrl)] <- c(0, 1)
m[setdiff(5:8, cases)] <- c(2, 3)
set.seed(27)
clash <- cv.calf(cbind(y = rep(0:1, each = 4), AUC = m), 1, 0.5, 1, "binary", "auc")
stopifnot(identical(as.numeric(clash[1, ]), c(1, 1, 1)),
          attr(clash, "training")$AUC == 0.75, attr(clash, "heldout")$AUC == 1)
continuous <- cbind(y = 1:12, x = -(1:12))
set.seed(51)
matrixCV <- cv.calf(continuous, 1, 0.5, 1, "nonbinary", "corr")
stopifnot(matrixCV[1, "x"] == -1, abs(attr(matrixCV, "heldout")$corr - 1) < 1e-12)

# The paper counts strictly superior permutations for its empirical p-value.
for (criterion in c("auc", "pval", "corr")) {
  type <- if (criterion == "corr") "nonbinary" else "binary"
  input <- if (criterion == "corr") continuous else d
  set.seed(156)
  randomized <- calf_randomize(input, 1, type, times = 5, optimize = criterion)
  observed <- calf(input, 1, type, criterion)$finalBest
  better <- if (criterion == "pval") randomized$finalBest < observed else randomized$finalBest > observed
  stopifnot(randomized$observedMetric == observed,
            randomized$empiricalPValue == (1 + sum(better)) / 6)
}
tied <- calf_randomize(data.frame(y = rep(0:1, each = 3), x = 1), 1,
                       "binary", times = 3, optimize = "auc")
stopifnot(tied$observedMetric == 0.5, all(tied$finalBest == 0.5),
          tied$empiricalPValue == 1/4, nrow(tied$multiple) == 0L,
          identical(names(tied$multiple), c("Marker", "Weight", "Frequency")))
flat <- transform(neutral, marker = 1)
for (fn in list(cv.calf, perm_target_cv.calf)) {
  result <- fn(flat, 1, 0.5, 2, "binary", "auc")
  stopifnot(all(result[, 1] == 0), all(result[, "marker"] == 0),
            all(result[, "AUC"] == 0.5), all(attr(result, "heldout")$AUC == 0.5))
}
