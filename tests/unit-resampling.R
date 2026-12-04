# From the package root, after installing CALF: Rscript tests/unit-resampling.R
library(CALF)

controls <- c(-4, -1, 1, 2, 5, 8, 10, 13)
cases <- c(-2, 0, 3, 4, 6, 7, 9, 11, 12, 14, 15, 24)
binary <- data.frame(target = rep(0:1, c(length(controls), length(cases))),
                     marker = c(controls, cases))
index <- seq_len(16)
continuous <- data.frame(target = -3*index + 2*(index %% 4), marker = index)

welch_p <- function(cases, controls) {
  stats::t.test(cases, controls, alternative = "two.sided", var.equal = FALSE)$p.value
}
pair_auc <- function(cases, controls) {
  mean(outer(cases, controls, ">")) + 0.5 * mean(outer(cases, controls, "=="))
}

# Fractional sampling uses separate proportions, in control/case order.
set.seed(128)
sampled_controls <- sample(controls, 4)
sampled_cases <- sample(cases, 9)
set.seed(128)
fractional <- calf_fractional(binary, 1, controlProportion = 0.5, caseProportion = 0.75)
stopifnot(inherits(fractional, "calf"), identical(fractional$selection$Marker, "marker"),
          isTRUE(all.equal(fractional$finalBest, welch_p(sampled_cases, sampled_controls))))

# Exact-count sampling must use the requested numbers even when the groups differ in size.
set.seed(208)
sampled_controls <- sample(controls, 3)
sampled_cases <- sample(cases, 7)
set.seed(208)
exact <- calf_exact_binary_subset(binary, 1, nCase = 7, nControl = 3)
stopifnot(inherits(exact, "calf_exact_binary_subset"),
          isTRUE(all.equal(exact$finalBest, welch_p(sampled_cases, sampled_controls))),
          identical(exact$proportion, c(control = 3/8, case = 7/12)),
          inherits(exact$rocPlot, "ggplot"), is.null(exact$multiple))
too_many <- tryCatch(calf_exact_binary_subset(binary, 1, nCase = 13, nControl = 3),
                     error = identity)
stopifnot(inherits(too_many, "error"), grepl("exceed", conditionMessage(too_many)))

# Recompute the expected correlation for each random subset independently.
set.seed(418)
expected_cor <- replicate(4, {
  rows <- sample.int(nrow(continuous), 8)
  cor(-continuous$marker[rows], continuous$target[rows])
})
set.seed(418)
subset_fit <- calf_subset(continuous, 1, 0.5, "nonbinary", times = 4, optimize = "corr")
stopifnot(inherits(subset_fit, "calf_subset"), subset_fit$selection$Weight == -1,
          isTRUE(all.equal(subset_fit$finalBest, expected_cor)),
          identical(as.character(subset_fit$multiple$Marker), "marker"),
          subset_fit$multiple$Frequency == 4, is.null(subset_fit$aucHist))

# The randomization distribution and the empirical p-value both have an external reference.
set.seed(600)
permutation_p <- replicate(5, {
  label <- sample(binary$target)
  welch_p(binary$marker[label == 1], binary$marker[label == 0])
})
observed_p <- welch_p(cases, controls)
set.seed(600)
randomized <- calf_randomize(binary, 1, "binary", times = 5, optimize = "pval")
stopifnot(inherits(randomized, "calf_randomize"), inherits(randomized$aucHist, "ggplot"),
          is.null(randomized$rocPlot), isTRUE(all.equal(randomized$finalBest, permutation_p)),
          isTRUE(all.equal(randomized$observedMetric, observed_p)),
          randomized$empiricalPValue == (1 + sum(permutation_p < observed_p)) / 6)

# Reconstruct the scores from the exported train/test rows. The marker uniquely
# identifies each subject, so we can also recover their labels across the split.
check_binary_cv <- function(permute, metric) {
  out <- tempfile("calf-cv-")
  dir.create(out)
  on.exit(unlink(out, recursive = TRUE))
  set.seed(76)
  labels <- if (permute) sample(binary$target) else binary$target
  set.seed(76)
  run <- if (permute) perm_target_cv.calf else cv.calf
  result <- run(binary, 1, 0.625, 1, "binary", metric, outputPath = out)
  train <- read.csv(file.path(out, "binaryKept.csv"))
  test <- read.csv(file.path(out, "binaryUnkept.csv"))
  combined <- rbind(train, test)
  stopifnot(nrow(combined) == nrow(binary), !anyDuplicated(combined$marker),
            setequal(combined$marker, binary$marker),
            all(combined$target[match(binary$marker, combined$marker)] == labels),
            sum(train$target == 0) == 5, sum(train$target == 1) == 8)

  train_cases <- train$marker[train$target == 1]
  train_controls <- train$marker[train$target == 0]
  raw_auc <- pair_auc(train_cases, train_controls)
  direction <- if (raw_auc < 0.5) -1 else 1
  train_auc <- max(raw_auc, 1 - raw_auc)
  test_auc <- pair_auc(direction * test$marker[test$target == 1],
                       direction * test$marker[test$target == 0])
  held <- attr(result, "heldout")
  training <- attr(result, "training")
  # Both of these fixed splits have informative training markers.
  stopifnot(result[1, "Number Selected"] == 1, result[1, "marker"] == direction,
            isTRUE(all.equal(training$AUC, train_auc)),
            isTRUE(all.equal(unname(result[1, "AUC"]), test_auc)),
            held$direction == 1, isTRUE(all.equal(held$AUC, test_auc)))
  expected_metric <- train_auc
  if (metric == "pval") {
    expected_metric <- welch_p(train_cases, train_controls)
    test_p <- welch_p(test$marker[test$target == 1], test$marker[test$target == 0])
    saved_p <- scan(file.path(out, "pvalUnkeptList.txt"), quiet = TRUE)
    stopifnot(isTRUE(all.equal(training$pval, expected_metric)),
              isTRUE(all.equal(unname(result[1, "pval"]), test_p)),
              isTRUE(all.equal(held$pval, test_p)), isTRUE(all.equal(saved_p, test_p)))
  }
  saved <- read.csv(file.path(out, "binary.csv"), check.names = FALSE)
  saved_train <- scan(file.path(out, paste0(metric, "KeptList.txt")), quiet = TRUE)
  saved_test <- scan(file.path(out, "AUCUnkeptList.txt"), quiet = TRUE)
  stopifnot(identical(names(saved), colnames(result)),
            isTRUE(all.equal(as.numeric(saved[1, ]), as.numeric(result[1, ]))),
            isTRUE(all.equal(saved_train, expected_metric)), isTRUE(all.equal(saved_test, test_auc)))
}
for (permute in c(FALSE, TRUE)) {
  for (metric in c("pval", "auc")) check_binary_cv(permute, metric)
}

# Check the shared CV engine's continuous branch against both sides of each split.
set.seed(717)
expected <- replicate(3, {
  keep <- sample.int(nrow(continuous), 8)
  c(train = cor(-continuous$marker[keep], continuous$target[keep]),
    held = cor(-continuous$marker[-keep], continuous$target[-keep]))
})
set.seed(717)
cv <- CALF:::calf_cv(continuous, limit = 1, proportion = 0.5, times = 3,
                     targetVector = "nonbinary", optimize = "corr",
                     outputPath = NULL, permute = FALSE)
stopifnot(all(cv[, "marker"] == -1), all(cv[, "Number Selected"] == 1),
          isTRUE(all.equal(cv[, "corr"], expected["held", ])),
          isTRUE(all.equal(attr(cv, "training")$corr, expected["train", ])),
          isTRUE(all.equal(attr(cv, "heldout")$corr, expected["held", ])))
