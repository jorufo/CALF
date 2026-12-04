validate_times <- function(times) {
  if (length(times) != 1L || !is.numeric(times) || !is.finite(times) ||
      times < 1L || times != floor(times))
    stop("CALF ERROR: times must be a positive integer.")
}

calf_marker_frequencies <- function(selections) {
  markers <- do.call(rbind, selections)
  if (!nrow(markers))
    return(data.frame(Marker = character(), Weight = numeric(), Frequency = integer()))
  counts <- as.data.frame(table(Marker = markers$Marker, Weight = markers$Weight),
                          responseName = "Frequency", stringsAsFactors = FALSE)
  counts <- counts[counts$Frequency > 0L, , drop = FALSE]
  counts$Weight <- as.numeric(counts$Weight)
  counts <- counts[order(-counts$Frequency, counts$Marker, -counts$Weight), , drop = FALSE]
  rownames(counts) <- NULL
  counts
}

calf_replicates <- function(times, optimize, fit_once) {
  validate_times(times)
  selections <- vector("list", times)
  finalBest <- aucs <- logPValues <- numeric(times)
  for (i in seq_len(times)) {
    fit <- fit_once()
    selections[[i]] <- fit$selection
    finalBest[i] <- fit$finalBest
    if (!is.null(fit$auc)) aucs[i] <- fit$auc
    if (!is.null(fit$logPValue)) logPValues[i] <- fit$logPValue
  }

  auc <- if (is.null(fit$auc)) numeric() else aucs
  multiple <- aucHist <- NULL
  if (times > 1L) {
    multiple <- calf_marker_frequencies(selections)
    if (!is.null(fit$auc)) {
      auc <- data.frame(AUC = aucs)
      AUC <- NULL
      aucHist <- ggplot(auc, aes(AUC)) + geom_histogram() +
        ylab("Count") + xlab("AUC") + scale_x_continuous() + theme_bw()
    }
  }
  list(selection = fit$selection, multiple = multiple, auc = auc,
       targetVec = fit$targetVec, aucHist = aucHist, times = times,
       finalBest = finalBest, rocPlot = if (times == 1L) fit$rocPlot,
       optimize = optimize, logPValue = if (!is.null(fit$logPValue)) logPValues)
}

validate_cv_inputs <- function(data, limit, proportion, times, targetVector, optimize, outputPath) {
  if (nrow(data) < 6L)
    stop("CALF ERROR: CV requires at least six rows.")
  if (length(limit) != 1L || !is.finite(limit) || limit != as.integer(limit) ||
      limit < 1L || limit > ncol(data) - 1L)
    stop("CALF ERROR: limit must be an integer between 1 and the number of markers.")
  validate_times(times)
  if (length(proportion) != 1L || !is.finite(proportion) || proportion <= 0 || proportion >= 1)
    stop("CALF ERROR: proportion must be strictly between zero and one.")
  if (length(targetVector) != 1L || !targetVector %in% c("binary", "nonbinary"))
    stop("CALF ERROR: targetVector must be 'binary' or 'nonbinary'.")
  allowed <- if (targetVector == "binary") c("pval", "auc") else "corr"
  if (length(optimize) != 1L || !optimize %in% allowed)
    stop(paste("CALF ERROR: optimize must be one of", paste(allowed, collapse = ", ")))
  if (targetVector == "binary") {
    if (anyNA(data[, 1]) || !all(data[, 1] %in% c(0, 1)))
      stop("CALF ERROR: binary target must contain only 0 and 1.")
    group_sizes <- c(sum(data[, 1] == 0), sum(data[, 1] == 1))
    kept <- round(group_sizes * proportion)
    if (any(kept < 2L) || any(group_sizes - kept < 2L))
      stop("CALF ERROR: proportion must leave at least two controls and cases in both sets.")
  } else {
    kept <- round(nrow(data) * proportion)
    if (kept < 3L || nrow(data) - kept < 3L)
      stop("CALF ERROR: proportion must leave at least three rows in both sets.")
  }
  if (!is.null(outputPath) &&
      (length(outputPath) != 1L || !dir.exists(outputPath)))
    stop("CALF ERROR: outputPath must be an existing directory.")
  invisible(TRUE)
}



#'@title calf
#'@description Coarse Approximation Linear Function
#'@param data Matrix or data frame. First column must contain case/control dummy coded variable (if targetVector = "binary"). Otherwise, first column must contain real number vector corresponding to selection variable (if targetVector = "nonbinary"). All other columns contain relevant markers.
#'@param nMarkers Maximum number of markers to include in creation of sum.
#'@param targetVector Indicate "binary" for target vector with two options (e.g., case/control). Indicate "nonbinary" for target vector with real numbers.
#'@param optimize Criteria to optimize, "pval" or "auc", (if targetVector = "binary") or "corr" (if targetVector = "nonbinary").  Defaults to "pval".
#'@param verbose Logical. Indicate TRUE to print activity at each iteration to console. Defaults to FALSE.
#'@return A fitted model with the following components.
#' \describe{
#'   \item{\code{selection}}{Markers in selection order and their weights.
#'   For binary fits, sum the predictors multiplied by these weights to reproduce
#'   the score used for the ROC curve.}
#'   \item{\code{markerIndex}}{One-based predictor positions in selection order.
#'   The response column is excluded when numbering predictors.}
#'   \item{\code{finalBest}}{Training AUC, two-sided Welch p-value, or Pearson
#'   correlation, according to the criterion.}
#'   \item{\code{logPValue}}{Natural log of the Welch p-value, available for
#'   p-value fits even when the ordinary probability rounds to zero.}
#'   \item{\code{auc}, \code{rocPlot}}{Training AUC and ROC curve for binary fits.}
#'   \item{\code{aucDirection}}{One for binary fits. The returned weights
#'   already include the training orientation.}
#'   \item{\code{searchDirection}}{Multiply the returned binary weights by this
#'   sign to recover the original greedy search weights.}
#' }
#'@examples
#'calf(data = CaseControl, nMarkers = 6, targetVector = "binary", optimize = "pval")
#'@export
calf <- function(data,
                 nMarkers,
                 targetVector,
                 optimize = "pval",
                 verbose = FALSE){
  calf_internal(data,
                nMarkers,
                proportion = NULL,
                randomize  = FALSE,
                targetVector = targetVector,
                times      = 1,
                optimize = optimize,
                verbose = verbose)
}



#'@title calf_fractional
#'@description Randomly selects from binary input provided to data parameter while ensuring the requested proportions of case and control variables are used and runs Coarse Approximation Linear Function.
#'@param data Matrix or data frame. Must be binary data such that the first column must contain case/control dummy coded variable, as function is only approprite for binary data.
#'@param nMarkers Maximum number of markers to include in creation of sum.
#'@param controlProportion Proportion of control samples to use, default is .8.
#'@param caseProportion Proportion of case samples to use, default is .8.
#'@param optimize Criteria to optimize, "pval" or "auc".  Defaults to "pval".
#'@param verbose Logical. Indicate TRUE to print activity at each iteration to console. Defaults to FALSE.
#'@return A data frame containing the chosen markers and their assigned weight (-1 or 1)
#'@return The optimal AUC or pval for the classification.
#'@return rocPlot. A plot object from ggplot2 for the receiver operating curve.
#'@examples
#'calf_fractional(data = CaseControl, nMarkers = 6,
#'                controlProportion = .8, caseProportion = .4)
#'@export
calf_fractional <- function(data,
                     nMarkers,
				             controlProportion = .8,
				             caseProportion = .8,
                     optimize = "pval",
                     verbose = FALSE){
  
     calf_internal(data,
                   nMarkers,
                   proportion = c(controlProportion,caseProportion),
                   randomize  = FALSE,
                   targetVector = "binary",
                   times      = 1,
                   optimize = optimize,
                   verbose = verbose)
}
				


#'@title calf_randomize
#'@description Fit CALF repeatedly after permuting the entire response vector.
#'@param data Numeric matrix or data frame with the response in the first column and markers in the remaining columns.
#'@param nMarkers Maximum number of markers to include in creation of sum.
#'@param targetVector Indicate "binary" for target vector with two options (e.g., case/control). Indicate "nonbinary" for target vector with real numbers.
#'@param times Numeric. Indicates the number of replications to run with randomization.
#'@param optimize Criteria to optimize if targetVector = "binary." Indicate "pval" to optimize the p-value corresponding to the t-test distinguishing case and control. Indicate "auc" to optimize the AUC.
#'@param verbose Logical. Indicate TRUE to print activity at each iteration to console. Defaults to FALSE.
#'@return A data frame containing the chosen markers and their assigned weight (-1 or 1)
#'@return The optimal AUC, pval, or correlation for the classification.
#'@return aucHist A histogram of the AUCs across replications, if applicable.
#'@return \code{observedMetric} is the score from the original outcomes. \code{empiricalPValue}
#' is (E + 1) / (times + 1), where E counts shuffled fits with a strictly smaller Welch
#' p-value or a strictly larger AUC or correlation. A tied score does not count as superior.
#' For Welch fits, \code{observedLogPValue} is the natural log of the original p-value.
#'@return For repeated fits, \code{multiple} contains a row for each selected
#' marker and weight combination, with its selection frequency. Summing over
#' the two signs gives the total number of selections for a marker.
#' For Welch fits, \code{logPValue} gives one natural-log p-value per replication.
#'@examples
#'calf_randomize(data = CaseControl, nMarkers = 6, targetVector = "binary", times = 5)
#'@export
calf_randomize <- function(data, nMarkers, targetVector, times = 1,
                           optimize = "pval", verbose = FALSE) {
  fit_once <- function() {
    calf_internal(data, nMarkers, randomize = TRUE, times = 1L,
                  targetVector = targetVector, optimize = optimize, verbose = verbose)
  }
  est <- calf_replicates(times, optimize, fit_once)
  observed <- tryCatch(calf(data, nMarkers, targetVector, optimize),
                       error = function(e) {
                         warning("Could not score the unpermuted data: ",
                                 conditionMessage(e), call. = FALSE)
                         NULL
                       })
  est$observedMetric <- if (is.null(observed)) NA_real_ else observed$finalBest
  if (!is.null(est$logPValue)) {
    est$observedLogPValue <- if (is.null(observed)) NA_real_ else observed$logPValue
    better <- est$logPValue < est$observedLogPValue
  } else {
    better <- est$finalBest > est$observedMetric
  }
  est$empiricalPValue <- (1 + sum(better)) / (1 + times)
  est$randomize <- TRUE
  est$verbose <- verbose
  class(est) <- "calf_randomize"
  est
}

#'@title calf_subset
#'@description Runs Coarse Approximation Linear Function on a random subset of the data provided, resulting in the same proportion applied to case and control, when applicable.
#'@param data Matrix or data frame. First column must contain case/control dummy coded variable (if targetVector = "binary"). Otherwise, first column must contain real number vector corresponding to selection variable (if targetVector = "nonbinary"). All other columns contain relevant markers.
#'@param nMarkers Maximum number of markers to include in creation of sum.
#'@param proportion Numeric. A value between 0 and 1 indicating the proportion of cases and controls to use in analysis (if targetVector = "binary"). If targetVector = "nonbinary", this is just a proportion of the full sample. Used to evaluate robustness of solution. Defaults to 0.8.
#'@param targetVector Indicate "binary" for target vector with two options (e.g., case/control). Indicate "nonbinary" for target vector with real numbers.
#'@param times Numeric. Indicates the number of replications to run with randomization.
#'@param optimize Criteria to optimize if targetVector = "binary." Indicate "pval" to optimize the p-value corresponding to the t-test distinguishing case and control. Indicate "auc" to optimize the AUC.
#'@param verbose Logical. Indicate TRUE to print activity at each iteration to console. Defaults to FALSE.
#'@return A data frame containing the chosen markers and their assigned weight (-1 or 1)
#'@return The optimal AUC, pval, or correlation for the classification. If multiple replications are requested, a data.frame containing all optimized values across all replications is returned.
#'@return aucHist A histogram of the AUCs across replications, if applicable.
#'@return For repeated fits, \code{multiple} contains a row for each selected
#' marker and weight combination, with its selection frequency. Summing over
#' the two signs gives the total number of selections for a marker.
#' For Welch fits, \code{logPValue} gives one natural-log p-value per replication.
#'@examples
#'calf_subset(data = CaseControl, nMarkers = 6, targetVector = "binary", times = 5)
#'@export

calf_subset <- function(data, nMarkers, proportion = .8, targetVector, times = 1,
                        optimize = "pval", verbose = FALSE) {
  fit_once <- function() {
    calf_internal(data, nMarkers, proportion = proportion, times = 1L,
                  targetVector = targetVector, optimize = optimize, verbose = verbose)
  }
  est <- calf_replicates(times, optimize, fit_once)
  est$proportion <- proportion
  class(est) <- "calf_subset"
  est
}

#'@title calf_exact_binary_subset
#'@description Runs Coarse Approximation Linear Function on a random subset of binary data provided, with the ability to precisely control the number of case and control data used.
#'@param data Matrix or data frame. First column must contain case/control dummy coded variable.
#'@param nMarkers Maximum number of markers to include in creation of sum.
#'@param nCase Numeric. A value indicating the number of case data to use.
#'@param nControl Numeric. A value indicating the number of control data to use.
#'@param times Numeric. Indicates the number of replications to run with randomization.
#'@param optimize Criteria to optimize.  Indicate "pval" to optimize the p-value corresponding to the t-test distinguishing case and control. Indicate "auc" to optimize the AUC.
#'@param verbose Logical. Indicate TRUE to print activity at each iteration to console. Defaults to FALSE.
#'@return A data frame containing the chosen markers and their assigned weight (-1 or 1)
#'@return The optimal AUC or pval for the classification. If multiple replications are requested, a data.frame containing all optimized values across all replications is returned.
#'@return aucHist A histogram of the AUCs across replications, if applicable.
#'@return For repeated fits, \code{multiple} contains a row for each selected
#' marker and weight combination, with its selection frequency. Summing over
#' the two signs gives the total number of selections for a marker.
#' For Welch fits, \code{logPValue} gives one natural-log p-value per replication.
#' \code{proportion} contains the sampled fractions named control and case.
#'@examples
#'calf_exact_binary_subset(data = CaseControl, nMarkers = 6,
#'                       nCase = 5, nControl = 8, times = 5)
#'@export
calf_exact_binary_subset <- function(data, nMarkers, nCase, nControl, times = 1,
                                     optimize = "pval", verbose = FALSE) {
  if (length(nCase) != 1L || length(nControl) != 1L ||
      !is.finite(nCase) || !is.finite(nControl) ||
      nCase != floor(nCase) || nControl != floor(nControl) ||
      nCase < 2L || nControl < 2L)
    stop("CALF ERROR: nCase and nControl must be integers of at least two.")
  data <- calf_numeric_data(data)
  if (!all(data[[1L]] %in% c(0, 1)))
    stop("CALF ERROR: Binary targets must contain only zero and one.")
  controls <- which(data[[1L]] == 0)
  cases <- which(data[[1L]] == 1)
  if (nControl > length(controls) || nCase > length(cases))
    stop("CALF ERROR: Requested cases or controls exceed available observations.")
  fit_once <- function() {
    keep <- c(sample(controls, nControl), sample(cases, nCase))
    calf_internal(data[keep, , drop = FALSE], nMarkers, proportion = 1,
                  times = 1L, targetVector = "binary", optimize = optimize, verbose = verbose)
  }
  est <- calf_replicates(times, optimize, fit_once)
  est$proportion <- c(control = nControl / length(controls), case = nCase / length(cases))
  class(est) <- "calf_exact_binary_subset"
  est
}

#'@title cv.calf
#'@description Fit CALF on repeated random training subsets and score each complementary subset.
#'@param data Matrix or data frame. First column must contain case/control dummy coded variable (if targetVector = "binary"). Otherwise, first column must contain real number vector corresponding to selection variable (if targetVector = "nonbinary"). All other columns contain relevant markers.
#'@param limit Maximum number of markers to include in creation of sum.
#'@param proportion Numeric. A value between 0 and 1 indicating the proportion of cases and controls to use in analysis (if targetVector = "binary") or proportion of the full sample (if targetVector = "nonbinary"). Defaults to 0.8.
#'@param times Numeric. Indicates the number of replications to run with randomization.
#'@param targetVector Indicate "binary" for target vector with two options (e.g., case/control). Indicate "nonbinary" for target vector with real numbers.
#'@param optimize Use "pval" or "auc" for a binary target and "corr" for a nonbinary target.
#'@param outputPath An existing directory for optional output. The default writes no files.
#' The binary.csv or nonbinary.csv file contains the returned matrix. The Kept
#' and Unkept CSV files contain the final split. For each binary run the files
#' aucKeptList.txt and AUCUnkeptList.txt give the training and held-out AUCs.
#' Welch runs also write pvalKeptList.txt and pvalUnkeptList.txt. Continuous
#' runs write corrKeptList.txt and corrUnkeptList.txt.
#'@return A numeric matrix with one row per split. Its columns give the number
#' of selected markers, the held-out AUC and/or Welch p-value or Pearson
#' correlation, and the training-derived weights in original predictor order.
#' A held-out AUC can be below 0.5. The data frames \code{attr(result, "training")}
#' and \code{attr(result, "heldout")} give the metrics for each side of every
#' split. Both include \code{logPValue} for Welch fits. The held-out binary
#' \code{direction} multiplier is 1 because the weights include the training
#' orientation. An undefined held-out Welch test or correlation gives \code{NA}.
#'@examples
#'\dontrun{
#'cv.calf(data = CaseControl, limit = 5, times = 100, targetVector = 'binary')
#'}
#'@export
cv.calf <- function(data, limit, proportion = .8, times, targetVector,
                    optimize = "pval", outputPath = NULL) {
  calf_cv(data, limit, proportion, times, targetVector, optimize, outputPath,
          permute = FALSE)
}

#'@title perm_target_cv.calf
#'@description On each replication, shuffle the entire original outcome vector before drawing
#' the training and held-out subsets. Stratify binary splits using the shuffled labels.
#' Both subsets use the outcomes from that same permutation.
#'@param data Matrix or data frame. First column must contain case/control dummy coded variable (if targetVector = "binary"). Otherwise, first column must contain real number vector corresponding to selection variable (if targetVector = "nonbinary"). All other columns contain relevant markers.
#'@param limit Maximum number of markers to include in creation of sum.
#'@param proportion Numeric. A value between 0 and 1 indicating the proportion of cases and controls to use in analysis (if targetVector = "binary") or proportion of the full sample (if targetVector = "nonbinary"). Defaults to 0.8.
#'@param times Numeric. Indicates the number of replications to run with randomization.
#'@param targetVector Indicate "binary" for target vector with two options (e.g., case/control). Indicate "nonbinary" for target vector with real numbers.
#'@param optimize Use "pval" or "auc" for a binary target and "corr" for a nonbinary target.
#'@param outputPath An existing directory for optional output. The default writes no files.
#' The binary.csv or nonbinary.csv file contains the returned matrix. The Kept
#' and Unkept CSV files contain the final split. For each binary run the files
#' aucKeptList.txt and AUCUnkeptList.txt give the training and held-out AUCs.
#' Welch runs also write pvalKeptList.txt and pvalUnkeptList.txt. Continuous
#' runs write corrKeptList.txt and corrUnkeptList.txt.
#'@return A numeric matrix with one row per split. Its columns give the number
#' of selected markers, the held-out AUC and/or Welch p-value or Pearson
#' correlation, and the training-derived weights in original predictor order.
#' A held-out AUC can be below 0.5. The data frames \code{attr(result, "training")}
#' and \code{attr(result, "heldout")} give the metrics for each side of every
#' split. Both include \code{logPValue} for Welch fits. The held-out binary
#' \code{direction} multiplier is 1 because the weights include the training
#' orientation. An undefined held-out Welch test or correlation gives \code{NA}.
#'@examples
#'\dontrun{
#'perm_target_cv.calf(data = CaseControl, limit = 5, times = 100, targetVector = 'binary')
#'}
#'@export
perm_target_cv.calf <- function(data, limit, proportion = .8, times, targetVector,
                    optimize = "pval", outputPath = NULL) {
  calf_cv(data, limit, proportion, times, targetVector, optimize, outputPath,
          permute = TRUE)
}

calf_cv <- function(data, limit, proportion, times, targetVector, optimize,
                    outputPath, permute) {
  data <- calf_numeric_data(data)
  validate_cv_inputs(data, limit, proportion, times, targetVector, optimize, outputPath)
  binary <- targetVector == "binary"
  pval <- optimize == "pval"
  originalTarget <- data[[1L]]
  metrics <- if (!binary) "corr" else if (pval) c("AUC", "pval") else "AUC"
  header <- c("Number Selected", metrics, names(data)[-1L])
  results <- matrix(0, times, length(header), dimnames = list(NULL, header))
  metricCount <- 1L + length(metrics)
  trainingMetrics <- as.data.frame(matrix(NA_real_, times, length(metrics),
                                          dimnames = list(NULL, metrics)))
  if (pval) trainingMetrics$logPValue <- NA_real_
  heldout <- trainingMetrics
  if (binary) heldout$direction <- integer(times)

  for (i in seq_len(times)) {
    if (permute) {
      # Each null experiment starts by relabelling the entire original sample.
      data[[1L]] <- sample(originalTarget)
    }
    if (binary) {
      controls <- which(data[[1L]] == 0)
      cases <- which(data[[1L]] == 1)
      keepCtrl <- sample(controls, round(length(controls) * proportion))
      keepCase <- sample(cases, round(length(cases) * proportion))
      keep <- c(keepCtrl, keepCase)
      hold <- c(setdiff(controls, keepCtrl), setdiff(cases, keepCase))
    } else {
      keep <- sample.int(nrow(data), round(nrow(data) * proportion))
      hold <- setdiff(seq_len(nrow(data)), keep)
    }

    training <- data[keep, , drop = FALSE]
    testing <- data[hold, , drop = FALSE]
    fit <- calf_internal(training, limit, times = 1L, targetVector = targetVector,
                         optimize = optimize)
    columns <- fit$markerIndex
    weights <- fit$selection$Weight
    results[i, 1L] <- length(columns)
    trainingMetrics[[1L]][i] <- if (binary) fit$auc else fit$finalBest
    if (pval) {
      trainingMetrics$pval[i] <- fit$finalBest
      trainingMetrics$logPValue[i] <- fit$logPValue
    }
    results[i, metricCount + columns] <- weights

    # Apply the same ordered sum to the held-out predictors by column position.
    scores <- numeric(nrow(testing))
    for (k in seq_along(columns))
      scores <- scores + weights[k] * testing[[1L + columns[k]]]
    if (binary) {
      heldout$direction[i] <- fit$aucDirection
      isCase <- testing[[1L]] == 1
      heldout$AUC[i] <- compute.auc(scores[isCase], scores[!isCase], directional = TRUE)
      if (pval) {
        heldout$logPValue[i] <- calf_welch_log_p(scores[isCase], scores[!isCase])
        heldout$pval[i] <- exp(heldout$logPValue[i])
      }
    } else {
      heldout$corr[i] <- suppressWarnings(cor(scores, testing[[1L]]))
    }
  }
  results[, 1L + seq_along(metrics)] <- as.matrix(heldout[metrics])

  if (!is.null(outputPath)) {
    fwrite(training, file.path(outputPath, paste0(targetVector, "Kept.csv")))
    fwrite(testing, file.path(outputPath, paste0(targetVector, "Unkept.csv")))
    fwrite(as.data.frame(results, optional = TRUE),
           file.path(outputPath, paste0(targetVector, ".csv")))
    for (metric in metrics) {
      writeLines(sprintf("%.17g", trainingMetrics[[metric]]),
                 file.path(outputPath, paste0(tolower(metric), "KeptList.txt")))
      writeLines(sprintf("%.17g", heldout[[metric]]),
                 file.path(outputPath, paste0(metric, "UnkeptList.txt")))
    }
  }
  attr(results, "heldout") <- heldout
  attr(results, "training") <- trainingMetrics
  results
}

calf_metric_label <- function(x) {
  if (x$targetVec == "nonbinary") "corr" else if (x$optimize == "auc") "AUC" else "pval"
}

#'@title write.calf
#'@description Write the selected markers and their weights, followed by the fitted metric.
#'@param x A CALF fit.
#'@param filename The output filename.
#'@export
write.calf <- function(x, filename) {
  con <- file(filename, open = "wt")
  on.exit(close(con))
  write.table(x$selection, file = con, sep = ",", row.names = FALSE, qmethod = "double")
  writeLines("", con)
  write.table(data.frame(metric = calf_metric_label(x), value = x$finalBest),
              file = con, sep = ",", row.names = FALSE, col.names = FALSE, qmethod = "double")
}

write_calf_replicates <- function(x, filename) {
  con <- file(filename, open = "wt")
  on.exit(close(con))
  write.table(x$selection, file = con, sep = ",", row.names = FALSE, qmethod = "double")
  if (!is.null(x$multiple)) {
    writeLines("", con)
    write.table(x$multiple, file = con, sep = ",", row.names = FALSE, qmethod = "double")
  }
  writeLines("", con)
  metrics <- data.frame(value = x$finalBest)
  names(metrics) <- calf_metric_label(x)
  write.table(metrics, file = con, sep = ",", row.names = FALSE, qmethod = "double")
}

#'@title write.calf_randomize
#'@description Write the last selection, selection frequencies for repeated fits,
#' and the fitted metric for each replication as separate CSV tables.
#'@param x A CALF randomization result.
#'@param filename The output filename.
#'@export
write.calf_randomize <- function(x, filename) {
  write_calf_replicates(x, filename)
}

#'@title write.calf_subset
#'@description Write the last selection, selection frequencies for repeated fits,
#' and the fitted metric for each replication as separate CSV tables.
#'@param x A CALF subset result.
#'@param filename The output filename.
#'@export
write.calf_subset <- function(x, filename) {
  write_calf_replicates(x, filename)
}
