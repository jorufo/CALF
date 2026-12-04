calf_numeric_data <- function(data) {
  if (!is.data.frame(data) && !is.matrix(data))
    stop("CALF ERROR: data must be a matrix or data frame.")
  data <- as.data.frame(data)
  numeric_column <- function(x) is.numeric(x) && is.null(dim(x))
  if (ncol(data) < 2L || !all(vapply(data, numeric_column, logical(1))))
    stop("CALF ERROR: Supply a numeric target and at least one numeric marker.")
  if (!all(vapply(data, function(x) all(is.finite(x)), logical(1))))
    stop("CALF ERROR: Data must contain only finite, non-missing values.")
  data
}

# Rank counts give half credit to ties. During fitting either orientation is
# allowed. For validation, the caller has already applied the training direction.
compute.auc <- function(caseVar, ctrlVar, directional = FALSE) {
  nCase <- as.double(length(caseVar))
  pairs <- nCase * length(ctrlVar)
  ranks <- rank(c(caseVar, ctrlVar), ties.method = "average")
  wins <- sum(ranks[seq_along(caseVar)]) - nCase * (nCase + 1) / 2
  if (!directional) wins <- max(wins, pairs - wins)
  wins / pairs
}

# Compute the two-sided probability in log space. Welch degrees of freedom
# depend on the candidate, so the t statistic alone cannot rank predictors.
calf_welch_log_p <- function(caseVar, ctrlVar) {
  test <- tryCatch(suppressWarnings(t.test(caseVar, ctrlVar, alternative = "two.sided")),
                   error = function(e) NULL)
  if (is.null(test) || !is.finite(test$statistic) || !is.finite(test$parameter))
    return(NA_real_)
  logTail <- pt(-abs(unname(test$statistic)), df = unname(test$parameter), log.p = TRUE)
  min(0, log(2) + logTail)
}

# All three search scores increase with improvement.
calf_score <- function(target, values, targetVector, optimize) {
  if (targetVector == "nonbinary")
    return(suppressWarnings(cor(target, values)))
  caseVar <- values[target == 1]
  ctrlVar <- values[target == 0]
  if (optimize == "auc") return(compute.auc(caseVar, ctrlVar))
  -calf_welch_log_p(caseVar, ctrlVar)
}

calf_internal <- function(data, nMarkers, randomize = FALSE, proportion = NULL,
                          times, targetVector = "binary", optimize = "pval",
                          verbose = FALSE) {
  data <- calf_numeric_data(data)
  if (nrow(data) < 3L)
    stop("CALF ERROR: At least three observations are required.")
  if (length(nMarkers) != 1L || !is.numeric(nMarkers) || !is.finite(nMarkers) ||
      nMarkers != floor(nMarkers) || nMarkers < 1 || nMarkers >= ncol(data))
    stop("CALF ERROR: nMarkers must be an integer between 1 and the number of markers.")
  if (length(targetVector) != 1L || !targetVector %in% c("binary", "nonbinary"))
    stop("CALF ERROR: targetVector must be 'binary' or 'nonbinary'.")
  binary <- targetVector == "binary"
  if (binary && !all(data[[1L]] %in% c(0, 1)))
    stop("CALF ERROR: Binary targets must contain only zero and one.")
  if (binary && (length(optimize) != 1L || !optimize %in% c("pval", "auc")))
    stop("CALF ERROR: Binary optimize must be 'pval' or 'auc'.")
  if (!binary) optimize <- NULL

  if (randomize) data[[1L]] <- sample(data[[1L]])
  if (!is.null(proportion)) {
    if (length(proportion) < 1L || length(proportion) > 2L ||
        any(!is.finite(proportion)) || any(proportion <= 0 | proportion > 1) ||
        (!binary && length(proportion) != 1L))
      stop("CALF ERROR: Invalid sampling proportion.")
    if (binary) {
      controls <- which(data[[1L]] == 0)
      cases <- which(data[[1L]] == 1)
      kept <- round(c(length(controls), length(cases)) * proportion)
      if (any(kept < 2L))
        stop("CALF ERROR: At least two cases and controls must be retained.")
      rows <- c(sample(controls, kept[1L]), sample(cases, kept[2L]))
    } else {
      kept <- round(nrow(data) * proportion)
      if (kept < 3L)
        stop("CALF ERROR: At least three observations must be retained.")
      rows <- sample.int(nrow(data), kept)
    }
    data <- data[rows, , drop = FALSE]
  }

  target <- data[[1L]]
  if (binary && (sum(target == 0) < 2L || sum(target == 1) < 2L))
    stop("CALF ERROR: At least two cases and two controls are required.")
  markers <- data[-1L]
  available <- seq_along(markers)
  selected <- integer()
  weights <- numeric()
  scores <- numeric(length(target))
  pval <- binary && optimize == "pval"
  # The empty model has Welch p = 1, AUC = 0.5 or correlation score = 0.
  bestScore <- if (binary && !pval) 0.5 else 0
  metric <- if (!binary) "Correlation" else if (pval) "p value" else "AUC"

  for (step in seq_len(nMarkers)) {
    nextScore <- -Inf
    nextIndex <- 0L
    # The first binary weight is +1 by convention. Otherwise try both
    # signs within each original column so an exact tie goes to the first.
    signs <- if (binary && step == 1L) 1 else c(1, -1)
    for (j in available) {
      for (sign in signs) {
        candidate <- scores + sign * markers[[j]]
        value <- calf_score(target, candidate, targetVector, optimize)
        if (is.finite(value) && value > nextScore) {
          nextScore <- value
          nextIndex <- j
          nextWeight <- sign
        }
      }
    }
    if (nextIndex == 0L && step == 1L)
      stop("CALF ERROR: No marker has a valid optimization score.")
    if (nextScore <= bestScore) break
    selected <- c(selected, nextIndex)
    weights <- c(weights, nextWeight)
    chosen <- markers[[nextIndex]]
    scores <- scores + nextWeight * chosen
    bestScore <- nextScore
    if (verbose)
      cat("Selected:", names(markers)[nextIndex], metric, "=",
          if (pval) exp(-bestScore) else bestScore, "\n")
    if (step == nMarkers) break

    # Including the same measured predictor twice could give it weight 2.
    # With +/- weights an exact sign-reversed copy gives the same choices.
    opposite <- -as.double(chosen)
    equivalent <- vapply(markers[available], function(x) {
      all(x == chosen) || all(x == opposite)
    }, logical(1))
    available <- available[!equivalent]
    if (!length(available)) break
  }

  logPValue <- if (pval) -bestScore else NULL
  finalBest <- if (pval) exp(logPValue) else bestScore
  auc <- aucDirection <- searchDirection <- rocPlot <- NULL
  if (binary) {
    cases <- target == 1
    caseAuc <- compute.auc(scores[cases], scores[!cases], directional = TRUE)
    searchDirection <- if (caseAuc < 0.5) -1L else 1L
    weights <- searchDirection * weights
    scores <- searchDirection * scores
    # Older callers multiply the returned weights by aucDirection.
    # The returned weights now include the training orientation.
    aucDirection <- 1L
    auc <- compute.auc(scores[cases], scores[!cases], directional = TRUE)
    ord <- order(scores, decreasing = TRUE)
    lastOfTie <- !duplicated(scores[ord], fromLast = TRUE)
    rocData <- data.frame(
      x = c(0, cumsum(!cases[ord])[lastOfTie] / sum(!cases)),
      y = c(0, cumsum(cases[ord])[lastOfTie] / sum(cases))
    )
    x <- y <- NULL
    rocPlot <- ggplot(rocData, aes(x = x, y = y)) +
      geom_path(linewidth = 1) +
      geom_abline(intercept = 0, slope = 1, colour = "red", linewidth = 1.5) +
      scale_x_continuous(limits = c(0, 1)) +
      scale_y_continuous(limits = c(0, 1)) +
      theme_bw() +
      ylab("True Positive Rate (Sensitivity)") +
      xlab("False Positive Rate (1 - Specificity)")
  }
  finalMarkers <- data.frame(Marker = names(markers)[selected], Weight = weights,
                             stringsAsFactors = FALSE)
  est <- list(selection = finalMarkers, auc = auc, randomize = randomize,
              proportion = proportion, targetVec = targetVector, rocPlot = rocPlot,
              finalBest = finalBest, optimize = optimize, markerIndex = selected,
              aucDirection = aucDirection, searchDirection = searchDirection,
              logPValue = logPValue)
  class(est) <- "calf"
  est
}
