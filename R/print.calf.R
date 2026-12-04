print_calf_fit <- function(x) {
  print.data.frame(x$selection, row.names = FALSE)
  if (x$targetVec == "binary") {
    cat("\nAUC:", x$auc)
    if (x$optimize == "pval") cat("\nFinal p-value:", x$finalBest)
  } else {
    cat("\nFinal Correlation:", x$finalBest)
  }
  cat("\n")
  invisible(x)
}

print_calf_replicates <- function(x, heading) {
  cat(heading, "Output Across", x$times,
      if (x$times == 1L) "Replication:" else "Replications:", "\n\n")
  if (x$times == 1L) return(print_calf_fit(x))
  print.data.frame(x$multiple, row.names = FALSE)
  if (x$targetVec == "binary") {
    metrics <- as.data.frame(x$auc)
    names(metrics) <- "AUC"
    if (x$optimize == "pval") metrics[["p-value"]] <- x$finalBest
    print.data.frame(metrics, row.names = FALSE)
  } else {
    cat("\nFinal Correlations:\n", round(x$finalBest, digits = 4), "\n")
  }
  invisible(x)
}

#'@method print calf
#'@export
print.calf <- function(x, ...) {
  if (isTRUE(x$randomize)) cat("Randomized Output:\n\n")
  if (!is.null(x$proportion)) cat("Proportion of Data:", x$proportion, "\n\n")
  print_calf_fit(x)
}

#'@method print calf_randomize
#'@export
print.calf_randomize <- function(x, ...) {
  print_calf_replicates(x, "Randomized")
}

#'@method print calf_subset
#'@export
print.calf_subset <- function(x, ...) {
  print_calf_replicates(x, paste("Proportion =", paste(x$proportion, collapse = ", ")))
}

#'@method print calf_exact_binary_subset
#'@export
print.calf_exact_binary_subset <- function(x, ...) {
  if (all(c("control", "case") %in% names(x$proportion))) {
    heading <- paste("Proportion of controls =", format(x$proportion[["control"]]),
                     "and cases =", format(x$proportion[["case"]]))
  } else {
    heading <- paste("Proportion =", paste(x$proportion, collapse = ", "))
  }
  print_calf_replicates(x, heading)
}
