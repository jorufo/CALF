#' @importFrom stats cor pt t.test
#' @importFrom utils write.table
#' @importFrom data.table fwrite
#' @import ggplot2
#' @keywords calf
#' @details Supply a numeric response in the first column and predictors in input order.
#' Prepare and normalize the measurements before fitting. Binary responses use 0 for
#' controls and 1 for cases. Use z-scores for continuous responses to reproduce the published examples.
#' At each step CALF tries the remaining columns in order. Each weight can be +1 or -1.
#' It retains the first best candidate and stops when adding a marker cannot improve the
#' criterion or the marker limit is reached. If all valid first candidates tie the
#' starting value (p-value 1, AUC 0.5 or correlation score 0), it selects no markers.
#' An exact copy or sign-reversed copy of a selected predictor is excluded. Distinct
#' predictors remain eligible.
#' Binary fits use a two-sided Welch p-value or the larger of the two AUC orientations.
#' The binary search starts with weight +1 and compares Welch p-values on the log
#' scale. After selection it orients all weights together so a higher score favors
#' cases by training AUC. A tied training AUC of 0.5 keeps the original signs.
#' Continuous fits maximize Pearson correlation. Cross-validation uses the training
#' weights directly and returns metrics measured on the held-out data.
#' @references Jeffries CD et al. (2022). A greedy regression algorithm with coarse
#' weights offers novel advantages. Scientific Reports 12, 5440.
#' \doi{10.1038/s41598-022-09415-2}
"_PACKAGE"
