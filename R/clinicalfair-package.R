#' @title clinicalfair: Algorithmic Fairness Assessment for Clinical
#'   Prediction Models
#'
#' @description
#' Assesses the fairness of a clinical prediction model from its
#' predicted probabilities, the observed outcomes and the group labels,
#' without access to the model itself. [fairness_metrics()] computes
#' performance metrics for each group and compares each group with a
#' reference group by ratios and differences, with bootstrap percentile
#' intervals from resampling within each group.
#' [calibration_metrics()] assesses calibration by group, and
#' [intersectional_fairness()] does the same as [fairness_metrics()]
#' for groups defined by several attributes. [threshold_optimize()]
#' searches a grid for group-specific decision thresholds that bring
#' the true and false positive rates, or the selection rates, of the
#' groups toward the rates pooled over all groups at the thresholds
#' supplied. [fairness_report()] flags the ratios outside the band from
#' 0.8 to 1.25, and the plots show the metrics, the receiver operating
#' characteristic curves and the calibration curves by group.
#'
#' @importFrom rlang .data %||%
#' @importFrom stats quantile median setNames predict
#' @importFrom ggplot2 autoplot
#' @keywords internal
"_PACKAGE"

#' @return See the specific method documentation.
#' @export
ggplot2::autoplot

