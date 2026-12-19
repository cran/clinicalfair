#' Plot calibration curves by group
#'
#' Assesses whether predicted probabilities match observed event
#' rates within each protected group.
#'
#' @param data A [fairness_data] object.
#' @param n_bins Number of calibration bins. Default 10.
#' @param binning How the bins are cut. `"equal_width"` (default) cuts
#'   \eqn{[0, 1]} into `n_bins` bins of equal width, whatever the
#'   number of records in each. `"quantile"` cuts each group at the
#'   quantiles of its own predicted probabilities, at the equally
#'   spaced probabilities `0, 1 / n_bins, ..., 1`, so that the bins
#'   hold about the same number of records. The quantiles are those of
#'   type 7, the default of [stats::quantile()]. Either way a bin
#'   includes its upper limit, and the lowest bin its lower limit too.
#' @param ci Logical; if `TRUE`, draw a Wilson score interval for the
#'   observed share in every bin. Default `FALSE`.
#' @param ci_level Confidence level of those intervals. Default 0.95.
#'   Used only when `ci = TRUE`.
#'
#' @return A ggplot object. Its data has one row per bin drawn, with
#'   the columns `group`, `bin_mid` (the mean predicted probability in
#'   the bin), `observed_rate`, `n`, and, with `ci = TRUE`,
#'   `rate_lower` and `rate_upper`.
#'
#' @details
#' A bin with fewer than two records is not drawn, and a message names
#' each group that loses records in this way, with their number.
#' Quantile bins hold fewer than two records once `n_bins` is above
#' about half the size of a group. With equal-width bins the number of
#' records per bin follows the distribution of the predicted
#' probabilities, so bins in a sparsely covered part of the scale rest
#' on few records. With quantile bins the counts are about
#' equal and the bins are narrow where records are dense; records that
#' share a predicted probability fall in one bin, so tied predictions
#' leave fewer bins than `n_bins`, down to a single bin for a group
#' whose predictions are all equal.
#'
#' The observed share in a bin is a proportion of the records that
#' fall in it, so it moves a long way on a handful of events. A small
#' group leaves few records per bin whichever rule is used, and its
#' curve is noisy as a result; `ci = TRUE` shows how much. The Wilson
#' interval is computed from the count of events and the count of
#' records in the bin, so it covers the sampling error within that bin
#' and not the choice of bins.
#'
#' @references
#' Wilson EB (1927). Probable inference, the law of succession, and
#' statistical inference. \emph{Journal of the American Statistical
#' Association}, 22(158):209--212. \doi{10.1080/01621459.1927.10502953}
#'
#' @concept calibration
#' @concept calibration curve
#' @concept Wilson score interval
#' @concept subgroup performance
#'
#' @examples
#' \donttest{
#' data(compas_sim)
#' fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
#'                     compas_sim$race)
#' plot_calibration(fd)
#'
#' # Bins of equal count, with an interval for each observed share
#' plot_calibration(fd, n_bins = 5, binning = "quantile", ci = TRUE)
#' }
#'
#' @export
plot_calibration <- function(data, n_bins = 10L,
                             binning = c("equal_width", "quantile"),
                             ci = FALSE, ci_level = 0.95) {
  if (!inherits(data, "fairness_data"))
    cli::cli_abort("{.arg data} must be a {.cls fairness_data} object.")
  .check_count(n_bins, "n_bins")
  binning <- match.arg(binning)
  if (!is.logical(ci) || length(ci) != 1L || is.na(ci))
    cli::cli_abort("{.arg ci} must be {.code TRUE} or {.code FALSE}.")
  if (ci) .check_unit_scalar(ci_level, "ci_level", open = TRUE)

  rows <- list()
  # the event counts are kept alongside: reading them back from the
  # rate would be a division and a multiplication away from a whole
  # number, and the interval is built from counts
  events <- integer()
  left_out <- character()
  for (grp in data$groups) {
    idx <- data$protected == grp
    pred <- data$predictions[idx]
    lab  <- data$labels[idx]
    breaks <- .calibration_breaks(pred, n_bins, binning)
    bins <- if (length(breaks) < 2L) {
      # the quantiles of equal predictions are one value, which cut()
      # cannot use: the records form one bin, as with equal widths
      factor(rep("all", length(pred)))
    } else {
      cut(pred, breaks, include.lowest = TRUE)
    }
    n_out <- 0L
    for (b in levels(bins)) {
      b_idx <- bins == b
      if (sum(b_idx) < 2) {
        n_out <- n_out + sum(b_idx)
        next
      }
      events <- c(events, sum(lab[b_idx]))
      rows <- c(rows, list(tibble::tibble(
        group         = grp,
        bin_mid       = mean(pred[b_idx]),
        observed_rate = mean(lab[b_idx]),
        n             = sum(b_idx)
      )))
    }
    if (n_out > 0L) {
      left_out <- c(left_out, sprintf("%s: %d of %d records left out.",
                                      grp, n_out, length(pred)))
    }
  }
  if (length(rows) == 0L)
    cli::cli_abort("No calibration bin holds 2 or more records.")
  if (length(left_out) > 0L) {
    # braces in a group name would otherwise be read as cli markup
    left_out <- gsub("([{}])", "\\1\\1", left_out)
    cli::cli_inform(c(
      "Bins with fewer than 2 records are not drawn.",
      stats::setNames(left_out, rep("i", length(left_out)))
    ))
  }
  cal_df <- dplyr::bind_rows(rows)
  if (ci) {
    limits <- .wilson_interval(events, cal_df$n, ci_level)
    cal_df$rate_lower <- limits$lower
    cal_df$rate_upper <- limits$upper
  }

  p <- ggplot2::ggplot(cal_df, ggplot2::aes(
    x = .data$bin_mid, y = .data$observed_rate, colour = .data$group
  )) +
    ggplot2::geom_abline(linetype = "dashed", colour = "gray50")
  if (ci) {
    # drawn before the curve so that the points stay readable
    p <- p + ggplot2::geom_linerange(
      ggplot2::aes(ymin = .data$rate_lower, ymax = .data$rate_upper),
      linewidth = 0.4, alpha = 0.7, show.legend = FALSE
    )
  }
  p +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(size = .data$n), alpha = 0.7) +
    ggplot2::scale_size_continuous(range = c(1, 5), guide = "none") +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "Predicted probability", y = "Observed rate",
                  colour = "Group") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

#' Bin edges for one group's predicted probabilities
#'
#' Equal width over the whole scale, or the group's own quantiles.
#' Repeated quantiles, as tied predictions give, are kept once.
#' @noRd
.calibration_breaks <- function(pred, n_bins, binning) {
  probs <- seq(0, 1, length.out = n_bins + 1L)
  if (binning == "equal_width") return(probs)
  unique(stats::quantile(pred, probs = probs, names = FALSE))
}

#' Wilson score interval for a binomial proportion
#'
#' Solves \eqn{|p - \hat{p}| = z \sqrt{p (1 - p) / n}} for \eqn{p},
#' which keeps the limits inside \eqn{[0, 1]} and gives an interval of
#' positive width when no event or every record is an event. `x` is the
#' number of events and `n` the number of records; both may be vectors.
#' @noRd
.wilson_interval <- function(x, n, level = 0.95) {
  z <- stats::qnorm(1 - (1 - level) / 2)
  centre <- (x + z^2 / 2) / (n + z^2)
  half <- z / (n + z^2) * sqrt(x * (n - x) / n + z^2 / 4)
  # with no event the lower limit is 0, and with all events the upper
  # limit is 1, exactly; the subtraction and the addition leave a
  # rounding error of either sign there
  list(lower = ifelse(x == 0, 0, centre - half),
       upper = ifelse(x == n, 1, centre + half))
}


#' Compute intersectional fairness metrics
#'
#' Evaluates fairness across combinations of multiple protected
#' attributes (e.g., race x sex), revealing disparities hidden by
#' single-attribute analysis.
#'
#' @param predictions Numeric vector of predicted probabilities.
#' @param labels Binary integer vector of true outcomes.
#' @param ... Two or more named vectors of protected attributes.
#'   Names become the attribute labels.
#' @param threshold Decision threshold. Default 0.5.
#' @param min_group_size Minimum number of observations required per
#'   intersectional group. Groups below this threshold are dropped
#'   with a warning. Default 10.
#' @param reference_group Name of the intersectional group to compare
#'   the others with, written as the attribute values joined by
#'   `" x "` in the order of the attributes, for example
#'   `"Black x Female"`. If `NULL` (default), the group with the
#'   highest selection rate among those kept is used.
#' @param metrics Character vector of metrics, passed to
#'   [fairness_metrics()]. The default is the same seven metrics;
#'   `"npv"`, `"fnr"`, `"specificity"` and `"net_benefit"` are computed
#'   on request.
#' @param ci,n_boot,ci_level,adjust,seed Passed to
#'   [fairness_metrics()]: bootstrap intervals for each group's value
#'   and for its ratio and difference to the reference group, their
#'   level, the adjustment for the number of comparisons, and the seed.
#'
#' @return A `fairness_metrics` object with intersectional groups.
#'   Groups with fewer than `min_group_size` observations are excluded.
#'
#' @details
#' The default reference group is chosen from the data: it is the
#' group with the highest selection rate at the threshold, and the
#' first of them in sorted order when several share that rate.
#' Group size plays no part in the choice, so a group only just above
#' `min_group_size` can become the reference. Every ratio and
#' difference then rests on that group's few records; a rate of 0 or 1
#' is common in a small group and leaves the ratios without a value or
#' at an extreme one. Name the reference with `reference_group` to
#' avoid this, and use `ci = TRUE` to see how much the comparisons can
#' vary. With many groups the number of comparisons grows quickly;
#' `adjust = "bonferroni"` accounts for it.
#'
#' @references
#' Buolamwini J, Gebru T (2018). Gender Shades: Intersectional
#' Accuracy Disparities in Commercial Gender Classification.
#' \emph{Conference on Fairness, Accountability and Transparency}.
#'
#' @concept algorithmic fairness
#' @concept intersectional subgroups
#' @concept subgroup performance
#' @concept bootstrap confidence intervals
#'
#' @examples
#' set.seed(42)
#' n <- 400
#' intersectional_fairness(
#'   predictions = runif(n),
#'   labels = rbinom(n, 1, 0.3),
#'   race = sample(c("White", "Black"), n, replace = TRUE),
#'   sex = sample(c("Male", "Female"), n, replace = TRUE)
#' )
#'
#' # A named reference group, with intervals for the comparisons
#' intersectional_fairness(
#'   predictions = runif(n),
#'   labels = rbinom(n, 1, 0.3),
#'   race = sample(c("White", "Black"), n, replace = TRUE),
#'   sex = sample(c("Male", "Female"), n, replace = TRUE),
#'   reference_group = "White x Male",
#'   ci = TRUE, n_boot = 500, seed = 1
#' )
#'
#' @export
intersectional_fairness <- function(predictions, labels, ...,
                                    threshold = 0.5,
                                    min_group_size = 10L,
                                    reference_group = NULL,
                                    metrics = c("selection_rate", "tpr",
                                                "fpr", "ppv", "accuracy",
                                                "auc", "brier"),
                                    ci = FALSE,
                                    n_boot = 2000L,
                                    ci_level = 0.95,
                                    adjust = c("none", "bonferroni"),
                                    seed = NULL) {
  attrs <- list(...)
  if (length(attrs) < 2)
    cli::cli_abort("Provide at least 2 protected attributes.")
  # paste() would recycle short attributes and turn NA into a group "NA"
  n <- length(predictions)
  if (any(lengths(attrs) != n))
    cli::cli_abort(paste(
      "Each protected attribute must have the same length as",
      "{.arg predictions} ({n})."
    ))
  if (any(vapply(attrs, function(a) anyNA(a) || anyNA(as.character(a)),
                 logical(1))))
    cli::cli_abort(paste(
      "NA values not allowed in the protected attributes.",
      "Remove or impute first."
    ))
  .check_count(min_group_size, "min_group_size", min = 0L)

  # Create intersectional group labels
  combined <- do.call(paste, c(attrs, sep = " x "))

  # Check group sizes and filter small groups
  group_counts <- table(combined)
  small_groups <- names(group_counts[group_counts < min_group_size])

  if (length(small_groups) > 0) {
    keep <- !combined %in% small_groups
    n_dropped <- sum(!keep)
    cli::cli_warn(c(
      "Dropping {length(small_groups)} group(s) with fewer than \\
       {min_group_size} observations ({n_dropped} obs removed):",
      "*" = "{.val {small_groups}}"
    ))
    predictions <- predictions[keep]
    labels <- labels[keep]
    combined <- combined[keep]
  }

  remaining_groups <- length(unique(combined))
  if (remaining_groups < 2)
    cli::cli_abort(paste0(
      "After filtering small groups, only {remaining_groups} group(s) remain. ",
      "Need at least 2. Lower {.arg min_group_size} or provide more data."))

  if (is.character(reference_group) && length(reference_group) == 1L &&
      reference_group %in% small_groups) {
    cli::cli_abort(c(
      "Reference group {.val {reference_group}} was dropped.",
      "i" = paste("It has fewer than {.arg min_group_size} =",
                  "{min_group_size} observations.")
    ))
  }

  fd <- fairness_data(predictions, labels, combined,
                      threshold = threshold,
                      reference_group = reference_group)
  fairness_metrics(fd, metrics = metrics, ci = ci, n_boot = n_boot,
                   ci_level = ci_level, adjust = adjust, seed = seed)
}
