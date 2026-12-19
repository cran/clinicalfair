#' Plot fairness metrics disparity
#'
#' Draws each group's value of every metric as a bar, one panel per
#' metric, with the reference group named in the caption.
#'
#' @param object A `fairness_metrics` object.
#' @param type Plot type. `"disparity"` is the default and the only
#'   type this method draws. A `fairness_metrics` object holds the
#'   metric values and not the records, so ROC and calibration curves
#'   cannot be drawn from it: `"roc"` and `"calibration"` are an error
#'   that points to [plot_roc()] and [plot_calibration()], which take
#'   the [fairness_data] object.
#' @param ... Additional arguments (unused).
#'
#' @return A ggplot object.
#'
#' @details
#' The bars show the `value` column. Ratios, differences and intervals
#' are not drawn. Values that are not estimable have no bar and are
#' counted in the caption.
#'
#' @concept algorithmic fairness
#' @concept subgroup performance
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' fd <- fairness_data(
#'   predictions = c(runif(100, 0.2, 0.8), runif(100, 0.3, 0.9)),
#'   labels = c(rbinom(100, 1, 0.3), rbinom(100, 1, 0.5)),
#'   protected_attr = rep(c("A", "B"), each = 100)
#' )
#' fm <- fairness_metrics(fd)
#' autoplot(fm)
#' }
#'
#' @export
autoplot.fairness_metrics <- function(object, type = "disparity", ...) {
  type <- .match_plot_type(type)
  # curves need the records, which a fairness_metrics object does not hold
  curve_fn <- c(roc = "plot_roc", calibration = "plot_calibration")
  if (type %in% names(curve_fn)) {
    cli::cli_abort(c(
      "{.arg type} = {.val {type}} cannot be drawn from the metrics.",
      "i" = paste("Use {.fn {curve_fn[[type]]}} with a",
                  "{.cls fairness_data} object.")
    ))
  }
  .plot_disparity(object)
}

# The three values `type` took in 0.1.1, matched as match.arg() matched
# them there: NULL and the full set stand for the first, and a value may
# be shortened as long as it fits only one of them.
#' @noRd
.match_plot_type <- function(type, call = rlang::caller_env()) {
  choices <- c("disparity", "roc", "calibration")
  if (is.null(type) || identical(type, choices)) {
    return(choices[[1]])
  }
  one_string <- is.character(type) && length(type) == 1L && !is.na(type)
  found <- if (one_string) pmatch(type, choices) else NA_integer_
  if (is.na(found)) {
    given <- if (is.atomic(type) && length(type) > 0L) {
      "Not a plot type: {.val {type}}."
    } else {
      "Not a plot type: {.obj_type_friendly {type}}."
    }
    cli::cli_abort(c("{.arg type} must be {.val disparity}.", "x" = given),
                   call = call)
  }
  choices[[found]]
}

#' @noRd
.plot_disparity <- function(fm) {
  ref <- attr(fm, "reference_group")
  caption <- paste("Reference group:", ref)

  # Bars are drawn for estimable values only; the rest are counted in
  # the caption so that a missing bar is not read as a zero.
  n_missing <- sum(is.na(fm$value))
  if (n_missing == nrow(fm)) {
    cli::cli_abort("None of the metric values is estimable; nothing to plot.")
  }
  if (n_missing > 0) {
    fm <- fm[!is.na(fm$value), ]
    caption <- paste0(caption, "\n", n_missing,
                      " value(s) not estimable and not shown")
  }

  ggplot2::ggplot(fm, ggplot2::aes(
    x = .data$value, y = .data$group, fill = .data$group
  )) +
    ggplot2::geom_col(alpha = 0.8, width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", .data$value)),
                       hjust = -0.1, size = 3) +
    ggplot2::facet_wrap(~ .data$metric, scales = "free_x") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.3))) +
    ggplot2::labs(x = "Value", y = NULL, fill = "Group",
                  caption = caption) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom",
                   strip.text = ggplot2::element_text(face = "bold"))
}

#' Plot ROC curves by group
#'
#' Draws the empirical ROC curve of every group: the records of a group
#' are cut at each of its distinct predicted values, from the highest
#' down, and the false and true positive rates at those cuts are joined
#' in that order, starting at (0, 0).
#'
#' A group whose records all have the same outcome has no ROC curve.
#' It is left out with a warning, and if no group has both outcomes,
#' `plot_roc()` stops with an error.
#'
#' @param data A [fairness_data] object.
#'
#' @return A ggplot object.
#'
#' @details
#' The curve has one point per distinct predicted value in the group,
#' after the starting point (0, 0), and no point between two of them.
#' Records that share a predicted value are therefore cut together: a
#' value held by records of both outcomes gives a segment that rises
#' and moves right at once, which is the straight line between the two
#' cuts rather than a step. The area under the curve read off by the
#' trapezoid rule is then the AUC that [fairness_metrics()] reports,
#' which counts a tied pair as one half.
#'
#' The points are computed from one ordering of the predicted values
#' and the cumulative counts of positive and negative records, so the
#' cost is that of a sort.
#'
#' @concept ROC curve
#' @concept AUC
#' @concept subgroup performance
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' fd <- fairness_data(
#'   predictions = c(runif(100, 0.2, 0.8), runif(100, 0.3, 0.9)),
#'   labels = c(rbinom(100, 1, 0.3), rbinom(100, 1, 0.5)),
#'   protected_attr = rep(c("A", "B"), each = 100)
#' )
#' plot_roc(fd)
#' }
#'
#' @export
plot_roc <- function(data) {
  if (!inherits(data, "fairness_data"))
    cli::cli_abort("{.arg data} must be a {.cls fairness_data} object.")

  roc_rows <- list()
  skipped <- character()
  for (grp in data$groups) {
    idx <- data$protected == grp
    pred <- data$predictions[idx]
    lab <- data$labels[idx]
    n_pos <- sum(lab == 1L)
    n_neg <- sum(lab == 0L)
    if (n_pos == 0L || n_neg == 0L) {
      skipped <- c(skipped, grp)
      next
    }
    points <- .roc_points(pred, lab, n_pos, n_neg)
    roc_rows <- c(roc_rows, list(tibble::tibble(
      group = grp, fpr = points$fpr, tpr = points$tpr
    )))
  }
  if (length(skipped) > 0) {
    cli::cli_warn(
      "No ROC curve for {.val {skipped}}: a single outcome class."
    )
  }
  if (length(roc_rows) == 0L)
    cli::cli_abort("No group has both outcome classes.")
  roc_df <- dplyr::bind_rows(roc_rows)

  ggplot2::ggplot(roc_df, ggplot2::aes(
    x = .data$fpr, y = .data$tpr, colour = .data$group
  )) +
    # geom_path() keeps the threshold order; geom_line() would sort by FPR
    ggplot2::geom_path(linewidth = 0.8) +
    ggplot2::geom_abline(linetype = "dashed", colour = "gray50") +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "False Positive Rate", y = "True Positive Rate",
                  colour = "Group") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

#' Points of the empirical ROC curve of one group
#'
#' One point per distinct predicted value, in order of decreasing cut,
#' after the starting point (0, 0). The records are ordered once and the
#' rates are read off the cumulative counts of positive and negative
#' records at the end of each run of equal predicted values, so the cost
#' is one sort rather than one pass per cut.
#'
#' `n_pos` and `n_neg` are the numbers of positive and of negative
#' records in the group, both of which the caller has checked to be
#' above zero.
#' @noRd
.roc_points <- function(pred, lab, n_pos, n_neg) {
  ord <- order(pred, decreasing = TRUE)
  sorted <- pred[ord]
  positive <- lab[ord] == 1L
  # the last record of a run of equal predicted values is the cut at
  # that value: every record at or above it is selected there
  last <- c(sorted[-length(sorted)] != sorted[-1L], TRUE)
  list(
    fpr = c(0, cumsum(!positive)[last] / n_neg),
    tpr = c(0, cumsum(positive)[last] / n_pos)
  )
}

#' Generate a fairness summary report
#'
#' Screens the ratio of each group's metric to the reference group
#' against the band \eqn{[0.8, 1.25]} and flags the ratios outside it.
#' With intervals each comparison is also classified by where the whole
#' interval of its ratio lies; the flags stay those of the ratios.
#'
#' @param data A [fairness_data] object.
#' @param metrics A [fairness_metrics] object with at least one row for
#'   a group other than the reference group. If `NULL`, computed
#'   automatically. If it holds the limits `ratio_lower` and
#'   `ratio_upper`, as returned by `fairness_metrics(ci = TRUE)`, the
#'   report classifies them in `$comparisons`.
#' @param ci Logical; if `TRUE` and `metrics` is `NULL`, the metrics
#'   are computed with bootstrap intervals and the comparisons are
#'   classified by them. With `metrics` supplied, `ci = TRUE` is an
#'   error unless it holds the limits. Default `FALSE`.
#' @param n_boot,ci_level,adjust,seed Passed to [fairness_metrics()]
#'   when `metrics` is `NULL`. They matter only with `ci = TRUE`.
#'
#' @return A `fairness_report` (list) with `$summary`, `$flags`,
#'   `$recommendation`, `$reference_group` and `$not_assessed`, and
#'   with `$comparisons` when the metrics hold intervals.
#'
#'   `$flags` holds the comparisons whose ratio to the reference group
#'   is outside \eqn{[0.8, 1.25]}, with or without intervals. For
#'   selection rate the recommendation says how many of these ratios
#'   are below 0.8 and how many above 1.25; for the other metrics, how
#'   many are outside the band. It then says, for each kind of metric
#'   flagged, what the metric depends on and where to look next (see
#'   Details).
#'
#'   With intervals, `$comparisons` (`group`, `metric`, `ratio`,
#'   `ratio_lower`, `ratio_upper`, `classification`, `reason`) holds
#'   every comparison that has a ratio, classified by its limits:
#'   * `"outside"`: the whole interval is below 0.8 or above 1.25;
#'   * `"within"`: the whole interval lies in \eqn{[0.8, 1.25]};
#'   * `"inconclusive"`: the interval crosses a band limit, so the data
#'     do not settle on which side of it the ratio is.
#'
#'   A ratio without limits has `classification` `NA`, and `reason`
#'   says why: the `ci_reason` of [fairness_metrics()] when it gives
#'   one, otherwise "ratio has no interval". The classification does
#'   not change `$flags`: a flagged ratio can be inconclusive, and the
#'   recommendation adds how many intervals fall in each class.
#'
#'   `$not_assessed` (`group`, `metric`, `reason`) holds the
#'   comparisons with no ratio: the metric is not estimable in one or
#'   both of the two groups, or the reference value is zero (for net
#'   benefit, zero or negative). When the group's value is zero too,
#'   the reason is "both values are zero". These comparisons are
#'   neither flagged nor cleared, and the recommendation says how many
#'   there are.
#'
#' @details
#' The report is a screen of ratios. When nothing is flagged it says
#' that no ratio is outside the band, which is not a statement that
#' the model is fair: differences that leave the ratios inside the
#' band, and calibration (see [calibration_metrics()]), are not
#' covered.
#'
#' A ratio or interval limit within a relative tolerance of
#' `sqrt(.Machine$double.eps)` of 0.8 or 1.25 counts as at that band
#' limit, and so as inside the band, because a ratio that equals a band
#' limit, such as that of 4/7 to 5/7, can be computed as slightly
#' outside it.
#'
#' The band is a screening convention. For selection rates its lower
#' limit comes from the four-fifths rule of the Uniform Guidelines on
#' Employee Selection Procedures (1978) of the United States, 29 CFR
#' 1607.4(D), which compares the rate of each group with the highest
#' rate of the groups. The band applies the rule only when the
#' reference group has the highest selection rate, as it has by
#' default. Against a reference group named in [fairness_data()], a
#' group whose rate is below four-fifths of the highest rate may not be
#' flagged: with selection rates of 0.50, 0.41 and 0.33 in the groups
#' A, B and C and the reference group B, the ratios are 1.220 and 0.805
#' and nothing is flagged, although the rate of C is 0.66 times that of
#' A. The upper limit, 1.25 = 1 / 0.8, applies the rule the other way
#' round, to a reference group whose rate is below four-fifths of that
#' of the group compared. For the other metrics no comparable source
#' exists, and the band only marks ratios worth a closer look.
#'
#' The recommendation adds one sentence for each kind of metric
#' flagged. Selection rate, TPR, FPR, FNR and specificity change with
#' the threshold, which [threshold_optimize()] can set for each group;
#' [calibration_metrics()] shows whether a group needs recalibration
#' instead. PPV and NPV also depend on how common the outcome is in each
#' group, and accuracy depends on it as well as on the threshold. AUC
#' and the Brier score do not change with the threshold. Net benefit
#' depends on discrimination, calibration, the threshold and how common
#' the outcome is.
#'
#' A ratio is flagged whatever the size of the groups, so a flag in a
#' small group may be noise and the absence of one carries little
#' weight. The classification of the intervals takes the group sizes
#' into account, and small groups mostly end up as inconclusive. When
#' several comparisons are classified at once, `adjust = "bonferroni"`
#' widens the intervals accordingly.
#'
#' Unless `reference_group` is named in [fairness_data()], the
#' reference is the group with the highest selection rate in these
#' data, and the intervals do not allow for that choice. Every
#' selection-rate ratio to it is then at most 1, even when the true
#' ratios are all 1, and comparisons are classified as `"outside"`
#' more often than against a reference fixed in advance. Name
#' `reference_group` when the comparison group is known before the
#' data are seen, and use `adjust = "bonferroni"` when many
#' comparisons are classified.
#'
#' A percentile interval cannot express the uncertainty of a group
#' whose bootstrap replicates are all equal, which happens when its
#' estimate is 0 or 1: none of 7 negative records selected gives a
#' false positive rate of 0 in every replicate. [fairness_metrics()]
#' leaves out the limits of such a comparison, with the reason in
#' `ci_reason`, and the comparison is not classified.
#'
#' @concept algorithmic fairness
#' @concept four-fifths rule
#' @concept bootstrap confidence intervals
#'
#' @examples
#' set.seed(42)
#' fd <- fairness_data(
#'   predictions = c(runif(100, 0.2, 0.8), runif(100, 0.3, 0.9)),
#'   labels = c(rbinom(100, 1, 0.3), rbinom(100, 1, 0.5)),
#'   protected_attr = rep(c("A", "B"), each = 100)
#' )
#' fairness_report(fd)
#'
#' # With bootstrap intervals for the ratios, classified in $comparisons
#' fairness_report(fd, ci = TRUE, n_boot = 1000, seed = 1)
#'
#' @export
fairness_report <- function(data, metrics = NULL, ci = FALSE,
                            n_boot = 2000L, ci_level = 0.95,
                            adjust = c("none", "bonferroni"), seed = NULL) {
  if (!is.logical(ci) || length(ci) != 1L || is.na(ci))
    cli::cli_abort("{.arg ci} must be {.code TRUE} or {.code FALSE}.")
  if (is.null(metrics)) {
    metrics <- fairness_metrics(data, ci = ci, n_boot = n_boot,
                                ci_level = ci_level, adjust = adjust,
                                seed = seed)
  }
  if (!inherits(metrics, "fairness_metrics") ||
      is.null(attr(metrics, "reference_group")) ||
      !all(c("group", "metric", "value", "ratio") %in% names(metrics))) {
    cli::cli_abort(paste(
      "{.arg metrics} must be a {.cls fairness_metrics} object with its",
      "reference group and the {.field group}, {.field metric},",
      "{.field value} and {.field ratio} columns, as returned by",
      "{.fn fairness_metrics}."
    ))
  }
  has_limits <- all(c("ratio_lower", "ratio_upper") %in% names(metrics))
  if (ci && !has_limits) {
    cli::cli_abort(c(
      "{.arg metrics} holds no intervals for the ratios.",
      "i" = paste(
        "Compute it with {.code fairness_metrics(ci = TRUE)}, or leave",
        "{.arg metrics} out."
      )
    ))
  }
  ref <- attr(metrics, "reference_group")

  non_ref <- metrics[metrics$group != ref, ]
  if (nrow(non_ref) == 0L) {
    # with nothing to compare, the all-clear below would be wrong
    cli::cli_abort(paste(
      "{.arg metrics} holds no comparison with the reference group",
      "{.val {ref}}."
    ))
  }
  assessed <- !is.na(non_ref$ratio)

  # Flag ratios outside [0.8, 1.25]. Limits, when the metrics hold them,
  # are classified in $comparisons and do not change the flags.
  flags <- non_ref[assessed & .outside_band(non_ref$ratio), ]
  not_assessed <- .unassessed_comparisons(metrics, non_ref[!assessed, ], ref)

  n_flags <- nrow(flags)
  n_open <- nrow(not_assessed)
  # A flagged selection rate is described by its ratio: the four-fifths
  # rule compares with the highest rate, which is that of the reference
  # group only by default, and the interval of the ratio may not settle
  # on which side of the band it lies.
  rate <- flags$metric == "selection_rate"
  n_low <- sum(rate & .below_band(flags$ratio))
  n_high <- sum(rate) - n_low
  n_band <- n_flags - sum(rate)
  rate_text <- function(n, side) {
    paste0(n, " selection-rate ", .plural(n, "ratio", "ratios"),
           " to the reference group ", .plural(n, "is", "are"), " ", side,
           ".")
  }
  rec <- if (n_flags > 0) {
    paste(c(
      if (n_low > 0) rate_text(n_low, "below 0.8"),
      if (n_high > 0) rate_text(n_high, "above 1.25"),
      if (n_band > 0) paste0(
        n_band, " ", .plural(n_band, "ratio", "ratios"),
        " of other metrics to the reference group ",
        .plural(n_band, "is", "are"), " outside the [0.8, 1.25] band."
      ),
      .flag_advice(flags$metric)
    ), collapse = " ")
  } else if (n_open == 0) {
    # a ratio screen cannot show that the model is fair
    "No ratio outside [0.8, 1.25]: every ratio is within the band."
  } else {
    "No ratio outside [0.8, 1.25] among the comparisons that could be assessed."
  }
  if (n_open > 0) {
    rec <- paste0(rec, " ", n_open, " ",
                  .plural(n_open, "comparison could not be assessed and is",
                          "comparisons could not be assessed and are"),
                  " not cleared.")
  }

  out <- list(
    summary = metrics,
    flags   = flags,
    recommendation = rec,
    reference_group = ref,
    not_assessed = not_assessed
  )
  if (has_limits) {
    out$comparisons <- .classify_intervals(non_ref[assessed, ])
    out$recommendation <- paste(rec, .interval_summary(out$comparisons))
  }
  class(out) <- "fairness_report"
  out
}

# The band [0.8, 1.25] includes its limits, but a ratio that equals a
# limit in exact arithmetic can be computed as just outside it: 4/7 to
# 5/7 gives 0.7999999999999999. A ratio within this relative tolerance
# of a limit, the default tolerance of all.equal(), is taken to be at it.
.band_tolerance <- sqrt(.Machine$double.eps)

#' Whether a ratio is at a band limit, within the band tolerance
#' @noRd
.at_band_limit <- function(ratio, limit) {
  abs(ratio - limit) <= .band_tolerance * limit
}

#' Whether a ratio lies below the band, under its lower limit of 0.8
#'
#' A ratio at that limit, within the band tolerance, does not. NA stays
#' NA.
#' @noRd
.below_band <- function(ratio) ratio < 0.8 & !.at_band_limit(ratio, 0.8)

#' Whether a ratio lies above the band, over its upper limit of 1.25
#'
#' A ratio at that limit, within the band tolerance, does not. NA stays
#' NA.
#' @noRd
.above_band <- function(ratio) ratio > 1.25 & !.at_band_limit(ratio, 1.25)

#' Whether a ratio lies outside the band from 0.8 to 1.25
#' @noRd
.outside_band <- function(ratio) .below_band(ratio) | .above_band(ratio)

#' The text of a ratio, or of a limit of its interval, in a report
#'
#' Rounded to three decimals, unless that gives 0.8 or 1.25 for a value
#' that is not at that band limit within the band tolerance: shown as the
#' limit, a value just outside the band would contradict the text beside
#' it. Such a value is given to six significant digits, or to as many
#' more as it takes to tell it from the limit, up to 15. Inf and NA are
#' given as R prints them.
#' @noRd
.ratio_text <- function(x) {
  vapply(x, function(value) {
    if (!is.finite(value)) return(format(value))
    shown <- round(value, 3)
    if (shown %in% c(0.8, 1.25) && !.at_band_limit(value, shown)) {
      limit <- shown
      for (digits in 6:15) {
        shown <- signif(value, digits)
        if (shown != limit) break
      }
    }
    as.character(shown)
  }, character(1), USE.NAMES = FALSE)
}

#' Sentences on what the flagged metrics depend on
#'
#' One sentence for each kind of metric among `flagged`, in a fixed
#' order: rates at the decision threshold, predictive values, accuracy,
#' AUC, Brier score and net benefit.
#' @noRd
.flag_advice <- function(flagged) {
  flagged <- .metric_names[.metric_names %in% flagged]
  label <- c(selection_rate = "selection rate", tpr = "TPR", fpr = "FPR",
             fnr = "FNR", specificity = "specificity", ppv = "PPV",
             npv = "NPV")
  listed <- function(metrics) {
    words <- unname(label[metrics])
    if (length(words) == 1L) return(words)
    paste(paste(words[-length(words)], collapse = ", "), "and",
          words[length(words)])
  }
  rates <- intersect(flagged, c("selection_rate", "tpr", "fpr", "fnr",
                                "specificity"))
  values <- intersect(flagged, c("ppv", "npv"))
  c(
    if (length(rates) > 0) paste0(
      "Rates at the decision threshold (", listed(rates), ") change with ",
      "the threshold: threshold_optimize() searches a threshold for each ",
      "group, and calibration_metrics() shows whether a group needs ",
      "recalibration instead."
    ),
    if (length(values) > 0) paste0(
      "Predictive values (", listed(values), ") also depend on how common ",
      "the outcome is in each group; calibration_metrics() shows whether ",
      "the predicted risks match the observed outcomes."
    ),
    if ("accuracy" %in% flagged) paste(
      "Accuracy depends on how common the outcome is in each group as",
      "well as on the threshold; read it together with the TPR and FPR."
    ),
    if ("auc" %in% flagged) paste(
      "No threshold changes the AUC; in these data it is higher in one of",
      "the two groups compared than in the other."
    ),
    if ("brier" %in% flagged) paste(
      "The Brier score reflects calibration and discrimination, and how",
      "common the outcome is; no threshold changes it, and",
      "calibration_metrics() shows the calibration part."
    ),
    if ("net_benefit" %in% flagged) paste(
      "Net benefit depends on discrimination, calibration, the threshold",
      "and how common the outcome is."
    )
  )
}

#' Classify the ratio interval of each comparison that has a ratio
#'
#' `"outside"` (whole interval outside the band), `"within"` (whole
#' interval inside) or `"inconclusive"`; `NA` without limits, with the
#' reason in `reason`.
#' @noRd
.classify_intervals <- function(rows) {
  lower <- rows$ratio_lower
  upper <- rows$ratio_upper
  classed <- !is.na(lower) & !is.na(upper)
  classification <- ifelse(
    .below_band(upper) | .above_band(lower), "outside",
    ifelse(!.below_band(lower) & !.above_band(upper), "within",
           "inconclusive")
  )
  classification[!classed] <- NA_character_
  ci_reason <- rows[["ci_reason"]] %||% rep(NA_character_, nrow(rows))
  reason <- ifelse(classed, NA_character_,
                   ifelse(is.na(ci_reason), "ratio has no interval",
                          ci_reason))
  tibble::tibble(
    group = rows$group, metric = rows$metric, ratio = rows$ratio,
    ratio_lower = lower, ratio_upper = upper,
    classification = as.character(classification),
    reason = as.character(reason)
  )
}

#' The words for one or for any other number of things
#' @noRd
.plural <- function(n, one, many) if (n == 1) one else many

#' The sentence of the recommendation on the ratio intervals
#' @noRd
.interval_summary <- function(comparisons) {
  cls <- comparisons$classification
  n_none <- sum(is.na(cls))
  n_classed <- length(cls) - n_none
  n_outside <- sum(cls == "outside", na.rm = TRUE)
  n_open <- sum(cls == "inconclusive", na.rm = TRUE)
  n_within <- sum(cls == "within", na.rm = TRUE)
  text <- if (n_classed == 0L) {
    "No ratio interval could be compared with [0.8, 1.25]."
  } else {
    paste0(
      "Of the ", n_classed, " ratio ",
      .plural(n_classed, "interval", "intervals"), ", ",
      n_outside, " ", .plural(n_outside, "lies", "lie"),
      " wholly outside [0.8, 1.25], ",
      n_open, " ", .plural(n_open, "crosses a band limit and is",
                           "cross a band limit and are"),
      " inconclusive, and ",
      n_within, " ", .plural(n_within, "lies", "lie"), " wholly within it."
    )
  }
  if (n_none > 0) {
    text <- paste0(text, " ", n_none, " ",
                   .plural(n_none, "ratio has", "ratios have"),
                   " no interval.")
  }
  text
}

#' Why a comparison with the reference group has no ratio
#' @noRd
.unassessed_comparisons <- function(metrics, rows, ref) {
  ref_value <- metrics$value[metrics$group == ref]
  names(ref_value) <- metrics$metric[metrics$group == ref]
  ref_value <- ref_value[rows$metric]

  reason <- ifelse(
    is.na(rows$value),
    ifelse(is.na(ref_value), "not estimable in either group",
           "not estimable in this group"),
    ifelse(is.na(ref_value), "not estimable in the reference group",
           ifelse(ref_value < 0, "reference value is negative",
                  ifelse(rows$value == 0, "both values are zero",
                         "reference value is zero")))
  )
  tibble::tibble(group = rows$group, metric = rows$metric,
                 reason = as.character(unname(reason)))
}

#' @export
print.fairness_report <- function(x, ...) {
  cli::cli_h3("Fairness Report")
  cli::cli_text("Reference group: {.val {x$reference_group}}")
  open <- x$not_assessed
  cli::cli_text("")
  if (nrow(x$flags) > 0) {
    cli::cli_alert_warning("{nrow(x$flags)} disparity flag(s):")
    for (i in seq_len(nrow(x$flags))) {
      f <- x$flags[i, ]
      ratio <- .ratio_text(f$ratio)
      cli::cli_text("  {f$group} / {f$metric}: ratio = {ratio}")
    }
  } else if (NROW(open) == 0) {
    cli::cli_alert_success(
      "No disparities flagged (every ratio within [0.8, 1.25])."
    )
  } else {
    cli::cli_alert_info(
      "No disparities flagged among the assessed comparisons."
    )
  }
  if (NROW(open) > 0) {
    cli::cli_alert_warning("{nrow(open)} comparison(s) not assessed:")
    for (i in seq_len(nrow(open))) {
      cli::cli_text("  {open$group[i]} / {open$metric[i]}: {open$reason[i]}")
    }
  }
  if (!is.null(x$comparisons)) {
    .print_classified(x)
  }
  cli::cli_text("")
  # inserted as a value: as a template, braces in the text would be read
  # as cli markup
  cli::cli_text("{x$recommendation}")
  invisible(x)
}

#' Print the comparisons of a report by the classification of their
#' ratio intervals
#' @noRd
.print_classified <- function(x) {
  cmp <- x$comparisons
  cli::cli_text("")
  level <- attr(x$summary, "comparison_level")
  if (!is.null(level)) {
    shown <- format(signif(level, 5))
    m <- attr(x$summary, "n_comparisons")
    if (identical(attr(x$summary, "adjust"), "bonferroni")) {
      cli::cli_text(
        "Ratio intervals at level {shown} (Bonferroni, {m} comparison{?s})"
      )
    } else {
      cli::cli_text("Ratio intervals at level {shown}")
    }
  }

  show <- function(rows) {
    for (i in seq_len(nrow(rows))) {
      ratio <- .ratio_text(rows$ratio[i])
      limits <- paste0("[", .ratio_text(rows$ratio_lower[i]), ", ",
                       .ratio_text(rows$ratio_upper[i]), "]")
      cli::cli_text(paste0(
        "  {rows$group[i]} / {rows$metric[i]}: ",
        "ratio = {ratio} {limits}"
      ))
    }
  }
  outside <- cmp[cmp$classification %in% "outside", ]
  unsettled <- cmp[cmp$classification %in% "inconclusive", ]
  n_within <- sum(cmp$classification %in% "within")
  no_limits <- cmp[is.na(cmp$classification), ]
  if (nrow(outside) > 0) {
    cli::cli_alert_warning(paste0(
      "{nrow(outside)} comparison(s) outside [0.8, 1.25] ",
      "(whole interval outside):"
    ))
    show(outside)
  }
  if (nrow(unsettled) > 0) {
    cli::cli_alert_info(paste0(
      "{nrow(unsettled)} comparison(s) inconclusive ",
      "(interval crosses a band limit):"
    ))
    show(unsettled)
  }
  if (n_within > 0) {
    cli::cli_alert_success(paste0(
      "{n_within} comparison(s) within [0.8, 1.25] ",
      "(whole interval inside)."
    ))
  }
  if (nrow(no_limits) > 0) {
    cli::cli_alert_info("{nrow(no_limits)} ratio(s) without an interval:")
    for (i in seq_len(nrow(no_limits))) {
      ratio <- .ratio_text(no_limits$ratio[i])
      cli::cli_text(paste0(
        "  {no_limits$group[i]} / {no_limits$metric[i]}: ",
        "ratio = {ratio} ({no_limits$reason[i]})"
      ))
    }
  }
  if (nrow(cmp) == 0L) {
    cli::cli_alert_info("No comparison has a ratio interval.")
  }
  invisible(x)
}
