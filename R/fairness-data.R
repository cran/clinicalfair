#' Create a fairness evaluation data object
#'
#' Bundles predictions, labels, and protected attributes into a
#' standardized container for fairness analysis.
#'
#' @param predictions Numeric vector of predicted probabilities or
#'   risk scores (between 0 and 1). Values outside this range and
#'   non-finite values are an error.
#' @param labels True outcomes coded 0 and 1, with 1 the event. A
#'   numeric, integer or logical vector. A factor or character vector
#'   is accepted only if its values are `"0"` and `"1"`; it is then
#'   converted by value, never by the order of the factor levels. Other
#'   values, such as `"no"` and `"yes"`, are an error.
#' @param protected_attr Character or factor vector identifying the
#'   protected group membership (e.g., race, sex, age group).
#' @param threshold Decision threshold for converting probabilities
#'   to binary predictions. Either a single number between 0 and 1,
#'   used for every group, or a named numeric vector with one such
#'   number for every group, named by the group it applies to. A record
#'   with a prediction at or above the threshold of its own group is
#'   classified as positive. A group without a threshold is an error.
#'   Values named for groups that are not in the data are dropped with
#'   a message, so that thresholds chosen on records with more groups
#'   can be used on records that lack some of them. A single number may
#'   carry a name, such as the one `quantile()` gives, and is then used
#'   for every group; a single number named after a group is an error,
#'   because the other groups would have no threshold. Default 0.5.
#' @param reference_group Name of the group the other groups are
#'   compared with. If `NULL` (default), the group with the highest
#'   selection rate in these data is used; see Details, which advise
#'   naming the group instead.
#'
#' @return A `fairness_data` object (list) with standardized components:
#'   `predictions`, `labels` (integer 0/1), `protected`, `threshold`,
#'   `predicted_class`, `reference_group`, `groups`, `n`, `prevalence`.
#'   `threshold` is the single number that was given, or the named
#'   vector sorted into the order of `groups`.
#'
#' @details
#' **Reference group.** Every `ratio` and `difference` that
#' [fairness_metrics()], [calibration_metrics()] and
#' [fairness_report()] give is a comparison with the reference group.
#' With `reference_group = NULL` it is chosen from the data: the
#' selection rate of each group, the share of its records with a
#' prediction at or above the threshold of that group, is computed, and
#' the group with the highest rate is taken. When several groups share
#' the highest rate, the one whose name comes first in the sorted order
#' of the group names is taken. Nothing else enters the choice: not
#' the size of a group, not its outcomes, and not which group is
#' better or worse off.
#'
#' The choice therefore depends on the data and on the threshold.
#' Another sample, another threshold or other records of the same
#' groups can give another reference group, and with it other ratios
#' and differences. The reference chosen is stored in
#' `$reference_group` and printed with the object. It is not
#' necessarily the group that a study would call privileged: when a
#' positive prediction is adverse, as a flag for a higher risk of
#' re-offending is, the most-selected group is the one that carries
#' the adverse decision most often. In the simulated data `compas_sim`
#' the default reference at a threshold of 0.5 is `"Black"`.
#'
#' A ratio below 0.8 says only that the value of the metric is lower in
#' the compared group than in the reference group, by more than a
#' fifth. It says so in the same way whether a positive prediction is a
#' benefit (an offer of treatment or of a place in a care program) or a
#' harm (a flag, a denial), and whether a high value of the metric is
#' good (TPR, PPV) or bad (FPR, Brier score). The package does not know
#' which of these holds, and no function turns a ratio around on that
#' account. Against the default reference every selection-rate ratio is
#' at most 1, so a flag on selection rate is always a lower rate in the
#' compared group; which of the two groups this puts at a disadvantage
#' is for the reader to say. Set `reference_group` to the group that
#' the question at hand compares the others with, decided before the
#' data are seen, and state it with the results.
#'
#' **Thresholds by group.** A threshold that differs by group means
#' that two people with the same predicted risk are treated
#' differently because of the protected attribute, which is a legal
#' and ethical question and not only a statistical one. Thresholds
#' judged on the records they were chosen from, as those of
#' [threshold_optimize()] are, look better than they are; pass them
#' here with records the search did not see.
#'
#' @concept algorithmic fairness
#' @concept group fairness
#'
#' @examples
#' set.seed(42)
#' fd <- fairness_data(
#'   predictions = runif(200),
#'   labels = rbinom(200, 1, 0.3),
#'   protected_attr = sample(c("GroupA", "GroupB"), 200, replace = TRUE)
#' )
#' fd
#'
#' # A threshold for each group
#' fairness_data(
#'   predictions = runif(200),
#'   labels = rbinom(200, 1, 0.3),
#'   protected_attr = sample(c("GroupA", "GroupB"), 200, replace = TRUE),
#'   threshold = c(GroupA = 0.4, GroupB = 0.6)
#' )
#'
#' @export
fairness_data <- function(predictions, labels, protected_attr,
                          threshold = 0.5, reference_group = NULL) {

  if (!is.numeric(predictions))
    cli::cli_abort("{.arg predictions} must be numeric.")
  n <- length(predictions)
  if (length(labels) != n || length(protected_attr) != n)
    cli::cli_abort("All inputs must have the same length ({n}).")
  # as.character() also catches an NA factor level, as made by addNA();
  # is.na() itself is still needed for NaN, which becomes "NaN"
  if (any(is.na(predictions) | is.na(labels) | is.na(protected_attr) |
          is.na(as.character(protected_attr))))
    cli::cli_abort("NA values not allowed. Remove or impute first.")
  if (any(!is.finite(predictions) | predictions < 0 | predictions > 1))
    cli::cli_abort(
      "{.arg predictions} must be finite and lie between 0 and 1."
    )
  labels <- .as_binary_labels(labels)
  .check_threshold(threshold)
  if (!is.null(reference_group) &&
      (length(reference_group) != 1L || is.na(reference_group)))
    cli::cli_abort("{.arg reference_group} must be a single group name.")

  protected <- as.character(protected_attr)
  if (any(protected == ""))
    cli::cli_abort(c(
      "Group names in {.arg protected_attr} must not be empty strings.",
      "i" = "Give the blank entries a group name, or remove those records."
    ))
  groups <- sort(unique(protected))
  if (length(groups) < 2)
    cli::cli_abort("Need at least 2 groups. Found {length(groups)}.")
  threshold <- .match_group_thresholds(threshold, groups)

  predicted_class <- if (length(threshold) == 1L) {
    as.integer(predictions >= threshold)
  } else {
    # as.integer() drops the group names the lookup carries along
    as.integer(predictions >= threshold[protected])
  }

  # Auto-select reference: group with highest selection rate
  if (is.null(reference_group)) {
    sel_rates <- tapply(predicted_class, protected, mean)
    reference_group <- names(which.max(sel_rates))
  }
  if (!reference_group %in% groups)
    cli::cli_abort("Reference group {.val {reference_group}} not found.")

  structure(
    list(
      predictions     = predictions,
      labels          = labels,
      protected       = protected,
      threshold       = threshold,
      predicted_class = predicted_class,
      reference_group = reference_group,
      groups          = groups,
      n               = n,
      prevalence      = mean(labels)
    ),
    class = "fairness_data"
  )
}

#' Outcome labels as integer 0/1
#'
#' `as.integer()` on a factor returns the level codes, so factor(c(0, 1))
#' would become 1/2. Factors and strings are therefore read by value.
#' @noRd
.as_binary_labels <- function(labels) {
  if (is.factor(labels)) labels <- as.character(labels)
  if (is.character(labels)) {
    if (!all(labels %in% c("0", "1"))) {
      cli::cli_abort(c(
        "{.arg labels} must be binary (0/1).",
        "i" = "Recode other values to 0 and 1 first, with 1 the event."
      ))
    }
    return(as.integer(labels))
  }
  if (!(is.numeric(labels) || is.logical(labels)) ||
      !all(labels %in% c(0, 1))) {
    cli::cli_abort("{.arg labels} must be binary (0/1).")
  }
  as.integer(labels)
}

#' Abort unless the decision threshold is one number from 0 to 1, or a
#' named vector of such numbers
#'
#' A single number is checked as it always was, with or without a name.
#' Two or more numbers must be named. The names cannot be checked here:
#' the group levels are known only after the protected attribute has
#' been read, so .match_group_thresholds() checks them.
#' @noRd
.check_threshold <- function(threshold) {
  if (!is.numeric(threshold)) {
    cli::cli_abort(
      "{.arg threshold} must be a number or a named numeric vector."
    )
  }
  if (length(threshold) > 1L) {
    if (is.null(names(threshold))) {
      cli::cli_abort(c(
        "{.arg threshold} must be a single number or a named vector.",
        "i" = "Name each value with the group it applies to."
      ))
    }
    bad <- !is.finite(threshold) | threshold < 0 | threshold > 1
    if (any(bad)) {
      cli::cli_abort(c(
        "Every {.arg threshold} must be a number between 0 and 1.",
        "x" = "Out of range: {.val {names(threshold)[bad]}}."
      ))
    }
    return(invisible(threshold))
  }
  .check_unit_scalar(threshold, "threshold")
}

#' The decision threshold of every group, in the order of `groups`
#'
#' A single number is returned unchanged, name included, so that a call
#' with one threshold stores the value it was given. A named vector must
#' name every group; a single number named after a group is such a
#' vector, for one group only. Names that are not groups are dropped
#' with a message, so that thresholds chosen on data with more groups
#' can be used on records that lack some of them.
#' @noRd
.match_group_thresholds <- function(threshold, groups) {
  named <- names(threshold)
  # quantile() and the like name a single number; that name says nothing
  # about the groups unless it is one of them
  if (is.null(named) || (length(threshold) == 1L && !named %in% groups)) {
    return(threshold)
  }
  blank <- is.na(named) | named == ""
  given <- named[!blank]
  if (anyDuplicated(given) > 0L) {
    cli::cli_abort(c(
      "Each group takes one threshold.",
      "x" = "Named more than once: {.val {unique(given[duplicated(given)])}}."
    ))
  }
  absent <- setdiff(groups, given)
  unknown <- setdiff(given, groups)
  if (length(absent) > 0L || any(blank)) {
    cli::cli_abort(c(
      "The names of {.arg threshold} must be the group names.",
      "x" = if (length(absent) > 0L) "No threshold for {.val {absent}}.",
      "x" = if (any(blank)) "{sum(blank)} value{?s} without a name.",
      "x" = if (length(unknown) > 0L) "Not a group: {.val {unknown}}.",
      "i" = "Groups: {.val {groups}}."
    ))
  }
  if (length(unknown) > 0L) {
    cli::cli_inform(c(
      "Thresholds named for groups that are not in the data are not used.",
      "i" = "Not a group: {.val {unknown}}."
    ))
  }
  threshold[groups]
}

#' The decision threshold of every group, as a vector over `data$groups`
#'
#' Unlike `data$threshold` this is always one value per group, which is
#' what the metrics and the threshold search work with.
#' @noRd
.group_thresholds <- function(data) {
  if (length(data$threshold) == 1L) {
    return(stats::setNames(rep(data$threshold, length(data$groups)),
                           data$groups))
  }
  data$threshold[data$groups]
}

#' Abort unless `x` is one finite number from 0 to 1, or strictly between
#' 0 and 1 if `open`
#' @noRd
.check_unit_scalar <- function(x, arg, open = FALSE) {
  ok <- is.numeric(x) && length(x) == 1L && is.finite(x) &&
    if (open) x > 0 && x < 1 else x >= 0 && x <= 1
  if (!ok) {
    range <- if (open) "strictly between 0 and 1" else "between 0 and 1"
    cli::cli_abort("{.arg {arg}} must be a single number {range}.")
  }
  invisible(x)
}

#' Abort unless `x` is one whole number of at least `min`
#' @noRd
.check_count <- function(x, arg, min = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x != floor(x) || x < min) {
    cli::cli_abort("{.arg {arg}} must be a single whole number >= {min}.")
  }
  invisible(x)
}

#' @export
print.fairness_data <- function(x, ...) {
  cli::cli_h3("Fairness evaluation data")
  cli::cli_text("n = {x$n} | prevalence = {round(x$prevalence, 3)}")
  cli::cli_text("Groups: {.val {paste(x$groups, collapse = ', ')}}")
  if (length(x$threshold) == 1L) {
    cli::cli_text(
      "Reference: {.val {x$reference_group}} | Threshold: {x$threshold}"
    )
  } else {
    cli::cli_text("Reference: {.val {x$reference_group}} | Threshold by group:")
    for (g in names(x$threshold)) {
      cli::cli_text("  {g}: {x$threshold[[g]]}")
    }
  }
  invisible(x)
}
