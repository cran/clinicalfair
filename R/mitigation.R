#' Search group-specific thresholds for fairness
#'
#' Searches a grid of candidate decision thresholds and gives every
#' group the candidate that comes closest to a common target, then
#' checks the result against a minimum overall accuracy.
#'
#' @param data A [fairness_data] object.
#' @param objective The target the search aims at.
#'   `"equalized_odds"` (default): the TPR and the FPR pooled over all
#'   groups at the thresholds the `fairness_data` object carries. The
#'   cost of a candidate threshold for a group is the sum of the
#'   absolute differences between its own TPR and FPR at that candidate
#'   and those two numbers. `"demographic_parity"`: the selection rate
#'   of all records at the thresholds the `fairness_data` object
#'   carries. The cost is the absolute difference between the group's
#'   selection rate at the candidate and that rate.
#' @param min_accuracy Minimum acceptable overall accuracy, between 0
#'   and 1. Default 0.5. It is checked once the thresholds have been
#'   chosen and does not steer the search.
#' @param grid_resolution Step of the grid of candidate thresholds,
#'   above 0 and at most 0.5. The candidates are
#'   `seq(grid_resolution, 1 - grid_resolution, by = grid_resolution)`
#'   rounded to ten decimal places, which with the default of 0.01 is
#'   0.01, 0.02, ..., 0.99, that is 99 values. The rounding makes each
#'   candidate the decimal it prints as; `seq()` alone returns values
#'   that differ from it in the last bits. A smaller step gives a finer
#'   grid, at a cost in time proportional to the number of candidates.
#'
#' @return A `fairness_mitigation` object (list) with:
#'   `$thresholds` (named numeric, one per group, which
#'   [fairness_data()] takes as its `threshold` argument),
#'   `$before` and `$after` (fairness_metrics objects),
#'   `$accuracy_before` and `$accuracy_after`,
#'   `$status`, `$min_accuracy` and `$not_estimable`.
#'
#'   `$status` is one of
#'   * `"optimized"`: the thresholds found meet `min_accuracy`;
#'   * `"reverted"`: they do not, but the threshold the
#'     `fairness_data` object already carried does, so that one is
#'     returned instead, for every group or per group as it was given;
#'   * `"below_min_accuracy"`: neither meets `min_accuracy`.
#'     `$thresholds` and `$accuracy_after` are then `NA` and `$after` is
#'     `NULL`. Only these two candidates are compared, so other
#'     thresholds that meet `min_accuracy` may exist.
#'
#'   `$not_estimable` is a tibble (`group`, `metric`, `reason`) of the
#'   rates that could not be used in an equalized-odds search. It has
#'   no rows when every group has both outcome classes.
#'
#' @details
#' This is post-processing: the predictions stay as they are and only
#' the thresholds change. The search is a grid search over thresholds
#' for each group: the cost of every candidate threshold is computed for
#' a group and the candidate with the lowest cost is taken, group by
#' group. No threshold outside the grid is tried, so a threshold the
#' `fairness_data` object carries is among the candidates only when
#' some multiple of `grid_resolution`, rounded to ten decimal places,
#' equals it. For a step of ten decimal places or fewer, such as the
#' default, that is when `grid_resolution` divides it. A threshold
#' between two candidates may do better than either. When several
#' candidates have the same lowest cost, the lowest of them is used.
#'
#' For `"equalized_odds"`, the target TPR and FPR are pooled across all
#' groups at the thresholds the `fairness_data` object carries, one for
#' every group or one for each group, and every group, the reference
#' group included, is moved toward that target. This avoids the
#' asymmetry of fixing the reference group threshold while only
#' adjusting others. A group with no positive records has no TPR, and a
#' group with no negative records has no FPR. Such a rate is left out
#' of that group's cost instead of being counted as zero, with a
#' warning, and is listed in `$not_estimable`. A group holds at least
#' one record and therefore at least one of the two rates.
#'
#' The search is not the equalized-odds post-processing of Hardt, Price
#' and Srebro (2016), which is cited for the definition of equalized
#' odds only. Their method chooses for each group a threshold, or a
#' random choice between two thresholds, such that the true and false
#' positive rates are the same in every group, at the lowest expected
#' loss. Here every group gets the one threshold from the grid whose
#' rates come closest to the pooled rates: the rates need not become
#' equal, no classification loss is minimized, and accuracy is checked
#' only after the thresholds have been chosen.
#'
#' The thresholds are chosen and evaluated on the same records, so
#' `$after` and `$accuracy_after` are optimistic. Give `$thresholds` to
#' [fairness_data()] with records the search did not see before relying
#' on them, and read the caution there on treating groups differently.
#'
#' For clinical applications, group-specific thresholds are
#' interpretable and auditable, unlike in-processing methods that
#' modify the model itself.
#'
#' @references
#' Hardt M, Price E, Srebro N (2016). Equality of Opportunity in
#' Supervised Learning. \emph{NeurIPS}. \doi{10.48550/arXiv.1610.02413}
#'
#' @concept algorithmic fairness
#' @concept group-specific thresholds
#' @concept equalized odds
#' @concept demographic parity
#'
#' @examples
#' data(compas_sim)
#' fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
#'                     compas_sim$race)
#' mit <- threshold_optimize(fd)
#' mit
#'
#' @export
threshold_optimize <- function(data,
                               objective = c("equalized_odds",
                                             "demographic_parity"),
                               min_accuracy = 0.5,
                               grid_resolution = 0.01) {
  if (!inherits(data, "fairness_data"))
    cli::cli_abort("{.arg data} must be a {.cls fairness_data} object.")
  objective <- match.arg(objective)
  if (!is.numeric(grid_resolution) || length(grid_resolution) != 1L ||
      !is.finite(grid_resolution) || grid_resolution <= 0 ||
      grid_resolution > 0.5) {
    cli::cli_abort(
      "{.arg grid_resolution} must be a single number above 0 and at most 0.5."
    )
  }
  .check_unit_scalar(min_accuracy, "min_accuracy")

  before <- fairness_metrics(data)
  acc_before <- mean(data$predicted_class == data$labels)

  # Grid search per group
  original <- .group_thresholds(data)
  best_thresholds <- original
  not_estimable <- tibble::tibble(
    group = character(), metric = character(), reason = character()
  )

  # rounded, so that a candidate is the decimal it prints as and a
  # threshold typed back in classifies the same records
  grid <- round(seq(grid_resolution, 1 - grid_resolution,
                    by = grid_resolution), 10)

  if (objective == "demographic_parity") {
    # Target: overall selection rate
    target_sr <- mean(data$predicted_class)
    for (grp in data$groups) {
      idx <- data$protected == grp
      pred_grp <- data$predictions[idx]
      best_diff <- Inf
      for (th in grid) {
        sr <- mean(pred_grp >= th)
        diff <- abs(sr - target_sr)
        # an exact tie goes to the first grid value, not to rounding error
        if (diff < best_diff - 1e-12) {
          best_diff <- diff
          best_thresholds[grp] <- th
        }
      }
    }
  } else {
    # equalized_odds: compute pooled target TPR/FPR across ALL groups
    # at the thresholds the object carries, then optimize every group to
    # match
    positive <- data$labels == 1L
    selected <- data$predicted_class == 1L
    target_tpr <- .rate(sum(selected & positive), sum(positive))
    target_fpr <- .rate(sum(selected & !positive), sum(!positive))

    for (grp in data$groups) {
      idx <- data$protected == grp
      pred_grp <- data$predictions[idx]
      pos_grp <- positive[idx]
      n_pos <- sum(pos_grp)
      n_neg <- sum(!pos_grp)
      if (n_pos == 0L) {
        not_estimable <- tibble::add_row(
          not_estimable, group = grp, metric = "tpr",
          reason = "no positive outcomes in this group"
        )
      }
      if (n_neg == 0L) {
        not_estimable <- tibble::add_row(
          not_estimable, group = grp, metric = "fpr",
          reason = "no negative outcomes in this group"
        )
      }

      # A group has at least one record, hence at least one of the two
      # rates, and the pooled target for that rate is then defined too.
      best_cost <- Inf
      for (th in grid) {
        sel_grp <- pred_grp >= th
        gap <- c(.rate(sum(sel_grp & pos_grp), n_pos) - target_tpr,
                 .rate(sum(sel_grp & !pos_grp), n_neg) - target_fpr)
        cost <- sum(abs(gap), na.rm = TRUE)
        # an exact tie goes to the first grid value, not to rounding error
        if (cost < best_cost - 1e-12) {
          best_cost <- cost
          best_thresholds[grp] <- th
        }
      }
    }

    if (nrow(not_estimable) > 0) {
      detail <- sprintf("%s: %s left out (%s).", not_estimable$group,
                        toupper(not_estimable$metric), not_estimable$reason)
      rlang::warn(c(
        "Equalized odds could only be applied in part.",
        stats::setNames(detail, rep("i", length(detail)))
      ))
    }
  }

  # Apply optimized thresholds
  new_class <- integer(data$n)
  for (grp in data$groups) {
    idx <- data$protected == grp
    new_class[idx] <- as.integer(data$predictions[idx] >= best_thresholds[grp])
  }

  acc_after <- mean(new_class == data$labels)

  # Enforce min_accuracy constraint
  status <- "optimized"
  if (acc_after < min_accuracy && acc_before >= min_accuracy) {
    status <- "reverted"
    cli::cli_warn(paste0(
      "Mitigated accuracy ({round(acc_after, 3)}) is below ",
      "min_accuracy ({min_accuracy}). Reverting to the thresholds the ",
      "object carries."))
    best_thresholds <- original
    new_class <- data$predicted_class
    acc_after <- acc_before
  } else if (acc_after < min_accuracy) {
    status <- "below_min_accuracy"
    cli::cli_warn(c(
      paste0(
        "Neither the optimized thresholds nor the thresholds the object ",
        "carries reach min_accuracy ({min_accuracy}); no thresholds are ",
        "returned."
      ),
      "i" = paste0(
        "Accuracy is {round(acc_after, 3)} at the optimized thresholds ",
        "and {round(acc_before, 3)} at the thresholds the object carries."
      ),
      "i" = "Other thresholds were not tried against min_accuracy."
    ))
    best_thresholds[] <- NA_real_
    acc_after <- NA_real_
  }

  # Build "after" fairness_data with new thresholds
  after <- NULL
  if (status != "below_min_accuracy") {
    data_after <- data
    data_after$predicted_class <- new_class
    data_after$threshold <- best_thresholds
    after <- fairness_metrics(data_after)
  }

  out <- list(
    thresholds      = best_thresholds,
    objective       = objective,
    before          = before,
    after           = after,
    accuracy_before = acc_before,
    accuracy_after  = acc_after,
    status          = status,
    min_accuracy    = min_accuracy,
    not_estimable   = not_estimable
  )
  class(out) <- "fairness_mitigation"
  out
}

#' @export
print.fairness_mitigation <- function(x, ...) {
  cli::cli_h3("Threshold optimization ({x$objective})")
  status <- x$status %||% "optimized"

  missing_rates <- x$not_estimable
  for (i in seq_len(NROW(missing_rates))) {
    cli::cli_alert_info(paste0(
      "{missing_rates$group[i]}: {toupper(missing_rates$metric[i])} ",
      "not used ({missing_rates$reason[i]})."
    ))
  }
  if (status == "below_min_accuracy") {
    cli::cli_alert_danger(paste0(
      "No thresholds returned: the optimized ones and the thresholds the ",
      "object carries are both below the accuracy floor of ",
      "{x$min_accuracy}."
    ))
    cli::cli_text(paste0(
      "Accuracy at the thresholds the object carries: ",
      "{round(x$accuracy_before, 3)}"
    ))
    return(invisible(x))
  }

  for (g in names(x$thresholds)) {
    cli::cli_text("  {g}: threshold = {x$thresholds[g]}")
  }
  if (status == "reverted") {
    cli::cli_alert_warning(paste0(
      "Kept the thresholds the object carries: the optimized ones fell ",
      "below the accuracy floor of {x$min_accuracy}."
    ))
  }
  cli::cli_text("")
  cli::cli_text("Accuracy: {round(x$accuracy_before, 3)} -> {round(x$accuracy_after, 3)}")
  invisible(x)
}
