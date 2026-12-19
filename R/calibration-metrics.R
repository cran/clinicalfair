#' Calibration metrics by group
#'
#' Computes three calibration statistics within each group, the ratio
#' of observed to expected events, the calibration intercept with the
#' slope fixed at 1 (calibration-in-the-large) and the calibration
#' slope, with confidence intervals, and compares each group with the
#' reference group.
#'
#' @param data A [fairness_data] object. The decision threshold plays
#'   no part here; the reference group is the one of `data`.
#' @param ci_level Confidence level of the intervals. Default 0.95.
#'
#' @return A `calibration_metrics` object (tibble) with three rows per
#'   group, for the metrics `"oe_ratio"`, `"calibration_intercept"`
#'   and `"calibration_slope"`, and the columns
#'   * `group`, `metric`, `value`, `ci_lower`, `ci_upper`;
#'   * `ratio` and `difference`: the comparison with the reference
#'     group. O/E ratios are compared by their ratio, intercepts and
#'     slopes by their difference; the other of the two columns is
#'     `NA`;
#'   * `n`, the group size, `events`, the number of records with the
#'     outcome, and `expected`, the sum of the predictions;
#'   * `status`, `"ok"` or `"not_estimable"`, and `reason`;
#'   * `ci_reason`: why the interval of an intercept or slope, or the
#'     limits of its difference, are left out (see Details), and `NA`
#'     otherwise;
#'   * `ratio_lower`, `ratio_upper`, `difference_lower` and
#'     `difference_upper`: the limits for the comparison. They are `NA`
#'     in the rows of the reference group, whose ratio is 1 and whose
#'     difference is 0.
#'
#'   The reference group and `ci_level` are kept as attributes.
#'
#' @details
#' Write \eqn{y_i} for the outcome and \eqn{p_i} for the prediction of
#' record \eqn{i} in a group of \eqn{n} records,
#' \eqn{O = \sum y_i}{O = sum(y)} for the observed and
#' \eqn{E = \sum p_i}{E = sum(p)} for the expected number of events,
#' \eqn{l_i = \log(p_i / (1 - p_i))}{l = log(p / (1 - p))} for the
#' logit of the prediction and \eqn{z} for the normal quantile of
#' `ci_level`.
#'
#' **O/E ratio.** \eqn{O / E} is 1 when as many events occur as were
#' predicted, above 1 when the predictions are too low in the group
#' and below 1 when they are too high. Its interval is
#' \deqn{\exp\left(\log(O / E) \pm z \sqrt{(1 - O / n) / O}\right).}{
#' exp(log(O / E) -+ z * sqrt((1 - O / n) / O)).}
#' The standard error comes from taking \eqn{E} as fixed and \eqn{O} as
#' binomial with variance \eqn{n P (1 - P)}, \eqn{P = O / n}, so that
#' on the log scale it is
#' \eqn{\sqrt{n P (1 - P)} / O = \sqrt{(1 - O / n) / O}}{
#' sqrt(n P (1 - P)) / O = sqrt((1 - O / n) / O)}
#' (equation 6 of Debray et al. 2019). When the risks of the records
#' differ, the variance of \eqn{O} is the sum of
#' \eqn{\pi_i (1 - \pi_i)}{risk * (1 - risk)} over the records, which
#' is never more than \eqn{n P (1 - P)}; the interval is then somewhat
#' wider than its nominal level requires.
#'
#' **Calibration intercept.** The calibration intercept with the slope
#' fixed at 1, also called calibration-in-the-large: the intercept
#' \eqn{a} of the logistic model
#' \eqn{\mathrm{logit}\, P(y_i = 1) = a + l_i}{logit P(y = 1) = a + l},
#' in which \eqn{l_i} enters with a slope fixed at 1 (Cox 1958). It is
#' 0 when the predictions are right on average, positive when they are
#' too low. Its standard
#' error is the inverse square root of the information,
#' \eqn{1 / \sqrt{\sum \hat\pi_i (1 - \hat\pi_i)}}{1 / sqrt(sum(f * (1 - f)))},
#' with \eqn{\hat\pi_i}{f} the fitted probabilities.
#'
#' **Calibration slope.** The slope \eqn{b} of the logistic model
#' \eqn{\mathrm{logit}\, P(y_i = 1) = \alpha + b\, l_i}{
#' logit P(y = 1) = alpha + b * l}
#' (Cox 1958): 1 for calibrated predictions, below 1 when the
#' predictions are too extreme, above 1 when they are not extreme
#' enough. With
#' \eqn{S_k = \sum \hat\pi_i (1 - \hat\pi_i)\, l_i^k}{
#' S_k = sum(f * (1 - f) * l^k)}
#' the information matrix has the elements \eqn{S_0}, \eqn{S_1} and
#' \eqn{S_2}, and the standard error of the slope is
#' \eqn{\sqrt{S_0 / (S_0 S_2 - S_1^2)}}{sqrt(S_0 / (S_0 * S_2 - S_1^2))}.
#'
#' Both models are fitted with [stats::glm()], and the intervals for
#' intercept and slope are the Wald intervals, estimate
#' \eqn{\pm z}{-+ z} standard errors. The intercept reported is the
#' one of the first model, not \eqn{\alpha} of the second.
#'
#' **Comparison with the reference group.** The groups are independent
#' samples, so the variances add. With \eqn{s} and \eqn{s_r} the
#' standard errors in the group and in the reference group (for O/E,
#' those of the logarithm), the ratio \eqn{R} of two O/E ratios has
#' the interval
#' \eqn{\exp(\log R \pm z \sqrt{s^2 + s_r^2})}{
#' exp(log(R) -+ z * sqrt(s^2 + s_r^2))},
#' and the difference \eqn{D} of two intercepts or two slopes has
#' \eqn{D \pm z \sqrt{s^2 + s_r^2}}{D -+ z * sqrt(s^2 + s_r^2)}.
#' The intervals are not adjusted for the number of groups compared.
#'
#' **Few events or non-events.** In a group with fewer than 10 events
#' or fewer than 10 non-events the Wald intervals of intercept and
#' slope are not given: `ci_lower` and `ci_upper` are `NA`, and
#' `ci_reason` says which count is below 10. The limits of the
#' differences of intercepts and of slopes are then `NA` as well, in
#' the row of that group and, when it is the reference group, in the
#' rows of the other groups. `ci_reason` says where the count is below
#' 10: "in this group", "in the reference group", or "in either group"
#' when it is below 10 in both. The estimates and the differences
#' themselves are still given, and O/E keeps its interval.
#'
#' **Values that cannot be estimated** are `NA` with a `reason`, never
#' a number:
#' * with no events or no non-events in a group, all three metrics;
#' * with predictions of exactly 0 or 1 in a group, whose logit is
#'   infinite, the intercept and the slope, while O/E is still given;
#' * the slope when all predictions of the group are equal, or when
#'   the outcome is separated by the predictions (every record with
#'   the outcome has a prediction at least as high as every record
#'   without it, or the reverse), where the estimate is infinite;
#' * the intercept or the slope when the fit does not converge or has
#'   fitted probabilities of 0 or 1;
#' * O/E when the predictions sum to zero.
#'
#' A comparison is `NA` when either of its two values is.
#'
#' All intervals rest on large-sample approximations and remain rough
#' in a group with few events or few non-events, also above the limit
#' of 10. The predictions are taken as given: uncertainty from fitting
#' the model is not part of the intervals.
#'
#' @references
#' Cox DR (1958). Two further applications of a model for binary
#' regression. \emph{Biometrika}, 45(3--4):562--565.
#' \doi{10.1093/biomet/45.3-4.562}
#'
#' Debray TPA, et al. (2019). A framework for meta-analysis of
#' prediction model studies with binary and time-to-event outcomes.
#' \emph{Statistical Methods in Medical Research}, 28(9):2768--2786.
#' \doi{10.1177/0962280218785504}
#'
#' @seealso [plot_calibration()] for calibration curves by group.
#'
#' @concept calibration
#' @concept calibration slope
#' @concept calibration intercept
#' @concept calibration-in-the-large
#' @concept observed to expected ratio
#' @concept subgroup performance
#'
#' @examples
#' set.seed(42)
#' risk <- runif(500, 0.05, 0.95)
#' group <- rep(c("A", "B"), each = 250)
#' # the predicted risks are right in A and too low in B
#' true_risk <- plogis(qlogis(risk) + ifelse(group == "B", 1, 0))
#' fd <- fairness_data(risk, rbinom(500, 1, true_risk), group,
#'                     reference_group = "A")
#' calibration_metrics(fd)
#'
#' @export
calibration_metrics <- function(data, ci_level = 0.95) {
  if (!inherits(data, "fairness_data"))
    cli::cli_abort("{.arg data} must be a {.cls fairness_data} object.")
  .check_unit_scalar(ci_level, "ci_level", open = TRUE)
  z <- stats::qnorm(1 - (1 - ci_level) / 2)
  ref <- data$reference_group

  estimates <- lapply(data$groups, function(grp) {
    idx <- data$protected == grp
    .calibration_estimates(data$predictions[idx], data$labels[idx])
  })
  names(estimates) <- data$groups
  ref_est <- estimates[[ref]]
  # the Wald intervals of intercept and slope are left out in a group with
  # few events or few non-events
  few <- lapply(estimates, .few_outcomes)

  rows <- lapply(data$groups, function(grp) {
    est <- estimates[[grp]]
    # O/E has its standard error, and its comparison, on the log scale
    log_scale <- est$metric == "oe_ratio"
    own_out <- !log_scale & !is.na(est$value) & any(few[[grp]])
    ref_out <- !log_scale & !is.na(est$value) & !is.na(ref_est$value) &
      grp != ref & any(few[[ref]])
    ci_reason <- vapply(seq_along(log_scale), function(k) {
      .few_outcomes_reason(few[[grp]] & own_out[k], few[[ref]] & ref_out[k])
    }, character(1))
    half <- ifelse(own_out, NA_real_, z * est$se)
    # independent groups: the variances of the two estimates add
    half_cmp <- if (grp == ref) NA_real_ else z * sqrt(est$se^2 + ref_est$se^2)
    half_cmp <- ifelse(own_out | ref_out, NA_real_, half_cmp)
    ratio <- ifelse(log_scale, est$value / ref_est$value, NA_real_)
    difference <- ifelse(log_scale, NA_real_, est$value - ref_est$value)

    tibble::tibble(
      group = grp,
      metric = est$metric,
      value = est$value,
      ci_lower = ifelse(log_scale, est$value * exp(-half), est$value - half),
      ci_upper = ifelse(log_scale, est$value * exp(half), est$value + half),
      ratio = ratio,
      difference = difference,
      n = est$n,
      events = est$events,
      expected = est$expected,
      status = ifelse(is.na(est$reason), "ok", "not_estimable"),
      reason = est$reason,
      ci_reason = ci_reason,
      ratio_lower = ratio * exp(-half_cmp),
      ratio_upper = ratio * exp(half_cmp),
      difference_lower = difference - half_cmp,
      difference_upper = difference + half_cmp
    )
  })

  structure(dplyr::bind_rows(rows),
            class = c("calibration_metrics", class(tibble::tibble())),
            reference_group = ref, ci_level = ci_level)
}

#' O/E ratio, calibration intercept and slope of one group
#'
#' Returns the three estimates with their standard errors (for O/E the
#' standard error of its logarithm) and, for a value that cannot be
#' estimated, the reason.
#' @noRd
.calibration_estimates <- function(pred, lab) {
  n <- length(lab)
  events <- sum(lab == 1L)
  expected <- sum(pred)
  value <- rep(NA_real_, 3L)
  se <- rep(NA_real_, 3L)
  reason <- rep(NA_character_, 3L)

  if (events == 0L) {
    reason[] <- "no events in this group"
  } else if (events == n) {
    reason[] <- "no non-events in this group"
  } else {
    if (expected > 0) {
      value[1L] <- events / expected
      # binomial variance of the event count, E taken as fixed
      se[1L] <- sqrt((1 - events / n) / events)
    } else {
      reason[1L] <- "the sum of the predictions is zero"
    }
    if (any(pred <= 0 | pred >= 1)) {
      reason[2:3] <- "predictions of exactly 0 or 1 in this group"
    } else {
      lp <- stats::qlogis(pred)
      for (k in 2:3) {
        fit <- .calibration_fit(lab, lp, slope = k == 3L)
        value[k] <- fit$value
        se[k] <- fit$se
        reason[k] <- fit$reason
      }
    }
  }

  list(metric = c("oe_ratio", "calibration_intercept", "calibration_slope"),
       value = value, se = se, reason = reason,
       n = n, events = as.integer(events), expected = expected)
}

# Wald intervals for the calibration intercept and slope are given only
# in a group with at least this many events and this many non-events
.min_calibration_outcomes <- 10L

#' Which counts of a group are too low for intervals of intercept and
#' slope
#'
#' Whether the group has fewer than `.min_calibration_outcomes` events,
#' and whether it has fewer non-events.
#' @noRd
.few_outcomes <- function(est) {
  c(events = est$events < .min_calibration_outcomes,
    non_events = est$n - est$events < .min_calibration_outcomes)
}

#' Why the interval of an intercept or slope, or the limits of its
#' difference, are left out
#'
#' `own` and `ref` say, as .few_outcomes() does, which counts are too
#' low in the group and in the reference group. A count too low in both
#' is said to be so "in either group". NA when no count is too low.
#' @noRd
.few_outcomes_reason <- function(own, ref) {
  where <- ifelse(own & ref, "in either group",
                  ifelse(own, "in this group",
                         ifelse(ref, "in the reference group",
                                NA_character_)))
  counts <- c("fewer than 10 events", "fewer than 10 non-events")
  given <- !is.na(where)
  if (!any(given)) return(NA_character_)
  if (all(given) && where[[1L]] == where[[2L]]) {
    return(paste(counts[[1L]], "and", counts[[2L]], where[[1L]]))
  }
  paste(paste(counts[given], where[given]), collapse = " and ")
}

#' Logistic recalibration fit of one group
#'
#' With `slope = FALSE` the intercept of the model with offset `lp`,
#' otherwise the slope of the model with `lp` as covariate, fitted with
#' `stats::glm()`, each with its standard error from the information at
#' the fitted probabilities.
#' @noRd
.calibration_fit <- function(lab, lp, slope) {
  none <- function(reason) {
    list(value = NA_real_, se = NA_real_, reason = reason)
  }
  if (slope) {
    if (max(lp) == min(lp)) {
      return(none("predictions are all equal in this group"))
    }
    # with one covariate the maximum likelihood slope is infinite exactly
    # when a cut point puts all events on one side and all non-events on
    # the other, records at the cut point included on either side
    lp_event <- lp[lab == 1L]
    lp_none <- lp[lab == 0L]
    if (max(lp_none) <= min(lp_event) || max(lp_event) <= min(lp_none)) {
      return(none("the outcome is separated by the predictions"))
    }
  }

  control <- stats::glm.control(epsilon = 1e-10, maxit = 50)
  fit <- tryCatch(
    # non-convergence and extreme fitted values are read off the fit below
    withCallingHandlers(
      if (slope) {
        stats::glm(lab ~ lp, family = stats::binomial(), control = control)
      } else {
        stats::glm(lab ~ 1, offset = lp, family = stats::binomial(),
                   control = control)
      },
      warning = function(w) invokeRestart("muffleWarning")
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) return(none("the logistic fit failed"))
  if (!isTRUE(fit$converged)) {
    return(none("the logistic fit did not converge"))
  }
  # the bounds glm.fit() uses for its warning
  eps <- 10 * .Machine$double.eps
  if (any(fit$fitted.values < eps | fit$fitted.values > 1 - eps)) {
    return(none("fitted probabilities of 0 or 1"))
  }

  k <- if (slope) 2L else 1L
  value <- unname(stats::coef(fit)[k])
  # The standard error is taken from the information at the fitted
  # probabilities, as the help page gives it. vcov() would use the
  # weights of the last iteration, which belong to the estimate one
  # step earlier and differ from these in about the fifth or sixth
  # digit.
  w <- fit$fitted.values * (1 - fit$fitted.values)
  se <- if (slope) {
    # S_0 / (S_0 S_2 - S_1^2), written without the difference of products
    1 / sqrt(sum(w * (lp - sum(w * lp) / sum(w))^2))
  } else {
    1 / sqrt(sum(w))
  }
  if (!is.finite(value) || !is.finite(se)) {
    return(none("the logistic fit failed"))
  }
  list(value = value, se = se, reason = NA_character_)
}

#' @export
print.calibration_metrics <- function(x, ...) {
  ref <- attr(x, "reference_group")
  cli::cli_h3("Calibration metrics (reference: {ref})")
  if ("status" %in% names(x)) {
    n_missing <- sum(x$status != "ok")
    if (n_missing > 0) {
      cli::cli_alert_warning(
        "{n_missing} value{?s} not estimable, see {.field reason}."
      )
    }
  }
  if ("ci_reason" %in% names(x)) {
    n_left_out <- sum(!is.na(x$ci_reason))
    if (n_left_out > 0) {
      cli::cli_alert_warning(
        "{n_left_out} row{?s} with limits left out, see {.field ci_reason}."
      )
    }
  }
  NextMethod()
}
