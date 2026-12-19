#' Compute fairness metrics across groups
#'
#' Calculates group-wise metrics and comparisons with a reference group
#' from a `fairness_data` object, with optional bootstrap confidence
#' intervals for each group's value and for its ratio and difference to
#' the reference group.
#'
#' @param data A [fairness_data] object.
#' @param metrics Character vector of metrics to compute. The default
#'   is the seven metrics `"selection_rate"`, `"tpr"`, `"fpr"`,
#'   `"ppv"`, `"accuracy"`, `"auc"` and `"brier"`. Four more are
#'   computed on request: `"npv"`, `"fnr"`, `"specificity"` and
#'   `"net_benefit"`. Any other name is an error.
#' @param ci Logical; if `TRUE`, compute bootstrap confidence
#'   intervals for each metric and for its ratio and difference to the
#'   reference group. Default `FALSE`.
#' @param n_boot Number of bootstrap replicates when `ci = TRUE`.
#'   Default 2000. At least 1000 replicates are advisable for 95%
#'   percentile limits. The `n_boot` column of the result gives the
#'   number that could be used.
#' @param ci_level Confidence level for the interval. Default 0.95.
#' @param adjust `"none"` (default) or `"bonferroni"`. With
#'   `"bonferroni"` the limits for ratio and difference are computed at
#'   the level `1 - (1 - ci_level) / m`, where `m` is the number of
#'   comparisons with the reference group in the call that get limits:
#'   the rows of the other groups whose `ratio` or `difference` is not
#'   `NA`. Net benefit against a reference value at or below zero, for
#'   instance, has no ratio but a difference, and counts. `m` is counted
#'   before the limits of comparisons whose bootstrap replicates do not
#'   vary are left out (see Details), so these count as well. When no
#'   comparison counts, `m` is 0 and the limits keep `ci_level`. The
#'   intervals for each group's own value keep `ci_level`.
#' @param seed `NULL` (default) or a single whole number. When given,
#'   the bootstrap starts from this seed with R's default generators,
#'   so the result does not depend on the state of the caller's random
#'   number generator, and that state is put back when the function
#'   returns or fails. With `NULL` the caller's generator is used and
#'   advanced. Not used when `ci = FALSE`.
#'
#' @return A `fairness_metrics` object (tibble) with columns:
#'   `group`, `metric`, `value`, `ratio` (vs reference group),
#'   `difference` (vs reference group), `n`, `status` and `reason`.
#'   When `ci = TRUE`, `ci_lower` and `ci_upper` follow `value`,
#'   `ci_reason` follows `reason`, and `n_boot` is added as the last
#'   column. Before it come the limits for the comparison with the
#'   reference group, `ratio_lower`, `ratio_upper`, `difference_lower`
#'   and `difference_upper`, and the numbers of replicate pairs behind
#'   them, `n_boot_ratio` and `n_boot_difference`. In the rows of the
#'   reference group these six columns are `NA`. `ci_reason` is `NA`
#'   unless limits are left out because the bootstrap replicates do not
#'   vary (see Details), and then says in which group they do not.
#'
#'   `n` counts the records behind the metric: the group size for
#'   selection rate, accuracy, Brier score and net benefit, the
#'   observed positives for TPR and FNR, the observed negatives for
#'   FPR and specificity, the predicted positives for PPV, the
#'   predicted negatives for NPV, and the smaller of the positive and
#'   negative counts for AUC. It is zero exactly when the metric is not
#'   estimable, with one exception: net benefit is not estimable in a
#'   group whose threshold is 1, whatever its size. `status` is `"ok"` or
#'   `"not_estimable"`; in the second case `value` is `NA` and `reason`
#'   says which count is zero. `n_boot` is the number of bootstrap
#'   replicates in which the metric could be computed.
#'
#'   With `ci = TRUE` the result also carries the attributes
#'   `ci_level`, `adjust`, `n_comparisons` (the number `m` above) and
#'   `comparison_level`, the level used for the comparison limits.
#'
#' @details
#' Fairness is assessed by comparing metric values across groups. A
#' ratio of 1 or a difference of 0 means that the group and the
#' reference group have the same value. [fairness_report()] screens
#' the ratios against the band \eqn{[0.8, 1.25]}. For selection rates
#' its lower limit comes from the four-fifths rule of the Uniform
#' Guidelines on Employee Selection Procedures (1978) of the United
#' States, 29 CFR 1607.4(D): a selection rate below four-fifths of the
#' highest rate of the groups is generally taken as evidence of adverse
#' impact. The band applies the rule only when the reference group has
#' the highest selection rate, as it has by default. Against a
#' reference group named in [fairness_data()], a group whose rate is
#' below four-fifths of the highest rate may not be flagged: with rates
#' of 0.50, 0.41 and 0.33 in the groups A, B and C and the reference
#' group B, the ratios are 1.220 and 0.805 and nothing is flagged,
#' although the rate of C is 0.66 times that of A. The upper limit,
#' 1.25 = 1 / 0.8, applies the rule the other way round, to a reference
#' group whose rate is below four-fifths of that of the group compared.
#' For the other metrics the band is only a screening convention, with
#' no comparable source.
#'
#' A metric whose denominator is zero in a group is not estimable. It
#' is returned as `NA`, never as zero. `ratio` and `difference` are
#' `NA` whenever either value is not estimable, and `ratio` is also
#' `NA` when the reference value is zero.
#'
#' AUC is the probability that a randomly chosen positive record has a
#' higher score than a randomly chosen negative one, with tied scores
#' counted as one half. It does not depend on the order of the rows.
#'
#' The four metrics outside the default set are the negative
#' predictive value (`"npv"`, true negatives among the predicted
#' negatives), the false negative rate (`"fnr"`, one minus TPR), the
#' specificity (one minus FPR) and the net benefit at the decision
#' threshold \eqn{t} the `fairness_data` object gives the group
#' (Vickers and Elkin 2006),
#' \deqn{TP / n - FP / n \times t / (1 - t),}{TP / n - FP / n * t / (1 - t),}
#' with \eqn{n} the group size. Net benefit is not estimable at
#' \eqn{t = 1}. It can be zero or negative, so its `ratio` is `NA`
#' unless the reference value is positive; `difference` is the
#' comparison to read for it.
#'
#' When `ci = TRUE`, percentile bootstrap confidence intervals are
#' computed by resampling within each group. This accounts for
#' sampling variability. `ci_lower` and `ci_upper` describe the metric
#' within one group. They are not intervals for `ratio` or
#' `difference`, which have their own limits, described next. In a
#' small group some replicates may hold no positive or no negative
#' records, or, for PPV, no positive prediction; the interval then
#' rests on the remaining replicates, whose number is given in
#' `n_boot`.
#'
#' The groups are independent samples, so replicate \eqn{b} of a group
#' is paired with replicate \eqn{b} of the reference group. The ratio
#' and the difference of the two replicate values are computed for
#' each pair, and `ratio_lower`, `ratio_upper`, `difference_lower` and
#' `difference_upper` are the percentile limits of these. A pair in
#' which either value is not estimable is left out. A pair whose
#' reference value is zero has an infinite ratio when the group's
#' value is positive and is left out of the ratio when that is zero
#' too, so `ratio_upper` can be `Inf`: the data then do not bound the
#' ratio from above. For net benefit a reference value at or below
#' zero is treated in this way, with the sign of the group's value.
#' `n_boot_ratio` and `n_boot_difference` give the number of pairs
#' used. When `ratio` itself is `NA`, as with a reference value of
#' zero, it has no limits and `n_boot_ratio` is 0.
#'
#' With `adjust = "bonferroni"` each comparison limit leaves
#' `(1 - ci_level) / (2 m)` in its tail, and far more replicates are
#' needed than for a single 95% interval. A message is given when
#' fewer than 25 replicates are expected beyond each limit, that is
#' when `n_boot` is below `50 / (1 - comparison_level)`, unless `m` is
#' 0 and nothing is adjusted. This is the rule behind the advice of
#' 1000 replicates for 95% limits; the number of replicates beyond a
#' limit then has a relative standard error of about one fifth.
#'
#' When every bootstrap replicate of a metric takes the same value in a
#' group, as for a rate of 0 or 1, the percentile interval would have
#' zero width and say nothing about the sampling error of the estimate.
#' Such an interval is left out: `ci_lower` and `ci_upper` are `NA` and
#' `ci_reason` is "bootstrap replicates do not vary in this group". The
#' limits for ratio and difference are left out in the same way when
#' the replicates do not vary in the group, in the reference group
#' ("in the reference group") or in both ("in either group"), and
#' `n_boot_ratio` and `n_boot_difference` are then 0. [fairness_report()]
#' does not classify such a comparison.
#'
#' Percentile intervals are also too narrow when `n` is small, and the
#' comparison limits share this weakness.
#'
#' @references
#' Equal Employment Opportunity Commission, Civil Service Commission,
#' Department of Labor and Department of Justice (1978). Uniform
#' Guidelines on Employee Selection Procedures. 29 CFR 1607.4(D).
#'
#' Vickers AJ, Elkin EB (2006). Decision curve analysis: a novel
#' method for evaluating prediction models. \emph{Medical Decision
#' Making}, 26(6):565--574. \doi{10.1177/0272989X06295361}
#'
#' @concept algorithmic fairness
#' @concept subgroup performance
#' @concept selection rate
#' @concept true positive rate
#' @concept false positive rate
#' @concept positive predictive value
#' @concept AUC
#' @concept Brier score
#' @concept net benefit
#' @concept bootstrap confidence intervals
#'
#' @examples
#' set.seed(42)
#' fd <- fairness_data(
#'   predictions = c(runif(100, 0.2, 0.8), runif(100, 0.3, 0.9)),
#'   labels = c(rbinom(100, 1, 0.3), rbinom(100, 1, 0.5)),
#'   protected_attr = rep(c("A", "B"), each = 100)
#' )
#' fairness_metrics(fd)
#'
#' # With bootstrap CIs
#' fairness_metrics(fd, ci = TRUE, n_boot = 1000)
#'
#' # Metrics outside the default set, with a fixed seed
#' fairness_metrics(fd, metrics = c("npv", "fnr", "net_benefit"),
#'                  ci = TRUE, n_boot = 1000, seed = 1)
#'
#' @export
fairness_metrics <- function(data,
                             metrics = c("selection_rate", "tpr", "fpr",
                                         "ppv", "accuracy", "auc", "brier"),
                             ci = FALSE,
                             n_boot = 2000L,
                             ci_level = 0.95,
                             adjust = c("none", "bonferroni"),
                             seed = NULL) {
  if (!inherits(data, "fairness_data"))
    cli::cli_abort("{.arg data} must be a {.cls fairness_data} object.")
  metrics <- .match_metrics(metrics)
  if (!is.logical(ci) || length(ci) != 1L || is.na(ci))
    cli::cli_abort("{.arg ci} must be {.code TRUE} or {.code FALSE}.")
  adjust <- .match_adjust(adjust)
  if (ci) {
    .check_count(n_boot, "n_boot")
    .check_unit_scalar(ci_level, "ci_level", open = TRUE)
    .check_seed(seed)
  }

  ref <- data$reference_group
  # one threshold per group: the same number for every group unless the
  # fairness_data object was built with a threshold for each
  thresholds <- .group_thresholds(data)
  if (ci && !is.null(seed)) {
    # the caller's random number state is put back on exit, also on error
    old_state <- .get_rng_state()
    on.exit(.set_rng_state(old_state), add = TRUE)
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
             sample.kind = "Rejection")
  }

  results <- list()
  replicates <- list()
  flat <- list()

  for (grp in data$groups) {
    idx <- data$protected == grp
    pred <- data$predictions[idx]
    lab  <- data$labels[idx]
    cls  <- data$predicted_class[idx]
    threshold <- thresholds[[grp]]

    support <- .metric_support(lab, cls, metrics, threshold)
    rows <- tibble::tibble(
      group  = grp,
      metric = metrics,
      value  = unname(.metric_values(pred, lab, cls, metrics, threshold))
    )
    if (ci) {
      # the replicates are kept: those of the reference group are needed
      # for the comparisons below
      boot <- .bootstrap_replicates(pred, lab, cls, metrics, n_boot,
                                    threshold)
      limits <- .percentile_limits(boot, ci_level)
      replicates[[grp]] <- boot
      # replicates that all take one value give an interval of zero width
      flat[[grp]] <- .flat_replicates(boot)
      rows$ci_lower <- ifelse(flat[[grp]], NA_real_, limits$lower)
      rows$ci_upper <- ifelse(flat[[grp]], NA_real_, limits$upper)
    }
    rows$n      <- support$n
    rows$status <- ifelse(is.na(support$reason), "ok", "not_estimable")
    rows$reason <- support$reason
    if (ci) rows$n_boot <- limits$n_valid
    results <- c(results, list(rows))
  }

  out <- dplyr::bind_rows(results)

  # Compute ratio and difference vs reference
  ref_vals <- out[out$group == ref, c("metric", "value")]
  names(ref_vals)[2] <- "ref_value"
  out <- dplyr::left_join(out, ref_vals, by = "metric")
  # a rate is never negative, so this is "not zero" for every metric but
  # net benefit, whose ratio needs a positive reference value
  comparable <- !is.na(out$ref_value) & out$ref_value > 0
  out$ratio <- ifelse(comparable, out$value / out$ref_value, NA_real_)
  out$difference <- out$value - out$ref_value
  out$ref_value <- NULL
  out <- dplyr::relocate(out, "ratio", "difference", .before = "n")

  if (!ci) {
    return(structure(out,
                     class = c("fairness_metrics", class(tibble::tibble())),
                     reference_group = ref))
  }

  # Every comparison that gets limits counts toward the Bonferroni m: one
  # with a ratio, and one with a difference only, such as net benefit
  # against a reference value at or below zero. The count comes before
  # the limits of comparisons whose replicates do not vary are left out
  # below, so those count too.
  n_comparisons <- sum(out$group != ref &
                         (!is.na(out$ratio) | !is.na(out$difference)))
  adjusted <- adjust == "bonferroni" && n_comparisons > 0L
  comparison_level <- if (adjusted) {
    1 - (1 - ci_level) / n_comparisons
  } else {
    ci_level
  }
  # with nothing to adjust there is no Bonferroni level to speak of
  if (adjusted) .check_tail_replicates(n_boot, comparison_level)

  # rows are in the order of data$groups, the metrics within each group
  compared <- lapply(data$groups, function(grp) {
    if (grp == ref) return(.no_comparison(length(metrics)))
    .comparison_limits(replicates[[grp]], replicates[[ref]],
                       comparison_level)
  })
  for (col in names(compared[[1L]])) {
    out[[col]] <- unlist(lapply(compared, `[[`, col), use.names = FALSE)
  }
  names(out)[names(out) == "n_ratio"] <- "n_boot_ratio"
  names(out)[names(out) == "n_difference"] <- "n_boot_difference"
  # no limits for a ratio that is itself NA: against a reference value of
  # zero every replicate ratio would be infinite
  no_ratio <- is.na(out$ratio) & out$group != ref
  out$ratio_lower[no_ratio] <- NA_real_
  out$ratio_upper[no_ratio] <- NA_real_
  out$n_boot_ratio[no_ratio] <- 0L

  # nor for a comparison in which the replicates of the group or of the
  # reference group do not vary: they carry no sampling error of that
  # group. The rows are in the order of data$groups, metrics within.
  own_flat <- unlist(flat[data$groups], use.names = FALSE)
  ref_flat <- rep(flat[[ref]], times = length(data$groups)) &
    out$group != ref & out$n_boot > 0L
  out$ci_reason <- ifelse(
    own_flat,
    ifelse(ref_flat, "bootstrap replicates do not vary in either group",
           "bootstrap replicates do not vary in this group"),
    ifelse(ref_flat,
           "bootstrap replicates do not vary in the reference group",
           NA_character_)
  )
  no_limits <- (own_flat | ref_flat) & out$group != ref
  for (col in c("ratio_lower", "ratio_upper", "difference_lower",
                "difference_upper")) {
    out[[col]][no_limits] <- NA_real_
  }
  out$n_boot_ratio[no_limits] <- 0L
  out$n_boot_difference[no_limits] <- 0L
  out <- dplyr::relocate(out, "ci_reason", .after = "reason")
  out <- dplyr::relocate(out, "n_boot", .after = dplyr::last_col())

  structure(out, class = c("fairness_metrics", class(tibble::tibble())),
            reference_group = ref, ci_level = ci_level, adjust = adjust,
            n_comparisons = n_comparisons,
            comparison_level = comparison_level)
}

# Output order of the metrics, whatever order they are asked for in. The
# seven default metrics come first, the optional ones after them.
.metric_names <- c("selection_rate", "tpr", "fpr", "ppv", "accuracy",
                   "brier", "auc", "npv", "fnr", "specificity",
                   "net_benefit")

#' Check the requested metric names
#' @noRd
.match_metrics <- function(metrics) {
  available <- .metric_names
  unknown <- if (is.character(metrics)) setdiff(metrics, available)
  if (!is.character(metrics) || length(metrics) == 0L ||
      length(unknown) > 0L) {
    cli::cli_abort(c(
      "{.arg metrics} must name one or more available metrics.",
      "x" = if (length(unknown) > 0L) "Not available: {.val {unknown}}.",
      "i" = "Available: {.val {available}}."
    ))
  }
  .metric_names[.metric_names %in% metrics]
}

#' Check the multiplicity adjustment; the default vector means "none"
#' @noRd
.match_adjust <- function(adjust) {
  choices <- c("none", "bonferroni")
  if (identical(adjust, choices)) return("none")
  if (!is.character(adjust) || length(adjust) != 1L || is.na(adjust) ||
      !adjust %in% choices) {
    cli::cli_abort(
      "{.arg adjust} must be {.val none} or {.val bonferroni}."
    )
  }
  adjust
}

#' Abort unless `seed` is NULL or one whole number that set.seed() accepts
#' @noRd
.check_seed <- function(seed) {
  if (is.null(seed)) return(invisible(seed))
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed != floor(seed) || abs(seed) > .Machine$integer.max) {
    cli::cli_abort(
      "{.arg seed} must be {.code NULL} or a single whole number."
    )
  }
  invisible(seed)
}

#' The state of the random number generator, NULL when none exists yet
#' @noRd
.get_rng_state <- function() {
  get0(".Random.seed", envir = globalenv(), inherits = FALSE)
}

#' Put a state saved by .get_rng_state() back, kinds of generator included
#' @noRd
.set_rng_state <- function(state) {
  if (is.null(state)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  } else {
    assign(".Random.seed", state, envir = globalenv())
  }
  invisible(NULL)
}

#' Say so when too few replicates fall beyond a comparison limit
#'
#' The rule is 25 replicates expected in each tail, which is what 1000
#' replicates give for a 95% interval.
#' @noRd
.check_tail_replicates <- function(n_boot, level) {
  tail <- (1 - level) / 2
  # the factor keeps rounding error in `tail` from adding one replicate
  needed <- ceiling(25 / tail * (1 - 1e-12))
  if (n_boot >= needed) return(invisible(NULL))
  given <- format(n_boot, scientific = FALSE)
  needed <- format(needed, scientific = FALSE)
  expected <- format(signif(n_boot * tail, 2))
  shown_level <- format(signif(level, 5))
  cli::cli_inform(c(
    paste0(
      "With {.arg n_boot} = {given}, about {expected} replicates are ",
      "expected beyond each comparison limit at the Bonferroni level ",
      "{shown_level}."
    ),
    "i" = "For 25 beyond each limit use {.arg n_boot} of at least {needed}."
  ))
  invisible(NULL)
}

#' A proportion, or NA when nothing was observed in the denominator
#' @noRd
.rate <- function(numerator, denominator) {
  if (denominator > 0) numerator / denominator else NA_real_
}

#' Metric values for a single group
#'
#' `threshold` is the decision threshold, used by net benefit only.
#' @noRd
.metric_values <- function(pred, lab, cls, metrics, threshold) {
  n     <- length(lab)
  n_pos <- sum(lab == 1L)
  n_neg <- n - n_pos
  n_sel <- sum(cls == 1L)
  tp <- sum(cls == 1L & lab == 1L)
  fp <- n_sel - tp
  tn <- n_neg - fp
  fn <- n_pos - tp

  vapply(metrics, function(m) {
    switch(m,
      selection_rate = n_sel / n,
      tpr      = .rate(tp, n_pos),
      fpr      = .rate(fp, n_neg),
      ppv      = .rate(tp, n_sel),
      accuracy = (tp + tn) / n,
      brier    = mean((pred - lab)^2),
      auc      = .compute_auc(pred, lab),
      npv      = .rate(tn, n - n_sel),
      fnr      = .rate(fn, n_pos),
      specificity = .rate(tn, n_neg),
      net_benefit = .net_benefit(tp, fp, n, threshold)
    )
  }, numeric(1))
}

#' Net benefit at decision threshold t: TP / n - FP / n * t / (1 - t)
#'
#' NA at t = 1, where the weight of a false positive is infinite.
#' @noRd
.net_benefit <- function(tp, fp, n, threshold) {
  if (threshold >= 1) return(NA_real_)
  tp / n - fp / n * threshold / (1 - threshold)
}

#' Denominator of each metric and the reason it cannot be estimated
#' @noRd
.metric_support <- function(lab, cls, metrics, threshold) {
  n     <- length(lab)
  n_pos <- sum(lab == 1L)
  n_neg <- n - n_pos
  n_sel <- sum(cls == 1L)

  no_pos <- if (n_pos == 0L) "no positive outcomes in this group"
  no_neg <- if (n_neg == 0L) "no negative outcomes in this group"
  no_sel <- if (n_sel == 0L) "no positive predictions in this group"
  no_rej <- if (n_sel == n) "no negative predictions in this group"
  no_nb  <- if (threshold >= 1) "not defined when the threshold is 1"

  denominator <- c(selection_rate = n, tpr = n_pos, fpr = n_neg,
                   ppv = n_sel, accuracy = n, brier = n,
                   auc = min(n_pos, n_neg), npv = n - n_sel, fnr = n_pos,
                   specificity = n_neg, net_benefit = n)
  reason <- c(
    selection_rate = NA_character_,
    tpr      = no_pos %||% NA_character_,
    fpr      = no_neg %||% NA_character_,
    ppv      = no_sel %||% NA_character_,
    accuracy = NA_character_,
    brier    = NA_character_,
    auc      = no_pos %||% no_neg %||% NA_character_,
    npv      = no_rej %||% NA_character_,
    fnr      = no_pos %||% NA_character_,
    specificity = no_neg %||% NA_character_,
    net_benefit = no_nb %||% NA_character_
  )
  list(n = as.integer(unname(denominator[metrics])),
       reason = unname(reason[metrics]))
}

#' Bootstrap replicates of the metrics of one group
#'
#' One row per metric, one column per replicate. Each replicate draws
#' the records of the group once, with `sample.int()`.
#' @noRd
.bootstrap_replicates <- function(pred, lab, cls, metrics, n_boot,
                                  threshold) {
  n <- length(lab)

  boot <- vapply(seq_len(n_boot), function(b) {
    idx_b <- sample.int(n, replace = TRUE)
    .metric_values(pred[idx_b], lab[idx_b], cls[idx_b], metrics, threshold)
  }, numeric(length(metrics)))
  matrix(boot, nrow = length(metrics))
}

#' Percentile limits of each row of a matrix of replicates
#' @noRd
.percentile_limits <- function(boot, ci_level) {
  alpha <- 1 - ci_level

  limit <- function(p) {
    apply(boot, 1, stats::quantile, probs = p, na.rm = TRUE, names = FALSE)
  }
  list(lower = limit(alpha / 2), upper = limit(1 - alpha / 2),
       n_valid = as.integer(rowSums(!is.na(boot))))
}

#' Whether the replicates of each metric all take one value
#'
#' One value per row of a matrix of replicates: TRUE when at least one
#' replicate could be computed and every one of them has the same value.
#' @noRd
.flat_replicates <- function(boot) {
  apply(boot, 1, function(x) {
    x <- x[!is.na(x)]
    length(x) > 0L && all(x == x[1L])
  })
}

#' Percentile limits for ratio and difference to the reference group
#'
#' `boot` and `boot_ref` hold the replicates of a group and of the
#' reference group, one row per metric; column b of one is paired with
#' column b of the other. A pair with a missing value is left out. A
#' pair whose reference value is not positive has a ratio of Inf with
#' the sign of the group's value, and is left out of the ratio when
#' that value is zero.
#' @noRd
.comparison_limits <- function(boot, boot_ref, level) {
  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
  k <- nrow(boot)
  out <- .no_comparison(k)
  out$n_ratio <- integer(k)
  out$n_difference <- integer(k)

  for (i in seq_len(k)) {
    both <- !is.na(boot[i, ]) & !is.na(boot_ref[i, ])
    value <- boot[i, both]
    ref <- boot_ref[i, both]

    difference <- value - ref
    out$n_difference[i] <- length(difference)
    if (length(difference) > 0L) {
      limits <- .percentiles(difference, probs)
      out$difference_lower[i] <- limits[1]
      out$difference_upper[i] <- limits[2]
    }

    ratio <- value / ref
    unbounded <- ref <= 0
    ratio[unbounded] <- ifelse(value[unbounded] == 0, NA_real_,
                               sign(value[unbounded]) * Inf)
    ratio <- ratio[!is.na(ratio)]
    out$n_ratio[i] <- length(ratio)
    if (length(ratio) > 0L) {
      limits <- .percentiles(ratio, probs)
      out$ratio_lower[i] <- limits[1]
      out$ratio_upper[i] <- limits[2]
    }
  }
  out
}

#' Lower and upper percentile of values that may be infinite
#'
#' Interpolating between -Inf and Inf has no value; the limit is then
#' taken to be unbounded on its own side.
#' @noRd
.percentiles <- function(x, probs) {
  limits <- stats::quantile(x, probs = probs, names = FALSE)
  if (is.nan(limits[1])) limits[1] <- -Inf
  if (is.nan(limits[2])) limits[2] <- Inf
  limits
}

#' Comparison columns of the reference group: nothing to compare
#' @noRd
.no_comparison <- function(k) {
  list(ratio_lower = rep(NA_real_, k), ratio_upper = rep(NA_real_, k),
       difference_lower = rep(NA_real_, k),
       difference_upper = rep(NA_real_, k),
       n_ratio = rep(NA_integer_, k), n_difference = rep(NA_integer_, k))
}

#' @export
print.fairness_metrics <- function(x, ...) {
  ref <- attr(x, "reference_group")
  cli::cli_h3("Fairness metrics (reference: {ref})")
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
  if (identical(attr(x, "adjust"), "bonferroni")) {
    level <- format(signif(attr(x, "comparison_level"), 5))
    m <- attr(x, "n_comparisons")
    cli::cli_alert_info(
      "Comparison limits at level {level} (Bonferroni, {m} comparison{?s})."
    )
  }
  NextMethod()
}

#' AUC as the Mann-Whitney statistic
#'
#' Tied scores get their mid-rank, so each tied positive-negative pair
#' counts one half. NA when the group has a single outcome class.
#' @noRd
.compute_auc <- function(pred, lab) {
  # doubles: the integer product n1 * n0 overflows past 2^31 - 1
  n1 <- as.numeric(sum(lab == 1))
  n0 <- as.numeric(sum(lab == 0))
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(pred)
  (sum(r[lab == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
