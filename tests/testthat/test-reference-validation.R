# Every number the package reports, computed a second time by other code:
# yardstick for the metrics it has, stats::glm() and confint.default() for
# the calibration models, stats::prop.test() for the Wilson limits, and the
# formulas of the help pages written out for the rest. The values and
# comparisons already checked in test-metrics-reference.R, test-plot-roc.R,
# test-threshold-grid.R and test-calibration-metrics.R are not repeated.
# The bootstrap replay draws its resamples in the way the package does, so
# it checks the values inside each replicate and the percentiles taken
# over the replicates, not the resampling scheme itself.

# Three groups of unequal size and prevalence, scores rounded to one
# decimal so that many records share a score.
ref_records <- function(n = 420, seed = 311) {
  withr::local_seed(seed)
  grp <- sample(c("A", "B", "C"), n, replace = TRUE, prob = c(0.45, 0.3, 0.25))
  lab <- stats::rbinom(n, 1, c(A = 0.35, B = 0.45, C = 0.55)[grp])
  pred <- round(stats::plogis(stats::rnorm(n, -0.5 + 1.3 * lab)), 1)
  list(pred = pred, lab = lab, grp = grp)
}

ten_metrics <- c("selection_rate", "tpr", "fpr", "ppv", "accuracy", "brier",
                 "auc", "npv", "fnr", "specificity")

# The ten metrics yardstick has, for the records of one group. `cls` is the
# predicted class. brier_class_vec() takes `event_level` from 1.4.0 on.
yardstick_group <- function(pred, lab, cls) {
  truth <- factor(lab, levels = c("0", "1"))
  estimate <- factor(cls, levels = c("0", "1"))
  sens <- yardstick::sens_vec(truth, estimate, event_level = "second")
  spec <- yardstick::spec_vec(truth, estimate, event_level = "second")
  c(
    selection_rate = yardstick::detection_prevalence_vec(
      truth, estimate, event_level = "second"
    ),
    tpr = sens,
    fpr = 1 - spec,
    ppv = yardstick::ppv_vec(truth, estimate, event_level = "second"),
    accuracy = yardstick::accuracy_vec(truth, estimate),
    brier = yardstick::brier_class_vec(truth, pred, event_level = "second"),
    auc = yardstick::roc_auc_vec(truth, pred, event_level = "second"),
    npv = yardstick::npv_vec(truth, estimate, event_level = "second"),
    fnr = 1 - sens,
    specificity = spec
  )
}

# Net benefit as Vickers and Elkin (2006) define it: the true positives
# per record minus the false positives per record weighted by the odds of
# the threshold probability.
vickers_elkin <- function(pred, lab, threshold) {
  n <- length(lab)
  true_pos <- sum(pred >= threshold & lab == 1)
  false_pos <- sum(pred >= threshold & lab == 0)
  true_pos / n - false_pos / n * (threshold / (1 - threshold))
}

test_that("ratio and difference of every metric follow from yardstick", {
  skip_if_not_installed("yardstick", "1.4.0")
  d <- ref_records()
  groups <- c("A", "B", "C")
  threshold <- 0.4
  yd <- vapply(groups, function(g) {
    i <- d$grp == g
    yardstick_group(d$pred[i], d$lab[i], as.integer(d$pred[i] >= threshold))
  }, numeric(length(ten_metrics)))

  for (ref_group in groups) {
    fd <- fairness_data(d$pred, d$lab, d$grp, threshold = threshold,
                        reference_group = ref_group)
    fm <- fairness_metrics(fd, metrics = ten_metrics)
    expect_identical(attr(fm, "reference_group"), ref_group)
    for (g in groups) {
      rows <- fm[fm$group == g, ]
      expect_identical(rows$metric, ten_metrics)
      expect_equal(rows$value, unname(yd[, g]), tolerance = 1e-12)
      expect_equal(rows$ratio, unname(yd[, g] / yd[, ref_group]),
                   tolerance = 1e-12)
      expect_equal(rows$difference, unname(yd[, g] - yd[, ref_group]),
                   tolerance = 1e-12)
    }
  }
})

test_that("net benefit is the formula of Vickers and Elkin (2006)", {
  d <- ref_records()
  groups <- c("A", "B", "C")
  # one threshold for all groups, at several values
  for (threshold in c(0.1, 0.25, 0.5, 0.8)) {
    fd <- fairness_data(d$pred, d$lab, d$grp, threshold = threshold,
                        reference_group = "A")
    fm <- fairness_metrics(fd, metrics = "net_benefit")
    want <- vapply(groups, function(g) {
      vickers_elkin(d$pred[d$grp == g], d$lab[d$grp == g], threshold)
    }, numeric(1))
    expect_equal(fm$value, unname(want), tolerance = 1e-12)
    expect_equal(fm$difference, unname(want - want[["A"]]),
                 tolerance = 1e-12)
    if (want[["A"]] > 0) {
      expect_equal(fm$ratio, unname(want / want[["A"]]), tolerance = 1e-12)
    } else {
      expect_true(all(is.na(fm$ratio)))
    }
  }

  # a threshold for each group: each group at its own
  by_group <- c(A = 0.3, B = 0.5, C = 0.2)
  fm <- fairness_metrics(
    fairness_data(d$pred, d$lab, d$grp, threshold = by_group,
                  reference_group = "B"),
    metrics = "net_benefit"
  )
  want <- vapply(groups, function(g) {
    vickers_elkin(d$pred[d$grp == g], d$lab[d$grp == g], by_group[[g]])
  }, numeric(1))
  expect_equal(fm$value, unname(want), tolerance = 1e-12)
  expect_equal(fm$difference, unname(want - want[["B"]]), tolerance = 1e-12)

  # two reference points of decision curve analysis: selecting everyone
  # gives prevalence - (1 - prevalence) * odds, selecting no one gives 0
  everyone <- fairness_metrics(
    fairness_data(pmax(d$pred, 0.3), d$lab, d$grp, threshold = 0.3),
    metrics = "net_benefit"
  )
  prevalence <- as.numeric(tapply(d$lab, d$grp, mean))
  expect_equal(everyone$value, prevalence - (1 - prevalence) * 0.3 / 0.7,
               tolerance = 1e-12)
  no_one <- fairness_metrics(
    fairness_data(pmin(d$pred, 0.6), d$lab, d$grp, threshold = 0.7),
    metrics = "net_benefit"
  )
  expect_identical(no_one$value, c(0, 0, 0))
})

test_that("all bootstrap limits equal a replay with yardstick metrics", {
  skip_if_not_installed("yardstick", "1.4.0")
  d <- ref_records()
  groups <- c("A", "B", "C")
  threshold <- 0.4
  n_boot <- 60L
  level <- 0.9
  metrics <- c(ten_metrics, "net_benefit")
  fd <- fairness_data(d$pred, d$lab, d$grp, threshold = threshold,
                      reference_group = "B")
  fm <- fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = n_boot,
                         ci_level = level, seed = 2718)

  # the replay: groups in sorted order, one draw of the group's records
  # per replicate, from the generators that `seed` stands for
  reps <- withr::with_seed(
    2718,
    lapply(groups, function(g) {
      pred <- d$pred[d$grp == g]
      lab <- d$lab[d$grp == g]
      vapply(seq_len(n_boot), function(b) {
        i <- sample.int(length(lab), replace = TRUE)
        c(yardstick_group(pred[i], lab[i], as.integer(pred[i] >= threshold)),
          net_benefit = vickers_elkin(pred[i], lab[i], threshold))
      }, numeric(length(metrics)))
    }),
    .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"
  )
  names(reps) <- groups
  # every replicate has both outcomes and both predicted classes, so no
  # value is missing and each limit rests on all replicates
  expect_false(anyNA(unlist(reps)))
  expect_identical(fm$n_boot, rep(n_boot, 33L))

  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
  limits <- function(x) {
    unname(t(apply(x, 1, stats::quantile, probs = probs, names = FALSE,
                   na.rm = TRUE)))
  }
  # The ratio of a pair as the help page states it: infinite against a
  # reference value of zero, left out when the group's value is zero
  # too. A rate is never negative, and the net benefit of the reference
  # group is above zero in every replicate here, so its rule for a
  # reference value at or below zero does not come into play.
  expect_true(all(reps$B["net_benefit", ] > 0))
  expect_true(any(reps$B["fnr", ] == 0))
  pair_ratio <- function(value, reference) {
    out <- value / reference
    out[reference == 0] <- ifelse(value[reference == 0] > 0, Inf, NA_real_)
    out
  }
  for (g in groups) {
    rows <- fm[fm$group == g, ]
    expect_identical(rows$metric, metrics)
    own <- limits(reps[[g]])
    expect_equal(rows$ci_lower, own[, 1], tolerance = 1e-12)
    expect_equal(rows$ci_upper, own[, 2], tolerance = 1e-12)
    if (g == "B") next
    # replicate b of the group against replicate b of the reference
    pairs <- pair_ratio(reps[[g]], reps$B)
    ratio <- limits(pairs)
    difference <- limits(reps[[g]] - reps$B)
    expect_equal(rows$ratio_lower, ratio[, 1], tolerance = 1e-12)
    expect_equal(rows$ratio_upper, ratio[, 2], tolerance = 1e-12)
    expect_equal(rows$difference_lower, difference[, 1], tolerance = 1e-12)
    expect_equal(rows$difference_upper, difference[, 2], tolerance = 1e-12)
    expect_identical(rows$n_boot_ratio,
                     as.integer(rowSums(!is.na(pairs))))
    expect_identical(rows$n_boot_difference, rep(n_boot, 11L))
  }

  # Bonferroni: the comparison limits at 1 - (1 - level) / m, with m the
  # 2 comparisons times 11 metrics, the limits of each group unchanged
  adj <- suppressMessages(
    fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = n_boot,
                     ci_level = level, seed = 2718, adjust = "bonferroni")
  )
  expect_identical(attr(adj, "n_comparisons"), 22L)
  expect_equal(attr(adj, "comparison_level"), 1 - 0.1 / 22)
  expect_identical(adj$ci_lower, fm$ci_lower)
  expect_identical(adj$ci_upper, fm$ci_upper)
  probs <- c(0.1 / 22 / 2, 1 - 0.1 / 22 / 2)
  rows <- adj[adj$group == "C", ]
  ratio <- limits(pair_ratio(reps$C, reps$B))
  difference <- limits(reps$C - reps$B)
  expect_equal(rows$ratio_lower, ratio[, 1], tolerance = 1e-12)
  expect_equal(rows$ratio_upper, ratio[, 2], tolerance = 1e-12)
  expect_equal(rows$difference_lower, difference[, 1], tolerance = 1e-12)
  expect_equal(rows$difference_upper, difference[, 2], tolerance = 1e-12)
})

test_that("calibration estimates and limits are those of stats::glm()", {
  withr::local_seed(905)
  n <- c(A = 180L, B = 140L, C = 110L)
  g <- rep(names(n), n)
  p <- stats::rbeta(sum(n), 2, 3)
  shift <- c(A = 0, B = 0.5, C = -0.4)[g]
  steep <- c(A = 1, B = 0.7, C = 1.3)[g]
  y <- stats::rbinom(sum(n), 1, stats::plogis(shift + steep * stats::qlogis(p)))
  level <- 0.9
  cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"),
                            ci_level = level)
  expect_true(all(cm$status == "ok"))
  z <- stats::qnorm(1 - (1 - level) / 2)

  # the two models of the help page, iterated until the estimates no
  # longer change, with the Wald limits of confint.default()
  full <- stats::glm.control(epsilon = 1e-12, maxit = 100)
  ref <- lapply(names(n), function(grp) {
    yy <- y[g == grp]
    lp <- stats::qlogis(p[g == grp])
    in_large <- stats::glm(yy ~ 1, offset = lp, family = stats::binomial(),
                           control = full)
    slope <- stats::glm(yy ~ lp, family = stats::binomial(), control = full)
    list(
      intercept = unname(stats::coef(in_large)[1]),
      intercept_se = unname(sqrt(diag(stats::vcov(in_large)))[1]),
      intercept_ci = unname(
        stats::confint.default(in_large, level = level)[1, ]
      ),
      slope = unname(stats::coef(slope)[2]),
      slope_se = unname(sqrt(diag(stats::vcov(slope)))[2]),
      slope_ci = unname(stats::confint.default(slope, level = level)["lp", ]),
      # O/E with the limits of the help page: the standard error of
      # log(O / E) is that of a binomial count O over O itself
      observed = sum(yy), expected = sum(p[g == grp]), size = length(yy)
    )
  })
  names(ref) <- names(n)

  # calibration_metrics() stops its fits at a relative change in deviance
  # of 1e-10, and the fits here run on until the estimates no longer
  # change. The standard errors of the package come from the information
  # at its fitted probabilities; taken from the weights of the last
  # iteration, as vcov() does, the limits would differ in about the fifth
  # or sixth digit.
  for (grp in names(n)) {
    r <- ref[[grp]]
    row <- function(metric) cm[cm$group == grp & cm$metric == metric, ]
    int <- row("calibration_intercept")
    expect_equal(int$value, r$intercept, tolerance = 1e-8)
    expect_equal(c(int$ci_lower, int$ci_upper), r$intercept_ci,
                 tolerance = 1e-8)
    slp <- row("calibration_slope")
    expect_equal(slp$value, r$slope, tolerance = 1e-8)
    expect_equal(c(slp$ci_lower, slp$ci_upper), r$slope_ci, tolerance = 1e-8)

    oe <- row("oe_ratio")
    share <- r$observed / r$size
    se_log <- sqrt(r$size * share * (1 - share)) / r$observed
    expect_equal(oe$value, r$observed / r$expected, tolerance = 1e-12)
    expect_equal(oe$ci_lower, exp(log(r$observed / r$expected) - z * se_log),
                 tolerance = 1e-12)
    expect_equal(oe$ci_upper, exp(log(r$observed / r$expected) + z * se_log),
                 tolerance = 1e-12)
    expect_identical(oe$events, as.integer(r$observed))
    expect_equal(oe$expected, r$expected, tolerance = 1e-12)

    if (grp == "A") next
    a <- ref$A
    # independent groups: the variances of the two estimates add
    d_int <- r$intercept - a$intercept
    half <- z * sqrt(r$intercept_se^2 + a$intercept_se^2)
    expect_equal(int$difference, d_int, tolerance = 1e-8)
    expect_equal(c(int$difference_lower, int$difference_upper),
                 d_int + c(-half, half), tolerance = 1e-8)
    d_slope <- r$slope - a$slope
    half <- z * sqrt(r$slope_se^2 + a$slope_se^2)
    expect_equal(slp$difference, d_slope, tolerance = 1e-8)
    expect_equal(c(slp$difference_lower, slp$difference_upper),
                 d_slope + c(-half, half), tolerance = 1e-8)

    share_a <- a$observed / a$size
    se_a <- sqrt(a$size * share_a * (1 - share_a)) / a$observed
    ratio <- (r$observed / r$expected) / (a$observed / a$expected)
    half <- z * sqrt(se_log^2 + se_a^2)
    expect_equal(oe$ratio, ratio, tolerance = 1e-12)
    expect_equal(c(oe$ratio_lower, oe$ratio_upper),
                 exp(log(ratio) + c(-half, half)), tolerance = 1e-12)
  }
})

test_that("the bin shares and Wilson limits match stats::prop.test()", {
  withr::local_seed(64)
  n <- 360L
  pred <- stats::rbeta(n, 2, 4)
  lab <- stats::rbinom(n, 1, pred)
  grp <- rep(c("A", "B", "C"), each = n / 3)
  fd <- fairness_data(pred, lab, grp)

  for (binning in c("equal_width", "quantile")) {
    for (level in c(0.95, 0.8)) {
      drawn <- suppressMessages(
        plot_calibration(fd, n_bins = 6L, binning = binning, ci = TRUE,
                         ci_level = level)
      )$data
      # the bins once more: counts of records and of events in each;
      # predictions that fall on a bin edge are tested in
      # test-plot-calibration.R
      want <- list()
      for (g in c("A", "B", "C")) {
        p_g <- pred[grp == g]
        y_g <- lab[grp == g]
        probs <- seq(0, 1, length.out = 7)
        breaks <- if (binning == "quantile") {
          unique(stats::quantile(p_g, probs = probs, names = FALSE))
        } else {
          probs
        }
        bin <- cut(p_g, breaks, include.lowest = TRUE)
        size <- as.integer(table(bin))
        events <- as.integer(tapply(y_g, bin, sum))
        mean_pred <- as.numeric(tapply(p_g, bin, mean))
        for (k in which(size >= 2L)) {
          # without the continuity correction: the Wilson score interval
          score <- suppressWarnings(
            stats::prop.test(events[k], size[k], conf.level = level,
                             correct = FALSE)
          )
          want <- c(want, list(data.frame(
            group = g, bin_mid = mean_pred[k], n = size[k],
            observed_rate = unname(score$estimate),
            rate_lower = score$conf.int[1], rate_upper = score$conf.int[2]
          )))
        }
      }
      want <- do.call(rbind, want)
      info <- paste(binning, level)
      expect_identical(drawn$group, want$group, info = info)
      expect_identical(drawn$n, want$n, info = info)
      expect_equal(drawn$bin_mid, want$bin_mid, tolerance = 1e-12, info = info)
      expect_equal(drawn$observed_rate, want$observed_rate, tolerance = 1e-12,
                   info = info)
      expect_equal(drawn$rate_lower, want$rate_lower, tolerance = 1e-10,
                   info = info)
      expect_equal(drawn$rate_upper, want$rate_upper, tolerance = 1e-10,
                   info = info)
    }
  }
})

test_that("threshold_optimize() reports yardstick's values at its thresholds", {
  skip_if_not_installed("yardstick", "1.4.0")
  d <- ref_records()
  groups <- c("A", "B", "C")
  seven <- c("selection_rate", "tpr", "fpr", "ppv", "accuracy", "brier", "auc")
  fd <- fairness_data(d$pred, d$lab, d$grp, threshold = 0.5,
                      reference_group = "A")
  truth <- factor(d$lab, levels = c("0", "1"))
  class_at <- function(thresholds) {
    as.integer(d$pred >= thresholds[d$grp])
  }
  by_group <- function(cls) {
    vapply(groups, function(g) {
      i <- d$grp == g
      yardstick_group(d$pred[i], d$lab[i], cls[i])[seven]
    }, numeric(length(seven)))
  }

  for (objective in c("equalized_odds", "demographic_parity")) {
    mit <- threshold_optimize(fd, objective = objective)
    expect_identical(mit$status, "optimized", info = objective)
    expect_identical(names(mit$thresholds), groups)

    before <- class_at(c(A = 0.5, B = 0.5, C = 0.5))
    after <- class_at(mit$thresholds)
    expect_equal(
      mit$accuracy_before,
      yardstick::accuracy_vec(truth, factor(before, levels = c("0", "1"))),
      tolerance = 1e-12
    )
    expect_equal(
      mit$accuracy_after,
      yardstick::accuracy_vec(truth, factor(after, levels = c("0", "1"))),
      tolerance = 1e-12
    )
    yd_before <- by_group(before)
    yd_after <- by_group(after)
    for (g in groups) {
      expect_equal(mit$before$value[mit$before$group == g],
                   unname(yd_before[, g]), tolerance = 1e-12)
      rows <- mit$after[mit$after$group == g, ]
      expect_identical(rows$metric, seven)
      expect_equal(rows$value, unname(yd_after[, g]), tolerance = 1e-12)
      expect_equal(rows$ratio, unname(yd_after[, g] / yd_after[, "A"]),
                   tolerance = 1e-12)
      expect_equal(rows$difference, unname(yd_after[, g] - yd_after[, "A"]),
                   tolerance = 1e-12)
    }
    # the returned thresholds, given to fairness_data(), give `$after`
    again <- fairness_metrics(
      fairness_data(d$pred, d$lab, d$grp, threshold = mit$thresholds,
                    reference_group = "A")
    )
    expect_equal(again$value, mit$after$value, tolerance = 1e-12)
  }
})

test_that("intersectional cells have the yardstick values of their records", {
  skip_if_not_installed("yardstick", "1.4.0")
  d <- ref_records(n = 480, seed = 77)
  withr::local_seed(78)
  sex <- sample(c("F", "M"), length(d$lab), replace = TRUE)
  cell <- paste(d$grp, sex, sep = " x ")
  fm <- intersectional_fairness(d$pred, d$lab, group = d$grp, sex = sex,
                                threshold = 0.4, reference_group = "B x M")
  cells <- sort(unique(cell))
  expect_identical(unique(fm$group), cells)
  seven <- c("selection_rate", "tpr", "fpr", "ppv", "accuracy", "brier", "auc")
  yd <- vapply(cells, function(k) {
    i <- cell == k
    yardstick_group(d$pred[i], d$lab[i], as.integer(d$pred[i] >= 0.4))[seven]
  }, numeric(length(seven)))
  for (k in cells) {
    rows <- fm[fm$group == k, ]
    expect_identical(rows$metric, seven)
    expect_equal(rows$value, unname(yd[, k]), tolerance = 1e-12)
    expect_equal(rows$ratio, unname(yd[, k] / yd[, "B x M"]),
                 tolerance = 1e-12)
    expect_equal(rows$difference, unname(yd[, k] - yd[, "B x M"]),
                 tolerance = 1e-12)
  }
})

test_that("n counts the records behind each metric", {
  d <- ref_records()
  threshold <- 0.4
  fm <- fairness_metrics(
    fairness_data(d$pred, d$lab, d$grp, threshold = threshold),
    metrics = c(ten_metrics, "net_benefit")
  )
  for (g in c("A", "B", "C")) {
    lab <- d$lab[d$grp == g]
    sel <- d$pred[d$grp == g] >= threshold
    counts <- table(factor(lab, levels = 0:1),
                    factor(sel, levels = c(FALSE, TRUE)))
    size <- sum(counts)
    want <- c(
      selection_rate = size, tpr = sum(counts["1", ]),
      fpr = sum(counts["0", ]), ppv = sum(counts[, "TRUE"]),
      accuracy = size, brier = size, auc = min(rowSums(counts)),
      npv = sum(counts[, "FALSE"]), fnr = sum(counts["1", ]),
      specificity = sum(counts["0", ]), net_benefit = size
    )
    rows <- fm[fm$group == g, ]
    expect_identical(rows$n, as.integer(want[rows$metric]))
  }
})
