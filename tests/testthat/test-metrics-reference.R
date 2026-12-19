# Scores rounded to one decimal, so that many records share a score, in
# three groups of unequal size and prevalence.
tied_data <- function() {
  withr::local_seed(2024)
  n <- 360
  grp <- sample(c("A", "B", "C"), n, replace = TRUE, prob = c(0.5, 0.3, 0.2))
  lab <- stats::rbinom(n, 1, c(A = 0.3, B = 0.45, C = 0.6)[grp])
  pred <- round(stats::plogis(stats::rnorm(n, -0.6 + 1.2 * lab)), 1)
  list(pred = pred, lab = lab, grp = grp)
}

# The same quantities from yardstick, group by group. `event_first` says
# whether the event is the first or the second level of the outcome factor.
# brier_class_vec() takes `event_level` from yardstick 1.4.0 on, the
# version given in Suggests; the tests skip with an older yardstick.
yardstick_values <- function(pred, lab, grp, threshold, event_first) {
  lev <- if (event_first) c("1", "0") else c("0", "1")
  event_level <- if (event_first) "first" else "second"
  truth <- factor(lab, levels = lev)
  estimate <- factor(as.integer(pred >= threshold), levels = lev)
  rows <- lapply(sort(unique(grp)), function(g) {
    i <- grp == g
    sens <- yardstick::sens_vec(truth[i], estimate[i],
                                event_level = event_level)
    spec <- yardstick::spec_vec(truth[i], estimate[i],
                                event_level = event_level)
    value <- c(
      selection_rate = yardstick::detection_prevalence_vec(
        truth[i], estimate[i], event_level = event_level
      ),
      tpr = sens,
      fpr = 1 - spec,
      ppv = yardstick::ppv_vec(truth[i], estimate[i],
                               event_level = event_level),
      accuracy = yardstick::accuracy_vec(truth[i], estimate[i]),
      brier = yardstick::brier_class_vec(truth[i], pred[i],
                                         event_level = event_level),
      auc = yardstick::roc_auc_vec(truth[i], pred[i],
                                   event_level = event_level),
      npv = yardstick::npv_vec(truth[i], estimate[i],
                               event_level = event_level),
      fnr = 1 - sens,
      specificity = spec
    )
    data.frame(group = g, metric = names(value), value = unname(value))
  })
  do.call(rbind, rows)
}

all_but_net_benefit <- c("selection_rate", "tpr", "fpr", "ppv", "accuracy",
                         "brier", "auc", "npv", "fnr", "specificity")

test_that("the default is still the seven metrics of 0.1.1", {
  seven <- c("selection_rate", "tpr", "fpr", "ppv", "accuracy", "auc",
             "brier")
  expect_identical(eval(formals(fairness_metrics)$metrics), seven)
  d <- tied_data()
  fm <- fairness_metrics(fairness_data(d$pred, d$lab, d$grp))
  expect_setequal(unique(fm$metric), seven)
  expect_identical(nrow(fm), 21L)
})

test_that("every metric agrees with yardstick, with ties and three groups", {
  skip_if_not_installed("yardstick", "1.4.0")
  d <- tied_data()
  for (threshold in c(0.3, 0.5)) {
    fd <- fairness_data(d$pred, d$lab, d$grp, threshold = threshold)
    fm <- fairness_metrics(fd, metrics = all_but_net_benefit)
    expect_true(all(fm$status == "ok"))
    for (event_first in c(TRUE, FALSE)) {
      ref <- yardstick_values(d$pred, d$lab, d$grp, threshold, event_first)
      expect_identical(fm$group, ref$group)
      expect_identical(fm$metric, ref$metric)
      expect_equal(fm$value, ref$value, tolerance = 1e-12)
    }
  }
})

test_that("a factor outcome gives the same values in either level order", {
  skip_if_not_installed("yardstick", "1.4.0")
  d <- tied_data()
  ref <- yardstick_values(d$pred, d$lab, d$grp, 0.5, event_first = TRUE)
  for (lev in list(c(0, 1), c(1, 0))) {
    fd <- fairness_data(d$pred, factor(d$lab, levels = lev), d$grp)
    fm <- fairness_metrics(fd, metrics = all_but_net_benefit)
    expect_equal(fm$value, ref$value, tolerance = 1e-12)
  }
})

test_that("metrics that yardstick cannot compute are NA here too", {
  skip_if_not_installed("yardstick", "1.4.0")
  # A: no positive outcome; B: no negative outcome; C: no positive
  # prediction; D: no negative prediction
  pred <- c(0.2, 0.7, 0.4, 0.6, 0.8, 0.3, 0.1, 0.2, 0.4, 0.6, 0.9, 0.7)
  lab  <- c(0L, 0L, 0L, 1L, 1L, 1L, 0L, 1L, 0L, 1L, 0L, 1L)
  grp  <- rep(c("A", "B", "C", "D"), each = 3)
  fm <- fairness_metrics(
    fairness_data(pred, lab, grp, reference_group = "A"),
    metrics = c("tpr", "fpr", "ppv", "npv", "fnr", "specificity")
  )
  ref <- suppressWarnings(yardstick_values(pred, lab, grp, 0.5, TRUE))
  ref <- ref[ref$metric %in% fm$metric, ]
  expect_identical(fm$group, ref$group)
  expect_identical(fm$metric, ref$metric)
  # yardstick derives PPV and NPV from sensitivity, specificity and
  # prevalence, so in a group with one outcome class (A and B) it gives NA
  # where the ratio of counts exists; those four values are compared by hand
  same_definition <- !(fm$metric %in% c("ppv", "npv") &
                         fm$group %in% c("A", "B"))
  expect_identical(is.na(fm$value[same_definition]),
                   is.na(ref$value[same_definition]))
  expect_equal(fm$value[same_definition], ref$value[same_definition])
  expect_identical(fm$status == "not_estimable", is.na(fm$value))
  by_hand <- function(g, m) fm$value[fm$group == g & fm$metric == m]
  expect_equal(by_hand("A", "ppv"), 0)
  expect_equal(by_hand("A", "npv"), 1)
  expect_equal(by_hand("B", "ppv"), 1)
  expect_equal(by_hand("B", "npv"), 0)

  na_metrics <- function(g) fm$metric[fm$group == g & is.na(fm$value)]
  expect_setequal(na_metrics("A"), c("tpr", "fnr"))
  expect_setequal(na_metrics("B"), c("fpr", "specificity"))
  expect_setequal(na_metrics("C"), "ppv")
  expect_setequal(na_metrics("D"), "npv")
})

test_that("between-group differences match yardstick's groupwise metrics", {
  skip_if_not_installed("yardstick", "1.4.0")
  # yardstick::demographic_parity() is the largest minus the smallest
  # detection prevalence over the groups, equal_opportunity() the same for
  # sensitivity, and equalized_odds() the larger of the two ranges of
  # sensitivity and specificity. Here: the range of the `difference` column
  # (which is 0 for the reference group) for selection rate, for TPR, and
  # the larger of the ranges for TPR and specificity.
  d <- tied_data()
  df <- data.frame(
    truth = factor(d$lab, levels = c("1", "0")),
    estimate = factor(as.integer(d$pred >= 0.5), levels = c("1", "0")),
    group = d$grp
  )
  dp <- yardstick::demographic_parity(group)(df, truth = truth,
                                             estimate = estimate)$.estimate
  eo <- yardstick::equal_opportunity(group)(df, truth = truth,
                                            estimate = estimate)$.estimate
  eodds <- yardstick::equalized_odds(group)(df, truth = truth,
                                            estimate = estimate)$.estimate

  for (ref_group in c("A", "B", "C")) {
    fd <- fairness_data(d$pred, d$lab, d$grp, reference_group = ref_group)
    fm <- fairness_metrics(fd, metrics = c("selection_rate", "tpr", "fpr",
                                           "specificity"))
    spread <- function(m) diff(range(fm$difference[fm$metric == m]))
    expect_equal(spread("selection_rate"), dp, tolerance = 1e-12)
    expect_equal(spread("tpr"), eo, tolerance = 1e-12)
    expect_equal(max(spread("tpr"), spread("specificity")), eodds,
                 tolerance = 1e-12)
    # a difference in FPR is a difference in specificity with the sign turned
    expect_equal(fm$difference[fm$metric == "fpr"],
                 -fm$difference[fm$metric == "specificity"],
                 tolerance = 1e-12)
  }

  # two groups: the absolute difference of the group that is not the reference
  two <- d$grp != "C"
  df2 <- df[two, ]
  fm2 <- fairness_metrics(
    fairness_data(d$pred[two], d$lab[two], d$grp[two], reference_group = "A"),
    metrics = c("selection_rate", "tpr")
  )
  b <- fm2[fm2$group == "B", ]
  expect_equal(
    abs(b$difference[b$metric == "selection_rate"]),
    yardstick::demographic_parity(group)(df2, truth = truth,
                                         estimate = estimate)$.estimate,
    tolerance = 1e-12
  )
  expect_equal(
    abs(b$difference[b$metric == "tpr"]),
    yardstick::equal_opportunity(group)(df2, truth = truth,
                                        estimate = estimate)$.estimate,
    tolerance = 1e-12
  )
})

# Three groups of ten records at a threshold of 0.2:
#   A: TP 3, FP 2, FN 1, TN 4;  B: TP 2, FP 4, FN 1, TN 3;
#   C: TP 0, FP 4, FN 2, TN 4
counts_data <- function(threshold = 0.2, reference_group = "A") {
  block <- function(tp, fp, fn, tn) {
    list(pred = c(rep(0.6, tp), rep(0.5, fp), rep(0.1, fn), rep(0.05, tn)),
         lab = c(rep(1L, tp), rep(0L, fp), rep(1L, fn), rep(0L, tn)))
  }
  parts <- list(block(3, 2, 1, 4), block(2, 4, 1, 3), block(0, 4, 2, 4))
  fairness_data(unlist(lapply(parts, `[[`, "pred")),
                unlist(lapply(parts, `[[`, "lab")),
                rep(c("A", "B", "C"), each = 10),
                threshold = threshold, reference_group = reference_group)
}

test_that("NPV, FNR, specificity and net benefit match hand counts", {
  fm <- fairness_metrics(counts_data(),
                         metrics = c("net_benefit", "specificity", "npv",
                                     "fnr", "tpr"))
  # fixed order: the seven of 0.1.1 first, the new ones after them
  expect_identical(unique(fm$metric),
                   c("tpr", "npv", "fnr", "specificity", "net_benefit"))
  value <- function(g, m) fm$value[fm$group == g & fm$metric == m]
  count <- function(g, m) fm$n[fm$group == g & fm$metric == m]

  expect_equal(value("A", "npv"), 4 / 5)
  expect_equal(value("B", "npv"), 3 / 4)
  expect_equal(value("C", "npv"), 4 / 6)
  expect_equal(value("A", "fnr"), 1 / 4)
  expect_equal(value("B", "fnr"), 1 / 3)
  expect_equal(value("C", "fnr"), 1)
  expect_equal(value("A", "specificity"), 4 / 6)
  expect_equal(value("B", "specificity"), 3 / 7)
  expect_equal(value("C", "specificity"), 4 / 8)
  # TP / n - FP / n * t / (1 - t) with t / (1 - t) = 0.25
  expect_equal(value("A", "net_benefit"), 0.3 - 0.2 * 0.25)
  expect_equal(value("B", "net_benefit"), 0.2 - 0.4 * 0.25)
  expect_equal(value("C", "net_benefit"), -0.4 * 0.25)

  # n: predicted negatives, positives, negatives, group size
  expect_identical(count("A", "npv"), 5L)
  expect_identical(count("B", "npv"), 4L)
  expect_identical(count("A", "fnr"), 4L)
  expect_identical(count("C", "fnr"), 2L)
  expect_identical(count("B", "specificity"), 7L)
  expect_identical(count("C", "net_benefit"), 10L)
  expect_true(all(fm$status == "ok"))

  # FNR and specificity are the complements of TPR and FPR
  both <- fairness_metrics(counts_data(),
                           metrics = c("tpr", "fpr", "fnr", "specificity"))
  v <- function(m) both$value[both$metric == m]
  expect_equal(v("fnr"), 1 - v("tpr"))
  expect_equal(v("specificity"), 1 - v("fpr"))
})

test_that("net benefit has a ratio only against a positive reference value", {
  fm <- fairness_metrics(counts_data(), metrics = "net_benefit")
  expect_equal(fm$ratio, c(1, 0.1 / 0.25, -0.1 / 0.25))
  expect_equal(fm$difference, c(0, 0.1 - 0.25, -0.1 - 0.25))

  # the net benefit of C is negative: no ratio to it, differences remain
  fm_c <- fairness_metrics(counts_data(reference_group = "C"),
                           metrics = c("net_benefit", "tpr"))
  nb <- fm_c[fm_c$metric == "net_benefit", ]
  expect_true(all(is.na(nb$ratio)))
  expect_equal(nb$difference, c(0.35, 0.2, 0))
  expect_true(all(nb$status == "ok"))

  rpt <- fairness_report(counts_data(reference_group = "C"), fm_c)
  open <- rpt$not_assessed[rpt$not_assessed$metric == "net_benefit", ]
  expect_identical(open$group, c("A", "B"))
  expect_identical(open$reason, rep("reference value is negative", 2))
})

test_that("net benefit is not estimable at a threshold of 1", {
  fm <- fairness_metrics(counts_data(threshold = 1),
                         metrics = c("net_benefit", "selection_rate"))
  nb <- fm[fm$metric == "net_benefit", ]
  expect_identical(nb$value, rep(NA_real_, 3))
  expect_identical(nb$status, rep("not_estimable", 3))
  expect_match(nb$reason, "threshold is 1")
  expect_identical(nb$n, rep(10L, 3))
  expect_true(all(is.na(nb$ratio)))
  expect_true(all(is.na(nb$difference)))
  expect_true(all(fm$status[fm$metric == "selection_rate"] == "ok"))

  # also with scores of exactly 1, where the formula would give -Inf for a
  # false positive
  fd1 <- fairness_data(c(1, 1, 0.3, 0.2, 1, 0.6, 0.4, 0.1),
                       c(1L, 0L, 1L, 0L, 0L, 1L, 0L, 1L),
                       rep(c("A", "B"), each = 4), threshold = 1)
  nb1 <- fairness_metrics(fd1, metrics = "net_benefit", ci = TRUE,
                          n_boot = 30, seed = 1)
  expect_identical(nb1$value, rep(NA_real_, 2))
  expect_identical(nb1$n_boot, c(0L, 0L))
  expect_true(all(is.na(nb1$ci_lower)) && all(is.na(nb1$difference_upper)))

  # at a threshold of 0 everyone is selected and the weight of a false
  # positive is 0: the net benefit is the prevalence
  fm0 <- fairness_metrics(counts_data(threshold = 0), metrics = "net_benefit")
  expect_equal(fm0$value, c(0.4, 0.3, 0.2))
})

test_that("NPV without a negative prediction is not estimable, not zero", {
  fd <- fairness_data(c(0.6, 0.7, 0.8, 0.9, 0.2, 0.7, 0.3, 0.9),
                      c(0L, 1L, 0L, 1L, 0L, 1L, 1L, 0L),
                      rep(c("A", "B"), each = 4), reference_group = "B")
  fm <- fairness_metrics(fd, metrics = c("npv", "selection_rate"))
  a <- fm[fm$group == "A" & fm$metric == "npv", ]
  expect_true(is.na(a$value))
  expect_identical(a$n, 0L)
  expect_identical(a$status, "not_estimable")
  expect_match(a$reason, "no negative predictions")
  expect_true(is.na(a$ratio))
  expect_true(is.na(a$difference))
  expect_equal(fm$value[fm$group == "B" & fm$metric == "npv"], 0.5)
})

test_that("net benefit replicate ratios handle a reference at or below zero", {
  # pairs: 0.1 / -0.05 -> Inf, 0.2 / 0.1 = 2, -0.1 / 0 -> -Inf, and
  # 0 / -0.1 left out. Quartiles of (-Inf, 2, Inf) are -Inf and Inf.
  res <- .comparison_limits(matrix(c(0.1, 0.2, -0.1, 0), nrow = 1),
                            matrix(c(-0.05, 0.1, 0, -0.1), nrow = 1),
                            level = 0.5)
  expect_identical(res$n_ratio, 3L)
  expect_identical(res$ratio_lower, -Inf)
  expect_identical(res$ratio_upper, Inf)
  expect_identical(res$n_difference, 4L)
  # differences 0.15, 0.1, -0.1, 0.1: quartiles of (-0.1, 0.1, 0.1, 0.15)
  expect_equal(res$difference_lower, 0.05)
  expect_equal(res$difference_upper, 0.1125)
})

test_that("the new metrics take part in the bootstrap", {
  withr::local_seed(4)
  n <- 300
  g <- rep(c("A", "B"), each = n / 2)
  y <- stats::rbinom(n, 1, 0.35)
  p <- stats::plogis(stats::rnorm(n, -0.7 + 1.5 * y))
  fd <- fairness_data(p, y, g, threshold = 0.3, reference_group = "A")
  fm <- fairness_metrics(fd, metrics = c("npv", "fnr", "specificity",
                                         "net_benefit", "tpr", "fpr"),
                         ci = TRUE, n_boot = 200, seed = 6)
  expect_true(all(fm$ci_lower <= fm$value & fm$value <= fm$ci_upper))
  expect_identical(fm$n_boot, rep(200L, 12))
  # the complements have mirrored intervals: same resamples, 1 - rate
  row <- function(g, m) fm[fm$group == g & fm$metric == m, ]
  for (grp in c("A", "B")) {
    expect_equal(row(grp, "fnr")$ci_lower, 1 - row(grp, "tpr")$ci_upper)
    expect_equal(row(grp, "fnr")$ci_upper, 1 - row(grp, "tpr")$ci_lower)
    expect_equal(row(grp, "specificity")$ci_lower,
                 1 - row(grp, "fpr")$ci_upper)
  }
  expect_equal(row("B", "fnr")$difference_lower,
               -row("B", "tpr")$difference_upper)
  expect_false(anyNA(fm[fm$group == "B", c("ratio_lower", "ratio_upper")]))
})
