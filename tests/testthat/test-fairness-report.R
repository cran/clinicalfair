test_that("fairness_report detects violations", {
  data(compas_sim, package = "clinicalfair")
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  rpt <- fairness_report(fd)
  expect_s3_class(rpt, "fairness_report")
  expect_true(nrow(rpt$flags) > 0)  # COMPAS has known bias
  expect_no_error(cli::cli_fmt(print(rpt)))
})

test_that("fairness_report with no violations", {
  set.seed(1)
  pred <- runif(200)
  lab <- rbinom(200, 1, 0.3)
  grp <- rep(c("A", "B"), 100)
  fd <- fairness_data(pred, lab, grp)
  rpt <- fairness_report(fd)
  expect_s3_class(rpt, "fairness_report")
  # the elements of 0.1.1 keep their positions; $not_assessed comes last
  expect_identical(names(rpt), c("summary", "flags", "recommendation",
                                 "reference_group", "not_assessed"))
  expect_equal(nrow(rpt$not_assessed), 0L)
  # a ratio screen says where the ratios are, not that the model is fair
  expect_match(rpt$recommendation, "^No ratio outside \\[0.8, 1.25\\]")
  expect_no_match(rpt$recommendation, "violation")
  expect_no_match(rpt$recommendation, "four-fifths")
  # the columns keep their types when there is nothing to list
  expect_type(rpt$not_assessed$group, "character")
  expect_type(rpt$not_assessed$metric, "character")
  expect_type(rpt$not_assessed$reason, "character")
})

test_that("comparisons without a ratio are listed, not cleared", {
  p <- rep(0.5, 4)
  y <- c(0L, 1L, 0L, 0L)
  g <- c("A", "A", "B", "B")

  rpt <- fairness_report(fairness_data(p, y, g, reference_group = "A"))
  expect_equal(rpt$not_assessed$group, c("B", "B"))
  expect_setequal(rpt$not_assessed$metric, c("tpr", "auc"))
  expect_equal(unique(rpt$not_assessed$reason), "not estimable in this group")
  expect_false(any(rpt$flags$metric %in% c("tpr", "auc")))
  expect_match(rpt$recommendation,
               "2 comparisons could not be assessed and are not cleared")
  expect_match(cli::cli_fmt(print(rpt)), "not assessed", all = FALSE)

  # with B as reference nothing is flagged, yet nothing is cleared either
  rpt_b <- fairness_report(fairness_data(p, y, g, reference_group = "B"))
  reason <- stats::setNames(rpt_b$not_assessed$reason,
                            rpt_b$not_assessed$metric)
  expect_equal(reason[["tpr"]], "not estimable in the reference group")
  expect_equal(reason[["ppv"]], "reference value is zero")
  expect_equal(nrow(rpt_b$flags), 0L)
  expect_no_match(rpt_b$recommendation, "^No fairness violations detected")
  expect_match(rpt_b$recommendation,
               "4 comparisons could not be assessed and are not cleared")
})

test_that("two values of zero are listed, neither flagged nor cleared", {
  # identical groups, with FPR 0 and TPR 1 in both
  p <- rep(c(rep(0.1, 30), rep(0.9, 30)), 2)
  y <- rep(c(rep(0L, 30), rep(1L, 30)), 2)
  g <- rep(c("A", "B"), each = 60)
  rpt <- fairness_report(fairness_data(p, y, g, reference_group = "A"))
  expect_equal(rpt$not_assessed$metric, "fpr")
  expect_equal(rpt$not_assessed$reason, "both values are zero")
  expect_equal(nrow(rpt$flags), 0L)
  expect_match(rpt$recommendation,
               "1 comparison could not be assessed and is not cleared")
})

test_that("a metric missing in both groups is not estimable in either", {
  # neither A (the reference) nor B has a positive record
  fd <- fairness_data(c(0.2, 0.6, 0.4, 0.7, 0.3, 0.9),
                      c(0L, 0L, 0L, 0L, 1L, 1L),
                      rep(c("A", "B", "C"), each = 2), reference_group = "A")
  rpt <- fairness_report(fd, fairness_metrics(fd, metrics = "tpr"))
  reason <- stats::setNames(rpt$not_assessed$reason, rpt$not_assessed$group)
  expect_equal(reason[["B"]], "not estimable in either group")
  expect_equal(reason[["C"]], "not estimable in the reference group")
})

test_that("a flagged selection rate is described by its ratio", {
  set.seed(42)
  fd <- fairness_data(
    predictions = c(runif(100, 0.2, 0.8), runif(100, 0.3, 0.9)),
    labels = c(rbinom(100, 1, 0.3), rbinom(100, 1, 0.5)),
    protected_attr = rep(c("A", "B"), each = 100)
  )
  rpt <- fairness_report(fd)
  expect_setequal(rpt$flags$metric, c("selection_rate", "fpr", "ppv"))
  # the interval of such a ratio can be inconclusive, and the reference
  # need not have the highest rate: the text gives the side of the band
  # and names no rule
  expect_match(rpt$recommendation, paste(
    "^1 selection-rate ratio to the reference group is below 0\\.8\\.",
    "2 ratios of other metrics to the reference group are outside",
    "the \\[0\\.8, 1\\.25\\] band"
  ))
  expect_no_match(rpt$recommendation, "violat")
  expect_no_match(rpt$recommendation, "four-fifths")

  other <- fairness_report(fd, fairness_metrics(fd, metrics = c("fpr", "ppv")))
  expect_equal(nrow(other$flags), 2L)
  expect_no_match(other$recommendation, "selection-rate")
})

# Records whose selection rates at threshold 0.5 are the named counts out
# of 100 records per group
selection_counts <- function(counts, reference_group) {
  p <- unlist(lapply(counts, function(k) rep(c(0.9, 0.1), c(k, 100L - k))),
              use.names = FALSE)
  fairness_data(p, rep(c(1L, 0L), 50L * length(counts)),
                rep(names(counts), each = 100L),
                reference_group = reference_group)
}

test_that("selection-rate ratios are counted on each side of the band", {
  # against B, A's rate of 0.6 is above the band, C's and D's of 0.3 below
  fd <- selection_counts(c(A = 60L, B = 40L, C = 30L, D = 30L), "B")
  rpt <- fairness_report(fd, fairness_metrics(fd, "selection_rate"))
  expect_identical(rpt$flags$group, c("A", "C", "D"))
  expect_match(rpt$recommendation, paste(
    "^2 selection-rate ratios to the reference group are below 0\\.8\\.",
    "1 selection-rate ratio to the reference group is above 1\\.25\\.",
    "Rates at the decision threshold"
  ))

  # the four-fifths rule compares with the highest rate, the reference
  # group only by default: against B, C is not flagged although its rate
  # is 0.66 times that of A, as the help pages say
  fd <- selection_counts(c(A = 50L, B = 41L, C = 33L), "B")
  fm <- fairness_metrics(fd, "selection_rate")
  expect_equal(fm$ratio[fm$group != "B"], c(50 / 41, 33 / 41))
  expect_equal(round(fm$ratio[fm$group != "B"], 3), c(1.22, 0.805))
  expect_equal(nrow(fairness_report(fd, fm)$flags), 0L)
})

test_that("fairness_report needs a fairness_metrics object", {
  set.seed(42)
  fd <- fairness_data(
    predictions = c(runif(100, 0.2, 0.8), runif(100, 0.3, 0.9)),
    labels = c(rbinom(100, 1, 0.3), rbinom(100, 1, 0.5)),
    protected_attr = rep(c("A", "B"), each = 100)
  )
  fm <- fairness_metrics(fd)
  expect_gt(nrow(fairness_report(fd, fm)$flags), 0L)
  # other tables are refused; one without the reference group used to be
  # reported as free of violations
  expect_error(fairness_report(fd, as.data.frame(fm)), "fairness_metrics")
  expect_error(
    fairness_report(fd, data.frame(group = "A", metric = "tpr", value = 1)),
    "fairness_metrics"
  )
  no_ref <- fm
  attr(no_ref, "reference_group") <- NULL
  expect_error(fairness_report(fd, no_ref), "reference group")
  # selecting columns keeps the class too, but the report needs these four;
  # without them the report stopped elsewhere or gave a wrong count
  for (col in c("group", "metric", "value", "ratio")) {
    expect_error(fairness_report(fd, fm[, names(fm) != col]),
                 "fairness_metrics")
  }
  # selecting rows keeps the class and the reference group
  expect_equal(nrow(fairness_report(fd, fm[fm$metric != "brier", ])$flags),
               nrow(fairness_report(fd, fm)$flags))
  # but with only the reference group left there is nothing to clear
  ref_only <- fm[fm$group == attr(fm, "reference_group"), ]
  expect_error(fairness_report(fd, ref_only), "no comparison")
  expect_error(fairness_report(fd, fm[0, ]), "no comparison")
})


# The printed report as one line, so that a match does not depend on
# where cli wraps the text
printed_report <- function(rpt) {
  gsub("[[:space:]]+", " ", paste(cli::cli_fmt(print(rpt)), collapse = " "))
}

# A metrics object with intervals whose ratios and ratio limits are then
# set by hand, one row of the group that is not the reference at a time.
report_with_limits <- function(ratio, lower, upper) {
  k <- length(ratio)
  withr::local_seed(42)
  fd <- fairness_data(
    predictions = c(runif(100, 0.2, 0.8), runif(100, 0.3, 0.9)),
    labels = c(rbinom(100, 1, 0.3), rbinom(100, 1, 0.5)),
    protected_attr = rep(c("A", "B"), each = 100),
    reference_group = "A"
  )
  metrics <- c("selection_rate", "tpr", "fpr", "ppv", "accuracy", "brier",
               "auc", "npv", "fnr", "specificity")[seq_len(k)]
  fm <- fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = 20,
                         seed = 1)
  b <- which(fm$group == "B")
  fm$ratio[b] <- ratio
  fm$ratio_lower[b] <- lower
  fm$ratio_upper[b] <- upper
  fairness_report(fd, fm)
}

test_that("with intervals each ratio is outside, within or inconclusive", {
  rpt <- report_with_limits(
    ratio = c(0.5, 1.5, 1.0, 0.9, 0.7, 1.0, 1.0, 2.0, 1.1, 1.3),
    lower = c(0.4, 1.3, 0.85, 0.7, 0.5, 0.5, 0.8, 1.3, 0.9, 1.25),
    upper = c(0.7, 1.9, 1.2, 1.1, 0.85, 2.0, 1.25, Inf, Inf, 1.6)
  )
  expect_identical(names(rpt), c("summary", "flags", "recommendation",
                                 "reference_group", "not_assessed",
                                 "comparisons"))
  cmp <- rpt$comparisons
  expect_identical(names(cmp), c("group", "metric", "ratio", "ratio_lower",
                                 "ratio_upper", "classification", "reason"))
  expect_identical(cmp$group, rep("B", 10))
  expect_identical(cmp$classification, c(
    "outside",       # 0.4 to 0.7: wholly below 0.8
    "outside",       # 1.3 to 1.9: wholly above 1.25
    "within",        # 0.85 to 1.2
    "inconclusive",  # 0.7 to 1.1 crosses 0.8
    "inconclusive",  # 0.5 to 0.85: the ratio is outside, its interval is not
    "inconclusive",  # 0.5 to 2 holds the whole band
    "within",        # 0.8 to 1.25: the band limits belong to the band
    "outside",       # 1.3 to Inf
    "inconclusive",  # 0.9 to Inf
    "inconclusive"   # 1.25 to 1.6 touches the band
  ))
  expect_true(all(is.na(cmp$reason)))
  # the flags are the ratios outside the band, whatever their intervals
  expect_identical(rpt$flags$metric, c("selection_rate", "tpr", "accuracy",
                                       "npv", "specificity"))
  expect_s3_class(rpt$flags, "fairness_metrics")
  expect_equal(nrow(rpt$not_assessed), 0L)

  expect_match(rpt$recommendation,
               "^1 selection-rate ratio to the reference group is below 0.8")
  expect_match(rpt$recommendation,
               "4 ratios of other metrics to the reference group are outside")
  expect_match(rpt$recommendation, paste0(
    "Of the 10 ratio intervals, 3 lie wholly outside ",
    "\\[0.8, 1.25\\], 5 cross a band limit and are inconclusive, and 2 ",
    "lie wholly within it\\.$"
  ))
  expect_no_match(rpt$recommendation, "No ratio")
  printed <- cli::cli_fmt(print(rpt))
  expect_match(printed, "outside", all = FALSE)
  expect_match(printed, "inconclusive", all = FALSE)
  expect_match(printed, "within", all = FALSE)
})

test_that("the recommendation counts the intervals in each class", {
  all_within <- report_with_limits(ratio = c(1, 0.9), lower = c(0.9, 0.8),
                                   upper = c(1.1, 1.0))
  expect_equal(nrow(all_within$flags), 0L)
  expect_identical(all_within$comparisons$classification,
                   c("within", "within"))
  expect_identical(all_within$recommendation, paste(
    "No ratio outside [0.8, 1.25]: every ratio is within the band.",
    "Of the 2 ratio intervals, 0 lie wholly outside [0.8, 1.25], 0",
    "cross a band limit and are inconclusive, and 2 lie wholly within it."
  ))
  expect_no_match(all_within$recommendation, "violation")

  # a ratio outside the band is flagged although its interval is not
  open <- report_with_limits(ratio = c(1, 0.7), lower = c(0.9, 0.5),
                             upper = c(1.1, 1.0))
  expect_identical(open$flags$metric, "tpr")
  expect_identical(open$comparisons$classification,
                   c("within", "inconclusive"))
  expect_match(open$recommendation,
               "^1 ratio of other metrics to the reference group is outside")
  # one of a kind takes the singular
  expect_match(open$recommendation, paste0(
    "Of the 2 ratio intervals, 0 lie wholly outside ",
    "\\[0.8, 1.25\\], 1 crosses a band limit and is inconclusive, and 1 ",
    "lies wholly within it\\.$"
  ))
  printed <- cli::cli_fmt(print(open))
  expect_match(printed, "1 disparity flag", all = FALSE)
  expect_match(printed, "inconclusive", all = FALSE)
})

test_that("a ratio without limits is kept in the comparisons, unclassified", {
  rpt <- report_with_limits(ratio = c(0.5, NA, 1.0),
                            lower = c(0.4, NA, NA),
                            upper = c(0.7, NA, NA))
  expect_identical(rpt$comparisons$metric, c("selection_rate", "fpr"))
  expect_identical(rpt$comparisons$classification, c("outside", NA))
  expect_identical(rpt$comparisons$reason, c(NA, "ratio has no interval"))
  # the comparison without a ratio is not assessed, with or without limits
  expect_identical(rpt$not_assessed$metric, "tpr")
  expect_identical(rpt$flags$metric, "selection_rate")
  expect_match(rpt$recommendation,
               "1 comparison could not be assessed and is not cleared")
  expect_match(rpt$recommendation, paste0(
    "Of the 1 ratio interval, 1 lies wholly outside \\[0.8, 1.25\\], ",
    "0 cross a band limit and are inconclusive, and 0 lie wholly within ",
    "it\\. 1 ratio has no interval\\.$"
  ))
  printed <- cli::cli_fmt(print(rpt))
  expect_match(printed, "1 ratio(s) without an interval", fixed = TRUE,
               all = FALSE)
  expect_match(printed, "B / fpr: ratio = 1 (ratio has no interval)",
               fixed = TRUE, all = FALSE)
})

test_that("fairness_report passes the interval arguments on", {
  data(compas_sim, package = "clinicalfair")
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  withr::local_seed(3)
  state <- .Random.seed
  rpt <- fairness_report(fd, ci = TRUE, n_boot = 200, ci_level = 0.9,
                         seed = 12)
  expect_identical(.Random.seed, state)
  fm <- fairness_metrics(fd, ci = TRUE, n_boot = 200, ci_level = 0.9,
                         seed = 12)
  expect_identical(rpt$summary, fm)
  expect_identical(attr(rpt$summary, "ci_level"), 0.9)

  # 392 and 608 records: the large differences in selection rate, TPR and
  # FPR are outside as a whole, accuracy, Brier score and AUC are within
  cmp <- rpt$comparisons
  class_of <- stats::setNames(cmp$classification, cmp$metric)
  expect_identical(unname(class_of[c("selection_rate", "tpr", "fpr")]),
                   rep("outside", 3))
  expect_identical(unname(class_of[c("accuracy", "brier", "auc")]),
                   rep("within", 3))
  expect_identical(rpt$flags$metric, c("selection_rate", "tpr", "fpr"))
  # each classification follows from the limits
  outside <- cmp$ratio_upper < 0.8 | cmp$ratio_lower > 1.25
  within <- cmp$ratio_lower >= 0.8 & cmp$ratio_upper <= 1.25
  expect_identical(cmp$classification,
                   ifelse(outside, "outside",
                          ifelse(within, "within", "inconclusive")))

  adj <- suppressMessages(
    fairness_report(fd, ci = TRUE, n_boot = 200, adjust = "bonferroni",
                    seed = 12)
  )
  expect_identical(attr(adj$summary, "adjust"), "bonferroni")
  expect_equal(attr(adj$summary, "comparison_level"), 1 - 0.05 / 7)
  expect_match(cli::cli_fmt(print(adj)), "Bonferroni", all = FALSE)
})

test_that("a large disparity in small groups is flagged and inconclusive", {
  # 12 records per group: selection rates of 8 / 12 and 4 / 12
  p <- c(rep(0.9, 8), rep(0.1, 4), rep(0.9, 4), rep(0.1, 8))
  y <- rep(c(1L, 0L), 12)
  g <- rep(c("A", "B"), each = 12)
  fd <- fairness_data(p, y, g, reference_group = "A")
  plain <- fairness_report(fd, fairness_metrics(fd, "selection_rate"))
  expect_equal(plain$flags$ratio, 0.5)
  with_ci <- fairness_report(fd, fairness_metrics(fd, "selection_rate",
                                                  ci = TRUE, n_boot = 500,
                                                  seed = 1))
  expect_equal(with_ci$flags$ratio, 0.5)
  expect_identical(with_ci$comparisons$classification, "inconclusive")
  expect_identical(plain$recommendation,
                   sub(" Of the 1 ratio interval.*$", "",
                       with_ci$recommendation))
})

test_that("replicates that do not vary leave a flag, no classification", {
  # A: 60 records with a TPR and an FPR of one half. B: 5 positive records,
  # all selected, and 7 negative ones, none selected, so its TPR is 1 and
  # its FPR is 0 in every replicate.
  p <- c(rep(c(0.9, 0.1), 30), rep(0.9, 5), rep(0.1, 7))
  y <- c(rep(c(1L, 1L, 0L, 0L), 15), rep(1L, 5), rep(0L, 7))
  g <- rep(c("A", "B"), c(60, 12))
  metrics <- c("selection_rate", "tpr", "fpr")
  fd <- fairness_data(p, y, g, reference_group = "A")
  fm <- fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = 300,
                         seed = 2)
  # the limits would ignore the sampling error of B, so there are none
  b <- fm[fm$group == "B", ]
  expect_true(all(is.na(c(b$ratio_lower[2:3], b$ratio_upper[2:3]))))

  rpt <- fairness_report(fd, fm)
  flat <- "bootstrap replicates do not vary in this group"
  expect_identical(rpt$comparisons$metric, metrics)
  expect_identical(rpt$comparisons$classification[2:3], c(NA_character_, NA))
  expect_identical(rpt$comparisons$reason, c(NA, flat, flat))
  expect_equal(nrow(rpt$not_assessed), 0L)
  # B's TPR is 1 against 0.5 and its FPR 0 against 0.5: both flagged
  expect_identical(rpt$flags$metric, c("tpr", "fpr"))
  expect_equal(rpt$flags$ratio, c(2, 0))
  expect_match(rpt$recommendation, "2 ratios have no interval\\.$")
  printed <- printed_report(rpt)
  expect_match(printed, paste0("B / tpr: ratio = 2 (", flat, ")"),
               fixed = TRUE)
  expect_match(printed, paste0("B / fpr: ratio = 0 (", flat, ")"),
               fixed = TRUE)

  # the same when the group without variation is the reference
  fd_b <- fairness_data(p, y, g, reference_group = "B")
  rpt_b <- fairness_report(fd_b, metrics = NULL, ci = TRUE, n_boot = 300,
                           seed = 2)
  tpr <- rpt_b$comparisons[rpt_b$comparisons$metric == "tpr", ]
  expect_true(is.na(tpr$ratio_upper))
  expect_identical(
    tpr$reason, "bootstrap replicates do not vary in the reference group"
  )
  # A's TPR is half that of B; the FPR comparison has no ratio
  expect_true("tpr" %in% rpt_b$flags$metric)
  expect_identical(rpt_b$flags$metric, fairness_report(fd_b)$flags$metric)
  expect_identical(rpt_b$not_assessed$metric, "fpr")
  expect_identical(rpt_b$not_assessed$reason, "reference value is zero")
  expect_false("fpr" %in% rpt_b$comparisons$metric)
})

test_that("a ratio left unclassified is printed with its reason", {
  # the reference group A selects all 8 of its positive records, B 15 of
  # its 50: a TPR ratio of 0.3 that A's replicates, all 1, leave without
  # an interval
  ref_flat <- "bootstrap replicates do not vary in the reference group"
  p <- c(rep(0.9, 8), rep(0.1, 8),
         rep(0.9, 15), rep(0.1, 35), rep(0.9, 10), rep(0.1, 40))
  y <- c(rep(1L, 8), rep(0L, 8), rep(1L, 50), rep(0L, 50))
  g <- rep(c("A", "B"), c(16, 100))
  fd <- fairness_data(p, y, g, reference_group = "A")
  plain <- fairness_report(fd, fairness_metrics(fd, metrics = "tpr"))
  expect_equal(plain$flags$ratio, 0.3)
  rpt <- fairness_report(fd, fairness_metrics(fd, metrics = "tpr", ci = TRUE,
                                              n_boot = 500, seed = 1))
  expect_equal(rpt$flags$ratio, 0.3)
  expect_equal(nrow(rpt$not_assessed), 0L)
  expect_identical(rpt$comparisons$reason, ref_flat)
  expect_match(rpt$recommendation, paste0(
    "No ratio interval could be compared with \\[0.8, 1.25\\]\\. ",
    "1 ratio has no interval\\.$"
  ))
  printed <- printed_report(rpt)
  expect_match(printed, "1 disparity flag(s): B / tpr: ratio = 0.3 ",
               fixed = TRUE)
  expect_match(printed, paste0("B / tpr: ratio = 0.3 (", ref_flat, ")"),
               fixed = TRUE)

  # a ratio inside the band is not flagged, and printed all the same
  p2 <- c(rep(0.9, 8), rep(0.1, 8),
          rep(0.9, 45), rep(0.1, 5), rep(0.9, 10), rep(0.1, 40))
  fd2 <- fairness_data(p2, y, g, reference_group = "A")
  rpt2 <- fairness_report(fd2, fairness_metrics(fd2, metrics = "tpr",
                                                ci = TRUE, n_boot = 500,
                                                seed = 1))
  expect_equal(nrow(rpt2$flags), 0L)
  expect_match(printed_report(rpt2),
               paste0("B / tpr: ratio = 0.9 (", ref_flat, ")"), fixed = TRUE)

  # a ratio exactly at a limit is within the band: A, the reference,
  # selects all 10 of its records and B 8 of its 10
  p3 <- c(rep(0.9, 10), rep(0.9, 8), rep(0.1, 2))
  y3 <- rep(c(1L, 0L), 10)
  g3 <- rep(c("A", "B"), each = 10)
  fd3 <- fairness_data(p3, y3, g3, reference_group = "A")
  rpt3 <- fairness_report(fd3, fairness_metrics(fd3,
                                                metrics = "selection_rate",
                                                ci = TRUE, n_boot = 200,
                                                seed = 11))
  expect_identical(unname(rpt3$summary$ratio[rpt3$summary$group == "B"]), 0.8)
  expect_equal(nrow(rpt3$flags), 0L)
  expect_match(printed_report(rpt3),
               paste0("B / selection_rate: ratio = 0.8 (", ref_flat, ")"),
               fixed = TRUE)

  # a ratio away from the limits is rounded to three decimals: A, the
  # reference, is right in all 10 of its records and B in 2 of its 3
  p4 <- c(rep(0.9, 10), 0.9, 0.9, 0.1)
  g4 <- rep(c("A", "B"), c(10, 3))
  fd4 <- fairness_data(p4, rep(1L, 13), g4, reference_group = "A")
  rpt4 <- fairness_report(fd4, fairness_metrics(fd4, metrics = "accuracy",
                                                ci = TRUE, n_boot = 200,
                                                seed = 1))
  expect_identical(rpt4$flags$metric, "accuracy")
  expect_match(printed_report(rpt4),
               paste0("B / accuracy: ratio = 0.667 (", ref_flat, ")"),
               fixed = TRUE)

  # without intervals nothing is added
  expect_no_match(plain$recommendation, "interval")
})

test_that("a point ratio just past a limit is not shown as the limit", {
  # A is right in 3199 of its 4000 records and B in all 12 of its own, so
  # B's accuracy ratio is 1.250391. Rounded to three decimals it would be
  # printed as the limit it lies outside of.
  shown <- function(rpt, text) {
    printed <- printed_report(rpt)
    # once among the flags, once among the ratios without an interval
    found <- gregexpr(text, printed, fixed = TRUE)[[1]]
    expect_identical(sum(found > 0), 2L)
  }
  p <- c(rep(0.9, 3199), rep(0.1, 801), rep(0.9, 12))
  y <- rep(1L, 4012)
  g <- rep(c("A", "B"), c(4000, 12))
  fd <- fairness_data(p, y, g, reference_group = "A")
  rpt <- fairness_report(fd, fairness_metrics(fd, metrics = "accuracy",
                                              ci = TRUE, n_boot = 200,
                                              seed = 3))
  expect_equal(unname(rpt$summary$ratio[rpt$summary$group == "B"]),
               1.250390747, tolerance = 1e-9)
  shown(rpt, "B / accuracy: ratio = 1.25039")

  # the same below the lower limit: A, the reference, is right in all 40
  # of its records and B in 3999 of its 5000, so B's accuracy ratio is
  # 0.7998, which rounded to three decimals would be printed as 0.8
  p2 <- c(rep(0.9, 40), rep(0.9, 3999), rep(0.1, 1001))
  g2 <- rep(c("A", "B"), c(40, 5000))
  fd2 <- fairness_data(p2, rep(1L, 5040), g2, reference_group = "A")
  rpt2 <- fairness_report(fd2, fairness_metrics(fd2, metrics = "accuracy",
                                                ci = TRUE, n_boot = 200,
                                                seed = 3))
  expect_equal(unname(rpt2$summary$ratio[rpt2$summary$group == "B"]), 0.7998)
  shown(rpt2, "B / accuracy: ratio = 0.7998")

  # closer than six significant digits can show: A is right in 50003 of
  # its 62504 records, so B's ratio is 1.2500049997, which needs seven
  p3 <- c(rep(0.9, 50003), rep(0.1, 12501), rep(0.9, 12))
  g3 <- rep(c("A", "B"), c(62504, 12))
  fd3 <- fairness_data(p3, rep(1L, 62516), g3, reference_group = "A")
  rpt3 <- fairness_report(fd3, fairness_metrics(fd3, metrics = "accuracy",
                                                ci = TRUE, n_boot = 200,
                                                seed = 3))
  shown(rpt3, "B / accuracy: ratio = 1.250005")
})

# A, the reference group, selects k_ref of its n_ref records and B selects
# k_grp of its n_grp, so that B's selection-rate ratio is
# (k_grp / n_grp) / (k_ref / n_ref).
selection_data <- function(k_ref, n_ref, k_grp, n_grp) {
  p <- c(rep(0.9, k_ref), rep(0.1, n_ref - k_ref),
         rep(0.9, k_grp), rep(0.1, n_grp - k_grp))
  y <- rep(c(1L, 0L), length.out = n_ref + n_grp)
  fairness_data(p, y, rep(c("A", "B"), c(n_ref, n_grp)),
                reference_group = "A")
}

# The ratios of 4 of 7 to 5 of 7 and of 5 of 6 to 4 of 6, which are 0.8
# and 1.25, as fairness_metrics() computes them: just below 0.8 and just
# above 1.25
limit_ratios <- function() {
  vapply(list(selection_data(5, 7, 4, 7), selection_data(4, 6, 5, 6)),
         function(fd) {
           fm <- fairness_metrics(fd, metrics = "selection_rate")
           fm$ratio[fm$group == "B"]
         }, numeric(1))
}

test_that("a ratio equal to a band limit is not flagged", {
  ratios <- limit_ratios()
  expect_lt(ratios[1], 0.8)
  expect_gt(ratios[2], 1.25)
  expect_equal(ratios, c(0.8, 1.25))
  for (fd in list(selection_data(5, 7, 4, 7), selection_data(4, 6, 5, 6))) {
    rpt <- fairness_report(fd, fairness_metrics(fd,
                                                metrics = "selection_rate"))
    expect_equal(nrow(rpt$flags), 0L)
    expect_match(rpt$recommendation, "every ratio is within the band")
    expect_match(cli::cli_fmt(print(rpt)), "No disparities flagged",
                 all = FALSE)
  }
})

test_that("an interval limit equal to a band limit is at that limit", {
  ratios <- limit_ratios()
  rpt <- report_with_limits(ratio = c(1, 0.7, 1.4),
                            lower = c(ratios[1], 0.5, ratios[2]),
                            upper = c(ratios[2], ratios[1], 1.6))
  expect_identical(rpt$comparisons$classification, c(
    "within",        # 0.8 to 1.25: the band, its limits included
    "inconclusive",  # 0.5 to 0.8 reaches the band
    "inconclusive"   # 1.25 to 1.6 reaches the band
  ))
  expect_identical(rpt$flags$metric, c("tpr", "fpr"))
  expect_match(rpt$recommendation, paste0(
    "Of the 3 ratio intervals, 0 lie wholly outside ",
    "\\[0.8, 1.25\\], 2 cross a band limit"
  ))
})

test_that("a point ratio without an interval at a band limit is within", {
  # a rate whose replicates do not vary is 0 or 1, and ratios such as
  # 0.8 / 1 and 1 / 0.8 are computed exactly, so these two ratios are
  # left without an interval by removing their limits by hand
  ratios <- limit_ratios()
  rpt <- report_with_limits(ratio = c(1, ratios), lower = c(0.9, NA, NA),
                            upper = c(1.1, NA, NA))
  expect_identical(rpt$comparisons$reason,
                   c(NA, rep("ratio has no interval", 2)))
  expect_equal(nrow(rpt$flags), 0L)
  expect_match(rpt$recommendation, "^No ratio outside \\[0.8, 1.25\\]")
  printed <- printed_report(rpt)
  expect_match(printed, "B / tpr: ratio = 0.8 (ratio has no interval)",
               fixed = TRUE)
  expect_match(printed, "B / fpr: ratio = 1.25 (ratio has no interval)",
               fixed = TRUE)
})

test_that("a flagged ratio is not printed as the band limit", {
  # A, the reference, selects 28 of its 31 records and B 13 of its 18, a
  # ratio of 0.79960 that three decimals would show as 0.8; A selects 17
  # of 24 and B 31 of 35, a ratio of 1.25042 that they would show as 1.25
  printed_flags <- function(fd) {
    rpt <- fairness_report(fd, fairness_metrics(fd,
                                                metrics = "selection_rate"))
    expect_equal(nrow(rpt$flags), 1L)
    cli::cli_fmt(print(rpt))
  }
  expect_match(printed_flags(selection_data(28, 31, 13, 18)),
               "B / selection_rate: ratio = 0\\.799603$", all = FALSE)
  expect_match(printed_flags(selection_data(17, 24, 31, 35)),
               "B / selection_rate: ratio = 1\\.25042$", all = FALSE)
  # away from the limits three decimals are kept: 1 of 2 against 3 of 4
  expect_match(printed_flags(selection_data(3, 4, 1, 2)),
               "B / selection_rate: ratio = 0\\.667$", all = FALSE)
})

test_that("printed ratios and limits near a band limit are not the limit", {
  rpt <- report_with_limits(
    ratio = c(0.7, 1.2504, 0.75, 0.9, 2),
    lower = c(0.6, 1.1, 0.6, 0.7, 1.3),
    upper = c(0.79999998, 1.4, limit_ratios()[1], 1.2496, Inf)
  )
  expect_identical(rpt$comparisons$classification, c(
    "outside", "inconclusive", "inconclusive", "inconclusive", "outside"
  ))
  printed <- cli::cli_fmt(print(rpt))
  shown <- c(
    # three decimals, or seven significant digits, would give 0.8
    "B / selection_rate: ratio = 0.7 [0.6, 0.79999998]",
    "B / tpr: ratio = 1.2504 [1.1, 1.4]",
    # 4 / 7 over 5 / 7 is the band limit itself
    "B / fpr: ratio = 0.75 [0.6, 0.8]",
    "B / ppv: ratio = 0.9 [0.7, 1.2496]",
    "B / accuracy: ratio = 2 [1.3, Inf]"
  )
  for (line in shown) {
    expect_match(printed, line, fixed = TRUE, all = FALSE)
  }
})

test_that("braces in a group name reach the printed report", {
  # cli must take a group name as a value and not as a template. B's TPR
  # is 1 and A's one half in every replicate.
  p <- c(rep(c(0.9, 0.1), 30), rep(0.9, 5), rep(0.1, 7))
  y <- c(rep(c(1L, 1L, 0L, 0L), 15), rep(1L, 5), rep(0L, 7))
  for (nm in c("Other {region}", "{x}")) {
    fd <- fairness_data(p, y, rep(c("A", nm), c(60, 12)),
                        reference_group = "A")
    rpt <- fairness_report(fd, fairness_metrics(fd, metrics = "tpr",
                                                ci = TRUE, n_boot = 200,
                                                seed = 2))
    expect_identical(rpt$flags$group, nm, info = nm)
    printed <- printed_report(rpt)
    # among the flags, and among the ratios without an interval
    expect_match(printed, paste0("flag(s): ", nm, " / tpr: ratio = 2 "),
                 fixed = TRUE, info = nm)
    expect_match(printed, paste0(nm, " / tpr: ratio = 2 (bootstrap"),
                 fixed = TRUE, info = nm)
  }
})

test_that("without intervals the report is the one of the ratio screen", {
  data(compas_sim, package = "clinicalfair")
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  rpt <- fairness_report(fd)
  expect_identical(names(rpt), c("summary", "flags", "recommendation",
                                 "reference_group", "not_assessed"))
  expect_identical(rpt$flags$metric, c("selection_rate", "tpr", "fpr"))
  expect_match(rpt$recommendation,
               "^1 selection-rate ratio to the reference group is below 0.8")
  # ci = FALSE ignores the other interval arguments
  expect_identical(fairness_report(fd, n_boot = 10, seed = 1), rpt)
})

test_that("ci = TRUE with metrics that hold no intervals is an error", {
  withr::local_seed(1)
  fd <- fairness_data(runif(60), rbinom(60, 1, 0.4), rep(c("A", "B"), 30))
  expect_error(fairness_report(fd, fairness_metrics(fd), ci = TRUE),
               "intervals")
  expect_error(fairness_report(fd, ci = NA), "ci")
})

# A metrics object without intervals whose ratios for group B, the one
# that is not the reference, are set by hand to the named values
report_with_ratios <- function(ratio) {
  withr::local_seed(42)
  fd <- fairness_data(
    predictions = c(runif(100, 0.2, 0.8), runif(100, 0.3, 0.9)),
    labels = c(rbinom(100, 1, 0.3), rbinom(100, 1, 0.5)),
    protected_attr = rep(c("A", "B"), each = 100),
    reference_group = "A"
  )
  fm <- fairness_metrics(fd, metrics = names(ratio))
  b <- fm$group == "B"
  fm$ratio[b] <- unname(ratio[fm$metric[b]])
  fairness_report(fd, fm)
}

test_that("the advice after the flags depends on the metrics flagged", {
  all_metrics <- c("selection_rate", "tpr", "fpr", "ppv", "accuracy",
                   "brier", "auc", "npv", "fnr", "specificity",
                   "net_benefit")
  advice <- c(
    rates = "Rates at the decision threshold (",
    values = "Predictive values (",
    accuracy = "Accuracy depends on how common the outcome is",
    auc = "No threshold changes the AUC",
    brier = "The Brier score reflects calibration and discrimination",
    net_benefit = "Net benefit depends on discrimination"
  )
  # the recommendation when the named metrics, and only they, are flagged
  flagged <- function(...) {
    ratio <- stats::setNames(rep(1, length(all_metrics)), all_metrics)
    ratio[c(...)] <- 0.5
    rpt <- report_with_ratios(ratio)
    expect_setequal(rpt$flags$metric, c(...))
    rpt$recommendation
  }
  expect_advice <- function(rec, kinds) {
    for (kind in names(advice)) {
      if (kind %in% kinds) {
        expect_match(rec, advice[[kind]], fixed = TRUE, info = kind)
      } else {
        expect_no_match(rec, advice[[kind]], fixed = TRUE, info = kind)
      }
    }
    # the sentence given whatever was flagged is gone
    expect_no_match(rec, "Consider threshold adjustment", fixed = TRUE)
  }

  rec <- flagged("selection_rate")
  expect_advice(rec, "rates")
  expect_match(rec, paste(
    "Rates at the decision threshold (selection rate) change with the",
    "threshold: threshold_optimize() searches a threshold for each group,",
    "and calibration_metrics() shows whether a group needs recalibration",
    "instead."
  ), fixed = TRUE)
  expect_advice(flagged("tpr", "fnr", "specificity"), "rates")
  expect_match(flagged("tpr", "fnr", "specificity"),
               "(TPR, FNR and specificity)", fixed = TRUE)
  expect_advice(flagged("fpr"), "rates")
  expect_advice(flagged("ppv", "npv"), "values")
  expect_match(flagged("ppv", "npv"), "Predictive values (PPV and NPV)",
               fixed = TRUE)
  expect_advice(flagged("accuracy"), "accuracy")
  expect_advice(flagged("auc"), "auc")
  expect_advice(flagged("brier"), "brier")
  expect_advice(flagged("net_benefit"), "net_benefit")
  # a point flag says what these data show, not how the model behaves
  expect_match(flagged("auc"), paste(
    "No threshold changes the AUC; in these data it is higher in one of",
    "the two groups compared than in the other."
  ), fixed = TRUE)
  expect_no_match(flagged("auc"), "separates", fixed = TRUE)
  expect_match(flagged("net_benefit"), paste(
    "Net benefit depends on discrimination, calibration, the threshold",
    "and how common the outcome is."
  ), fixed = TRUE)

  # everything flagged: each piece of advice once, in a fixed order
  rec <- flagged(all_metrics)
  expect_advice(rec, names(advice))
  at <- vapply(advice, function(a) regexpr(a, rec, fixed = TRUE)[[1]],
               numeric(1))
  expect_false(is.unsorted(at))

  # nothing flagged, no advice
  rec <- report_with_ratios(
    stats::setNames(rep(1, length(all_metrics)), all_metrics)
  )$recommendation
  expect_advice(rec, character())
  expect_match(rec, "^No ratio outside \\[0.8, 1.25\\]")
})

test_that("the flags and the comparisons not assessed ignore the intervals", {
  # 12 records per group: selection rates of 8 / 12 and 4 / 12, a ratio of
  # 0.5 whose interval reaches into the band
  p <- c(rep(0.9, 8), rep(0.1, 4), rep(0.9, 4), rep(0.1, 8))
  y <- rep(c(1L, 0L), 12)
  g <- rep(c("A", "B"), each = 12)
  fd <- fairness_data(p, y, g, reference_group = "A")
  plain <- fairness_report(fd)
  with_ci <- fairness_report(fd, ci = TRUE, n_boot = 500, seed = 1)
  same_flags <- function(rpt) {
    for (col in c("group", "metric", "value", "ratio")) {
      expect_identical(rpt$flags[[col]], plain$flags[[col]])
    }
  }
  same_flags(with_ci)
  expect_identical(with_ci$not_assessed, plain$not_assessed)
  expect_true("selection_rate" %in% with_ci$flags$metric)
  sel <- with_ci$comparisons[with_ci$comparisons$metric == "selection_rate", ]
  expect_identical(sel$classification, "inconclusive")
  # the same with a metrics object computed with intervals
  fm <- fairness_metrics(fd, ci = TRUE, n_boot = 500, seed = 1)
  same_flags(fairness_report(fd, fm))
})
