test_that("fairness_metrics returns correct structure", {
  set.seed(1)
  fd <- fairness_data(runif(100), rbinom(100, 1, 0.3),
                      rep(c("A", "B"), 50))
  fm <- fairness_metrics(fd)
  expect_s3_class(fm, "fairness_metrics")
  expect_true(all(c("group", "metric", "value", "ratio", "difference") %in% names(fm)))
})

test_that("perfect parity gives ratio = 1", {
  pred <- rep(0.6, 100)
  lab <- rep(1L, 100)
  grp <- rep(c("A", "B"), 50)
  fd <- fairness_data(pred, lab, grp)
  fm <- fairness_metrics(fd, metrics = "selection_rate")
  expect_true(all(fm$ratio == 1))
})

test_that("AUC computed correctly", {
  # Perfect separation within each group
  pred <- c(rep(0.9, 25), rep(0.1, 25), rep(0.9, 25), rep(0.1, 25))
  lab  <- c(rep(1L, 25),  rep(0L, 25),  rep(1L, 25),  rep(0L, 25))
  grp  <- c(rep("A", 50), rep("B", 50))
  fd <- fairness_data(pred, lab, grp)
  fm <- fairness_metrics(fd, metrics = "auc")
  expect_equal(fm$value[fm$group == "A"], 1.0)
  expect_equal(fm$value[fm$group == "B"], 1.0)
})

test_that("COMPAS dataset shows disparity", {
  data(compas_sim, package = "clinicalfair")
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  fm <- fairness_metrics(fd, metrics = "selection_rate")
  # Black group should have higher selection rate (known bias)
  sr_black <- fm$value[fm$group == "Black"]
  sr_white <- fm$value[fm$group == "White"]
  expect_gt(sr_black, sr_white)
})

test_that("bootstrap CIs are computed when ci = TRUE", {
  set.seed(42)
  fd <- fairness_data(
    predictions = c(runif(100, 0.2, 0.8), runif(100, 0.3, 0.9)),
    labels = c(rbinom(100, 1, 0.3), rbinom(100, 1, 0.5)),
    protected_attr = rep(c("A", "B"), each = 100)
  )
  fm <- fairness_metrics(fd, ci = TRUE, n_boot = 200)
  expect_true("ci_lower" %in% names(fm))
  expect_true("ci_upper" %in% names(fm))
  # the columns of 0.1.1 keep their positions; new ones come after them
  expect_identical(names(fm)[1:7], c("group", "metric", "value", "ci_lower",
                                     "ci_upper", "ratio", "difference"))
  expect_identical(names(fm)[ncol(fm)], "n_boot")
  # CIs should bracket the point estimate (for most rows)
  expect_true(all(fm$ci_lower <= fm$ci_upper, na.rm = TRUE))
  # Lower should be <= value <= upper for most metrics
  within <- fm$ci_lower <= fm$value & fm$value <= fm$ci_upper
  expect_true(mean(within, na.rm = TRUE) > 0.8)
})

test_that("ci = FALSE does not add CI columns", {
  set.seed(1)
  fd <- fairness_data(runif(100), rbinom(100, 1, 0.3),
                      rep(c("A", "B"), 50))
  fm <- fairness_metrics(fd, ci = FALSE)
  expect_false("ci_lower" %in% names(fm))
  expect_false("ci_upper" %in% names(fm))
  expect_identical(names(fm)[1:5],
                   c("group", "metric", "value", "ratio", "difference"))
})

# Two groups of two records, one positive and one negative in each.
# `lab` and `grp` can be changed to remove a positive or swap groups.
group_auc <- function(pred, lab, grp, ...) {
  fm <- fairness_metrics(fairness_data(pred, lab, grp, ...), metrics = "auc")
  stats::setNames(fm$value, fm$group)
}

test_that("tied scores give AUC 0.5 in any row, level or group order", {
  p <- rep(0.5, 4)
  y <- c(0L, 1L, 0L, 1L)
  g <- c("A", "A", "B", "B")
  half <- c(A = 0.5, B = 0.5)

  expect_equal(group_auc(p, y, g), half)

  i <- c(4, 1, 3, 2)
  expect_equal(group_auc(p[i], y[i], g[i]), half)

  expect_equal(
    group_auc(p, factor(y, levels = c(1, 0)), factor(g, levels = c("B", "A"))),
    half
  )
  expect_equal(group_auc(p, y, rev(g)), half)
  expect_equal(group_auc(p, y, g, reference_group = "B"), half)
})

test_that("AUC with partial ties is the pairwise probability", {
  set.seed(3)
  p <- round(runif(60), 1)
  y <- rbinom(60, 1, 0.4)
  g <- rep(c("A", "B"), 30)
  auc <- group_auc(p, y, g)

  pos <- p[g == "A" & y == 1]
  neg <- p[g == "A" & y == 0]
  expect_equal(auc[["A"]],
               mean(outer(pos, neg, ">") + 0.5 * outer(pos, neg, "==")))

  i <- sample(60)
  expect_equal(group_auc(p[i], y[i], g[i]), auc)
})

test_that("AUC does not overflow in a group with many records", {
  # 50,000 positives and 50,000 negatives per group: n1 * n0 is above
  # .Machine$integer.max
  y <- rep(c(1L, 1L, 0L, 0L), 50000)
  g <- rep(c("A", "B"), 100000)
  fm <- fairness_metrics(fairness_data(0.25 + y / 2, y, g), metrics = "auc")
  expect_equal(fm$value, c(1, 1))
  expect_equal(fm$status, c("ok", "ok"))
})

test_that("a group without positives is not estimable, with count and reason", {
  fd <- fairness_data(rep(0.5, 4), c(0L, 1L, 0L, 0L), c("A", "A", "B", "B"),
                      reference_group = "A")
  fm <- fairness_metrics(fd)
  expect_true(all(c("n", "status", "reason") %in% names(fm)))

  b <- fm[fm$group == "B", ]
  missing <- b$metric %in% c("tpr", "auc")
  expect_true(all(is.na(b$value[missing])))
  expect_equal(b$status[missing], rep("not_estimable", 2))
  expect_match(b$reason[missing], "no positive outcomes")
  expect_true(all(is.na(b$ratio[missing])))
  expect_true(all(is.na(b$difference[missing])))
  expect_equal(b$n[b$metric == "tpr"], 0L)
  expect_equal(b$n[b$metric == "fpr"], 2L)

  expect_false(anyNA(b$value[!missing]))
  expect_true(all(b$status[!missing] == "ok"))
  expect_true(all(is.na(b$reason[!missing])))

  a <- fm[fm$group == "A", ]
  expect_true(all(a$status == "ok"))
  expect_equal(a$n[a$metric == "tpr"], 1L)
  expect_match(cli::cli_fmt(capture.output(print(fm))), "not estimable",
               all = FALSE)
})

test_that("a group without negatives has no FPR and no AUC", {
  # every record of B is a positive
  fd <- fairness_data(c(0.2, 0.7, 0.4, 0.9), c(0L, 1L, 1L, 1L),
                      c("A", "A", "B", "B"), reference_group = "A")
  fm <- fairness_metrics(fd)
  b <- fm[fm$group == "B", ]
  missing <- b$metric %in% c("fpr", "auc")
  expect_true(all(is.na(b$value[missing])))
  expect_equal(b$status[missing], rep("not_estimable", 2))
  expect_equal(b$reason[missing], rep("no negative outcomes in this group", 2))
  expect_equal(b$n[b$metric == "fpr"], 0L)
  expect_equal(b$n[b$metric == "tpr"], 2L)
  expect_equal(b$value[b$metric == "tpr"], 0.5)
  expect_true(all(b$status[!missing] == "ok"))
})

test_that("no positive prediction makes PPV not estimable, not zero", {
  fd <- fairness_data(c(0.1, 0.2, 0.7, 0.9), c(0L, 1L, 0L, 1L),
                      c("A", "A", "B", "B"))
  fm <- fairness_metrics(fd, metrics = c("selection_rate", "ppv"))
  ppv_a <- fm[fm$group == "A" & fm$metric == "ppv", ]
  expect_true(is.na(ppv_a$value))
  expect_equal(ppv_a$n, 0L)
  expect_match(ppv_a$reason, "no positive predictions")
  expect_equal(fm$value[fm$group == "A" & fm$metric == "selection_rate"], 0)
})

test_that("there is no finite ratio to a missing or zero reference value", {
  # the reference group B has no positive record
  fd <- fairness_data(rep(0.5, 4), c(0L, 1L, 0L, 0L), c("A", "A", "B", "B"),
                      reference_group = "B")
  fm <- fairness_metrics(fd, metrics = c("tpr", "ppv"))
  a <- fm[fm$group == "A", ]

  expect_equal(a$value[a$metric == "tpr"], 1)
  expect_equal(a$status[a$metric == "tpr"], "ok")
  expect_false(any(is.finite(fm$ratio[fm$metric == "tpr"])))
  expect_true(is.na(a$difference[a$metric == "tpr"]))

  # PPV is estimable in B and equal to zero
  expect_equal(fm$value[fm$group == "B" & fm$metric == "ppv"], 0)
  expect_true(is.na(a$ratio[a$metric == "ppv"]))
  expect_equal(a$difference[a$metric == "ppv"], 0.5)
})

test_that("the reference group changes comparisons only", {
  set.seed(11)
  p <- runif(120)
  y <- rbinom(120, 1, 0.4)
  g <- rep(c("A", "B", "C"), 40)
  fm_a <- fairness_metrics(fairness_data(p, y, g, reference_group = "A"))
  fm_c <- fairness_metrics(fairness_data(p, y, g, reference_group = "C"))

  for (col in c("group", "metric", "value", "n", "status", "reason")) {
    expect_identical(fm_a[[col]], fm_c[[col]])
  }
  expect_equal(fm_a$ratio[fm_a$group == "A"], rep(1, 7))
  expect_equal(fm_c$difference[fm_c$group == "C"], rep(0, 7))
  expect_equal(attr(fm_c, "reference_group"), "C")
})

test_that("metric names are checked and returned in a fixed order", {
  set.seed(1)
  fd <- fairness_data(runif(40), rbinom(40, 1, 0.5), rep(c("A", "B"), 20))
  expect_error(fairness_metrics(fd, metrics = c("tpr", "sensitivity")),
               "sensitivity")
  expect_error(fairness_metrics(fd, metrics = character()), "metrics")
  fm <- fairness_metrics(fd, metrics = c("auc", "tpr"))
  expect_equal(unique(fm$metric), c("tpr", "auc"))
})

test_that("the bootstrap reports how many replicates were usable", {
  set.seed(5)
  # B has a single positive record, so many resamples hold none
  p <- c(runif(40), runif(6))
  y <- c(rbinom(40, 1, 0.5), 1L, rep(0L, 5))
  g <- c(rep("A", 40), rep("B", 6))
  fm <- fairness_metrics(fairness_data(p, y, g),
                         metrics = c("selection_rate", "tpr"),
                         ci = TRUE, n_boot = 300)
  expect_true("n_boot" %in% names(fm))
  expect_equal(fm$n_boot[fm$metric == "selection_rate"], c(300L, 300L))
  usable <- fm$n_boot[fm$group == "B" & fm$metric == "tpr"]
  expect_gt(usable, 0L)
  expect_lt(usable, 300L)
})

test_that("a metric that is never estimable has no interval", {
  fd <- fairness_data(c(0.2, 0.6, 0.4, 0.7, 0.3, 0.8),
                      c(0L, 1L, 1L, 0L, 0L, 0L),
                      rep(c("A", "B"), each = 3))
  fm <- fairness_metrics(fd, metrics = "tpr", ci = TRUE, n_boot = 50)
  b <- fm[fm$group == "B", ]
  expect_true(is.na(b$value))
  expect_true(is.na(b$ci_lower))
  expect_true(is.na(b$ci_upper))
  expect_equal(b$n_boot, 0L)
})

test_that("bootstrap settings are checked", {
  set.seed(1)
  fd <- fairness_data(runif(40), rbinom(40, 1, 0.5), rep(c("A", "B"), 20))
  expect_error(fairness_metrics(fd, ci = TRUE, n_boot = 0), "n_boot")
  expect_error(fairness_metrics(fd, ci = TRUE, n_boot = 10.5), "n_boot")
  expect_error(fairness_metrics(fd, ci = TRUE, ci_level = 1), "ci_level")
  expect_error(fairness_metrics(fd, ci = NA), "ci")
})

test_that("ci_level sets the percentile limits", {
  set.seed(8)
  fd <- fairness_data(runif(60), rbinom(60, 1, 0.5), rep(c("A", "B"), 30))
  set.seed(1)
  fm <- fairness_metrics(fd, metrics = "selection_rate", ci = TRUE,
                         n_boot = 200, ci_level = 0.8)
  # group A is resampled first, so its replicates are the first draws
  set.seed(1)
  cls <- fd$predicted_class[fd$protected == "A"]
  reps <- replicate(200, {
    idx <- sample.int(length(cls), replace = TRUE)
    sum(cls[idx] == 1L) / length(cls)
  })
  a <- fm[fm$group == "A", ]
  expect_equal(c(a$ci_lower, a$ci_upper),
               unname(stats::quantile(reps, c(0.1, 0.9))))
})

test_that("n for AUC is the smaller of the positive and negative counts", {
  # B has one positive, C has no positive and D has no negative
  p <- c(0.2, 0.7, 0.4, 0.9, 0.8, 0.1, 0.3, 0.5, 0.6, 0.2,
         0.3, 0.6, 0.9, 0.7, 0.4)
  y <- c(0L, 1L, 1L, 0L, 1L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 1L, 1L)
  g <- rep(c("A", "B", "C", "D"), c(4, 6, 3, 2))
  fm <- fairness_metrics(fairness_data(p, y, g, reference_group = "A"))
  auc <- fm[fm$metric == "auc", ]
  expect_equal(stats::setNames(auc$n, auc$group),
               c(A = 2L, B = 1L, C = 0L, D = 0L))
  # n is zero exactly where the metric is not estimable
  expect_identical(fm$n == 0L, fm$status == "not_estimable")
  expect_equal(sum(fm$status == "not_estimable"), 4L)
})

